/* ============================================================================
 * ch09.cpp - Chapter 9, The Game Loop and Timing: every worked example.
 *
 * Time is simulated: FakeClock is a std::chrono clock whose now() returns a
 * counter the program advances by hand, and most loops count integer ticks.
 * Nothing printed depends on the real clock, so the output is deterministic.
 * Every number the chapter quotes is printed here and checked against an
 * independent value (a closed form, a second method or a known constant).
 * ========================================================================== */
#define main course_main
#include "../../main.cpp"
#undef main

#include "book_check.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numeric>
#include <random>
#include <type_traits>
#include <vector>

using namespace std::chrono;

/* ---------------------------------------------------------------------------
 * A clock the program controls. It meets the Cpp17Clock requirements
 * (C++20 [time.clock.req]): rep, period, duration, time_point, is_steady
 * and a static now().
 * ------------------------------------------------------------------------- */
struct FakeClock {
    using duration = std::chrono::nanoseconds;
    using rep = duration::rep;
    using period = duration::period;
    using time_point = std::chrono::time_point<FakeClock>;
    static constexpr bool is_steady = true;

    static time_point now() noexcept { return time_point{ duration{ now_ns } }; }
    static void advance(duration d) noexcept { now_ns += d.count(); }
    static void set(duration d) noexcept { now_ns = d.count(); }

    static inline rep now_ns = 0;
};

/* A wall clock that can be set backwards, like system_clock under NTP. */
struct FakeWallClock {
    using duration = std::chrono::nanoseconds;
    using rep = duration::rep;
    using period = duration::period;
    using time_point = std::chrono::time_point<FakeWallClock>;
    static constexpr bool is_steady = false;

    static time_point now() noexcept { return time_point{ duration{ now_ns } }; }
    static void advance(duration d) noexcept { now_ns += d.count(); }

    static inline rep now_ns = 0;
};

/* The course's Clock (main.cpp), with the clock type as a parameter. */
template <class C>
class BasicClock {
public:
    BasicClock() : last_(C::now()) {}

    float restart()
    {
        auto now = C::now();
        std::chrono::duration<float> delta = now - last_;
        last_ = now;
        return delta.count();
    }

private:
    typename C::time_point last_;
};

template <class A, class B>
concept Addable = requires(A a, B b) { a + b; };
template <class A, class B>
concept Subtractable = requires(A a, B b) { a - b; };

static double stddev(const std::vector<double>& d)
{
    double m = std::accumulate(d.begin(), d.end(), 0.0) / static_cast<double>(d.size());
    double s = 0;
    for (double v : d) s += (v - m) * (v - m);
    return std::sqrt(s / static_cast<double>(d.size()));
}

/* Differences x[i] - x[i-1] for i > skip (the companion's measurement). */
static std::vector<double> diffs(const std::vector<double>& x, std::size_t skip)
{
    std::vector<double> d;
    for (std::size_t i = skip + 1; i < x.size(); ++i) d.push_back(x[i] - x[i - 1]);
    return d;
}

/* ---------------------------------------------------------------------------
 * The accumulator loop over integer ticks (THEORY.md's run_loop).
 * ------------------------------------------------------------------------- */
struct LoopResult {
    std::vector<int> steps;
    std::vector<double> shown_raw, shown_interp;
    long sim_ticks = 0, acc = 0, real_ticks = 0;
};

static LoopResult run_loop(const std::vector<long>& frames, long dt, double speed, long acc0 = 0)
{
    LoopResult r;
    r.acc = acc0;
    double prev = 0, cur = 0;
    for (long frame : frames) {
        r.real_ticks += frame;
        r.acc += frame;
        int steps = 0;
        while (r.acc >= dt) {
            prev = cur;
            cur += speed * static_cast<double>(dt);
            r.acc -= dt;
            r.sim_ticks += dt;
            ++steps;
        }
        const double alpha = static_cast<double>(r.acc) / static_cast<double>(dt);
        r.steps.push_back(steps);
        r.shown_raw.push_back(cur);
        r.shown_interp.push_back(prev + (cur - prev) * alpha);
    }
    return r;
}

static std::vector<int> step_pattern(long frame, long dt, int n, long acc0 = 0)
{
    return run_loop(std::vector<long>(static_cast<std::size_t>(n), frame), dt, 1.0, acc0).steps;
}

static void print_ints(const std::vector<int>& v, std::size_t n)
{
    for (std::size_t i = 0; i < n && i < v.size(); ++i) std::printf(" %d", v[i]);
}

/* Magnitude of DFT bin k of a real sequence. */
static double dft_mag(const std::vector<int>& x, int k)
{
    const double pi = std::acos(-1.0);
    std::complex<double> s = 0;
    const double n = static_cast<double>(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
        s += double(x[i]) * std::exp(std::complex<double>(0, -2 * pi * k * double(i) / n));
    return std::abs(s);
}

/* Where frequency f lands when sampled at fs: fold into [0, fs/2]. */
static int alias_hz(int f, int fs)
{
    int a = f % fs;
    return a > fs / 2 ? fs - a : a;
}

/* Spacing of floats at x (x > 0, normal): the next float up minus x. */
static double ulp_f(float x) { return double(std::nextafter(x, 2 * x + 1)) - double(x); }

/* FNV-1a over raw bytes: a replay hash. */
static std::uint64_t fnv1a(const void* p, std::size_t n, std::uint64_t h = 14695981039346656037ULL)
{
    const unsigned char* b = static_cast<const unsigned char*>(p);
    for (std::size_t i = 0; i < n; ++i) {
        h ^= b[i];
        h *= 1099511628211ULL;
    }
    return h;
}

static std::uint64_t hash_body(const Body& b)
{
    float v[4] = { b.position.x, b.position.y, b.velocity.x, b.velocity.y };
    return fnv1a(v, sizeof v);
}

/* ---------------------------------------------------------------------------
 * A fixed-step loop driven by any clock (Example 9.29).
 * ------------------------------------------------------------------------- */
template <class Clock>
class FixedLoop {
public:
    using duration = typename Clock::duration;

    FixedLoop(duration step, duration max_frame)
        : step_(step), max_frame_(max_frame), last_(Clock::now()) {}

    template <class Sim>
    int frame(Sim& sim)
    {
        const auto now = Clock::now();
        duration ft = now - last_;
        last_ = now;
        if (ft > max_frame_) {          /* clamp: drop time we cannot afford */
            dropped_ += ft - max_frame_;
            ft = max_frame_;
        }
        acc_ += ft;
        int n = 0;
        while (acc_ >= step_) {
            sim.step(step_);
            acc_ -= step_;
            sim_time_ += step_;
            ++n;
        }
        return n;
    }

    double alpha() const { return std::chrono::duration<double>(acc_) / std::chrono::duration<double>(step_); }
    duration sim_time() const { return sim_time_; }
    duration accumulator() const { return acc_; }
    duration dropped() const { return dropped_; }

private:
    duration step_, max_frame_;
    typename Clock::time_point last_;
    duration acc_{ 0 }, sim_time_{ 0 }, dropped_{ 0 };
};

struct CountingSim {
    long steps = 0;
    void step(nanoseconds) { ++steps; }
};

/* ======================================================================== */

int main()
{
    /* ---------------------------------------------------------------- 9.1 */
    {
        example("9.1", "Input, update, render");
        /* A one-dimensional player: holding D sets velocity to 3 m/s. */
        const long frame_ms[] = { 16, 17, 17 };
        const char keys[] = { '-', 'D', 'D' };
        double x = 0, v = 0;
        for (int f = 0; f < 3; ++f) {
            FakeClock::advance(milliseconds(frame_ms[f]));
            v = (keys[f] == 'D') ? 3.0 : 0.0;            /* input  */
            const double dt = frame_ms[f] / 1000.0;
            x += v * dt;                                  /* update */
            std::printf("frame %d: input %c  update dt = %2ld ms, x = %.3f m  render x = %.3f m\n",
                        f + 1, keys[f], frame_ms[f], x, x);
        }
        CHECK_CLOSE(x, 3.0 * 0.034, 1e-12, "x after two 17 ms frames at 3 m/s");
    }

    {
        example("9.2", "Frame deltas from a scripted clock");
        FakeClock::set(seconds(0));
        BasicClock<FakeClock> clock;
        const long script_ms[] = { 16, 34, 8, 25, 41 };
        float total = 0;
        std::printf("frame time (ms):");
        for (long ms : script_ms) {
            FakeClock::advance(milliseconds(ms));
            float dt = clock.restart();
            total += dt;
            std::printf(" %.3f", dt * 1000.0f);
            CHECK_CLOSE(dt, ms / 1000.0, 1e-7, "restart() returns the scripted delta");
        }
        std::printf("\nsum = %.3f ms; is_clock_v<FakeClock> = %s\n", total * 1000.0f,
                    std::chrono::is_clock_v<FakeClock> ? "true" : "false");
        CHECK_CLOSE(total, 0.124, 1e-6, "deltas sum to 124 ms");
        CHECK(std::chrono::is_clock_v<FakeClock>, "FakeClock meets the clock requirements");
    }

    /* ---------------------------------------------------------------- 9.2 */
    {
        example("9.3", "Durations are typed numbers");
        const duration<double> sixtieth(1.0 / 60.0);
        const nanoseconds trunc = duration_cast<nanoseconds>(sixtieth);
        const nanoseconds rounded = round<nanoseconds>(sixtieth);
        const auto sum = milliseconds(16) + microseconds(667);
        using tick = duration<long, std::ratio<1, 6000>>;
        std::printf("duration_cast<nanoseconds>(1/60 s) = %lld ns (truncates)\n",
                    static_cast<long long>(trunc.count()));
        std::printf("round<nanoseconds>(1/60 s)         = %lld ns\n",
                    static_cast<long long>(rounded.count()));
        std::printf("16ms + 667us = %lld us (common type: microseconds)\n",
                    static_cast<long long>(sum.count()));
        std::printf("tick = 1/6000 s: 60 Hz step = %ld ticks, 50 Hz frame = %ld ticks\n",
                    duration_cast<tick>(duration<double>(1.0 / 60) + duration<double>(1e-9)).count(),
                    duration_cast<tick>(duration<double>(1.0 / 50) + duration<double>(1e-9)).count());
        std::printf("sizeof(nanoseconds) = %zu, rep is %d-bit signed\n", sizeof(nanoseconds),
                    std::numeric_limits<nanoseconds::rep>::digits + 1);
        CHECK(trunc.count() == 16666666, "duration_cast truncates toward zero");
        CHECK(rounded.count() == 16666667, "round goes to nearest");
        CHECK((std::is_same_v<decltype(sum), const microseconds>), "common type of ms and us is us");
        CHECK(sum.count() == 16667, "16 ms + 667 us");
        CHECK(tick(100) == duration<double>(1.0 / 60) || std::fabs(duration<double>(tick(100)).count() - 1.0 / 60) < 1e-15,
              "100 ticks of 1/6000 s is 1/60 s");
        CHECK(sizeof(nanoseconds) == 8 && std::numeric_limits<nanoseconds::rep>::digits == 63, "64-bit rep");
    }

    {
        example("9.4", "Which conversions and operations compile");
        using tp = steady_clock::time_point;
        const bool ms_to_ns = std::is_convertible_v<milliseconds, nanoseconds>;
        const bool ns_to_ms = std::is_convertible_v<nanoseconds, milliseconds>;
        const bool d_to_ns = std::is_convertible_v<duration<double>, nanoseconds>;
        const bool ns_to_f = std::is_convertible_v<nanoseconds, duration<float>>;
        const bool tp_minus_tp = Subtractable<tp, tp>;
        const bool tp_plus_tp = Addable<tp, tp>;
        const bool tp_plus_d = Addable<tp, milliseconds>;
        const bool mixed = Subtractable<steady_clock::time_point, system_clock::time_point>;
        auto yn = [](bool b) { return b ? "yes" : "no"; };
        std::printf("implicit milliseconds -> nanoseconds:      %s\n", yn(ms_to_ns));
        std::printf("implicit nanoseconds -> milliseconds:      %s\n", yn(ns_to_ms));
        std::printf("implicit duration<double> -> nanoseconds:  %s\n", yn(d_to_ns));
        std::printf("implicit nanoseconds -> duration<float>:   %s\n", yn(ns_to_f));
        std::printf("time_point - time_point:                   %s\n", yn(tp_minus_tp));
        std::printf("time_point + time_point:                   %s\n", yn(tp_plus_tp));
        std::printf("time_point + duration:                     %s\n", yn(tp_plus_d));
        std::printf("steady time_point - system time_point:     %s\n", yn(mixed));
        CHECK(ms_to_ns && !ns_to_ms && !d_to_ns && ns_to_f, "lossless conversions only");
        CHECK(tp_minus_tp && !tp_plus_tp && tp_plus_d && !mixed, "affine-space rules");
    }

    {
        example("9.5", "A wall clock that jumps");
        auto yn = [](bool b) { return b ? "true" : "false"; };
        std::printf("steady_clock::is_steady = %s, system_clock::is_steady = %s\n",
                    yn(steady_clock::is_steady), yn(system_clock::is_steady));
        std::printf("high_resolution_clock is system_clock: %s\n",
                    yn(std::is_same_v<high_resolution_clock, system_clock>));
        BasicClock<FakeWallClock> wall;
        BasicClock<FakeClock> mono;
        FakeWallClock::advance(milliseconds(16));
        FakeClock::advance(milliseconds(16));
        float w1 = wall.restart(), m1 = mono.restart();
        /* NTP sets the wall clock back one hour during the next frame. */
        FakeWallClock::advance(milliseconds(16) - hours(1));
        FakeClock::advance(milliseconds(16));
        float w2 = wall.restart(), m2 = mono.restart();
        std::printf("frame 1: wall dt = %.3f s, steady dt = %.3f s\n", w1, m1);
        std::printf("frame 2: wall dt = %.3f s, steady dt = %.3f s\n", w2, m2);
        const double acc = w2;   /* an accumulator that was empty */
        std::printf("accumulator after the jump: %.3f s -> no step runs for %.0f s of real time\n",
                    acc, -acc);
        CHECK(steady_clock::is_steady, "steady_clock is steady");
        CHECK(!system_clock::is_steady, "libstdc++ system_clock is not steady");
        CHECK((std::is_same_v<high_resolution_clock, system_clock>), "libstdc++ alias");
        CHECK_CLOSE(w2, -3599.984, 1e-6, "wall delta after the jump");
        CHECK_CLOSE(m2, 0.016, 1e-6, "steady delta unaffected");
    }

    {
        example("9.6", "Frame-rate-dependent physics");
        const Vec2 gravity{ 0.0f, -units::GRAVITY };
        const int rates[] = { 30, 60, 144 };
        std::printf("drop from 10 m for 1 s with integrate(), one step per frame:\n");
        for (int f : rates) {
            Body b{ { 0.0f, 10.0f }, { 0.0f, 0.0f } };
            const float h = 1.0f / static_cast<float>(f);
            for (int i = 0; i < f; ++i) integrate(b, gravity, h);
            const double closed = 10.0 - 0.5 * 9.81 * (1.0 + 1.0 / f);
            std::printf("  %3d fps: y = %.5f m   (closed form 10 - g/2 (1 + h) = %.5f)\n", f,
                        b.position.y, closed);
            CHECK_CLOSE(b.position.y, closed, 2e-5, "semi-implicit Euler fall height");
        }
        std::printf("  exact:   y = %.5f m\n", 10.0 - 0.5 * 9.81);
        CHECK_CLOSE(10.0 - 0.5 * 9.81, 5.095, 1e-12, "exact height");
    }

    {
        example("9.7", "A hitch makes a bullet tunnel");
        const double speed = 20.0, wall_lo = 1.1, wall_hi = 1.5;
        auto run = [&](const std::vector<double>& frames) {
            double x = 0;
            for (std::size_t i = 0; i < frames.size(); ++i) {
                double before = x;
                x += speed * frames[i];
                bool hit = x >= wall_lo && x <= wall_hi;
                std::printf("  frame %zu: dt = %5.1f ms  x %.3f -> %.3f  %s\n", i + 1, frames[i] * 1000,
                            before, x, hit ? "HIT" : (before < wall_lo && x > wall_hi ? "passed through" : ""));
                if (hit) return true;
            }
            return false;
        };
        std::printf("steady 60 Hz:\n");
        bool hit60 = run({ 1.0 / 60, 1.0 / 60, 1.0 / 60, 1.0 / 60 });
        std::printf("two 60 Hz frames, then a 100 ms hitch:\n");
        bool hitHitch = run({ 1.0 / 60, 1.0 / 60, 0.1 });
        CHECK(hit60 && !hitHitch, "the hitch tunnels");
    }

    /* ---------------------------------------------------------------- 9.8 */
    {
        example("9.8", "The course's accumulator loop");
        const float dt = 1.0f / 60.0f;
        float accumulator = 0.0f;
        Vec2 prev_pos{ 0, 0 }, pos{ 0, 0 };
        const Vec2 velocity{ 60.0f, 0.0f };
        const float frame_times[] = { 0.016f, 0.034f, 0.008f, 0.025f, 0.041f };
        const int want_steps[] = { 0, 3, 0, 1, 3 };
        const double want_alpha[] = { 0.96, 0.0, 0.48, 0.98, 0.44 };
        int frame_number = 0;
        for (float frame_time : frame_times) {
            accumulator += frame_time;
            int steps = 0;
            while (accumulator >= dt) {
                prev_pos = pos;
                pos += velocity * dt;
                accumulator -= dt;
                steps++;
            }
            float alpha = accumulator / dt;
            Vec2 render_pos = lerp(prev_pos, pos, alpha);
            std::printf("frame %d (%6.3f ms): %d step(s), sim x = %6.3f, render x = %6.3f (alpha %.3f)\n",
                        frame_number + 1, frame_time * 1000.0f, steps, pos.x, render_pos.x, alpha);
            CHECK(steps == want_steps[frame_number], "steps in frame %d", frame_number + 1);
            CHECK_CLOSE(alpha, want_alpha[frame_number], 1e-4, "alpha");
            frame_number++;
        }
        CHECK_CLOSE(pos.x, 7.0, 1e-5, "seven steps of 1 unit");
    }

    {
        example("9.9", "Same steps, any display rate");
        /* Ticks of 1/720 s: the 60 Hz step is 12 ticks. */
        const long dt = 12;
        const Vec2 gravity{ 0.0f, -units::GRAVITY };
        const float h = 1.0f / 60.0f;
        std::mt19937 rng(9);
        std::vector<long> random_frames;
        for (int i = 0; i < 400; ++i) random_frames.push_back(1 + static_cast<long>(rng() % 40));
        struct Display { const char* name; std::vector<long> frames; };
        std::vector<Display> displays = {
            { " 30 Hz", std::vector<long>(100, 24) },
            { "144 Hz", std::vector<long>(400, 5) },
            { "random", random_frames },
        };
        Body ref{ { 0.0f, 10.0f }, { 0.0f, 0.0f } };
        for (int i = 0; i < 60; ++i) integrate(ref, gravity, h);
        for (const Display& d : displays) {
            Body b{ { 0.0f, 10.0f }, { 0.0f, 0.0f } };
            long acc = 0;
            int steps = 0, frames = 0;
            for (long ft : d.frames) {
                if (steps == 60) break;
                ++frames;
                acc += ft;
                while (acc >= dt && steps < 60) {
                    integrate(b, gravity, h);
                    acc -= dt;
                    ++steps;
                }
            }
            const bool same = std::memcmp(&b, &ref, sizeof b) == 0;
            std::printf("%s display: %3d frames for 60 steps, y = %.5f m, bit-identical to 60 fps: %s\n",
                        d.name, frames, b.position.y, same ? "yes" : "no");
            CHECK(same, "fixed step gives the same bits");
        }
        CHECK_CLOSE(ref.position.y, 10.0 - 0.5 * 9.81 * 61.0 / 60.0, 2e-5, "60 Hz height");
    }

    {
        example("9.10", "Integer ticks conserve time; float seconds do not");
        const long dt = 100;                      /* 1 tick = 1/6000 s */
        const float dtf = 1.0f / 60.0f;
        std::mt19937 rng(2024);
        long real = 0, acc = 0, sim = 0, steps_i = 0;
        float realf = 0, accf = 0, simf = 0;
        long steps_f = 0;
        const int n = 100000;
        for (int i = 0; i < n; ++i) {
            const long frame = 60 + static_cast<long>(rng() % 121);   /* 10..30 ms */
            real += frame;
            acc += frame;
            while (acc >= dt) { acc -= dt; sim += dt; ++steps_i; }
            const float framef = static_cast<float>(frame) / 6000.0f;
            realf += framef;
            accf += framef;
            while (accf >= dtf) { accf -= dtf; simf += dtf; ++steps_f; }
        }
        const double real_s = real / 6000.0;
        std::printf("%d frames, %.3f s of real time\n", n, real_s);
        std::printf("ticks: sim + acc - real = %ld ticks exactly; %ld steps\n", sim + acc - real, steps_i);
        std::printf("float: real clock off by %+.3f s, sim clock off by %+.3f s, sim + acc - real = %+.3f s\n",
                    double(realf) - real_s, double(simf) - double(steps_f) / 60.0,
                    double(simf) + double(accf) - double(realf));
        CHECK(sim + acc == real, "time conserved exactly");
        CHECK(steps_i == real / dt, "steps = floor(real / dt)");
        CHECK(std::fabs(double(simf) + double(accf) - double(realf)) > 0.1, "float bookkeeping drifts");
        CHECK(std::fabs(double(simf) - double(steps_f) / 60.0) > 1.0, "float sim clock drifts by seconds");
    }

    /* --------------------------------------------------------------- 9.11 */
    {
        example("9.11", "Steps per frame as a Beatty sequence");
        /* 1 tick = 1/6000 s: dt = 100, a 50 Hz frame = 120, a 75 Hz frame = 80. */
        struct Case { const char* name; long frame; long p, q; };   /* r = p/q */
        const Case cases[] = { { "50 Hz", 120, 6, 5 }, { "75 Hz", 80, 4, 5 } };
        for (const Case& c : cases) {
            std::vector<int> loop = step_pattern(c.frame, 100, 50);
            bool match = true;
            std::vector<int> formula;
            for (long k = 0; k < 50; ++k) {
                int b = static_cast<int>((k + 1) * c.p / c.q - k * c.p / c.q);
                formula.push_back(b);
                match = match && b == loop[static_cast<std::size_t>(k)];
            }
            const int total = std::accumulate(loop.begin(), loop.end(), 0);
            std::printf("%s display, r = %ld/%ld: loop", c.name, c.p, c.q);
            print_ints(loop, 10);
            std::printf(" ...  formula");
            print_ints(formula, 10);
            std::printf(" ...  match: %s, %d steps in 50 frames\n", match ? "yes" : "no", total);
            CHECK(match, "loop equals floor((k+1)r) - floor(kr)");
            CHECK(total == 50 * c.p / c.q, "50 frames hold 50 r steps");
        }
    }

    {
        example("9.12", "The same sequence from Bresenham and a phase accumulator");
        /* Bresenham-style stepping of y along the line (0,0)-(50,60) */
        std::vector<int> floor_line, round_line;
        for (int k = 0; k < 10; ++k) {
            floor_line.push_back((60 * (k + 1)) / 50 - (60 * k) / 50);
            round_line.push_back((60 * (k + 1) + 25) / 50 - (60 * k + 25) / 50);
        }
        std::vector<int> loop0 = step_pattern(120, 100, 10, 0);
        std::vector<int> loop_half = step_pattern(120, 100, 10, 50);
        std::printf("line y = floor(1.2 x), increments:");
        print_ints(floor_line, 10);
        std::printf("\naccumulator starting at 0:        ");
        print_ints(loop0, 10);
        std::printf("\nline y = round(1.2 x), increments:");
        print_ints(round_line, 10);
        std::printf("\naccumulator starting at dt/2:     ");
        print_ints(loop_half, 10);
        std::printf("\n");
        CHECK(floor_line == loop0, "floor line = loop from 0");
        CHECK(round_line == loop_half, "rounded line = loop from dt/2");
    }

    {
        example("9.13", "Balance, average rate and a 59.94 Hz display");
        /* 1 tick = 1/60000 s: dt = 1000, a 59.94 Hz (60000/1001) frame = 1001. */
        const int n = 3000;
        std::vector<int> s = step_pattern(1001, 1000, n);
        const int total = std::accumulate(s.begin(), s.end(), 0);
        std::vector<int> doubles;
        for (int k = 0; k < n; ++k)
            if (s[static_cast<std::size_t>(k)] == 2) doubles.push_back(k + 1);
        std::printf("%d frames: %d steps; double-step frames:", n, total);
        print_ints(doubles, 10);
        std::printf("  (every %.4f s)\n", 1000 * 1001 / 60000.0);
        /* balance: all windows of the same length hold floor or ceil of w r steps */
        auto balanced = [](const std::vector<int>& seq) {
            for (std::size_t w = 1; w <= 60; ++w) {
                int lo = 1 << 30, hi = -1;
                for (std::size_t i = 0; i + w <= seq.size(); ++i) {
                    int sum = std::accumulate(seq.begin() + long(i), seq.begin() + long(i + w), 0);
                    lo = std::min(lo, sum);
                    hi = std::max(hi, sum);
                }
                if (hi - lo > 1) return false;
            }
            return true;
        };
        std::vector<int> s50 = step_pattern(120, 100, 200);
        std::vector<int> s5994(s.begin(), s.begin() + 2200);
        std::printf("window sums differ by at most 1 (w = 1..60): 50 Hz %s, 59.94 Hz %s\n",
                    balanced(s50) ? "yes" : "no", balanced(s5994) ? "yes" : "no");
        CHECK(total == (n * 1001) / 1000, "sum = floor(N r)");
        CHECK(doubles.size() == 3 && doubles[0] == 1000 && doubles[1] == 2000 && doubles[2] == 3000,
              "double step every 1000 frames");
        CHECK(balanced(s50) && balanced(s5994), "balanced words");
    }

    {
        example("9.14", "Choosing the step");
        const double pi = std::acos(-1.0);
        std::printf("rate    dt (ms)   omega_max = 2/dt   f_max      tunnel speed (0.5 m body)\n");
        const int rates[] = { 30, 60, 120, 240 };
        for (int f : rates) {
            const double dt = 1.0 / f, w = 2.0 / dt;
            std::printf("%3d Hz  %7.3f   %7.1f rad/s      %5.1f Hz   %5.1f m/s\n", f, dt * 1000, w,
                        w / (2 * pi), 0.5 / dt);
        }
        CHECK_CLOSE(2.0 * 60, 120.0, 1e-12, "omega_max at 60 Hz");
        CHECK_CLOSE(120.0 / (2 * pi), 19.0986, 1e-5, "19.1 Hz");
        CHECK_CLOSE(0.5 * 60, 30.0, 1e-12, "tunnel speed at 60 Hz");
    }

    {
        example("9.15", "Semi-implicit Euler inside the step");
        auto energy = [](double x, double v) { return 0.5 * (v * v + x * x); };   /* omega = 1 */
        const double h = 0.1;
        double xe = 1, ve = 0, xs = 1, vs = 0, max_s = 0;
        for (int i = 0; i < 1000; ++i) {
            const double xo = xe;                 /* explicit: both from old state */
            xe += h * ve;
            ve -= h * xo;
            vs -= h * xs;                         /* semi-implicit: v first, then x with new v */
            xs += h * vs;
            max_s = std::max(max_s, std::fabs(energy(xs, vs) / 0.5 - 1));
        }
        const double err_e = energy(xe, ve) / 0.5 - 1;
        auto rho = [](double hw) {   /* spectral radius of [[1 - hw^2, h],[-h w^2, 1]] */
            const double t = 2 - hw * hw, disc = t * t / 4 - 1;
            if (disc <= 0) return 1.0;
            return std::fabs(t / 2) + std::sqrt(disc);
        };
        std::printf("omega = 1, h = 0.1, 1000 steps: relative energy error\n");
        std::printf("  explicit Euler:      %.2e   (closed form (1 + h^2)^1000 - 1 = %.2e)\n", err_e,
                    std::pow(1.01, 1000) - 1);
        std::printf("  semi-implicit Euler: max %.2e   (bound h/(2 - h) = %.2e)\n", max_s, h / (2 - h));
        std::printf("spectral radius, semi-implicit: h*omega = 1.9: %.6f   h*omega = 2.1: %.6f\n", rho(1.9),
                    rho(2.1));
        std::printf("spectral radius, explicit: h*omega = 0.01: %.6f\n", std::sqrt(1 + 0.01 * 0.01));
        CHECK_CLOSE(err_e, std::pow(1.01, 1000) - 1, 1e-9, "explicit energy grows as (1+h^2)^n");
        CHECK(max_s <= h / (2 - h) + 1e-12 && max_s > 0.05, "semi-implicit error within the band");
        CHECK_CLOSE(rho(2.1), 1.877328, 1e-6, "unstable beyond h omega = 2");
        CHECK_CLOSE(rho(1.9), 1.0, 1e-15, "stable below h omega = 2");
        /* independent check of rho(2.1): power iteration on the matrix */
        {
            double x = 1, v = 0.3, prev_norm = 1, ratio = 0;
            for (int i = 0; i < 200; ++i) {
                v -= 2.1 * 2.1 * x;      /* h = 1, omega = 2.1 */
                x += v;
                const double nrm = std::hypot(x, v);
                ratio = nrm / prev_norm;
                x /= nrm;
                v /= nrm;
                prev_norm = 1;
            }
            CHECK_CLOSE(ratio, 1.877328, 1e-6, "power iteration agrees");
        }
    }

    /* --------------------------------------------------------------- 9.16 */
    LoopResult judder = run_loop(std::vector<long>(50, 120), 100, 0.01);
    {
        example("9.16", "A 60 Hz simulation on a 50 Hz display");
        const LoopResult& r = judder;
        std::printf("steps per frame:");
        print_ints(r.steps, 10);
        std::printf(" ...  (%d steps in 1 s)\n", std::accumulate(r.steps.begin(), r.steps.end(), 0));
        std::vector<double> d_all;
        double last = 0;
        for (double x : r.shown_raw) { d_all.push_back(x - last); last = x; }
        std::printf("shown displacement per frame (units):");
        for (int k = 0; k < 10; ++k) std::printf(" %.0f", d_all[static_cast<std::size_t>(k)]);
        std::printf(" ...\n");
        const double sd_all = stddev(d_all), sd_skip = stddev(diffs(r.shown_raw, 1));
        std::printf("stddev of displacement: %.4f over all 50 frames, %.4f over frames 3..50\n", sd_all,
                    sd_skip);
        CHECK(std::accumulate(r.steps.begin(), r.steps.end(), 0) == 60, "60 steps in 1 s");
        CHECK(r.sim_ticks + r.acc == r.real_ticks, "time conserved");
        CHECK_CLOSE(sd_all, 0.4, 1e-12, "stddev of 1 1 1 1 2 is 0.4");
        CHECK_CLOSE(sd_skip, 0.4061, 5e-5, "companion's 0.4061");
        /* second method for 0.4061: 48 values, ten 2s */
        {
            double m = (38 + 20) / 48.0, var = (38 * (1 - m) * (1 - m) + 10 * (2 - m) * (2 - m)) / 48.0;
            CHECK_CLOSE(sd_skip, std::sqrt(var), 1e-12, "48-sample stddev by hand");
        }
    }

    {
        example("9.17", "The judder spectrum");
        const LoopResult& r = judder;
        std::printf("DFT of steps per frame over 1 s (bin k = k Hz):");
        std::vector<int> lines;
        for (int k = 1; k <= 25; ++k) {
            const double m = dft_mag(r.steps, k);
            if (m > 1e-6) {
                lines.push_back(k);
                std::printf("  %d Hz |S| = %.3f", k, m);
                CHECK_CLOSE(m, 10.0, 1e-9, "line height 50/5 * 1");
            }
        }
        std::printf("\nharmonics of 60 Hz seen at 50 Hz:");
        for (int m = 1; m <= 5; ++m) std::printf("  %d -> %d", 60 * m, alias_hz(60 * m, 50));
        std::printf("\n");
        CHECK(lines == std::vector<int>({ 10, 20 }), "lines at 10 and 20 Hz");
        CHECK(alias_hz(60, 50) == 10 && alias_hz(120, 50) == 20 && alias_hz(300, 50) == 0, "aliases");
    }

    /* --------------------------------------------------------------- 9.18 */
    {
        example("9.18", "Interpolation removes judder");
        const LoopResult& r = judder;
        std::printf("interpolated displacement per frame:");
        for (int k = 2; k < 10; ++k)
            std::printf(" %.3f", r.shown_interp[static_cast<std::size_t>(k)] - r.shown_interp[static_cast<std::size_t>(k - 1)]);
        const double sd_int = stddev(diffs(r.shown_interp, 1));
        std::printf(" ...\nstddev: %.4f (no interpolation) vs %.2e (interpolated)\n",
                    stddev(diffs(r.shown_raw, 1)), sd_int);
        CHECK(sd_int < 1e-12, "interpolated motion is uniform");
        CHECK_CLOSE(r.shown_interp[10] - r.shown_interp[9], 1.2, 1e-12, "1.2 units per frame");
    }

    {
        example("9.19", "The interpolated state is the state at real - dt");
        std::mt19937 rng(19);
        std::vector<long> frames;
        for (int i = 0; i < 20000; ++i) frames.push_back(1 + static_cast<long>(rng() % 300));
        const double speed = 0.01;
        LoopResult r = run_loop(frames, 100, speed);
        long real = 0;
        double worst = 0;
        int checked = 0;
        for (std::size_t i = 0; i < frames.size(); ++i) {
            real += frames[i];
            if (real < 100) continue;                    /* before the first step */
            const double want = speed * static_cast<double>(real - 100);
            worst = std::max(worst, std::fabs(r.shown_interp[i] - want));
            ++checked;
        }
        std::printf("%d frames of 1..300 ticks: |shown - x(real - dt)| < 1e-9 on every frame: %s\n",
                    checked, worst < 1e-9 ? "yes" : "no");
        CHECK(worst < 1e-9, "displayed time is real - dt");
    }

    {
        example("9.20", "What not to interpolate");
        auto lerp_angle = [](double a, double b, double t) {
            double d = std::remainder(b - a, 360.0);       /* shortest signed arc in (-180, 180] */
            double r = std::fmod(a + d * t, 360.0);
            return r < 0 ? r + 360.0 : r;
        };
        const double naive = 350.0 + (10.0 - 350.0) * 0.5;
        std::printf("heading 350 -> 10 deg, alpha 0.5: naive lerp %.1f deg, shortest arc %.1f deg\n", naive,
                    lerp_angle(350, 10, 0.5));
        /* teleport from x = 0 to x = 100 inside one step */
        double prev = 0, cur = 100;
        std::printf("teleport 0 -> 100, alpha 0.25: lerp shows %.1f; with prev reset to cur: %.1f\n",
                    prev + (cur - prev) * 0.25, cur + (cur - cur) * 0.25);
        CHECK_CLOSE(naive, 180.0, 1e-12, "naive lerp goes the long way");
        CHECK_CLOSE(lerp_angle(350, 10, 0.5), 0.0, 1e-12, "short arc");
        CHECK_CLOSE(lerp_angle(10, 350, 0.25), 5.0, 1e-12, "short arc backwards");
    }

    /* --------------------------------------------------------------- 9.21 */
    {
        example("9.21", "One step of latency");
        const int rates[] = { 30, 60, 120 };
        for (int f : rates)
            std::printf("%3d Hz simulation: interpolation delay %6.3f ms; a 6 m/s ball is drawn %.3f m behind\n",
                        f, 1000.0 / f, 6.0 / f);
        /* measure on a 50 Hz display: lag in ticks = (true - shown) / speed */
        const LoopResult& r = judder;
        bool all = true;
        for (std::size_t i = 1; i < r.shown_interp.size(); ++i) {
            const double true_x = 0.01 * 120.0 * static_cast<double>(i + 1);
            all = all && std::fabs((true_x - r.shown_interp[i]) / 0.01 - 100.0) < 1e-9;
        }
        std::printf("measured on the 50 Hz run: lag = 100 ticks (16.667 ms) on every frame: %s\n",
                    all ? "yes" : "no");
        CHECK(all, "constant one-step lag");
        CHECK_CLOSE(6.0 / 60, 0.1, 1e-15, "0.1 m behind at 60 Hz");
    }

    {
        example("9.22", "Extrapolation overshoots a wall");
        /* 1 tick = 1/6000 s; ball at 6 m/s toward a wall at x = 1.05; 50 Hz display */
        const long dt = 100;
        const double h = 1.0 / 60, wall = 1.05;
        double x = 0, v = 6, px = 0;
        long acc = 0;
        double max_extra = 0, max_inter = 0;
        int first_over = -1;
        for (int f = 0; f < 30; ++f) {
            acc += 120;
            while (acc >= dt) {
                px = x;
                double nx = x + v * h;
                if (nx > wall) { nx = 2 * wall - nx; v = -v; }    /* reflect */
                x = nx;
                acc -= dt;
            }
            const double alpha = static_cast<double>(acc) / dt;
            const double extra = x + v * h * alpha;
            const double inter = px + (x - px) * alpha;
            if (extra > wall && first_over < 0) first_over = f + 1;
            max_extra = std::max(max_extra, extra);
            max_inter = std::max(max_inter, inter);
        }
        std::printf("max drawn x: extrapolated %.3f m, interpolated %.3f m (wall at %.2f m)\n", max_extra,
                    max_inter, wall);
        std::printf("extrapolation first draws the ball inside the wall on frame %d; deepest %.3f m\n",
                    first_over, max_extra - wall);
        CHECK(max_extra > wall && max_extra - wall <= 6 * h + 1e-12, "overshoot within v dt");
        CHECK(max_inter <= wall + 1e-12, "interpolation stays in bounds");
    }

    /* --------------------------------------------------------------- 9.23 */
    {
        example("9.23", "The spiral of death");
        /* render costs 1 dt; each step costs 1.2 dt (dt = 100 ticks) */
        long acc = 0;
        int steps = 1;
        std::vector<int> unclamped;
        for (int f = 0; f < 12; ++f) {
            acc += 100 + 120 * steps;
            steps = static_cast<int>(acc / 100);
            acc %= 100;
            unclamped.push_back(steps);
        }
        std::printf("step cost 1.2 dt, steps per frame:");
        print_ints(unclamped, 12);
        std::printf("\nratio of the last two: %.3f; the map n -> 1 + 1.2 n has slope 1.2\n",
                    double(unclamped[11]) / unclamped[10]);
        CHECK(unclamped == std::vector<int>({ 2, 3, 5, 7, 9, 12, 15, 19, 24, 30, 37, 45 }), "growth");
        CHECK_CLOSE(double(unclamped[11]) / unclamped[10], 1.2, 0.02, "ratio tends to 1.2");
    }

    {
        example("9.24", "A stable loop: step cost 0.5 dt");
        long acc = 0;
        int steps = 1;
        std::vector<int> seq;
        for (int f = 0; f < 12; ++f) {
            acc += 100 + 50 * steps;
            steps = static_cast<int>(acc / 100);
            acc %= 100;
            seq.push_back(steps);
        }
        std::printf("step cost 0.5 dt, steps per frame:");
        print_ints(seq, 12);
        std::printf("\nfixed point n* = (R/dt) / (1 - c/dt) = %.1f\n", 1.0 / (1 - 0.5));
        CHECK(seq.back() == 2 && seq[10] == 2, "settles at 2");
    }

    {
        example("9.25", "Clamping the frame time");
        long acc = 0;
        int steps = 1;
        std::vector<int> clamped;
        long sim = 0, real = 0;
        for (int f = 0; f < 1200; ++f) {
            const long cost = 100 + 120 * steps;            /* real duration of the frame */
            const long frame = std::min<long>(cost, 250);   /* clamp to 2.5 dt */
            real += cost;
            acc += frame;
            steps = static_cast<int>(acc / 100);
            acc %= 100;
            sim += 100L * steps;
            if (f < 12) clamped.push_back(steps);
        }
        std::printf("frame time clamped to 2.5 dt, steps per frame:");
        print_ints(clamped, 12);
        std::printf("\ngame time / real time = %.3f (slow motion, not a freeze)\n", double(sim) / double(real));
        CHECK(clamped == std::vector<int>({ 2, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2 }), "bounded");
        CHECK_CLOSE(double(sim) / double(real), 250.0 / 400.0, 1e-3, "speed 2.5 dt per 4 dt");
    }

    /* --------------------------------------------------------------- 9.26 */
    {
        example("9.26", "Float spacing grows with magnitude");
        std::printf("float: %d significand bits, epsilon %.3e\n", std::numeric_limits<float>::digits,
                    double(std::numeric_limits<float>::epsilon()));
        const float xs[] = { 1.0f, 60.0f, 3600.0f, 16384.0f, 86400.0f };
        for (float x : xs)
            std::printf("  spacing at t = %7.0f s: %.3e s\n", double(x), ulp_f(x));
        const double ulp3600 = ulp_f(3600.0f);
        std::printf("1/60 s at t = 3600 s is %.4f spacings\n", (1.0 / 60) / ulp3600);
        CHECK(std::numeric_limits<float>::digits == 24, "24-bit significand");
        CHECK(ulp3600 == std::ldexp(1.0, -12), "spacing 2^-12 at 3600 s");
        CHECK(ulp_f(16384.0f) == std::ldexp(1.0, -9), "spacing 2^-9 at 2^14 s");
        CHECK(ulp_f(1.0f) == double(std::numeric_limits<float>::epsilon()), "epsilon is the spacing at 1");
    }

    {
        example("9.27", "One hour of t += 1/60");
        float tf = 0;
        double td = 0;
        for (int i = 0; i < 216000; ++i) {
            tf += 1.0f / 60.0f;
            td += 1.0 / 60.0;
        }
        const long ticks = 216000L * 100;
        std::printf("float t = %.3f s (error %.3f s), double error %.2e s, ticks: %ld / 6000 = %.3f s\n",
                    double(tf), double(tf) - 3600.0, td - 3600.0, ticks, ticks / 6000.0);
        /* second method: inside a binade every add advances t by a whole number of ulps */
        const double a = double(1.0f / 60.0f);
        std::printf("per-add rounding in the last binades:\n");
        double model_t = 0;
        const int target = 216000;
        int done = 0;
        float t = 0;
        while (done < target) {
            /* step with real float adds until t reaches 1 (tiny binades) */
            if (t < 1.0f) { t += 1.0f / 60.0f; ++done; continue; }
            const double u = ulp_f(t);
            const double inc = std::nearbyint(a / u) * u;
            const double top = std::ldexp(1.0, std::ilogb(t) + 1);
            /* adds that stay inside the binade */
            long k = static_cast<long>(std::floor((top - double(t) - u / 2) / inc));
            k = std::max(0L, std::min<long>(k, target - done));
            if (top >= 512)
                std::printf("  [%4.0f, %4.0f): spacing %.3e s, each add moves %3.0f spacings = %.6f s (%+.2e)\n",
                            top / 2, top, u, inc / u, inc, inc - 1.0 / 60);
            t = static_cast<float>(double(t) + double(k) * inc);
            done += static_cast<int>(k);
            if (done < target) { t += 1.0f / 60.0f; ++done; }    /* the add that crosses */
        }
        model_t = double(t);
        std::printf("binade-by-binade model: t = %.3f s\n", model_t);
        CHECK_CLOSE(double(tf) - 3600.0, -2.793, 5e-4, "float clock error after 1 h");
        CHECK_CLOSE(td - 3600.0, 1.82e-8, 0.01e-8, "double error after 1 h");
        CHECK_CLOSE(model_t, double(tf), 1e-3, "binade model reproduces the drift");
        CHECK(ticks / 6000.0 == 3600.0, "ticks exact");
    }

    {
        example("9.28", "Integer clock, float deltas");
        const nanoseconds frame{ 16666667 };
        const auto year = duration_cast<nanoseconds>(duration<double>(365.25 * 86400.0));
        FakeClock::set(year);
        BasicClock<FakeClock> clock;
        FakeClock::advance(frame);
        const float d = clock.restart();
        const float t_float = static_cast<float>(duration<double>(year).count());
        const double years = static_cast<double>(std::numeric_limits<std::int64_t>::max()) /
                             (365.25 * 86400.0 * 1e9);
        std::printf("after 1 year: delta from the int64 ns clock = %.6f ms\n", double(d) * 1000.0);
        std::printf("float seconds at 1 year: spacing %.3f s\n", ulp_f(t_float));
        std::printf("int64 nanoseconds overflow after %.1f years; steady_clock::duration is nanoseconds: %s\n",
                    years, std::is_same_v<steady_clock::duration, nanoseconds> ? "yes" : "no");
        CHECK(d == static_cast<float>(16666667e-9), "delta exact to float rounding");
        CHECK(ulp_f(t_float) == 2.0, "float spacing 2 s at 3.16e7 s");
        CHECK_CLOSE(years, 292.27, 1e-4, "292 years");
        CHECK((std::is_same_v<steady_clock::duration, nanoseconds>), "libstdc++ steady_clock ns");
    }

    /* --------------------------------------------------------------- 9.29 */
    {
        example("9.29", "A loop that takes its clock as a template parameter");
        FakeClock::set(seconds(0));
        const nanoseconds step{ 16666667 }, max_frame{ 250000000 };
        FixedLoop<FakeClock> loop(step, max_frame);
        CountingSim sim;
        std::mt19937 rng(29);
        nanoseconds real{ 0 };
        int hitches = 0, max_steps = 0;
        bool ok = true;
        const int n = 10000;
        for (int i = 0; i < n; ++i) {
            const unsigned u = rng();
            nanoseconds ft = microseconds(5000 + u % 30000);       /* 5..35 ms */
            if (u % 500 == 0) { ft = milliseconds(800); ++hitches; } /* a hitch */
            FakeClock::advance(ft);
            real += ft;
            const int k = loop.frame(sim);
            max_steps = std::max(max_steps, k);
            ok = ok && loop.sim_time() + loop.accumulator() + loop.dropped() == real;
            ok = ok && loop.alpha() >= 0.0 && loop.alpha() < 1.0;
            ok = ok && k <= max_frame / step + 1;
        }
        std::printf("%d frames, %d hitches of 800 ms: invariants held on every frame: %s\n", n, hitches,
                    ok ? "yes" : "no");
        std::printf("most steps in one frame: %d (bound: max_frame / step = %lld, +1 for the carry)\n", max_steps,
                    static_cast<long long>(max_frame / step));
        std::printf("dropped %.3f s; steps run %ld = sim time / step\n",
                    duration<double>(loop.dropped()).count(), sim.steps);
        CHECK(ok, "conservation, alpha range and step bound");
        CHECK(sim.steps == loop.sim_time() / step, "steps count");
        CHECK(loop.dropped() == hitches * (milliseconds(800) - max_frame), "dropped = hitches x 550 ms");
    }

    {
        example("9.30", "Bit-identical replays need a fixed step");
        const Vec2 gravity{ 0.0f, -units::GRAVITY };
        /* two frame-time sequences covering the same 1 s: 60 x 1/60 and 40 x 1/40 */
        auto fixed = [&](int display_hz) {
            Body b{ { 0.0f, 10.0f }, { 2.0f, 0.0f } };
            long acc = 0;               /* ticks of 1/720 s */
            const long frame = 720 / display_hz;
            for (int f = 0; f < display_hz; ++f) {
                acc += frame;
                while (acc >= 12) { integrate(b, gravity, 1.0f / 60.0f); acc -= 12; }
            }
            return b;
        };
        auto variable = [&](int display_hz) {
            Body b{ { 0.0f, 10.0f }, { 2.0f, 0.0f } };
            for (int f = 0; f < display_hz; ++f) integrate(b, gravity, 1.0f / static_cast<float>(display_hz));
            return b;
        };
        const Body f60 = fixed(60), f40 = fixed(40), v60 = variable(60), v40 = variable(40);
        std::printf("fixed step,    60 Hz display: hash %016llx  y = %.6f\n",
                    static_cast<unsigned long long>(hash_body(f60)), f60.position.y);
        std::printf("fixed step,    40 Hz display: hash %016llx  y = %.6f\n",
                    static_cast<unsigned long long>(hash_body(f40)), f40.position.y);
        std::printf("variable step, 60 Hz display: hash %016llx  y = %.6f\n",
                    static_cast<unsigned long long>(hash_body(v60)), v60.position.y);
        std::printf("variable step, 40 Hz display: hash %016llx  y = %.6f\n",
                    static_cast<unsigned long long>(hash_body(v40)), v40.position.y);
        CHECK(hash_body(f60) == hash_body(f40), "fixed step: same bits");
        CHECK(hash_body(v60) != hash_body(v40), "variable step: different bits");
        CHECK(std::memcmp(&f60, &v60, sizeof f60) == 0, "fixed at 60 = variable at 60");
        CHECK_CLOSE(v40.position.y, 10.0 - 0.5 * 9.81 * (1 + 1.0 / 40), 2e-5, "closed form at 40 Hz");
        /* the FNV-1a constants: hash of the empty input is the offset basis */
        CHECK(fnv1a(nullptr, 0) == 0xcbf29ce484222325ULL, "FNV offset basis");
        CHECK(fnv1a("a", 1) == 0xaf63dc4c8601ec8cULL, "FNV-1a('a') test vector");
    }

    /* ================================================== Exercise answers */
    std::printf("\n--- Exercise answers\n");
    {
        /* 9.3 */
        CHECK(duration_cast<milliseconds>(nanoseconds(16999999)).count() == 16, "cast truncates");
        CHECK(round<milliseconds>(nanoseconds(16999999)).count() == 17, "round");
        CHECK(ceil<milliseconds>(nanoseconds(16999999)).count() == 17, "ceil");
        CHECK(floor<milliseconds>(nanoseconds(-16999999)).count() == -17, "floor of negative");
        CHECK(duration_cast<milliseconds>(nanoseconds(-16999999)).count() == -16, "cast toward zero");
        /* 9.4 */
        CHECK((std::is_convertible_v<seconds, milliseconds>), "s -> ms implicit");
        CHECK((!std::is_convertible_v<milliseconds, seconds>), "ms -> s not implicit");
        CHECK((std::is_convertible_v<milliseconds, duration<double>>), "ms -> double s implicit");
        CHECK(milliseconds(seconds(2)).count() == 2000 && duration<double>(milliseconds(2500)).count() == 2.5,
              "values");
        /* 9.5: error g h / 2 < 1 cm */
        const double hmax = 0.01 / (9.81 / 2);
        const int fmin = static_cast<int>(std::ceil(1 / hmax));
        std::printf("9.5: frame rate for < 1 cm error: %d Hz\n", fmin);
        CHECK(fmin == 491, "491 Hz");
        CHECK(9.81 / 2 / 491 < 0.01 && 9.81 / 2 / 490 > 0.01, "490 not enough");
        /* 9.6 */
        CHECK_CLOSE(0.4 * 60, 24.0, 1e-12, "24 m/s");
        /* 9.7: 20 ms frames */
        LoopResult r = run_loop({ 120, 120, 120 }, 100, 1.0);
        CHECK(r.steps == std::vector<int>({ 1, 1, 1 }) && r.acc == 60, "steps 1 1 1, acc 60 ticks");
        /* 9.8: while (acc > dt) with frames of exactly dt */
        {
            long acc = 0;
            std::vector<int> s;
            for (int f = 0; f < 5; ++f) {
                acc += 100;
                int k = 0;
                while (acc > 100) { acc -= 100; ++k; }
                s.push_back(k);
            }
            std::printf("9.8: '>' instead of '>=': steps");
            print_ints(s, 5);
            std::printf(", alpha stuck at %.1f\n", acc / 100.0);
            CHECK(s == std::vector<int>({ 0, 1, 1, 1, 1 }) && acc == 100, "one step behind forever");
        }
        /* 9.9: 144 Hz in 1/720 s ticks: dt 12, frame 5 */
        std::vector<int> p144 = step_pattern(5, 12, 24);
        std::printf("9.9: 144 Hz pattern:");
        print_ints(p144, 12);
        std::printf("\n");
        CHECK(std::vector<int>(p144.begin(), p144.begin() + 12) ==
                  std::vector<int>({ 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1 }), "144 Hz pattern");
        CHECK(std::accumulate(p144.begin(), p144.begin() + 12, 0) == 5, "5 per 12");
        /* 9.10 */
        CHECK_CLOSE(1000 * 1001 / 60000.0, 16.6833, 1e-4, "16.683 s");
        /* 9.11 */
        CHECK_CLOSE(2.0 * 120, 240.0, 1e-12, "240 rad/s");
        CHECK_CLOSE(240.0 / (2 * std::acos(-1.0)), 38.197, 1e-4, "38.2 Hz");
        /* 9.12 */
        CHECK_CLOSE(std::pow(1.01, 1000), 20959.16, 1e-5, "(1.01)^1000");
        /* 9.13: 144 Hz judder lines, one second = 144 frames */
        {
            std::vector<int> s = step_pattern(5, 12, 144);
            std::vector<int> lines;
            for (int k = 1; k <= 72; ++k)
                if (dft_mag(s, k) > 1e-6) lines.push_back(k);
            std::printf("9.13: 144 Hz judder lines (Hz):");
            print_ints(lines, lines.size());
            std::printf("\n");
            CHECK(lines == std::vector<int>({ 12, 24, 36, 48, 60, 72 }), "multiples of 12 Hz");
            CHECK(alias_hz(60, 144) == 60 && alias_hz(120, 144) == 24 && alias_hz(240, 144) == 48 &&
                      alias_hz(300, 144) == 12 && alias_hz(180, 144) == 36 && alias_hz(360, 144) == 72,
                  "aliases of 60 Hz harmonics");
        }
        /* 9.14: jitter around exactly dt */
        {
            std::vector<long> jit;
            for (int i = 0; i < 8; ++i) jit.push_back(i % 2 ? 101 : 99);
            LoopResult a = run_loop(jit, 100, 1.0, 0), b = run_loop(jit, 100, 1.0, 50);
            std::printf("9.14: jittered 60 Hz frames, acc from 0:");
            print_ints(a.steps, 8);
            std::printf("  from dt/2:");
            print_ints(b.steps, 8);
            std::printf("\n");
            CHECK(a.steps == std::vector<int>({ 0, 2, 0, 2, 0, 2, 0, 2 }), "0 2 0 2");
            CHECK(b.steps == std::vector<int>(8, 1), "all ones from dt/2");
        }
        /* 9.15: render x for frame 4 of the course demo */
        CHECK_CLOSE(3.0 + 1.0 * 0.98, 3.98, 1e-12, "frame 4 render x");
        /* 9.17 */
        CHECK_CLOSE(1000.0 / 30, 33.333, 1e-3, "33.3 ms");
        CHECK_CLOSE(6.0 / 30, 0.2, 1e-15, "0.2 m");
        /* 9.19: c = 0.8 dt */
        {
            long acc = 0;
            int steps = 1;
            std::vector<int> seq;
            for (int f = 0; f < 40; ++f) {
                acc += 100 + 80 * steps;
                steps = static_cast<int>(acc / 100);
                acc %= 100;
                seq.push_back(steps);
            }
            std::printf("9.19: step cost 0.8 dt:");
            print_ints(seq, 16);
            std::printf(" ... mean of last 20: %.2f\n",
                        std::accumulate(seq.end() - 20, seq.end(), 0) / 20.0);
            CHECK_CLOSE(std::accumulate(seq.end() - 20, seq.end(), 0) / 20.0, 5.0, 0.1, "settles near 5");
            CHECK_CLOSE(1.0 / (1 - 0.8), 5.0, 1e-12, "fixed point 5");
        }
        /* 9.21 */
        CHECK(ulp_f(std::nextafter(16384.0f, 0.0f)) == std::ldexp(1.0, -10), "0.977 ms below 2^14");
        CHECK_CLOSE(16384.0 / 3600, 4.551, 1e-3, "4.55 h");
        /* 9.22: when does t += 1/60 stop advancing? */
        {
            const float a = 1.0f / 60.0f;
            const float t19 = 524288.0f, t18 = 262144.0f;
            std::printf("9.22: t = 2^18: t + 1/60 - t = %.5f; t = 2^19: %.5f\n", double((t18 + a) - t18),
                        double((t19 + a) - t19));
            CHECK((t19 + a) == t19, "frozen at 2^19 s");
            CHECK(double((t18 + a) - t18) == 0.03125, "advances 1/32 s at 2^18");
            CHECK(ulp_f(std::nextafter(t19, 0.0f)) == 0.03125, "spacing just below 2^19");
            CHECK_CLOSE(524288.0 / 86400, 6.068, 1e-3, "6.07 days");
            CHECK_CLOSE(0.03125 / (1.0 / 60), 1.875, 1e-12, "runs 1.875 x fast");
        }
    }

    return book_finish(9);
}
