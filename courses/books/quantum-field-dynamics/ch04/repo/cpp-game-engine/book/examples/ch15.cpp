/* ============================================================================
 * ch15.cpp - Chapter 15, The Mini Game: the engine in one loop, determinism,
 * replays and divergence.
 *
 * Reuses the course's code (Asteroid, run_mini_game, IRenderer,
 * ConsoleRenderer, World, movement_system, EventBus, ArenaAllocator,
 * ThreadPool, ...) by including main.cpp with its main renamed. Every
 * number the chapter quotes is printed here and checked against an
 * independent value. Deterministic: seeded RNGs, no timings, no addresses.
 *
 * Build (see the Makefile's book-check target):
 *   g++ -std=c++20 -Wall -Wextra -pedantic -O1 -g -pthread \
 *       -fsanitize=address,undefined -fno-sanitize-recover=undefined ch15.cpp
 * ========================================================================== */
#include <cfloat>
#include <cinttypes>
#include <cstring>
#include <deque>
#include <limits>
#include <map>
#include <sstream>

#include "book_check.h"

#define main course_main
#include "../../main.cpp"
#undef main

namespace {

constexpr int kW = 24;                     /* the course's field: 24 x 7 */
constexpr int kH = 7;
const std::string kCourseScript = "..add.dda.aa";               /* 12 frames */
const std::string kLongScript = "..add.dda.aa..dd.aaa.d..ad";   /* 26 frames */

/* ---------------------------------------------------------------------------
 * CoutCapture: RAII redirection of std::cout into a string (Chapter 2's
 * idea applied to a stream buffer). buf_ is declared before old_, so it is
 * constructed first and destroyed last ([class.base.init]).
 * ------------------------------------------------------------------------- */
class CoutCapture {
public:
    CoutCapture() : old_(std::cout.rdbuf(buf_.rdbuf())) {}
    ~CoutCapture() { std::cout.rdbuf(old_); }
    CoutCapture(const CoutCapture&) = delete;
    CoutCapture& operator=(const CoutCapture&) = delete;
    std::string str() const { return buf_.str(); }

private:
    std::ostringstream buf_;
    std::streambuf* old_;
};

/* ---------------------------------------------------------------------------
 * The mini game as a pure step function of (state, input, rng).
 * ------------------------------------------------------------------------- */
struct GameState {
    int player_x = kW / 2;
    std::vector<Asteroid> asteroids;
    int dodged = 0;
    int hits = 0;
};

/* Three ways to turn one 32-bit engine output into a column 0..23. */
struct ModuloColumn {                       /* portable, tiny bias        */
    int operator()(std::mt19937& g) const { return static_cast<int>(g() % kW); }
};
struct LibraryColumn {                      /* what the course does       */
    std::uniform_int_distribution<int> d{ 0, kW - 1 };
    int operator()(std::mt19937& g) { return d(g); }
};
struct LemireColumn {                       /* multiply-shift + rejection */
    int operator()(std::mt19937& g) const
    {
        const std::uint64_t range = kW;
        std::uint64_t product = static_cast<std::uint32_t>(g()) * range;
        std::uint32_t low = static_cast<std::uint32_t>(product);
        if (low < range) {
            const std::uint32_t threshold = (0u - static_cast<std::uint32_t>(kW)) % kW;
            while (low < threshold) {
                product = static_cast<std::uint32_t>(g()) * range;
                low = static_cast<std::uint32_t>(product);
            }
        }
        return static_cast<int>(product >> 32);
    }
};

/* One frame, in the course's order: input, spawn, fall, collide. */
template <typename Column>
void step(GameState& s, char key, std::size_t frame, std::mt19937& rng, Column& column)
{
    if (key == 'a') s.player_x = std::max(0, s.player_x - 2);
    if (key == 'd') s.player_x = std::min(kW - 1, s.player_x + 2);
    if (frame % 2 == 0) s.asteroids.push_back({ column(rng), 0 });
    for (Asteroid& a : s.asteroids) a.y += 1;
    std::vector<Asteroid> survivors;
    for (const Asteroid& a : s.asteroids) {
        if (a.y == kH - 1 && a.x == s.player_x) s.hits++;
        else if (a.y >= kH) s.dodged++;
        else survivors.push_back(a);
    }
    s.asteroids = std::move(survivors);
}

/* The same rules with the input read AFTER the collision test. */
template <typename Column>
void step_input_last(GameState& s, char key, std::size_t frame, std::mt19937& rng, Column& column)
{
    if (frame % 2 == 0) s.asteroids.push_back({ column(rng), 0 });
    for (Asteroid& a : s.asteroids) a.y += 1;
    std::vector<Asteroid> survivors;
    for (const Asteroid& a : s.asteroids) {
        if (a.y == kH - 1 && a.x == s.player_x) s.hits++;
        else if (a.y >= kH) s.dodged++;
        else survivors.push_back(a);
    }
    s.asteroids = std::move(survivors);
    if (key == 'a') s.player_x = std::max(0, s.player_x - 2);
    if (key == 'd') s.player_x = std::min(kW - 1, s.player_x + 2);
}

/* FNV-1a, 64-bit: offset basis 0xcbf29ce484222325, prime 0x100000001b3. */
constexpr std::uint64_t kFnvBasis = 14695981039346656037ull;
constexpr std::uint64_t kFnvPrime = 1099511628211ull;

std::uint64_t fnv1a_bytes(const std::string& bytes)
{
    std::uint64_t h = kFnvBasis;
    for (unsigned char c : bytes) {
        h ^= c;
        h *= kFnvPrime;
    }
    return h;
}

class StateHasher {
public:
    void mix(std::int64_t v)                /* 8 bytes, little-endian, always */
    {
        for (int i = 0; i < 8; ++i) {
            h_ ^= static_cast<std::uint64_t>(v >> (8 * i)) & 0xffu;
            h_ *= kFnvPrime;
        }
    }
    std::uint64_t value() const { return h_; }

private:
    std::uint64_t h_ = kFnvBasis;
};

std::uint64_t hash_state(const GameState& s)
{
    StateHasher h;
    h.mix(s.player_x);
    h.mix(s.dodged);
    h.mix(s.hits);
    for (const Asteroid& a : s.asteroids) {
        h.mix(a.x);
        h.mix(a.y);
    }
    return h.value();
}

template <typename Column = ModuloColumn>
std::vector<std::uint64_t> replay(const std::string& input, unsigned seed, GameState* final_state = nullptr)
{
    GameState s;
    std::mt19937 rng(seed);
    Column column;
    std::vector<std::uint64_t> hashes;
    for (std::size_t f = 0; f < input.size(); ++f) {
        step(s, input[f], f, rng, column);
        hashes.push_back(hash_state(s));
    }
    if (final_state) *final_state = s;
    return hashes;
}

/* Index of the first differing hash, or the length if none differ. */
std::size_t first_mismatch(const std::vector<std::uint64_t>& a, const std::vector<std::uint64_t>& b)
{
    std::size_t i = 0;
    while (i < a.size() && i < b.size() && a[i] == b[i]) ++i;
    return i;
}

/* Draw a state exactly as run_mini_game draws its frames. */
void render(const GameState& s, IRenderer& renderer)
{
    renderer.clear(' ');
    for (const Asteroid& a : s.asteroids) renderer.draw_glyph(a.x, a.y, '*');
    renderer.draw_glyph(s.player_x, kH - 1, '@');
    renderer.draw_text(0, 0, "dodged:" + std::to_string(s.dodged) +
                             " hits:" + std::to_string(s.hits));
}

/* ---------------------------------------------------------------------------
 * Counting allocator (Chapter 7): how often does a vector hit the heap?
 * ------------------------------------------------------------------------- */
std::size_t g_allocations = 0;

template <typename T>
struct CountingAlloc {
    using value_type = T;
    CountingAlloc() = default;
    template <typename U>
    CountingAlloc(const CountingAlloc<U>&) noexcept {}
    T* allocate(std::size_t n)
    {
        ++g_allocations;
        return std::allocator<T>{}.allocate(n);
    }
    void deallocate(T* p, std::size_t n) noexcept { std::allocator<T>{}.deallocate(p, n); }
    friend bool operator==(const CountingAlloc&, const CountingAlloc&) { return true; }
};

/* ---------------------------------------------------------------------------
 * CountingRenderer: a decorator that counts calls and forwards them.
 * ------------------------------------------------------------------------- */
class CountingRenderer final : public IRenderer {
public:
    explicit CountingRenderer(IRenderer& inner) : inner_(inner) {}
    void clear(char c) override { ++clears; inner_.clear(c); }
    void draw_glyph(int x, int y, char g) override { ++glyphs; inner_.draw_glyph(x, y, g); }
    void draw_text(int x, int y, const std::string& t) override { ++texts; inner_.draw_text(x, y, t); }
    void present() override { ++presents; inner_.present(); }
    int width() const override { return inner_.width(); }
    int height() const override { return inner_.height(); }
    int clears = 0, glyphs = 0, texts = 0, presents = 0;

private:
    IRenderer& inner_;
};

/* ---------------------------------------------------------------------------
 * Float sums for Sub chapter 15.3.
 * ------------------------------------------------------------------------- */
std::vector<float> make_floats()
{
    std::vector<float> xs(1u << 20);
    for (std::size_t i = 0; i < xs.size(); ++i) xs[i] = 0.1f * static_cast<float>(i % 1000);
    return xs;
}

float serial_sum(const std::vector<float>& xs)
{
    float s = 0.0f;
    for (float x : xs) s += x;
    return s;
}

float chunked_sum(const std::vector<float>& xs, std::size_t chunks)
{
    std::vector<float> part(chunks, 0.0f);
    const std::size_t len = xs.size() / chunks;
    for (std::size_t i = 0; i < xs.size(); ++i) part[std::min(i / len, chunks - 1)] += xs[i];
    if (chunks == 4) return (part[0] + part[1]) + (part[2] + part[3]);
    float s = 0.0f;
    for (float p : part) s += p;
    return s;
}

float pairwise_sum(const float* x, std::size_t n)
{
    if (n == 1) return x[0];
    const std::size_t h = n / 2;
    return pairwise_sum(x, h) + pairwise_sum(x + h, n - h);
}

float kahan_sum(const std::vector<float>& xs)
{
    float s = 0.0f, c = 0.0f;
    for (float x : xs) {
        const float y = x - c;
        const float t = s + y;
        c = (t - s) - y;
        s = t;
    }
    return s;
}

float lane_sum(const std::vector<float>& xs)   /* what a 4-wide vectorizer does */
{
    float lane[4] = { 0, 0, 0, 0 };
    for (std::size_t i = 0; i < xs.size(); ++i) lane[i % 4] += xs[i];
    return (lane[0] + lane[1]) + (lane[2] + lane[3]);
}

std::uint32_t bits_of(float f)
{
    std::uint32_t u;
    std::memcpy(&u, &f, sizeof u);
    return u;
}

/* ---------------------------------------------------------------------------
 * Canonical serialization for desync diagnosis (15.4.1).
 * ------------------------------------------------------------------------- */
using Field = std::pair<std::string, std::int64_t>;

std::vector<Field> dump(const GameState& s)
{
    std::vector<Field> f = {
        { "player_x", s.player_x },
        { "dodged", s.dodged },
        { "hits", s.hits },
        { "asteroids.size", static_cast<std::int64_t>(s.asteroids.size()) },
    };
    for (std::size_t i = 0; i < s.asteroids.size(); ++i) {
        f.push_back({ "asteroids[" + std::to_string(i) + "].x", s.asteroids[i].x });
        f.push_back({ "asteroids[" + std::to_string(i) + "].y", s.asteroids[i].y });
    }
    return f;
}

void put_u32(std::vector<std::uint8_t>& out, std::uint32_t v)
{
    for (int i = 0; i < 4; ++i) out.push_back(static_cast<std::uint8_t>(v >> (8 * i)));
}

std::uint32_t get_u32(const std::vector<std::uint8_t>& in, std::size_t at)
{
    std::uint32_t v = 0;
    for (int i = 0; i < 4; ++i) v |= static_cast<std::uint32_t>(in[at + static_cast<std::size_t>(i)]) << (8 * i);
    return v;
}

struct Replay {
    std::uint32_t seed = 0;
    std::string inputs;
};

std::vector<std::uint8_t> save_replay(const Replay& r)
{
    std::vector<std::uint8_t> out = { 'A', 'D', 'R', '1' };
    put_u32(out, r.seed);
    put_u32(out, static_cast<std::uint32_t>(r.inputs.size()));
    for (char c : r.inputs) out.push_back(static_cast<std::uint8_t>(c));
    return out;
}

bool load_replay(const std::vector<std::uint8_t>& in, Replay& r)
{
    if (in.size() < 12 || in[0] != 'A' || in[1] != 'D' || in[2] != 'R' || in[3] != '1') return false;
    r.seed = get_u32(in, 4);
    const std::uint32_t n = get_u32(in, 8);
    if (in.size() != 12u + n) return false;
    r.inputs.assign(in.begin() + 12, in.end());
    return true;
}

std::size_t canonical_size(const GameState& s)       /* bytes of a full dump */
{
    return 4 * 4 + 8 * s.asteroids.size();
}

/* ---------------------------------------------------------------------------
 * 15.4.3: Asteroid Dodge rebuilt on the engine's subsystems.
 * ------------------------------------------------------------------------- */
struct EngineGame {
    World world;                            /* Chapter 8: entities, components */
    EventBus bus;                           /* Chapter 10: deferred events      */
    ArenaAllocator frame_arena{ 4096 };     /* Chapter 7: per-frame scratch     */
    std::mt19937 rng;
    LibraryColumn column;
    int player_x = kW / 2;
    int dodged = 0, hits = 0, shakes = 0;
    std::size_t peak_arena = 0;

    /* The handlers capture `this`: a copy would keep calling the original. */
    EngineGame(const EngineGame&) = delete;
    EngineGame& operator=(const EngineGame&) = delete;

    explicit EngineGame(unsigned seed) : rng(seed)
    {
        bus.subscribe(EventType::EntityDamaged, [this](const Event&) { ++hits; });
        bus.subscribe(EventType::EntityDamaged, [this](const Event& e) { shakes += e.b; });
        bus.subscribe(EventType::ItemPickedUp, [this](const Event&) { ++dodged; });
    }

    void frame(char key, std::size_t f)
    {
        static const std::unordered_map<char, Action> bindings = {
            { 'a', Action::MoveLeft }, { 'd', Action::MoveRight },
        };
        if (auto it = bindings.find(key); it != bindings.end()) {
            if (it->second == Action::MoveLeft) player_x = std::max(0, player_x - 2);
            if (it->second == Action::MoveRight) player_x = std::min(kW - 1, player_x + 2);
        }
        if (f % 2 == 0) {
            const Entity e = world.create_entity();
            world.transforms[e].position = { static_cast<float>(column(rng)), 0.0f };
            world.velocities[e].value = { 0.0f, 1.0f };     /* one row per step */
        }
        movement_system(world, 1.0f);

        /* Collect into the frame arena, then destroy: never erase while iterating. */
        Entity* dead = frame_arena.alloc_array<Entity>(world.transforms.size());
        std::size_t n_dead = 0;
        for (const auto& [e, t] : world.transforms) {
            const int x = static_cast<int>(t.position.x), y = static_cast<int>(t.position.y);
            if (y == kH - 1 && x == player_x) {
                bus.publish({ EventType::EntityDamaged, static_cast<int>(e), 1 });
                dead[n_dead++] = e;
            } else if (y >= kH) {
                bus.publish({ EventType::ItemPickedUp, static_cast<int>(e), 0 });
                dead[n_dead++] = e;
            }
        }
        for (std::size_t i = 0; i < n_dead; ++i) world.destroy_entity(dead[i]);
        peak_arena = std::max(peak_arena, frame_arena.used());
        frame_arena.reset();
        bus.dispatch();
    }

    GameState snapshot() const              /* canonical: entities by id */
    {
        GameState s;
        s.player_x = player_x;
        s.dodged = dodged;
        s.hits = hits;
        std::vector<Entity> ids;
        for (const auto& [e, t] : world.transforms) ids.push_back(e);
        std::sort(ids.begin(), ids.end());
        for (Entity e : ids) {
            const TransformComp& t = world.transforms.at(e);
            s.asteroids.push_back({ static_cast<int>(t.position.x), static_cast<int>(t.position.y) });
        }
        return s;
    }
};

double logistic(double x) { return 4.0 * x * (1.0 - x); }

} // namespace

int main()
{
    /* ===================================================================
     * 15.1 Asteroid Dodge: the engine in one loop
     * =================================================================== */
    example("15.1", "The course's game, captured");
    std::string run1, run2;
    {
        CoutCapture cap;
        run_mini_game();
        run1 = cap.str();
    }
    {
        CoutCapture cap;
        run_mini_game();
        run2 = cap.str();
    }
    {
        const std::size_t last = run1.rfind("frame 12");
        std::fputs(run1.substr(last).c_str(), stdout);
        std::size_t frames = 0;
        for (std::size_t p = run1.find("frame "); p != std::string::npos; p = run1.find("frame ", p + 1)) ++frames;
        std::printf("frames printed: %zu, bytes of output: %zu, second run identical: %s\n",
                    frames, run1.size(), run1 == run2 ? "yes" : "no");
        CHECK(frames == 12, "12 frames");
        CHECK(run1 == run2, "two runs identical");
        CHECK(run1.find("dodged: 3, hits: 0") != std::string::npos, "final score 3/0");
    }

    example("15.2", "The replica, frame by frame");
    {
        GameState s;
        std::mt19937 rng(42);
        LibraryColumn column;
        ConsoleRenderer console(kW, kH);
        std::string mine;
        std::printf("frame key player spawn alive dodged hits\n");
        int spawned = 0;
        for (std::size_t f = 0; f < kCourseScript.size(); ++f) {
            std::mt19937 peek = rng;
            LibraryColumn peek_col;
            const int col = (f % 2 == 0) ? peek_col(peek) : -1;
            step(s, kCourseScript[f], f, rng, column);
            if (f % 2 == 0) ++spawned;
            const std::string spawn_txt = col >= 0 ? std::to_string(col) : "-";
            std::printf("%5zu   %c  %6d %5s %5zu %6d %4d\n", f + 1, kCourseScript[f], s.player_x,
                        spawn_txt.c_str(), s.asteroids.size(), s.dodged, s.hits);
            CHECK(static_cast<int>(s.asteroids.size()) + s.dodged + s.hits == spawned, "conservation of asteroids");
            CoutCapture cap;
            std::cout << "frame " << f + 1 << " (input '" << kCourseScript[f] << "'):\n";
            render(s, console);
            console.present();
            mine += cap.str();
        }
        const std::string course_frames = run1.substr(0, run1.find("final score"));
        std::printf("replica's 12 rendered frames equal run_mini_game's byte for byte: %s\n",
                    mine == course_frames ? "yes" : "no");
        CHECK(mine == course_frames, "replica reproduces run_mini_game");
        CHECK(s.dodged == 3 && s.hits == 0 && s.player_x == 12, "final state");
    }

    example("15.3", "Collect-then-swap versus erase in place");
    {
        using Vec = std::vector<Asteroid, CountingAlloc<Asteroid>>;
        auto simulate = [](int style) {
            Vec asteroids, scratch;
            std::mt19937 rng(42);
            LibraryColumn column;
            int player_x = kW / 2;
            int adopted = 0;
            g_allocations = 0;
            for (std::size_t f = 0; f < kLongScript.size(); ++f) {
                const char key = kLongScript[f];
                if (key == 'a') player_x = std::max(0, player_x - 2);
                if (key == 'd') player_x = std::min(kW - 1, player_x + 2);
                if (f % 2 == 0) asteroids.push_back({ column(rng), 0 });
                for (Asteroid& a : asteroids) a.y += 1;
                auto gone = [&](const Asteroid& a) {
                    return (a.y == kH - 1 && a.x == player_x) || a.y >= kH;
                };
                if (style == 0) {                       /* the course's way */
                    Vec survivors;
                    for (const Asteroid& a : asteroids) if (!gone(a)) survivors.push_back(a);
                    const Asteroid* buffer = survivors.data();
                    asteroids = std::move(survivors);
                    if (buffer != nullptr && asteroids.data() == buffer) ++adopted;
                } else if (style == 1) {                /* reuse one scratch vector */
                    scratch.clear();
                    for (const Asteroid& a : asteroids) if (!gone(a)) scratch.push_back(a);
                    asteroids.swap(scratch);
                } else {                                /* C++20 std::erase_if */
                    std::erase_if(asteroids, gone);
                }
            }
            return std::pair<std::size_t, int>(g_allocations, adopted);
        };
        const auto [a0, adopted] = simulate(0);
        const auto [a1, unused1] = simulate(1);
        const auto [a2, unused2] = simulate(2);
        (void)unused1;
        (void)unused2;
        std::printf("26 frames, heap allocations: collect-then-swap %zu, reused scratch %zu, std::erase_if %zu\n",
                    a0, a1, a2);
        std::printf("frames where the move adopted the survivors' buffer: %d\n", adopted);
        CHECK(a0 > a1 && a1 >= a2, "allocation ordering");
        CHECK(a0 == 75 && a1 == 6 && a2 == 3 && adopted == 26, "libstdc++ counts");
    }

    example("15.4", "Counting draw calls through a decorator");
    {
        GameState s;
        std::mt19937 rng(42);
        LibraryColumn column;
        ConsoleRenderer console(kW, kH);
        CountingRenderer counter(console);
        IRenderer& renderer = counter;
        int expected_glyphs = 0;
        {
            CoutCapture cap;   /* the frames themselves are Example 15.2's */
            for (std::size_t f = 0; f < kCourseScript.size(); ++f) {
                step(s, kCourseScript[f], f, rng, column);
                expected_glyphs += static_cast<int>(s.asteroids.size()) + 1;
                render(s, renderer);
                renderer.present();
            }
        }
        std::printf("clear %d, draw_glyph %d, draw_text %d, present %d\n",
                    counter.clears, counter.glyphs, counter.texts, counter.presents);
        CHECK(counter.clears == 12 && counter.texts == 12 && counter.presents == 12, "one each per frame");
        CHECK(counter.glyphs == expected_glyphs, "glyphs = asteroids + player");
    }

    example("15.5", "The order of operations is a rule");
    {
        auto play = [](bool input_last, const std::string& script) {
            GameState s;
            std::mt19937 rng(42);
            LibraryColumn column;
            for (std::size_t f = 0; f < script.size(); ++f) {
                if (input_last) step_input_last(s, script[f], f, rng, column);
                else step(s, script[f], f, rng, column);
            }
            return s;
        };
        const GameState a = play(false, kLongScript), b = play(true, kLongScript);
        std::printf("26-frame script, input first: dodged %d hits %d; input last: dodged %d hits %d\n",
                    a.dodged, a.hits, b.dodged, b.hits);
        CHECK(a.dodged == 9 && a.hits == 1 && b.dodged == 10 && b.hits == 0, "orders differ");
        CHECK(a.dodged + a.hits + static_cast<int>(a.asteroids.size()) == 13 &&
              b.dodged + b.hits + static_cast<int>(b.asteroids.size()) == 13, "13 spawned");
    }

    /* ===================================================================
     * 15.2 Determinism
     * =================================================================== */
    example("15.6", "Snapshots: state plus generator");
    {
        GameState s;
        std::mt19937 rng(42);
        ModuloColumn column;
        std::vector<std::uint64_t> full;
        GameState snap_state;
        std::mt19937 snap_rng;
        for (std::size_t f = 0; f < kLongScript.size(); ++f) {
            if (f == 10) { snap_state = s; snap_rng = rng; }
            step(s, kLongScript[f], f, rng, column);
            full.push_back(hash_state(s));
        }
        /* Resume from the snapshot: copies of BOTH the state and the engine. */
        std::vector<std::uint64_t> resumed;
        {
            GameState t = snap_state;
            std::mt19937 r = snap_rng;
            for (std::size_t f = 10; f < kLongScript.size(); ++f) {
                step(t, kLongScript[f], f, r, column);
                resumed.push_back(hash_state(t));
            }
        }
        /* The bug: copy the state but keep drawing from the live engine. */
        std::vector<std::uint64_t> broken;
        {
            GameState t = snap_state;
            for (std::size_t f = 10; f < kLongScript.size(); ++f) {
                step(t, kLongScript[f], f, rng, column);
                broken.push_back(hash_state(t));
            }
        }
        const std::vector<std::uint64_t> tail(full.begin() + 10, full.end());
        const std::size_t bad = first_mismatch(tail, broken);
        std::printf("sizeof(std::mt19937) = %zu bytes, sizeof(GameState) = %zu bytes\n",
                    sizeof(std::mt19937), sizeof(GameState));
        std::printf("resume at frame 11 with copied state and engine: frames 11-26 identical: %s\n",
                    resumed == tail ? "yes" : "no");
        std::printf("resume with copied state but the live engine: first mismatch at frame %zu\n", 10 + bad + 1);
        CHECK(sizeof(std::mt19937) == 624 * sizeof(std::uint_fast32_t) + sizeof(std::size_t), "mt19937 size");
        CHECK(resumed == tail, "resume reproduces");
        CHECK(bad == 0, "live engine diverges at once");
        CHECK(sizeof(GameState) == 40, "GameState size");
    }

    example("15.7", "FNV-1a, checked against its published vectors");
    {
        const std::uint64_t e = fnv1a_bytes(""), a = fnv1a_bytes("a"), fb = fnv1a_bytes("foobar");
        std::printf("fnv1a(\"\") = %016" PRIx64 ", fnv1a(\"a\") = %016" PRIx64 ", fnv1a(\"foobar\") = %016" PRIx64 "\n",
                    e, a, fb);
        CHECK(e == 0xcbf29ce484222325ull, "empty");
        CHECK(a == 0xaf63dc4c8601ec8cull, "a");
        CHECK(fb == 0x85944171f73967e8ull, "foobar");
        const auto h1 = replay(kLongScript, 42), h2 = replay(kLongScript, 42);
        std::printf("26-frame replay, seed 42: frame 1 %016" PRIx64 ", frame 26 %016" PRIx64 "\n", h1[0], h1[25]);
        std::printf("second replay: all 26 per-frame hashes identical: %s\n", h1 == h2 ? "yes" : "no");
        CHECK(h1 == h2, "replays identical");
        /* Independent: hash_state of the initial state by hand via bytes. */
        GameState s0;
        std::string bytes;
        for (std::int64_t v : { std::int64_t{ 12 }, std::int64_t{ 0 }, std::int64_t{ 0 } })
            for (int i = 0; i < 8; ++i) bytes.push_back(static_cast<char>((v >> (8 * i)) & 0xff));
        CHECK(hash_state(s0) == fnv1a_bytes(bytes), "hasher equals byte FNV");
    }

    example("15.8", "The engine's sequence is fixed by the standard");
    {
        std::mt19937 g;
        g.discard(9999);
        const auto v = g();
        std::mt19937_64 g64;
        g64.discard(9999);
        const auto v64 = g64();
        std::mt19937 g42(42);
        const auto first = g42();
        std::printf("default-seeded mt19937, 10000th output: %lu\n", static_cast<unsigned long>(v));
        std::printf("default-seeded mt19937_64, 10000th output: %llu\n", static_cast<unsigned long long>(v64));
        std::printf("mt19937(42), first output: %lu\n", static_cast<unsigned long>(first));
        CHECK(v == 4123659995u, "[rand.predef] mt19937");
        CHECK(v64 == 9981545732273789042ull, "[rand.predef] mt19937_64");
        CHECK(std::mt19937::default_seed == 5489u, "default seed");
        CHECK(first == 1608637542u, "mt19937(42) first");
    }

    example("15.9", "Three mappings from one stream");
    {
        std::mt19937 r1(42), r2(42), r3(42), r4(42);
        LibraryColumn lib;
        LemireColumn lem;
        ModuloColumn mod;
        std::printf("draw   raw output   library  multiply-shift  modulo\n");
        int same_lib_lem = 0, same_lib_mod = 0;
        for (int i = 0; i < 8; ++i) {
            const std::uint32_t raw = static_cast<std::uint32_t>(r4());
            const int a = lib(r1), b = lem(r2), c = mod(r3);
            std::printf("%4d %12" PRIu32 " %9d %15d %7d\n", i + 1, raw, a, b, c);
            CHECK(c == static_cast<int>(raw % 24), "modulo by hand");
            CHECK(b == static_cast<int>((static_cast<std::uint64_t>(raw) * 24) >> 32), "mul-shift by hand");
            same_lib_lem += (a == b);
            same_lib_mod += (a == c);
        }
        int agree = 0;
        std::mt19937 s1(7), s2(7);
        for (int i = 0; i < 100000; ++i) agree += (lib(s1) == lem(s2));
        std::printf("libstdc++ agrees with multiply-shift on %d of 100000 draws, with modulo on %d of 8\n",
                    agree, same_lib_mod);
        CHECK(same_lib_lem == 8 && agree == 100000, "libstdc++ 13 is Lemire");
        CHECK(same_lib_mod == 0, "modulo agrees nowhere in 8");
    }

    example("15.10", "Modulo bias, measured exactly");
    {
        const std::uint64_t two32 = 1ull << 32;
        const std::uint64_t q = two32 / 24, r = two32 % 24;
        std::printf("2^32 = 24 * %" PRIu64 " + %" PRIu64 ": columns 0-%" PRIu64 " have %" PRIu64
                    " preimages, columns %" PRIu64 "-23 have %" PRIu64 "\n",
                    q, r, r - 1, q + 1, r, q);
        const double bias = 1.0 / static_cast<double>(q);
        std::printf("relative bias of the favoured columns: %.2e; rejection rate: %.2e\n",
                    bias, static_cast<double>(r) / static_cast<double>(two32));
        CHECK(q * 24 + r == two32, "division identity");
        CHECK(q == 178956970u && r == 16u, "q and r");
        CHECK(((0u - 24u) % 24u) == r, "threshold equals 2^32 mod 24");
        /* Brute force on a small engine: 2^8 values mod 24 */
        int counts[24] = {};
        for (int v = 0; v < 256; ++v) counts[v % 24]++;
        CHECK(counts[0] == 11 && counts[15] == 11 && counts[16] == 10 && counts[23] == 10, "8-bit analogue");
        std::printf("8-bit analogue: 256 = 24 * 10 + 16, counts %d (column 0) vs %d (column 23)\n",
                    counts[0], counts[23]);
    }

    example("15.11", "Same contents, different iteration order");
    {
        std::unordered_map<Entity, float> a, b;
        const float vals[6] = { 1e8f, 3.0f, -1e8f, 3.0f, 2.0f, 2.0f };
        for (Entity e = 1; e <= 6; ++e) a[e] = vals[e - 1];
        b.reserve(64);
        for (Entity e = 6; e >= 1; --e) b[e] = vals[e - 1];
        std::printf("order A:");
        float sa = 0.0f;
        for (const auto& [e, v] : a) { std::printf(" %u", e); sa += v; }
        std::printf("\norder B:");
        float sb = 0.0f;
        for (const auto& [e, v] : b) { std::printf(" %u", e); sb += v; }
        std::printf("\nfloat sum in iteration order: A %.1f, B %.1f; equal maps: %s\n", sa, sb, a == b ? "yes" : "no");
        std::vector<Entity> keys;
        for (const auto& [e, v] : b) keys.push_back(e);
        std::sort(keys.begin(), keys.end());
        float sorted_a = 0.0f, sorted_b = 0.0f;
        for (Entity e : keys) { sorted_a += a.at(e); sorted_b += b.at(e); }
        std::printf("sum over sorted keys: A %.1f, B %.1f\n", sorted_a, sorted_b);
        CHECK(a == b, "maps equal");
        CHECK(sorted_a == sorted_b && sorted_a == 7.0f, "sorted sums equal");
        CHECK(sa == 8.0f && sb == 7.0f, "iteration-order sums differ");
    }

    example("15.12", "Jobs finish in any order; combine by index");
    {
        const std::vector<float> xs = make_floats();
        std::vector<float> partial(8, 0.0f);
        {
            ThreadPool pool(4);
            const std::size_t len = xs.size() / 8;
            for (std::size_t c = 0; c < 8; ++c) {
                pool.submit([c, len, &xs, &partial] {      /* job c owns slot c */
                    float s = 0.0f;
                    for (std::size_t i = c * len; i < (c + 1) * len; ++i) s += xs[i];
                    partial[c] = s;
                });
            }
            pool.wait_idle();
        }
        auto fold = [&](const std::vector<int>& order) {
            float s = 0.0f;
            for (int i : order) s += partial[static_cast<std::size_t>(i)];
            return s;
        };
        const float by_index = fold({ 0, 1, 2, 3, 4, 5, 6, 7 });
        const float late_hi = fold({ 0, 1, 2, 3, 5, 6, 4, 7 });
        const float late_lo = fold({ 0, 1, 2, 3, 7, 4, 5, 6 });
        std::vector<int> order = { 0, 1, 2, 3, 4, 5, 6, 7 };
        int same = 0, total = 0;
        do {
            same += (fold(order) == by_index);
            ++total;
        } while (std::next_permutation(order.begin(), order.end()));
        std::printf("8 jobs on 4 workers; fold in slot order 01234567: %.1f\n", by_index);
        std::printf("fold in completion order 01235647: %.1f; 01237456: %.1f\n", late_hi, late_lo);
        std::printf("of all %d completion orders, %d give the slot-order bits\n", total, same);
        double exact_parts = 0.0;
        for (float p : partial) exact_parts += p;
        CHECK(by_index == 52364160.0f && late_hi == 52364164.0f && late_lo == 52364156.0f, "three results");
        CHECK(total == 40320 && same == 27808, "permutation count");
        CHECK(std::fabs(by_index - exact_parts) <= 4.0 && std::fabs(late_hi - exact_parts) <= 4.0, "within an ulp");
    }

    /* ===================================================================
     * 15.3 Floating point and divergence
     * =================================================================== */
    example("15.13", "Addition is not associative");
    {
        volatile double p = 0.1, q = 0.2, r = 0.3;
        const double left = (p + q) + r, right = p + (q + r);
        std::printf("(0.1 + 0.2) + 0.3 = %.17g\n0.1 + (0.2 + 0.3) = %.17g\n", left, right);
        CHECK(left != right, "not associative");
        CHECK(left == 0.6000000000000001 && right == 0.6, "known values");
    }

    example("15.14", "A million floats, four orders");
    {
        const std::vector<float> xs = make_floats();
        double exact_in = 0.0;
        for (float x : xs) exact_in += x;
        long long tenths = 0;
        for (std::size_t i = 0; i < xs.size(); ++i) tenths += static_cast<long long>(i % 1000);
        const float s1 = serial_sum(xs), s4 = chunked_sum(xs, 4), sp = pairwise_sum(xs.data(), xs.size()),
                    sk = kahan_sum(xs);
        std::printf("serial    %.1f\n4-chunk   %.1f\npairwise  %.1f\nKahan     %.1f\n", s1, s4, sp, sk);
        std::printf("exact sum of the float inputs %.4f; of the decimals 0.1*(i%%1000): %lld.%lld\n",
                    exact_in, tenths / 10, tenths % 10);
        CHECK(s1 == 52321624.0f && s4 == 52345312.0f, "THEORY values");
        CHECK(tenths == 1048LL * 499500 + 575LL * 576 / 2, "exact tenths by formula");
        CHECK(sp == 52364160.0f && sk == 52364160.0f, "pairwise and Kahan");
        CHECK(std::fabs(exact_in - 52364160.9171) < 1e-4, "exact float-input sum");
        CHECK(std::fabs(static_cast<double>(sp) - exact_in) < 2.0, "pairwise correctly rounded (ulp 4)");
    }

    example("15.15", "Observed errors against the textbook bounds");
    {
        const std::vector<float> xs = make_floats();
        double exact = 0.0;
        for (float x : xs) exact += x;
        const double u = std::ldexp(1.0, -24);
        const double n = static_cast<double>(xs.size());
        auto gamma = [u](double k) { return k * u / (1.0 - k * u); };
        const double serial_bound = gamma(n - 1) * exact;
        const double pair_bound = gamma(20) * exact;
        const double e1 = std::fabs(serial_sum(xs) - exact), ep = std::fabs(pairwise_sum(xs.data(), xs.size()) - exact);
        std::printf("serial:   |error| %10.1f  bound %10.1f\npairwise: |error| %10.1f  bound %10.1f\n",
                    e1, serial_bound, ep, pair_bound);
        CHECK(e1 <= serial_bound && ep <= pair_bound, "within bounds");
    }

    example("15.16", "Fused multiply-add changes the bits");
    {
        volatile double va = 1.0 + std::ldexp(1.0, -27);
        const double a = va, b = va, c = -(1.0 + std::ldexp(1.0, -26));
        const double separate = a * b + c;
        const double fused = std::fma(a, b, c);
        std::printf("a*b + c         = %.17g\nstd::fma(a,b,c) = %.17g (2^-54 = %.17g)\n", separate, fused,
                    std::ldexp(1.0, -54));
        CHECK(separate == 0.0, "separate rounds to 0");
        CHECK(fused == std::ldexp(1.0, -54), "fused keeps 2^-54");
    }

    example("15.17", "What a vectorizer's reassociation does");
    {
        const std::vector<float> xs = make_floats();
        const float s1 = serial_sum(xs), lanes = lane_sum(xs), s4 = chunked_sum(xs, 4);
        std::printf("serial %.1f (bits %08" PRIx32 "), 4 interleaved lanes %.1f (bits %08" PRIx32 "), 4 chunks %.1f\n",
                    s1, bits_of(s1), lanes, bits_of(lanes), s4);
        std::printf("FLT_EVAL_METHOD = %d, float is IEC 559: %s\n", FLT_EVAL_METHOD,
                    std::numeric_limits<float>::is_iec559 ? "yes" : "no");
        CHECK(lanes != s1, "lanes differ");
        CHECK(FLT_EVAL_METHOD == 0, "SSE evaluation");
        CHECK(lanes == 52364232.0f && bits_of(s1) == 0x4c479756u, "lane values");
    }

    example("15.18", "One ulp, amplified");
    {
        double x = 0.3, y = std::nextafter(0.3, 1.0);
        const double d0 = y - x;
        int first_big = -1;
        std::printf("step  separation\n");
        double growth_at_40 = 0.0;
        for (int n = 0; n <= 60; ++n) {
            const double d = std::fabs(y - x);
            if (n % 10 == 0) std::printf("%4d  %.3e\n", n, d);
            if (n == 40) growth_at_40 = std::log(d / d0) / 40.0;
            if (first_big < 0 && d > 0.1) first_big = n;
            x = logistic(x);
            y = logistic(y);
        }
        std::printf("separation first exceeds 0.1 at step %d; mean growth per step over 40 steps: %.3f (ln 2 = %.3f)\n",
                    first_big, growth_at_40, std::log(2.0));
        CHECK(d0 == std::ldexp(1.0, -54), "one ulp of 0.3 is 2^-54");
        CHECK(first_big == 51, "exceeds 0.1 at step 51");
        CHECK(std::fabs(growth_at_40 - std::log(2.0)) < 0.02, "Lyapunov exponent ln 2");
    }

    example("15.19", "One flipped key splits the history");
    {
        std::string flipped = kLongScript;
        flipped[5] = 'a';
        GameState fa, fb;
        const auto a = replay(kLongScript, 42, &fa), b = replay(flipped, 42, &fb);
        int differ = 0;
        for (std::size_t i = 0; i < a.size(); ++i) differ += (a[i] != b[i]);
        std::printf("first mismatch at frame %zu; frames that differ: %d of %zu\n", first_mismatch(a, b) + 1, differ,
                    a.size());
        std::printf("final: original dodged %d hits %d player %d; flipped dodged %d hits %d player %d\n",
                    fa.dodged, fa.hits, fa.player_x, fb.dodged, fb.hits, fb.player_x);
        CHECK(first_mismatch(a, b) == 5, "diverge at frame 6");
        CHECK(differ == 21 && fa.hits == 0 && fb.hits == 1 && fa.player_x - fb.player_x == 2, "split");
    }

    example("15.20", "A desync that heals itself");
    {
        std::string late = kLongScript;             /* the 'a' of frame 9 arrives one frame late */
        std::swap(late[8], late[9]);
        const auto a = replay(kLongScript, 42), b = replay(late, 42);
        GameState s9a, s9b;
        replay(kLongScript.substr(0, 9), 42, &s9a);
        replay(late.substr(0, 9), 42, &s9b);
        int differ = 0;
        for (std::size_t i = 0; i < a.size(); ++i) differ += (a[i] != b[i]);
        std::printf("inputs of frames 9-10: \"%s\" versus \"%s\"\n", kLongScript.substr(8, 2).c_str(),
                    late.substr(8, 2).c_str());
        std::printf("final hashes equal: %s; per-frame check: first mismatch at frame %zu, frames that differ: %d\n",
                    a.back() == b.back() ? "yes" : "no", first_mismatch(a, b) + 1, differ);
        std::printf("at frame 9 the player stands at x = %d on one machine and x = %d on the other\n",
                    s9a.player_x, s9b.player_x);
        CHECK(a.back() == b.back() && first_mismatch(a, b) == 8 && differ == 1, "transient desync");
        CHECK(s9a.player_x == 16 && s9b.player_x == 18, "positions at frame 9");
    }

    /* ===================================================================
     * 15.4 Replays, lockstep and the whole engine
     * =================================================================== */
    example("15.21", "A replay file is a seed and the keys");
    {
        const Replay rec{ 42, kLongScript };
        const std::vector<std::uint8_t> file = save_replay(rec);
        Replay loaded;
        const bool ok = load_replay(file, loaded);
        GameState s;
        std::mt19937 rng(loaded.seed);
        ModuloColumn column;
        std::size_t snapshot_bytes = 0;
        for (std::size_t f = 0; f < loaded.inputs.size(); ++f) {
            step(s, loaded.inputs[f], f, rng, column);
            snapshot_bytes += canonical_size(s);
        }
        std::printf("replay file: %zu bytes (4 magic + 4 seed + 4 count + %zu keys); loads: %s\n", file.size(),
                    loaded.inputs.size(), ok ? "yes" : "no");
        std::printf("played back: per-frame hashes equal the recording: %s\n",
                    replay(loaded.inputs, loaded.seed) == replay(kLongScript, 42) ? "yes" : "no");
        std::printf("the same 26 frames as full state snapshots: %zu bytes\n", snapshot_bytes);
        CHECK(ok && file.size() == 12 + 26, "file size");
        CHECK(replay(loaded.inputs, loaded.seed) == replay(kLongScript, 42), "round trip");
        CHECK(snapshot_bytes == 992, "snapshot bytes");
    }

    example("15.22", "Finding the first differing field");
    {
        std::string flipped = kLongScript;
        flipped[5] = 'a';
        GameState a, b;
        replay(kLongScript.substr(0, 6), 42, &a);
        replay(flipped.substr(0, 6), 42, &b);
        const auto da = dump(a), db = dump(b);
        std::size_t i = 0;
        while (i < da.size() && i < db.size() && da[i] == db[i]) ++i;
        std::printf("frame 6, machine A: player_x %d dodged %d hits %d asteroids %zu\n", a.player_x, a.dodged,
                    a.hits, a.asteroids.size());
        std::printf("first differing field: %s = %" PRId64 " on A, %" PRId64 " on B\n", da[i].first.c_str(),
                    da[i].second, db[i].second);
        CHECK(i == 0 && da[0].second == a.player_x && db[0].second == a.player_x - 2, "player_x first");
        CHECK(a.player_x == 14 && a.asteroids.size() == 3, "frame 6 state");
    }

    example("15.23", "Two peers in lockstep");
    {
        struct Peer {
            GameState s;
            std::mt19937 rng{ 42 };
            std::function<int(std::mt19937&)> column;
            std::map<std::size_t, char> inbox;      /* sim frame -> key */
            std::vector<std::uint64_t> hashes;
        };
        auto run = [](std::function<int(std::mt19937&)> col_a, std::function<int(std::mt19937&)> col_b,
                      int& stalls) {
            const std::size_t D = 3, L = 2;         /* input delay and network latency, in frames */
            Peer A, B;
            A.column = std::move(col_a);
            B.column = std::move(col_b);
            std::deque<std::pair<std::size_t, std::pair<std::size_t, char>>> wire; /* arrival, (frame, key) */
            stalls = 0;
            const std::size_t frames = kLongScript.size() + D;
            for (std::size_t t = 0; t < frames; ++t) {
                if (t < kLongScript.size()) {       /* A reads its keyboard: key for frame t + D */
                    A.inbox[t + D] = kLongScript[t];
                    wire.push_back({ t + L, { t + D, kLongScript[t] } });
                }
                while (!wire.empty() && wire.front().first <= t) {
                    B.inbox[wire.front().second.first] = wire.front().second.second;
                    wire.pop_front();
                }
                for (Peer* p : { &A, &B }) {
                    char key = '.';
                    if (t >= D) {
                        auto it = p->inbox.find(t);
                        if (it == p->inbox.end()) { ++stalls; continue; }
                        key = it->second;
                    }
                    step(p->s, key, t, p->rng, p->column);
                    p->hashes.push_back(hash_state(p->s));
                }
            }
            return std::pair(A.hashes, B.hashes);
        };
        int stalls = 0;
        const auto [a1, b1] = run(LemireColumn{}, LemireColumn{}, stalls);
        std::printf("input delay 3 frames, latency 2 frames: %zu frames each, stalls %d, hashes agree: %s\n",
                    a1.size(), stalls, a1 == b1 ? "yes" : "no");
        int stalls2 = 0;
        const auto [a2, b2] = run(LibraryColumn{}, ModuloColumn{}, stalls2);
        std::printf("peer B built with a modulo mapping: desync detected at frame %zu\n", first_mismatch(a2, b2) + 1);
        std::printf("bandwidth: 1 byte of input per frame = 60 B/s at 60 Hz, an 8-byte hash per frame adds 480 B/s\n");
        CHECK(a1 == b1 && stalls == 0 && a1.size() == 29, "lockstep agrees");
        CHECK(first_mismatch(a2, b2) == 0, "detected at frame 1");
    }

    example("15.24", "Fixed point: order stops mattering");
    {
        std::vector<std::int64_t> tenths(1u << 20);
        for (std::size_t i = 0; i < tenths.size(); ++i) tenths[i] = static_cast<std::int64_t>(i % 1000);
        std::int64_t serial = 0;
        for (std::int64_t v : tenths) serial += v;
        std::vector<std::int64_t> partial(8, 0);
        {
            ThreadPool pool(3);
            const std::size_t len = tenths.size() / 8;
            for (std::size_t c = 0; c < 8; ++c) {
                pool.submit([c, len, &tenths, &partial] {
                    std::int64_t s = 0;
                    for (std::size_t i = c * len; i < (c + 1) * len; ++i) s += tenths[i];
                    partial[c] = s;
                });
            }
            pool.wait_idle();
        }
        std::int64_t forward = 0, shuffled = 0;
        for (int c : { 0, 1, 2, 3, 4, 5, 6, 7 }) forward += partial[static_cast<std::size_t>(c)];
        for (int c : { 0, 1, 2, 3, 7, 4, 5, 6 }) shuffled += partial[static_cast<std::size_t>(c)];
        std::printf("tenths: serial %" PRId64 ", 8 jobs folded 01234567 %" PRId64 ", folded 01237456 %" PRId64 "\n",
                    serial, forward, shuffled);
        std::printf("as a decimal: %" PRId64 ".%" PRId64 " in every order\n", serial / 10, serial % 10);
        CHECK(serial == 523641600 && forward == serial && shuffled == serial, "exact");
        CHECK(serial == 1048LL * 499500 + 575LL * 576 / 2, "closed form");
    }

    example("15.25", "Asteroid Dodge on the engine's subsystems");
    {
        EngineGame game(42);
        std::vector<std::uint64_t> engine_hashes;
        for (std::size_t f = 0; f < kLongScript.size(); ++f) {
            game.frame(kLongScript[f], f);
            engine_hashes.push_back(hash_state(game.snapshot()));
        }
        GameState ref;
        const auto step_hashes = replay<LibraryColumn>(kLongScript, 42, &ref);
        std::printf("ECS + EventBus + arena version, 26 frames: dodged %d, hits %d, shake events %d\n", game.dodged,
                    game.hits, game.shakes);
        std::printf("live entities %zu, peak arena use %zu bytes, per-frame hashes equal step(): %s\n",
                    game.world.entity_count(), game.peak_arena, engine_hashes == step_hashes ? "yes" : "no");
        CHECK(engine_hashes == step_hashes, "engine equals step function");
        CHECK(game.dodged == ref.dodged && game.hits == ref.hits && game.shakes == ref.hits, "scores");
        CHECK(game.world.entity_count() == ref.asteroids.size(), "entity count");
        CHECK(game.dodged == 9 && game.hits == 1 && game.peak_arena == 16, "engine numbers");
    }

    example("15.26", "The whole engine under test");
    {
        struct TestCase {
            const char* name;
            std::function<bool()> body;
        };
        const std::vector<TestCase> tests = {
            { "Replay.BitIdentical", [] { return replay(kLongScript, 42) == replay(kLongScript, 42); } },
            { "Replay.DesyncDetectedAtFrame",
              [] {
                  std::string f = kLongScript;
                  f[5] = 'a';
                  return first_mismatch(replay(kLongScript, 42), replay(f, 42)) == 5;
              } },
            { "Rng.StandardSequence",
              [] {
                  std::mt19937 g;
                  g.discard(9999);
                  return g() == 4123659995u;
              } },
            { "ReplayFile.RoundTrip",
              [] {
                  Replay r;
                  return load_replay(save_replay({ 42, kLongScript }), r) && r.seed == 42 && r.inputs == kLongScript;
              } },
            { "Engine.MatchesStepFunction",
              [] {
                  EngineGame g(7);
                  GameState ref;
                  std::mt19937 rng(7);
                  LibraryColumn col;
                  for (std::size_t f = 0; f < kLongScript.size(); ++f) {
                      g.frame(kLongScript[f], f);
                      step(ref, kLongScript[f], f, rng, col);
                      if (hash_state(g.snapshot()) != hash_state(ref)) return false;
                  }
                  return true;
              } },
        };
        int passed = 0;
        for (const TestCase& t : tests) {
            const bool ok = t.body();
            passed += ok;
            std::printf("%s %s\n", ok ? "PASS" : "FAIL", t.name);
        }
        std::printf("%d/%zu tests passed\n", passed, tests.size());
        CHECK(passed == 5, "all tests pass");
    }

    std::printf("\n--- Exercise answers\n");
    {
        /* 15.1: the score line covers only columns 0-14 of the 24-wide row 0. */
        const std::string score = "dodged:" + std::to_string(3) + " hits:" + std::to_string(0);
        std::printf("Ex 15.1: score line \"%s\" covers columns 0-%zu of %d\n", score.c_str(), score.size() - 1, kW);
        CHECK(score.size() == 15 && score.size() < static_cast<std::size_t>(kW), "Ex 15.1 score line width");
    }
    {
        /* 15.2: conservation at frame 12 of the course script. */
        GameState s;
        std::mt19937 rng(42);
        LibraryColumn col;
        for (std::size_t f = 0; f < kCourseScript.size(); ++f) step(s, kCourseScript[f], f, rng, col);
        CHECK(6 == static_cast<int>(s.asteroids.size()) + s.dodged + s.hits && s.dodged == 3, "Ex 15.2");

        /* 15.3: no single key change of the 12-frame script produces a hit. */
        int hitting = 0;
        for (std::size_t k = 0; k < kCourseScript.size(); ++k) {
            for (char c : std::string("ad.")) {
                if (c == kCourseScript[k]) continue;
                std::string script = kCourseScript;
                script[k] = c;
                GameState t;
                std::mt19937 r(42);
                LibraryColumn lc;
                for (std::size_t f = 0; f < script.size(); ++f) step(t, script[f], f, r, lc);
                hitting += (t.hits > 0);
            }
        }
        std::printf("Ex 15.3: single-key changes that produce a hit: %d of 24\n", hitting);
        CHECK(hitting == 0, "Ex 15.3");

        /* 15.7: padding. */
        struct S { char c; int i; };
        CHECK(sizeof(S) == 8, "Ex 15.7");

        /* 15.8: the theory companion's first basis was not FNV-1a's. */
        std::uint64_t h = 1469598103934665603ull;
        h ^= static_cast<unsigned char>('a');
        h *= kFnvPrime;
        std::printf("Ex 15.8: hash of \"a\" from the truncated basis: %016" PRIx64 "\n", h);
        CHECK(h != 0xaf63dc4c8601ec8cull && 1469598103934665603ull == kFnvBasis / 10, "Ex 15.8");

        /* 15.9: the 4th draw by hand. */
        CHECK(787846414u % 24u == 22u && (787846414ull * 24ull) >> 32 == 4u && 787846414ull * 24ull == 18908313936ull,
              "Ex 15.9");

        /* 15.11: smallest rejected value. */
        CHECK(24ull * 178956970ull == 4294967280ull && 4294967295ull - 4294967280ull + 1 == 16, "Ex 15.11");

        /* 15.13: the four THEORY chunks fold to the same bits in all 24 orders. */
        const float p4[4] = { 13083220.0f, 13085288.0f, 13087364.0f, 13089440.0f };
        const std::vector<float> xs = make_floats();
        std::vector<float> part(4, 0.0f);
        for (std::size_t i = 0; i < xs.size(); ++i) part[i / (xs.size() / 4)] += xs[i];
        std::vector<int> ord = { 0, 1, 2, 3 };
        int same = 0, total = 0;
        do {
            float acc = 0.0f;
            for (int i : ord) acc += p4[i];
            same += (acc == 52345312.0f);
            ++total;
        } while (std::next_permutation(ord.begin(), ord.end()));
        CHECK(part[0] == p4[0] && part[1] == p4[1] && part[2] == p4[2] && part[3] == p4[3], "Ex 15.13 partials");
        CHECK(same == 24 && total == 24, "Ex 15.13");

        /* 15.14: ulp of float in [2^25, 2^26). */
        CHECK(std::nextafter(33554432.0f, 1e30f) - 33554432.0f == 4.0f, "Ex 15.14");

        /* 15.15: closed form and the excess of the theory companion's first value. */
        long long tenths = 0;
        for (std::size_t i = 0; i < (1u << 20); ++i) tenths += static_cast<long long>(i % 1000);
        CHECK(tenths == 523476000LL + 165600LL, "Ex 15.15 closed form");
        CHECK(std::fabs(0.1 * 499.5 * 1048576.0 - 52364160.0 - 12211.2) < 1e-6, "Ex 15.15 excess");

        /* 15.17: FMA in float. */
        volatile float va = 1.0f + std::ldexp(1.0f, -12);
        const float fa = va, fc = -(1.0f + std::ldexp(1.0f, -11));
        CHECK(fa * fa + fc == 0.0f && std::fmaf(fa, fa, fc) == std::ldexp(1.0f, -24), "Ex 15.17");

        /* 15.19: Lyapunov estimate. */
        const double k = 54.0 + std::log2(0.1);
        CHECK(std::fabs(k - 50.68) < 0.01 && static_cast<int>(std::ceil(k)) == 51, "Ex 15.19");

        /* 15.20: sparse checks at frames 10 and 20 miss the transient desync. */
        std::string late = kLongScript;
        std::swap(late[8], late[9]);
        const auto a = replay(kLongScript, 42), b = replay(late, 42);
        CHECK(a[9] == b[9] && a[19] == b[19] && a[8] != b[8], "Ex 15.20");

        /* 15.22, 15.24, 15.25: sizes and limits. */
        CHECK(12 + 3600 * 60 == 216012, "Ex 15.22");
        CHECK(static_cast<int>(std::ceil(80.0 / (1000.0 / 60.0))) == 5, "Ex 15.24");
        CHECK(std::numeric_limits<int>::max() / 999 == 2149633, "Ex 15.25");
    }
    return book_finish(15);
}
