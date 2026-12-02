/* ============================================================================
 * ch14.cpp - worked examples for Chapter 14, "Concurrency: A Job System".
 *
 * Every threaded example prints only results that do not depend on how the
 * operating system schedules the threads: sums, counts, sorted lists, and
 * outcomes the C++ memory model guarantees. Timings are measured but never
 * printed; only loose orderings ("padded is faster than packed") are
 * asserted, each as the best of several rounds. No example contains a data
 * race: AddressSanitizer cannot see races, so the program is written to be
 * race-free by construction (ThreadSanitizer is described in the text).
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.cpp"
#undef main

#include <barrier>
#include <cstdio>
#include <deque>
#include <new>

namespace {

double now_ms()
{
    using namespace std::chrono;
    return duration<double, std::milli>(steady_clock::now().time_since_epoch()).count();
}

/* Run f(0) .. f(n-1) on n fresh threads and return the wall time in ms. */
template <typename F>
double time_threads(int n, F f)
{
    const double t0 = now_ms();
    std::vector<std::thread> threads;
    for (int t = 0; t < n; ++t) threads.emplace_back(f, t);
    for (std::thread& th : threads) th.join();
    return now_ms() - t0;
}

/* Best of `rounds` runs of a timed callable. */
template <typename F>
double best_of(int rounds, F f)
{
    double best = 1e300;
    for (int r = 0; r < rounds; ++r) best = std::min(best, f());
    return best;
}

/* Amdahl's law and its inverse. */
double amdahl(double f, double p) { return 1.0 / ((1.0 - f) + f / p); }
double amdahl_fit(double S, double p) { return (1.0 - 1.0 / S) / (1.0 - 1.0 / p); }

/* The two layouts of the false-sharing experiment. Packed is aligned to a
 * line so that its four counters are guaranteed to share ONE line. */
struct alignas(64) Packed {
    std::atomic<long> c[4];
};
struct alignas(64) Padded {
    std::atomic<long> c;
};

/* A sequential model of a work-stealing deque: the owner works at the
 * bottom (LIFO), thieves take from the top (FIFO). */
struct StealDeque {
    std::deque<int> d;
    void push(int job) { d.push_back(job); }
    bool pop(int& job)
    {
        if (d.empty()) return false;
        job = d.back();
        d.pop_back();
        return true;
    }
    bool steal(int& job)
    {
        if (d.empty()) return false;
        job = d.front();
        d.pop_front();
        return true;
    }
};

struct Triple {
    int a, b, c;
};
struct Quad {
    long a, b;
};

} // namespace

int main()
{
    std::printf("Chapter 14 worked examples\n");

    /* ------------------------------------------------------------------ */
    example("14.1", "Four threads, four private slots");
    {
        std::vector<long long> partial(4, 0);
        std::vector<std::thread> threads;
        for (int t = 0; t < 4; ++t) {
            threads.emplace_back([t, &partial] {
                long long s = 0;
                for (long long k = 100LL * t + 1; k <= 100LL * (t + 1); ++k) s += k * k;
                partial[static_cast<std::size_t>(t)] = s;
            });
        }
        for (std::thread& th : threads) th.join();
        const long long total = std::accumulate(partial.begin(), partial.end(), 0LL);
        auto sq = [](long long n) { return n * (n + 1) * (2 * n + 1) / 6; };
        std::printf("partials: %lld %lld %lld %lld\n", partial[0], partial[1], partial[2], partial[3]);
        std::printf("total = %lld, formula 400*401*801/6 = %lld\n", total, sq(400));
        for (int t = 0; t < 4; ++t)
            CHECK(partial[static_cast<std::size_t>(t)] == sq(100LL * (t + 1)) - sq(100LL * t),
                  "partial %d", t);
        CHECK(total == 21413400LL && total == sq(400), "sum of squares 1..400");
    }

    /* ------------------------------------------------------------------ */
    example("14.2", "joinable() and std::jthread");
    {
        std::thread empty;
        const bool j0 = empty.joinable();
        int answer = 0;
        std::thread worker([&answer] { answer = 6 * 7; });
        const bool j1 = worker.joinable();
        worker.join();
        const bool j2 = worker.joinable();
        std::printf("default-constructed: joinable=%d; running: joinable=%d; after join: joinable=%d\n",
                    j0, j1, j2);
        std::printf("value written by the thread, read after join: %d\n", answer);
        CHECK(!j0 && j1 && !j2, "joinable states");
        CHECK(answer == 42, "join synchronizes");

        int frames = 0;
        {
            std::jthread loader([&frames] {
                for (int i = 0; i < 3; ++i) ++frames;
            });
        } /* the jthread joins here, in its destructor */
        std::printf("std::jthread joined in its destructor: frames = %d\n", frames);
        CHECK(frames == 3, "jthread joined");
    }

    /* ------------------------------------------------------------------ */
    example("14.3", "A shared counter: atomic and mutex");
    {
        std::atomic<int> counter{ 0 };
        int locked_counter = 0;
        std::mutex m;
        std::vector<std::thread> threads;
        for (int j = 0; j < 8; ++j) {
            threads.emplace_back([&] {
                for (int i = 0; i < 10000; ++i) {
                    counter.fetch_add(1, std::memory_order_relaxed);
                    std::lock_guard<std::mutex> lock(m);
                    ++locked_counter;
                }
            });
        }
        for (std::thread& th : threads) th.join();
        std::printf("8 threads x 10000 increments: atomic %d, mutex-protected int %d\n",
                    counter.load(), locked_counter);
        CHECK(counter.load() == 80000 && locked_counter == 80000, "no lost updates");
    }

    /* ------------------------------------------------------------------ */
    example("14.4", "Lock-free atomics and a CAS loop");
    {
        std::printf("sizeof(std::atomic<long>) = %zu, alignof = %zu\n", sizeof(std::atomic<long>),
                    alignof(std::atomic<long>));
        std::printf("always lock-free: int %d, long %d, void* %d, Triple(12 B) %d, Quad(16 B) %d\n",
                    std::atomic<int>::is_always_lock_free, std::atomic<long>::is_always_lock_free,
                    std::atomic<void*>::is_always_lock_free, std::atomic<Triple>::is_always_lock_free,
                    std::atomic<Quad>::is_always_lock_free);
        CHECK(sizeof(std::atomic<long>) == sizeof(long) && alignof(std::atomic<long>) == 8, "atomic<long> layout");
        CHECK(std::atomic<int>::is_always_lock_free && std::atomic<long>::is_always_lock_free &&
                  std::atomic<void*>::is_always_lock_free,
              "scalars lock-free");
        CHECK(!std::atomic<Triple>::is_always_lock_free && !std::atomic<Quad>::is_always_lock_free,
              "12- and 16-byte structs are not lock-free with GCC");

        std::atomic<int> best{ -1 };
        std::vector<std::thread> threads;
        for (int t = 0; t < 4; ++t) {
            threads.emplace_back([t, &best] {
                for (int k = 0; k < 1000; ++k) {
                    const int v = (k * 37 + t * 11) % 1000; /* some scores */
                    int cur = best.load(std::memory_order_relaxed);
                    while (v > cur && !best.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {
                    }
                }
            });
        }
        for (std::thread& th : threads) th.join();
        std::printf("atomic maximum of 4000 scores via compare_exchange_weak: %d\n", best.load());
        CHECK(best.load() == 999, "CAS max");
    }

    /* ------------------------------------------------------------------ */
    example("14.5", "Message passing with release and acquire");
    {
        struct Payload {
            int value;
            int checksum;
        };
        int good = 0;
        const int rounds = 200;
        for (int r = 0; r < rounds; ++r) {
            Payload payload{ 0, 0 };   /* plain, non-atomic data */
            std::atomic<bool> ready{ false };
            int seen_value = -1, seen_check = -1;
            std::thread consumer([&] {
                while (!ready.load(std::memory_order_acquire)) {
                }
                seen_value = payload.value;
                seen_check = payload.checksum;
            });
            std::thread producer([&] {
                payload.value = 42;
                payload.checksum = 42 * 3;
                ready.store(true, std::memory_order_release);
            });
            producer.join();
            consumer.join();
            good += (seen_value == 42 && seen_check == 126);
        }
        std::printf("consumer saw the complete payload in %d of %d rounds\n", good, rounds);
        CHECK(good == rounds, "release/acquire publishes the payload");
    }

    /* ------------------------------------------------------------------ */
    example("14.6", "The store-buffering test under seq_cst");
    {
        std::atomic<int> x{ 0 }, y{ 0 };
        const int trials = 20000;
        std::vector<int> r1(trials), r2(trials);
        std::barrier sync(2);
        std::thread a([&] {
            for (int i = 0; i < trials; ++i) {
                sync.arrive_and_wait();
                x.store(1);                          /* seq_cst by default */
                r1[static_cast<std::size_t>(i)] = y.load();
                sync.arrive_and_wait();
                x.store(0, std::memory_order_relaxed);
            }
        });
        std::thread b([&] {
            for (int i = 0; i < trials; ++i) {
                sync.arrive_and_wait();
                y.store(1);
                r2[static_cast<std::size_t>(i)] = x.load();
                sync.arrive_and_wait();
                y.store(0, std::memory_order_relaxed);
            }
        });
        a.join();
        b.join();
        int both_zero = 0;
        for (int i = 0; i < trials; ++i)
            both_zero += (r1[static_cast<std::size_t>(i)] == 0 && r2[static_cast<std::size_t>(i)] == 0);
        std::printf("trials %d, outcome r1 == 0 && r2 == 0 observed %d times\n", trials, both_zero);
        CHECK(both_zero == 0, "seq_cst forbids (0,0)");
    }

    /* ------------------------------------------------------------------ */
    example("14.7", "Relaxed loads respect one variable's order");
    {
        std::atomic<long> progress{ 0 };
        const long target = 200000;
        bool monotone = true;
        long last = 0, reads = 0;
        std::thread writer([&] {
            for (long i = 1; i <= target; ++i) progress.store(i, std::memory_order_relaxed);
        });
        std::thread reader([&] {
            for (;;) {
                const long v = progress.load(std::memory_order_relaxed);
                ++reads;
                if (v < last) monotone = false;
                last = v;
                if (v == target) break;
            }
        });
        writer.join();
        reader.join();
        std::printf("reader's values never decreased: %s; final value %ld\n", monotone ? "yes" : "no", last);
        CHECK(monotone && last == target && reads >= 1, "read-read coherence");
    }

    /* ------------------------------------------------------------------ */
    example("14.8", "A vector shared under std::lock_guard");
    {
        std::vector<int> ids;
        std::mutex m;
        std::vector<std::thread> threads;
        for (int t = 0; t < 4; ++t) {
            threads.emplace_back([t, &ids, &m] {
                for (int k = 0; k < 5; ++k) {
                    std::lock_guard<std::mutex> lock(m);
                    ids.push_back(t * 5 + k);
                }
            });
        }
        for (std::thread& th : threads) th.join();
        std::sort(ids.begin(), ids.end());
        std::printf("%zu ids after sorting:", ids.size());
        for (int id : ids) std::printf(" %d", id);
        std::printf("\n");
        bool ok = ids.size() == 20;
        for (std::size_t i = 0; ok && i < ids.size(); ++i) ok = ids[i] == static_cast<int>(i);
        CHECK(ok, "all 20 ids present exactly once");
    }

    /* ------------------------------------------------------------------ */
    example("14.9", "A producer and a consumer on a condition variable");
    {
        std::queue<int> q;
        std::mutex m;
        std::condition_variable cv;
        bool done = false;
        long long sum = 0;
        int received = 0;
        std::thread consumer([&] {
            for (;;) {
                std::unique_lock<std::mutex> lock(m);
                cv.wait(lock, [&] { return done || !q.empty(); });
                if (q.empty()) return;          /* done, and nothing left */
                const int item = q.front();
                q.pop();
                lock.unlock();
                sum += item;
                ++received;
            }
        });
        for (int i = 1; i <= 100; ++i) {
            {
                std::lock_guard<std::mutex> lock(m);
                q.push(i);
            }
            cv.notify_one();
        }
        {
            std::lock_guard<std::mutex> lock(m);
            done = true;
        }
        cv.notify_one();
        consumer.join();
        std::printf("consumer received %d items, sum %lld (100*101/2 = %d)\n", received, sum, 100 * 101 / 2);
        CHECK(received == 100 && sum == 5050, "every item delivered once");
    }

    /* ------------------------------------------------------------------ */
    example("14.10", "Submitting jobs to the course's ThreadPool");
    {
        std::atomic<int> sum{ 0 }, ran{ 0 };
        {
            ThreadPool pool(4);
            for (int i = 0; i < 100; ++i) {
                pool.submit([i, &sum, &ran] {
                    sum.fetch_add(i, std::memory_order_relaxed);
                    ran.fetch_add(1, std::memory_order_relaxed);
                });
            }
            pool.wait_idle();
            std::printf("100 jobs ran: %d; sum of job indices %d (99*100/2 = %d)\n", ran.load(), sum.load(),
                        99 * 100 / 2);
        }
        CHECK(ran.load() == 100 && sum.load() == 4950, "pool ran every job once");
    }

    /* ------------------------------------------------------------------ */
    example("14.11", "wait_idle() as the frame barrier");
    {
        ThreadPool pool(4);
        std::vector<int> pos(8, 0);
        bool ok = true;
        for (int frame = 1; frame <= 3; ++frame) {
            for (std::size_t i = 0; i < pos.size(); ++i) {
                pool.submit([i, &pos] { pos[i] += static_cast<int>(i); }); /* velocity = i */
            }
            pool.wait_idle(); /* every write above happens before the reads below */
            std::printf("frame %d positions:", frame);
            for (std::size_t i = 0; i < pos.size(); ++i) {
                std::printf(" %d", pos[i]);
                ok = ok && pos[i] == frame * static_cast<int>(i);
            }
            std::printf("\n");
        }
        CHECK(ok, "positions equal frame * velocity after each barrier");
    }

    /* ------------------------------------------------------------------ */
    example("14.12", "The destructor drains the queue");
    {
        std::atomic<int> ran{ 0 };
        {
            ThreadPool pool(2);
            for (int i = 0; i < 50; ++i) pool.submit([&ran] { ran.fetch_add(1, std::memory_order_relaxed); });
        } /* no wait_idle(): ~ThreadPool runs what is queued, then joins */
        std::printf("jobs submitted 50, jobs run before the pool was gone %d\n", ran.load());
        CHECK(ran.load() == 50, "destructor drains");
    }

    /* ------------------------------------------------------------------ */
    example("14.13", "The course's parallel sum");
    {
        ThreadPool pool(4);
        const std::size_t N = 1000000, CHUNKS = 4, chunk_size = N / CHUNKS;
        std::vector<int> data(N);
        for (std::size_t i = 0; i < N; i++) data[i] = static_cast<int>(i % 100);
        std::vector<long long> partial(CHUNKS, 0);
        for (std::size_t c = 0; c < CHUNKS; c++) {
            pool.submit([c, chunk_size, &data, &partial] {
                long long sum = 0;
                for (std::size_t i = c * chunk_size; i < (c + 1) * chunk_size; i++) sum += data[i];
                partial[c] = sum;
            });
        }
        pool.wait_idle();
        const long long total = std::accumulate(partial.begin(), partial.end(), 0LL);
        const long long expected = std::accumulate(data.begin(), data.end(), 0LL);
        std::printf("partials: %lld %lld %lld %lld\n", partial[0], partial[1], partial[2], partial[3]);
        std::printf("parallel sum = %lld, serial sum = %lld -> %s\n", total, expected,
                    total == expected ? "match" : "MISMATCH");
        CHECK(total == expected && total == 10000LL * 4950, "parallel sum = 10000 * 4950");
        for (long long p : partial) CHECK(p == 2500LL * 4950, "each chunk is 2500 cycles of 0..99");
        CHECK(sizeof(long long) * CHUNKS == 32, "the four partials fit in 32 bytes");
    }

    /* ------------------------------------------------------------------ */
    example("14.14", "When N is not a multiple of the chunk count");
    {
        ThreadPool pool(4);
        const std::size_t N = 1000003, CHUNKS = 4;
        std::vector<int> data(N);
        for (std::size_t i = 0; i < N; i++) data[i] = static_cast<int>(i % 100);
        const long long expected = std::accumulate(data.begin(), data.end(), 0LL);
        std::vector<long long> naive(CHUNKS, 0), fixed(CHUNKS, 0);
        const std::size_t chunk_size = N / CHUNKS;
        for (std::size_t c = 0; c < CHUNKS; c++) {
            pool.submit([=, &data, &naive] {
                long long s = 0;
                for (std::size_t i = c * chunk_size; i < (c + 1) * chunk_size; i++) s += data[i];
                naive[c] = s;
            });
            pool.submit([=, &data, &fixed] {
                const std::size_t begin = N * c / CHUNKS, end = N * (c + 1) / CHUNKS;
                long long s = 0;
                for (std::size_t i = begin; i < end; i++) s += data[i];
                fixed[c] = s;
            });
        }
        pool.wait_idle();
        const long long n_sum = std::accumulate(naive.begin(), naive.end(), 0LL);
        const long long f_sum = std::accumulate(fixed.begin(), fixed.end(), 0LL);
        std::printf("N = %zu: chunk_size = %zu covers %zu elements\n", N, chunk_size, chunk_size * CHUNKS);
        std::printf("serial %lld, N/CHUNKS chunks %lld (short by %lld), N*c/CHUNKS bounds %lld\n", expected,
                    n_sum, expected - n_sum, f_sum);
        CHECK(expected == 49500003LL && n_sum == 49500000LL && f_sum == expected, "remainder handling");
    }

    /* ------------------------------------------------------------------ */
    example("14.15", "Job granularity: tiny jobs against big ones");
    {
        const std::size_t N = 100000;
        std::vector<int> data(N);
        for (std::size_t i = 0; i < N; i++) data[i] = static_cast<int>(i % 100);
        ThreadPool pool(4);
        long long tiny_sum = 0, big_sum = 0;
        bool slower = false;
        for (int attempt = 0; attempt < 5 && !slower; ++attempt) {
            std::atomic<long long> acc{ 0 };
            const double t_tiny = best_of(2, [&] {
                acc.store(0);
                const double t0 = now_ms();
                for (std::size_t i = 0; i < N; i++)
                    pool.submit([i, &data, &acc] { acc.fetch_add(data[i], std::memory_order_relaxed); });
                pool.wait_idle();
                return now_ms() - t0;
            });
            tiny_sum = acc.load();
            std::vector<long long> part(4 * 8, 0);
            const double t_big = best_of(2, [&] {
                const double t0 = now_ms();
                for (std::size_t c = 0; c < 4; c++)
                    pool.submit([c, N, &data, &part] {
                        long long s = 0;
                        for (std::size_t i = N * c / 4; i < N * (c + 1) / 4; i++) s += data[i];
                        part[c * 8] = s;
                    });
                pool.wait_idle();
                return now_ms() - t0;
            });
            big_sum = std::accumulate(part.begin(), part.end(), 0LL);
            slower = t_tiny > 2.0 * t_big;
        }
        std::printf("%zu one-element jobs: sum %lld; 4 chunk jobs: sum %lld\n", N, tiny_sum, big_sum);
        std::printf("the one-element version is more than twice as slow: %s\n", slower ? "yes" : "no");
        CHECK(tiny_sum == 4950000LL && big_sum == 4950000LL, "both sums are 1000 * 4950");
        CHECK(slower, "tiny jobs are slower");
    }

    /* ------------------------------------------------------------------ */
    example("14.16", "Amdahl's law");
    {
        const double fs[] = { 0.5, 0.9, 0.95, 0.99 };
        std::printf("   f      p=2     p=4     p=8    p=16   limit 1/(1-f)\n");
        for (double f : fs) {
            std::printf("%5.2f", f);
            for (double p : { 2.0, 4.0, 8.0, 16.0 }) std::printf("  %6.3f", amdahl(f, p));
            std::printf("  %8.1f\n", 1.0 / (1.0 - f));
        }
        CHECK_CLOSE(amdahl(0.95, 4), 1.0 / (0.05 + 0.2375), 1e-12, "S(4) at f = 0.95");
        CHECK_CLOSE(amdahl(0.95, 4), 3.478, 1e-3, "S(4) = 3.478");
        CHECK_CLOSE(amdahl(0.5, 16), 32.0 / 17.0, 1e-12, "S(16) at f = 0.5");
        CHECK_CLOSE(amdahl(0.99, 1e12), 100.0, 1e-6, "limit 1/(1-f)");
        CHECK_CLOSE(amdahl(0.9, 16), 6.4, 1e-12, "S(16) at f = 0.9");
    }

    /* ------------------------------------------------------------------ */
    example("14.17", "Fitting f to measured speedups");
    {
        struct Point {
            double p, S;
        } pts[] = { { 2, 1.19 }, { 4, 1.76 }, { 4, 1.95 } };
        for (const Point& q : pts)
            std::printf("p = %.0f, S = %.2f  ->  f = %.3f\n", q.p, q.S, amdahl_fit(q.S, q.p));
        CHECK_CLOSE(amdahl_fit(1.19, 2), 2.0 * (1.0 - 1.0 / 1.19), 1e-12, "fit at p=2");
        CHECK_CLOSE(amdahl_fit(1.19, 2), 0.319, 1e-3, "f(p=2) = 0.319");
        CHECK_CLOSE(amdahl_fit(1.76, 4), 0.576, 1e-3, "f(p=4) = 0.576");
        CHECK_CLOSE(amdahl_fit(1.95, 4), 0.650, 1e-3, "f(p=4, second run) = 0.650");
        CHECK_CLOSE(amdahl(amdahl_fit(1.76, 4), 4), 1.76, 1e-12, "the fit reproduces its own point");
        std::printf("f from p=2 predicts S(4) = %.2f, measured 1.76\n", amdahl(amdahl_fit(1.19, 2), 4));
        CHECK_CLOSE(amdahl(amdahl_fit(1.19, 2), 4), 1.315, 1e-3, "prediction 1.31");
    }

    /* ------------------------------------------------------------------ */
    example("14.18", "Little's law for one core");
    {
        const double bw = 9.1e9, lat = 130e-9;
        const double inflight = bw * lat;
        std::printf("9.1 GB/s x 130 ns = %.0f bytes in flight = %.1f cache lines\n", inflight, inflight / 64);
        CHECK_CLOSE(inflight, 1183.0, 1e-9, "1183 bytes");
        CHECK(inflight / 64 > 18 && inflight / 64 < 19, "about 18 lines");
        const double secs_1t = 31.97e-3, secs_4t = 18.14e-3, mb = 128.0 * 1048576.0;
        std::printf("128 MiB summed in 31.97 ms = %.1f GB/s; in 18.14 ms = %.1f GB/s\n", mb / secs_1t / 1e9,
                    mb / secs_4t / 1e9);
        CHECK_CLOSE(mb / secs_1t / 1e9, 4.198, 1e-3, "1T bandwidth");
        CHECK_CLOSE(mb / secs_4t / 1e9, 7.399, 1e-3, "4T bandwidth");
        CHECK(mb / secs_1t / 1e9 < 9.1 / 2 && mb / secs_4t / 1e9 < 9.1, "below the one-core streaming rate");
    }

    /* ------------------------------------------------------------------ */
    example("14.19", "Parallel sum on 1, 2 and 4 threads");
    {
        const std::size_t n = std::size_t{ 1 } << 22; /* 16 MiB of int */
        std::vector<int> data(n);
        for (std::size_t i = 0; i < n; ++i) data[i] = static_cast<int>(i % 100);
        const long long expect = std::accumulate(data.begin(), data.end(), 0LL);
        bool all_match = true, faster = false;
        for (int attempt = 0; attempt < 10 && !faster; ++attempt) {
            double t[5] = {};
            for (int threads : { 1, 2, 4 }) {
                t[threads] = best_of(3, [&] {
                    std::vector<long long> part(static_cast<std::size_t>(threads) * 8, 0); /* 64 B apart */
                    const double ms = time_threads(threads, [&](int k) {
                        const std::size_t b = n / threads * k, e = n / threads * (k + 1);
                        long long s = 0;
                        for (std::size_t i = b; i < e; ++i) s += data[i];
                        part[static_cast<std::size_t>(k) * 8] = s;
                    });
                    all_match = all_match && std::accumulate(part.begin(), part.end(), 0LL) == expect;
                    return ms;
                });
            }
            faster = t[4] < t[1];
        }
        std::printf("sum of %zu ints = %lld on 1, 2 and 4 threads: %s\n", n, expect,
                    all_match ? "all equal" : "MISMATCH");
        std::printf("4 threads faster than 1: %s\n", faster ? "yes" : "no");
        CHECK(all_match && expect == 41943LL * 4950 + (0 + 1 + 2 + 3) && expect == 207617856LL,
              "sums agree");
        CHECK(faster, "4 threads beat 1");
    }

    /* ------------------------------------------------------------------ */
    example("14.20", "Layouts: one line or four");
    {
        Packed probe{};
        const auto base = reinterpret_cast<std::uintptr_t>(&probe);
        std::printf("sizeof(Packed) = %zu, alignof(Packed) = %zu; counter offsets:", sizeof(Packed),
                    alignof(Packed));
        bool same_line = true;
        for (int k = 0; k < 4; ++k) {
            const auto a = reinterpret_cast<std::uintptr_t>(&probe.c[k]);
            std::printf(" %zu", static_cast<std::size_t>(a - base));
            same_line = same_line && a / 64 == base / 64;
        }
        std::printf("\n");
        Padded arr[4]{};
        const std::size_t stride = static_cast<std::size_t>(reinterpret_cast<char*>(&arr[1]) - reinterpret_cast<char*>(&arr[0]));
        std::printf("sizeof(Padded) = %zu, stride of Padded[4] = %zu bytes\n", sizeof(Padded), stride);
        std::printf("std::hardware_destructive_interference_size = %zu\n",
                    std::hardware_destructive_interference_size);
        CHECK(sizeof(Packed) == 64 && alignof(Packed) == 64 && same_line, "Packed is one line");
        CHECK(sizeof(Padded) == 64 && stride == 64, "Padded is one line each");
        CHECK(std::hardware_destructive_interference_size == 64, "interference size");
    }

    /* ------------------------------------------------------------------ */
    example("14.21", "False sharing, measured");
    {
        const long iters = 300000;
        bool slower = false, counts_ok = true;
        for (int attempt = 0; attempt < 10 && !slower; ++attempt) {
            Packed packed{};
            Padded padded[4]{};
            const double t_packed = best_of(3, [&] {
                return time_threads(4, [&](int t) {
                    for (long i = 0; i < iters; ++i) packed.c[t].fetch_add(1, std::memory_order_relaxed);
                });
            });
            const double t_padded = best_of(3, [&] {
                return time_threads(4, [&](int t) {
                    for (long i = 0; i < iters; ++i) padded[t].c.fetch_add(1, std::memory_order_relaxed);
                });
            });
            for (int t = 0; t < 4; ++t)
                counts_ok = counts_ok && packed.c[t].load() == 3 * iters && padded[t].c.load() == 3 * iters;
            slower = t_packed > 1.2 * t_padded;
        }
        std::printf("4 threads x 3 rounds x %ld fetch_add: every counter = %ld in both layouts: %s\n", iters,
                    3 * iters, counts_ok ? "yes" : "no");
        std::printf("same-line layout at least 1.2x slower than padded: %s\n", slower ? "yes" : "no");
        CHECK(counts_ok, "counts exact");
        CHECK_CLOSE(238.3 / 72.6, 3.3, 0.01, "THEORY.md's run: 3.3x");
        CHECK(slower, "false sharing costs time");
    }

    /* ------------------------------------------------------------------ */
    example("14.22", "Plain load and store on a shared line");
    {
        const long iters = 300000;
        Packed packed{};
        time_threads(4, [&](int t) {
            for (long i = 0; i < iters; ++i)
                packed.c[t].store(packed.c[t].load(std::memory_order_relaxed) + 1, std::memory_order_relaxed);
        });
        std::printf("4 threads x %ld load+store on their own counter in one line:", iters);
        bool ok = true;
        for (int t = 0; t < 4; ++t) {
            std::printf(" %ld", packed.c[t].load());
            ok = ok && packed.c[t].load() == iters;
        }
        std::printf("\n");
        CHECK(ok, "single writer per counter: load+store is exact");
    }

    /* ------------------------------------------------------------------ */
    example("14.23", "Overhead against work per job");
    {
        const double o = 1.0; /* microseconds of scheduling overhead per job */
        const double ws[] = { 0.1, 1.0, 10.0, 100.0 };
        std::printf("overhead 1 us per job; efficiency w/(w+o):");
        for (double w : ws) std::printf("  w=%g us: %.1f%%", w, 100.0 * w / (w + o));
        std::printf("\n");
        CHECK_CLOSE(100.0 * 0.1 / 1.1, 9.0909, 1e-4, "9.1%");
        CHECK_CLOSE(100.0 * 100.0 / 101.0, 99.0099, 1e-4, "99.0%");
        const int jobs_per_frame = 2000;
        std::printf("%d jobs per frame x 1 us = %.1f ms of a 16.7 ms frame (%.0f%%)\n", jobs_per_frame,
                    jobs_per_frame * o / 1000.0, 100.0 * jobs_per_frame * o / 1000.0 / (1000.0 / 60.0));
        CHECK_CLOSE(jobs_per_frame * o / 1000.0 / (1000.0 / 60.0), 0.12, 1e-12, "12% of a frame");
    }

    /* ------------------------------------------------------------------ */
    example("14.24", "A work-stealing deque, step by step");
    {
        StealDeque dq;
        for (int j = 1; j <= 6; ++j) dq.push(j);
        int job = 0;
        std::printf("owner pushes 1..6\n");
        std::printf("owner pops:");
        for (int k = 0; k < 2; ++k) {
            dq.pop(job);
            std::printf(" %d", job);
        }
        std::printf("   (LIFO: the freshest job, still in cache)\n");
        std::printf("thief steals:");
        int stolen[2];
        for (int k = 0; k < 2; ++k) {
            dq.steal(job);
            stolen[k] = job;
            std::printf(" %d", job);
        }
        std::printf("   (FIFO: the oldest job)\n");
        std::printf("left in the deque:");
        for (int v : dq.d) std::printf(" %d", v);
        std::printf("\n");
        CHECK(stolen[0] == 1 && stolen[1] == 2 && dq.d.size() == 2 && dq.d[0] == 3 && dq.d[1] == 4,
              "deque order");
        int a = 0, b = 0;
        StealDeque one;
        one.push(7);
        const bool owner_got = one.pop(a);
        const bool thief_got = one.steal(b);
        std::printf("one job left: owner pop -> %s, thief steal -> %s\n", owner_got ? "7" : "empty",
                    thief_got ? "7" : "empty");
        CHECK(owner_got && !thief_got && a == 7, "exactly one side gets the last job");
    }

    /* ================================================================== */
    std::printf("\n--- Exercise answers\n");
    {
        /* Exercise 14.11: three lock acquisitions per job */
        const long jobs = 100000, locks_per_job = 3; /* submit, pop, finish */
        std::printf("Ex 14.11: %ld jobs x %ld = %ld mutex acquisitions\n", jobs, locks_per_job, jobs * locks_per_job);
        CHECK(jobs * locks_per_job == 300000, "300,000 acquisitions");
        /* Exercise 14.14: Amdahl at f = 0.9 */
        std::printf("Ex 14.14: S(4) = %.3f, limit %.0f, S(36) = %.3f, S(36)/S(4) = %.1f\n", amdahl(0.9, 4),
                    1.0 / (1.0 - 0.9), amdahl(0.9, 36), amdahl(0.9, 36) / amdahl(0.9, 4));
        CHECK_CLOSE(amdahl(0.9, 4), 1.0 / 0.325, 1e-12, "S(4) = 1/0.325");
        CHECK_CLOSE(amdahl(0.9, 4), 3.077, 1e-3, "3.077");
        CHECK_CLOSE(1.0 / (1.0 - 0.9), 10.0, 1e-12, "limit 10");
        CHECK_CLOSE(amdahl(0.9, 36), 0.8 * 10.0, 1e-12, "p = 36 reaches 80% of the limit");
        CHECK_CLOSE(0.9 / 36, 0.025, 1e-12, "0.9/p = 0.025");
        CHECK(amdahl(0.9, 35) < 8.0, "35 threads are not enough");
        CHECK_CLOSE(amdahl(0.9, 36) / amdahl(0.9, 4), 2.6, 1e-12, "factor 2.6");
        /* Exercise 14.15: the fits disagree by 0.257 */
        std::printf("Ex 14.15: f(p=4) - f(p=2) = %.3f\n", amdahl_fit(1.76, 4) - amdahl_fit(1.19, 2));
        CHECK_CLOSE(amdahl_fit(1.76, 4) - amdahl_fit(1.19, 2), 0.26, 5e-3, "fits differ by about 0.26");
        /* Exercise 14.16: four partials in 32 bytes, 250,000 additions per job */
        CHECK(sizeof(long long) * 4 == 32 && 1000000 / 4 == 250000, "32 bytes, 250,000 additions");
        /* Exercise 14.17: eight long longs are one line */
        CHECK(sizeof(long long) * 8 == 64, "8 partials span 64 bytes");
        CHECK(__STDCPP_DEFAULT_NEW_ALIGNMENT__ == 16, "operator new aligns to 16");
        /* Exercise 14.19: 90% efficiency needs w = 9 o */
        const double w = 0.9 * 1.0 / (1.0 - 0.9);
        std::printf("Ex 14.19: w = %.0f us for 90%% efficiency = %.0f particles at 10 ns\n", w, w * 1000.0 / 10.0);
        CHECK_CLOSE(w, 9.0, 1e-12, "w = 9 us");
        CHECK_CLOSE(w / (w + 1.0), 0.9, 1e-12, "efficiency 90%");
        CHECK_CLOSE(w * 1000.0 / 10.0, 900.0, 1e-9, "900 particles");
        /* Example 14.1 text: the partial for 101..200 is S(200) - S(100) */
        CHECK(2686700LL - 338350LL == 2348350LL && 200LL * 201 * 401 / 6 == 2686700LL, "S(200) - S(100)");
    }

    return book_finish(14);
}
