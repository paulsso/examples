/* ============================================================================
 * ch07.cpp - worked examples for Chapter 7 (Memory and Performance).
 *
 * Every number the chapter states is printed here and checked with CHECK or
 * CHECK_CLOSE. The course's own code (ArenaAllocator, ObjectPool,
 * ParticleAoS, ParticlesSoA, Vec2) is reused by including main.cpp with its
 * main() renamed. The course's original arena and pool, whose unchecked
 * preconditions the chapter takes apart, are copied below into namespace
 * first_version; main.cpp now has the fixed versions.
 *
 * The build adds AddressSanitizer, LeakSanitizer and UBSan. Timings are
 * never printed: the measured examples (pointer chase, streaming, AoS vs
 * SoA) print and assert only orderings and loose ratios. The timed kernels
 * of the streaming and AoS/SoA examples are compiled without sanitizer
 * instrumentation (no_sanitize), so they measure the memory system and not
 * the sanitizer's shadow-memory checks; their results are still checked.
 * ========================================================================== */

#define main course_main
#include "../../main.cpp"
#undef main

#include "book_check.h"

#include <cstdio>
#include <cstring>
#include <limits>
#include <memory_resource>
#include <new>
#include <set>
#include <type_traits>

/* ---------------------------------------------------------------------------
 * Shared helpers
 * ------------------------------------------------------------------------- */

static const char* yesno(bool b) { return b ? "yes" : "no"; }

/* Best of k runs of f, in nanoseconds. Never printed: only compared. */
template <typename F>
static double best_ns(F f, int k = 3)
{
    double best = 1e300;
    for (int i = 0; i < k; ++i) {
        auto t0 = std::chrono::steady_clock::now();
        f();
        auto t1 = std::chrono::steady_clock::now();
        double ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
        if (ns < best) best = ns;
    }
    return best;
}

/* The book's platform (lscpu): 48 KiB L1d and 2 MiB L2 per core, 260 MiB L3. */
constexpr std::size_t kL1 = 48u << 10, kL2 = 2u << 20, kL3 = 260u << 20;
constexpr std::size_t kLine = 64, kPage = 4096;

/* Number of distinct 64-byte lines touched by byte offsets [off, off+len)
 * of each accessed element, for a line-aligned base. */
static std::size_t lines_touched(const std::vector<std::size_t>& offsets, std::size_t len)
{
    std::set<std::size_t> lines;
    for (std::size_t o : offsets)
        for (std::size_t b = o; b < o + len; ++b) lines.insert(b / kLine);
    return lines.size();
}

/* ---------------------------------------------------------------------------
 * 7.1  Pointer chase (Sattolo) and streaming
 * ------------------------------------------------------------------------- */

struct alignas(64) Node {
    Node* next;
};

/* Sattolo's algorithm: a uniformly random permutation with a single cycle.
 * mt19937_64's output is fixed by the standard, so the permutation is the
 * same on every conforming implementation (unlike uniform_int_distribution).
 * The modulo has a negligible bias for these n. */
static std::vector<std::size_t> sattolo(std::size_t n, std::uint64_t seed)
{
    std::vector<std::size_t> perm(n);
    std::iota(perm.begin(), perm.end(), std::size_t{ 0 });
    std::mt19937_64 rng(seed);
    for (std::size_t i = n - 1; i > 0; --i) {
        std::size_t j = static_cast<std::size_t>(rng() % i);         /* j in [0, i-1] */
        std::swap(perm[i], perm[j]);
    }
    return perm;
}

static std::vector<std::size_t> fisher_yates(std::size_t n, std::uint64_t seed)
{
    std::vector<std::size_t> perm(n);
    std::iota(perm.begin(), perm.end(), std::size_t{ 0 });
    std::mt19937_64 rng(seed);
    for (std::size_t i = n - 1; i > 0; --i) {
        std::size_t j = static_cast<std::size_t>(rng() % (i + 1));   /* j in [0, i] */
        std::swap(perm[i], perm[j]);
    }
    return perm;
}

static std::size_t count_cycles(const std::vector<std::size_t>& perm)
{
    std::vector<char> seen(perm.size(), 0);
    std::size_t cycles = 0;
    for (std::size_t s = 0; s < perm.size(); ++s) {
        if (seen[s]) continue;
        ++cycles;
        for (std::size_t i = s; !seen[i]; i = perm[i]) seen[i] = 1;
    }
    return cycles;
}

/* ns per dependent load over a working set of `bytes`. */
static double chase_ns(std::size_t bytes, std::size_t steps, std::size_t* visited)
{
    const std::size_t n = bytes / sizeof(Node);
    std::vector<Node> nodes(n);
    std::vector<std::size_t> perm = sattolo(n, 42);
    for (std::size_t i = 0; i < n; ++i) nodes[i].next = &nodes[perm[i]];

    /* Warm up, and count the tour length: back to node 0 after n steps. */
    Node* p = &nodes[0];
    std::size_t len = 0;
    do {
        p = p->next;
        ++len;
    } while (p != &nodes[0]);
    *visited = len;

    double ns = best_ns([&] {
        for (std::size_t i = 0; i < steps; ++i) p = p->next;
    });
    CHECK(p >= &nodes[0] && p < &nodes[0] + n, "chase stayed inside the array");
    return ns / static_cast<double>(steps);
}

__attribute__((no_sanitize("address", "undefined")))
static float stream_sum(const float* a, std::size_t n)
{
    float s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    for (std::size_t i = 0; i + 3 < n; i += 4) {
        s0 += a[i];
        s1 += a[i + 1];
        s2 += a[i + 2];
        s3 += a[i + 3];
    }
    return s0 + s1 + s2 + s3;
}

/* ---------------------------------------------------------------------------
 * 7.2  Allocators
 * ------------------------------------------------------------------------- */

/* A minimal standard allocator that counts its calls. */
static int g_alloc_calls = 0;
static std::size_t g_alloc_bytes = 0;

template <typename T>
struct CountingAllocator {
    using value_type = T;
    CountingAllocator() = default;
    template <typename U>
    CountingAllocator(const CountingAllocator<U>&) {}
    T* allocate(std::size_t n)
    {
        ++g_alloc_calls;
        g_alloc_bytes += n * sizeof(T);
        return std::allocator<T>{}.allocate(n);
    }
    void deallocate(T* p, std::size_t n) { std::allocator<T>{}.deallocate(p, n); }
};
template <typename T, typename U>
bool operator==(const CountingAllocator<T>&, const CountingAllocator<U>&) { return true; }

static void reset_counts()
{
    g_alloc_calls = 0;
    g_alloc_bytes = 0;
}

/* The first arena's rounding formula, and an independent one by division. */
static std::size_t round_up_mask(std::size_t off, std::size_t a) { return (off + a - 1) & ~(a - 1); }
static std::size_t round_up_div(std::size_t off, std::size_t a) { return (off + a - 1) / a * a; }

/* The course's first ArenaAllocator and ObjectPool, copied verbatim from
 * the original main.cpp: the arena aligns only the OFFSET, and the pool
 * neither checks release() nor resets a recycled slot. */
namespace first_version {
class ArenaAllocator {
public:
    explicit ArenaAllocator(std::size_t capacity)
        : buffer_(new unsigned char[capacity]), capacity_(capacity) {}

    ~ArenaAllocator() { delete[] buffer_; }

    ArenaAllocator(const ArenaAllocator&) = delete;
    ArenaAllocator& operator=(const ArenaAllocator&) = delete;

    /* Round the offset up to `alignment`, hand out the slot, bump. */
    void* allocate(std::size_t size, std::size_t alignment)
    {
        std::size_t aligned = (offset_ + alignment - 1) & ~(alignment - 1);
        if (aligned + size > capacity_) {
            return nullptr;                     /* arena exhausted */
        }
        offset_ = aligned + size;
        return buffer_ + aligned;
    }

    /* Typed convenience wrapper. */
    template <typename T>
    T* alloc_array(std::size_t n)
    {
        return static_cast<T*>(allocate(n * sizeof(T), alignof(T)));
    }

    void reset() { offset_ = 0; }               /* free EVERYTHING, O(1) */
    std::size_t used() const { return offset_; }

private:
    unsigned char* buffer_;
    std::size_t capacity_;
    std::size_t offset_ = 0;
};

template <typename T, std::size_t Capacity>
class ObjectPool {
public:
    ObjectPool()
    {
        free_.reserve(Capacity);
        /* Push indices in reverse so slot 0 is handed out first. */
        for (std::size_t i = Capacity; i-- > 0; ) {
            free_.push_back(i);
        }
    }

    /* acquire: O(1). Returns nullptr when the pool is exhausted —
     * in games, running out of bullets is handled, not fatal. */
    T* acquire()
    {
        if (free_.empty()) return nullptr;
        std::size_t index = free_.back();
        free_.pop_back();
        return &slots_[index];
    }

    /* release: O(1). Pointer arithmetic recovers the slot index. */
    void release(T* object)
    {
        std::size_t index = static_cast<std::size_t>(object - slots_.data());
        free_.push_back(index);
    }

    std::size_t available() const { return free_.size(); }

private:
    std::array<T, Capacity> slots_{};
    std::vector<std::size_t> free_;
};
} // namespace first_version

struct alignas(64) CacheLineCounter {
    std::uint64_t value[8];
};

/* A type with a non-trivial destructor, counting its lifetime events. */
static int g_ctor = 0, g_dtor = 0;
struct Tracked {
    std::string name;
    explicit Tracked(int i) : name("tracked object number " + std::to_string(i)) { ++g_ctor; }
    ~Tracked() { ++g_dtor; }
};

struct Bullet {
    Vec2 pos, vel;
};

/* A memory_resource that counts what it forwards upstream. */
class CountingResource : public std::pmr::memory_resource {
public:
    explicit CountingResource(std::pmr::memory_resource* up = std::pmr::new_delete_resource()) : up_(up) {}
    int calls = 0;
    std::size_t bytes = 0;

private:
    void* do_allocate(std::size_t b, std::size_t a) override
    {
        ++calls;
        bytes += b;
        return up_->allocate(b, a);
    }
    void do_deallocate(void* p, std::size_t b, std::size_t a) override
    {
        up_->deallocate(p, b, a);
    }
    bool do_is_equal(const std::pmr::memory_resource& o) const noexcept override { return this == &o; }
    std::pmr::memory_resource* up_;
};

/* ---------------------------------------------------------------------------
 * 7.3  Particle layouts
 * ------------------------------------------------------------------------- */

struct Padded {
    char a;
    double d;
    char b;
};
struct Packed {
    double d;
    char a;
    char b;
};
struct Flags1 {
    bool active;
    double x;
    bool visible;
    float t;
};
struct Flags2 {
    double x;
    float t;
    bool active;
    bool visible;
};

/* Flat AoS particle for the benchmark: same layout as the course's. */
struct FlatAoS {
    float px = 0, py = 0, vx = 0, vy = 0;
    float lifetime = 0, size = 1;
    std::uint32_t color = 0xFFFFFFFF;
    bool active = true;
};
static_assert(sizeof(FlatAoS) == sizeof(ParticleAoS));

__attribute__((no_sanitize("address", "undefined")))
static void update_aos(FlatAoS* p, std::size_t n, float dt)
{
    for (std::size_t i = 0; i < n; ++i) {
        p[i].px += p[i].vx * dt;
        p[i].py += p[i].vy * dt;
    }
}

__attribute__((no_sanitize("address", "undefined")))
static void update_soa(float* px, float* py, const float* vx, const float* vy, std::size_t n, float dt)
{
    for (std::size_t i = 0; i < n; ++i) {
        px[i] += vx[i] * dt;
        py[i] += vy[i] * dt;
    }
}

/* Bytes of line traffic per particle-step for a layout: lines read plus
 * dirty lines written back, from the byte ranges the update touches. */
struct Traffic {
    double read, written;
};

static Traffic traffic_aos(std::size_t n, std::size_t stride)
{
    std::vector<std::size_t> offs(n);
    for (std::size_t i = 0; i < n; ++i) offs[i] = i * stride;
    std::size_t lines = lines_touched(offs, 16);        /* px, py, vx, vy */
    double per = static_cast<double>(lines * kLine) / static_cast<double>(n);
    return { per, per };                                /* every line read is dirtied */
}

static Traffic traffic_soa(std::size_t n)
{
    std::vector<std::size_t> offs(n);
    for (std::size_t i = 0; i < n; ++i) offs[i] = i * sizeof(float);
    std::size_t one = lines_touched(offs, sizeof(float)); /* one float column */
    double col = static_cast<double>(one * kLine) / static_cast<double>(n);
    return { 4 * col, 2 * col };                       /* read px py vx vy, write px py */
}

/* ===========================================================================
 * main
 * ========================================================================= */

int main()
{
    /* ---------------- 7.1.1 ---------------- */
    example("7.1", "Working sets in lines and pages");
    {
        const std::size_t sizes[] = { 16u << 10, 256u << 10, 4u << 20, 64u << 20 };
        const char* names[] = { "16 KiB", "256 KiB", "4 MiB", "64 MiB" };
        const std::size_t want_lines[] = { 256, 4096, 65536, 1048576 };
        const std::size_t want_pages[] = { 4, 64, 1024, 16384 };
        for (int k = 0; k < 4; ++k) {
            std::size_t s = sizes[k];
            const char* level = s <= kL1 ? "L1d" : s <= kL2 ? "L2" : s <= kL3 ? "L3" : "DRAM";
            std::printf("%-8s %8zu lines %6zu pages  fits in %s\n", names[k], s / kLine, s / kPage, level);
            CHECK(s / kLine == want_lines[k], "lines");
            CHECK(s / kPage == want_pages[k], "pages");
        }
    }

    example("7.2", "Useful bytes per line fetched");
    {
        const std::size_t n = 4096;                       /* 16 KiB of floats */
        for (std::size_t stride : { 1u, 2u, 16u }) {
            std::vector<std::size_t> offs;
            for (std::size_t i = 0; i < n; i += stride) offs.push_back(i * sizeof(float));
            std::size_t lines = lines_touched(offs, sizeof(float));
            double useful = 100.0 * static_cast<double>(offs.size() * sizeof(float)) /
                            static_cast<double>(lines * kLine);
            std::printf("stride %2zu: %4zu floats used, %3zu lines fetched, %6.2f%% of fetched bytes used\n",
                        stride, offs.size(), lines, useful);
            CHECK(lines == 256, "every line is touched for strides up to 16 floats");
            CHECK_CLOSE(useful, 100.0 / static_cast<double>(stride), 1e-12, "useful fraction 1/stride");
        }
    }

    /* ---------------- 7.1.2 ---------------- */
    example("7.3", "Sattolo's algorithm makes one cycle");
    {
        std::vector<std::size_t> p = sattolo(8, 42);
        std::printf("next[i] for i = 0..7:");
        for (std::size_t v : p) std::printf(" %zu", v);
        std::printf("\ntour from 0:");
        std::size_t i = 0, len = 0;
        do {
            std::printf(" %zu ->", i);
            i = p[i];
            ++len;
        } while (i != 0);
        std::printf(" 0  (%zu steps)\n", len);
        CHECK(len == 8, "tour visits all 8 nodes");
        for (std::size_t k = 0; k < 8; ++k) CHECK(p[k] != k, "no fixed points");

        std::size_t big = 65536;
        std::size_t cs = count_cycles(sattolo(big, 42));
        std::size_t cf = count_cycles(fisher_yates(big, 42));
        std::printf("n = %zu: Sattolo %zu cycle, Fisher-Yates %zu cycles\n", big, cs, cf);
        CHECK(cs == 1, "Sattolo gives one cycle");
        CHECK(cf > 1, "Fisher-Yates gives several cycles");
        /* Expected number of cycles of a uniform permutation is H_n ~ ln n + 0.577. */
        double hn = 0;
        for (std::size_t k = 1; k <= big; ++k) hn += 1.0 / static_cast<double>(k);
        CHECK_CLOSE(hn, std::log(65536.0) + 0.5772156649, 1e-4, "H_n");
        CHECK(cf >= 3 && cf <= 25, "Fisher-Yates cycle count near H_n = 11.7");
    }

    example("7.4", "The latency staircase on this machine");
    {
        std::size_t v1 = 0, v2 = 0, v3 = 0;
        const std::size_t steps = 2000000;
        double l1 = chase_ns(16u << 10, steps, &v1);
        double l3 = chase_ns(4u << 20, steps, &v2);
        double dr = chase_ns(64u << 20, steps, &v3);
        std::printf("tour lengths: %zu, %zu, %zu nodes (one per 64-byte line)\n", v1, v2, v3);
        std::printf("time per load: 16 KiB < 4 MiB < 64 MiB: %s\n", yesno(l1 < l3 && l3 < dr));
        std::printf("64 MiB chase more than 8x slower per load than 16 KiB: %s\n", yesno(dr > 8 * l1));
        CHECK(v1 == 256 && v2 == 65536 && v3 == 1048576, "single-cycle tours");
        CHECK(l1 < l3 && l3 < dr, "staircase ordering");
        CHECK(dr > 8 * l1, "far level at least 8x slower");
        /* The book's quoted run, converted to cycles at 2.1 GHz. */
        CHECK_CLOSE(1.8 * 2.1, 3.78, 1e-12, "1.8 ns = 3.8 cycles");
        CHECK_CLOSE(129.8 * 2.1, 272.58, 1e-9, "130 ns = 273 cycles");
        CHECK_CLOSE(129.8 / 1.8, 72.1, 1e-3, "ratio 72");
        CHECK(std::lround(5.7 * 2.1) == 12 && std::lround(35.0 * 2.1) == 74, "12 and 74 cycles");
    }

    example("7.5", "TLB reach");
    {
        const std::size_t l1_entries = 64, l2_entries = 1536;
        std::size_t r1 = l1_entries * kPage, r2 = l2_entries * kPage;
        std::size_t pages4k = (64u << 20) / kPage, pages2m = (64u << 20) / (2u << 20);
        std::printf("64-entry L1 dTLB x 4 KiB = %zu KiB; 1536-entry STLB x 4 KiB = %zu MiB\n",
                    r1 >> 10, r2 >> 20);
        std::printf("64 MiB working set: %zu pages of 4 KiB, %zu pages of 2 MiB\n", pages4k, pages2m);
        CHECK(r1 == 256u << 10 && r2 == 6u << 20, "TLB reach");
        CHECK(pages4k == 16384 && pages2m == 32, "pages");
    }

    /* ---------------- 7.1.3 ---------------- */
    example("7.6", "Little's law for one core");
    {
        double bw = 9.1e9, lat = 130e-9;
        double bytes = bw * lat, lines = bytes / 64.0;
        std::printf("9.1 GB/s x 130 ns = %.0f bytes in flight = %.1f lines\n", bytes, lines);
        CHECK_CLOSE(bytes, 1183.0, 1e-9, "bytes in flight");
        CHECK_CLOSE(lines, 18.484375, 1e-9, "lines in flight");
        double chase_gbs = 64.0 / 130.0;                 /* one line in flight: B/ns = GB/s */
        CHECK_CLOSE(chase_gbs, 0.492, 1e-3, "chase throughput 0.5 GB/s");
        CHECK_CLOSE(9.1 / chase_gbs, 18.5, 1e-3, "eighteen times below streaming");
        CHECK_CLOSE(64.0 / 9.1, 7.03, 1e-3, "7 ns per line when streaming");
    }

    example("7.7", "Streaming against chasing the same 64 MiB");
    {
        std::size_t visited = 0;
        double chase = chase_ns(64u << 20, 1000000, &visited);       /* ns per line */
        std::vector<float> a((64u << 20) / sizeof(float), 1.0f);
        float s = 0;
        double t = best_ns([&] { s = stream_sum(a.data(), a.size()); });
        double per_line = t / static_cast<double>((64u << 20) / kLine);
        std::printf("streaming sum = %.0f (one per float)\n", static_cast<double>(s));
        std::printf("streaming more than 4x faster per line than chasing: %s\n", yesno(chase > 4 * per_line));
        CHECK(s == 16777216.0f, "sum of 2^24 ones");
        CHECK(chase > 4 * per_line, "streaming beats chasing per line");
    }

    example("7.8", "The roofline for the particle update");
    {
        double peak = 2.1 * 32;                     /* GFLOP/s: 2 FMA units x 8 lanes x 2 flops */
        double bw = 9.1;                            /* GB/s */
        double ridge = peak / bw;
        double ai_soa = 4.0 / 24.0, ai_aos = 4.0 / 64.0;
        double att_soa = ai_soa * bw, att_aos = ai_aos * bw;
        std::printf("peak %.1f GFLOP/s, bandwidth %.1f GB/s, ridge point %.2f flop/B\n", peak, bw, ridge);
        std::printf("SoA: %.3f flop/B -> %.2f GFLOP/s (%.1f%% of peak)\n", ai_soa, att_soa, 100 * att_soa / peak);
        std::printf("AoS: %.4f flop/B -> %.2f GFLOP/s (%.1f%% of peak)\n", ai_aos, att_aos, 100 * att_aos / peak);
        CHECK_CLOSE(ridge, 67.2 / 9.1, 1e-12, "ridge");
        CHECK_CLOSE(att_soa, 9.1 / 6.0, 1e-12, "SoA attainable");
        CHECK_CLOSE(att_aos, 9.1 / 16.0, 1e-12, "AoS attainable");
        CHECK(ai_soa < ridge && ai_aos < ridge, "both memory bound");
        CHECK_CLOSE(ridge / ai_soa, 44.3, 1e-3, "SoA 44x left of the ridge");
        CHECK_CLOSE(ridge / ai_aos, 118.2, 1e-3, "AoS 118x left of the ridge");
        CHECK_CLOSE(ridge / (4.0 / 32.0), 59.1, 1e-3, "hot/cold 59x left of the ridge");
    }

    /* ---------------- 7.2.1 ---------------- */
    example("7.9", "Counting a growing vector's allocations");
    {
        reset_counts();
        {
            std::vector<Vec2, CountingAllocator<Vec2>> v;
            for (int i = 0; i < 1000; ++i) v.push_back({ static_cast<float>(i), 0.0f });
            std::printf("push_back x 1000: %d allocations, %zu bytes requested in total, capacity %zu\n",
                        g_alloc_calls, g_alloc_bytes, v.capacity());
            CHECK(g_alloc_calls == 11, "1, 2, 4, ..., 1024: 11 allocations");
            CHECK(g_alloc_bytes == 8 * 2047, "8 x (2^11 - 1) bytes");
            CHECK(v.capacity() == 1024, "capacity");
        }
        reset_counts();
        {
            std::vector<Vec2, CountingAllocator<Vec2>> v;
            v.reserve(1000);
            for (int i = 0; i < 1000; ++i) v.push_back({ static_cast<float>(i), 0.0f });
            std::printf("reserve(1000) first: %d allocation, %zu bytes\n", g_alloc_calls, g_alloc_bytes);
            CHECK(g_alloc_calls == 1 && g_alloc_bytes == 8000, "one allocation");
        }
        std::printf("at 60 frames/s, rebuilding the first vector every frame costs %d allocations/s\n",
                    11 * 60);
    }

    example("7.10", "Free memory that cannot be used");
    {
        bool used[16];
        for (bool& u : used) u = true;                       /* 16 blocks of 64 bytes, all taken */
        for (int i = 1; i < 16; i += 2) used[i] = false;     /* free every other block */
        int free_blocks = 0, run = 0, best = 0;
        for (bool u : used) {
            free_blocks += !u;
            run = u ? 0 : run + 1;
            best = std::max(best, run);
        }
        std::printf("heap of 1024 bytes: %d bytes free, largest free run %d bytes\n", free_blocks * 64, best * 64);
        std::printf("a 128-byte request fits: %s\n", yesno(best * 64 >= 128));
        CHECK(free_blocks * 64 == 512 && best * 64 == 64, "fragmented");
    }

    /* ---------------- 7.2.2 ---------------- */
    example("7.11", "The course's frame arena");
    {
        ArenaAllocator frame_arena(1024);
        float* positions = frame_arena.alloc_array<float>(64);
        int* ids = frame_arena.alloc_array<int>(32);
        positions[0] = 1.5f;
        ids[0] = 7;
        std::printf("64 floats + 32 ints: used %zu / 1024 bytes\n", frame_arena.used());
        CHECK(frame_arena.used() == 64 * sizeof(float) + 32 * sizeof(int), "384 bytes");
        void* big = frame_arena.allocate(700, 1);
        std::printf("a further 700 bytes: %s, used still %zu\n", big ? "granted" : "nullptr", frame_arena.used());
        CHECK(big == nullptr && frame_arena.used() == 384, "exhaustion leaves the arena unchanged");
        frame_arena.reset();
        std::printf("after reset: used %zu bytes\n", frame_arena.used());
        CHECK(frame_arena.used() == 0, "reset");
    }

    example("7.12", "Rounding an offset up to an alignment");
    {
        const std::size_t cases[][2] = { { 1, 8 }, { 8, 8 }, { 9, 8 }, { 3, 4 }, { 13, 16 } };
        for (auto& c : cases) {
            std::size_t r = round_up_mask(c[0], c[1]);
            std::printf("offset %2zu, align %2zu -> %2zu\n", c[0], c[1], r);
            CHECK(r == round_up_div(c[0], c[1]), "mask agrees with division");
        }
        ArenaAllocator a(64);
        a.allocate(1, 1);
        a.allocate(8, 8);
        a.allocate(1, 1);
        a.allocate(8, 8);
        std::printf("char, double, char, double: used %zu bytes for 18 bytes of data\n", a.used());
        CHECK(a.used() == 32, "32 bytes used, 14 wasted");
        std::size_t bad = round_up_mask(1, 6);
        std::printf("non-power-of-two align 6: offset 1 -> %zu (a multiple of 6? %s)\n", bad, yesno(bad % 6 == 0));
        CHECK(bad == 2 && round_up_div(1, 6) == 6, "the mask trick needs a power of two");
        ArenaAllocator checked(64);
        CHECK(checked.allocate(1, 6) == nullptr && checked.used() == 0, "the course's arena rejects alignment 6");
    }

    example("7.13", "Offsets are not addresses");
    {
        std::printf("alignof(std::max_align_t) = %zu, __STDCPP_DEFAULT_NEW_ALIGNMENT__ = %zu\n",
                    alignof(std::max_align_t), static_cast<std::size_t>(__STDCPP_DEFAULT_NEW_ALIGNMENT__));
        CHECK(alignof(std::max_align_t) == 16 && __STDCPP_DEFAULT_NEW_ALIGNMENT__ == 16, "16 on x86-64");
        std::printf("alignof(CacheLineCounter) = %zu\n", alignof(CacheLineCounter));
        CHECK(alignof(CacheLineCounter) == 64, "alignas(64)");

        first_version::ArenaAllocator first(256);
        void* c1 = first.allocate(1, 1);
        void* c2 = first.allocate(sizeof(CacheLineCounter), 64);
        auto d = static_cast<unsigned char*>(c2) - static_cast<unsigned char*>(c1);
        std::printf("first version: second block at offset %td (a multiple of 64)\n", d);
        CHECK(d == 64, "offset 64");
        CHECK(reinterpret_cast<std::uintptr_t>(c1) % 16 == 0, "base aligned to 16");

        ArenaAllocator fixed(256);
        fixed.allocate(1, 1);
        void* p = fixed.allocate(sizeof(CacheLineCounter), alignof(CacheLineCounter));
        bool ok = p != nullptr && reinterpret_cast<std::uintptr_t>(p) % 64 == 0;
        std::printf("course's arena now: address %% 64 == 0: %s, used <= 1 + 63 + 64: %s\n",
                    yesno(ok), yesno(fixed.used() <= 128));
        CHECK(ok && fixed.used() <= 128, "address aligned");
        auto* cnt = std::construct_at(static_cast<CacheLineCounter*>(p));
        cnt->value[0] = 1;
        CHECK(cnt->value[0] == 1 && cnt->value[7] == 0, "value-initialized");
    }

    example("7.14", "Constructing and destroying objects in an arena");
    {
        std::printf("trivially destructible: float %s, Vec2 %s, std::string %s\n",
                    yesno(std::is_trivially_destructible_v<float>), yesno(std::is_trivially_destructible_v<Vec2>),
                    yesno(std::is_trivially_destructible_v<std::string>));
        CHECK(std::is_trivially_destructible_v<float> && std::is_trivially_destructible_v<Vec2> &&
                  !std::is_trivially_destructible_v<std::string>, "traits");
        ArenaAllocator arena(1024);
        auto* t = static_cast<Tracked*>(arena.allocate(3 * sizeof(Tracked), alignof(Tracked)));
        for (int i = 0; i < 3; ++i) std::construct_at(t + i, i);
        std::printf("t[2].name = \"%s\"\n", t[2].name.c_str());
        CHECK(t[2].name.size() == 23 && std::string().capacity() == 15, "23 chars exceed the 15-char SSO buffer");
        std::destroy_n(t, 3);
        arena.reset();
        std::printf("constructed %d, destroyed %d before reset\n", g_ctor, g_dtor);
        CHECK(g_ctor == 3 && g_dtor == 3, "balanced lifetimes");
    }

    /* ---------------- 7.2.3 ---------------- */
    example("7.15", "The course's bullet pool");
    {
        ObjectPool<Bullet, 8> bullets;
        Bullet* b1 = bullets.acquire();
        Bullet* b2 = bullets.acquire();
        b1->pos = { 0, 0 };
        b2->pos = { 1, 0 };
        std::printf("fired 2 bullets: %zu / 8 slots left\n", bullets.available());
        CHECK(bullets.available() == 6, "6 left");
        bullets.release(b1);
        std::printf("released one: %zu slots available\n", bullets.available());
        CHECK(bullets.available() == 7, "7 left");
        Bullet* b3 = bullets.acquire();
        std::printf("next acquire reuses the released slot: %s\n", yesno(b3 == b1));
        CHECK(b3 == b1, "LIFO free list");
        std::printf("b1 is slot %td, b2 is slot %td\n", b1 - b2 + 1, b2 - b2 + 1);
        CHECK(b2 - b1 == 1, "slots 0 and 1");
    }

    example("7.16", "A pool that checks release");
    {
        ObjectPool<Bullet, 4> pool; // the course's pool, which now checks release()
        Bullet* a = pool.acquire();
        Bullet outsider{};
        bool r1 = pool.release(a);
        bool r2 = pool.release(a);
        bool r3 = pool.release(&outsider);
        std::printf("first release: %s, second release of the same bullet: %s, foreign bullet: %s\n",
                    r1 ? "accepted" : "rejected", r2 ? "accepted" : "rejected", r3 ? "accepted" : "rejected");
        std::printf("available: %zu / 4\n", pool.available());
        CHECK(r1 && !r2 && !r3 && pool.available() == 4, "checked release");
    }

    example("7.17", "A recycled bullet remembers");
    {
        first_version::ObjectPool<Bullet, 4> pool;
        Bullet* b = pool.acquire();
        b->pos = { 5, 5 };
        pool.release(b);
        Bullet* c = pool.acquire();
        std::cout << "first-version pool, reacquired slot: pos = " << c->pos << "\n";
        CHECK(c == b && c->pos.x == 5.0f && c->pos.y == 5.0f, "stale state");

        ObjectPool<Bullet, 4> checked; // the course's pool now resets the slot
        Bullet* e = checked.acquire();
        e->pos = { 5, 5 };
        checked.release(e);
        Bullet* f = checked.acquire();
        std::cout << "course's pool now, reacquired slot: pos = " << f->pos << "\n";
        CHECK(f == e && f->pos.x == 0.0f && f->pos.y == 0.0f, "fresh state");
    }

    /* ---------------- 7.3.1 ---------------- */
    example("7.18", "The layout of ParticleAoS");
    {
        static_assert(std::is_standard_layout_v<ParticleAoS>);
        std::printf("position %zu, velocity %zu, lifetime %zu, size %zu, color %zu, active %zu\n",
                    offsetof(ParticleAoS, position), offsetof(ParticleAoS, velocity),
                    offsetof(ParticleAoS, lifetime), offsetof(ParticleAoS, size),
                    offsetof(ParticleAoS, color), offsetof(ParticleAoS, active));
        std::size_t fields = 2 * sizeof(Vec2) + 2 * sizeof(float) + sizeof(std::uint32_t) + sizeof(bool);
        std::printf("fields %zu bytes, sizeof %zu, alignof %zu, tail padding %zu, particles per line %zu\n",
                    fields, sizeof(ParticleAoS), alignof(ParticleAoS), sizeof(ParticleAoS) - fields,
                    kLine / sizeof(ParticleAoS));
        CHECK(offsetof(ParticleAoS, active) == 28 && offsetof(ParticleAoS, color) == 24, "offsets");
        CHECK(fields == 29 && sizeof(ParticleAoS) == 32 && alignof(ParticleAoS) == 4, "29 padded to 32");
    }

    example("7.19", "Member order and padding");
    {
        std::printf("{char, double, char}: sizeof %zu;  {double, char, char}: sizeof %zu\n",
                    sizeof(Padded), sizeof(Packed));
        CHECK(sizeof(Padded) == 24 && sizeof(Packed) == 16, "reordering saves 8 bytes");
        CHECK(offsetof(Padded, d) == 8 && offsetof(Padded, b) == 16, "padding positions");
    }

    /* ---------------- 7.3.2 ---------------- */
    example("7.20", "The course's AoS and SoA agree");
    {
        const std::size_t N = 200000;
        const int STEPS = 20;
        const float dt = 1.0f / 60.0f;
        std::vector<ParticleAoS> aos(N);
        ParticlesSoA soa;
        soa.position.resize(N);
        soa.velocity.resize(N);
        soa.lifetime.resize(N);
        soa.size.resize(N);
        soa.color.resize(N);
        soa.active.resize(N);
        for (std::size_t i = 0; i < N; i++) {
            Vec2 v{ static_cast<float>(i % 100) * 0.01f, 0.5f };
            aos[i].velocity = v;
            soa.velocity[i] = v;
        }
        for (int s = 0; s < STEPS; s++)
            for (std::size_t i = 0; i < N; i++) aos[i].position += aos[i].velocity * dt;
        for (int s = 0; s < STEPS; s++)
            for (std::size_t i = 0; i < N; i++) soa.position[i] += soa.velocity[i] * dt;
        bool same = true;
        for (std::size_t i = 0; i < N; i++)
            same = same && aos[i].position.x == soa.position[i].x && aos[i].position.y == soa.position[i].y;
        std::cout << N << " particles x " << STEPS << " steps: checksums " << aos[N - 1].position.x << " / "
                  << soa.position[N - 1].x << "\n";
        std::printf("all %zu positions bit-identical: %s\n", N, yesno(same));
        CHECK(same, "layouts agree exactly");
        CHECK_CLOSE(aos[N - 1].position.x, 0.99 * 20 / 60, 1e-5, "0.99 x 20 / 60 = 0.33");
        CHECK_CLOSE(aos[N - 1].position.y, 0.5 * 20 / 60, 1e-5, "y = 1/6");
    }

    example("7.21", "vector<bool> is not a container of bool");
    {
        std::vector<bool> flags(200000);
        std::vector<char> bytes(200000);
        std::printf("vector<bool>::reference is bool&: %s\n",
                    yesno(std::is_same_v<std::vector<bool>::reference, bool&>));
        std::printf("200000 flags: vector<bool> stores %zu bytes, vector<char> %zu bytes\n",
                    flags.capacity() / 8, bytes.capacity());
        CHECK((!std::is_same_v<std::vector<bool>::reference, bool&>), "proxy reference");
        CHECK(flags.capacity() == 200000 && 200000 % 64 == 0, "3125 64-bit words");
        CHECK(flags.capacity() / 8 == 25000, "25000 bytes");
    }

    /* ---------------- 7.3.3 ---------------- */
    example("7.22", "Line traffic per particle-step");
    {
        const std::size_t n = 1024;
        Traffic a = traffic_aos(n, 32), s = traffic_soa(n), h = traffic_aos(n, 16);
        std::printf("AoS (32 B):      read %2.0f B, write back %2.0f B, total %2.0f B\n", a.read, a.written,
                    a.read + a.written);
        std::printf("hot/cold (16 B): read %2.0f B, write back %2.0f B, total %2.0f B\n", h.read, h.written,
                    h.read + h.written);
        std::printf("SoA (4 floats):  read %2.0f B, write back %2.0f B, total %2.0f B\n", s.read, s.written,
                    s.read + s.written);
        double ratio = (a.read + a.written) / (s.read + s.written);
        std::printf("predicted AoS/SoA speedup for a bandwidth-bound loop: %.2fx\n", ratio);
        CHECK_CLOSE(a.read + a.written, 64.0, 1e-12, "AoS 64 B");
        CHECK_CLOSE(s.read + s.written, 24.0, 1e-12, "SoA 24 B");
        CHECK_CLOSE(h.read + h.written, 32.0, 1e-12, "hot/cold 32 B");
        CHECK_CLOSE(ratio, 8.0 / 3.0, 1e-12, "64/24");
    }

    example("7.23", "AoS against SoA at four million particles");
    {
        const std::size_t n = 4000000;
        const int steps = 10;
        const float dt = 1.0f / 60.0f;
        std::vector<FlatAoS> aos(n);
        std::vector<float> px(n, 0), py(n, 0), vx(n), vy(n);
        for (std::size_t i = 0; i < n; ++i) {
            aos[i].vx = vx[i] = static_cast<float>(i % 100) * 0.01f;
            aos[i].vy = vy[i] = 0.5f;
        }
        double ta = best_ns([&] {
            for (int s = 0; s < steps; ++s) update_aos(aos.data(), n, dt);
        });
        double ts = best_ns([&] {
            for (int s = 0; s < steps; ++s) update_soa(px.data(), py.data(), vx.data(), vy.data(), n, dt);
        });
        bool same = true;
        for (std::size_t i = 0; i < n; ++i) same = same && aos[i].px == px[i] && aos[i].py == py[i];
        std::printf("AoS array %zu MB, SoA columns 4 x %zu MB\n", n * sizeof(FlatAoS) / 1000000,
                    n * sizeof(float) / 1000000);
        std::printf("results bit-identical: %s\n", yesno(same));
        std::printf("SoA faster than AoS by more than 1.5x: %s\n", yesno(ta > 1.5 * ts));
        CHECK(same, "same results");
        CHECK(ta > 1.5 * ts, "SoA wins");
        /* The quoted run from the book's platform. */
        CHECK_CLOSE(74.5 / 24.1, 3.09, 2e-3, "3.09x");
        CHECK_CLOSE(4e6 * 10 * 64 / (74.5e-3) / 1e9, 34.4, 2e-3, "34.4 GB/s");
        CHECK_CLOSE(4e6 * 10 * 24 / (24.1e-3) / 1e9, 39.8, 2e-3, "39.8 GB/s of SoA traffic in 24.1 ms");
        CHECK_CLOSE(8.0 / 3.0 * 39.8 / 34.4, 3.09, 2e-3, "speedup = traffic ratio x rate ratio");
    }

    example("7.24", "Memory instructions per four particles");
    {
        std::size_t lanes = 16 / sizeof(float);                /* one 128-bit SSE register */
        std::size_t soa = 4 + 2;                               /* load px py vx vy, store px py */
        std::size_t aos = lanes * (2 + 1);                     /* per particle: load (px,py), (vx,vy); store (px,py) */
        std::printf("floats per 128-bit SSE register: %zu\n", lanes);
        std::printf("SoA, 4 lanes: %zu loads/stores; AoS, 2 lanes: %zu; ratio %zu\n", soa, aos, aos / soa);
        CHECK(lanes == 4 && soa == 6 && aos == 12, "instruction counts");
        CHECK(32 / sizeof(float) == 8, "AVX doubles the lanes");
    }

    /* ---------------- 7.4.1 ---------------- */
    example("7.25", "The frame budget in cache misses");
    {
        double frame_ms = 1000.0 / 60.0;
        double misses100 = frame_ms * 1e6 / 100.0, misses130 = frame_ms * 1e6 / 130.0;
        std::printf("frame at 60 Hz: %.3f ms\n", frame_ms);
        std::printf("dependent misses that fill it: %.0f at 100 ns, %.0f at 130 ns\n", misses100, misses130);
        CHECK_CLOSE(frame_ms, 16.6666666667, 1e-9, "16.667 ms");
        CHECK_CLOSE(misses100, 166666.667, 1e-6, "misses at 100 ns");
        CHECK_CLOSE(misses130, 128205.128, 1e-6, "misses at 130 ns");
        double scene = 10000 * 130e-6 / frame_ms;        /* 10 000 misses of 130 ns, in ms */
        CHECK_CLOSE(scene, 0.078, 1e-12, "10 000 misses = 7.8% of a frame");
    }

    example("7.26", "Which clock to time with");
    {
        using namespace std::chrono;
        std::printf("steady_clock::is_steady = %s\n", yesno(steady_clock::is_steady));
        std::printf("system_clock::is_steady = %s\n", yesno(system_clock::is_steady));
        std::printf("high_resolution_clock is system_clock here: %s\n",
                    yesno(std::is_same_v<high_resolution_clock, system_clock>));
        std::printf("steady_clock tick: %lld/%lld s\n", static_cast<long long>(steady_clock::period::num),
                    static_cast<long long>(steady_clock::period::den));
        CHECK(steady_clock::is_steady && !system_clock::is_steady, "steadiness");
        CHECK((std::is_same_v<high_resolution_clock, system_clock>), "libstdc++ alias");
        CHECK(steady_clock::period::den == 1000000000, "nanosecond ticks");
    }

    /* ---------------- 7.4.2 ---------------- */
    example("7.27", "A monotonic buffer in front of the heap");
    {
        CountingResource heap;
        {
            alignas(16) std::byte buf[4096];
            std::pmr::monotonic_buffer_resource arena(buf, sizeof buf, &heap);
            CountingResource tap(&arena);                /* counts the vector's own requests */
            std::pmr::vector<int> v(&tap);
            for (int i = 0; i < 100; ++i) v.push_back(i);
            std::printf("4096-byte buffer, 100 push_backs: upstream allocations %d\n", heap.calls);
            CHECK(heap.calls == 0 && v[99] == 99, "no heap traffic");
            CHECK(tap.calls == 8 && tap.bytes == 4 * 255, "capacities 1..128: 8 requests, 1020 bytes");
        }
        {
            alignas(16) std::byte buf[64];
            std::pmr::monotonic_buffer_resource arena(buf, sizeof buf, &heap);
            std::pmr::vector<int> v(&arena);
            for (int i = 0; i < 100; ++i) v.push_back(i);
            std::printf("64-byte buffer, 100 push_backs: went upstream: %s\n", yesno(heap.calls > 0));
            CHECK(heap.calls > 0 && v[99] == 99, "overflow goes upstream");
        }
    }

    example("7.28", "A frame loop on the course's arena");
    {
        ArenaAllocator arena(1024);
        for (std::size_t n : { 4u, 8u, 12u }) {
            Vec2* scratch = arena.alloc_array<Vec2>(n);
            int* ids = arena.alloc_array<int>(n);
            for (std::size_t i = 0; i < n; ++i) {
                std::construct_at(scratch + i, Vec2{ static_cast<float>(i), 0.0f });
                ids[i] = static_cast<int>(i);
            }
            std::size_t used = arena.used();
            arena.reset();
            std::printf("frame with %2zu particles: used %3zu bytes, after reset %zu\n", n, used, arena.used());
            CHECK(used == 12 * n && arena.used() == 0, "12 bytes per particle");
        }
        bool fits85 = arena.alloc_array<Vec2>(85) && arena.alloc_array<int>(85);
        arena.reset();
        bool fits86 = arena.alloc_array<Vec2>(86) && arena.alloc_array<int>(86);
        std::printf("largest frame that fits in 1024 bytes: %s\n", fits85 && !fits86 ? "85 particles" : "?");
        CHECK(fits85 && !fits86 && 85 * 12 <= 1024 && 86 * 12 > 1024, "85 fits, 86 does not");
    }

    /* ======================= Exercise answers ======================= */
    std::printf("\n--- Exercise answers\n");
    {
        /* 7.1: 1000 ParticleAoS, line-aligned */
        std::vector<std::size_t> offs(1000);
        for (std::size_t i = 0; i < 1000; ++i) offs[i] = i * sizeof(ParticleAoS);
        std::size_t lines = lines_touched(offs, sizeof(ParticleAoS));
        std::printf("7.1: %zu lines\n", lines);
        CHECK(lines == 500, "500 lines");
        /* 7.2: stride 32 floats */
        std::vector<std::size_t> o2;
        for (std::size_t i = 0; i < 4096; i += 32) o2.push_back(i * 4);
        std::size_t l2 = lines_touched(o2, 4);
        std::printf("7.2: %zu lines, %.2f%% useful\n", l2, 100.0 * 4 * static_cast<double>(o2.size()) / (l2 * 64.0));
        CHECK(l2 == 128 && o2.size() == 128, "128 lines");
    }
    {
        /* 7.5: enumerate all choice sequences for n = 4 */
        std::set<std::vector<int>> sat, fy;
        bool all_single = true;
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 3; ++b)
                for (int c = 0; c < 2; ++c) {
                    std::vector<int> p{ 0, 1, 2, 3 };
                    std::swap(p[3], p[a]);
                    std::swap(p[2], p[b]);
                    std::swap(p[1], p[c]);
                    fy.insert(p);
                    if (a < 3 && b < 2 && c < 1) {          /* Sattolo: j < i */
                        sat.insert(p);
                        std::vector<std::size_t> q(p.begin(), p.end());
                        all_single = all_single && count_cycles(q) == 1;
                    }
                }
        std::printf("7.5: Sattolo %zu distinct permutations (all one cycle: %s), Fisher-Yates %zu\n", sat.size(),
                    yesno(all_single), fy.size());
        CHECK(sat.size() == 6 && all_single && fy.size() == 24, "(n-1)! and n!");
        /* 7.6 */
        std::size_t reach = 32 * (2u << 20);
        std::printf("7.6: %zu MiB\n", reach >> 20);
        CHECK(reach == 64u << 20, "64 MiB");
        /* 7.7 */
        double bw = 10 * 64 / 100e-9 / 1e9;
        std::printf("7.7: %.1f GB/s\n", bw);
        CHECK_CLOSE(bw, 6.4, 1e-12, "6.4 GB/s");
        /* 7.8 */
        std::printf("7.8: %.3f flop/B\n", 4.0 / 32.0);
        CHECK_CLOSE(4.0 / 32.0, 0.125, 0, "0.125");
    }
    {
        /* 7.9 */
        reset_counts();
        {
            std::vector<int, CountingAllocator<int>> v;
            for (int i = 0; i < 1000000; ++i) v.push_back(i);
        }
        std::printf("7.9: %d allocations\n", g_alloc_calls);
        CHECK(g_alloc_calls == 21, "2^0 .. 2^20");
        /* 7.11: alternating 1-byte and 8-byte allocations, 10 pairs */
        ArenaAllocator a(1024);
        for (int i = 0; i < 10; ++i) {
            a.allocate(1, 1);
            a.allocate(8, 8);
        }
        std::printf("7.11: used %zu, wasted %zu\n", a.used(), a.used() - 90);
        CHECK(a.used() == 160 && a.used() - 90 == 70, "7 wasted per pair");
        /* 7.13 */
        std::size_t n = std::numeric_limits<std::size_t>::max() / 8 + 1;
        std::size_t bytes = n * 8;                     /* unsigned: wraps, defined */
        std::printf("7.13: n * 8 = %zu\n", bytes);
        CHECK(bytes == 0, "wraps to 0");
        ArenaAllocator guarded(64);
        CHECK(guarded.alloc_array<double>(n) == nullptr && guarded.used() == 0, "main.cpp's alloc_array refuses");
    }
    {
        /* 7.14 */
        std::size_t slots = 1024 * sizeof(Bullet), freelist = 1024 * sizeof(std::size_t);
        std::printf("7.14: slots %zu B, free list %zu B (%.0f%%)\n", slots, freelist,
                    100.0 * static_cast<double>(freelist) / static_cast<double>(slots));
        CHECK(sizeof(Bullet) == 16 && slots == 16384 && freelist == 8192, "50% overhead");
        CHECK(sizeof(std::array<bool, 1024>) == 1024, "live_ flags: one byte per slot");
        /* 7.15 */
        ObjectPool<Bullet, 8> pool;
        Bullet* a = pool.acquire();
        Bullet* b = pool.acquire();
        Bullet* c = pool.acquire();
        pool.release(b);
        pool.release(a);
        Bullet* d = pool.acquire();
        Bullet* e = pool.acquire();
        std::printf("7.15: d == a %s, e == b %s, c untouched %s\n", yesno(d == a), yesno(e == b), yesno(c != d && c != e));
        CHECK(d == a && e == b, "LIFO");
    }
    {
        /* 7.17 */
        std::printf("7.17: %zu and %zu\n", sizeof(Flags1), sizeof(Flags2));
        CHECK(sizeof(Flags1) == 24 && sizeof(Flags2) == 16, "24 vs 16");
        /* 7.21, 7.22 */
        std::printf("7.21: AoS/hot-cold %.2f, hot-cold/SoA %.2f\n", 64.0 / 32.0, 32.0 / 24.0);
        CHECK_CLOSE(64.0 / 32.0, 2.0, 0, "2x");
        CHECK_CLOSE(32.0 / 24.0, 4.0 / 3.0, 1e-15, "1.33x");
        Traffic fat = traffic_aos(1024, 64);
        std::printf("7.22: AoS %.0f B, ratio %.2f\n", fat.read + fat.written, (fat.read + fat.written) / 24.0);
        CHECK_CLOSE(fat.read + fat.written, 128.0, 1e-12, "128 B");
        /* 7.24 */
        std::printf("7.24: %.3f ms\n", 1000.0 / 144.0);
        CHECK_CLOSE(1000.0 / 144.0, 6.944, 1e-4, "144 Hz");
        CHECK_CLOSE(1000.0 / 144.0 * 1e6 / 130.0, 53419, 1e-4, "53 000 misses at 144 Hz");
        /* 7.26 */
        CountingResource counting;
        {
            std::pmr::vector<int> v(&counting);
            for (int i = 0; i < 1000; ++i) v.push_back(i);
        }
        std::printf("7.26: %d allocations, %zu bytes\n", counting.calls, counting.bytes);
        CHECK(counting.calls == 11 && counting.bytes == 4 * 2047, "8188 bytes");
    }

    return book_finish(7);
}
