/* ============================================================================
 * ch02.cpp - worked examples for Chapter 2 of the book: Classes and RAII.
 *
 * Every ```text block in book/02-classes-raii.md is printed by this program,
 * and every number the chapter states is checked here with CHECK or
 * CHECK_CLOSE. The course's own code (TextureHandle, Player, demo_raii) is
 * reused by including main.cpp with its main() renamed.
 *
 * Built by `make book-check CH=2` with -std=c++20 -Wall -Wextra -pedantic
 * -O1 -g plus AddressSanitizer and UBSan. No undefined behaviour is
 * executed: the chapter shows UB (reading a member before it is initialized,
 * double frees, a dangling deleter) only in excerpts that are not run.
 * No addresses or timings are printed, so the output is deterministic.
 * Platform assumed by the text: x86-64 Linux, GCC 13.3, libstdc++,
 * Itanium C++ ABI.
 * ========================================================================== */

#define main course_main
#include "../../main.cpp"
#undef main

#include <cstdlib>
#include <cxxabi.h>
#include <stdexcept>
#include <type_traits>
#include "book_check.h"

namespace ch2 {

/* ---- a shared event log -------------------------------------------------- */

std::vector<std::string> g_log;

std::string joined()
{
    std::string s;
    for (const auto& e : g_log) s += e + " ";
    return s;
}

std::string joined_trim()
{
    std::string s = joined();
    if (!s.empty()) s.pop_back();
    return s;
}

/* The THEORY.md resource: logs "+name" when acquired, "-name" when released.
 * Its constructor can be told to fail, which throws before anything is
 * acquired. */
struct Res {
    std::string name;
    explicit Res(std::string n, bool fail = false) : name(std::move(n))
    {
        if (fail) throw std::runtime_error("ctor failed");
        g_log.push_back("+" + name);
    }
    ~Res() { g_log.push_back("-" + name); }
    Res(const Res&) = delete;
    Res& operator=(const Res&) = delete;
};

/* THEORY.md's Sprite: three RAII members, the last one may fail. */
struct Sprite {
    Res texture{ "tex" };
    Res sound{ "snd" };
    Res shader;
    explicit Sprite(bool fail_shader) : shader("shd", fail_shader) {}
};

/* ---- 2.1 helpers --------------------------------------------------------- */

/* The C way: plain data plus free functions taking a pointer. */
struct PlayerC {
    std::string name;
    int hp;
    int max_hp;
};

void player_take_damage(PlayerC* p, int amount)
{
    p->hp = std::max(0, p->hp - amount);
}

void player_heal(PlayerC* p, int amount)
{
    p->hp = std::min(p->max_hp, p->hp + amount);
}

/* The course's first version of Player (main.cpp before its fix): the
 * clamps assume non-negative amounts, which Exercise 2.4 exploits. The
 * course's main.cpp now ignores amounts that are not positive. */
namespace first_version {
class Player {
public:
    explicit Player(std::string name, int max_hp)
        : name_(std::move(name)), hp_(max_hp), max_hp_(max_hp) {}

    void take_damage(int amount)
    {
        hp_ = std::max(0, hp_ - amount);
    }

    void heal(int amount)
    {
        hp_ = std::min(max_hp_, hp_ + amount);
    }

    bool is_alive() const { return hp_ > 0; }
    int hp() const { return hp_; }
    const std::string& name() const { return name_; }

private:
    std::string name_;
    int hp_;
    int max_hp_;
};
}  // namespace first_version

std::string demangle(const char* mangled)
{
    int status = 0;
    char* d = abi::__cxa_demangle(mangled, nullptr, nullptr, &status);
    std::string out = (status == 0 && d) ? d : "?";
    std::free(d);
    return out;
}

/* A class that reports the address it was called on and the type of this. */
class Probe {
public:
    const Probe* self() const { return this; }
    bool this_is_const() const { return std::is_same_v<decltype(this), const Probe*>; }
    bool this_is_mutable() { return std::is_same_v<decltype(this), Probe*>; }
};

/* Access is checked inside a requires-expression: an inaccessible member
 * makes the expression ill-formed, so the concept is simply false. */
template <typename T> concept reads_max_hp_member = requires(T& p) { p.max_hp_; };
template <typename T> concept calls_hp = requires(T& p) { p.hp(); };
template <typename T> concept calls_take_damage = requires(T& p) { p.take_damage(1); };
template <typename T> concept calls_is_alive = requires(T& p) { p.is_alive(); };

struct S { int x; };
class C { int x = 0; };
template <typename T> concept public_x = requires(T& t) { t.x; };

/* Counts what happens to it: default construction, construction from a
 * value, copy construction, move construction, copy and move assignment. */
struct Counted {
    static inline int defaults = 0, values = 0, copies = 0, moves = 0, assigns = 0;
    static void reset() { defaults = values = copies = moves = assigns = 0; }
    int v = 0;
    Counted() { ++defaults; }
    Counted(int x) : v(x) { ++values; }
    Counted(const Counted& o) : v(o.v) { ++copies; }
    Counted(Counted&& o) noexcept : v(o.v) { ++moves; }
    Counted& operator=(const Counted& o) { v = o.v; ++assigns; return *this; }
    Counted& operator=(Counted&& o) noexcept { v = o.v; ++assigns; return *this; }
};

struct ListInit {
    Counted c;
    explicit ListInit(int x) : c(x) {}
};

struct BodyAssign {
    Counted c;
    explicit BodyAssign(int x) { c = x; }
};

/* The same "store a name" constructor written two ways. */
struct SinkByValue {
    Counted c;
    explicit SinkByValue(Counted x) : c(std::move(x)) {}
};

struct SinkByConstRef {
    Counted c;
    explicit SinkByConstRef(const Counted& x) : c(x) {}
};

struct Implicit {
    Implicit(std::string) {}
};

/* ---- 2.2 helpers --------------------------------------------------------- */

/* Default-constructible logger for arrays: numbered in creation order. */
struct Tagged {
    static inline int next = 0;
    int id;
    Tagged() : id(next++) { g_log.push_back("+" + std::to_string(id)); }
    ~Tagged() { g_log.push_back("-" + std::to_string(id)); }
    Tagged(const Tagged&) = delete;
    Tagged& operator=(const Tagged&) = delete;
};

/* Three exits plus an exception: each acquires, then leaves differently. */
int load_level(int path)
{
    Res level("level");
    if (path == 0) return 0;              /* early return */
    Res music("music");
    if (path == 1) return 1;              /* early return with two resources */
    if (path == 2) throw std::runtime_error("corrupt level");
    g_log.push_back("done");
    return 3;
}

struct Registry {
    static inline int constructed = 0;
    int entries = 0;
    Registry() { ++constructed; }
};

Registry& registry()
{
    static Registry r;   /* constructed on the first call only */
    return r;
}

/* ---- 2.3 helpers --------------------------------------------------------- */

/* The initializer list is written in the reverse of declaration order. The
 * compiler warns (-Wreorder); the program still builds in declaration order.
 * The warning is silenced here only so that the book's build stays clean. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreorder"
struct Reordered {
    Res texture;
    Res sound;
    Res shader;
    Reordered() : shader("shd"), sound("snd"), texture("tex") {}
};
#pragma GCC diagnostic pop

/* size_ is declared before data_, so data_ may safely use it. */
struct Buffer {
    std::size_t size_;
    std::vector<int> data_;
    explicit Buffer(std::size_t n) : size_(n), data_(size_, 7) {}
};

struct Base {
    Base() { g_log.push_back("+base"); }
    ~Base() { g_log.push_back("-base"); }
};

struct Derived : Base {
    Res first{ "m1" };
    Res second{ "m2" };
    Derived() { g_log.push_back("body"); }
    ~Derived() { g_log.push_back("~body"); }
};

/* Exercise: b is declared before a; the list names them the other way. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreorder"
struct ExOrder : Base {
    Res b{ "b" };
    Res a{ "a" };
    ExOrder() : a("a"), b("b") {}
};
#pragma GCC diagnostic pop

/* A sprite with a destructor body, to show that it is skipped. */
struct LoudSprite {
    Res texture{ "tex" };
    Res sound{ "snd" };
    Res shader;
    explicit LoudSprite(bool fail_shader) : shader("shd", fail_shader) {}
    ~LoudSprite() { g_log.push_back("~LoudSprite"); }
};

/* A fake GPU API in C style: integer handles and a live count. The n-th
 * creation can be told to fail. */
namespace gpu {
int live = 0;
int created = 0;
int fail_on = -1;
int create()
{
    if (created == fail_on) {
        ++created;
        throw std::runtime_error("out of video memory");
    }
    ++created;
    ++live;
    return created;
}
void destroy(int) { --live; }
void reset(int fail)
{
    live = 0;
    created = 0;
    fail_on = fail;
}
}

/* Two raw handles: correct when nothing fails, leaks when the second fails. */
class RawSprite {
public:
    RawSprite() : tex_(gpu::create()), shader_(gpu::create()) {}
    ~RawSprite() { gpu::destroy(shader_); gpu::destroy(tex_); }
    RawSprite(const RawSprite&) = delete;
    RawSprite& operator=(const RawSprite&) = delete;
private:
    int tex_;
    int shader_;
};

/* One handle per RAII object. */
class GpuHandle {
public:
    GpuHandle() : id_(gpu::create()) {}
    ~GpuHandle() { gpu::destroy(id_); }
    GpuHandle(const GpuHandle&) = delete;
    GpuHandle& operator=(const GpuHandle&) = delete;
    int id() const { return id_; }
private:
    int id_;
};

class SafeSprite {
    GpuHandle tex_;
    GpuHandle shader_;
};

struct ThrowingDtor {
    ~ThrowingDtor() noexcept(false) {}
};

/* ---- 2.4 helpers --------------------------------------------------------- */

/* Rule of three: an owning raw pointer needs all three special members. */
class PixelBuffer {
public:
    explicit PixelBuffer(std::size_t n) : n_(n), px_(new std::uint32_t[n]())  {}
    ~PixelBuffer() { delete[] px_; }
    PixelBuffer(const PixelBuffer& o) : n_(o.n_), px_(new std::uint32_t[o.n_])
    {
        std::copy(o.px_, o.px_ + n_, px_);
    }
    PixelBuffer& operator=(const PixelBuffer& o)
    {
        if (this != &o) {
            std::uint32_t* fresh = new std::uint32_t[o.n_];   /* may throw: do it first */
            std::copy(o.px_, o.px_ + o.n_, fresh);
            delete[] px_;
            px_ = fresh;
            n_ = o.n_;
        }
        return *this;
    }
    std::uint32_t& at(std::size_t i) { return px_[i]; }
    std::uint32_t at(std::size_t i) const { return px_[i]; }
    std::size_t size() const { return n_; }
private:
    std::size_t n_;
    std::uint32_t* px_;
};

/* A C library's texture API: create returns a pointer, destroy frees it. */
struct CTexture { int id; };
int ctex_live = 0;
CTexture* ctex_create(int id) { ++ctex_live; return new CTexture{ id }; }
void ctex_destroy(CTexture* t) { --ctex_live; delete t; }

struct CTextureDeleter {
    void operator()(CTexture* t) const { ctex_destroy(t); }
};
using CTexturePtr = std::unique_ptr<CTexture, CTextureDeleter>;
using CTexturePtrFn = std::unique_ptr<CTexture, void (*)(CTexture*)>;

/* ---- the GPU timeline ---------------------------------------------------- */

/* A simulated GPU that runs kFramesInFlight frames behind the CPU. Each frame
 * records the texture ids its commands use; when the GPU "executes" a frame
 * it checks that every texture it reads is still alive. */
constexpr int kFramesInFlight = 2;

struct FakeGpu {
    std::vector<std::vector<int>> frames;   /* commands recorded per frame */
    std::vector<bool> alive;                /* alive[id] */
    int completed = -1;                     /* highest completed fence */
    int hazards = 0;                        /* reads of a freed texture */

    int create_texture()
    {
        alive.push_back(true);
        return static_cast<int>(alive.size()) - 1;
    }
    void free_texture(int id) { alive[static_cast<std::size_t>(id)] = false; }
    void draw(int frame, int id) { frames[static_cast<std::size_t>(frame)].push_back(id); }
    void begin_frame(int frame)
    {
        if (static_cast<int>(frames.size()) <= frame) frames.resize(static_cast<std::size_t>(frame) + 1);
    }
    /* Wait for fence `f`: execute every frame up to and including f. */
    void wait(int f)
    {
        while (completed < f) {
            ++completed;
            if (completed >= static_cast<int>(frames.size())) continue;
            for (int id : frames[static_cast<std::size_t>(completed)])
                if (!alive[static_cast<std::size_t>(id)]) ++hazards;
        }
    }
    int live() const
    {
        int n = 0;
        for (bool a : alive) n += a ? 1 : 0;
        return n;
    }
};

/* What the deleter saw when it drained at shutdown. */
struct Shutdown { int completed, freed, live, hazards; };
Shutdown g_shutdown{ -1, -1, -1, -1 };

/* Deferred deletion: a ring of kFramesInFlight buckets. A texture retired
 * during frame f goes into bucket f % N and is freed at the start of frame
 * f + N, right after the CPU has waited for fence f. */
template <int N>
class DeferredDeleter {
public:
    explicit DeferredDeleter(FakeGpu& gpu) : gpu_(gpu) {}
    ~DeferredDeleter()
    {
        gpu_.wait(static_cast<int>(gpu_.frames.size()) - 1);   /* full GPU wait */
        for (auto& bucket : buckets_) free_all(bucket);
        if (report) {
            g_log.push_back("drain");
            g_shutdown = { gpu_.completed, static_cast<int>(freed.size()), gpu_.live(), gpu_.hazards };
        }
    }
    DeferredDeleter(const DeferredDeleter&) = delete;
    DeferredDeleter& operator=(const DeferredDeleter&) = delete;

    void retire(int id, int frame) { buckets_[static_cast<std::size_t>(frame % N)].push_back({ id, frame }); }

    /* Called at the start of frame f, after the CPU waited for fence f - N. */
    void collect(int frame)
    {
        last_frame_ = frame;
        free_all(buckets_[static_cast<std::size_t>(frame % N)]);
    }

    std::vector<std::pair<int, int>> freed;   /* (id, frame it was freed) */
    bool report = false;                      /* record the shutdown drain */

private:
    struct Entry { int id; int retired; };
    void free_all(std::vector<Entry>& bucket)
    {
        for (const Entry& e : bucket) {
            gpu_.free_texture(e.id);
            freed.push_back({ e.id, last_frame_ });
        }
        bucket.clear();
    }
    FakeGpu& gpu_;
    std::array<std::vector<Entry>, N> buckets_{};
    int last_frame_ = 0;
};

/* One scenario: an "explosion" texture is drawn in frames 0..3 and released
 * by gameplay at the end of frame 3. A "ground" texture is drawn every
 * frame. Returns the hazards seen and the frame the explosion was freed. */
struct Timeline { int hazards; int freed_frame; int live_after; };

template <int N>
Timeline run_timeline(bool deferred, int frames_total = 6)
{
    FakeGpu gpu;
    int freed_frame = -1;
    int live_after = 0;
    {
        DeferredDeleter<N> deleter(gpu);
        const int ground = gpu.create_texture();
        const int boom = gpu.create_texture();
        for (int f = 0; f < frames_total; ++f) {
            gpu.begin_frame(f);
            gpu.wait(f - N);            /* the CPU may not run more than N frames ahead */
            deleter.collect(f);
            gpu.draw(f, ground);
            if (f <= 3) gpu.draw(f, boom);
            if (f == 3) {
                if (deferred) {
                    deleter.retire(boom, f);
                } else {
                    gpu.free_texture(boom);
                    freed_frame = f;
                }
            }
        }
        deleter.retire(ground, frames_total - 1);
        for (const auto& fr : deleter.freed)
            if (fr.first == boom) freed_frame = fr.second;
    }   /* deleter's destructor: full GPU wait, then free the rest */
    live_after = gpu.live();
    return { gpu.hazards, freed_frame, live_after };
}

/* The renderer owns the GPU, the deleter and the textures, declared in that
 * order so that they are destroyed in the reverse one. */
struct GpuTexture;

struct Renderer {
    FakeGpu gpu;
    DeferredDeleter<kFramesInFlight> deleter{ gpu };   /* refers to gpu: declared after it */
    int frame = 0;
    std::vector<std::unique_ptr<GpuTexture>> textures;
    ~Renderer();
};

struct GpuTexture {
    Renderer& r;
    int id;
    explicit GpuTexture(Renderer& rr) : r(rr), id(rr.gpu.create_texture())
    {
        g_log.push_back("+tex" + std::to_string(id));
    }
    ~GpuTexture()
    {
        r.deleter.retire(id, r.frame);
        g_log.push_back("retire");   /* vector element order is unspecified: no id */
    }
    GpuTexture(const GpuTexture&) = delete;
    GpuTexture& operator=(const GpuTexture&) = delete;
};

Renderer::~Renderer() { g_log.push_back("~Renderer"); }

} // namespace ch2

using namespace ch2;

int main()
{
    std::printf("Chapter 2 - Classes and RAII: worked examples\n");

    /* ======================================================================
     * 2.1 From structs to classes
     * ==================================================================== */
    example("2.1", "A C-style player and a class");
    {
        PlayerC pc{ "Ari", 100, 100 };
        Player p("Ari", 100);
        player_take_damage(&pc, 130);
        p.take_damage(130);
        std::printf("after 130 damage: C-style hp %d, class hp %d\n", pc.hp, p.hp());
        player_heal(&pc, 60);
        p.heal(60);
        std::printf("after heal(60):   C-style hp %d, class hp %d\n", pc.hp, p.hp());
        std::printf("sizeof(PlayerC) = %zu, sizeof(Player) = %zu, sizeof(std::string) = %zu\n",
                    sizeof(PlayerC), sizeof(Player), sizeof(std::string));
        pc.hp = -30;   /* nothing stops a C caller */
        std::printf("C-style caller writes pc.hp = -30: accepted, hp %d\n", pc.hp);
        CHECK(pc.hp == -30, "C struct accepts any value");
        CHECK(sizeof(Player) == sizeof(PlayerC), "member functions add no bytes");
        CHECK(sizeof(std::string) == 32, "libstdc++ std::string is 32 bytes");
        CHECK(sizeof(Player) == sizeof(std::string) + 2 * sizeof(int), "40 = 32 + 4 + 4");
        CHECK(p.hp() == 60, "class hp after heal is 60");
    }

    example("2.2", "Mangled names and the this parameter");
    {
        const char* names[] = { "_ZN6Player11take_damageEi", "_ZNK6Player2hpEv",
                                "_ZN13TextureHandleD1Ev", "_ZN13TextureHandleD2Ev" };
        const char* want[] = { "Player::take_damage(int)", "Player::hp() const",
                               "TextureHandle::~TextureHandle()", "TextureHandle::~TextureHandle()" };
        for (int i = 0; i < 4; ++i) {
            std::string d = demangle(names[i]);
            std::printf("%-28s -> %s\n", names[i], d.c_str());
            CHECK(d == want[i], "demangle %s", names[i]);
        }
        Probe a, b;
        const bool same_a = a.self() == &a, diff_b = b.self() != &a;
        std::printf("a.self() == &a: %s, b.self() == &a: %s\n", same_a ? "yes" : "no",
                    diff_b ? "no" : "yes");
        std::printf("sizeof(Probe) = %zu (an empty class still has size 1)\n", sizeof(Probe));
        CHECK(same_a && diff_b, "this is the address of the object the call is on");
        CHECK(sizeof(Probe) == 1, "empty class has size 1");
    }

    example("2.3", "One counter for all texture handles");
    {
        TextureHandle a("a.png");
        TextureHandle b("b.png");
        TextureHandle c("c.png");
        std::printf("ids: %d %d %d; sizeof(TextureHandle) = %zu\n", a.id(), b.id(), c.id(),
                    sizeof(TextureHandle));
        CHECK(a.id() == 1 && b.id() == 2 && c.id() == 3, "ids 1 2 3");
        CHECK(sizeof(TextureHandle) == 40, "32 (string) + 4 (int) + 4 padding");
        CHECK(sizeof(TextureHandle) % alignof(TextureHandle) == 0 && alignof(TextureHandle) == 8,
              "size rounded up to alignment 8");
    }

    example("2.4", "What outside code may touch");
    {
        std::printf("Player: read p.max_hp_ %s, call p.hp() %s, call p.take_damage(1) %s\n",
                    reads_max_hp_member<Player> ? "yes" : "no", calls_hp<Player> ? "yes" : "no",
                    calls_take_damage<Player> ? "yes" : "no");
        std::printf("struct S { int x; }: s.x %s;  class C { int x; }: c.x %s\n",
                    public_x<S> ? "public" : "private", public_x<C> ? "public" : "private");
        CHECK(!reads_max_hp_member<Player>, "max_hp_ is private");
        CHECK(calls_hp<Player> && calls_take_damage<Player>, "public interface");
        CHECK(public_x<S> && !public_x<C>, "struct defaults to public, class to private");
    }

    example("2.5", "The invariant under random play");
    {
        std::mt19937 rng(2024);
        Player p("Ari", 100);
        int lo = 100, hi = 0, violations = 0;
        int mirror = 100;   /* independent re-computation of the clamped value */
        const int ops = 100000;
        for (int i = 0; i < ops; ++i) {
            const int amount = static_cast<int>(rng() % 60);
            if (rng() % 2) {
                p.take_damage(amount);
                mirror = mirror - amount < 0 ? 0 : mirror - amount;
            } else {
                p.heal(amount);
                mirror = mirror + amount > 100 ? 100 : mirror + amount;
            }
            if (p.hp() < 0 || p.hp() > 100) ++violations;
            lo = std::min(lo, p.hp());
            hi = std::max(hi, p.hp());
        }
        std::printf("%d random take_damage/heal calls (seed 2024): min hp %d, max hp %d, "
                    "violations %d\n", ops, lo, hi, violations);
        std::printf("final hp %d (an independent clamp computation agrees: %s)\n", p.hp(),
                    p.hp() == mirror ? "yes" : "no");
        CHECK(violations == 0, "0 <= hp <= 100 always");
        CHECK(lo == 0 && hi == 100, "both bounds reached");
        CHECK(p.hp() == mirror, "mirror agrees");
    }

    example("2.6", "Calling through a const reference");
    {
        std::printf("const Player&: hp() %s, is_alive() %s, take_damage(1) %s\n",
                    calls_hp<const Player> ? "yes" : "no",
                    calls_is_alive<const Player> ? "yes" : "no",
                    calls_take_damage<const Player> ? "yes" : "no");
        Probe pr;
        std::printf("inside a const member function this is const Probe*: %s; "
                    "inside a non-const one, Probe*: %s\n",
                    pr.this_is_const() ? "yes" : "no", pr.this_is_mutable() ? "yes" : "no");
        CHECK(calls_hp<const Player> && calls_is_alive<const Player>, "const methods callable");
        CHECK(!calls_take_damage<const Player>, "non-const method not callable on const");
        CHECK(pr.this_is_const() && pr.this_is_mutable(), "type of this");
    }

    example("2.7", "Initialize, do not assign");
    {
        Counted::reset();
        ListInit a(5);
        const int l_def = Counted::defaults, l_val = Counted::values, l_as = Counted::assigns;
        Counted::reset();
        BodyAssign b(5);
        const int b_def = Counted::defaults, b_val = Counted::values, b_as = Counted::assigns;
        std::printf("member initializer list : %d default ctor, %d ctor(int), %d assignment\n",
                    l_def, l_val, l_as);
        std::printf("assignment in the body  : %d default ctor, %d ctor(int), %d assignment\n",
                    b_def, b_val, b_as);
        CHECK(l_def == 0 && l_val == 1 && l_as == 0, "list: one construction");
        CHECK(b_def == 1 && b_val == 1 && b_as == 1, "body: default, temporary, assign");
        CHECK(a.c.v == 5 && b.c.v == 5, "same final value");
    }

    example("2.8", "No silent conversion to a texture");
    {
        const bool conv = std::is_convertible_v<std::string, TextureHandle>;
        const bool cons = std::is_constructible_v<TextureHandle, std::string>;
        const bool conv_p = std::is_convertible_v<std::string, Player>;
        const bool conv_i = std::is_convertible_v<std::string, Implicit>;
        std::printf("TextureHandle t = name;  %s\n", conv ? "compiles" : "error (explicit)");
        std::printf("TextureHandle t(name);   %s\n", cons ? "compiles" : "error");
        std::printf("Implicit i = name;       %s (constructor not explicit)\n",
                    conv_i ? "compiles" : "error");
        CHECK(!conv && cons, "explicit blocks copy-initialization only");
        CHECK(!conv_p, "Player has no one-argument constructor");
        CHECK(conv_i, "non-explicit converting constructor");
    }

    example("2.9", "Copies and moves into a member");
    {
        Counted name(1);
        Counted::reset();
        SinkByValue v1(name);
        const int v1c = Counted::copies, v1m = Counted::moves;
        Counted::reset();
        SinkByValue v2(Counted(2));
        const int v2c = Counted::copies, v2m = Counted::moves;
        Counted::reset();
        SinkByConstRef r1(name);
        const int r1c = Counted::copies, r1m = Counted::moves;
        Counted::reset();
        SinkByConstRef r2(Counted(2));
        const int r2c = Counted::copies, r2m = Counted::moves;
        std::printf("                     lvalue argument   temporary argument\n");
        std::printf("by value + std::move  %d copy, %d move    %d copy, %d move\n", v1c, v1m, v2c, v2m);
        std::printf("by const&             %d copy, %d move    %d copy, %d move\n", r1c, r1m, r2c, r2m);
        CHECK(v1c == 1 && v1m == 1 && v2c == 0 && v2m == 1, "sink by value");
        CHECK(r1c == 1 && r1m == 0 && r2c == 1 && r2m == 0, "const ref always copies");
        (void)v1; (void)v2; (void)r1; (void)r2;
    }

    /* ======================================================================
     * 2.2 Object lifetime
     * ==================================================================== */
    example("2.10", "The course's demo_raii");
    demo_raii();
    CHECK(true, "demo_raii ran");

    example("2.11", "Locals and array elements in reverse");
    {
        g_log.clear();
        {
            Res a("a");
            Res b("b");
            Res c("c");
        }
        const std::string locals = joined_trim();
        g_log.clear();
        Tagged::next = 0;
        {
            Tagged arr[3];
        }
        const std::string arr = joined_trim();
        std::printf("three locals : %s\n", locals.c_str());
        std::printf("Tagged arr[3]: %s\n", arr.c_str());
        CHECK(locals == "+a +b +c -c -b -a", "locals reverse");
        CHECK(arr == "+0 +1 +2 -2 -1 -0", "array reverse");
    }

    example("2.12", "Every exit path releases");
    {
        const char* want[] = { "+level -level", "+level +music -music -level",
                               "+level +music -music -level caught", "+level +music done -music -level" };
        for (int path = 0; path < 4; ++path) {
            g_log.clear();
            try {
                load_level(path);
            } catch (const std::runtime_error&) {
                g_log.push_back("caught");
            }
            std::printf("path %d: %s\n", path, joined_trim().c_str());
            CHECK(joined_trim() == want[path], "path %d", path);
        }
    }

    example("2.13", "A function-local static is built once");
    {
        for (int i = 0; i < 3; ++i) registry().entries += 1;
        std::printf("registry() called 3 times: constructed %d time(s), entries %d\n",
                    Registry::constructed, registry().entries);
        CHECK(Registry::constructed == 1, "constructed once");
        CHECK(registry().entries == 3, "same object every call");
    }

    example("2.14", "Temporaries end at the semicolon");
    {
        g_log.clear();
        g_log.push_back("before");
        std::size_t len = Res("tmp").name.size();
        g_log.push_back("after");
        std::printf("Res(\"tmp\").name.size() = %zu: %s\n", len, joined_trim().c_str());
        CHECK(joined_trim() == "before +tmp -tmp after", "temporary dies at end of full-expression");
        g_log.clear();
        {
            const Res& r = Res("ext");
            g_log.push_back("use:" + r.name);
        }
        std::printf("const Res& r = Res(\"ext\"): %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+ext use:ext -ext", "lifetime extended to the reference's scope");
        CHECK(len == 3, "length of tmp");
    }

    example("2.15", "Dynamic lifetime with new and delete");
    {
        g_log.clear();
        Res* p = new Res("heap");
        g_log.push_back("work");
        delete p;
        std::printf("new/delete      : %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+heap work -heap", "delete runs the destructor");

        g_log.clear();
        Tagged::next = 0;
        Tagged* arr = new Tagged[3];
        delete[] arr;
        std::printf("new[3]/delete[] : %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+0 +1 +2 -2 -1 -0", "delete[] reverse order");

        g_log.clear();
        Tagged::next = 7;
        void* raw = ::operator new(sizeof(Tagged));        /* storage, no object yet */
        const std::size_t after_alloc = g_log.size();
        Tagged* t = new (raw) Tagged;                       /* lifetime begins */
        t->~Tagged();                                       /* lifetime ends */
        ::operator delete(raw);                             /* storage released */
        std::printf("operator new + placement new: %zu events after allocation, then %s\n",
                    after_alloc, joined_trim().c_str());
        CHECK(after_alloc == 0, "raw allocation constructs nothing");
        CHECK(joined_trim() == "+7 -7", "placement new and explicit destructor call");
    }

    /* ======================================================================
     * 2.3 Construction order and exception safety
     * ==================================================================== */
    example("2.16", "Members in declaration order");
    {
        g_log.clear();
        { ch2::Sprite ok(false); }
        const std::string full = joined();
        std::printf("full lifetime : %s\n", full.c_str());
        CHECK(full == "+tex +snd +shd -shd -snd -tex ", "THEORY.md log");
    }

    example("2.17", "The list does not reorder");
    {
        g_log.clear();
        { Reordered r; }
        std::printf("list written shd, snd, tex : %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+tex +snd +shd -shd -snd -tex", "declaration order wins");
        Buffer buf(4);
        std::printf("Buffer(4): size_ %zu, data_.size() %zu, data_[3] %d\n", buf.size_,
                    buf.data_.size(), buf.data_[3]);
        CHECK(buf.size_ == 4 && buf.data_.size() == 4 && buf.data_[3] == 7, "safe dependency");
    }

    example("2.18", "Bases before members, body last");
    {
        g_log.clear();
        { Derived d; }
        std::printf("Derived d: %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+base +m1 +m2 body ~body -m2 -m1 -base", "full order");
    }

    example("2.19", "When a constructor throws");
    {
        g_log.clear();
        try {
            ch2::Sprite bad(true);
        } catch (const std::runtime_error&) {
        }
        const std::string partial = joined();
        std::printf("shader throws : %s(no -shd: it never existed)\n", partial.c_str());
        CHECK(partial == "+tex +snd -snd -tex ", "THEORY.md partial log");
        g_log.clear();
        try {
            LoudSprite bad(true);
        } catch (const std::runtime_error& e) {
            g_log.push_back(std::string("caught:") + e.what());
        }
        std::printf("with a destructor body: %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+tex +snd -snd -tex caught:ctor failed", "~LoudSprite not run");
    }

    example("2.20", "Two raw handles leak, two RAII members do not");
    {
        gpu::reset(-1);
        { RawSprite ok; }
        const int raw_ok = gpu::live;
        gpu::reset(1);                 /* the second creation fails */
        try { RawSprite bad; } catch (const std::runtime_error&) {}
        const int raw_fail = gpu::live;
        gpu::reset(1);
        try { SafeSprite bad; } catch (const std::runtime_error&) {}
        const int safe_fail = gpu::live;
        std::printf("RawSprite, no failure        : live handles afterwards %d\n", raw_ok);
        std::printf("RawSprite, 2nd create throws : live handles afterwards %d (leaked)\n", raw_fail);
        std::printf("SafeSprite, 2nd create throws: live handles afterwards %d\n", safe_fail);
        CHECK(raw_ok == 0 && raw_fail == 1 && safe_fail == 0, "leak counts");
        gpu::reset(-1);
    }

    example("2.21", "Destructors are noexcept");
    {
        std::printf("nothrow destructible: TextureHandle %s, Player %s, Res %s, "
                    "ThrowingDtor %s\n",
                    std::is_nothrow_destructible_v<TextureHandle> ? "yes" : "no",
                    std::is_nothrow_destructible_v<Player> ? "yes" : "no",
                    std::is_nothrow_destructible_v<Res> ? "yes" : "no",
                    std::is_nothrow_destructible_v<ThrowingDtor> ? "yes" : "no");
        CHECK(std::is_nothrow_destructible_v<TextureHandle> && std::is_nothrow_destructible_v<Player>
              && std::is_nothrow_destructible_v<Res>, "implicitly noexcept");
        CHECK(!std::is_nothrow_destructible_v<ThrowingDtor>, "noexcept(false) opts out");
    }

    /* ======================================================================
     * 2.4 RAII in the engine
     * ==================================================================== */
    example("2.22", "Which types can be copied");
    {
        std::printf("copy-constructible: TextureHandle %s, Res %s, Player %s, PlayerC %s\n",
                    std::is_copy_constructible_v<TextureHandle> ? "yes" : "no",
                    std::is_copy_constructible_v<Res> ? "yes" : "no",
                    std::is_copy_constructible_v<Player> ? "yes" : "no",
                    std::is_copy_constructible_v<PlayerC> ? "yes" : "no");
        std::printf("copy-assignable:    TextureHandle %s, Player %s\n",
                    std::is_copy_assignable_v<TextureHandle> ? "yes" : "no",
                    std::is_copy_assignable_v<Player> ? "yes" : "no");
        CHECK(!std::is_copy_constructible_v<TextureHandle> && !std::is_copy_constructible_v<Res>,
              "deleted copies");
        CHECK(std::is_copy_constructible_v<Player> && std::is_copy_constructible_v<PlayerC>,
              "rule of zero copies");
        CHECK(!std::is_copy_assignable_v<TextureHandle> && std::is_copy_assignable_v<Player>,
              "assignment");
    }

    example("2.23", "Rule of three and rule of zero");
    {
        PixelBuffer a(4);
        a.at(0) = 0xff0000ffu;
        PixelBuffer b = a;          /* deep copy */
        b.at(0) = 0x00ff00ffu;
        PixelBuffer c(1);
        c = a;                      /* deep copy assignment */
        c.at(1) = 5;
        std::printf("PixelBuffer: a[0] %08x, b[0] %08x, c.size() %zu, c[1] %u, a[1] %u\n",
                    a.at(0), b.at(0), c.size(), c.at(1), a.at(1));
        Player p("Ari", 100);
        Player q = p;
        q.take_damage(40);
        std::printf("Player copy: p.hp() %d, q.hp() %d\n", p.hp(), q.hp());
        CHECK(a.at(0) == 0xff0000ffu && b.at(0) == 0x00ff00ffu, "independent pixels");
        CHECK(c.size() == 4 && c.at(1) == 5 && a.at(1) == 0, "assignment deep copies");
        CHECK(p.hp() == 100 && q.hp() == 60, "Player copies are independent");
    }

    example("2.24", "unique_ptr with a custom deleter");
    {
        {
            CTexturePtr grass(ctex_create(1));
            CTexturePtr hero(ctex_create(2));
            std::printf("inside scope: live C textures %d, hero id %d\n", ctex_live, hero->id);
            CHECK(ctex_live == 2 && hero->id == 2, "two live");
        }
        std::printf("after scope : live C textures %d\n", ctex_live);
        std::printf("sizeof: CTexture* %zu, unique_ptr<CTexture, CTextureDeleter> %zu, "
                    "unique_ptr<CTexture, void(*)(CTexture*)> %zu\n",
                    sizeof(CTexture*), sizeof(CTexturePtr), sizeof(CTexturePtrFn));
        CHECK(ctex_live == 0, "both destroyed");
        CHECK(sizeof(CTexturePtr) == sizeof(CTexture*), "empty deleter costs nothing");
        CHECK(sizeof(CTexturePtrFn) == 2 * sizeof(CTexture*), "function-pointer deleter is stored");
        {
            CTexturePtrFn f(ctex_create(3), ctex_destroy);
            CHECK(ctex_live == 1, "fn deleter");
        }
        CHECK(ctex_live == 0, "fn deleter freed");
    }

    example("2.25", "Freeing immediately while the GPU lags");
    {
        Timeline t = run_timeline<kFramesInFlight>(false);
        std::printf("frames in flight %d, explosion drawn in frames 0-3, freed by gameplay in frame %d\n",
                    kFramesInFlight, t.freed_frame);
        std::printf("immediate free: GPU read a freed texture %d time(s)\n", t.hazards);
        CHECK(t.hazards == 2, "frames 2 and 3 still in flight");
        CHECK(t.freed_frame == 3, "freed at frame 3");
    }

    example("2.26", "The deferred-deletion queue");
    {
        Timeline t = run_timeline<kFramesInFlight>(true);
        std::printf("deferred free : retired in frame 3, freed at the start of frame %d, "
                    "GPU hazards %d\n", t.freed_frame, t.hazards);
        CHECK(t.hazards == 0, "no hazards");
        CHECK(t.freed_frame == 3 + kFramesInFlight, "freed N frames later");
        CHECK(t.live_after == 0, "drained");
    }

    example("2.27", "Shutdown drains the queue");
    {
        g_log.clear();
        {
            Renderer r;
            r.deleter.report = true;
            r.textures.push_back(std::make_unique<GpuTexture>(r));
            r.textures.push_back(std::make_unique<GpuTexture>(r));
            for (r.frame = 0; r.frame < 3; ++r.frame) {
                r.gpu.begin_frame(r.frame);
                r.gpu.wait(r.frame - kFramesInFlight);
                r.deleter.collect(r.frame);
                for (auto& t : r.textures) r.gpu.draw(r.frame, t->id);
            }
            g_log.push_back("live" + std::to_string(r.gpu.live()) + ",gpu@" +
                            std::to_string(r.gpu.completed));
        }   /* ~Renderer, then textures, deleter, gpu: reverse declaration order */
        std::printf("log: %s\n", joined_trim().c_str());
        std::printf("at the drain: GPU completed through frame %d, freed %d, live %d, hazards %d\n",
                    g_shutdown.completed, g_shutdown.freed, g_shutdown.live, g_shutdown.hazards);
        CHECK(joined_trim() == "+tex0 +tex1 live2,gpu@0 ~Renderer retire retire drain", "shutdown log");
        CHECK(g_shutdown.completed == 2 && g_shutdown.freed == 2 && g_shutdown.live == 0
              && g_shutdown.hazards == 0, "drained cleanly");
    }

    /* ======================================================================
     * Exercise answers (checked, not quoted in the chapter)
     * ==================================================================== */
    std::printf("\n--- Exercise answers\n");
    {
        /* Ex: sizeof a string followed by a char */
        struct Pair { std::string s; char c; };
        std::printf("sizeof(struct{std::string; char}) = %zu\n", sizeof(Pair));
        CHECK(sizeof(Pair) == 40, "32 + 1 + 7 padding");

        /* Ex 2.4: the first version's take_damage(-50): hp_ = max(0, 100 + 50) = 150 */
        first_version::Player p("Ari", 100);
        p.take_damage(-50);
        std::printf("first version: take_damage(-50) on a full Player: hp %d (invariant broken)\n", p.hp());
        CHECK(p.hp() == 150, "negative damage heals past max (first version)");

        first_version::Player h("Ari", 100);
        h.heal(-200);
        std::printf("first version: heal(-200) on a full Player: hp %d (invariant broken)\n", h.hp());
        CHECK(h.hp() == -100, "negative heal goes below zero (first version)");

        /* main.cpp's Player now ignores non-positive amounts. */
        Player fp("Ari", 100), fh("Ari", 100);
        fp.take_damage(-50);
        fh.heal(-200);
        std::printf("main.cpp: take_damage(-50) -> hp %d, heal(-200) -> hp %d\n", fp.hp(), fh.hp());
        CHECK(fp.hp() == 100 && fh.hp() == 100, "main.cpp's Player keeps the invariant");
        CHECK(Player("Ari", -5).hp() == 0, "main.cpp clamps a negative max_hp to 0");

        /* Small-string optimization: 15 characters fit inside the object. */
        std::printf("std::string().capacity() = %zu\n", std::string().capacity());
        CHECK(std::string().capacity() == 15, "libstdc++ SSO capacity 15");
        CHECK(std::string("grass.png").size() <= 15, "grass.png fits in the SSO buffer");

        /* Ex: nested scope log */
        g_log.clear();
        { Res a("a"); { Res b("b"); } Res c("c"); }
        std::printf("nested: %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+a +b -b +c -c -a", "nested scope log");

        /* Ex: music declared before level */
        g_log.clear();
        { Res music("music"); Res level("level"); }
        std::printf("music first: %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+music +level -level -music", "swapped declarations");

        /* Ex: base + members b, a declared in that order */
        g_log.clear();
        { ExOrder e; }
        std::printf("base, b, a: %s\n", joined_trim().c_str());
        CHECK(joined_trim() == "+base +b +a -a -b -base", "declaration order with base");

        /* 2.4.2: N retired frames of residency at 60 fps */
        const double ms = 1000.0 * kFramesInFlight / 60.0;
        std::printf("residency of a retired texture: %.1f ms\n", ms);
        CHECK_CLOSE(ms, 33.3, 0.002, "2 frames at 60 fps is about 33 ms");

        /* Ex: deferred frame with N = 3 */
        Timeline t3 = run_timeline<3>(true, 8);
        std::printf("N = 3: freed at frame %d, hazards %d\n", t3.freed_frame, t3.hazards);
        CHECK(t3.freed_frame == 6 && t3.hazards == 0, "N = 3: retire 3 -> free 6");
        Timeline i3 = run_timeline<3>(false, 8);
        std::printf("N = 3 immediate: hazards %d\n", i3.hazards);
        CHECK(i3.hazards == 3, "N = 3 immediate: frames 1, 2, 3 in flight");

        /* Ex: sink by value with two moves (lvalue then std::move) */
        Counted name(1);
        Counted::reset();
        SinkByValue v(std::move(name));
        std::printf("SinkByValue(std::move(name)): %d copy, %d move\n", Counted::copies, Counted::moves);
        CHECK(Counted::copies == 0 && Counted::moves == 2, "two moves");

        /* Ex: SafeSprite whose first creation fails */
        g_log.clear();
        try {
            gpu::reset(0);
            SafeSprite s;
        } catch (const std::runtime_error&) {
        }
        std::printf("first create fails: live %d\n", gpu::live);
        CHECK(gpu::live == 0, "nothing to undo");
        gpu::reset(-1);
    }

    return book_finish(2);
}
