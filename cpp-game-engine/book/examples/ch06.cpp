/* ============================================================================
 * ch06.cpp - worked examples for Chapter 6, Move Semantics and Smart Pointers.
 *
 * Every number and output quoted in book/06-move-semantics.md is printed and
 * checked here. The course's own code (VertexBuffer, Texture, Sprite,
 * TextureHandle, Enemy, demo_move_and_smart_pointers) is included from
 * main.cpp. No example executes undefined behaviour: moved-from standard
 * objects are only destroyed, assigned, cleared or queried with operations
 * that have no preconditions, and every reference cycle is broken before
 * the program ends so LeakSanitizer finds nothing.
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.cpp"
#undef main

#include <cstring>
#include <sstream>
#include <type_traits>
#include <utility>

namespace ch6 {

/* Run f with std::cout redirected into a string, and return what it wrote. */
template <class F>
std::string capture(F&& f)
{
    std::ostringstream os;
    std::streambuf* old = std::cout.rdbuf(os.rdbuf());
    f();
    std::cout.rdbuf(old);
    return os.str();
}

int count_of(const std::string& s, const std::string& needle)
{
    int n = 0;
    for (std::size_t p = s.find(needle); p != std::string::npos; p = s.find(needle, p + 1)) ++n;
    return n;
}

/* An allocator that counts the allocations a container makes. */
inline long g_allocs = 0;
inline long g_bytes = 0;

template <class T>
struct CountingAlloc {
    using value_type = T;
    CountingAlloc() = default;
    template <class U>
    CountingAlloc(const CountingAlloc<U>&) noexcept {}
    T* allocate(std::size_t n)
    {
        ++g_allocs;
        g_bytes += static_cast<long>(n * sizeof(T));
        return std::allocator<T>{}.allocate(n);
    }
    void deallocate(T* p, std::size_t n) noexcept { std::allocator<T>{}.deallocate(p, n); }
    friend bool operator==(const CountingAlloc&, const CountingAlloc&) { return true; }
};

void reset_allocs() { g_allocs = g_bytes = 0; }

/* THEORY.md's Buffer: counts copy and move constructions. */
struct Buffer {
    static inline int copies = 0, moves = 0;
    std::vector<float> data;
    explicit Buffer(std::size_t n) : data(n) {}
    Buffer(const Buffer& o) : data(o.data) { ++copies; }
    Buffer(Buffer&& o) noexcept : data(std::move(o.data)) { ++moves; }
    Buffer& operator=(const Buffer&) = delete;
    Buffer& operator=(Buffer&&) = delete;
    static void reset() { copies = moves = 0; }
};

/* A member that counts every copy and move made of it. */
struct Tracer {
    static inline int copies = 0, moves = 0;
    Tracer() = default;
    Tracer(const Tracer&) { ++copies; }
    Tracer(Tracer&&) noexcept { ++moves; }
    Tracer& operator=(const Tracer&) { ++copies; return *this; }
    Tracer& operator=(Tracer&&) noexcept { ++moves; return *this; }
    static void reset() { copies = moves = 0; }
};

/* ---- Example 6.3 ------------------------------------------------------- */
template <class T>
constexpr const char* category()
{
    if constexpr (std::is_lvalue_reference_v<T>) return "lvalue";
    else if constexpr (std::is_rvalue_reference_v<T>) return "xvalue";
    else return "prvalue";
}
#define CATEGORY(...) ::ch6::category<decltype((__VA_ARGS__))>()

Vec2 make_vec() { return Vec2{ 1.0f, 2.0f }; }

/* ---- Example 6.4 ------------------------------------------------------- */
template <class T>
constexpr std::remove_reference_t<T>&& my_move(T&& t) noexcept
{
    return static_cast<std::remove_reference_t<T>&&>(t);
}

/* ---- Example 6.5 ------------------------------------------------------- */
const char* take(const std::string&) { return "take(const std::string&)"; }
const char* take(std::string&&) { return "take(std::string&&)"; }
const char* forward_named(std::string&& r) { return take(r); }

/* ---- Example 6.11 ------------------------------------------------------ */
struct Plain    { Tracer t; };
struct WithDtor { Tracer t; ~WithDtor() {} };
struct WithCopy {
    Tracer t;
    WithCopy() = default;
    WithCopy(const WithCopy& o) : t(o.t) {}
};

/* ---- Example 6.12 ------------------------------------------------------ */
struct Mesh {
    std::string name;
    std::vector<float, CountingAlloc<float>> vertices;
};

/* ---- Example 6.14 ------------------------------------------------------ */
struct NothrowMove {
    static inline int copies = 0, moves = 0;
    NothrowMove() = default;
    NothrowMove(const NothrowMove&) { ++copies; }
    NothrowMove(NothrowMove&&) noexcept { ++moves; }
};
struct ThrowingMove {
    static inline int copies = 0, moves = 0;
    ThrowingMove() = default;
    ThrowingMove(const ThrowingMove&) { ++copies; }
    ThrowingMove(ThrowingMove&&) { ++moves; }   /* not noexcept */
};
struct MoveOnlyThrowing {
    static inline int moves = 0;
    MoveOnlyThrowing() = default;
    MoveOnlyThrowing(const MoveOnlyThrowing&) = delete;
    MoveOnlyThrowing(MoveOnlyThrowing&&) { ++moves; }   /* not noexcept */
};

template <class T>
std::string grow(int n, std::vector<std::size_t>* caps = nullptr)
{
    std::vector<T> v;
    std::size_t last = 0;
    for (int i = 0; i < n; ++i) {
        v.emplace_back();
        if (caps && v.capacity() != last) caps->push_back(last = v.capacity());
    }
    return std::to_string(v.size());
}

/* ---- Example 6.16 ------------------------------------------------------ */
struct Pinned {
    int value;
    explicit Pinned(int v) : value(v) {}
    Pinned(const Pinned&) = delete;
    Pinned(Pinned&&) = delete;
};
Pinned make_pinned() { return Pinned{ 7 }; }

/* ---- Examples 6.16 - 6.19 ---------------------------------------------- */
Buffer make_prvalue() { return Buffer(1000); }
Buffer make_named()
{
    Buffer b(1000);
    b.data[0] = 1;
    return b;                      /* NRVO: permitted, not guaranteed */
}
Buffer make_either(bool flag)
{
    Buffer a(1000), b(2000);
    if (flag) return a;            /* two candidates: no NRVO, implicit move */
    return b;
}
Buffer pass_through(Buffer b) { return b; }   /* a parameter: implicit move */
struct Holder { Buffer b; };
Buffer return_member()
{
    Holder h{ Buffer(10) };
    return h.b;                    /* not a local variable: a copy */
}
Buffer return_member_moved()
{
    Holder h{ Buffer(10) };
    return std::move(h.b);         /* correct use of std::move in return */
}
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpessimizing-move"
Buffer make_pessimized()
{
    Buffer b(1000);
    return std::move(b);           /* disables NRVO: one move */
}
#pragma GCC diagnostic pop

/* ---- Example 6.20 ------------------------------------------------------ */
struct ConstMember { const Tracer t; };

/* ---- Example 6.21 ------------------------------------------------------ */
inline std::string g_log;
struct Node {
    std::string name;
    std::vector<std::unique_ptr<Node>> children;
    explicit Node(std::string n) : name(std::move(n)) {}
    ~Node() { g_log += name + " "; }
    Node* add(std::string n)
    {
        children.push_back(std::make_unique<Node>(std::move(n)));
        return children.back().get();
    }
};

/* ---- Example 6.23 ------------------------------------------------------ */
std::unique_ptr<Enemy> spawn(const std::string& kind, Vec2 pos)
{
    if (kind == "dragon") return std::make_unique<Dragon>(pos);
    return std::make_unique<Goblin>(pos);
}
void adopt(std::vector<std::unique_ptr<Enemy>>& zoo, std::unique_ptr<Enemy> e)
{
    zoo.push_back(std::move(e));
}
float height_of(const Enemy& e) { return e.position().y; }

/* ---- Example 6.25 ------------------------------------------------------ */
long count_by_value(std::shared_ptr<Texture> t) { return t.use_count(); }
long count_by_ref(const std::shared_ptr<Texture>& t) { return t.use_count(); }

/* ---- Example 6.26 ------------------------------------------------------ */
struct SceneNode {
    static inline int live = 0;
    std::string name;
    std::shared_ptr<SceneNode> parent;          /* the bug: owns its parent */
    std::vector<std::shared_ptr<SceneNode>> children;
    explicit SceneNode(std::string n) : name(std::move(n)) { ++live; }
    ~SceneNode() { --live; }
};
struct SafeNode {
    static inline int live = 0;
    std::string name;
    std::weak_ptr<SafeNode> parent;             /* the fix: observes it */
    std::vector<std::shared_ptr<SafeNode>> children;
    explicit SafeNode(std::string n) : name(std::move(n)) { ++live; }
    ~SafeNode() { --live; }
};

/* ---- Example 6.27 ------------------------------------------------------ */
class TextureCache {
public:
    std::shared_ptr<Texture> get(const std::string& name)
    {
        std::weak_ptr<Texture>& slot = cache_[name];
        if (std::shared_ptr<Texture> alive = slot.lock()) {
            ++hits;
            return alive;
        }
        auto fresh = std::make_shared<Texture>(Texture{ name });
        slot = fresh;
        ++loads;
        return fresh;
    }
    int loads = 0, hits = 0;
    bool expired(const std::string& name) const { return cache_.at(name).expired(); }

private:
    std::unordered_map<std::string, std::weak_ptr<Texture>> cache_;
};

const char* yn(bool b) { return b ? "yes" : "no"; }

void run()
{
    /* ===================================================================== */
    example("6.1", "Copying a VertexBuffer duplicates it");
    {
        std::string log = capture([] {
            VertexBuffer original(1000);
            VertexBuffer copy = original;
            std::cout << "  sizes: original " << original.size() << ", copy " << copy.size() << "\n";
        });
        std::fputs(log.c_str(), stdout);
        CHECK(count_of(log, "ctor: allocated 1000") == 1, "one allocating constructor");
        CHECK(count_of(log, "copy ctor: DUPLICATED 1000") == 1, "one duplicating copy");
        CHECK(count_of(log, "dtor: freed 1000 floats") == 2, "two buffers freed");
        CHECK(2 * 1000 * sizeof(float) == 8000, "two buffers of 4000 bytes");
    }

    example("6.2", "Moving a vector transfers three pointers");
    {
        using FV = std::vector<float, CountingAlloc<float>>;
        reset_allocs();
        FV big(1000000, 1.0f);
        const long made = g_allocs;
        const float* before = big.data();
        reset_allocs();
        FV copy = big;
        const long copy_allocs = g_allocs, copy_bytes = g_bytes;
        reset_allocs();
        FV moved = std::move(big);
        const long move_allocs = g_allocs;
        std::printf("construct 1000000 floats: %ld allocation\n", made);
        std::printf("copy: %ld allocation of %ld bytes, same data pointer: %s\n",
                    copy_allocs, copy_bytes, yn(copy.data() == before));
        std::printf("move: %ld allocations, same data pointer: %s\n",
                    move_allocs, yn(moved.data() == before));
        std::printf("source after move (libstdc++): size %zu, capacity %zu\n",
                    big.size(), big.capacity());
        std::printf("sizeof(std::vector<float>) = %zu bytes = 3 pointers\n", sizeof(std::vector<float>));
        CHECK(made == 1 && copy_allocs == 1 && copy_bytes == 4000000, "copy allocates 4 MB once");
        CHECK(move_allocs == 0 && moved.data() == before, "move allocates nothing, keeps the pointer");
        CHECK(copy.data() != before, "copy has its own storage");
        CHECK(big.empty() && big.capacity() == 0, "libstdc++ leaves the source empty");
        CHECK(sizeof(std::vector<float>) == 3 * sizeof(void*), "vector is three pointers");
        CHECK(moved.size() == 1000000 && copy.size() == 1000000, "sizes");
    }

    /* ===================================================================== */
    example("6.3", "Classifying expressions");
    {
        int x = 5;
        std::vector<int> v{ 1, 2, 3 };
        std::string s = "orc";
        struct Row { const char* expr; const char* cat; };
        const Row rows[] = {
            { "x", CATEGORY(x) },
            { "++x", CATEGORY(++x) },
            { "x++", CATEGORY(x++) },
            { "x + 1", CATEGORY(x + 1) },
            { "42", CATEGORY(42) },
            { "\"orc\"", CATEGORY("orc") },
            { "v[0]", CATEGORY(v[0]) },
            { "std::move(x)", CATEGORY(std::move(x)) },
            { "static_cast<int&&>(x)", CATEGORY(static_cast<int&&>(x)) },
            { "std::string(\"orc\")", CATEGORY(std::string("orc")) },
            { "make_vec()", CATEGORY(make_vec()) },
            { "make_vec().x", CATEGORY(make_vec().x) },
            { "std::move(s).size()", CATEGORY(std::move(s).size()) },
        };
        for (const Row& r : rows) std::printf("%-24s %s\n", r.expr, r.cat);
        const char* want[] = { "lvalue", "lvalue", "prvalue", "prvalue", "prvalue", "lvalue", "lvalue",
                               "xvalue", "xvalue", "prvalue", "prvalue", "xvalue", "prvalue" };
        int same = 0;
        for (int i = 0; i < 13; ++i) same += std::strcmp(rows[i].cat, want[i]) == 0;
        CHECK(same == 13, "all 13 categories as stated");
        CHECK(x == 5 && s == "orc", "decltype operands are unevaluated");
    }

    example("6.4", "std::move moves nothing");
    {
        std::vector<int> v{ 1, 2, 3 };
        auto&& r = std::move(v);              /* only a cast: r names v */
        std::printf("after auto&& r = std::move(v): v.size() = %zu, &r == &v: %s\n",
                    v.size(), yn(&r == &v));
        static_assert(std::is_same_v<decltype(std::move(v)), std::vector<int>&&>);
        static_assert(std::is_same_v<decltype(my_move(v)), std::vector<int>&&>);
        std::vector<int> w = my_move(v);      /* the move constructor runs here */
        std::printf("after w = my_move(v): w.size() = %zu, v.size() = %zu (libstdc++)\n",
                    w.size(), v.size());
        CHECK(&r == &v, "r is v");
        CHECK(w.size() == 3 && v.empty(), "the construction moved");
    }

    example("6.5", "Overload resolution picks the move");
    {
        std::string s = "orc";
        const std::string cs = "troll";
        std::printf("take(s)                 -> %s\n", take(s));
        std::printf("take(std::move(s))      -> %s\n", take(std::move(s)));
        std::printf("take(std::string(\"x\")) -> %s\n", take(std::string("x")));
        std::printf("take(\"x\")               -> %s\n", take("x"));
        std::printf("take(cs)                -> %s\n", take(cs));
        std::printf("take(std::move(cs))     -> %s\n", take(std::move(cs)));
        std::printf("named rvalue reference  -> %s\n", forward_named(std::string("y")));
        CHECK(std::strcmp(take(std::move(cs)), "take(const std::string&)") == 0, "const&& binds to const&");
        CHECK(std::strcmp(forward_named("y"), "take(const std::string&)") == 0, "a named && is an lvalue");
        CHECK(std::strcmp(take("x"), "take(std::string&&)") == 0, "converted temporary binds to &&");
        CHECK(s == "orc" && cs == "troll", "binding a reference moves nothing");
    }

    /* ===================================================================== */
    example("6.6", "Moved-from library objects");
    {
        auto up = std::make_unique<int>(42);
        auto up2 = std::move(up);
        auto sp = std::make_shared<int>(7);
        auto sp2 = std::move(sp);
        std::vector<int> v(100, 1);
        auto v2 = std::move(v);
        std::string shortstr = "orc";
        std::string longstr(40, 'x');
        auto s2 = std::move(shortstr);
        auto s3 = std::move(longstr);
        std::printf("unique_ptr  : get() == nullptr        %-3s  (specified)\n", yn(up == nullptr));
        std::printf("shared_ptr  : empty, use_count() = %ld  %-3s  (specified)\n",
                    sp.use_count(), yn(sp == nullptr));
        std::printf("vector      : size() = %zu                       (unspecified; libstdc++)\n", v.size());
        std::printf("short string: size() = %zu                       (unspecified; libstdc++)\n",
                    shortstr.size());
        std::printf("long string : size() = %zu                       (unspecified; libstdc++)\n",
                    longstr.size());
        v = { 4, 5 };                   /* assignment has no precondition */
        shortstr = "goblin";
        longstr.clear();
        std::printf("after reuse : v.size() = %zu, shortstr = %s, longstr.empty() = %s\n",
                    v.size(), shortstr.c_str(), yn(longstr.empty()));
        CHECK(up == nullptr && *up2 == 42, "unique_ptr source is null");
        CHECK(sp == nullptr && sp.use_count() == 0 && sp2.use_count() == 1, "shared_ptr source empty");
        CHECK(v.size() == 2 && shortstr == "goblin" && longstr.empty(), "reuse after assignment");
        CHECK(v2.size() == 100 && s2 == "orc" && s3.size() == 40, "destinations hold the values");
    }

    example("6.7", "Moving elements out of a vector");
    {
        std::vector<std::string> names{ "orc", "troll", "wyvern" };
        std::vector<std::string> roster;
        for (std::string& n : names) roster.push_back(std::move(n));
        std::printf("roster.size() = %zu, names.size() = %zu (each element moved from)\n",
                    roster.size(), names.size());
        names.clear();
        names.push_back("bat");
        std::printf("after clear and push_back: names.size() = %zu, names[0] = %s\n",
                    names.size(), names[0].c_str());
        CHECK(roster.size() == 3 && names.size() == 1 && names[0] == "bat", "sizes");
        CHECK(roster[2] == "wyvern", "values arrived");
    }

    example("6.8", "VertexBuffer specifies its moved-from state");
    {
        std::string log = capture([] {
            VertexBuffer original(1000);
            VertexBuffer moved = std::move(original);
            std::cout << "  original.size() = " << original.size()
                      << ", moved.size() = " << moved.size() << "\n";
            VertexBuffer again = original;          /* copying an empty buffer is fine */
            std::cout << "  copy of the moved-from buffer: size " << again.size() << "\n";
        });
        std::fputs(log.c_str(), stdout);
        CHECK(count_of(log, "move ctor: STOLE") == 1, "one move");
        CHECK(count_of(log, "dtor: freed 1000") == 1, "only the owner of 1000 floats logs");
        CHECK(count_of(log, "dtor: freed 0 floats") == 1, "new float[0] is not null, so the copy logs");
        CHECK(count_of(log, "original.size() = 0") == 1, "the class sets count_ = 0");
    }

    /* ===================================================================== */
    example("6.9", "The five members at work");
    {
        std::string log = capture([] {
            VertexBuffer original(1000);
            VertexBuffer copy = original;
            VertexBuffer moved = std::move(original);
            std::cout << "  -- leaving scope --\n";
        });
        std::fputs(log.c_str(), stdout);
        CHECK(count_of(log, "copy ctor") == 1 && count_of(log, "move ctor") == 1, "one of each");
        CHECK(count_of(log, "dtor: freed 1000") == 2, "two owners freed; the moved-from one is silent");
    }

    example("6.10", "Copy assignment, including self-assignment");
    {
        std::string log = capture([] {
            VertexBuffer a(4), b(8);
            a = b;
            VertexBuffer& alias = a;
            a = alias;                     /* self-assignment: the guard skips it */
            std::cout << "  a.size() = " << a.size() << ", b.size() = " << b.size() << "\n";
        });
        std::fputs(log.c_str(), stdout);
        CHECK(count_of(log, "copy assign") == 1, "self-assignment did nothing");
        CHECK(count_of(log, "a.size() = 8, b.size() = 8") == 1, "sizes");
    }

    example("6.11", "Move assignment");
    {
        std::string log = capture([] {
            VertexBuffer a(4), b(8);
            a = std::move(b);
            VertexBuffer& alias = a;
            a = std::move(alias);          /* self-move: the guard skips it */
            std::cout << "  a.size() = " << a.size() << ", b.size() = " << b.size() << "\n";
        });
        std::fputs(log.c_str(), stdout);
        CHECK(count_of(log, "move assign") == 1, "self-move did nothing");
        CHECK(count_of(log, "a.size() = 8, b.size() = 0") == 1, "sizes");
        CHECK(count_of(log, "dtor: freed") == 1, "only a owns a buffer at the end");
    }

    /* ===================================================================== */
    example("6.12", "A destructor silently disables moves");
    {
        struct R { const char* name; int c, m; bool mc; };
        R rows[3];
        Tracer::reset(); { Plain p; Plain q = std::move(p); (void)q; }
        rows[0] = { "Plain    { Tracer t; }", Tracer::copies, Tracer::moves, std::is_move_constructible_v<Plain> };
        Tracer::reset(); { WithDtor p; WithDtor q = std::move(p); (void)q; }
        rows[1] = { "WithDtor { Tracer t; ~WithDtor(); }", Tracer::copies, Tracer::moves,
                    std::is_move_constructible_v<WithDtor> };
        Tracer::reset(); { WithCopy p; WithCopy q = std::move(p); (void)q; }
        rows[2] = { "WithCopy { Tracer t; WithCopy(const&); }", Tracer::copies, Tracer::moves,
                    std::is_move_constructible_v<WithCopy> };
        for (const R& r : rows)
            std::printf("%-42s copies %d  moves %d  is_move_constructible %s\n", r.name, r.c, r.m,
                        r.mc ? "true" : "false");
        CHECK(rows[0].c == 0 && rows[0].m == 1, "Plain moves");
        CHECK(rows[1].c == 1 && rows[1].m == 0, "WithDtor copies");
        CHECK(rows[2].c == 1 && rows[2].m == 0, "WithCopy copies");
        CHECK(rows[0].mc && rows[1].mc && rows[2].mc, "the trait says true for all three");
    }

    example("6.13", "The rule of zero");
    {
        Mesh hero{ "hero", std::vector<float, CountingAlloc<float>>(3000, 0.5f) };
        reset_allocs();
        Mesh copy = hero;
        const long c = g_allocs, cb = g_bytes;
        reset_allocs();
        Mesh moved = std::move(hero);
        const long m = g_allocs;
        std::printf("copy: %ld allocation (%ld bytes); move: %ld allocations\n", c, cb, m);
        std::printf("Mesh nothrow-movable: %s, copyable: %s, special members written: 0\n",
                    yn(std::is_nothrow_move_constructible_v<Mesh>), yn(std::is_copy_constructible_v<Mesh>));
        CHECK(c == 1 && cb == 12000 && m == 0, "copy allocates once, move never");
        CHECK(moved.vertices.size() == 3000 && copy.name == "hero", "values");
    }

    example("6.14", "TextureHandle can be neither copied nor moved");
    {
        std::printf("TextureHandle: copy-constructible %s, move-constructible %s\n",
                    yn(std::is_copy_constructible_v<TextureHandle>),
                    yn(std::is_move_constructible_v<TextureHandle>));
        using UP = std::unique_ptr<TextureHandle>;
        std::printf("unique_ptr<TextureHandle>: copy-constructible %s, move-constructible %s\n",
                    yn(std::is_copy_constructible_v<UP>), yn(std::is_move_constructible_v<UP>));
        CHECK(!std::is_copy_constructible_v<TextureHandle> && !std::is_move_constructible_v<TextureHandle>,
              "deleted copy, no implicit move");
        CHECK(!std::is_copy_constructible_v<UP> && std::is_move_constructible_v<UP>, "unique_ptr is move-only");
    }

    /* ===================================================================== */
    example("6.15", "vector reallocation and noexcept");
    {
        std::vector<std::size_t> caps;
        grow<NothrowMove>(9, &caps);
        grow<ThrowingMove>(9);
        grow<MoveOnlyThrowing>(9);
        std::printf("capacity after each growth (libstdc++):");
        for (std::size_t c : caps) std::printf(" %zu", c);
        std::printf("\n");
        std::printf("9 emplace_backs, element relocations = 1 + 2 + 4 + 8 = 15\n");
        std::printf("noexcept move        : %2d moves, %2d copies\n", NothrowMove::moves, NothrowMove::copies);
        std::printf("throwing move        : %2d moves, %2d copies\n", ThrowingMove::moves, ThrowingMove::copies);
        std::printf("move-only, throwing  : %2d moves\n", MoveOnlyThrowing::moves);
        CHECK(caps == (std::vector<std::size_t>{ 1, 2, 4, 8, 16 }), "doubling growth");
        CHECK(NothrowMove::moves == 15 && NothrowMove::copies == 0, "noexcept: moves");
        CHECK(ThrowingMove::moves == 0 && ThrowingMove::copies == 15, "throwing: copies");
        CHECK(MoveOnlyThrowing::moves == 15, "move-only: moves anyway");
    }

    example("6.16", "Asking whether a move can throw");
    {
        struct R { const char* name; bool v; };
        const R rows[] = {
            { "VertexBuffer", std::is_nothrow_move_constructible_v<VertexBuffer> },
            { "Texture (implicit)", std::is_nothrow_move_constructible_v<Texture> },
            { "Sprite (implicit)", std::is_nothrow_move_constructible_v<Sprite> },
            { "std::string", std::is_nothrow_move_constructible_v<std::string> },
            { "std::vector<float>", std::is_nothrow_move_constructible_v<std::vector<float>> },
            { "std::shared_ptr<Texture>", std::is_nothrow_move_constructible_v<std::shared_ptr<Texture>> },
            { "ThrowingMove", std::is_nothrow_move_constructible_v<ThrowingMove> },
            { "WithDtor (copies)", std::is_nothrow_move_constructible_v<WithDtor> },
        };
        for (const R& r : rows) std::printf("%-26s nothrow move: %s\n", r.name, r.v ? "true" : "false");
        const bool op = noexcept(VertexBuffer(std::declval<VertexBuffer>()));
        std::printf("noexcept(VertexBuffer(std::declval<VertexBuffer>())) = %s\n", op ? "true" : "false");
        int t = 0;
        for (int i = 0; i < 6; ++i) t += rows[i].v;
        CHECK(t == 6 && !rows[6].v && !rows[7].v && op, "traits as stated");
    }

    /* ===================================================================== */
    example("6.17", "Guaranteed elision");
    {
        Buffer::reset();
        Buffer a = make_prvalue();
        std::printf("return prvalue : %d copies, %d moves\n", Buffer::copies, Buffer::moves);
        CHECK(Buffer::copies == 0 && Buffer::moves == 0, "prvalue elided");
        Buffer::reset();
        Buffer nested = Buffer(Buffer(Buffer(10)));
        std::printf("Buffer(Buffer(Buffer(10))) : %d copies, %d moves\n", Buffer::copies, Buffer::moves);
        CHECK(Buffer::copies == 0 && Buffer::moves == 0, "nested prvalues collapse");
        Pinned p = make_pinned();
        std::printf("Pinned (no copy, no move) returned by value: value %d\n", p.value);
        CHECK(p.value == 7 && !std::is_move_constructible_v<Pinned>, "pinned returned");
        CHECK(a.data.size() == 1000 && nested.data.size() == 10, "sizes");
    }

    example("6.18", "Named return value optimization");
    {
        Buffer::reset();
        Buffer b = make_named();
        std::printf("return named   : %d copies, %d moves (NRVO applied by GCC)\n", Buffer::copies, Buffer::moves);
        CHECK(Buffer::copies == 0 && Buffer::moves == 0, "NRVO applied");
        CHECK(b.data[0] == 1.0f, "value");
    }

    example("6.19", "When NRVO cannot apply");
    {
        Buffer::reset();
        Buffer e = make_either(true);
        const int ec = Buffer::copies, em = Buffer::moves;
        Buffer::reset();
        Buffer p = pass_through(Buffer(10));
        const int pc = Buffer::copies, pm = Buffer::moves;
        Buffer::reset();
        Buffer h = return_member();
        const int hc = Buffer::copies, hm = Buffer::moves;
        Buffer::reset();
        Buffer h2 = return_member_moved();
        const int h2c = Buffer::copies, h2m = Buffer::moves;
        std::printf("one of two locals    : %d copies, %d moves\n", ec, em);
        std::printf("return a parameter   : %d copies, %d moves\n", pc, pm);
        std::printf("return h.b           : %d copies, %d moves\n", hc, hm);
        std::printf("return std::move(h.b): %d copies, %d moves\n", h2c, h2m);
        CHECK(ec == 0 && em == 1, "two locals: implicit move");
        CHECK(pc == 0 && pm == 1, "parameter: implicit move");
        CHECK(hc == 1 && hm == 0, "member: copy");
        CHECK(h2c == 0 && h2m == 1, "member with std::move: move");
        CHECK(e.data.size() == 1000 && p.data.size() == 10 && h.data.size() == 10 && h2.data.size() == 10,
              "sizes");
    }

    /* ===================================================================== */
    example("6.20", "return std::move(local) is a pessimization");
    {
        Buffer::reset();
        Buffer a = make_named();
        const int nc = Buffer::copies, nm = Buffer::moves;
        Buffer::reset();
        Buffer b = make_pessimized();
        std::printf("return b            : %d copies, %d moves\n", nc, nm);
        std::printf("return std::move(b) : %d copies, %d moves\n", Buffer::copies, Buffer::moves);
        CHECK(nc == 0 && nm == 0 && Buffer::copies == 0 && Buffer::moves == 1, "pessimized");
        CHECK(a.data.size() == b.data.size(), "same result");
    }

    example("6.21", "std::move of a const object copies");
    {
        Buffer::reset();
        const Buffer frozen(10);
        Buffer c = std::move(frozen);
        std::printf("std::move(const Buffer) : %d copies, %d moves\n", Buffer::copies, Buffer::moves);
        CHECK(Buffer::copies == 1 && Buffer::moves == 0, "silently a copy");
        Tracer::reset();
        {
            ConstMember x{};
            ConstMember y = std::move(x);
            (void)y;
        }
        std::printf("move of struct { const Tracer t; } : %d copies, %d moves\n", Tracer::copies, Tracer::moves);
        CHECK(Tracer::copies == 1 && Tracer::moves == 0, "const member copies");
        static_assert(std::is_same_v<decltype(std::move(frozen)), const Buffer&&>);
        CHECK(c.data.size() == 10 && frozen.data.size() == 10, "source untouched");
    }

    /* ===================================================================== */
    example("6.22", "A unique_ptr tree destroys itself");
    {
        g_log.clear();
        {
            auto world = std::make_unique<Node>("world");
            Node* player = world->add("player");
            player->add("sword");
            world->add("enemy");
        }
        std::printf("destruction order: %.*s\n", static_cast<int>(g_log.size()) - 1, g_log.c_str());
        CHECK(g_log == "world player sword enemy ", "pre-order on libstdc++");
    }

    example("6.23", "What a smart pointer occupies");
    {
        auto lambda_del = [](int* p) { delete p; };
        struct R { const char* name; std::size_t size; };
        const R rows[] = {
            { "int*", sizeof(int*) },
            { "std::unique_ptr<int>", sizeof(std::unique_ptr<int>) },
            { "std::unique_ptr<int, decltype(lambda)>", sizeof(std::unique_ptr<int, decltype(lambda_del)>) },
            { "std::unique_ptr<int, void(*)(int*)>", sizeof(std::unique_ptr<int, void (*)(int*)>) },
            { "std::shared_ptr<int>", sizeof(std::shared_ptr<int>) },
            { "std::weak_ptr<int>", sizeof(std::weak_ptr<int>) },
        };
        for (const R& r : rows) std::printf("%-40s %2zu bytes\n", r.name, r.size);
        std::printf("unique_ptr<int> trivially copyable: %s\n",
                    yn(std::is_trivially_copyable_v<std::unique_ptr<int>>));
        const std::size_t P = sizeof(void*);
        CHECK(rows[1].size == P && rows[2].size == P && rows[3].size == 2 * P, "unique_ptr sizes");
        CHECK(rows[4].size == 2 * P && rows[5].size == 2 * P, "shared/weak are two pointers");
        CHECK(!std::is_trivially_copyable_v<std::unique_ptr<int>>, "non-trivial");
    }

    example("6.24", "Passing ownership in and out of functions");
    {
        std::vector<std::unique_ptr<Enemy>> zoo;
        std::unique_ptr<Enemy> g = spawn("goblin", Vec2{ 0, 0 });
        adopt(zoo, std::move(g));
        adopt(zoo, spawn("dragon", Vec2{ 10, 10 }));
        std::printf("g after adopt: %s; zoo.size() = %zu\n", g ? "owns" : "nullptr", zoo.size());
        std::string log = capture([&] {
            for (const auto& e : zoo) {
                e->attack();
                e->update(1.0f);
            }
        });
        std::fputs(log.c_str(), stdout);
        std::printf("heights after update(1): %.1f %.1f\n", height_of(*zoo[0]), height_of(*zoo[1]));
        CHECK(g == nullptr && zoo.size() == 2, "ownership moved into the vector");
        CHECK(height_of(*zoo[0]) == 0.0f && height_of(*zoo[1]) == 8.0f, "goblin drifts, dragon climbs");
        CHECK(zoo[0]->position().x == 1.0f, "goblin x");
    }

    /* ===================================================================== */
    example("6.25", "The course demo");
    {
        std::string log = capture([] { demo_move_and_smart_pointers(); });
        std::fputs(log.c_str(), stdout);
        CHECK(count_of(log, "use_count = 3") == 1, "three owners");
        CHECK(count_of(log, "weak_ptr expired: yes") == 1, "watcher expired");
        CHECK(count_of(log, "dtor: freed 1000 floats") == 2, "copy and moved freed at the end");
        CHECK(count_of(log, "freed texture 'atlas.png'") == 1, "unique_ptr freed the handle");
    }

    example("6.26", "Counting owners and allocations");
    {
        auto tex = std::make_shared<Texture>(Texture{ "tileset.png" });
        const long c1 = tex.use_count();
        const long byval = count_by_value(tex);
        const long byref = count_by_ref(tex);
        Sprite a{ tex, { 0, 0 } };
        const long c2 = tex.use_count();
        Sprite b{ std::move(a.texture), { 5, 5 } };
        const long c3 = tex.use_count();
        std::printf("use_count: alone %ld, inside f(shared_ptr) %ld, inside f(const shared_ptr&) %ld\n",
                    c1, byval, byref);
        std::printf("after copying into a sprite %ld, after moving it to another sprite %ld\n", c2, c3);

        reset_allocs();
        auto one = std::allocate_shared<Texture>(CountingAlloc<Texture>{}, Texture{ "a" });
        const long shared_allocs = g_allocs;
        reset_allocs();
        std::shared_ptr<Texture> two(new Texture{ "b" }, std::default_delete<Texture>{}, CountingAlloc<Texture>{});
        const long separate_allocs = g_allocs + 1;   /* + the new expression */
        std::printf("allocate_shared: %ld allocation; shared_ptr(new T, ...): %ld allocations\n",
                    shared_allocs, separate_allocs);
        CHECK(c1 == 1 && byval == 2 && byref == 1 && c2 == 2 && c3 == 2, "counts");
        CHECK(a.texture == nullptr && b.texture == tex, "moved out of a");
        CHECK(shared_allocs == 1 && separate_allocs == 2, "one block versus two");
    }

    example("6.27", "A reference cycle and its fix");
    {
        std::weak_ptr<SceneNode> handle;
        long root_count = 0;
        {
            auto root = std::make_shared<SceneNode>("root");
            auto child = std::make_shared<SceneNode>("child");
            root->children.push_back(child);
            child->parent = root;
            root_count = root.use_count();
            handle = child;
        }
        const int leaked = SceneNode::live;
        std::printf("shared_ptr parent: root.use_count() = %ld, live nodes after scope = %d\n",
                    root_count, leaked);
        if (auto c = handle.lock()) c->parent.reset();    /* break the cycle by hand */
        std::printf("after breaking the cycle by hand: live nodes = %d\n", SceneNode::live);

        long safe_count = 0;
        {
            auto root = std::make_shared<SafeNode>("root");
            auto child = std::make_shared<SafeNode>("child");
            root->children.push_back(child);
            child->parent = root;
            safe_count = root.use_count();
            std::printf("weak_ptr parent: child sees parent '%s'\n", child->parent.lock()->name.c_str());
        }
        std::printf("weak_ptr parent : root.use_count() = %ld, live nodes after scope = %d\n",
                    safe_count, SafeNode::live);
        CHECK(root_count == 2 && leaked == 2 && SceneNode::live == 0, "cycle leaks until broken");
        CHECK(safe_count == 1 && SafeNode::live == 0, "weak parent frees everything");
    }

    example("6.28", "A texture cache of weak_ptr");
    {
        TextureCache cache;
        auto a = cache.get("tileset.png");
        auto b = cache.get("tileset.png");
        std::printf("two gets: loads %d, hits %d, same object %s, use_count %ld\n",
                    cache.loads, cache.hits, yn(a == b), a.use_count());
        a.reset();
        b.reset();
        std::printf("after both owners reset: expired %s\n", yn(cache.expired("tileset.png")));
        auto c = cache.get("tileset.png");
        std::printf("third get: loads %d, hits %d\n", cache.loads, cache.hits);
        CHECK(cache.loads == 2 && cache.hits == 1, "reloaded once expired");
        CHECK(c.use_count() == 1, "cache does not own");
    }
}

/* ---- Exercise answers -------------------------------------------------- */
struct MovableHandle {        /* Exercise: give TextureHandle a move */
    static inline int frees = 0;
    std::string name;
    int id;
    MovableHandle(std::string n, int i) : name(std::move(n)), id(i) {}
    MovableHandle(MovableHandle&& o) noexcept : name(std::move(o.name)), id(std::exchange(o.id, 0)) {}
    MovableHandle& operator=(MovableHandle&& o) noexcept
    {
        if (this != &o) {
            release();
            name = std::move(o.name);
            id = std::exchange(o.id, 0);
        }
        return *this;
    }
    ~MovableHandle() { release(); }
    void release() { if (id != 0) { ++frees; id = 0; } }
};

struct Named { std::string s; Tracer t; Named() = default; };
Buffer make_by_value(Buffer b) { return b; }

void exercises()
{
    std::printf("\n--- Exercise answers\n");
    /* 6.1, 6.2: sizes */
    CHECK(1000 * sizeof(float) == 4000 && sizeof(std::vector<int>) == 24, "ex sizes");
    CHECK(sizeof(VertexBuffer) == 16, "VertexBuffer is a count and a pointer");
    CHECK(sizeof(std::array<float, 1000>) == 4000, "std::array stores its elements inline");
    /* 6.5: s + "!" is a prvalue */
    {
        std::string s = "orc";
        CHECK(std::strcmp(take(s + "!"), "take(std::string&&)") == 0, "prvalue picks &&");
    }
    /* 6.9: log of a = VertexBuffer(3) */
    {
        std::string log = capture([] {
            VertexBuffer a(2);
            a = VertexBuffer(3);
        });
        CHECK(log == "  ctor: allocated 2 floats\n  ctor: allocated 3 floats\n"
                     "  move assign: STOLE the buffer\n  dtor: freed 3 floats\n",
              "exercise 6.9 log");
    }
    /* categories in an exercise */
    {
        int a[3] = { 1, 2, 3 };
        int* p = a;
        CHECK(std::strcmp(CATEGORY(*p), "lvalue") == 0, "*p lvalue");
        CHECK(std::strcmp(CATEGORY(p + 1), "prvalue") == 0, "p+1 prvalue");
        CHECK(std::strcmp(CATEGORY(std::move(a)[0]), "xvalue") == 0, "element of xvalue array");
        CHECK(std::strcmp(CATEGORY(a[0] = 4), "lvalue") == 0, "assignment lvalue");
        CHECK(std::strcmp(CATEGORY(std::string("a") + "b"), "prvalue") == 0, "operator+ prvalue");
        (void)p;
    }
    /* movable handle: frees exactly once */
    {
        MovableHandle::frees = 0;
        {
            MovableHandle h("atlas.png", 1);
            MovableHandle g = std::move(h);
            std::vector<MovableHandle> v;
            v.push_back(std::move(g));
            v.push_back(MovableHandle("tiles.png", 2));
        }
        std::printf("movable handle frees: %d\n", MovableHandle::frees);
        CHECK(MovableHandle::frees == 2, "each id freed exactly once");
    }
    /* 9 push_backs of a noexcept type with reserve(9): zero relocations */
    {
        NothrowMove::moves = NothrowMove::copies = 0;
        std::vector<NothrowMove> v;
        v.reserve(9);
        for (int i = 0; i < 9; ++i) v.emplace_back();
        CHECK(NothrowMove::moves == 0 && NothrowMove::copies == 0, "reserve avoids relocation");
        /* 17 emplace_backs from empty: 1+2+4+8+16 = 31 relocations */
        NothrowMove::moves = 0;
        grow<NothrowMove>(17);
        std::printf("17 emplace_backs: %d relocations\n", NothrowMove::moves);
        CHECK(NothrowMove::moves == 31, "1+2+4+8+16");
    }
    /* rule of zero member with a std::string and Tracer: implicit move moves both */
    {
        Tracer::reset();
        Named a;
        Named b = std::move(a);
        CHECK(Tracer::moves == 1 && Tracer::copies == 0, "implicit move is memberwise");
    }
    /* passing by value then returning: one move in, one move out */
    {
        Buffer x(10);
        Buffer::reset();
        Buffer y = make_by_value(std::move(x));
        std::printf("by-value parameter returned: %d copies, %d moves\n", Buffer::copies, Buffer::moves);
        CHECK(Buffer::copies == 0 && Buffer::moves == 2, "move in, implicit move out");
        Buffer::reset();
        Buffer z = make_by_value(y);
        CHECK(Buffer::copies == 1 && Buffer::moves == 1, "copy in, move out");
    }
    /* make_either(false) also: 0 copies, 1 move */
    {
        Buffer::reset();
        Buffer e = make_either(false);
        CHECK(Buffer::copies == 0 && Buffer::moves == 1 && e.data.size() == 2000, "either(false)");
    }
    /* scene graph exercise: shared parent leaks 2 nodes, weak parent 0 (Example 6.27) */
    /* use_count in a chain */
    {
        auto t = std::make_shared<Texture>(Texture{ "x" });
        std::vector<std::shared_ptr<Texture>> v(5, t);
        CHECK(t.use_count() == 6, "1 + 5 copies");
        std::weak_ptr<Texture> w = t;
        CHECK(t.use_count() == 6, "weak_ptr does not count");
        v.clear();
        t.reset();
        CHECK(w.expired() && w.lock() == nullptr, "expired after last owner");
    }
    /* unique_ptr release/reset */
    {
        auto p = std::make_unique<int>(3);
        int* raw = p.release();
        CHECK(p == nullptr && *raw == 3, "release gives up ownership");
        std::unique_ptr<int> q(raw);
        q.reset();
        CHECK(q == nullptr, "reset frees");
    }
}

} // namespace ch6

int main()
{
    ch6::run();
    ch6::exercises();
    return book_finish(6);
}
