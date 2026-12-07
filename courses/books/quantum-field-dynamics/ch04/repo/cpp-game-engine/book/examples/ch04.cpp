/* ============================================================================
 * ch04.cpp - worked examples for Chapter 4 of the book: Templates and the
 * Standard Library.
 *
 * Every ```text block in book/04-templates-stl.md is printed by this program,
 * and every number the chapter states is checked here with CHECK/CHECK_CLOSE.
 * The course's own code (my_clamp, Grid, demo_templates_and_stl) is reused by
 * including main.cpp with its main() renamed.
 *
 * Built by `make book-check CH=4` as C++20 with -Wall -Wextra -pedantic -O1
 * plus AddressSanitizer and UBSan. No undefined behaviour is executed: the
 * chapter shows ill-formed or undefined code only in excerpts that are not
 * compiled here. No addresses or timings are printed.
 * Platform assumed by the text: x86-64 Linux, GCC 13.3, libstdc++, Itanium
 * C++ ABI.
 * ========================================================================== */

#define main course_main
#include "../../main.cpp"
#undef main

#include <complex>
#include <concepts>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cxxabi.h>
#include <list>
#include <map>
#include <new>
#include <ranges>
#include <stdexcept>
#include <type_traits>
#include "book_check.h"

/* ---- Allocation counter ---------------------------------------------------
 * Replacing the global operator new is allowed (C++20 [replacement.functions]).
 * Every allocation made through new, including the default std::allocator,
 * passes through here, so examples can count heap allocations exactly. */
static long g_news = 0;

/* noinline keeps GCC from pairing an inlined free() with a new-expression
 * at the call site (a false -Wmismatched-new-delete). */
[[gnu::noinline]] void* operator new(std::size_t n)
{
    ++g_news;
    if (void* p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc{};
}
[[gnu::noinline]] void* operator new(std::size_t n, const std::nothrow_t&) noexcept
{
    ++g_news;
    return std::malloc(n ? n : 1);
}
[[gnu::noinline]] void operator delete(void* p) noexcept { std::free(p); }
[[gnu::noinline]] void operator delete(void* p, std::size_t) noexcept { std::free(p); }
[[gnu::noinline]] void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }

namespace book {

/* ---- 4.1 helpers ---------------------------------------------------------- */

/* The C way: a function-like macro evaluates its arguments textually. */
#define CLAMP(v, lo, hi) ((v) < (lo) ? (lo) : (v) > (hi) ? (hi) : (v))

static int g_rolls = 0;
static int roll(int value)
{
    ++g_rolls;
    return value;
}

/* One static counter per instantiation: each T gets its own function. */
template <typename T>
int instantiation_calls()
{
    static int calls = 0;
    return ++calls;
}

/* A printable name for the types the deduction examples produce. */
template <typename T>
constexpr const char* type_name()
{
    if constexpr (std::is_same_v<T, int>) return "int";
    else if constexpr (std::is_same_v<T, const int>) return "const int";
    else if constexpr (std::is_same_v<T, int&>) return "int&";
    else if constexpr (std::is_same_v<T, const int&>) return "const int&";
    else if constexpr (std::is_same_v<T, int*>) return "int*";
    else if constexpr (std::is_same_v<T, int[4]>) return "int[4]";
    else if constexpr (std::is_same_v<T, const char*>) return "const char*";
    else if constexpr (std::is_same_v<T, const char[7]>) return "const char[7]";
    else if constexpr (std::is_same_v<T, double>) return "double";
    else return "other";
}

template <typename T> const char* by_value(T) { return type_name<T>(); }
template <typename T> const char* by_ref(T&) { return type_name<T>(); }
template <typename T> const char* by_fwd(T&&) { return type_name<T>(); }

/* A function template and a non-template with the same name. */
template <typename T> const char* pick(T) { return "template pick<T>"; }
static const char* pick(int) { return "non-template pick(int)"; }

/* Two-phase lookup: g(1) below does not depend on T, so it is bound when
 * the template is defined, before g(int) exists. */
static const char* g(double) { return "g(double)"; }
template <typename T> const char* call_g(T) { return g(1); }
static const char* g(int) { return "g(int)"; }

/* A dependent call: label(t) is looked up again, by ADL, at instantiation. */
template <typename T> const char* describe_dep(const T& t) { return label(t); }

/* typename: C::value_type names a type only once C is known. */
template <typename C>
typename C::value_type first_or(const C& c, typename C::value_type fallback)
{
    return c.empty() ? fallback : *c.begin();
}

} // namespace book

/* Declared after describe_dep, in the namespace of its argument type. */
namespace game {
struct Tile {
    char glyph;
};
static const char* label(const Tile&) { return "game::label(Tile)"; }
} // namespace game

/* A non-template overload for C strings: compare text, not addresses. */
static const char* my_clamp(const char* value, const char* lo, const char* hi)
{
    if (std::strcmp(value, lo) < 0) return lo;
    if (std::strcmp(value, hi) > 0) return hi;
    return value;
}

namespace book {

/* ---- 4.2 helpers ---------------------------------------------------------- */

/* Number of 4-neighbours of (x, y) that lie inside the grid. */
template <typename T>
int inside_neighbours(const Grid<T>& g, int x, int y)
{
    static const int dx[4] = { 1, -1, 0, 0 };
    static const int dy[4] = { 0, 0, 1, -1 };
    int n = 0;
    for (int k = 0; k < 4; k++) {
        if (g.in_bounds(x + dx[k], y + dy[k])) n++;
    }
    return n;
}

/* Partial specialization: recognise any Grid<T>. */
template <typename T> struct is_grid : std::false_type {};
template <typename T> struct is_grid<Grid<T>> : std::true_type {};
template <typename T> inline constexpr bool is_grid_v = is_grid<T>::value;

/* Non-type template parameters: the size is part of the type. */
template <typename T, int W, int H>
struct FixedGrid {
    std::array<T, static_cast<std::size_t>(W) * static_cast<std::size_t>(H)> cells{};
    T& at(int x, int y) { return cells[static_cast<std::size_t>(y * W + x)]; }
    static constexpr int width() { return W; }
    static constexpr int height() { return H; }
};

/* ---- 4.3 helpers ---------------------------------------------------------- */

struct SpriteInfo {
    std::string name;
    int layer;
};

/* What a lambda [hp, dt](float s) { ... } compiles into. */
struct DamageOverTime {
    int hp;
    float dt;
    float operator()(float s) const { return static_cast<float>(hp) - s * dt; }
};

template <typename F> int apply_twice(F f, int x) { return f(f(x)); }
static int apply_twice_erased(const std::function<int(int)>& f, int x) { return f(f(x)); }

/* ---- 4.4 helpers ---------------------------------------------------------- */

template <typename V>
concept VectorSpace = requires(V a, V b, double s) {
    { a + b } -> std::same_as<V>;
    { a - b } -> std::same_as<V>;
    { a * s } -> std::same_as<V>;
};

template <typename V>
concept InnerProductSpace = VectorSpace<V> && requires(V a, V b) {
    { dot(a, b) } -> std::convertible_to<double>;
};

template <VectorSpace V>
constexpr V lerp(V a, V b, double t)
{
    return a + (b - a) * t;
}

struct GenericTag {};
struct EuclidTag {};
template <VectorSpace V> GenericTag norm_kind(V) { return {}; }
template <InnerProductSpace V> EuclidTag norm_kind(V) { return {}; }

template <typename V> constexpr const char* tag_name(V)
{
    return std::is_same_v<V, EuclidTag> ? "InnerProductSpace overload" : "VectorSpace overload";
}

/* The same requirements re-typed instead of naming VectorSpace<V>. */
template <typename V>
concept InnerProductSpaceCopy = requires(V a, V b, double s) {
    { a + b } -> std::same_as<V>;
    { a - b } -> std::same_as<V>;
    { a * s } -> std::same_as<V>;
    { dot(a, b) } -> std::convertible_to<double>;
};
template <VectorSpace V> GenericTag norm_kind2(V) { return {}; }
template <InnerProductSpaceCopy V> EuclidTag norm_kind2(V) { return {}; }
template <typename V> concept NormKind2Callable = requires(V v) { norm_kind2(v); };

/* A third overload whose constraint is a conjunction containing IPS. */
template <VectorSpace V> GenericTag norm_kind3(V) { return {}; }
template <InnerProductSpace V> EuclidTag norm_kind3(V) { return {}; }
struct TrivialTag {};
template <typename V>
    requires InnerProductSpace<V> && std::is_trivially_copyable_v<V>
TrivialTag norm_kind3(V) { return {}; }

/* A colour blends like a vector but has no inner product. */
struct Color {
    double r = 0, g = 0, b = 0;
};
static Color operator+(Color a, Color c) { return { a.r + c.r, a.g + c.g, a.b + c.b }; }
static Color operator-(Color a, Color c) { return { a.r - c.r, a.g - c.g, a.b - c.b }; }
static Color operator*(Color a, double s) { return { a.r * s, a.g * s, a.b * s }; }

/* A quaternion, with the vector-space operations of R^4. */
struct Quat {
    double w = 1, x = 0, y = 0, z = 0;
};
static Quat operator+(Quat a, Quat b) { return { a.w + b.w, a.x + b.x, a.y + b.y, a.z + b.z }; }
static Quat operator-(Quat a, Quat b) { return { a.w - b.w, a.x - b.x, a.y - b.y, a.z - b.z }; }
static Quat operator*(Quat a, double s) { return { a.w * s, a.x * s, a.y * s, a.z * s }; }
static double norm(Quat q) { return std::sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z); }

/* Nominal opt-in, emulated with a variable template. */
template <typename T> inline constexpr bool enable_vector_space = false;
template <> inline constexpr bool enable_vector_space<Color> = true;
template <typename V> concept DeclaredVectorSpace = VectorSpace<V> && enable_vector_space<V>;

/* Constrained clamp, and a Grid whose constructor states its requirement. */
template <std::totally_ordered T>
T clamp_c(T value, T lo, T hi)
{
    if (value < lo) return lo;
    if (value > hi) return hi;
    return value;
}
template <typename T> concept Clampable = requires(T v) { clamp_c(v, v, v); };

template <typename T>
class CheckedGrid {
public:
    CheckedGrid(int w, int h, T fill = T{})
        requires std::copy_constructible<T>
        : w_(w), cells_(static_cast<std::size_t>(w) * static_cast<std::size_t>(h), fill)
    {
    }
    int width() const { return w_; }

private:
    int w_;
    std::vector<T> cells_;
};

template <typename T>
    requires std::copy_constructible<T>
class StrictGrid {
    std::vector<T> cells_;
};
template <typename T> concept StrictGridOk = requires { typename StrictGrid<T>; };

/* C++17 style: enable_if on a hand-written trait. */
template <typename V, typename = void> struct has_dot : std::false_type {};
template <typename V>
struct has_dot<V, std::void_t<decltype(dot(std::declval<V>(), std::declval<V>()))>> : std::true_type {};

template <typename V, std::enable_if_t<has_dot<V>::value, int> = 0>
const char* norm_kind17(V) { return "Euclidean (enable_if)"; }
template <typename V, std::enable_if_t<!has_dot<V>::value, int> = 0>
const char* norm_kind17(V) { return "generic (enable_if)"; }

/* C++20 style: one function, if constexpr on a concept. */
template <VectorSpace V>
double length(V v)
{
    if constexpr (InnerProductSpace<V>) return std::sqrt(static_cast<double>(dot(v, v)));
    else return v < 0 ? -static_cast<double>(v) : static_cast<double>(v);
}

} // namespace book

/* Exercise 4.6: a second clamp template; (5, 0, 1) is ambiguous. */
namespace ex46 {
template <typename T> const char* f(T, T, T) { return "T, T, T"; }
template <typename T> const char* f(T, int, int) { return "T, int, int"; }
template <typename T> concept Callable = requires(T v) { f(v, 0, 1); };
} // namespace ex46

/* Compile-time facts the chapter states. */
static_assert(book::VectorSpace<double> && book::VectorSpace<Vec2>);
static_assert(!book::VectorSpace<std::string>, "string + string exists, string - string and string * double do not");
static_assert(book::InnerProductSpace<Vec2> && !book::InnerProductSpace<double>);
static_assert(std::is_same_v<decltype(book::norm_kind(Vec2{})), book::EuclidTag>);
static_assert(std::is_same_v<decltype(book::norm_kind(1.0)), book::GenericTag>);
static_assert(book::lerp(0.0, 10.0, 0.25) == 2.5, "evaluated by the compiler");
static_assert(sizeof(book::FixedGrid<char, 6, 3>) == 18);

int main()
{
    using namespace book;

    /* ====================================================================
     * 4.1 Function templates
     * ==================================================================== */
    example("4.1", "A macro evaluates its argument more than once");
    {
        g_rolls = 0;
        int m = CLAMP(roll(5), 0, 10);
        int macro_calls = g_rolls;
        g_rolls = 0;
        int t = my_clamp(roll(5), 0, 10);
        int template_calls = g_rolls;
        std::printf("CLAMP(roll(5), 0, 10)    = %d   roll() called %d times\n", m, macro_calls);
        std::printf("my_clamp(roll(5), 0, 10) = %d   roll() called %d time\n", t, template_calls);
        CHECK(m == 5 && t == 5, "both clamp 5 to 5");
        CHECK(macro_calls == 3, "macro evaluates v three times when lo <= v <= hi");
        CHECK(template_calls == 1, "a function evaluates its argument once");
        g_rolls = 0;
        int m2 = CLAMP(roll(15), 0, 10);
        std::printf("CLAMP(roll(15), 0, 10)   = %d  roll() called %d times\n", m2, g_rolls);
        CHECK(m2 == 10 && g_rolls == 2, "above the range: two evaluations");
    }

    example("4.2", "One template, two instantiations");
    {
        auto a = my_clamp(15, 0, 10);
        auto b = my_clamp(3.7f, 0.0f, 1.0f);
        std::printf("my_clamp(15, 0, 10)      = %d    (T = %s)\n", a,
                    std::is_same_v<decltype(a), int> ? "int" : "?");
        std::printf("my_clamp(3.7f, 0.f, 1.f) = %g     (T = %s)\n", static_cast<double>(b),
                    std::is_same_v<decltype(b), float> ? "float" : "?");
        std::printf("std::clamp agrees: %s\n",
                    (a == std::clamp(15, 0, 10) && b == std::clamp(3.7f, 0.0f, 1.0f)) ? "yes" : "no");
        CHECK(a == 10 && b == 1.0f, "clamped values");
        CHECK((std::is_same_v<decltype(a), int> && std::is_same_v<decltype(b), float>), "deduced types");
        CHECK(a == std::clamp(15, 0, 10) && b == std::clamp(3.7f, 0.0f, 1.0f), "matches std::clamp");
    }

    example("4.3", "Each instantiation is a separate function");
    {
        instantiation_calls<int>();
        instantiation_calls<int>();
        int ni = instantiation_calls<int>();
        int nf = instantiation_calls<float>();
        std::printf("instantiation_calls<int>  : third call returns %d\n", ni);
        std::printf("instantiation_calls<float>: first call returns %d\n", nf);
        CHECK(ni == 3 && nf == 1, "one static counter per instantiation");
        const char* sym = "_Z8my_clampIiET_S0_S0_S0_";
        int status = -1;
        char* dem = abi::__cxa_demangle(sym, nullptr, nullptr, &status);
        std::printf("%s demangles to: %s\n", sym, status == 0 ? dem : "?");
        CHECK(status == 0 && std::strcmp(dem, "int my_clamp<int>(int, int, int)") == 0,
              "Itanium mangling of my_clamp<int>");
        std::free(dem);
    }

    example("4.4", "Deduction must agree, or be told");
    {
        double d = my_clamp<double>(15, 0, 10.5);
        int i = my_clamp(15, 0, static_cast<int>(10.5));
        std::printf("my_clamp<double>(15, 0, 10.5)           = %g\n", d);
        std::printf("my_clamp(15, 0, static_cast<int>(10.5)) = %d\n", i);
        CHECK(d == 10.5 && i == 10, "explicit argument vs. a cast");
    }

    example("4.5", "What deduction strips");
    {
        const int ci = 7;
        int n = 3;
        int arr[4] = { 1, 2, 3, 4 };
        std::printf("by_value(T):  ci -> %s, arr -> %s, \"goblin\" -> %s\n", by_value(ci), by_value(arr),
                    by_value("goblin"));
        std::printf("by_ref(T&):   ci -> %s, arr -> %s\n", by_ref(ci), by_ref(arr));
        std::printf("by_fwd(T&&):  n -> %s, 5 -> %s\n", by_fwd(n), by_fwd(5));
        CHECK(std::strcmp(by_value(ci), "int") == 0, "top-level const dropped");
        CHECK(std::strcmp(by_value(arr), "int*") == 0, "array decays");
        CHECK(std::strcmp(by_value("goblin"), "const char*") == 0, "literal decays");
        CHECK(std::strcmp(by_ref(ci), "const int") == 0, "const kept by reference");
        CHECK(std::strcmp(by_ref(arr), "int[4]") == 0, "array kept by reference");
        CHECK(std::strcmp(by_fwd(n), "int&") == 0 && std::strcmp(by_fwd(5), "int") == 0, "forwarding ref");
    }

    example("4.6", "Templates and non-templates in one overload set");
    {
        std::printf("pick(7)   -> %s\n", pick(7));
        std::printf("pick(7L)  -> %s\n", pick(7L));
        std::printf("pick('a') -> %s\n", pick('a'));
        const char* s = my_clamp("zombie", "goblin", "orc");
        std::printf("my_clamp(\"zombie\", \"goblin\", \"orc\") = \"%s\"\n", s);
        CHECK(std::strcmp(pick(7), "non-template pick(int)") == 0, "tie goes to the non-template");
        CHECK(std::strcmp(pick(7L), "template pick<T>") == 0, "exact match beats conversion");
        CHECK(std::strcmp(pick('a'), "template pick<T>") == 0, "exact match beats promotion");
        CHECK(std::strcmp(s, "orc") == 0, "strcmp overload chosen");
    }

    example("4.7", "Two-phase lookup");
    {
        std::printf("g(1) called directly      -> %s\n", g(1));
        std::printf("g(1) inside call_g<int>   -> %s\n", call_g(0));
        CHECK(std::strcmp(g(1), "g(int)") == 0, "direct call sees both");
        CHECK(std::strcmp(call_g(0), "g(double)") == 0, "non-dependent name bound at definition");
    }

    example("4.8", "Dependent names: ADL and typename");
    {
        game::Tile wall{ '#' };
        std::vector<int> hp = { 40, 25 };
        std::vector<int> none;
        std::printf("describe_dep(Tile)         -> %s\n", describe_dep(wall));
        std::printf("first_or({40, 25}, -1)     -> %d\n", first_or(hp, -1));
        std::printf("first_or({}, -1)           -> %d\n", first_or(none, -1));
        CHECK(std::strcmp(describe_dep(wall), "game::label(Tile)") == 0, "found by ADL");
        CHECK(first_or(hp, -1) == 40 && first_or(none, -1) == -1, "first_or");
    }

    /* ====================================================================
     * 4.2 Class templates: the Grid
     * ==================================================================== */
    example("4.9", "The course's templates and STL tour");
    demo_templates_and_stl();
    {
        Grid<char> tilemap(6, 3, '.');
        tilemap.at(2, 1) = '#';
        tilemap.at(3, 1) = '#';
        int walls = 0;
        for (int y = 0; y < 3; y++)
            for (int x = 0; x < 6; x++) walls += tilemap.at(x, y) == '#';
        CHECK(walls == 2 && tilemap.width() == 6 && tilemap.height() == 3, "tilemap 6x3, two walls");
        std::vector<int> damage_log = { 12, 7, 30, 5 };
        CHECK(std::accumulate(damage_log.begin(), damage_log.end(), 0) == 12 + 7 + 30 + 5, "54");
    }

    example("4.10", "Counting allocations: flat against nested");
    {
        long before = g_news;
        Grid<char> flat(6, 3, '.');
        long flat_allocs = g_news - before;
        before = g_news;
        std::vector<std::vector<char>> nested(3, std::vector<char>(6, '.'));
        long nested_allocs = g_news - before;
        std::ptrdiff_t step_x = &flat.at(1, 0) - &flat.at(0, 0);
        std::ptrdiff_t step_y = &flat.at(0, 1) - &flat.at(0, 0);
        std::ptrdiff_t wrap = &flat.at(0, 1) - &flat.at(5, 0);
        std::printf("Grid<char>(6, 3)            : %ld allocation\n", flat_allocs);
        std::printf("vector<vector<char>>(3, row): %ld allocations (1 temporary row + 1 outer + 3 rows)\n",
                    nested_allocs);
        std::printf("&at(1,0) - &at(0,0) = %td, &at(0,1) - &at(0,0) = %td, &at(0,1) - &at(5,0) = %td\n",
                    step_x, step_y, wrap);
        CHECK(flat_allocs == 1, "flat grid: one allocation");
        CHECK(nested_allocs == 5, "nested: temp + outer + 3 rows");
        CHECK(step_x == 1 && step_y == 6 && wrap == 1, "row-major, contiguous across rows");
        CHECK(&flat.at(4, 2) - &flat.at(0, 0) == 2 * 6 + 4, "index y*w + x");
    }

    example("4.11", "in_bounds and the neighbours of a cell");
    {
        Grid<int> map(10, 6, 0);
        const Grid<int>& view = map;
        int corner = inside_neighbours(view, 0, 0);
        int edge = inside_neighbours(view, 5, 0);
        int inner = inside_neighbours(view, 5, 3);
        int total = 0;
        for (int y = 0; y < 6; y++)
            for (int x = 0; x < 10; x++) total += inside_neighbours(view, x, y);
        int formula = 2 * (6 * (10 - 1) + 10 * (6 - 1));
        std::printf("neighbours inside a 10x6 grid: corner %d, edge %d, interior %d\n", corner, edge, inner);
        std::printf("sum over all 60 cells = %d = 2 * (6*9 + 10*5)\n", total);
        CHECK(corner == 2 && edge == 3 && inner == 4, "neighbour counts");
        CHECK(total == formula && total == 208, "sum of degrees = twice the edges");
        static_assert(std::is_same_v<decltype(view.at(0, 0)), const int&>);
        static_assert(std::is_same_v<decltype(map.at(0, 0)), int&>);
    }

    example("4.12", "Instantiation is lazy, and traits can be fooled");
    {
        using UP = std::unique_ptr<int>;
        std::printf("sizeof(Grid<char>) = %zu, sizeof(Grid<unique_ptr<int>>) = %zu\n", sizeof(Grid<char>),
                    sizeof(Grid<UP>));
        std::printf("is_constructible_v<Grid<unique_ptr<int>>, int, int> = %s\n",
                    std::is_constructible_v<Grid<UP>, int, int> ? "true" : "false");
        std::printf("is_copy_constructible_v<vector<unique_ptr<int>>>   = %s\n",
                    std::is_copy_constructible_v<std::vector<UP>> ? "true" : "false");
        CHECK(sizeof(Grid<char>) == 32 && sizeof(Grid<UP>) == 32, "two ints + a 24-byte vector");
        CHECK(sizeof(Grid<char>) == 2 * sizeof(int) + sizeof(std::vector<char>), "layout");
        CHECK((std::is_constructible_v<Grid<UP>, int, int>), "trait sees only the declaration");
        CHECK(std::is_copy_constructible_v<std::vector<UP>>, "vector's copy ctor is unconstrained");
    }

    example("4.13", "Specializations: is_grid and vector<bool>");
    {
        std::vector<bool> flags(1);
        bool ref_is_bool_ref = std::is_same_v<std::vector<bool>::reference, bool&>;
        std::printf("is_grid_v<Grid<int>> = %d, is_grid_v<std::vector<int>> = %d\n", is_grid_v<Grid<int>>,
                    is_grid_v<std::vector<int>>);
        std::printf("vector<bool>::reference is bool&: %s\n", ref_is_bool_ref ? "yes" : "no");
        std::printf("vector<bool>(1).capacity() = %zu bits\n", flags.capacity());
        CHECK((is_grid_v<Grid<int>> && is_grid_v<Grid<char>> && !is_grid_v<std::vector<int>>), "is_grid");
        CHECK(!ref_is_bool_ref, "vector<bool> hands out a proxy");
        CHECK(flags.capacity() == 64, "libstdc++ packs bits into 64-bit words");
    }

    example("4.14", "The size as a template argument");
    {
        FixedGrid<char, 6, 3> fg;
        fg.cells.fill('.');
        fg.at(2, 1) = '#';
        bool distinct = !std::is_same_v<FixedGrid<char, 6, 3>, FixedGrid<char, 3, 6>>;
        long before = g_news;
        FixedGrid<int, 10, 6> fi{};
        long allocs = g_news - before;
        std::printf("sizeof(FixedGrid<char, 6, 3>) = %zu, sizeof(FixedGrid<int, 10, 6>) = %zu\n",
                    sizeof(FixedGrid<char, 6, 3>), sizeof(fi));
        std::printf("FixedGrid<char,6,3> and FixedGrid<char,3,6> are different types: %s\n",
                    distinct ? "yes" : "no");
        std::printf("heap allocations to create one: %ld\n", allocs);
        CHECK(sizeof(FixedGrid<char, 6, 3>) == 18 && sizeof(fi) == 10 * 6 * sizeof(int), "sizes");
        CHECK(distinct && allocs == 0 && fg.at(2, 1) == '#', "no heap, distinct types");
    }

    /* ====================================================================
     * 4.3 The standard library in engine terms
     * ==================================================================== */
    example("4.15", "How a vector grows");
    {
        std::vector<int> v;
        std::size_t cap = v.capacity();
        int reallocs = 0;
        std::size_t moved = 0;
        std::printf("capacities:");
        for (int i = 0; i < 1000; i++) {
            if (v.size() == v.capacity()) moved += v.size();
            v.push_back(i);
            if (v.capacity() != cap) {
                cap = v.capacity();
                reallocs++;
                std::printf(" %zu", cap);
            }
        }
        std::printf("\n%d allocations (%d of them reallocations) for 1000 push_backs; %zu elements moved in total\n",
                    reallocs, reallocs - 1, moved);
        std::vector<int> r;
        long before = g_news;
        r.reserve(1000);
        for (int i = 0; i < 1000; i++) r.push_back(i);
        long reserved_allocs = g_news - before;
        std::printf("with reserve(1000): %ld allocation\n", reserved_allocs);
        CHECK(reallocs == 11 && cap == 1024, "doubling: 1, 2, 4, ..., 1024");
        CHECK(moved == 1023, "1 + 2 + ... + 512 = 1023");
        CHECK(moved < 2 * 1000, "amortized O(1)");
        CHECK(reserved_allocs == 1, "reserve: one allocation");
    }

    example("4.16", "The asset registry and operator[]");
    {
        std::unordered_map<std::string, int> texture_ids = {
            { "hero.png", 1 }, { "grass.png", 2 }, { "slime.png", 3 },
        };
        bool has = texture_ids.contains("missing.png");
        auto it = texture_ids.find("missing.png");
        std::printf("size %zu; contains(\"missing.png\") = %s; find == end: %s\n", texture_ids.size(),
                    has ? "true" : "false", it == texture_ids.end() ? "yes" : "no");
        const char* what = "";
        try {
            (void)texture_ids.at("missing.png");
        } catch (const std::out_of_range&) {
            what = "std::out_of_range";
        }
        std::printf("at(\"missing.png\") throws %s\n", what);
        int id = texture_ids["missing.png"];
        std::printf("operator[](\"missing.png\") returns %d, and size is now %zu\n", id, texture_ids.size());
        std::printf("load factor <= max_load_factor (%.1f): %s\n",
                    static_cast<double>(texture_ids.max_load_factor()),
                    texture_ids.load_factor() <= texture_ids.max_load_factor() ? "yes" : "no");
        CHECK(!has && std::strcmp(what, "std::out_of_range") == 0, "lookups that do not insert");
        CHECK(id == 0 && texture_ids.size() == 4, "operator[] inserts a value-initialized int");
        CHECK(texture_ids.max_load_factor() == 1.0f, "default max load factor 1.0");
        CHECK(texture_ids.load_factor() <= texture_ids.max_load_factor(), "rehash keeps the bound");
    }

    example("4.17", "Iterators, ranges and accumulate");
    {
        std::vector<int> damage_log = { 12, 7, 30, 5 };
        int by_alg = std::accumulate(damage_log.begin(), damage_log.end(), 0);
        int by_ptr = 0;
        for (const int* p = damage_log.data(); p != damage_log.data() + damage_log.size(); ++p) by_ptr += *p;
        std::list<int> as_list(damage_log.begin(), damage_log.end());
        int by_list = std::accumulate(as_list.begin(), as_list.end(), 0);
        std::vector<double> halves = { 0.5, 0.5, 0.5 };
        double wrong = std::accumulate(halves.begin(), halves.end(), 0);
        double right = std::accumulate(halves.begin(), halves.end(), 0.0);
        std::printf("damage total: accumulate %d, pointer loop %d, list %d\n", by_alg, by_ptr, by_list);
        std::printf("accumulate({0.5, 0.5, 0.5}, 0)   = %g\n", wrong);
        std::printf("accumulate({0.5, 0.5, 0.5}, 0.0) = %g\n", right);
        CHECK(by_alg == 54 && by_ptr == 54 && by_list == 54, "54 three ways");
        CHECK(wrong == 0.0 && right == 1.5, "the init type is the accumulator type");
    }

    example("4.18", "Sorting the draw list");
    {
        std::vector<SpriteInfo> draw_list = {
            { "ui_healthbar", 10 }, { "background", 0 }, { "player", 5 }, { "tree", 3 },
        };
        auto by_lambda = draw_list;
        std::sort(by_lambda.begin(), by_lambda.end(),
                  [](const SpriteInfo& a, const SpriteInfo& b) { return a.layer < b.layer; });
        auto by_proj = draw_list;
        std::ranges::sort(by_proj, {}, &SpriteInfo::layer);
        std::printf("std::sort        :");
        for (const auto& s : by_lambda) std::printf(" %s(%d)", s.name.c_str(), s.layer);
        std::printf("\nstd::ranges::sort:");
        for (const auto& s : by_proj) std::printf(" %s(%d)", s.name.c_str(), s.layer);
        std::vector<SpriteInfo> ties = { { "grass", 0 }, { "rock", 3 }, { "tree", 3 }, { "bush", 0 } };
        std::stable_sort(ties.begin(), ties.end(),
                         [](const SpriteInfo& a, const SpriteInfo& b) { return a.layer < b.layer; });
        std::printf("\nstable_sort ties :");
        std::string order;
        for (const auto& s : ties) {
            std::printf(" %s(%d)", s.name.c_str(), s.layer);
            order += s.name + " ";
        }
        std::printf("\n");
        bool same = true;
        for (std::size_t i = 0; i < by_lambda.size(); i++) same = same && by_lambda[i].name == by_proj[i].name;
        CHECK(by_lambda[0].name == "background" && by_lambda[3].name == "ui_healthbar", "sorted by layer");
        CHECK(same, "projection gives the same order");
        CHECK(order == "grass bush rock tree ", "stable_sort keeps input order of ties");
        CHECK(std::is_sorted(by_lambda.begin(), by_lambda.end(),
                             [](const SpriteInfo& a, const SpriteInfo& b) { return a.layer < b.layer; }),
              "is_sorted");
    }

    example("4.19", "find_if, remove and erase_if");
    {
        std::vector<SpriteInfo> sorted = {
            { "background", 0 }, { "tree", 3 }, { "player", 5 }, { "ui_healthbar", 10 },
        };
        auto it = std::find_if(sorted.begin(), sorted.end(), [](const SpriteInfo& s) { return s.layer > 4; });
        auto none = std::find_if(sorted.begin(), sorted.end(), [](const SpriteInfo& s) { return s.layer > 99; });
        std::printf("first sprite above layer 4: %s (index %td)\n", it->name.c_str(), it - sorted.begin());
        std::printf("first sprite above layer 99: %s\n", none == sorted.end() ? "end()" : none->name.c_str());
        std::vector<int> hp = { 30, 0, 12, 0, 0, 7 };
        auto new_end = std::remove(hp.begin(), hp.end(), 0);
        std::printf("after std::remove: size %zu, kept %td: %d %d %d\n", hp.size(), new_end - hp.begin(), hp[0],
                    hp[1], hp[2]);
        CHECK(hp.size() == 6 && new_end - hp.begin() == 3, "remove does not shrink");
        CHECK(hp[0] == 30 && hp[1] == 12 && hp[2] == 7, "kept elements in order");
        std::vector<int> hp2 = { 30, 0, 12, 0, 0, 7 };
        auto erased = std::erase_if(hp2, [](int h) { return h <= 0; });
        std::printf("std::erase_if: erased %zu, size %zu: %d %d %d\n", erased, hp2.size(), hp2[0], hp2[1], hp2[2]);
        CHECK(it->name == "player" && it - sorted.begin() == 2 && none == sorted.end(), "find_if");
        CHECK(erased == 3 && hp2.size() == 3 && hp2[0] == 30 && hp2[1] == 12 && hp2[2] == 7, "erase_if");
    }

    example("4.20", "A lambda is an object");
    {
        int hp = 100;
        float dt = 0.5f;
        auto empty = [] { return 1; };
        auto by_val = [hp, dt](float s) { return static_cast<float>(hp) - s * dt; };
        auto by_ref = [&hp] { return hp; };
        DamageOverTime by_hand{ hp, dt };
        std::printf("sizeof: [] %zu, [hp, dt] %zu, [&hp] %zu, struct DamageOverTime %zu\n", sizeof(empty),
                    sizeof(by_val), sizeof(by_ref), sizeof(by_hand));
        std::printf("by_val(10) = %g, by_hand(10) = %g\n", static_cast<double>(by_val(10)),
                    static_cast<double>(by_hand(10)));
        hp = 40;
        std::printf("after hp = 40: by_val(0) = %g, by_ref() = %d\n", static_cast<double>(by_val(0)), by_ref());
        int (*fp)() = empty;
        CHECK(sizeof(empty) == 1 && std::is_empty_v<decltype(empty)>, "captureless closure is empty");
        CHECK(sizeof(by_val) == 8 && sizeof(by_hand) == 8, "int + float");
        CHECK(sizeof(by_ref) == sizeof(int*), "GCC stores a reference capture as a pointer");
        CHECK(by_val(10) == 95.0f && by_hand(10) == 95.0f, "100 - 10 * 0.5");
        CHECK(by_val(0) == 100.0f && by_ref() == 40, "copy vs reference");
        CHECK(fp() == 1, "captureless lambda converts to a function pointer");
    }

    example("4.21", "Templates against std::function");
    {
        auto add3 = [](int x) { return x + 3; };
        auto add3_again = [](int x) { return x + 3; };
        int a = apply_twice(add3, 1);
        int b = apply_twice_erased(add3, 1);
        bool same_type = std::is_same_v<decltype(add3), decltype(add3_again)>;
        int c1 = 1, c2 = 2, c3 = 3, c4 = 4;
        long l1 = 5;
        long before = g_news;
        {
            std::function<int(int)> f16 = [c1, c2, c3, c4](int x) { return x + c1 + c2 + c3 + c4; };
            (void)f16(0);
        }
        long allocs16 = g_news - before;
        before = g_news;
        {
            std::function<int(int)> f24 = [c1, c2, c3, c4, l1](int x) {
                return x + c1 + c2 + c3 + c4 + static_cast<int>(l1);
            };
            (void)f24(0);
        }
        long allocs24 = g_news - before;
        std::printf("apply_twice(add3, 1) = %d, through std::function = %d\n", a, b);
        std::printf("two identical lambdas have the same type: %s\n", same_type ? "yes" : "no");
        std::printf("sizeof(std::function<int(int)>) = %zu\n", sizeof(std::function<int(int)>));
        std::printf("std::function heap allocations: 16-byte closure %ld, 24-byte closure %ld\n", allocs16,
                    allocs24);
        CHECK(a == 7 && b == 7, "1 + 3 + 3");
        CHECK(!same_type, "every lambda expression has its own closure type");
        CHECK(sizeof(std::function<int(int)>) == 32, "libstdc++: 16-byte buffer + two pointers");
        CHECK(allocs16 == 0 && allocs24 == 1, "small-buffer limit of 16 bytes");
    }

    /* ====================================================================
     * 4.4 Concepts
     * ==================================================================== */
    example("4.22", "Constraints stated in the signature");
    {
        using UP = std::unique_ptr<int>;
        std::printf("Clampable<int> = %d, Clampable<std::string> = %d, Clampable<Vec2> = %d\n", Clampable<int>,
                    Clampable<std::string>, Clampable<Vec2>);
        std::printf("is_constructible_v<CheckedGrid<unique_ptr<int>>, int, int> = %s\n",
                    std::is_constructible_v<CheckedGrid<UP>, int, int> ? "true" : "false");
        std::printf("StrictGrid<int> valid: %d, StrictGrid<unique_ptr<int>> valid: %d\n", StrictGridOk<int>,
                    StrictGridOk<UP>);
        CheckedGrid<int> cg(4, 2);
        CHECK(Clampable<int> && Clampable<std::string> && !Clampable<Vec2>, "totally_ordered");
        CHECK((!std::is_constructible_v<CheckedGrid<UP>, int, int>), "constrained constructor");
        CHECK((std::is_constructible_v<CheckedGrid<int>, int, int> && cg.width() == 4), "int still works");
        CHECK(StrictGridOk<int> && !StrictGridOk<UP>, "class-level requires");
        CHECK(clamp_c(std::string("zombie"), std::string("goblin"), std::string("orc")) == "orc", "string clamp");
    }

    example("4.23", "The VectorSpace concept and lerp");
    {
        Vec2 m = book::lerp(Vec2{ 0, 0 }, Vec2{ 10, 20 }, 0.25);
        constexpr double folded = book::lerp(0.0, 10.0, 0.25);
        std::cout << "lerp<Vec2>((0,0), (10,20), 0.25) = " << m << "\n";
        std::printf("lerp<double>(0, 10, 0.25) = %g, computed by the compiler\n", folded);
        std::printf("VectorSpace: double %d, Vec2 %d, std::string %d, int %d\n", VectorSpace<double>,
                    VectorSpace<Vec2>, VectorSpace<std::string>, VectorSpace<int>);
        CHECK(m.x == 2.5f && m.y == 5.0f, "(2.5, 5)");
        CHECK(folded == 2.5, "constexpr lerp");
        CHECK(VectorSpace<double> && VectorSpace<Vec2> && !VectorSpace<std::string> && !VectorSpace<int>,
              "satisfaction");
    }

    example("4.24", "Structural satisfaction");
    {
        Color mid = book::lerp(Color{ 1, 0, 0 }, Color{ 0, 0, 1 }, 0.5);
        std::printf("VectorSpace<Color> = %d, InnerProductSpace<Color> = %d, VectorSpace<complex<double>> = %d\n",
                    VectorSpace<Color>, InnerProductSpace<Color>, VectorSpace<std::complex<double>>);
        std::printf("lerp(red, blue, 0.5) = (%g, %g, %g)\n", mid.r, mid.g, mid.b);
        std::printf("DeclaredVectorSpace: Color %d, Vec2 %d\n", DeclaredVectorSpace<Color>,
                    DeclaredVectorSpace<Vec2>);
        CHECK(VectorSpace<Color> && !InnerProductSpace<Color> && VectorSpace<std::complex<double>>, "structural");
        CHECK(mid.r == 0.5 && mid.g == 0.0 && mid.b == 0.5, "purple");
        CHECK(DeclaredVectorSpace<Color> && !DeclaredVectorSpace<Vec2>, "opt-in");
    }

    example("4.25", "Subsumption picks the more constrained overload");
    {
        std::printf("norm_kind(Vec2{}) -> %s\n", tag_name(norm_kind(Vec2{})));
        std::printf("norm_kind(1.0)    -> %s\n", tag_name(norm_kind(1.0)));
        std::printf("norm_kind(Color{}) -> %s\n", tag_name(norm_kind(Color{})));
        CHECK((std::is_same_v<decltype(norm_kind(Vec2{})), EuclidTag>), "Vec2");
        CHECK((std::is_same_v<decltype(norm_kind(1.0)), GenericTag>), "double");
        CHECK((std::is_same_v<decltype(norm_kind(Color{})), GenericTag>), "Color");
    }

    example("4.26", "A re-typed constraint is a different constraint");
    {
        std::printf("InnerProductSpaceCopy<Vec2> = %d\n", InnerProductSpaceCopy<Vec2>);
        std::printf("norm_kind2(Vec2{}) well-formed: %d (ambiguous)\n", NormKind2Callable<Vec2>);
        std::printf("norm_kind2(1.0)    well-formed: %d (only one candidate viable)\n", NormKind2Callable<double>);
        CHECK(InnerProductSpaceCopy<Vec2>, "both constraints satisfied");
        CHECK(!NormKind2Callable<Vec2> && NormKind2Callable<double>, "ambiguity without subsumption");
    }

    example("4.27", "enable_if, if constexpr and concepts");
    {
        std::printf("norm_kind17(Vec2{}) -> %s\n", norm_kind17(Vec2{}));
        std::printf("norm_kind17(1.0)    -> %s\n", norm_kind17(1.0));
        double lv = book::length(Vec2{ 3, 4 });
        double ld = book::length(-2.5);
        std::printf("length(Vec2{3, 4}) = %g, length(-2.5) = %g\n", lv, ld);
        CHECK(std::strcmp(norm_kind17(Vec2{}), "Euclidean (enable_if)") == 0, "enable_if Vec2");
        CHECK(std::strcmp(norm_kind17(1.0), "generic (enable_if)") == 0, "enable_if double");
        CHECK(lv == 5.0 && ld == 2.5, "3-4-5 and |x|");
    }

    /* ====================================================================
     * Exercise answers (checked, not quoted in the chapter)
     * ==================================================================== */
    std::printf("\n--- Exercise answers\n");
    {
        int i = 5;
        int r = CLAMP(i++, 0, 10);
        std::printf("4.1: CLAMP(i++, 0, 10) with i = 5 -> %d, i = %d\n", r, i);
        CHECK(r == 7 && i == 8, "Ex 4.1");

        /* 4.3: the course instantiates my_clamp<int>, my_clamp<float>; Grid<char>, Grid<int>. */
        std::printf("4.3: instantiations in main.cpp: my_clamp 2, Grid 2\n");

        std::printf("4.5: by_ref(\"goblin\") -> %s, by_value(\"goblin\") -> %s\n", by_ref("goblin"),
                    by_value("goblin"));
        CHECK(std::strcmp(by_ref("goblin"), "const char[7]") == 0, "Ex 4.5 reference keeps array");

        Grid<char> g(6, 3, '.');
        std::ptrdiff_t idx = &g.at(4, 2) - &g.at(0, 0);
        int k = 13, kx = k % 6, ky = k / 6;
        std::printf("4.9: index of (4,2) = %td; index 13 -> (%d,%d)\n", idx, kx, ky);
        CHECK(idx == 16 && kx == 1 && ky == 2, "Ex 4.9");

        std::printf("4.10: floats per 64-byte cache line = %zu\n", 64 / sizeof(float));
        CHECK(64 / sizeof(float) == 16, "Ex 4.10");

        Grid<bool> flags(8, 8, false);
        std::printf("4.12: Grid<bool>(8, 8) constructs: %dx%d\n", flags.width(), flags.height());
        CHECK(flags.width() == 8 && flags.in_bounds(7, 7), "Ex 4.12 constructor is fine");

        std::printf("4.13: sizeof(FixedGrid<int,10,6>) = %zu\n", sizeof(FixedGrid<int, 10, 6>));
        CHECK(sizeof(FixedGrid<int, 10, 6>) == 240 && sizeof(Grid<int>) == 32, "Ex 4.13");

        std::vector<int> v;
        int reallocs = 0;
        std::size_t cap = 0;
        for (int n = 0; n < 100; n++) {
            v.push_back(n);
            if (v.capacity() != cap) {
                cap = v.capacity();
                reallocs++;
            }
        }
        std::printf("4.14: 100 push_backs -> %d allocations (%d reallocations), capacity %zu\n", reallocs, reallocs - 1, cap);
        CHECK(reallocs == 8 && cap == 128, "Ex 4.14");

        std::vector<float> hits = { 2.5f, 2.5f, 2.5f, 2.5f };
        float f0 = std::accumulate(hits.begin(), hits.end(), 0);
        float f1 = std::accumulate(hits.begin(), hits.end(), 0.0f);
        std::printf("4.18: accumulate 4 x 2.5f: init 0 -> %g, init 0.0f -> %g\n", static_cast<double>(f0),
                    static_cast<double>(f1));
        CHECK(f0 == 8.0f && f1 == 10.0f, "Ex 4.18");

        std::vector<SpriteInfo> dl = {
            { "ui_healthbar", 10 }, { "background", 0 }, { "player", 5 }, { "tree", 3 },
        };
        auto above4 = std::count_if(dl.begin(), dl.end(), [](const SpriteInfo& s) { return s.layer > 4; });
        std::printf("4.19: sprites above layer 4: %td\n", above4);
        CHECK(above4 == 2, "Ex 4.19");

        double dd = 1.0;
        char ch = 'x';
        auto cl = [dd, ch] { return dd + ch; };
        std::printf("4.20: sizeof([double, char]) = %zu\n", sizeof(cl));
        CHECK(sizeof(cl) == 16 && cl() == 1.0 + 'x', "Ex 4.20");

        Quat q1{ 1, 0, 0, 0 }, qi{ 0, 1, 0, 0 };
        Quat mid = book::lerp(q1, qi, 0.5);
        std::printf("4.22: VectorSpace<Quat> = %d; |lerp(1, i, 0.5)| = %.4f\n", VectorSpace<Quat>, norm(mid));
        CHECK(VectorSpace<Quat> && norm(q1) == 1.0 && norm(qi) == 1.0, "Ex 4.22 unit inputs");
        CHECK_CLOSE(norm(mid), std::sqrt(0.5), 1e-15, "Ex 4.22 norm 1/sqrt 2");

        std::printf("4.23: VectorSpace int %d, float %d, double %d, long double %d\n", VectorSpace<int>,
                    VectorSpace<float>, VectorSpace<double>, VectorSpace<long double>);
        CHECK(!VectorSpace<int> && !VectorSpace<float> && VectorSpace<double> && VectorSpace<long double>,
              "Ex 4.23");

        std::printf("4.6: f(2.5, 0, 1) -> %s; f(5, 0, 1) well-formed: %d\n", ex46::f(2.5, 0, 1),
                    ex46::Callable<int>);
        CHECK(std::strcmp(ex46::f(2.5, 0, 1), "T, int, int") == 0 && !ex46::Callable<int>, "Ex 4.6 ambiguous");

        std::printf("4.24: Clampable<const char*> = %d\n", Clampable<const char*>);
        CHECK(Clampable<const char*>, "Ex 4.24 pointers are totally ordered (by std::less), compile fine");

        bool trivial = std::is_same_v<decltype(norm_kind3(Vec2{})), TrivialTag>;
        std::printf("4.26: norm_kind3(Vec2{}) picks the trivially-copyable overload: %d\n", trivial);
        CHECK(trivial, "Ex 4.26 conjunction subsumes");
    }

    return book_finish(4);
}
