/* ============================================================================
 * ch01.cpp - worked examples for Chapter 1 of the book: From C to C++.
 *
 * Every ```text block in book/01-from-c-to-cpp.md is printed by this
 * program, and every number the chapter states is checked here with
 * CHECK/CHECK_CLOSE or, where the claim is about types, static_assert.
 * The course's own code is reused by including main.cpp (its main renamed).
 *
 * Built by `make book-check CH=1` with -std=c++20 -Wall -Wextra -pedantic
 * -O1 plus AddressSanitizer and UBSan. No undefined behaviour is executed:
 * the chapter shows dangling references and ill-formed code only in
 * excerpts that are not compiled here. No addresses are printed.
 * Platform assumed by the text: x86-64 Linux, GCC 13.3, libstdc++,
 * Itanium C++ ABI, LP64.
 * ========================================================================== */

#define main course_main
#include "../../main.cpp"
#undef main

#include <concepts>
#include <cstdint>
#include <cstdlib>
#include <cxxabi.h>
#include <type_traits>
#include <utility>
#include "book_check.h"

/* ---- 1.1 helpers --------------------------------------------------------- */

struct Empty {};

/* The C way of writing apply_damage: an out-pointer. */
static void apply_damage_c(int* hp, int amount)
{
    *hp -= amount;
}

/* ---- 1.2 helpers --------------------------------------------------------- */

/* A type that reports its own construction and destruction. */
struct Tracked {
    const char* name;
    Tracked(const char* n) : name(n) { std::printf("  construct Tracked(\"%s\")\n", name); }
    ~Tracked() { std::printf("  destroy   Tracked(\"%s\")\n", name); }
    Tracked(const Tracked&) = delete;
    Tracked& operator=(const Tracked&) = delete;
};

static void show(const Tracked& t)
{
    std::printf("  inside show: %s\n", t.name);
}

struct HoldsRef {
    int& r;
};
struct CharThenRef {
    char c;
    int& r;
};

static float dot_by_value(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
static float dot_by_ref(const Vec2& a, const Vec2& b) { return a.x * b.x + a.y * b.y; }

/* ---- 1.3 helpers --------------------------------------------------------- */

struct IntTag {};
struct FloatTag {};
struct StrTag {};
IntTag pick(int);
FloatTag pick(float);
StrTag pick(const std::string&);

template <typename T>
concept Pickable = requires(T t) { pick(t); };

template <typename T>
static const char* picked()
{
    if constexpr (!Pickable<T>) {
        return "ambiguous";
    } else {
        using R = decltype(pick(std::declval<T>()));
        if constexpr (std::is_same_v<R, IntTag>) return "pick(int)";
        else if constexpr (std::is_same_v<R, FloatTag>) return "pick(float)";
        else return "pick(const std::string&)";
    }
}

/* The course's own overload set, tested without calling it. */
template <typename T>
concept Describable = requires(T t) { describe(t); };

/* A second set with a double overload added (Exercise 1.11). */
struct DoubleTag {};
IntTag pick2(int);
FloatTag pick2(float);
DoubleTag pick2(double);
template <typename T>
concept Pickable2 = requires(T t) { pick2(t); };

/* Two parameters, two candidates. */
struct First {};
struct Second {};
First place(int, double);
Second place(double, int);
template <typename A, typename B>
concept Placeable = requires(A a, B b) { place(a, b); };

/* Default arguments are evaluated at each call that omits them. */
static int g_next_id = 0;
static int next_id() { return ++g_next_id; }
static int spawn_with_id(const char* name, int id = next_id())
{
    std::printf("  %s gets id %d\n", name, id);
    return id;
}

/* ---- 1.4 helpers --------------------------------------------------------- */

namespace physics {
constexpr float GRAVITY = 9.81f;
}
namespace moon {
constexpr float GRAVITY = 1.62f;
}

namespace engine {
struct Entity {
    int id;
};
static void describe(const Entity& e)
{
    std::cout << "  entity #" << e.id << "\n";
}
}  // namespace engine

#define SQUARE(x) x * x
#define MAX(a, b) ((a) > (b) ? (a) : (b))
static int square(int x) { return x * x; }
static int max_int(int a, int b) { return a > b ? a : b; }

constexpr float meters_to_pixels(float meters)
{
    return meters * units::PIXELS_PER_METER;
}
static_assert(meters_to_pixels(3.0f) == 96.0f, "evaluated by the compiler");

constexpr int tiles_for(int width_px, int tile_px)
{
    return (width_px + tile_px - 1) / tile_px;  /* round up */
}

/* Counts the copies a loop makes. */
struct Item {
    static int copies;
    std::string name;
    Item(const char* n) : name(n) {}
    Item(const Item& o) : name(o.name) { ++copies; }
};
int Item::copies = 0;

/* The demangled form of a mangled name, or the status code on failure. */
static std::string demangle(const char* mangled, int* status_out)
{
    int status = 0;
    char* out = abi::__cxa_demangle(mangled, nullptr, nullptr, &status);
    std::string result = (status == 0 && out) ? out : "";
    std::free(out);
    *status_out = status;
    return result;
}

int main()
{
    /* ===================================================================== */
    example("1.1", "C++ rejects implicit conversions C allows");
    {
        constexpr bool void_to_int = std::is_convertible_v<void*, int*>;
        constexpr bool int_to_void = std::is_convertible_v<int*, void*>;
        constexpr bool lit_is_const = std::is_same_v<decltype("orc"), const char(&)[4]>;
        int* hp = static_cast<int*>(std::malloc(4 * sizeof *hp));
        std::printf("void* -> int* implicitly: %s\n", void_to_int ? "yes" : "no");
        std::printf("int* -> void* implicitly: %s\n", int_to_void ? "yes" : "no");
        std::printf("type of \"orc\": const char[%zu]\n", std::extent_v<std::remove_reference_t<decltype("orc")>>);
        std::printf("static_cast<int*>(malloc(...)) compiles: %s\n", hp ? "yes" : "no");
        std::free(hp);
        CHECK(!void_to_int, "void* does not convert implicitly to int* [conv.ptr]");
        CHECK(int_to_void, "int* converts implicitly to void*");
        CHECK(lit_is_const, "a string literal is an lvalue of type const char[4]");
        CHECK(std::extent_v<std::remove_reference_t<decltype("orc")>> == 4, "three characters plus NUL");
    }

    example("1.2", "Valid in both, different meaning");
    {
        std::printf("sizeof('a') = %zu   (C: sizeof(int) = %zu)\n", sizeof('a'), sizeof(int));
        std::printf("sizeof(true) = %zu  (C11: true is the int 1)\n", sizeof(true));
        std::printf("sizeof(struct Empty) = %zu\n", sizeof(Empty));
        CHECK(sizeof('a') == 1, "a character literal has type char in C++ [lex.ccon]");
        CHECK(sizeof(int) == 4, "C gives 'a' type int, 4 bytes on LP64");
        CHECK(sizeof(true) == 1, "bool is 1 byte with GCC");
        CHECK(sizeof(Empty) == 1, "a complete object has nonzero size");
        static_assert(std::is_same_v<decltype('a'), char>);
        static_assert(std::is_same_v<decltype(true), bool>);
    }

    /* ===================================================================== */
    example("1.3", "The course's Chapter 1 demo");
    std::fflush(stdout);
    demo_cpp_basics();
    std::cout.flush();

    example("1.4", "Which language the compiler is speaking");
    {
        std::printf("__cplusplus = %ldL (C++20)\n", static_cast<long>(__cplusplus));
        std::printf("sizeof(int) = %zu, sizeof(long) = %zu, sizeof(void*) = %zu (LP64)\n",
                    sizeof(int), sizeof(long), sizeof(void*));
        CHECK(__cplusplus == 202002L, "-std=c++20 sets __cplusplus to 202002L");
        CHECK(sizeof(long) == 8 && sizeof(void*) == 8, "LP64");
    }

    /* ===================================================================== */
    example("1.5", "apply_damage by reference and by pointer");
    {
        int hp = 100;
        apply_damage(hp, 35);
        int hp_c = 100;
        apply_damage_c(&hp_c, 35);
        std::printf("C++ apply_damage(hp, 35):   hp = %d\n", hp);
        std::printf("C   apply_damage_c(&hp, 35): hp = %d\n", hp_c);
        CHECK(hp == 65 && hp_c == 65, "both forms subtract 35 from 100");
    }

    example("1.6", "Assigning through a reference");
    {
        int a = 1, b = 2;
        int& r = a;
        r = b;      /* copies b's value into a; r still names a */
        b = 7;
        bool same = (&r == &a);
        std::printf("after r = b; b = 7:  a = %d, b = %d, r = %d\n", a, b, r);
        std::printf("&r == &a: %s\n", same ? "true" : "false");
        CHECK(a == 2 && b == 7 && r == 2, "r = b assigned to a; r was not reseated");
        CHECK(same, "taking the address of a reference gives the referent's address");
    }

    example("1.7", "A const reference to a temporary");
    {
        const int& five = 2 + 3;
        std::printf("const int& five = 2 + 3;  five = %d\n", five);
        CHECK(five == 5, "lifetime extension [class.temporary]");
        std::printf("show(\"goblin\"):\n");
        show("goblin");
        std::printf("  back in main\n");
        static_assert(!std::is_constructible_v<int&, int>, "int& cannot bind to a prvalue int");
        static_assert(std::is_constructible_v<const int&, int>, "const int& can");
    }

    /* ===================================================================== */
    example("1.8", "A reference member is a pointer underneath");
    {
        std::printf("sizeof(HoldsRef) = %zu, sizeof(int*) = %zu\n", sizeof(HoldsRef), sizeof(int*));
        std::printf("alignof(HoldsRef) = %zu, sizeof(CharThenRef) = %zu\n",
                    alignof(HoldsRef), sizeof(CharThenRef));
        CHECK(sizeof(HoldsRef) == sizeof(int*), "a reference member occupies a pointer");
        CHECK(sizeof(HoldsRef) == 8 && alignof(HoldsRef) == 8, "8 bytes, 8-aligned");
        CHECK(sizeof(CharThenRef) == 16, "char + 7 padding + 8");
        static_assert(sizeof(int&) == sizeof(int), "sizeof a reference type is sizeof the referent");
        std::printf("but sizeof(int&) = %zu = sizeof(int)\n", sizeof(int&));
        CHECK(sizeof(int&) == 4, "[expr.sizeof]: sizeof(T&) is sizeof(T)");
    }

    example("1.9", "Vec2 and std::string at a call");
    {
        Vec2 a{ 3.0f, 4.0f };
        Vec2 b{ 0.5f, 2.0f };
        float v = dot_by_value(a, b);
        float r = dot_by_ref(a, b);
        std::printf("Vec2:        sizeof %zu, alignof %zu, trivially copyable %s\n", sizeof(Vec2),
                    alignof(Vec2), std::is_trivially_copyable_v<Vec2> ? "yes" : "no");
        std::printf("std::string: sizeof %zu, trivially copyable %s\n", sizeof(std::string),
                    std::is_trivially_copyable_v<std::string> ? "yes" : "no");
        std::printf("dot by value = %g, dot by const& = %g\n", v, r);
        CHECK(sizeof(Vec2) == 8 && alignof(Vec2) == 4, "two floats");
        CHECK(std::is_trivially_copyable_v<Vec2>, "Vec2 is trivially copyable");
        CHECK(sizeof(std::string) == 32, "libstdc++ std::string is 32 bytes");
        CHECK(!std::is_trivially_copyable_v<std::string>, "std::string has a user-provided copy");
        CHECK(v == 9.5f && r == 9.5f, "3*0.5 + 4*2 = 9.5 both ways");
    }

    example("1.10", "push_back can move every element");
    {
        std::vector<int> hp;
        hp.reserve(4);
        for (int i = 0; i < 4; ++i) hp.push_back(100);
        std::size_t before = hp.capacity();
        hp.push_back(100);
        std::size_t after = hp.capacity();
        std::printf("capacity before the 5th push_back: %zu, after: %zu\n", before, after);
        std::printf("a reference taken before is dangling; index 0 still reads %d\n", hp[0]);
        CHECK(before == 4 && after == 8, "libstdc++ doubles the capacity");
        CHECK(after != before, "a capacity change means a reallocation");
    }

    /* ===================================================================== */
    example("1.11", "Three functions named describe");
    std::fflush(stdout);
    describe(42);
    describe(3.5f);
    describe(std::string("goblin"));
    std::cout.flush();

    example("1.12", "Mangled names, demangled");
    {
        struct Case {
            const char* mangled;
            const char* expect;
        };
        const Case cases[] = {
            { "_ZL8describei", "describe(int)" },
            { "_ZL8describef", "describe(float)" },
            { "_ZL12apply_damageRii", "apply_damage(int&, int)" },
            { "_Z11course_mainiPPc", "course_main(int, char**)" },
        };
        for (const Case& c : cases) {
            int status = 0;
            std::string d = demangle(c.mangled, &status);
            std::printf("%-24s -> %s\n", c.mangled, d.c_str());
            CHECK(status == 0 && d == c.expect, "demangle %s", c.mangled);
        }
        int status = 0;
        std::string d = demangle(
            "_ZL8describeRKNSt7__cxx1112basic_stringIcSt11char_traitsIcESaIcEEE", &status);
        std::printf("_ZL8describeRKNSt7__cxx11...EE -> %s\n", d.c_str());
        CHECK(status == 0 &&
                  d == "describe(std::__cxx11::basic_string<char, std::char_traits<char>, "
                       "std::allocator<char> > const&)",
              "the string overload");
        std::string c_name = demangle("apply_damage_c", &status);
        std::printf("apply_damage_c           -> not a C++ mangled name (status %d)\n", status);
        CHECK(status == -2 && c_name.empty(), "an unmangled C name fails with status -2");
    }

    /* ===================================================================== */
    example("1.13", "Ranking conversion sequences");
    {
        std::printf("pick('a')      -> %s   char -> int is a promotion\n", picked<char>());
        std::printf("pick(short{1}) -> %s   short -> int is a promotion\n", picked<short>());
        std::printf("pick(true)     -> %s   bool -> int is a promotion\n", picked<bool>());
        std::printf("pick(2.5f)     -> %s exact match\n", picked<float>());
        std::printf("pick(\"goblin\") -> %s user-defined conversion\n", picked<const char*>());
        std::printf("pick(2.5)      -> %s    double -> int and double -> float tie\n",
                    picked<double>());
        static_assert(std::is_same_v<decltype(pick('a')), IntTag>, "promotion beats conversion");
        static_assert(std::is_same_v<decltype(pick(short{ 1 })), IntTag>);
        static_assert(std::is_same_v<decltype(pick(true)), IntTag>);
        static_assert(std::is_same_v<decltype(pick(2.5f)), FloatTag>);
        static_assert(std::is_same_v<decltype(pick("goblin")), StrTag>, "user-defined conversion");
        static_assert(!Pickable<double>, "double->int and double->float tie: ambiguous");
        CHECK(std::string(picked<char>()) == "pick(int)", "char promotes");
        CHECK(std::string(picked<short>()) == "pick(int)", "short promotes");
        CHECK(std::string(picked<bool>()) == "pick(int)", "bool promotes");
        CHECK(std::string(picked<float>()) == "pick(float)", "float is exact");
        CHECK(std::string(picked<const char*>()) == "pick(const std::string&)", "only viable");
        CHECK(std::string(picked<double>()) == "ambiguous", "double ties");
    }

    example("1.14", "Which describe calls compile");
    {
        struct Row {
            const char* arg;
            bool ok;
            bool expect;
        };
        const Row rows[] = {
            { "int", Describable<int>, true },
            { "float", Describable<float>, true },
            { "char", Describable<char>, true },
            { "bool", Describable<bool>, true },
            { "const char*", Describable<const char*>, true },
            { "double", Describable<double>, false },
            { "long", Describable<long>, false },
            { "unsigned", Describable<unsigned>, false },
        };
        for (const Row& row : rows) {
            std::string call = "describe(" + std::string(row.arg) + ")";
            std::printf("%-22s %s\n", call.c_str(), row.ok ? "compiles" : "ambiguous");
            CHECK(row.ok == row.expect, "Describable<%s>", row.arg);
        }
    }

    example("1.15", "Two arguments, two candidates");
    {
        std::printf("place(1, 1.0)   -> %s\n",
                    std::is_same_v<decltype(place(1, 1.0)), First> ? "place(int, double)" : "?");
        std::printf("place(1.0, 1)   -> %s\n",
                    std::is_same_v<decltype(place(1.0, 1)), Second> ? "place(double, int)" : "?");
        std::printf("place(1, 1)     -> %s\n", Placeable<int, int> ? "compiles" : "ambiguous");
        std::printf("place(1.0, 1.0) -> %s\n", Placeable<double, double> ? "compiles" : "ambiguous");
        static_assert(std::is_same_v<decltype(place(1, 1.0)), First>);
        static_assert(std::is_same_v<decltype(place(1.0, 1)), Second>);
        CHECK(!(Placeable<int, int>), "each candidate wins one argument");
        CHECK(!(Placeable<double, double>), "each candidate wins one argument");
    }

    /* ===================================================================== */
    example("1.16", "spawn_enemy with defaults");
    std::fflush(stdout);
    spawn_enemy("slime");
    spawn_enemy("orc", 250);
    spawn_enemy("dragon", 5000, 20);
    std::cout.flush();

    example("1.17", "A default argument is evaluated at each call");
    {
        int a = spawn_with_id("slime");
        int b = spawn_with_id("bat");
        int c = spawn_with_id("boss", 99);
        int d = spawn_with_id("rat");
        std::printf("next_id() was called %d times\n", g_next_id);
        CHECK(a == 1 && b == 2 && c == 99 && d == 3, "ids 1, 2, 99, 3");
        CHECK(g_next_id == 3, "an explicit argument skips the default");
        void (*fp)(const std::string&, int, int) = spawn_enemy;
        CHECK(fp != nullptr, "the pointer's type has three parameters and no defaults");
    }

    /* ===================================================================== */
    example("1.18", "The same name in three namespaces");
    {
        float px = 3.0f * units::PIXELS_PER_METER;
        std::printf("3 m = %g px; g on Earth %.2f, on the Moon %.2f, units::GRAVITY %.2f\n",
                    px, physics::GRAVITY, moon::GRAVITY, units::GRAVITY);
        CHECK(px == 96.0f, "3 * 32 = 96 exactly");
        CHECK(physics::GRAVITY == units::GRAVITY && moon::GRAVITY != units::GRAVITY,
              "distinct objects, distinct values");
    }

    example("1.19", "Argument-dependent lookup finds engine::describe");
    std::fflush(stdout);
    {
        engine::Entity e{ 7 };
        describe(e);       /* ADL adds engine::describe to the global set */
        describe(7);       /* the global describe(int)                     */
        std::cout.flush();
    }

    /* ===================================================================== */
    example("1.20", "What the type of a constant is");
    {
        static_assert(std::is_same_v<decltype(units::PIXELS_PER_METER), const float>);
        std::printf("decltype(units::PIXELS_PER_METER) is const float: %s; sizeof %zu\n",
                    std::is_same_v<decltype(units::PIXELS_PER_METER), const float> ? "yes" : "no",
                    sizeof(units::PIXELS_PER_METER));
        std::printf("units::GRAVITY / 2 = %g\n", units::GRAVITY / 2);
        CHECK(sizeof(units::PIXELS_PER_METER) == 4, "a float");
        CHECK_CLOSE(units::GRAVITY / 2, 4.905, 1e-6, "float arithmetic");
    }

    example("1.21", "A macro is text, a function is a function");
    {
        int s_macro = SQUARE(1 + 2);   /* 1 + 2 * 1 + 2 */
        int s_func = square(1 + 2);
        int a = 5, b = 5;
        int m_macro = MAX(a, ++b);     /* ++b evaluated twice */
        int b_after_macro = b;
        a = 5;
        b = 5;
        int m_func = max_int(a, ++b);
        std::printf("SQUARE(1 + 2) = %d,  square(1 + 2) = %d\n", s_macro, s_func);
        std::printf("MAX(a, ++b) = %d, b = %d;  max_int(a, ++b) = %d, b = %d\n", m_macro,
                    b_after_macro, m_func, b);
        CHECK(s_macro == 5 && s_func == 9, "1 + 2*1 + 2 = 5");
        CHECK(m_macro == 7 && b_after_macro == 7, "b incremented twice");
        CHECK(m_func == 6 && b == 6, "b incremented once");
    }

    example("1.22", "Constants computed by the compiler");
    {
        constexpr int tiles = tiles_for(800, 32);
        constexpr int tiles_h = tiles_for(600, 32);
        std::array<int, tiles> column_heights{};
        static_assert(tiles == 25 && tiles_h == 19);
        static_assert(meters_to_pixels(0.25f) == 8.0f);
        std::printf("meters_to_pixels(3) = %g (static_assert'ed)\n", meters_to_pixels(3.0f));
        std::printf("800x600 screen in 32-px tiles: %d x %d; std::array size %zu\n", tiles,
                    tiles_h, column_heights.size());
        CHECK(tiles == 25 && tiles_h == 19 && column_heights.size() == 25, "ceil(800/32), ceil(600/32)");
        float runtime_m = static_cast<float>(std::atoi("3"));
        CHECK(meters_to_pixels(runtime_m) == 96.0f, "the same function at run time");
    }

    /* ===================================================================== */
    example("1.23", "What auto deduces");
    {
        std::vector<std::string> loot = { "sword", "potion", "gem" };
        auto total = loot.size();
        const int hp = 100;
        const int& cref = hp;
        auto a = cref;     /* int: reference and top-level const dropped */
        auto& b = cref;    /* const int& */
        auto c = 3.5f;     /* float */
        auto d = { 1, 2 }; /* std::initializer_list<int> */
        static_assert(std::is_same_v<decltype(total), std::size_t>);
        static_assert(std::is_same_v<decltype(a), int>);
        static_assert(std::is_same_v<decltype(b), const int&>);
        static_assert(std::is_same_v<decltype(c), float>);
        static_assert(std::is_same_v<decltype(d), std::initializer_list<int>>);
        a = 1;
        std::printf("auto total = loot.size();  -> std::size_t, value %zu\n", total);
        std::printf("auto a = cref;  -> int (a = 1 compiles); auto& b = cref; -> const int&\n");
        std::printf("auto d = {1, 2}; -> std::initializer_list<int> of size %zu\n", d.size());
        CHECK(total == 3 && a == 1 && b == 100 && c == 3.5f && d.size() == 2, "deduced values");
    }

    example("1.24", "Copies made by a range-for");
    {
        std::vector<Item> loot = { "sword", "potion", "gem" };
        Item::copies = 0;
        std::size_t chars = 0;
        for (auto item : loot) chars += item.name.size();
        int by_value = Item::copies;
        Item::copies = 0;
        for (const auto& item : loot) chars += item.name.size();
        int by_ref = Item::copies;
        std::printf("for (auto item : loot):        %d copies\n", by_value);
        std::printf("for (const auto& item : loot): %d copies\n", by_ref);
        std::printf("characters counted (twice): %zu\n", chars);
        CHECK(by_value == 3 && by_ref == 0, "one copy per element by value, none by reference");
        CHECK(chars == 2 * (5 + 6 + 3), "sword potion gem");
    }

    example("1.25", "std::string and std::vector manage their own memory");
    {
        std::string name = "goblin";
        name += " king";
        std::string empty;
        std::string fifteen = "fifteen chars!!";
        auto inside = [](const std::string& s) {
            auto lo = reinterpret_cast<std::uintptr_t>(&s);
            auto p = reinterpret_cast<std::uintptr_t>(s.data());
            return p >= lo && p < lo + sizeof s;
        };
        std::string sixteen = fifteen + "!";
        std::printf("name = \"%s\", size %zu\n", name.c_str(), name.size());
        std::printf("empty capacity %zu; \"%s\" (%zu chars) in the object: %s\n",
                    empty.capacity(), fifteen.c_str(), fifteen.size(),
                    inside(fifteen) ? "yes" : "no");
        std::printf("16 chars in the object: %s\n", inside(sixteen) ? "yes" : "no");
        std::vector<int> v;
        std::printf("vector capacity after each push_back:");
        std::vector<std::size_t> caps;
        for (int i = 0; i < 9; ++i) {
            v.push_back(i);
            caps.push_back(v.capacity());
            std::printf(" %zu", v.capacity());
        }
        std::printf("\n");
        CHECK(name == "goblin king" && name.size() == 11, "6 + 5 characters");
        CHECK(empty.capacity() == 15, "libstdc++ small-string buffer holds 15 chars");
        CHECK(fifteen.size() == 15 && inside(fifteen), "15 characters fit in the object");
        CHECK(!inside(sixteen), "16 characters go to the heap");
        const std::size_t expect[] = { 1, 2, 4, 4, 8, 8, 8, 8, 16 };
        for (int i = 0; i < 9; ++i) CHECK(caps[i] == expect[i], "capacity step %d", i);
    }

    /* ===================================================================== */
    std::printf("\n--- Exercise answers\n");
    {
        /* Exercise 1.1: C11 prints 4 2, C++ prints 1 2. */
        std::printf("Ex 1.1: sizeof('a') %zu, sizeof(\"a\") %zu\n", sizeof('a'), sizeof("a"));
        CHECK(sizeof('a') == 1 && sizeof("a") == 2, "char and const char[2]");

        /* Exercise 1.3: __cplusplus under -std=c++17 is 201703L. */
        CHECK(201703L < __cplusplus, "C++20 is newer than C++17");

        /* Exercise 1.5: swap through references. */
        auto swap_ref = [](int& x, int& y) { int t = x; x = y; y = t; };
        int x = 3, y = 8;
        swap_ref(x, y);
        std::printf("Ex 1.5: after swap x = %d, y = %d\n", x, y);
        CHECK(x == 8 && y == 3, "swapped");

        /* Exercise 1.7: struct { char c; int& r; char d; } is 24 bytes. */
        struct CRC {
            char c;
            int& r;
            char d;
        };
        struct CCR {
            char c;
            char d;
            int& r;
        };
        std::printf("Ex 1.7: sizeof {char,int&,char} %zu, {char,char,int&} %zu\n", sizeof(CRC),
                    sizeof(CCR));
        CHECK(sizeof(CRC) == 24 && sizeof(CCR) == 16, "reordering saves 8 bytes");

        /* Exercise 1.9: the symbol of spawn_enemy. */
        int st = 0;
        std::string se = demangle(
            "_ZL11spawn_enemyRKNSt7__cxx1112basic_stringIcSt11char_traitsIcESaIcEEEii", &st);
        std::printf("Ex 1.9: %s\n", se.c_str());
        CHECK(st == 0 &&
                  se == "spawn_enemy(std::__cxx11::basic_string<char, std::char_traits<char>, "
                        "std::allocator<char> > const&, int, int)",
              "spawn_enemy demangles with three parameters");

        /* Exercise 1.11: adding pick2(double). */
        static_assert(std::is_same_v<decltype(pick2(2.5)), DoubleTag>);
        static_assert(std::is_same_v<decltype(pick2(3.5f)), FloatTag>);
        static_assert(std::is_same_v<decltype(pick2('a')), IntTag>);
        static_assert(!Pickable2<long>, "long -> int/float/double all conversions");
        static_assert(!Pickable2<unsigned>);
        CHECK(Pickable2<double> && !Pickable2<long>, "double now exact; long still ambiguous");

        /* Exercise 1.12: pick(nullptr) selects the string overload in C++20. */
        static_assert(std::is_same_v<decltype(pick(nullptr)), StrTag>);
        CHECK((std::is_same_v<decltype(pick(nullptr)), StrTag>), "nullptr -> const char* -> string");

        /* Exercise 1.13: place(1, 2.0f): int exact / float->double promotion vs
         * int->double conversion / float->int conversion: First wins. */
        static_assert(std::is_same_v<decltype(place(1, 2.0f)), First>);
        static_assert(!Placeable<float, float>, "float->int conv vs float->double promo: tie");
        CHECK((std::is_same_v<decltype(place(1, 2.0f)), First>), "place(1, 2.0f)");
        CHECK(!(Placeable<float, float>), "place(2.0f, 2.0f) ambiguous");

        /* Exercise 1.14: a default, then an explicit argument. */
        g_next_id = 0;
        int i1 = spawn_with_id("a");
        int i2 = spawn_with_id("b", next_id() + 10);
        CHECK(i1 == 1 && i2 == 12 && g_next_id == 2, "explicit argument evaluated once");

        /* Exercise 1.18: SQUARE(x + 1) with x = 4 is 4 + 1*4 + 1 = 9. */
        int sx = 4;
        CHECK(SQUARE(sx + 1) == 9 && square(sx + 1) == 25, "9 versus 25");

        /* Exercise 1.19: 1280 x 720 in 32-px tiles is 40 x 23 (22.5 rounded up). */
        static_assert(tiles_for(1280, 32) == 40 && tiles_for(720, 32) == 23);
        CHECK(tiles_for(1280, 32) * tiles_for(720, 32) == 920, "920 tiles");

        /* Exercise 1.20: auto from a const char* literal and a braced int. */
        auto lit = "orc";
        auto one{ 1 };
        static_assert(std::is_same_v<decltype(lit), const char*>);
        static_assert(std::is_same_v<decltype(one), int>);
        CHECK(lit[0] == 'o' && one == 1, "decay and direct-list-init");

        /* Exercise 1.21: capacities 1, 2, 4, ..., 128: 8 allocations, and the
         * reallocations move 1+2+4+8+16+32+64 = 127 elements. */
        std::vector<int> grow;
        int reallocations = 0;
        std::size_t moved = 0;
        for (int i = 0; i < 100; ++i) {
            if (grow.size() == grow.capacity()) {
                ++reallocations;
                moved += grow.size();
            }
            grow.push_back(i);
        }
        std::printf("Ex 1.21: %d allocations, %zu elements moved, final capacity %zu\n",
                    reallocations, moved, grow.capacity());
        CHECK(reallocations == 8 && moved == 127 && grow.capacity() == 128,
              "8 allocations (1..128), 127 element moves");
        std::vector<int> reserved;
        reserved.reserve(100);
        int realloc_reserved = 0;
        for (int i = 0; i < 100; ++i) {
            if (reserved.size() == reserved.capacity()) ++realloc_reserved;
            reserved.push_back(i);
        }
        CHECK(realloc_reserved == 0 && reserved.capacity() == 100, "reserve(100): no reallocation");
    }

    return book_finish(1);
}
