/* ============================================================================
 * ch05.cpp - worked examples for Chapter 5 of the book:
 *            Polymorphism and Virtual Dispatch.
 *
 * Every ```text block in book/05-polymorphism.md is printed by this program,
 * and every number the chapter states is checked here with CHECK/CHECK_CLOSE.
 * The course's own code (Enemy, Goblin, Dragon, IRenderer, draw_scene, ...)
 * is reused by including main.cpp with its main() renamed.
 *
 * Built by `make book-check CH=5` with -std=c++20 -Wall -Wextra -pedantic -O1
 * plus AddressSanitizer and UBSan. No undefined behaviour is executed. The
 * vtable peeks (Examples 5.12, 5.14, 5.16) read the Itanium C++ ABI's vtable
 * words through the object's first word, copied with memcpy: this is
 * ABI-specific, not portable C++, and is done only to show the layout.
 * No addresses or timings are printed, only comparisons of addresses, so the
 * output is deterministic. Platform assumed by the text: x86-64 Linux,
 * GCC 13.3, libstdc++, Itanium C++ ABI.
 * ========================================================================== */

#define main course_main
#include "../../main.cpp"
#undef main

#include <bit>
#include <concepts>
#include <cstdint>
#include <cstring>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <typeinfo>
#include <variant>

#include "book_check.h"

namespace {

/* ---- helpers ------------------------------------------------------------ */

const char* yes(bool b) { return b ? "yes" : "no"; }
const char* tf(bool b) { return b ? "true" : "false"; }

/* Byte distance from the start of `whole` to `part`. */
std::ptrdiff_t byte_offset(const void* whole, const void* part)
{
    return static_cast<const char*>(part) - static_cast<const char*>(whole);
}

/* The vptr of a polymorphic (sub)object: its first word, copied as bytes.
 * Itanium ABI: it points at the first virtual-function slot; the words at
 * [-1] and [-2] are the RTTI pointer and the offset-to-top. */
const void* const* vtable_of(const void* object)
{
    const void* p;
    std::memcpy(&p, object, sizeof p);
    return static_cast<const void* const*>(p);
}

/* Itanium ABI representation of a pointer to member function (§2.3). */
struct PmfRep {
    std::intptr_t ptr;
    std::intptr_t adj;
};
template <class Pmf>
PmfRep pmf_rep(Pmf pmf)
{
    static_assert(sizeof(Pmf) == sizeof(PmfRep));
    PmfRep r;
    std::memcpy(&r, &pmf, sizeof r);
    return r;
}

/* ---- 5.1 helpers -------------------------------------------------------- */

struct Announcer {
    virtual ~Announcer() = default;
    const char* who() const { return "Announcer"; }
    virtual const char* vwho() const { return "Announcer"; }
};
struct Herald : Announcer {
    const char* who() const { return "Herald"; }          /* hides, does not override */
    const char* vwho() const override { return "Herald"; }
};

/* A misspelled "override" that is not one: udpate is a brand-new function. */
class TypoGoblin : public Enemy {
public:
    using Enemy::Enemy;
    void attack() const override {}
    void udpate(float dt) { pos_ += Vec2{ 5.0f, 0.0f } * dt; }
};

/* A test double for the renderer interface: it counts calls. */
class CountingRenderer final : public IRenderer {
public:
    int clears = 0, glyphs = 0, texts = 0, presents = 0;
    mutable int widths = 0, heights = 0;    /* counted by const queries */
    void clear(char) override { ++clears; }
    void draw_glyph(int, int, char) override { ++glyphs; }
    void draw_text(int, int, const std::string&) override { ++texts; }
    void present() override { ++presents; }
    int width() const override { ++widths; return 20; }
    int height() const override { ++heights; return 5; }
    int total() const { return clears + glyphs + texts + presents + widths + heights; }
};

std::string cdtor_log;
struct Base {
    Base() { cdtor_log += std::string("ctor:") + name() + " "; }
    virtual ~Base() { cdtor_log += std::string("dtor:") + name() + " "; }
    virtual const char* name() const { return "Base"; }
};
struct Derived : Base {
    Derived() { cdtor_log += std::string("ctor:") + name() + " "; }
    ~Derived() override { cdtor_log += std::string("dtor:") + name() + " "; }
    const char* name() const override { return "Derived"; }
};
struct MostDerived final : Derived {
    MostDerived() { cdtor_log += std::string("ctor:") + name() + " "; }
    ~MostDerived() override { cdtor_log += std::string("dtor:") + name() + " "; }
    const char* name() const override { return "MostDerived"; }
};

int loot_goblins_alive = 0;
int loot_dropped = 0;
class LootGoblin final : public Enemy {
public:
    explicit LootGoblin(Vec2 pos) : Enemy(pos), loot_(3, 10) { ++loot_goblins_alive; }
    ~LootGoblin() override
    {
        for (int coins : loot_) loot_dropped += coins;
        --loot_goblins_alive;
    }
    void attack() const override {}

private:
    std::vector<int> loot_;     /* owns heap memory: LeakSanitizer would see a leak */
};

struct Pickup {
    virtual ~Pickup() = default;
    virtual const char* kind() const { return "pickup"; }
    int value = 1;
};
struct HealthPack : Pickup {
    int heal = 25;
    const char* kind() const override { return "health pack"; }
};

/* ---- 5.2 / 5.3 helpers: the THEORY.md hierarchy ------------------------- */

struct Shape {
    virtual ~Shape() = default;
    virtual float area() const = 0;
    float scale = 1;
};
struct Circle final : Shape {
    float r = 1;
    float area() const override { return 3.14159265f * r * r * scale; }
};
struct Square final : Shape {
    float s = 1;
    float area() const override { return s * s * scale; }
};
struct Plain {
    float scale = 1;
};

struct Pinger {
    virtual ~Pinger() = default;
    virtual int ping() const = 0;
};
int beacons_alive = 0;
struct Beacon final : Shape, Pinger {
    float r = 1;
    Beacon() { ++beacons_alive; }
    ~Beacon() override { --beacons_alive; }
    float area() const override { return 3.14159265f * r * r * scale; }
    int ping() const override { return static_cast<int>(r * 10); }
};
struct Beacon2 final : Pinger, Shape {      /* the bases in the other order */
    float r = 1;
    float area() const override { return r; }
    int ping() const override { return 0; }
};

class Orc : public Goblin {     /* Exercise 5.1 */
public:
    using Goblin::Goblin;
    void attack() const override { std::cout << "  Orc smashes for 12 damage\n"; }
};

class SprintGoblin : public Goblin {
public:
    using Goblin::Goblin;
    void update(float dt) override { pos_ += Vec2{ 3.0f, 0.0f } * dt; }
};

/* The function of Example 5.20, as in the -O2 listing: a Goblin* call. */
[[gnu::noinline]] void update_goblin(Goblin* g, float dt) { g->update(dt); }

std::size_t type_changes(const std::vector<const Shape*>& v)
{
    std::size_t changes = 0;
    for (std::size_t i = 1; i < v.size(); ++i) {
        if (typeid(*v[i]) != typeid(*v[i - 1])) ++changes;
    }
    return changes;
}

double sum_areas(const std::vector<const Shape*>& v)
{
    double s = 0;
    for (const Shape* p : v) s += p->area();
    return s;
}

/* ---- 5.4 helpers -------------------------------------------------------- */

struct CircleV { float r = 1; };
struct SquareV { float s = 1; };
using ShapeV = std::variant<CircleV, SquareV>;

template <class... F>
struct overloaded : F... {
    using F::operator()...;
};

float area_of(const ShapeV& v)
{
    return std::visit(overloaded{
                          [](const CircleV& c) { return 3.14159265f * c.r * c.r; },
                          [](const SquareV& q) { return q.s * q.s; },
                      },
                      v);
}

template <class T>
concept HasArea = requires(const T& t) {
    { t.area() } -> std::convertible_to<float>;
};

struct CircleS {
    float r = 1;
    float area() const { return 3.14159265f * r * r; }
};
struct SquareS {
    float s = 1;
    float area() const { return s * s; }
};

template <HasArea T>
double total_area(std::span<const T> items)
{
    double t = 0;
    for (const T& x : items) t += x.area();
    return t;
}

template <class D>
struct ShapeBase {
    float area() const { return static_cast<const D&>(*this).area_impl(); }
};
struct CircleC : ShapeBase<CircleC> {
    float r = 1;
    float area_impl() const { return 3.14159265f * r * r; }
};
struct SquareC : ShapeBase<SquareC> {
    float s = 1;
    float area_impl() const { return s * s; }
};
template <class D>
float crtp_area(const ShapeBase<D>& s) { return s.area(); }

template <class D>
struct VirtualShapeBase {
    virtual ~VirtualShapeBase() = default;
    float area() const { return static_cast<const D&>(*this).area_impl(); }
};
struct CircleCV : VirtualShapeBase<CircleCV> {
    float r = 1;
    float area_impl() const { return 3.14159265f * r * r; }
};

/* ---- exercise helpers --------------------------------------------------- */

struct WithVirtual {
    virtual ~WithVirtual() = default;
    char c = 0;
    double d = 0;
};
struct WithoutVirtual {
    char c = 0;
    double d = 0;
};
struct ThreeMethods {
    virtual ~ThreeMethods() = default;
    virtual void f() {}
    virtual void g() {}
    virtual void h() {}
};

} // namespace

int main()
{
    const float pi_f = 3.14159265f;

    /* =================================================================== */
    example("5.1", "A Goblin is an Enemy");
    {
        Goblin goblin({ 0, 0 });
        Enemy* base = &goblin;      /* derived-to-base conversion */
        std::printf("sizeof(Vec2) = %zu, sizeof(Enemy) = %zu, sizeof(Goblin) = %zu, "
                    "sizeof(Dragon) = %zu\n",
                    sizeof(Vec2), sizeof(Enemy), sizeof(Goblin), sizeof(Dragon));
        std::printf("the Enemy subobject of a Goblin starts at byte %td\n",
                    byte_offset(&goblin, base));
        std::printf("is_base_of<Enemy, Goblin>: %s, is_base_of<Goblin, Enemy>: %s\n",
                    tf(std::is_base_of_v<Enemy, Goblin>), tf(std::is_base_of_v<Goblin, Enemy>));
        CHECK(sizeof(Vec2) == 2 * sizeof(float), "Vec2 is two floats");
        CHECK(sizeof(Enemy) == sizeof(void*) + sizeof(Vec2), "Enemy = vptr + Vec2");
        CHECK(sizeof(Goblin) == sizeof(Enemy) && sizeof(Dragon) == sizeof(Enemy),
              "Goblin and Dragon add no data");
        CHECK(byte_offset(&goblin, base) == 0, "single base at offset 0");
        CHECK((std::is_base_of_v<Enemy, Goblin> && !std::is_base_of_v<Goblin, Enemy>), "is_base_of");
    }

    /* =================================================================== */
    example("5.2", "The course's demo_polymorphism");
    {
        demo_polymorphism();
        /* Independent check of the two positions it prints. */
        Goblin g({ 0, 0 });
        Dragon d({ 10, 10 });
        Enemy& eg = g;
        Enemy& ed = d;
        eg.update(1.0f);
        ed.update(1.0f);
        CHECK(g.position().x == 1.0f && g.position().y == 0.0f, "goblin drifts right to (1, 0)");
        CHECK(d.position().x == 10.0f && d.position().y == 8.0f, "dragon flies up to (10, 8)");
    }

    /* =================================================================== */
    example("5.3", "Virtual and non-virtual calls");
    {
        Herald h;
        const Announcer& a = h;
        std::printf("through Announcer&: who() = %s, vwho() = %s\n", a.who(), a.vwho());
        std::printf("through Herald&:    who() = %s, vwho() = %s\n", h.who(), h.vwho());
        CHECK(std::strcmp(a.who(), "Announcer") == 0, "non-virtual: static type");
        CHECK(std::strcmp(a.vwho(), "Herald") == 0, "virtual: dynamic type");
        CHECK(std::strcmp(h.who(), "Herald") == 0 && std::strcmp(h.vwho(), "Herald") == 0, "Herald&");
    }

    /* =================================================================== */
    example("5.4", "A misspelled override");
    {
        TypoGoblin t({ 0, 0 });
        Enemy& e = t;
        e.update(1.0f);
        std::printf("TypoGoblin after e.update(1): (%.1f, %.1f), Enemy::update ran\n",
                    t.position().x, t.position().y);
        t.udpate(1.0f);
        std::printf("after t.udpate(1):            (%.1f, %.1f), a new function, never called through Enemy&\n",
                    t.position().x, t.position().y);
        CHECK(t.position().x == 6.0f && t.position().y == 0.0f, "1 from Enemy::update + 5 from udpate");
    }

    /* =================================================================== */
    example("5.5", "Abstract and final, asked of the compiler");
    {
        std::printf("is_abstract:    Enemy %s, Goblin %s, Dragon %s, IRenderer %s\n",
                    tf(std::is_abstract_v<Enemy>), tf(std::is_abstract_v<Goblin>),
                    tf(std::is_abstract_v<Dragon>), tf(std::is_abstract_v<IRenderer>));
        std::printf("is_polymorphic: Enemy %s, Vec2 %s\n", tf(std::is_polymorphic_v<Enemy>),
                    tf(std::is_polymorphic_v<Vec2>));
        std::printf("is_final:       Goblin %s, Dragon %s, ConsoleRenderer %s\n",
                    tf(std::is_final_v<Goblin>), tf(std::is_final_v<Dragon>),
                    tf(std::is_final_v<ConsoleRenderer>));
        CHECK(std::is_abstract_v<Enemy> && !std::is_abstract_v<Goblin> && !std::is_abstract_v<Dragon>,
              "abstract");
        CHECK(std::is_abstract_v<IRenderer>, "IRenderer abstract");
        CHECK(std::is_polymorphic_v<Enemy> && !std::is_polymorphic_v<Vec2>, "polymorphic");
        CHECK(!std::is_final_v<Goblin> && std::is_final_v<Dragon> && std::is_final_v<ConsoleRenderer>,
              "final");
    }

    /* =================================================================== */
    example("5.6", "A test double for IRenderer");
    CountingRenderer counter;
    {
        draw_scene(counter, 8, '|');
        std::printf("clear %d, draw_glyph %d, draw_text %d, present %d, width %d, height %d\n",
                    counter.clears, counter.glyphs, counter.texts, counter.presents, counter.widths,
                    counter.heights);
        std::printf("virtual calls made by one draw_scene: %d\n", counter.total());
        const int w = 20;
        CHECK(counter.clears == 1 && counter.texts == 1 && counter.presents == 1, "one each");
        CHECK(counter.glyphs == w + 2, "ground row + tree + hero");
        CHECK(counter.widths == w + 1, "loop condition evaluated w + 1 times");
        CHECK(counter.heights == w + 2, "height() in loop body, tree, hero");
        CHECK(counter.total() == 1 + (w + 2) + 1 + 1 + (w + 1) + (w + 2), "total");
    }

    /* =================================================================== */
    example("5.7", "Virtual calls in constructors and destructors");
    {
        cdtor_log.clear();
        { Derived d; }
        std::printf("Derived:     %s\n", cdtor_log.c_str());
        CHECK(cdtor_log == "ctor:Base ctor:Derived dtor:Derived dtor:Base ", "construction order");
    }

    /* =================================================================== */
    example("5.8", "Destroying through a base pointer");
    {
        {
            std::unique_ptr<Enemy> e = std::make_unique<LootGoblin>(Vec2{ 0, 0 });
            std::printf("alive before reset: %d\n", loot_goblins_alive);
            CHECK(loot_goblins_alive == 1, "one alive");
        }
        std::printf("alive after the unique_ptr<Enemy> died: %d, coins dropped: %d\n",
                    loot_goblins_alive, loot_dropped);
        std::printf("has_virtual_destructor<Enemy>: %s\n", tf(std::has_virtual_destructor_v<Enemy>));
        CHECK(loot_goblins_alive == 0 && loot_dropped == 30, "~LootGoblin ran: 3 x 10 coins");
        CHECK(std::has_virtual_destructor_v<Enemy>, "virtual dtor");
    }

    /* =================================================================== */
    example("5.9", "Slicing a HealthPack");
    {
        HealthPack hp;
        Pickup copy = hp;           /* copies only the Pickup part */
        const Pickup& ref = hp;     /* refers to the whole object */
        std::printf("sizeof(Pickup) = %zu, sizeof(HealthPack) = %zu, heal at byte %td\n",
                    sizeof(Pickup), sizeof(HealthPack), byte_offset(&hp, &hp.heal));
        std::printf("ref.kind() = %s, copy.kind() = %s\n", ref.kind(), copy.kind());
        std::vector<Pickup> bag;
        bag.push_back(hp);
        std::printf("std::vector<Pickup> holds a: %s\n", bag[0].kind());
        CHECK(std::strcmp(ref.kind(), "health pack") == 0, "reference keeps dynamic type");
        CHECK(std::strcmp(copy.kind(), "pickup") == 0 && std::strcmp(bag[0].kind(), "pickup") == 0,
              "copy is sliced");
        CHECK(sizeof(Pickup) == 16 && sizeof(HealthPack) == 16 && byte_offset(&hp, &hp.heal) == 12,
              "heal reuses Pickup's tail padding");
    }

    /* =================================================================== */
    example("5.10", "dynamic_cast and typeid");
    {
        Goblin g({ 0, 0 });
        Dragon d({ 10, 10 });
        std::array<Enemy*, 2> enemies = { &g, &d };
        for (Enemy* e : enemies) {
            Dragon* dp = dynamic_cast<Dragon*>(e);
            std::printf("typeid(*e).name() = %-8s dynamic_cast<Dragon*>: %s\n", typeid(*e).name(),
                        dp ? "the dragon" : "nullptr");
        }
        std::printf("typeid(enemies[0]).name() = %s (static type Enemy*)\n", typeid(enemies[0]).name());
        bool threw = false;
        try {
            Dragon& dr = dynamic_cast<Dragon&>(*enemies[0]);
            (void)dr;
        } catch (const std::bad_cast& ex) {
            threw = true;
            std::printf("dynamic_cast<Dragon&>(goblin) throws %s\n", ex.what());
        }
        CHECK(threw, "reference cast throws");
        CHECK(dynamic_cast<Dragon*>(enemies[0]) == nullptr && dynamic_cast<Dragon*>(enemies[1]) == &d,
              "pointer casts");
        CHECK(std::strcmp(typeid(*enemies[0]).name(), "6Goblin") == 0, "mangled Goblin");
        CHECK(std::strcmp(typeid(*enemies[1]).name(), "6Dragon") == 0, "mangled Dragon");
        CHECK(std::strcmp(typeid(enemies[0]).name(), "P5Enemy") == 0, "mangled Enemy*");
    }

    /* =================================================================== */
    example("5.11", "The vptr is the first word");
    Circle c1, c2;
    Square sq;
    {
        std::printf("sizeof(Plain) = %zu, sizeof(Circle) = %zu, alignof(Circle) = %zu\n", sizeof(Plain),
                    sizeof(Circle), alignof(Circle));
        std::printf("offset of scale = %td, offset of r = %td\n", byte_offset(&c1, &c1.scale),
                    byte_offset(&c1, &c1.r));
        CHECK(sizeof(Plain) == sizeof(float), "Plain is one float");
        CHECK(sizeof(Circle) == 16 && alignof(Circle) == alignof(void*), "vptr + scale + r");
        CHECK(byte_offset(&c1, &c1.scale) == static_cast<std::ptrdiff_t>(sizeof(void*)), "after vptr");
        CHECK(byte_offset(&c1, &c1.r) == 12, "r follows scale");
    }

    /* =================================================================== */
    example("5.12", "Reading the vtable");
    {
        const void* const* t1 = vtable_of(&c1);
        const void* const* t2 = vtable_of(&c2);
        const void* const* ts = vtable_of(&sq);
        const auto offset_to_top = reinterpret_cast<std::intptr_t>(t1[-2]);
        std::printf("two Circles share a vptr: %s; the Square's differs: %s\n", yes(t1 == t2), yes(t1 != ts));
        std::printf("vtable[-1] == &typeid(Circle): %s; vtable[-2] (offset-to-top) = %td\n",
                    yes(t1[-1] == &typeid(Circle)), static_cast<std::ptrdiff_t>(offset_to_top));
        std::printf("slot 2 (area) differs between Circle and Square: %s\n", yes(t1[2] != ts[2]));
        std::printf("c1.area() = %.7f, sq.area() = %.1f\n", c1.area(), sq.area());
        CHECK(t1 == t2 && t1 != ts, "one vtable per dynamic type");
        CHECK(t1[-1] == &typeid(Circle) && ts[-1] == &typeid(Square), "RTTI slot");
        CHECK(offset_to_top == 0, "primary vtable offset-to-top 0");
        CHECK(t1[2] != ts[2], "different area()");
        CHECK(c1.area() == pi_f && sq.area() == 1.0f, "areas");
    }

    /* =================================================================== */
    example("5.13", "Pointers to virtual member functions");
    {
        const PmfRep area = pmf_rep(&Shape::area);
        const PmfRep attack = pmf_rep(&Enemy::attack);
        const PmfRep update = pmf_rep(&Enemy::update);
        const PmfRep length = pmf_rep(&Vec2::length);
        std::printf("sizeof(&Enemy::update) = %zu bytes\n", sizeof(&Enemy::update));
        std::printf("&Shape::area   ptr = %td, adj = %td -> slot byte offset %td\n",
                    static_cast<std::ptrdiff_t>(area.ptr), static_cast<std::ptrdiff_t>(area.adj),
                    static_cast<std::ptrdiff_t>(area.ptr - 1));
        std::printf("&Enemy::attack ptr = %td -> slot byte offset %td\n",
                    static_cast<std::ptrdiff_t>(attack.ptr), static_cast<std::ptrdiff_t>(attack.ptr - 1));
        std::printf("&Enemy::update ptr = %td -> slot byte offset %td\n",
                    static_cast<std::ptrdiff_t>(update.ptr), static_cast<std::ptrdiff_t>(update.ptr - 1));
        std::printf("&Vec2::length  low bit = %td (an ordinary function address)\n",
                    static_cast<std::ptrdiff_t>(length.ptr & 1));
        Dragon d({ 10, 10 });
        Enemy& e = d;
        void (Enemy::*step)(float) = &Enemy::update;
        (e.*step)(1.0f);
        std::printf("(e.*step)(1) on a Dragon moved it to (%.1f, %.1f)\n", d.position().x, d.position().y);
        CHECK(sizeof(&Enemy::update) == 2 * sizeof(void*), "pmf is two words");
        CHECK(area.ptr == 1 + 2 * 8 && area.adj == 0, "area: slot 2");
        CHECK(attack.ptr == 1 + 2 * 8 && update.ptr == 1 + 3 * 8, "attack slot 2, update slot 3");
        CHECK((length.ptr & 1) == 0 && length.adj == 0, "non-virtual: even address");
        CHECK(d.position().y == 8.0f, "dispatch through pmf is virtual");
    }

    /* =================================================================== */
    example("5.14", "Two bases, two vptrs");
    {
        Beacon b;
        const Pinger* p = &b;
        const void* const* prim = vtable_of(&b);
        const void* const* sec = vtable_of(p);
        const auto top_prim = reinterpret_cast<std::intptr_t>(prim[-2]);
        const auto top_sec = reinterpret_cast<std::intptr_t>(sec[-2]);
        std::printf("sizeof(Beacon) = %zu; Shape at %td, scale at %td, Pinger at %td, r at %td\n",
                    sizeof(Beacon), byte_offset(&b, static_cast<const Shape*>(&b)),
                    byte_offset(&b, &b.scale), byte_offset(&b, p), byte_offset(&b, &b.r));
        std::printf("primary vtable offset-to-top = %td, secondary = %td\n",
                    static_cast<std::ptrdiff_t>(top_prim), static_cast<std::ptrdiff_t>(top_sec));
        std::printf("both RTTI slots point at typeid(Beacon): %s\n",
                    yes(prim[-1] == &typeid(Beacon) && sec[-1] == &typeid(Beacon)));
        CHECK(sizeof(Beacon) == 32, "two vptrs");
        CHECK(byte_offset(&b, p) == 16 && byte_offset(&b, &b.r) == 24 && byte_offset(&b, &b.scale) == 8,
              "layout");
        CHECK(top_prim == 0 && top_sec == -16, "offset-to-top");
        CHECK(prim[-1] == &typeid(Beacon) && sec[-1] == &typeid(Beacon), "RTTI");
    }

    /* =================================================================== */
    example("5.15", "Thunks find the whole object");
    {
        {
            std::unique_ptr<Pinger> owner = std::make_unique<Beacon>();
            Pinger* p = owner.get();
            void* whole = dynamic_cast<void*>(p);
            Beacon* bp = static_cast<Beacon*>(p);
            std::printf("p->ping() = %d\n", p->ping());
            std::printf("dynamic_cast<void*>(p) is %td bytes before p; static_cast<Beacon*>(p) agrees: %s\n",
                        byte_offset(whole, p), yes(static_cast<void*>(bp) == whole));
            std::printf("beacons alive before the unique_ptr<Pinger> dies: %d\n", beacons_alive);
            CHECK(p->ping() == 10, "ping through the thunk");
            CHECK(byte_offset(whole, p) == 16 && static_cast<void*>(bp) == whole, "adjustment");
            CHECK(beacons_alive == 1, "one beacon");
        }
        std::printf("beacons alive after: %d\n", beacons_alive);
        CHECK(beacons_alive == 0, "deleting destructor reached via the thunk");
    }

    /* =================================================================== */
    example("5.16", "Which function sits in slot 3");
    {
        Goblin g({ 0, 0 });
        TypoGoblin t({ 0, 0 });
        Dragon d({ 0, 0 });
        const void* const* vg = vtable_of(&g);
        const void* const* vt = vtable_of(&t);
        const void* const* vd = vtable_of(&d);
        std::printf("slot 3 (update): Goblin == TypoGoblin: %s, Goblin == Dragon: %s\n", yes(vg[3] == vt[3]),
                    yes(vg[3] == vd[3]));
        std::printf("slot 2 (attack): Goblin == TypoGoblin: %s\n", yes(vg[2] == vt[2]));
        std::printf("update() is at byte offset %d of the vtable: the 24 in jmp *24(%%rax)\n", 3 * 8);
        CHECK(vg[3] == vt[3], "both inherit Enemy::update");
        CHECK(vg[3] != vd[3] && vg[2] != vt[2], "Dragon overrides update; attack differs");
        CHECK(pmf_rep(&Enemy::update).ptr - 1 == 24, "slot offset from the pmf");
    }

    /* =================================================================== */
    example("5.17", "Devirtualization does not change results");
    {
        Dragon d1({ 10, 10 }), d2({ 10, 10 });
        Enemy& via_base = d1;
        const float dt = 1.0f / 60.0f;
        for (int i = 0; i < 60; ++i) {
            via_base.update(dt);    /* virtual call */
            d2.update(dt);          /* static type is final: a direct call */
        }
        std::printf("60 steps of 1/60 s: through Enemy& y = %.6f, through Dragon& y = %.6f\n",
                    d1.position().y, d2.position().y);
        std::printf("bitwise identical: %s\n",
                    yes(std::bit_cast<std::uint32_t>(d1.position().y) ==
                        std::bit_cast<std::uint32_t>(d2.position().y)));
        CHECK(d1.position().y == d2.position().y, "as-if rule");
        CHECK_CLOSE(d1.position().y, 8.0, 1e-5, "about 10 - 2 = 8");
    }

    /* =================================================================== */
    example("5.18", "The constant in the final call");
    {
        const Vec2 up{ 0.0f, -2.0f };
        std::printf("Dragon's velocity Vec2{0, -2} as two .long words: %d %d\n",
                    std::bit_cast<std::int32_t>(up.x), std::bit_cast<std::int32_t>(up.y));
        CHECK(std::bit_cast<std::int32_t>(up.x) == 0, "0.0f bits");
        CHECK(std::bit_cast<std::int32_t>(-2.0f) == -1073741824, "-2.0f bits");
        CHECK(std::bit_cast<std::uint32_t>(-2.0f) == 0xC0000000u, "sign 1, exponent 128, mantissa 0");
    }

    /* =================================================================== */
    example("5.19", "A known dynamic type folds to a constant");
    {
        Dragon d({ 10, 10 });
        Enemy& e = d;
        e.update(1.0f);
        const float y = e.position().y;
        std::printf("dragon_local_y() = %.1f; bits of 8.0f = %u\n", y, std::bit_cast<std::uint32_t>(8.0f));
        std::printf("bits of 9.0f = %u, bits of 3.14159265f = %u\n", std::bit_cast<std::uint32_t>(9.0f),
                    std::bit_cast<std::uint32_t>(pi_f));
        CHECK(y == 8.0f, "10 - 2");
        CHECK(std::bit_cast<std::uint32_t>(8.0f) == 1090519040u, ".LC for 8.0f");
        CHECK(std::bit_cast<std::uint32_t>(8.0f) == ((127u + 3u) << 23), "8 = 2^3");
        CHECK(std::bit_cast<std::uint32_t>(9.0f) == 1091567616u, "9.0f");
        CHECK(std::bit_cast<std::uint32_t>(pi_f) == 1078530011u, "pi as float");
    }

    /* =================================================================== */
    example("5.20", "Both paths of a speculative call");
    {
        Goblin g({ 0, 0 });
        SprintGoblin s({ 0, 0 });
        update_goblin(&g, 1.0f);
        update_goblin(&s, 1.0f);
        std::printf("Goblin (guess right):        (%.1f, %.1f)\n", g.position().x, g.position().y);
        std::printf("SprintGoblin (guess wrong):  (%.1f, %.1f)\n", s.position().x, s.position().y);
        CHECK(g.position().x == 1.0f && s.position().x == 3.0f, "both correct");
    }

    /* =================================================================== */
    const std::size_t n = 2000000;
    std::vector<const Shape*> sorted(n), shuffled;
    for (std::size_t i = 0; i < n; ++i) sorted[i] = (i < n / 2) ? static_cast<const Shape*>(&c1) : &sq;
    shuffled = sorted;
    std::shuffle(shuffled.begin(), shuffled.end(), std::mt19937(1));
    const std::size_t changes_sorted = type_changes(sorted);
    const std::size_t changes_shuffled = type_changes(shuffled);

    example("5.21", "Counting target changes");
    {
        std::printf("%zu calls on 2 objects: target changes sorted %zu, shuffled %zu (%.4f per call)\n", n,
                    changes_sorted, changes_shuffled, static_cast<double>(changes_shuffled) / n);
        const double t_sorted = 2.91, t_shuffled = 7.32, ghz = 2.1;   /* THEORY.md's measured run */
        const double extra = t_shuffled - t_sorted;
        const double per_miss = extra / 0.5;
        std::printf("measured 2.91 vs 7.32 ns/call: ratio %.1f, extra %.2f ns/call, %.1f ns = %.1f cycles per miss\n",
                    t_shuffled / t_sorted, extra, per_miss, per_miss * ghz);
        CHECK(changes_sorted == 1, "one change in the sorted list");
        CHECK_CLOSE(static_cast<double>(changes_shuffled), n / 2.0, 2e-3, "about n/2 changes");
        CHECK_CLOSE(t_shuffled / t_sorted, 2.5, 0.02, "ratio 2.5");
        CHECK_CLOSE(extra, 4.41, 1e-9, "extra time");
        CHECK_CLOSE(per_miss * ghz, 18.5, 0.01, "cycles");
    }

    /* =================================================================== */
    example("5.22", "Sorting by type restores the easy pattern");
    {
        std::vector<const Shape*> grouped = shuffled;
        std::stable_partition(grouped.begin(), grouped.end(),
                              [](const Shape* p) { return typeid(*p) == typeid(Circle); });
        const double s_sorted = sum_areas(sorted);
        const double s_shuffled = sum_areas(shuffled);
        const double s_grouped = sum_areas(grouped);
        std::printf("target changes after grouping: %zu\n", type_changes(grouped));
        std::printf("sum of areas: sorted %.1f, shuffled %.1f, grouped %.1f\n", s_sorted, s_shuffled,
                    s_grouped);
        const double expect = (n / 2.0) * static_cast<double>(pi_f) + (n / 2.0) * 1.0;
        CHECK(type_changes(grouped) == 1, "one change");
        CHECK(s_grouped == s_sorted, "grouped is the sorted order");
        CHECK_CLOSE(s_shuffled, expect, 1e-12, "order does not change the double sum here");
        CHECK_CLOSE(s_sorted, expect, 1e-12, "n/2 (pi + 1)");
    }

    /* =================================================================== */
    example("5.23", "std::variant as a tagged union");
    {
        ShapeV v = CircleV{ 2.0f };
        std::printf("sizeof(ShapeV) = %zu, index %zu, holds CircleV: %s\n", sizeof(ShapeV), v.index(),
                    yes(std::holds_alternative<CircleV>(v)));
        v = SquareV{ 3.0f };
        std::printf("after v = SquareV{3}: index %zu, get_if<CircleV> is %s\n", v.index(),
                    std::get_if<CircleV>(&v) ? "non-null" : "nullptr");
        bool threw = false;
        try {
            (void)std::get<CircleV>(v);
        } catch (const std::bad_variant_access&) {
            threw = true;
        }
        std::printf("std::get<CircleV>(v) throws bad_variant_access: %s\n", yes(threw));
        CHECK(sizeof(ShapeV) == 8, "float + index byte, padded");
        CHECK(v.index() == 1 && std::get_if<CircleV>(&v) == nullptr && threw, "access");
    }

    /* =================================================================== */
    example("5.24", "std::visit with overloaded lambdas");
    {
        std::vector<ShapeV> shapes;
        for (std::size_t i = 0; i < n; ++i) {
            if (shuffled[i] == &sq) shapes.emplace_back(SquareV{});
            else shapes.emplace_back(CircleV{});
        }
        double total = 0;
        for (const ShapeV& s : shapes) total += area_of(s);
        std::printf("area_of(CircleV{1}) = %.7f, area_of(SquareV{3}) = %.1f\n", area_of(CircleV{ 1 }),
                    area_of(SquareV{ 3 }));
        std::printf("sum over the shuffled list: %.1f (virtual: %.1f)\n", total, sum_areas(shuffled));
        CHECK(area_of(CircleV{ 1 }) == pi_f && area_of(SquareV{ 3 }) == 9.0f, "visit");
        CHECK(total == sum_areas(shuffled), "same sum as virtual dispatch");
    }

    /* =================================================================== */
    example("5.25", "Bytes per shape");
    {
        const std::size_t virt = sizeof(Circle) + sizeof(const Shape*);
        std::printf("vector<unique_ptr<Shape>>: %zu-byte pointer + %zu-byte heap object = %zu bytes, "
                    "1 allocation per shape\n",
                    sizeof(std::unique_ptr<Shape>), sizeof(Circle), virt);
        std::printf("vector<ShapeV>: %zu bytes in place, 0 allocations per shape\n", sizeof(ShapeV));
        CHECK(sizeof(std::unique_ptr<Shape>) == sizeof(void*), "unique_ptr is one pointer");
        CHECK(virt == 24 && virt == 3 * sizeof(ShapeV), "3x");
    }

    /* =================================================================== */
    example("5.26", "A concept as a static interface");
    {
        const std::array<CircleS, 3> circles = { { { 1 }, { 2 }, { 3 } } };
        const std::array<SquareS, 2> squares = { { { 2 }, { 3 } } };
        const double ca = total_area(std::span<const CircleS>(circles));
        const double qa = total_area(std::span<const SquareS>(squares));
        std::printf("sizeof(CircleS) = %zu, HasArea<CircleS> %s, HasArea<int> %s\n", sizeof(CircleS),
                    tf(HasArea<CircleS>), tf(HasArea<int>));
        std::printf("circles r = 1, 2, 3: %.4f (14 pi = %.4f); squares s = 2, 3: %.1f\n", ca,
                    14.0 * 3.14159265358979, qa);
        CHECK(sizeof(CircleS) == 4 && HasArea<CircleS> && !HasArea<int>, "no vptr");
        CHECK_CLOSE(ca, 14.0 * 3.14159265358979, 1e-6, "14 pi");
        CHECK(qa == 13.0, "4 + 9");
    }

    /* =================================================================== */
    example("5.27", "The curiously recurring template pattern");
    {
        CircleC c;
        c.r = 2;
        SquareC s;
        s.s = 3;
        std::printf("crtp_area(circle r=2) = %.4f, crtp_area(square s=3) = %.1f\n", crtp_area(c), crtp_area(s));
        std::printf("sizeof(CircleC) = %zu, sizeof(CircleCV) = %zu (with a virtual destructor)\n",
                    sizeof(CircleC), sizeof(CircleCV));
        CHECK_CLOSE(crtp_area(c), 4.0 * pi_f, 1e-6, "4 pi");
        CHECK(crtp_area(s) == 9.0f, "9");
        CHECK(sizeof(CircleC) == sizeof(float) && sizeof(CircleCV) == 16, "empty base vs vptr");
    }

    /* =================================================================== */
    example("5.28", "One array per type");
    {
        const std::vector<CircleS> circles(n / 2);
        const std::vector<SquareS> squares(n / 2);
        double total = 0;
        for (const CircleS& c : circles) total += c.area();     /* no dispatch at all */
        for (const SquareS& s : squares) total += s.area();
        std::printf("%zu circles + %zu squares: total %.1f, type tests per element: 0\n", circles.size(),
                    squares.size(), total);
        std::printf("bytes per shape: %zu (circle), %zu (square)\n", sizeof(CircleS), sizeof(SquareS));
        CHECK(total == sum_areas(sorted), "same total as the virtual loop in sorted order");
        CHECK(sizeof(CircleS) == 4 && sizeof(SquareS) == 4, "4 bytes each");
    }

    /* =================================================================== */
    std::printf("\n--- Exercise answers\n");
    /* Section 5.2.1 prose: Shape (one float, polymorphic) is 16 bytes, 4x Plain. */
    std::printf("sizeof(Shape) = %zu = 4 x sizeof(Plain)\n", sizeof(Shape));
    CHECK(sizeof(Shape) == 16 && sizeof(Shape) == 4 * sizeof(Plain), "vptr + float + padding");
    {
        /* 5.1: an Orc through Enemy* */
        Orc orc({ 0, 0 });
        Enemy* e = &orc;
        std::printf("5.1:\n");
        e->attack();
        e->update(1.0f);
        std::printf("    now at (%.1f, %.1f)\n", e->position().x, e->position().y);
        CHECK(e->position().x == 1.0f && e->position().y == 0.0f, "Orc inherits Enemy::update");

        /* 5.4: virtual calls in draw_scene and the hoisted version */
        std::printf("5.4: draw_scene virtual calls %d; with width() hoisted %d\n", counter.total(),
                    counter.total() - 20);
        CHECK(counter.total() == 68, "68 calls");

        /* 5.5: three-level construction */
        cdtor_log.clear();
        { MostDerived m; }
        std::printf("5.5: %s\n", cdtor_log.c_str());
        CHECK(cdtor_log ==
                  "ctor:Base ctor:Derived ctor:MostDerived dtor:MostDerived dtor:Derived dtor:Base ",
              "three levels");

        /* 5.9: typeid names */
        std::printf("5.9: %s %s %s\n", typeid(Grid<int>).name(), typeid(Enemy*).name(),
                    typeid(const Dragon&).name());
        CHECK(std::strcmp(typeid(Grid<int>).name(), "4GridIiE") == 0, "Grid<int>");
        CHECK(std::strcmp(typeid(const Dragon&).name(), "6Dragon") == 0, "typeid drops ref and const");

        /* 5.10: sizes with and without a vptr */
        std::printf("5.10: sizeof WithVirtual %zu, WithoutVirtual %zu\n", sizeof(WithVirtual),
                    sizeof(WithoutVirtual));
        CHECK(sizeof(WithVirtual) == 24 && sizeof(WithoutVirtual) == 16, "8 + 1 + 7 pad + 8");

        /* 5.11: pmf of the fifth slot */
        std::printf("5.11: &ThreeMethods::f/g/h ptr = %td %td %td\n",
                    static_cast<std::ptrdiff_t>(pmf_rep(&ThreeMethods::f).ptr),
                    static_cast<std::ptrdiff_t>(pmf_rep(&ThreeMethods::g).ptr),
                    static_cast<std::ptrdiff_t>(pmf_rep(&ThreeMethods::h).ptr));
        CHECK(pmf_rep(&ThreeMethods::h).ptr == 1 + 4 * 8, "slot 4 -> 33");

        /* 5.13: bases in the other order */
        Beacon2 b2;
        const Shape* s2 = &b2;
        const auto top = reinterpret_cast<std::intptr_t>(vtable_of(s2)[-2]);
        std::printf("5.13: sizeof(Beacon2) %zu, Shape at %td, scale at %td, r at %td, offset-to-top %td\n",
                    sizeof(Beacon2), byte_offset(&b2, s2), byte_offset(&b2, &b2.scale),
                    byte_offset(&b2, &b2.r), static_cast<std::ptrdiff_t>(top));
        CHECK(sizeof(Beacon2) == 24 && byte_offset(&b2, s2) == 8 && byte_offset(&b2, &b2.scale) == 16 &&
                  byte_offset(&b2, &b2.r) == 20 && top == -8,
              "Beacon2 layout");

        /* 5.14: null stays null */
        Beacon* nb = nullptr;
        Pinger* np = nb;
        std::printf("5.14: converting a null Beacon* to Pinger* gives null: %s\n", yes(np == nullptr));
        CHECK(np == nullptr, "null conversion");

        /* 5.20: alternating pattern */
        std::vector<const Shape*> alt(1000);
        for (std::size_t i = 0; i < alt.size(); ++i) alt[i] = (i % 2) ? static_cast<const Shape*>(&sq) : &c1;
        std::printf("5.20: alternating list of 1000: %zu changes\n", type_changes(alt));
        CHECK(type_changes(alt) == 999, "999");

        /* 5.21: expected changes n/2 */
        const double nn = static_cast<double>(n);
        const double p_differ = 2.0 * (nn / 2) * (nn / 2) / (nn * (nn - 1));
        std::printf("5.21: P(neighbours differ) = %.7f, expected changes = %.1f, observed %zu\n", p_differ,
                    p_differ * (nn - 1), changes_shuffled);
        CHECK_CLOSE(p_differ * (nn - 1), nn / 2, 1e-12, "exactly n/2");

        /* 5.23: variant sizes */
        std::printf("5.23: sizeof variant<char, double> %zu, variant<Vec2, float> %zu\n",
                    sizeof(std::variant<char, double>), sizeof(std::variant<Vec2, float>));
        CHECK((sizeof(std::variant<char, double>) == 16 && sizeof(std::variant<Vec2, float>) == 12), "sizes");
    }

    return book_finish(5);
}
