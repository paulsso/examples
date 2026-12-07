/* ============================================================================
 * ch08.cpp - the worked examples of Chapter 8, "The Entity Component System".
 *
 * Every number the chapter quotes is printed here and checked against an
 * independent value: a hand count, a closed form, a second implementation,
 * or sizeof/alignof. The course's own World, movement_system, poison_system,
 * reap_system and demo_ecs come from main.cpp; the archetype storage follows
 * theory_examples.cpp (namespace ch8), instrumented for the chapter.
 *
 * Deterministic: no timings, addresses or thread IDs are printed. The one
 * performance claim (columns beat hash-map joins) is asserted as an ordering.
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.cpp"
#undef main

#include <bitset>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <type_traits>

/* ---------------------------------------------------------------------------
 * Archetype storage (after theory_examples.cpp, namespace ch8).
 * ------------------------------------------------------------------------- */
namespace arch {

enum : unsigned { kPos = 1u, kVel = 2u, kHp = 4u };

struct V2 {
    double x = 0, y = 0;
};
static V2 operator+(V2 a, V2 b) { return { a.x + b.x, a.y + b.y }; }
static V2 operator-(V2 a, V2 b) { return { a.x - b.x, a.y - b.y }; }
static V2 operator*(V2 a, double s) { return { a.x * s, a.y * s }; }
static double len(V2 a) { return std::sqrt(a.x * a.x + a.y * a.y); }

/* Map-per-component storage, as in the course's World. */
struct MapWorld {
    std::unordered_map<Entity, V2> pos, vel;
    std::unordered_map<Entity, int> hp;
    void move(double dt)
    {
        for (auto& [e, v] : vel) {
            auto it = pos.find(e);
            if (it != pos.end()) it->second = it->second + v * dt;
        }
    }
};

struct Archetype {
    unsigned sig = 0;
    std::vector<Entity> ents;
    std::vector<V2> pos, vel;
    std::vector<int> hp;
    std::size_t size() const { return ents.size(); }
};

static std::string sig_name(unsigned sig)
{
    std::string s = "{";
    const char* names[] = { "P", "V", "H" };
    bool first = true;
    for (int b = 0; b < 3; ++b)
        if (sig & (1u << b)) {
            if (!first) s += ",";
            s += names[b];
            first = false;
        }
    return s + "}";
}

class ArchetypeWorld {
public:
    Entity create(unsigned sig, V2 p, V2 v, int h)
    {
        const Entity e = static_cast<Entity>(where_.size());
        const int a = table_for(sig);
        push_row(archs_[a], e, p, v, h);
        where_.push_back({ a, archs_[a].size() - 1 });
        return e;
    }

    void add_velocity(Entity e, V2 v)
    {
        auto [a, row] = where_[e];
        if (archs_[a].sig & kVel) return;
        const int b = table_for(archs_[a].sig | kVel);
        Archetype& from = archs_[a]; // after table_for: no more reallocation
        push_row(archs_[b], e, (from.sig & kPos) ? from.pos[row] : V2{}, v,
                 (from.sig & kHp) ? from.hp[row] : 0);
        where_[e] = { b, archs_[b].size() - 1 };
        swap_remove(from, row);
        ++migrations_;
    }

    void remove_velocity(Entity e)
    {
        auto [a, row] = where_[e];
        if (!(archs_[a].sig & kVel)) return;
        const int b = table_for(archs_[a].sig & ~kVel);
        Archetype& from = archs_[a];
        push_row(archs_[b], e, (from.sig & kPos) ? from.pos[row] : V2{}, V2{},
                 (from.sig & kHp) ? from.hp[row] : 0);
        where_[e] = { b, archs_[b].size() - 1 };
        swap_remove(from, row);
        ++migrations_;
    }

    template <typename F>
    void each(unsigned required, F&& f)
    {
        for (Archetype& a : archs_)
            if ((a.sig & required) == required) f(a);
    }

    void move(double dt)
    {
        each(kPos | kVel, [dt](Archetype& a) {
            for (std::size_t i = 0; i < a.size(); ++i) a.pos[i] = a.pos[i] + a.vel[i] * dt;
        });
    }

    bool locations_consistent() const
    {
        for (std::size_t e = 0; e < where_.size(); ++e) {
            auto [a, row] = where_[e];
            if (row >= archs_[a].size() || archs_[a].ents[row] != e) return false;
        }
        return true;
    }
    /* The first entity whose index entry is wrong, or -1. */
    long first_inconsistent() const
    {
        for (std::size_t e = 0; e < where_.size(); ++e) {
            auto [a, row] = where_[e];
            if (row >= archs_[a].size() || archs_[a].ents[row] != e) return static_cast<long>(e);
        }
        return -1;
    }
    V2 position(Entity e) const { return archs_[where_[e].first].pos[where_[e].second]; }
    std::size_t tables() const { return archs_.size(); }
    std::size_t capacity() const { return archs_.capacity(); }
    long migrations() const { return migrations_; }
    long column_writes() const { return column_writes_; }
    const Archetype& table(std::size_t i) const { return archs_[i]; }
    Archetype& table_mut(std::size_t i) { return archs_[i]; }
    std::pair<int, std::size_t> where(Entity e) const { return where_[e]; }
    int ensure_table(unsigned sig) { return table_for(sig); }
    bool repoint = true; /* false reproduces the forgotten re-point bug */

    void print_tables() const
    {
        for (std::size_t t = 0; t < archs_.size(); ++t) {
            const Archetype& a = archs_[t];
            std::printf("  table %zu %-8s ents [", t, sig_name(a.sig).c_str());
            for (std::size_t i = 0; i < a.size(); ++i) std::printf(i ? " %u" : "%u", a.ents[i]);
            std::printf("]\n");
        }
    }
    void print_index() const
    {
        std::printf("  where_:");
        for (std::size_t e = 0; e < where_.size(); ++e)
            std::printf(" e%zu->(%d,%zu)", e, where_[e].first, where_[e].second);
        std::printf("\n");
    }

private:
    int table_for(unsigned sig)
    {
        for (std::size_t i = 0; i < archs_.size(); ++i)
            if (archs_[i].sig == sig) return static_cast<int>(i);
        archs_.push_back(Archetype{});
        archs_.back().sig = sig;
        return static_cast<int>(archs_.size() - 1);
    }
    void push_row(Archetype& a, Entity e, V2 p, V2 v, int h)
    {
        a.ents.push_back(e);
        ++column_writes_;
        if (a.sig & kPos) { a.pos.push_back(p); ++column_writes_; }
        if (a.sig & kVel) { a.vel.push_back(v); ++column_writes_; }
        if (a.sig & kHp) { a.hp.push_back(h); ++column_writes_; }
    }
    void swap_remove(Archetype& a, std::size_t row)
    {
        const std::size_t last = a.size() - 1;
        if (row != last) {
            a.ents[row] = a.ents[last];
            ++column_writes_;
            if (a.sig & kPos) { a.pos[row] = a.pos[last]; ++column_writes_; }
            if (a.sig & kVel) { a.vel[row] = a.vel[last]; ++column_writes_; }
            if (a.sig & kHp) { a.hp[row] = a.hp[last]; ++column_writes_; }
            if (repoint) where_[a.ents[row]].second = row;
        }
        a.ents.pop_back();
        if (a.sig & kPos) a.pos.pop_back();
        if (a.sig & kVel) a.vel.pop_back();
        if (a.sig & kHp) a.hp.pop_back();
    }

    std::vector<Archetype> archs_;
    std::vector<std::pair<int, std::size_t>> where_;
    long migrations_ = 0;
    long column_writes_ = 0;
};

/* The THEORY.md population: every entity has a position, odd ones a
 * velocity, those not divisible by 3 a health. */
static unsigned theory_sig(Entity e) { return kPos | (e % 2 ? kVel : 0u) | (e % 3 ? kHp : 0u); }

} // namespace arch

/* ---------------------------------------------------------------------------
 * A sparse set (the EnTT design) for one component type.
 * ------------------------------------------------------------------------- */
template <typename T>
class SparseSet {
public:
    static constexpr std::uint32_t kNone = 0xFFFFFFFFu;
    bool contains(Entity e) const { return e < sparse_.size() && sparse_[e] != kNone; }
    void insert(Entity e, T value)
    {
        if (contains(e)) return;
        if (e >= sparse_.size()) sparse_.resize(e + 1, kNone);
        sparse_[e] = static_cast<std::uint32_t>(dense_.size());
        dense_.push_back(e);
        data_.push_back(value);
        writes_ += 3;
    }
    void erase(Entity e)
    {
        if (!contains(e)) return;
        const std::uint32_t pos = sparse_[e];
        const std::uint32_t last = static_cast<std::uint32_t>(dense_.size() - 1);
        if (pos != last) {
            dense_[pos] = dense_[last];
            data_[pos] = data_[last];
            sparse_[dense_[pos]] = pos;
            writes_ += 3;
        }
        sparse_[e] = kNone;
        ++writes_;
        dense_.pop_back();
        data_.pop_back();
    }
    T* get(Entity e)
    {
        ++probes_;
        return contains(e) ? &data_[sparse_[e]] : nullptr;
    }
    std::size_t size() const { return dense_.size(); }
    const std::vector<Entity>& entities() const { return dense_; }
    std::uint32_t slot(Entity e) const { return sparse_[e]; }
    long writes() const { return writes_; }
    long probes() const { return probes_; }

private:
    std::vector<std::uint32_t> sparse_;
    std::vector<Entity> dense_;
    std::vector<T> data_;
    long writes_ = 0;
    long probes_ = 0;
};

/* ---------------------------------------------------------------------------
 * Generational handles: index | generation << 24.
 * ------------------------------------------------------------------------- */
namespace handles {
constexpr std::uint32_t kIndexBits = 24;
constexpr std::uint32_t kIndexMask = (1u << kIndexBits) - 1u;
constexpr std::uint32_t make(std::uint32_t index, std::uint32_t gen) { return index | (gen << kIndexBits); }
constexpr std::uint32_t index(std::uint32_t h) { return h & kIndexMask; }
constexpr std::uint32_t generation(std::uint32_t h) { return h >> kIndexBits; }

class Registry {
public:
    std::uint32_t create()
    {
        std::uint32_t i;
        if (!free_.empty()) {
            i = free_.back();
            free_.pop_back();
        } else {
            i = static_cast<std::uint32_t>(gens_.size());
            gens_.push_back(0);
        }
        return make(i, gens_[i]);
    }
    void destroy(std::uint32_t h)
    {
        if (!alive(h)) return;
        gens_[index(h)] = static_cast<std::uint8_t>(gens_[index(h)] + 1); /* wraps at 256 */
        free_.push_back(index(h));
    }
    bool alive(std::uint32_t h) const { return index(h) < gens_.size() && gens_[index(h)] == generation(h); }

private:
    std::vector<std::uint8_t> gens_;
    std::vector<std::uint32_t> free_;
};
} // namespace handles

/* An instrumented copy of the course's movement_system. */
struct JoinCount {
    long finds = 0, hits = 0;
};
static JoinCount counted_movement(World& world, float dt)
{
    JoinCount c;
    for (auto& [entity, vel] : world.velocities) {
        ++c.finds;
        auto it = world.transforms.find(entity);
        if (it != world.transforms.end()) {
            ++c.hits;
            it->second.position += vel.value * dt;
        }
    }
    return c;
}

int main()
{
    using namespace arch;

    /* ------------------------------------------------------------------ */
    example("8.1", "Component sets against class trees");
    {
        const char* names[] = { "T", "V", "H" };
        int sets = 0, nonempty = 0;
        std::printf("3 component types (T = transform, V = velocity, H = health):\n ");
        for (unsigned m = 0; m < 8; ++m) {
            std::string s = "{";
            bool first = true;
            for (int b = 0; b < 3; ++b)
                if (m & (1u << b)) {
                    if (!first) s += ",";
                    s += names[b];
                    first = false;
                }
            std::printf(" %s}", s.c_str());
            ++sets;
            if (m) ++nonempty;
        }
        std::printf("\n  -> %d possible component sets, %d non-empty\n", sets, nonempty);
        long sets10 = 0;
        for (unsigned m = 0; m < (1u << 10); ++m) ++sets10;
        std::printf("10 component types -> %ld sets: 10 structs, or up to %ld classes\n", sets10, sets10);
        CHECK(sets == 8 && nonempty == 7, "2^3 = 8 sets, 7 non-empty");
        CHECK(sets10 == 1024, "2^10 = 1024");
    }

    /* ------------------------------------------------------------------ */
    example("8.2", "Components are plain data");
    {
        std::printf("sizeof: Entity %zu, Vec2 %zu, TransformComp %zu, VelocityComp %zu, HealthComp %zu\n",
                    sizeof(Entity), sizeof(Vec2), sizeof(TransformComp), sizeof(VelocityComp),
                    sizeof(HealthComp));
        std::printf("alignof: TransformComp %zu, HealthComp %zu\n", alignof(TransformComp),
                    alignof(HealthComp));
        constexpr bool agg = std::is_aggregate_v<TransformComp> && std::is_aggregate_v<VelocityComp> &&
                             std::is_aggregate_v<HealthComp>;
        constexpr bool tc = std::is_trivially_copyable_v<TransformComp> &&
                            std::is_trivially_copyable_v<VelocityComp> &&
                            std::is_trivially_copyable_v<HealthComp>;
        constexpr bool sl = std::is_standard_layout_v<TransformComp> &&
                            std::is_standard_layout_v<VelocityComp> && std::is_standard_layout_v<HealthComp>;
        constexpr bool tdc = std::is_trivially_default_constructible_v<TransformComp>;
        constexpr bool poly = std::is_polymorphic_v<TransformComp>;
        std::printf("aggregate: %s, trivially copyable: %s, standard layout: %s\n", agg ? "yes" : "no",
                    tc ? "yes" : "no", sl ? "yes" : "no");
        std::printf("trivially default constructible: %s (default member initializers), polymorphic: %s\n",
                    tdc ? "yes" : "no", poly ? "yes" : "no");
        HealthComp h{};
        TransformComp t{};
        std::printf("HealthComp{}.hp = %d, TransformComp{}.rotation = %.1f\n", h.hp, t.rotation);
        CHECK(sizeof(Entity) == 4 && sizeof(Vec2) == 2 * sizeof(float), "entity 4 bytes, Vec2 two floats");
        CHECK(sizeof(TransformComp) == 3 * sizeof(float), "TransformComp is 12 bytes, no padding");
        CHECK(sizeof(VelocityComp) == 8 && sizeof(HealthComp) == sizeof(int), "8 and 4 bytes");
        CHECK(alignof(TransformComp) == alignof(float) && alignof(HealthComp) == alignof(int), "alignment");
        CHECK(agg && tc && sl && !tdc && !poly, "type traits");
        CHECK(h.hp == 100 && t.rotation == 0.0f, "default member initializers");
    }

    /* ------------------------------------------------------------------ */
    example("8.3", "The course's demo_ecs");
    {
        demo_ecs();
        /* Independent replay: hand-computed positions and hit points. */
        World w;
        Entity player = w.create_entity(), arrow = w.create_entity(), chest = w.create_entity();
        w.transforms[player] = { { 0, 0 }, 0.0f };
        w.velocities[player] = { { 2.0f, 1.0f } };
        w.healths[player] = { 30 };
        w.transforms[arrow] = { { 5, 5 }, 0.0f };
        w.velocities[arrow] = { { 10.0f, 0.0f } };
        w.transforms[chest] = { { 3, 3 }, 0.0f };
        w.healths[chest] = { 10 };
        std::size_t reaped[3];
        for (int f = 0; f < 3; ++f) {
            movement_system(w, 0.5f);
            poison_system(w, 6);
            reaped[f] = reap_system(w);
            const float k = static_cast<float>(f + 1);
            CHECK_CLOSE(w.transforms[player].position.x, 1.0f * k, 0, "player x = 2*0.5*frame");
            CHECK_CLOSE(w.transforms[player].position.y, 0.5f * k, 0, "player y = 1*0.5*frame");
            CHECK_CLOSE(w.transforms[arrow].position.x, 5.0f + 5.0f * k, 0, "arrow x = 5 + 10*0.5*frame");
            CHECK(w.healths.at(player).hp == 30 - 6 * (f + 1), "player hp");
        }
        CHECK(reaped[0] == 0 && reaped[1] == 1 && reaped[2] == 0, "chest (10 hp, 6 per frame) dies on frame 2");
        CHECK(w.entity_count() == 2 && !w.transforms.count(chest), "two entities remain, chest gone");
        CHECK(w.healths.at(player).hp == 12, "player hp 30 - 3*6 = 12");
        std::printf("player hp after 3 frames: %d\n", w.healths.at(player).hp);
    }

    /* ------------------------------------------------------------------ */
    example("8.4", "Inside one component table");
    {
        std::unordered_map<Entity, HealthComp> healths;
        for (Entity e = 1; e <= 5; ++e) healths[e] = { static_cast<int>(10 * e) };
        std::printf("inserted keys 1 2 3 4 5; iteration visits:");
        std::vector<Entity> order;
        for (const auto& [e, h] : healths) {
            std::printf(" %u", e);
            order.push_back(e);
        }
        std::printf("\n");
        std::printf("std::hash<Entity>{}(42) = %zu; bucket_count = %zu; bucket of key 3 = %zu\n",
                    std::hash<Entity>{}(42), healths.bucket_count(), healths.bucket(3));
        std::unordered_map<Entity, HealthComp> big;
        for (Entity e = 0; e < 200000; ++e) big[e] = {};
        std::printf("200000 keys: bucket_count = %zu, load_factor = %.3f, max_load_factor = %.1f\n",
                    big.bucket_count(), big.load_factor(), big.max_load_factor());
        CHECK(order == (std::vector<Entity>{ 5, 4, 3, 2, 1 }), "libstdc++ visits in reverse insertion order here");
        CHECK(std::hash<Entity>{}(42) == 42, "libstdc++ hashes integers by identity");
        CHECK(healths.bucket_count() == 13 && healths.bucket(3) == 3 % 13, "13 buckets, key mod 13");
        CHECK(big.load_factor() <= big.max_load_factor() && big.max_load_factor() == 1.0f,
              "load factor bounded by 1.0");
        CHECK_CLOSE(big.load_factor(), 200000.0 / static_cast<double>(big.bucket_count()), 1e-6,
                    "load factor = size / bucket_count");
    }

    /* ------------------------------------------------------------------ */
    example("8.5", "operator[] creates a component");
    {
        World w;
        Entity arrow = w.create_entity();
        w.transforms[arrow] = { { 5, 5 }, 0.0f };
        w.velocities[arrow] = { { 10.0f, 0.0f } };
        std::printf("healths.size() = %zu, contains(arrow): %s\n", w.healths.size(),
                    w.healths.contains(arrow) ? "yes" : "no");
        const int hp = w.healths[arrow].hp; /* the bug: a read that inserts */
        std::printf("after reading w.healths[arrow].hp (= %d): healths.size() = %zu\n", hp, w.healths.size());
        poison_system(w, 6);
        std::printf("after poison_system(w, 6): arrow hp = %d\n", w.healths.at(arrow).hp);
        World w2;
        Entity arrow2 = w2.create_entity();
        auto it = w2.healths.find(arrow2);
        std::printf("find() on a fresh world: %s, healths.size() = %zu\n",
                    it == w2.healths.end() ? "end()" : "found", w2.healths.size());
        CHECK(hp == 100 && w.healths.size() == 1, "value-initialized HealthComp{} has hp 100");
        CHECK(w.healths.at(arrow).hp == 94, "100 - 6");
        CHECK(w2.healths.empty(), "find does not insert");
    }

    /* ------------------------------------------------------------------ */
    example("8.6", "Counting the join in movement_system");
    {
        World w, ref;
        for (Entity i = 0; i < 1000; ++i) {
            Entity e = w.create_entity();
            ref.create_entity();
            if (e % 4 != 0) {
                w.transforms[e] = { { float(e), 0.0f }, 0.0f };
                ref.transforms[e] = w.transforms[e];
            }
            if (e % 3 == 0) {
                w.velocities[e] = { { 1.0f, 2.0f } };
                ref.velocities[e] = w.velocities[e];
            }
        }
        const JoinCount c = counted_movement(w, 0.5f);
        movement_system(ref, 0.5f);
        bool same = true;
        for (const auto& [e, t] : w.transforms) {
            const TransformComp& r = ref.transforms.at(e);
            same = same && t.position.x == r.position.x && t.position.y == r.position.y;
        }
        std::printf("1000 entities: %zu transforms, %zu velocities\n", w.transforms.size(), w.velocities.size());
        std::printf("one movement frame: %ld finds, %ld hits, %ld misses; matches movement_system: %s\n", c.finds,
                    c.hits, c.finds - c.hits, same ? "yes" : "no");
        /* Hand counts for ids 1..1000: multiples of 3 = 333; of 12 = 83. */
        long mult3 = 1000 / 3, mult12 = 1000 / 12, mult4 = 1000 / 4;
        CHECK(static_cast<long>(w.transforms.size()) == 1000 - mult4, "750 transforms");
        CHECK(c.finds == mult3 && c.hits == mult3 - mult12, "333 finds, 250 hits");
        CHECK(c.finds - c.hits == 83 && same, "83 misses; same positions");
    }

    /* ------------------------------------------------------------------ */
    example("8.7", "Three ways to erase while iterating");
    {
        auto fill = [](World& w) {
            for (int i = 0; i < 10; ++i) {
                Entity e = w.create_entity();
                w.transforms[e] = {};
                w.healths[e] = { (e % 3 == 0) ? 0 : 50 };
            }
        };
        World a, b, c;
        fill(a);
        fill(b);
        fill(c);
        /* 1: the course's reap_system: collect, then destroy. */
        std::size_t ra = reap_system(a);
        /* 2: erase through the iterator that erase() returns. */
        std::size_t rb = 0;
        for (auto it = b.healths.begin(); it != b.healths.end();) {
            if (it->second.hp <= 0) {
                b.transforms.erase(it->first);
                it = b.healths.erase(it);
                ++rb;
            } else {
                ++it;
            }
        }
        /* 3: C++20 std::erase_if on the map. */
        std::vector<Entity> dead;
        for (const auto& [e, h] : c.healths)
            if (h.hp <= 0) dead.push_back(e);
        std::size_t rc = std::erase_if(c.healths, [](const auto& kv) { return kv.second.hp <= 0; });
        for (Entity e : dead) c.transforms.erase(e);
        auto keys = [](const World& w) {
            std::set<Entity> s;
            for (const auto& [e, h] : w.healths) s.insert(e);
            return s;
        };
        std::printf("removed: reap_system %zu, erase(it) loop %zu, std::erase_if %zu\n", ra, rb, rc);
        std::printf("survivors identical: %s; survivors:", keys(a) == keys(b) && keys(b) == keys(c) ? "yes" : "no");
        for (Entity e : keys(a)) std::printf(" %u", e);
        std::printf("\n");
        CHECK(ra == 3 && rb == 3 && rc == 3, "ids 3, 6, 9 have hp 0");
        CHECK(keys(a) == keys(b) && keys(b) == keys(c), "same survivors");
        CHECK(keys(a) == (std::set<Entity>{ 1, 2, 4, 5, 7, 8, 10 }), "survivors listed");
    }

    /* ------------------------------------------------------------------ */
    example("8.8", "The cost of destroying one at a time");
    {
        World w, w2;
        for (int i = 0; i < 10000; ++i) {
            Entity e = w.create_entity();
            w2.create_entity();
            const int hp = (e % 10 == 0) ? 0 : 100;
            w.transforms[e] = {};
            w.healths[e] = { hp };
            w2.transforms[e] = {};
            w2.healths[e] = { hp };
        }
        const std::size_t reaped = reap_system(w);
        /* Second method: replay the destroys and add up alive_'s size at each call. */
        long scanned = 0;
        for (Entity e = 10; e <= 10000; e += 10) {
            scanned += static_cast<long>(w2.entity_count());
            w2.destroy_entity(e);
        }
        long closed = 0;
        for (long k = 0; k < 1000; ++k) closed += 10000 - k;
        std::printf("reap_system destroyed %zu of 10000; %zu remain; transforms %zu, healths %zu\n", reaped,
                    w.entity_count(), w.transforms.size(), w.healths.size());
        std::printf("alive_ elements scanned by 1000 erase-remove calls: %ld\n", scanned);
        std::printf("one batched remove_if pass would scan: %d\n", 10000);
        CHECK(reaped == 1000 && w.entity_count() == 9000, "1000 reaped");
        CHECK(w.transforms.size() == 9000 && w.healths.size() == 9000, "no orphan components");
        CHECK(scanned == closed && closed == 1000L * 10000 - 999L * 1000 / 2, "sum (10000 - k) = 9500500");
        CHECK(scanned == 9500500, "9 500 500");
    }

    /* ------------------------------------------------------------------ */
    example("8.9", "Four archetypes from three bits");
    {
        const Entity n = 200000;
        ArchetypeWorld aw;
        for (Entity e = 0; e < n; ++e) aw.create(theory_sig(e), V2{ double(e), 0 }, V2{ 1, double(e % 7) }, 100);
        std::printf("signature  set       entities\n");
        std::map<unsigned, std::size_t> by_hand;
        for (Entity e = 0; e < n; ++e) ++by_hand[theory_sig(e)];
        bool agree = true;
        for (std::size_t t = 0; t < aw.tables(); ++t) {
            const Archetype& a = aw.table(t);
            std::printf("0b%s      %-9s %zu\n", std::bitset<3>(a.sig).to_string().c_str(), sig_name(a.sig).c_str(),
                        a.size());
            agree = agree && by_hand[a.sig] == a.size();
        }
        /* Residues mod 6: 0 -> {P}, 3 -> {P,V}, 2,4 -> {P,H}, 1,5 -> {P,V,H}. */
        auto residues = [n](Entity r) { return static_cast<std::size_t>((n - 1 - r) / 6 + 1); };
        CHECK(aw.tables() == 4 && agree, "4 tables, sizes match a direct count");
        /* Tables are created in order of first appearance: e = 0, 1, 2, 3. */
        CHECK(aw.table(0).sig == kPos && aw.table(0).size() == residues(0) && residues(0) == 33334, "{P}");
        CHECK(aw.table(1).sig == 7u && aw.table(1).size() == residues(1) + residues(5) &&
                  aw.table(1).size() == 66667, "{P,V,H}: e = 1, 5 mod 6");
        CHECK(aw.table(2).sig == (kPos | kHp) && aw.table(2).size() == residues(2) + residues(4) &&
                  aw.table(2).size() == 66666, "{P,H}: e = 2, 4 mod 6");
        CHECK(aw.table(3).sig == (kPos | kVel) && aw.table(3).size() == residues(3) && residues(3) == 33333,
              "{P,V}: e = 3 mod 6");
    }

    /* ------------------------------------------------------------------ */
    example("8.10", "Which tables a query visits");
    {
        const Entity n = 200000;
        ArchetypeWorld aw;
        for (Entity e = 0; e < n; ++e) aw.create(theory_sig(e), V2{}, V2{}, 100);
        const unsigned queries[] = { kPos, kPos | kVel, kHp, kVel | kHp };
        for (unsigned q : queries) {
            std::size_t tabs = 0, rows = 0, brute = 0;
            aw.each(q, [&](Archetype& a) {
                ++tabs;
                rows += a.size();
            });
            for (Entity e = 0; e < n; ++e)
                if ((theory_sig(e) & q) == q) ++brute;
            std::printf("query %-8s visits %zu of 4 tables, %zu entities\n", sig_name(q).c_str(), tabs, rows);
            CHECK(rows == brute, "query rows equal a per-entity subset test");
            if (q == kPos) CHECK(tabs == 4 && rows == 200000, "{P}");
            if (q == (kPos | kVel)) CHECK(tabs == 2 && rows == 100000, "{P,V}");
            if (q == kHp) CHECK(tabs == 2 && rows == 133333, "{H}");
            if (q == (kVel | kHp)) CHECK(tabs == 1 && rows == 66667, "{V,H}");
        }
    }

    /* ------------------------------------------------------------------ */
    example("8.11", "A small world as tables");
    {
        ArchetypeWorld aw;
        const unsigned sigs[] = { kPos, kPos | kVel, kPos | kVel | kHp, kPos, kPos | kVel, kPos | kHp };
        for (int i = 0; i < 6; ++i)
            aw.create(sigs[i], V2{ double(i), 0 }, V2{ 1, 0 }, 10 * i);
        aw.print_tables();
        aw.print_index();
        const auto [t, row] = aw.where(4);
        std::printf("entity 4: table %d row %zu, position (%.0f, %.0f)\n", t, row, aw.position(4).x,
                    aw.position(4).y);
        std::printf("index consistent: %s\n", aw.locations_consistent() ? "yes" : "no");
        CHECK(aw.tables() == 4 && aw.table(0).size() == 2 && aw.table(1).size() == 2, "4 tables");
        CHECK(t == 1 && row == 1 && aw.position(4).x == 4.0, "entity 4 is row 1 of table 1");
        CHECK(aw.locations_consistent(), "consistent");
    }

    /* ------------------------------------------------------------------ */
    example("8.12", "Hash-map joins against columns");
    {
        const Entity n = 200000;
        const int frames = 20;
        MapWorld mw;
        ArchetypeWorld aw;
        for (Entity e = 0; e < n; ++e) {
            const V2 p{ double(e), 0 }, v{ 1, double(e % 7) };
            const unsigned sig = theory_sig(e);
            aw.create(sig, p, v, 100);
            mw.pos[e] = p;
            if (sig & kVel) mw.vel[e] = v;
            if (sig & kHp) mw.hp[e] = 100;
        }
        auto t0 = std::chrono::steady_clock::now();
        for (int f = 0; f < frames; ++f) mw.move(0.01);
        auto t1 = std::chrono::steady_clock::now();
        for (int f = 0; f < frames; ++f) aw.move(0.01);
        auto t2 = std::chrono::steady_clock::now();
        double max_diff = 0;
        for (Entity e = 0; e < n; ++e) max_diff = std::max(max_diff, len(aw.position(e) - mw.pos[e]));
        const bool faster = (t2 - t1) < (t1 - t0);
        std::printf("%u entities, %zu archetypes, %d movement frames\n", n, aw.tables(), frames);
        long rows = 0;
        aw.each(kPos | kVel, [&](Archetype& a) { rows += static_cast<long>(a.size()); });
        std::printf("hash-map lookups: %ld; column rows visited: %ld\n", long(frames) * long(mw.vel.size()),
                    long(frames) * rows);
        CHECK(long(frames) * rows == 2000000, "20 x 100000 rows");
        std::printf("max |position difference| = %g; columns faster: %s\n", max_diff, faster ? "yes" : "no");
        CHECK(max_diff == 0.0, "bit-identical positions");
        CHECK(mw.vel.size() == 100000, "half the entities move");
        CHECK(faster, "sequential columns beat hash joins");
        /* Spot check one entity against the closed form. */
        const V2 p = aw.position(13);
        CHECK_CLOSE(p.x, 13.0 + 20 * 0.01, 1e-12, "x after 20 frames");
        CHECK_CLOSE(p.y, 20 * 0.01 * (13 % 7), 1e-12, "y after 20 frames");
    }

    /* ------------------------------------------------------------------ */
    example("8.13", "What a query callback costs");
    {
        double dt = 0.01;
        int calls = 0;
        auto by_value = [dt](Archetype&) { return dt; };
        auto by_ref = [&calls](Archetype&) { ++calls; };
        auto empty = [](Archetype&) {};
        auto empty2 = [](Archetype&) {};
        std::function<void(Archetype&)> erased = by_ref;
        std::printf("sizeof closure: [dt] %zu, [&calls] %zu, [] %zu; std::function %zu\n", sizeof(by_value),
                    sizeof(by_ref), sizeof(empty), sizeof(erased));
        const bool distinct = !std::is_same_v<decltype(empty), decltype(empty2)>;
        std::printf("two identical lambdas have distinct types: %s\n", distinct ? "yes" : "no");
        ArchetypeWorld aw;
        for (Entity e = 0; e < 12; ++e) aw.create(theory_sig(e), V2{}, V2{}, 1);
        aw.each(kPos | kVel, by_ref);
        aw.each(kPos | kVel, erased);
        std::printf("each({P,V}) through the lambda and through std::function: %d calls\n", calls);
        CHECK(sizeof(by_value) == sizeof(double) && sizeof(by_ref) == sizeof(int*), "captures set the size");
        CHECK(sizeof(empty) == 1, "an empty class has size 1");
        CHECK(sizeof(erased) == 32, "libstdc++ std::function is 32 bytes");
        CHECK(distinct && calls == 4, "unique closure types; 2 tables x 2 runs");
        (void)by_value(aw.table_mut(0));
    }

    /* ------------------------------------------------------------------ */
    example("8.14", "add_velocity step by step");
    {
        ArchetypeWorld aw;
        const unsigned sigs[] = { kPos, kPos | kVel, kPos | kVel | kHp, kPos, kPos | kVel, kPos | kHp };
        for (int i = 0; i < 6; ++i) aw.create(sigs[i], V2{ double(i), 0 }, V2{ 1, 0 }, 10 * i);
        std::printf("before add_velocity(0, ...):\n");
        aw.print_tables();
        aw.add_velocity(0, V2{ 0, 1 });
        std::printf("after:\n");
        aw.print_tables();
        aw.print_index();
        std::printf("entity 0 now at (%d,%zu) with position (%.0f, %.0f); entity 3 moved to row %zu\n",
                    aw.where(0).first, aw.where(0).second, aw.position(0).x, aw.position(0).y, aw.where(3).second);
        CHECK(aw.where(0).first == 1 && aw.where(0).second == 2, "appended as row 2 of {P,V}");
        CHECK(aw.where(3).first == 0 && aw.where(3).second == 0, "last row of {P} filled the hole");
        CHECK(aw.table(0).size() == 1 && aw.table(1).size() == 3 && aw.locations_consistent(), "sizes");
        CHECK(aw.position(0).x == 0.0 && aw.migrations() == 1, "position carried over");
    }

    /* ------------------------------------------------------------------ */
    example("8.15", "Forgetting to re-point the moved entity");
    {
        ArchetypeWorld bad;
        bad.repoint = false;
        for (Entity e = 0; e < 4; ++e) bad.create(kPos, V2{}, V2{}, 0);
        bad.add_velocity(0, V2{ 1, 0 });
        std::printf("without the re-point: index consistent: %s (first bad entity: %ld, recorded at row %zu of a "
                    "%zu-row table)\n",
                    bad.locations_consistent() ? "yes" : "no", bad.first_inconsistent(), bad.where(3).second,
                    bad.table(0).size());
        CHECK(!bad.locations_consistent() && bad.first_inconsistent() == 3, "entity 3 lost");

        const Entity n = 200000;
        ArchetypeWorld aw;
        for (Entity e = 0; e < n; ++e) aw.create(theory_sig(e), V2{ double(e), 0 }, V2{ 1, 0 }, 100);
        for (Entity e = 0; e < n; e += 4) aw.add_velocity(e, V2{ 0, 1 });
        std::printf("with it: add_velocity to every 4th of %u entities: %ld migrations, index consistent: %s\n", n,
                    aw.migrations(), aw.locations_consistent() ? "yes" : "no");
        std::size_t with_vel = 0;
        aw.each(kVel, [&](Archetype& a) { with_vel += a.size(); });
        std::printf("entities with a velocity now: %zu\n", with_vel);
        CHECK(aw.migrations() == static_cast<long>(n / 4) && aw.locations_consistent(), "50000 migrations");
        CHECK(with_vel == n / 2 + n / 4, "odd ids plus multiples of 4: 150000");
    }

    /* ------------------------------------------------------------------ */
    example("8.16", "Growth moves every table");
    {
        ArchetypeWorld aw;
        const unsigned sigs[] = { kPos, kPos | kVel, kPos | kHp, kPos | kVel | kHp, kVel, kHp };
        std::printf("tables -> capacity:");
        std::vector<std::size_t> grew_at;
        std::size_t cap = aw.capacity();
        for (unsigned s : sigs) {
            aw.ensure_table(s);
            std::printf(" %zu->%zu", aw.tables(), aw.capacity());
            if (aw.capacity() != cap) grew_at.push_back(aw.tables());
            cap = aw.capacity();
        }
        std::printf("\nreallocated when creating table number:");
        for (std::size_t k : grew_at) std::printf(" %zu", k);
        std::printf("\n");
        CHECK(grew_at == (std::vector<std::size_t>{ 1, 2, 3, 5 }), "libstdc++ doubles: 1, 2, 4, 8");
        CHECK(aw.capacity() == 8, "capacity 8 for 6 tables");
    }

    /* ------------------------------------------------------------------ */
    example("8.17", "Migrating during a query");
    {
        ArchetypeWorld aw;
        for (Entity e = 0; e < 8; ++e) aw.create(kPos, V2{ double(e), 0 }, V2{}, 0);
        aw.ensure_table(kPos | kVel); /* exists up front: no reallocation below */
        std::vector<int> visits(8, 0);
        /* Index-based loops re-read sizes and hold no references across the
         * structural change, so this is defined behaviour, just wrong. */
        for (std::size_t t = 0; t < aw.tables(); ++t) {
            if ((aw.table(t).sig & kPos) != kPos) continue;
            for (std::size_t i = 0; i < aw.table(t).size(); ++i) {
                const Entity e = aw.table(t).ents[i];
                ++visits[e];
                aw.add_velocity(e, V2{ 1, 0 });
            }
        }
        std::printf("visits per entity:");
        int never = 0, once = 0, twice = 0;
        for (Entity e = 0; e < 8; ++e) {
            std::printf(" e%u:%d", e, visits[e]);
            never += visits[e] == 0;
            once += visits[e] == 1;
            twice += visits[e] == 2;
        }
        std::printf("\nnever %d, once %d, twice %d; migrations %ld of 8\n", never, once, twice, aw.migrations());
        CHECK(never == 4 && once == 0 && twice == 4, "e0..e3 twice, e4..e7 never");
        CHECK(aw.migrations() == 4, "only 4 migrated");
    }

    /* ------------------------------------------------------------------ */
    example("8.18", "A command buffer");
    {
        ArchetypeWorld aw;
        for (Entity e = 0; e < 8; ++e) aw.create(kPos, V2{ double(e), 0 }, V2{}, 0);
        aw.ensure_table(kPos | kVel);
        std::vector<int> visits(8, 0);
        std::vector<Entity> commands; /* "add a velocity to e" */
        aw.each(kPos, [&](Archetype& a) {
            for (Entity e : a.ents) {
                ++visits[e];
                commands.push_back(e);
            }
        });
        std::printf("during the query: %zu commands recorded, %ld migrations\n", commands.size(), aw.migrations());
        for (Entity e : commands) aw.add_velocity(e, V2{ 1, 0 });
        int once = 0;
        for (int v : visits) once += v == 1;
        std::printf("after the flush: every entity visited once: %s; migrations %ld; index consistent: %s\n",
                    once == 8 ? "yes" : "no", aw.migrations(), aw.locations_consistent() ? "yes" : "no");
        CHECK(once == 8 && aw.migrations() == 8 && aw.locations_consistent(), "8 visits, 8 migrations");
        CHECK(aw.table(0).size() == 0 && aw.table(1).size() == 8, "all moved");
    }

    /* ------------------------------------------------------------------ */
    example("8.19", "Generational handles");
    {
        using namespace handles;
        Registry reg;
        std::uint32_t h[6];
        for (auto& x : h) x = reg.create();
        const std::uint32_t stale = h[5];
        reg.destroy(h[5]);
        const std::uint32_t fresh = reg.create();
        std::printf("slot 5: old handle 0x%08X, new handle 0x%08X (index %u, generation %u)\n", stale, fresh,
                    index(fresh), generation(fresh));
        std::printf("alive(old) = %s, alive(new) = %s\n", reg.alive(stale) ? "yes" : "no",
                    reg.alive(fresh) ? "yes" : "no");
        std::printf("index bits 24: %u slots; generation bits 8: %u generations\n", kIndexMask + 1u,
                    (0xFFFFFFFFu >> kIndexBits) + 1u);
        CHECK(stale == 5 && fresh == (5u | (1u << 24)) && fresh == 16777221u, "0x01000005");
        CHECK(!reg.alive(stale) && reg.alive(fresh), "stale handle rejected");
        CHECK(kIndexMask + 1u == 16777216u && (0xFFFFFFFFu >> kIndexBits) + 1u == 256u, "2^24 slots, 2^8 gens");
        /* Recycle slot 5 until the 8-bit generation wraps around. */
        std::uint32_t cur = fresh;
        int recycles = 1;
        do {
            reg.destroy(cur);
            cur = reg.create();
            ++recycles;
        } while (!reg.alive(stale) && recycles < 1000);
        std::printf("after %d recycles of slot 5 the old handle is alive again: %s\n", recycles,
                    reg.alive(stale) ? "yes" : "no");
        CHECK(recycles == 256 && reg.alive(stale) && cur == stale, "8-bit generation wraps after 256 reuses");
    }

    /* ------------------------------------------------------------------ */
    example("8.20", "A sparse set");
    {
        SparseSet<V2> positions, velocities;
        for (Entity e = 0; e < 10; ++e) positions.insert(e, V2{ double(e), 0 });
        positions.erase(3);
        std::printf("after erase(3): dense =");
        for (Entity e : positions.entities()) std::printf(" %u", e);
        std::printf("; sparse[9] = %u\n", positions.slot(9));
        velocities.insert(2, V2{ 1, 0 });
        velocities.insert(7, V2{ 0, 1 });
        velocities.insert(3, V2{ 1, 1 });
        /* Join: walk the smaller set, probe the larger one. */
        int moved = 0;
        for (std::size_t i = 0; i < velocities.size(); ++i) {
            const Entity e = velocities.entities()[i];
            if (V2* p = positions.get(e)) {
                *p = *p + *velocities.get(e) * 1.0;
                ++moved;
            }
        }
        std::printf("join of %zu velocities with %zu positions: %ld probes into positions, %d moved\n",
                    velocities.size(), positions.size(), positions.probes(), moved);
        CHECK(positions.entities()[3] == 9 && positions.slot(9) == 3, "last element filled the hole");
        CHECK(positions.size() == 9 && positions.probes() == 3 && moved == 2, "3 probes, entity 3 has no position");
        CHECK(positions.get(7)->y == 1.0 && positions.get(2)->x == 3.0, "joined values");
    }

    /* ------------------------------------------------------------------ */
    example("8.21", "Toggling a component every frame");
    {
        ArchetypeWorld aw;
        SparseSet<V2> vel;
        const Entity n = 1000;
        for (Entity e = 0; e < n; ++e) aw.create(kPos | kHp, V2{}, V2{}, 100);
        const long writes0 = aw.column_writes();
        const int frames = 10;
        long ops = 0;
        for (int f = 0; f < frames; ++f)
            for (Entity e = 0; e < n; e += 4) {
                if (f % 2 == 0) {
                    aw.add_velocity(e, V2{ 1, 0 });
                    vel.insert(e, V2{ 1, 0 });
                } else {
                    aw.remove_velocity(e);
                    vel.erase(e);
                }
                ++ops;
            }
        const long aw_writes = aw.column_writes() - writes0;
        std::printf("%d frames x %u toggles: %ld migrations, %ld column writes (%.2f per toggle)\n", frames,
                    n / 4, aw.migrations(), aw_writes, double(aw_writes) / double(ops));
        std::printf("sparse set: %ld toggles, %ld writes (%.2f per toggle)\n", ops, vel.writes(),
                    double(vel.writes()) / double(ops));
        CHECK(ops == 2500 && aw.migrations() == 2500 && aw.locations_consistent(), "2500 migrations");
        /* Bounds: a migration appends a full row (entity + 2 or 3 columns) and
         * may fill the hole in the old table with a row of the other width
         * ({P,H} <-> {P,V,H}): at least 3 writes, at most 4 + 3 = 7. */
        CHECK(aw_writes >= 3 * ops && aw_writes <= 7 * ops, "between 3 and 7 writes per migration");
        /* Sparse set: insert = 3 writes; erase = 1, or 4 when it fills a hole. */
        CHECK(vel.writes() >= 3 * (ops / 2) + 1 * (ops / 2) && vel.writes() <= 3 * (ops / 2) + 4 * (ops / 2),
              "between 2 and 3.5 writes per toggle");
        CHECK(aw_writes > vel.writes(), "archetype toggles copy more");
    }

    /* ------------------------------------------------------------------ */
    std::printf("\n--- Exercise answers\n");
    {
        /* Ex 8.1: a fourth optional component doubles the sets. */
        long s4 = 0;
        for (unsigned m = 0; m < 16; ++m) ++s4;
        CHECK(s4 == 16, "4 components -> 16 sets");
        /* Ex 8.2: TransformComp with a bool flag after rotation. */
        struct Flagged {
            Vec2 position;
            float rotation = 0.0f;
            bool dirty = false;
        };
        struct FlaggedFirst {
            bool dirty = false;
            Vec2 position;
            float rotation = 0.0f;
        };
        std::printf("Flagged %zu bytes, FlaggedFirst %zu bytes\n", sizeof(Flagged), sizeof(FlaggedFirst));
        CHECK(sizeof(Flagged) == 16 && sizeof(FlaggedFirst) == 16, "13 bytes of fields pad to 16 either way");
        /* Ex 8.3: demo_ecs with damage 5 instead of 6: chest 10 -> 5 -> 0, reaped frame 2. */
        {
            World w;
            Entity chest = w.create_entity();
            w.healths[chest] = { 10 };
            std::size_t r1 = 0, r2 = 0;
            poison_system(w, 5);
            r1 = reap_system(w);
            poison_system(w, 5);
            r2 = reap_system(w);
            CHECK(r1 == 0 && r2 == 1, "hp 0 counts as dead (<= 0)");
        }
        /* Ex 8.4: the movement join from the transform side: 750 finds, 250 hits. */
        {
            long finds = 0, hits = 0;
            for (Entity e = 1; e <= 1000; ++e)
                if (e % 4 != 0) {
                    ++finds;
                    if (e % 3 == 0) ++hits;
                }
            CHECK(finds == 750 && hits == 250, "iterate the larger table: 750 finds");
        }
        /* Ex 8.13: Example 8.11's world plus entity 6 with {P,V}. */
        {
            ArchetypeWorld aw;
            const unsigned sigs[] = { kPos, kPos | kVel, kPos | kVel | kHp, kPos, kPos | kVel, kPos | kHp,
                                      kPos | kVel };
            for (int i = 0; i < 7; ++i) aw.create(sigs[i], V2{}, V2{}, 0);
            CHECK(aw.where(6).first == 1 && aw.where(6).second == 2 && aw.tables() == 4, "e6 -> (1,2)");
        }
        /* Ex 8.14: column traffic of the movement loop, doubles. */
        {
            const long per = 2 * long(sizeof(V2)) + long(sizeof(V2));
            CHECK(per == 48 && per * 100000L * 20L == 96000000L, "48 B per entity, 96 MB in 20 frames");
        }
        /* Ex 8.18: the ninth table. */
        {
            ArchetypeWorld aw;
            for (unsigned s = 1; s <= 9; ++s) aw.ensure_table(s);
            CHECK(aw.capacity() == 16, "capacity 16 after the ninth table");
        }
        /* Ex 8.10: query {H} with n = 600 000. */
        {
            long hcount = 0;
            for (Entity e = 0; e < 600000; ++e) hcount += (theory_sig(e) & kHp) ? 1 : 0;
            CHECK(hcount == 400000, "two thirds have health");
        }
        /* Ex 8.11: signatures with 5 component types: 2^5 - 1 = 31 non-empty. */
        CHECK((1u << 5) - 1u == 31u, "31 possible non-empty archetypes");
        /* Ex 8.16: by-reference structured binding bug. */
        {
            ArchetypeWorld aw;
            for (Entity e = 0; e < 4; ++e) aw.create(kPos, V2{ double(e), 0 }, V2{}, 0);
            aw.add_velocity(1, V2{ 1, 0 });
            CHECK(aw.where(3).second == 1 && aw.locations_consistent(), "entity 3 fills row 1");
        }
        /* Ex 8.22: generational handle with 20 index bits. */
        CHECK((1u << 20) == 1048576u && (0xFFFFFFFFu >> 20) + 1u == 4096u, "20/12 split");
        /* Ex 8.19: 16 entities, migrate all during the query. */
        {
            ArchetypeWorld aw;
            for (Entity e = 0; e < 16; ++e) aw.create(kPos, V2{}, V2{}, 0);
            aw.ensure_table(kPos | kVel);
            int never = 0;
            std::vector<int> visits(16, 0);
            for (std::size_t t = 0; t < aw.tables(); ++t)
                for (std::size_t i = 0; i < aw.table(t).size(); ++i) {
                    const Entity e = aw.table(t).ents[i];
                    ++visits[e];
                    aw.add_velocity(e, V2{});
                }
            for (int v : visits) never += v == 0;
            CHECK(never == 8 && aw.migrations() == 8, "half are skipped");
        }
        /* Ex 8.23: sparse-set erase of the last element writes only the sparse slot. */
        {
            SparseSet<int> s;
            s.insert(4, 1);
            const long w0 = s.writes();
            s.erase(4);
            CHECK(s.writes() - w0 == 1 && s.size() == 0, "erase(last) is one write");
        }
    }

    return book_finish(8);
}
