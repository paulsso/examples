/* ============================================================================
 * ch10.cpp - the worked examples of Chapter 10, "Events and Input".
 *
 * Every number and every output the chapter quotes is printed here and
 * checked against an independent value. The course's own code (EventBus,
 * Event, EventType, Action, demo_events_and_input) comes from main.cpp;
 * the course's original EventBus, whose dispatch() the chapter takes apart,
 * is copied below as first_version::EventBus (main.cpp now has the fixed
 * one); the safer, double-buffered bus with RAII subscriptions is written
 * below in namespace bk, following theory_examples.cpp.
 *
 * Build (as `make book-check CH=10` does):
 *   g++ -std=c++20 -Wall -Wextra -pedantic -O1 -g -pthread \
 *       -fsanitize=address,undefined -fno-sanitize-recover=undefined \
 *       -Ibook/examples -o ch10 book/examples/ch10.cpp
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.cpp"
#undef main

#include <bitset>
#include <cstdlib>
#include <deque>
#include <map>
#include <new>
#include <set>
#include <sstream>
#include <type_traits>
#include <typeindex>
#include <typeinfo>
#include <variant>

/* ---------------------------------------------------------------------------
 * Counting heap allocations. Replacing the global operator new is allowed
 * (C++20 [replacement.functions]); the counter lets the examples state how
 * often std::function allocates. The raw helpers are kept out of line so
 * that GCC does not pair an inlined malloc with free and warn.
 * ------------------------------------------------------------------------- */
static long g_allocations = 0;
[[gnu::noinline]] static void* raw_alloc(std::size_t n) { return std::malloc(n ? n : 1); }
[[gnu::noinline]] static void raw_free(void* p) noexcept { std::free(p); }
void* operator new(std::size_t n)
{
    ++g_allocations;
    if (void* p = raw_alloc(n)) return p;
    throw std::bad_alloc();
}
void* operator new[](std::size_t n) { return ::operator new(n); }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept
{
    ++g_allocations;
    return raw_alloc(n);
}
void* operator new[](std::size_t n, const std::nothrow_t& t) noexcept { return ::operator new(n, t); }
void operator delete(void* p) noexcept { raw_free(p); }
void operator delete(void* p, std::size_t) noexcept { raw_free(p); }
void operator delete[](void* p) noexcept { raw_free(p); }
void operator delete[](void* p, std::size_t) noexcept { raw_free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { raw_free(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { raw_free(p); }

/* Runs f() and returns how many operator new calls it made. */
template <typename F>
static long allocations_in(F&& f)
{
    const long before = g_allocations;
    f();
    return g_allocations - before;
}

/* ===========================================================================
 * The course's first EventBus, copied verbatim from the original main.cpp.
 * Its dispatch() drains the queue until it is empty (a cycle never returns,
 * 10.2.2) and walks the handler vector with a range-for (a handler that
 * subscribes may invalidate it, 10.3.2). main.cpp now fixes both.
 * ========================================================================= */
namespace first_version {
class EventBus {
public:
    using Handler = std::function<void(const Event&)>;

    void subscribe(EventType type, Handler handler)
    {
        subscribers_[type].push_back(std::move(handler));
    }

    void publish(const Event& event)
    {
        queue_.push(event);
    }

    void dispatch()
    {
        while (!queue_.empty()) {
            Event event = queue_.front();
            queue_.pop();
            auto it = subscribers_.find(event.type);
            if (it == subscribers_.end()) continue;
            for (const Handler& handler : it->second) {
                handler(event);
            }
        }
    }

private:
    std::unordered_map<EventType, std::vector<Handler>> subscribers_;
    std::queue<Event> queue_;
};
} // namespace first_version

namespace bk {

/* ===========================================================================
 * Per-type events (10.1.3 onwards).
 * ========================================================================= */
struct KeyPressed {
    char key;
};
struct Damaged {
    int entity, amount;
};
struct PickedUp {
    int item;
};
struct Ping {
    int hop;
};
struct Pong {
    int hop;
};

/* ===========================================================================
 * An immediate bus: publish() calls every handler at once (10.2).
 * ========================================================================= */
class ImmediateBus {
public:
    using Handler = std::function<void(const Event&)>;
    void subscribe(EventType t, Handler h) { subscribers_[t].push_back(std::move(h)); }
    void publish(const Event& e)
    {
        auto it = subscribers_.find(e.type);
        if (it == subscribers_.end()) return;
        std::vector<Handler>& list = it->second;
        for (std::size_t i = 0; i < list.size(); ++i) list[i](e);
    }

private:
    std::unordered_map<EventType, std::vector<Handler>> subscribers_;
};

/* ===========================================================================
 * A course-style bus plus token-based unsubscription (10.3.1).
 * ========================================================================= */
class TokenBus {
public:
    using Handler = std::function<void(const Event&)>;
    std::size_t subscribe(EventType t, Handler h)
    {
        const std::size_t id = next_id_++;
        subscribers_[t].push_back({ id, std::move(h) });
        return id;
    }
    void unsubscribe(EventType t, std::size_t id)
    {
        auto& v = subscribers_[t];
        v.erase(std::remove_if(v.begin(), v.end(), [id](const Entry& e) { return e.id == id; }), v.end());
    }
    std::size_t handler_count(EventType t) const
    {
        auto it = subscribers_.find(t);
        return it == subscribers_.end() ? 0 : it->second.size();
    }
    void publish(const Event& e) { queue_.push_back(e); }
    void dispatch()
    {
        std::vector<Event> now;
        now.swap(queue_);
        for (const Event& e : now) {
            auto it = subscribers_.find(e.type);
            if (it == subscribers_.end()) continue;
            for (std::size_t i = 0; i < it->second.size(); ++i) it->second[i].fn(e);
        }
    }

private:
    struct Entry {
        std::size_t id;
        Handler fn;
    };
    std::unordered_map<EventType, std::vector<Entry>> subscribers_;
    std::vector<Event> queue_;
    std::size_t next_id_ = 1;
};

/* ===========================================================================
 * The book's bus: typed events, double-buffered queue, RAII subscriptions,
 * mark-dead + compaction. As theory_examples.cpp, whose first version
 * needed one correction (it now has it): deliver() holds a reference to
 * the handler vector, not a map iterator, because a handler that subscribes to a new event type may rehash the
 * map, which invalidates iterators but not references (C++20 [unord.req]).
 * ========================================================================= */
class EventBus {
public:
    class Subscription {
    public:
        Subscription() = default;
        Subscription(EventBus* bus, std::type_index t, std::size_t id) : bus_(bus), type_(t), id_(id) {}
        Subscription(Subscription&& o) noexcept : bus_(o.bus_), type_(o.type_), id_(o.id_) { o.bus_ = nullptr; }
        Subscription& operator=(Subscription&& o) noexcept
        {
            if (this == &o) return *this; // self-move guard (Exercise 10.15)
            reset();
            bus_ = o.bus_;
            type_ = o.type_;
            id_ = o.id_;
            o.bus_ = nullptr;
            return *this;
        }
        Subscription(const Subscription&) = delete;
        Subscription& operator=(const Subscription&) = delete;
        ~Subscription() { reset(); }
        void reset()
        {
            if (bus_) bus_->unsubscribe(type_, id_);
            bus_ = nullptr;
        }
        bool active() const { return bus_ != nullptr; }

    private:
        EventBus* bus_ = nullptr;
        std::type_index type_ = typeid(void);
        std::size_t id_ = 0;
    };

    template <typename E>
    [[nodiscard]] Subscription subscribe(std::function<void(const E&)> fn, int priority = 0)
    {
        const std::size_t id = next_id_++;
        std::vector<Handler>& list = handlers_[typeid(E)];
        Handler h{ id, priority, true, [f = std::move(fn)](const void* e) { f(*static_cast<const E*>(e)); } };
        // Stable priority order: insert after every handler of equal or
        // lower priority value, so equal priorities keep subscription order.
        auto pos = std::upper_bound(list.begin(), list.end(), priority,
                                    [](int p, const Handler& x) { return p < x.priority; });
        if (delivering_) list.push_back(std::move(h)); // never shift during a loop
        else list.insert(pos, std::move(h));
        return Subscription(this, typeid(E), id);
    }

    /* Deferred: queued for the NEXT dispatch(), even from inside a handler. */
    template <typename E>
    void publish(E event)
    {
        pending_.push_back([this, ev = std::move(event)] { deliver(typeid(E), &ev); });
    }

    std::size_t dispatch()
    {
        std::vector<std::function<void()>> now;
        now.swap(pending_); // double buffer: new events wait a frame
        for (auto& d : now) d();
        compact();
        return now.size();
    }

    std::size_t live_handlers() const
    {
        std::size_t n = 0;
        for (const auto& [t, v] : handlers_)
            for (const auto& h : v) n += h.alive;
        return n;
    }
    std::size_t stored_handlers() const
    {
        std::size_t n = 0;
        for (const auto& [t, v] : handlers_) n += v.size();
        return n;
    }

private:
    struct Handler {
        std::size_t id;
        int priority;
        bool alive;
        std::function<void(const void*)> fn;
    };

    void deliver(std::type_index t, const void* e)
    {
        auto it = handlers_.find(t);
        if (it == handlers_.end()) return;
        std::vector<Handler>& list = it->second; // a reference survives a rehash
        ++delivering_;
        // Index loop + copy: handlers may subscribe or unsubscribe while we run.
        for (std::size_t i = 0; i < list.size(); ++i) {
            if (!list[i].alive) continue;
            auto fn = list[i].fn;
            fn(e);
        }
        --delivering_;
    }
    void unsubscribe(std::type_index t, std::size_t id)
    {
        for (auto& h : handlers_[t])
            if (h.id == id) h.alive = false;
    }
    void compact()
    {
        for (auto& [t, v] : handlers_) {
            v.erase(std::remove_if(v.begin(), v.end(), [](const Handler& h) { return !h.alive; }), v.end());
            // Handlers appended during delivery go back to their priority place.
            auto by_priority = [](const Handler& x, const Handler& y) { return x.priority < y.priority; };
            if (!std::is_sorted(v.begin(), v.end(), by_priority)) std::stable_sort(v.begin(), v.end(), by_priority);
        }
    }

    std::unordered_map<std::type_index, std::vector<Handler>> handlers_;
    std::vector<std::function<void()>> pending_;
    std::size_t next_id_ = 1;
    int delivering_ = 0;
};

/* ===========================================================================
 * Input (10.4).
 * ========================================================================= */
enum class Device : std::uint8_t { Keyboard, Gamepad };
struct Binding {
    Device device;
    int code;
    bool operator==(const Binding&) const = default;
};
struct BindingHash {
    std::size_t operator()(const Binding& b) const noexcept
    {
        return std::hash<int>{}(b.code * 2 + static_cast<int>(b.device));
    }
};
constexpr int kPadA = 0, kPadX = 2, kPadLeft = 13, kPadRight = 14;

class InputMap {
public:
    void bind(Device d, int code, Action a) { table_[{ d, code }] = a; }
    void unbind(Device d, int code) { table_.erase({ d, code }); }
    const Action* lookup(Device d, int code) const
    {
        auto it = table_.find({ d, code });
        return it == table_.end() ? nullptr : &it->second;
    }
    /* Keyboard keys bound to an action, sorted so the UI text is stable. */
    std::string keys_for(Action a) const
    {
        std::string keys;
        for (const auto& [b, act] : table_)
            if (act == a && b.device == Device::Keyboard) keys += static_cast<char>(b.code);
        std::sort(keys.begin(), keys.end());
        return keys;
    }
    std::size_t size() const { return table_.size(); }

private:
    std::unordered_map<Binding, Action, BindingHash> table_;
};

constexpr std::size_t kActions = 4;
using ActionSet = std::bitset<kActions>;
inline std::size_t bit(Action a) { return static_cast<std::size_t>(a); }

struct InputState {
    ActionSet prev, curr;
    void next_frame(ActionSet now)
    {
        prev = curr;
        curr = now;
    }
    bool held(Action a) const { return curr[bit(a)]; }
    bool pressed(Action a) const { return curr[bit(a)] && !prev[bit(a)]; }
    bool released(Action a) const { return !curr[bit(a)] && prev[bit(a)]; }
};

} // namespace bk

/* ---------------------------------------------------------------------------
 * Helpers.
 * ------------------------------------------------------------------------- */
static std::string capture(void (*fn)())
{
    std::ostringstream out;
    std::streambuf* old = std::cout.rdbuf(out.rdbuf());
    fn();
    std::cout.rdbuf(old);
    return out.str();
}

static std::vector<std::string> split_lines(const std::string& s)
{
    std::vector<std::string> lines;
    std::istringstream in(s);
    for (std::string line; std::getline(in, line);) lines.push_back(line);
    return lines;
}

static int count_substr(const std::string& s, const std::string& what)
{
    int n = 0;
    for (std::size_t p = s.find(what); p != std::string::npos; p = s.find(what, p + 1)) ++n;
    return n;
}

static void log_damage(const Event& e)
{
    std::printf("  [log]   entity %d took %d\n", e.a, e.b);
}

struct Hud {
    int flashes = 0;
    void on_damage(const Event& e)
    {
        ++flashes;
        std::printf("  [hud]   flash #%d (-%d hp)\n", flashes, e.b);
    }
};

/* 10.2.1: a world whose damage system keeps a cached team total. */
struct TeamWorld {
    std::vector<int> hp;
    int team_total = 0;
    int sum() const { return std::accumulate(hp.begin(), hp.end(), 0); }
};

template <typename Publish>
static void damage_all(TeamWorld& w, int amount, Publish publish)
{
    for (std::size_t i = 0; i < w.hp.size(); ++i) {
        w.hp[i] -= amount;
        publish(Event{ EventType::EntityDamaged, static_cast<int>(i), amount });
    }
    w.team_total = w.sum(); // the invariant team_total == sum(hp) holds again
}

static int violations_immediate(int entities)
{
    TeamWorld w;
    w.hp.assign(static_cast<std::size_t>(entities), 100);
    w.team_total = w.sum();
    bk::ImmediateBus bus;
    int violations = 0;
    bus.subscribe(EventType::EntityDamaged, [&](const Event&) { violations += (w.team_total != w.sum()); });
    damage_all(w, 10, [&](const Event& e) { bus.publish(e); });
    return violations;
}

static int violations_deferred(int entities)
{
    TeamWorld w;
    w.hp.assign(static_cast<std::size_t>(entities), 100);
    w.team_total = w.sum();
    EventBus bus;
    int violations = 0;
    bus.subscribe(EventType::EntityDamaged, [&](const Event&) { violations += (w.team_total != w.sum()); });
    damage_all(w, 10, [&](const Event& e) { bus.publish(e); });
    bus.dispatch();
    return violations;
}

/* The order an unordered_map visits entity ids when the keys are the
 * entities' addresses. Even ids live in one pool, odd ids in another. */
static std::string pointer_key_order(std::uintptr_t pool_a, std::uintptr_t pool_b)
{
    std::unordered_map<std::uintptr_t, int> by_address;
    int id = 0;
    for (std::uintptr_t i = 0; i < 4; ++i) {
        by_address[pool_a + 64 * i] = id++;
        by_address[pool_b + 64 * i] = id++;
    }
    std::string s;
    for (const auto& [addr, ent] : by_address) s += std::to_string(ent) + " ";
    return s;
}

/* 10.4.1: translate a keystroke string with the course's binding table. */
static std::string translate(const std::unordered_map<char, Action>& bindings, const std::string& keys,
                             int* bound, int* unbound)
{
    std::string out;
    *bound = *unbound = 0;
    for (char key : keys) {
        auto it = bindings.find(key);
        if (it != bindings.end()) {
            out += std::string(action_name(it->second)) + " ";
            ++*bound;
        } else {
            out += std::string("(unbound:'") + key + "') ";
            ++*unbound;
        }
    }
    return out;
}

/* 10.4.2: a fixed-step loop fed by frames of 1, 0 and 3 steps. */
struct JumpResult {
    int jumps;
    std::string per_step;
};
static JumpResult run_jumps(bool latched)
{
    const int steps_in_frame[] = { 1, 0, 3, 1 };
    const bool tap_in_frame[] = { false, true, true, false }; // a press-and-release inside the frame
    JumpResult r{ 0, "" };
    int pending = 0; // presses seen but not yet consumed by a step
    for (int f = 0; f < 4; ++f) {
        const bool tapped = tap_in_frame[f];
        if (tapped) ++pending;
        for (int s = 0; s < steps_in_frame[f]; ++s) {
            bool jump;
            if (latched) {
                jump = pending > 0;
                if (jump) --pending;
            } else {
                jump = tapped; // polls this frame's edge on every step
            }
            r.jumps += jump;
            r.per_step += jump ? "J" : ".";
        }
        r.per_step += "|";
    }
    return r;
}

/* 10.4.2: a tiny deterministic simulation driven by recorded actions. */
struct Runner {
    int x = 0, y = 0, vy = 0, shots = 0;
    void step(bk::ActionSet a)
    {
        if (a[bk::bit(Action::MoveLeft)]) --x;
        if (a[bk::bit(Action::MoveRight)]) ++x;
        if (a[bk::bit(Action::Jump)] && y == 0) vy = 3;
        if (a[bk::bit(Action::Fire)]) ++shots;
        y += vy;
        if (y > 0) --vy;
        if (y <= 0) {
            y = 0;
            vy = 0;
        }
    }
    std::uint32_t checksum() const
    {
        std::uint32_t h = 2166136261u; // FNV-1a over the four fields
        for (int v : { x, y, vy, shots }) {
            h ^= static_cast<std::uint32_t>(v);
            h *= 16777619u;
        }
        return h;
    }
};

int main()
{
    using bk::EventBus;

    /* ===================================================================== */
    example("10.1", "Combat publishes, three systems listen");
    {
        const std::string out = capture(demo_events_and_input);
        const auto lines = split_lines(out);
        for (std::size_t i = 0; i + 1 < lines.size(); ++i) std::printf("%s\n", lines[i].c_str());
        CHECK(lines.size() == 7, "demo prints 7 lines (got %zu)", lines.size());
        const auto nothing = out.find("nothing has run yet");
        CHECK(nothing != std::string::npos && nothing < out.find("[audio]"), "no handler ran before dispatch()");
        CHECK(count_substr(out, "  [") == 3, "three handler lines");
        CHECK(count_substr(out, "queued ") == 2, "two events queued");
    }

    /* ===================================================================== */
    example("10.2", "A scoped enumeration and a tagged record");
    {
        constexpr bool converts = std::is_convertible_v<EventType, int>;
        constexpr bool is_int = std::is_same_v<std::underlying_type_t<EventType>, int>;
        const int code = static_cast<int>(EventType::ItemPickedUp);
        std::printf("EventType converts implicitly to int: %s\n", converts ? "yes" : "no");
        std::printf("underlying type is int: %s\n", is_int ? "yes" : "no");
        std::printf("static_cast<int>(EventType::ItemPickedUp) = %d\n", code);
        std::printf("event_type_name(EventType::EntityDamaged) = %s\n", event_type_name(EventType::EntityDamaged));
        std::printf("sizeof(Event) = %zu, alignof(Event) = %zu\n", sizeof(Event), alignof(Event));
        CHECK(!converts, "scoped enum does not convert");
        CHECK(is_int, "scoped enum defaults to int");
        CHECK(code == 2, "third enumerator is 2");
        CHECK(std::string(event_type_name(EventType::EntityDamaged)) == "EntityDamaged", "name");
        CHECK(sizeof(Event) == 3 * sizeof(int), "Event is three ints");
        CHECK(alignof(Event) == alignof(int), "Event aligned as int");
    }

    /* ===================================================================== */
    example("10.3", "One handler type, three kinds of callable");
    {
        ::EventBus bus;
        Hud hud;
        int lambda_calls = 0;
        bus.subscribe(EventType::EntityDamaged, log_damage);                                // free function
        bus.subscribe(EventType::EntityDamaged, [&lambda_calls](const Event&) { ++lambda_calls; }); // lambda
        bus.subscribe(EventType::EntityDamaged, std::bind_front(&Hud::on_damage, &hud));   // member function
        bus.publish({ EventType::EntityDamaged, 42, 12 });
        bus.publish({ EventType::EntityDamaged, 7, 3 });
        bus.dispatch();
        std::printf("lambda calls %d, hud flashes %d\n", lambda_calls, hud.flashes);
        CHECK(lambda_calls == 2 && hud.flashes == 2, "each handler ran once per event");
    }

    /* ===================================================================== */
    example("10.4", "What std::function costs");
    {
        using Handler = ::EventBus::Handler;
        int a = 0, b = 0, c = 0;
        auto by_ref1 = [&a](const Event&) { ++a; };
        auto by_ref2 = [&a, &b](const Event&) { ++a, ++b; };
        auto by_ref3 = [&a, &b, &c](const Event&) { ++a, ++b, ++c; };
        auto by_str = [s = std::string("hit")](const Event&) { (void)s.size(); };
        auto store = [](auto f) { return allocations_in([&] { Handler h = f; }); };
        const long n0 = allocations_in([] { Handler h = [](const Event&) {}; });
        const long n1 = store(by_ref1), n2 = store(by_ref2), n3 = store(by_ref3), ns = store(by_str);
        std::printf("sizeof(std::function<void(const Event&)>) = %zu\n", sizeof(Handler));
        std::printf("capture        closure size  heap allocations\n");
        std::printf("nothing        %2zu            %ld\n", sizeof([](const Event&) {}), n0);
        std::printf("1 reference    %2zu            %ld\n", sizeof(by_ref1), n1);
        std::printf("2 references   %2zu            %ld\n", sizeof(by_ref2), n2);
        std::printf("3 references   %2zu            %ld\n", sizeof(by_ref3), n3);
        std::printf("std::string    %2zu            %ld\n", sizeof(by_str), ns);
        const long copies = allocations_in([&] {
            Handler h = by_ref3;
            Handler h2 = h;
        });
        std::printf("store + copy of the 3-reference closure: %ld allocations\n", copies);
        CHECK(sizeof(Handler) == 4 * sizeof(void*), "32 bytes: 16 storage + 2 pointers");
        // Independent rule (libstdc++): stored in place iff trivially copyable and <= 16 bytes.
        auto predicted = [](auto f) {
            using F = decltype(f);
            return (std::is_trivially_copyable_v<F> && sizeof(F) <= 16) ? 0L : 1L;
        };
        CHECK(n0 == 0 && n0 == predicted([](const Event&) {}), "empty closure in place");
        CHECK(n1 == predicted(by_ref1) && n1 == 0, "8-byte closure in place");
        CHECK(n2 == predicted(by_ref2) && n2 == 0, "16-byte closure in place");
        CHECK(n3 == predicted(by_ref3) && n3 == 1, "24-byte closure on the heap");
        CHECK(ns >= 1 && predicted(by_str) == 1, "string closure on the heap (plus the string's own)");
        CHECK(ns == 1, "SSO string: one allocation, for the closure");
        CHECK(sizeof(by_ref1) == 8 && sizeof(by_ref2) == 16 && sizeof(by_ref3) == 24, "closure sizes");
        CHECK(copies == 2, "each copy allocates again");
    }

    /* ===================================================================== */
    example("10.5", "One variant instead of two ints");
    {
        using AnyEvent = std::variant<bk::KeyPressed, bk::Damaged, bk::PickedUp>;
        struct Describe {
            std::string operator()(const bk::KeyPressed& k) const { return std::string("key '") + k.key + "'"; }
            std::string operator()(const bk::Damaged& d) const
            {
                return "entity " + std::to_string(d.entity) + " took " + std::to_string(d.amount);
            }
            std::string operator()(const bk::PickedUp& p) const { return "item " + std::to_string(p.item); }
        };
        const std::vector<AnyEvent> events = { bk::Damaged{ 42, 12 }, bk::PickedUp{ 7 }, bk::KeyPressed{ 'w' } };
        for (const AnyEvent& e : events)
            std::printf("index %zu: %s\n", e.index(), std::visit(Describe{}, e).c_str());
        std::printf("sizeof: KeyPressed %zu, Damaged %zu, PickedUp %zu, variant %zu\n", sizeof(bk::KeyPressed),
                    sizeof(bk::Damaged), sizeof(bk::PickedUp), sizeof(AnyEvent));
        const std::size_t largest = std::max({ sizeof(bk::KeyPressed), sizeof(bk::Damaged), sizeof(bk::PickedUp) });
        const std::size_t align = alignof(AnyEvent);
        const std::size_t expect = (largest + 1 + align - 1) / align * align; // storage + 1-byte index, padded
        CHECK(sizeof(AnyEvent) == expect && expect == 12, "variant = 8 bytes storage + index, padded to 12");
        CHECK(events[0].index() == 1 && events[2].index() == 0, "indices follow the alternative list");
        CHECK(std::get<bk::Damaged>(events[0]).amount == 12, "payload kept");
    }

    /* ===================================================================== */
    example("10.6", "Routing by type with std::type_index");
    {
        EventBus bus;
        int damage_total = 0, items = 0;
        auto s1 = bus.subscribe<bk::Damaged>([&](const bk::Damaged& d) { damage_total += d.amount; });
        auto s2 = bus.subscribe<bk::Damaged>([&](const bk::Damaged& d) { damage_total += d.amount; });
        auto s3 = bus.subscribe<bk::PickedUp>([&](const bk::PickedUp&) { ++items; });
        bus.publish(bk::Damaged{ 42, 12 });
        bus.publish(bk::PickedUp{ 7 });
        bus.publish(bk::Damaged{ 9, 5 });
        const std::size_t delivered = bus.dispatch();
        const bool distinct = std::type_index(typeid(bk::Damaged)) != std::type_index(typeid(bk::PickedUp));
        std::printf("events dispatched %zu, damage seen %d (two listeners), items %d\n", delivered, damage_total,
                    items);
        std::printf("type_index(Damaged) != type_index(PickedUp): %s\n", distinct ? "true" : "false");
        CHECK(delivered == 3, "three events");
        CHECK(damage_total == 2 * (12 + 5), "two listeners each saw 17");
        CHECK(items == 1 && distinct, "one item, distinct keys");
    }

    /* ===================================================================== */
    example("10.7", "Immediate dispatch sees a half-finished update");
    {
        const int imm = violations_immediate(3), def = violations_deferred(3);
        std::printf("3 entities, 10 damage each; handler checks team_total == sum(hp)\n");
        std::printf("immediate dispatch: invariant broken in %d of 3 calls\n", imm);
        std::printf("deferred dispatch:  invariant broken in %d of 3 calls\n", def);
        CHECK(imm == 3, "every immediate call ran mid-update");
        CHECK(def == 0, "deferred calls run after the update");
    }

    /* ===================================================================== */
    example("10.8", "The first queue: publish now, run later");
    {
        first_version::EventBus bus;
        std::vector<std::string> trace;
        bus.subscribe(EventType::ItemPickedUp, [&](const Event& e) {
            trace.push_back("quest(item " + std::to_string(e.a) + ")");
            bus.publish({ EventType::KeyPressed, 'q', 0 }); // a follow-up event
        });
        bus.subscribe(EventType::KeyPressed, [&](const Event& e) {
            trace.push_back(std::string("ui(key ") + static_cast<char>(e.a) + ")");
        });
        bus.publish({ EventType::ItemPickedUp, 7, 0 });
        bus.publish({ EventType::ItemPickedUp, 8, 0 });
        const std::size_t before = trace.size();
        bus.dispatch();
        std::printf("handler calls before dispatch(): %zu\n", before);
        std::printf("order inside one dispatch():");
        for (const auto& t : trace) std::printf(" %s", t.c_str());
        std::printf("\n");
        CHECK(before == 0, "nothing ran at publish time");
        CHECK(trace.size() == 4, "4 calls");
        CHECK(trace[0] == "quest(item 7)" && trace[1] == "quest(item 8)" && trace[2] == "ui(key q)",
              "FIFO: follow-ups queue behind the earlier events, same dispatch");
    }

    /* ===================================================================== */
    example("10.9", "An immediate cycle is recursion");
    {
        bk::ImmediateBus bus;
        int depth = 0, max_depth = 0, hops = 0;
        const int cap = 1000; // a guard so the demonstration terminates
        auto relay = [&](EventType next) {
            return [&, next](const Event& e) {
                ++depth;
                max_depth = std::max(max_depth, depth);
                ++hops;
                if (e.a + 1 < cap) bus.publish({ next, e.a + 1, 0 });
                --depth;
            };
        };
        bus.subscribe(EventType::KeyPressed, relay(EventType::ItemPickedUp));   // "Ping"
        bus.subscribe(EventType::ItemPickedUp, relay(EventType::KeyPressed));   // "Pong"
        bus.publish({ EventType::KeyPressed, 0, 0 });
        std::printf("hops inside one publish(): %d, deepest nesting: %d handler frames\n", hops, max_depth);
        CHECK(hops == cap && max_depth == cap, "each hop is one more nested call");
    }

    /* ===================================================================== */
    example("10.10", "The first dispatch() drains a cycle in one frame");
    {
        first_version::EventBus bus;
        int hops = 0;
        const int cap = 1000;
        bus.subscribe(EventType::KeyPressed, [&](const Event& e) {
            ++hops;
            if (e.a + 1 < cap) bus.publish({ EventType::ItemPickedUp, e.a + 1, 0 });
        });
        bus.subscribe(EventType::ItemPickedUp, [&](const Event& e) {
            ++hops;
            if (e.a + 1 < cap) bus.publish({ EventType::KeyPressed, e.a + 1, 0 });
        });
        bus.publish({ EventType::KeyPressed, 0, 0 });
        bus.dispatch();
        std::printf("events delivered by one dispatch() call: %d (it returned only because the handlers stopped)\n",
                    hops);
        CHECK(hops == cap, "all hops in a single frame");

        // The same cycle on the course's current (double-buffered) EventBus.
        ::EventBus course;
        int calls = 0;
        course.subscribe(EventType::KeyPressed, [&](const Event& e) {
            ++calls;
            course.publish({ EventType::ItemPickedUp, e.a + 1, 0 });
        });
        course.subscribe(EventType::ItemPickedUp, [&](const Event& e) {
            ++calls;
            course.publish({ EventType::KeyPressed, e.a + 1, 0 });
        });
        course.publish({ EventType::KeyPressed, 0, 0 });
        std::string per_call;
        for (int f = 0; f < 5; ++f) {
            const int before = calls;
            course.dispatch();
            per_call += " " + std::to_string(calls - before);
        }
        std::printf("the course's dispatch() now, same cycle without a cap, events per call:%s\n", per_call.c_str());
        CHECK(per_call == " 1 1 1 1 1", "one hop per dispatch() in main.cpp");
    }

    /* ===================================================================== */
    example("10.11", "Double buffering inserts one frame of delay");
    {
        EventBus bus;
        std::vector<std::size_t> per_frame;
        std::string hops_seen;
        auto s1 = bus.subscribe<bk::Ping>([&](const bk::Ping& p) {
            hops_seen += std::to_string(p.hop) + " ";
            bus.publish(bk::Pong{ p.hop + 1 });
        });
        auto s2 = bus.subscribe<bk::Pong>([&](const bk::Pong& p) {
            hops_seen += std::to_string(p.hop) + " ";
            bus.publish(bk::Ping{ p.hop + 1 });
        });
        bus.publish(bk::Ping{ 0 });
        for (int f = 0; f < 5; ++f) per_frame.push_back(bus.dispatch());
        std::printf("Ping<->Pong cycle, events delivered per frame:");
        for (auto k : per_frame) std::printf(" %zu", k);
        std::printf("\nhop number seen in frames 0..4: %s\n", hops_seen.c_str());
        CHECK(std::all_of(per_frame.begin(), per_frame.end(), [](std::size_t k) { return k == 1; }), "1 per frame");
        CHECK(hops_seen == "0 1 2 3 4 ", "hop n is delivered in frame n");
    }

    /* ===================================================================== */
    example("10.12", "Subscription order and priorities");
    {
        EventBus bus;
        std::string plain, prio;
        {
            auto a = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { plain += "audio "; });
            auto p = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { plain += "physics "; });
            bus.publish(bk::Damaged{ 1, 1 });
            bus.dispatch();
        }
        bus.dispatch(); // compacts the two dead handlers
        auto a = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { prio += "audio "; }, 10);
        auto u = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { prio += "ui "; }, 10);
        auto p = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { prio += "physics "; }, 0);
        bus.publish(bk::Damaged{ 1, 1 });
        bus.dispatch();
        std::printf("subscription order only:          %s\n", plain.c_str());
        std::printf("priorities physics 0, audio/ui 10: %s\n", prio.c_str());
        CHECK(plain == "audio physics ", "plain order = subscription order");
        CHECK(prio == "physics audio ui ", "lower value first, ties keep subscription order");
    }

    /* ===================================================================== */
    example("10.13", "Iteration order and replay");
    {
        // Value keys: the order is a function of the inserted values only.
        auto enum_order = [] {
            std::unordered_map<EventType, int> m;
            m[EventType::KeyPressed] = 0;
            m[EventType::EntityDamaged] = 1;
            m[EventType::ItemPickedUp] = 2;
            std::string s;
            for (const auto& [t, v] : m) s += std::string(event_type_name(t)) + " ";
            return s;
        };
        const std::string e1 = enum_order(), e2 = enum_order();
        // Address keys: the same 8 entities, two runs with the second pool mapped elsewhere.
        const std::string run1 = pointer_key_order(0x55d0a000, 0x7f3a2000);
        const std::string run2 = pointer_key_order(0x55d0a000, 0x7f3a3000);
        std::map<int, int> by_id;
        for (int i = 0; i < 8; ++i) by_id[i] = i;
        std::string sorted;
        for (const auto& [id, v] : by_id) sorted += std::to_string(id) + " ";
        int probe = 0;
        const bool identity = std::hash<int*>{}(&probe) == reinterpret_cast<std::uintptr_t>(&probe);
        std::printf("EventType keys, run 1: %s\n", e1.c_str());
        std::printf("EventType keys, run 2: %s\n", e2.c_str());
        std::printf("address keys,   run 1: %s\n", run1.c_str());
        std::printf("address keys,   run 2: %s\n", run2.c_str());
        std::printf("std::map by id, any run: %s\n", sorted.c_str());
        std::printf("std::hash<T*> is the address itself: %s\n", identity ? "yes" : "no");
        CHECK(e1 == e2, "value keys: same order");
        CHECK(run1 != run2, "address keys: order depends on where the pools are");
        CHECK(sorted == "0 1 2 3 4 5 6 7 ", "ordered map");
        CHECK(identity, "libstdc++ pointer hash is the identity");
    }

    /* ===================================================================== */
    example("10.14", "A handler outlives its panel");
    {
        struct HealthPanel {
            int flashes = 0;
            explicit HealthPanel(bk::TokenBus& bus)
            {
                bus.subscribe(EventType::EntityDamaged, [this](const Event&) { ++flashes; });
            }
        };
        bk::TokenBus bus;
        {
            HealthPanel panel(bus);
            bus.publish({ EventType::EntityDamaged, 1, 5 });
            bus.dispatch();
            std::printf("panel open:   flashes %d, handlers %zu\n", panel.flashes, bus.handler_count(EventType::EntityDamaged));
            CHECK(panel.flashes == 1, "panel saw the event");
        }
        const std::size_t left = bus.handler_count(EventType::EntityDamaged);
        std::printf("panel closed: handlers %zu (still holding the old this)\n", left);
        CHECK(left == 1, "the edge outlived the node");
        // Publishing EntityDamaged now and dispatching would write through a
        // dangling this: ASan reports stack-use-after-scope. Not executed.
    }

    /* ===================================================================== */
    example("10.15", "Unsubscribing by token, and the copy that breaks it");
    {
        struct TokenPanel {
            bk::TokenBus* bus;
            std::size_t token;
            int flashes = 0;
            explicit TokenPanel(bk::TokenBus& b) : bus(&b)
            {
                token = b.subscribe(EventType::EntityDamaged, [this](const Event&) { ++flashes; });
            }
            ~TokenPanel() { bus->unsubscribe(EventType::EntityDamaged, token); }
        };
        bk::TokenBus bus;
        std::size_t open_count = 0, after_close = 0, after_copy_dies = 0;
        {
            TokenPanel panel(bus);
            open_count = bus.handler_count(EventType::EntityDamaged);
        }
        after_close = bus.handler_count(EventType::EntityDamaged);
        TokenPanel original(bus);
        {
            TokenPanel copy = original; // implicit copy: same token, same captured this
            (void)copy;
        } // the copy's destructor removes the original's subscription
        after_copy_dies = bus.handler_count(EventType::EntityDamaged);
        bus.publish({ EventType::EntityDamaged, 1, 5 });
        bus.dispatch();
        std::printf("open %zu, closed %zu\n", open_count, after_close);
        std::printf("after a copy is destroyed: handlers %zu, original's flashes %d\n", after_copy_dies,
                    original.flashes);
        CHECK(open_count == 1 && after_close == 0, "destructor unsubscribes");
        CHECK(after_copy_dies == 0 && original.flashes == 0, "the copy unsubscribed the original");
    }

    /* ===================================================================== */
    example("10.16", "RAII subscriptions");
    {
        EventBus bus;
        int audio = 0, ui = 0;
        auto s_audio = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { ++audio; });
        {
            auto s_ui = bus.subscribe<bk::Damaged>([&](const bk::Damaged& d) { ui += d.amount; });
            bus.publish(bk::Damaged{ 42, 12 });
            bus.dispatch();
        } // s_ui destroyed: the UI panel closed
        bus.publish(bk::Damaged{ 42, 5 });
        bus.dispatch();
        std::printf("audio heard %d hits, UI saw %d damage (unsubscribed by RAII after the first)\n", audio, ui);
        std::printf("live handlers %zu\n", bus.live_handlers());
        CHECK(audio == 2 && ui == 12, "as THEORY.md");
        CHECK(bus.live_handlers() == 1, "one live handler");
    }

    /* ===================================================================== */
    example("10.17", "Move-only handles and a moved this");
    {
        using Sub = EventBus::Subscription;
        std::printf("Subscription copyable: %s, nothrow movable: %s\n",
                    std::is_copy_constructible_v<Sub> ? "yes" : "no",
                    std::is_nothrow_move_constructible_v<Sub> ? "yes" : "no");
        CHECK(!std::is_copy_constructible_v<Sub> && std::is_nothrow_move_constructible_v<Sub>, "move-only");
        EventBus bus; // declared first, destroyed last
        struct Panel {
            int seen = 0;
            std::vector<Sub> subs;
        };
        Panel first;
        first.subs.push_back(bus.subscribe<bk::Damaged>([p = &first](const bk::Damaged&) { ++p->seen; }));
        first.subs.push_back(bus.subscribe<bk::PickedUp>([p = &first](const bk::PickedUp&) { ++p->seen; }));
        Panel second = std::move(first); // the handles move; the captured pointer does not
        bus.publish(bk::Damaged{ 1, 1 });
        bus.publish(bk::PickedUp{ 2 });
        bus.dispatch();
        std::printf("after the move: moved-to panel saw %d, moved-from panel saw %d, handles %zu\n", second.seen,
                    first.seen, second.subs.size());
        CHECK(second.seen == 0 && first.seen == 2, "handlers still point at the old object");
        CHECK(second.subs.size() == 2, "handles moved");
        second.subs.clear();
        std::printf("after clear(): live handlers %zu\n", bus.live_handlers());
        CHECK(bus.live_handlers() == 0, "clearing the handles unsubscribes");
    }

    /* ===================================================================== */
    example("10.18", "What invalidates an iterator");
    {
        std::vector<int> v;
        v.reserve(2);
        v.push_back(1);
        v.push_back(2);
        const std::size_t cap_before = v.capacity();
        const long fresh = allocations_in([&] { v.push_back(3); });
        std::printf("vector: capacity %zu -> %zu, new blocks allocated by the third push_back: %ld\n", cap_before,
                    v.capacity(), fresh);
        CHECK(cap_before == 2 && v.capacity() == 4 && fresh == 1, "push_back past capacity reallocates (doubling)");

        std::unordered_map<int, int> m;
        m[0] = 10;
        int* ref = &m[0];
        const std::size_t buckets_before = m.bucket_count();
        for (int k = 1; k < 100; ++k) m[k] = k;
        const bool rehashed = m.bucket_count() != buckets_before;
        std::printf("unordered_map: rehashed %s, old reference still valid: %s (value %d)\n",
                    rehashed ? "yes" : "no", ref == &m[0] ? "yes" : "no", *ref);
        CHECK(rehashed && ref == &m[0] && *ref == 10, "rehash keeps references");

        std::deque<int> d = { 1, 2 };
        int* first = &d.front();
        for (int k = 0; k < 1000; ++k) d.push_back(k);
        std::printf("deque: reference to front after 1000 push_back: %s\n", first == &d.front() ? "valid" : "moved");
        CHECK(first == &d.front() && *first == 1, "deque push_back keeps references");
    }

    /* ===================================================================== */
    example("10.19", "Unsubscribing and subscribing during dispatch");
    {
        EventBus bus;
        int once = 0;
        EventBus::Subscription self;
        self = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) {
            ++once;
            self.reset();
        });
        bus.publish(bk::Damaged{ 1, 1 });
        bus.publish(bk::Damaged{ 1, 1 });
        const std::size_t stored_mid = bus.stored_handlers();
        bus.dispatch();
        std::printf("self-unsubscribing handler, 2 events queued: ran %d time(s)\n", once);
        std::printf("stored handlers before dispatch %zu, after compaction %zu\n", stored_mid, bus.stored_handlers());
        CHECK(once == 1, "ran exactly once");
        CHECK(stored_mid == 1 && bus.stored_handlers() == 0, "compacted after the loop");

        int late = 0;
        std::vector<EventBus::Subscription> added;
        auto spawner = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) {
            if (added.empty()) added.push_back(bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { ++late; }));
        });
        bus.publish(bk::Damaged{ 2, 2 });
        bus.dispatch();
        std::printf("handler added during delivery ran in that same delivery: %s\n", late == 1 ? "yes" : "no");
        CHECK(late == 1, "the index loop sees appended handlers");
    }

    /* ===================================================================== */
    const std::unordered_map<char, Action> bindings = {
        { 'a', Action::MoveLeft },
        { 'd', Action::MoveRight },
        { 'w', Action::Jump },
        { ' ', Action::Fire },
    };
    example("10.20", "The course's binding table");
    {
        const auto lines = split_lines(capture(demo_events_and_input));
        std::printf("%s\n", lines.back().c_str());
        int bound = 0, unbound = 0;
        const std::string mine = translate(bindings, "adw x", &bound, &unbound);
        std::printf("bound %d, unbound %d\n", bound, unbound);
        CHECK(lines.back() == "keys pressed: \"adw x\" -> actions: " + mine, "same translation as the course");
        CHECK(bound == 4 && unbound == 1, "four actions, one unbound key");
    }

    /* ===================================================================== */
    example("10.21", "Rebinding keys and adding a gamepad");
    {
        bk::InputMap map;
        for (const auto& [key, act] : bindings) map.bind(bk::Device::Keyboard, key, act);
        map.bind(bk::Device::Gamepad, bk::kPadA, Action::Jump);
        map.bind(bk::Device::Gamepad, bk::kPadX, Action::Fire);
        map.bind(bk::Device::Gamepad, bk::kPadLeft, Action::MoveLeft);
        map.bind(bk::Device::Gamepad, bk::kPadRight, Action::MoveRight);
        std::printf("bindings: %zu, keys for Jump: \"%s\"\n", map.size(), map.keys_for(Action::Jump).c_str());
        map.unbind(bk::Device::Keyboard, 'w'); // the player rebinds Jump to 'k'
        map.bind(bk::Device::Keyboard, 'k', Action::Jump);
        map.bind(bk::Device::Keyboard, ' ', Action::Jump); // and moves Fire off space
        map.bind(bk::Device::Keyboard, 'f', Action::Fire);
        std::printf("after rebinding: %zu, keys for Jump: \"%s\", keys for Fire: \"%s\"\n", map.size(),
                    map.keys_for(Action::Jump).c_str(), map.keys_for(Action::Fire).c_str());
        const Action* w = map.lookup(bk::Device::Keyboard, 'w');
        const Action* pad = map.lookup(bk::Device::Gamepad, bk::kPadA);
        std::printf("'w' is now %s; gamepad A is %s\n", w ? action_name(*w) : "unbound", pad ? action_name(*pad) : "unbound");
        CHECK(map.size() == 9, "8, minus 'w', plus 'k' and 'f'; space is rebound in place");
        CHECK(map.keys_for(Action::Jump) == " k" && map.keys_for(Action::Fire) == "f", "reverse lookup");
        CHECK(w == nullptr && pad && *pad == Action::Jump, "w unbound, pad unchanged");
    }

    /* ===================================================================== */
    example("10.22", "Held, pressed and released");
    {
        const int pattern[] = { 0, 1, 1, 1, 0, 1 };
        bk::InputState in;
        std::string held, pressed, released;
        for (int f = 0; f < 6; ++f) {
            bk::ActionSet now;
            now[bk::bit(Action::Jump)] = pattern[f] != 0;
            in.next_frame(now);
            held += in.held(Action::Jump) ? "1 " : "0 ";
            pressed += in.pressed(Action::Jump) ? "1 " : "0 ";
            released += in.released(Action::Jump) ? "1 " : "0 ";
        }
        std::printf("frame     0 1 2 3 4 5\n");
        std::printf("held      %s\n", held.c_str());
        std::printf("pressed   %s\n", pressed.c_str());
        std::printf("released  %s\n", released.c_str());
        CHECK(held == "0 1 1 1 0 1 ", "held is the raw state");
        CHECK(pressed == "0 1 0 0 0 1 ", "edges up at frames 1 and 5");
        CHECK(released == "0 0 0 0 1 0 ", "edge down at frame 4");
    }

    /* ===================================================================== */
    example("10.23", "A tap and a fixed-step loop");
    {
        const JumpResult naive = run_jumps(false), latched = run_jumps(true);
        std::printf("steps per frame 1 0 3 1, taps in frames 1 and 2\n");
        std::printf("poll the frame's edge in every step: %s  jumps %d\n", naive.per_step.c_str(), naive.jumps);
        std::printf("latch the edge, consume once:        %s  jumps %d\n", latched.per_step.c_str(), latched.jumps);
        CHECK(naive.jumps == 3 && naive.per_step == ".||JJJ|.|", "lost one tap, tripled the other");
        CHECK(latched.jumps == 2 && latched.per_step == ".||JJ.|.|", "both taps, once each");
    }

    /* ===================================================================== */
    example("10.24", "Recording and replaying actions");
    {
        std::mt19937 rng(10);
        std::vector<std::pair<int, bk::ActionSet>> log; // (step, actions) only when they change
        Runner live;
        bk::ActionSet last;
        const int steps = 600; // 10 s at 60 Hz
        for (int s = 0; s < steps; ++s) {
            bk::ActionSet now = last;
            if (rng() % 8 == 0) now.flip(rng() % bk::kActions); // the "player" changes one action
            if (now != last || s == 0) log.emplace_back(s, now);
            live.step(now);
            last = now;
        }
        Runner replay;
        std::size_t next = 0;
        bk::ActionSet cur;
        for (int s = 0; s < steps; ++s) {
            if (next < log.size() && log[next].first == s) cur = log[next++].second;
            replay.step(cur);
        }
        std::printf("%d steps, %zu log entries\n", steps, log.size());
        std::printf("live:   x %d, shots %d, checksum %08x\n", live.x, live.shots, live.checksum());
        std::printf("replay: x %d, shots %d, checksum %08x\n", replay.x, replay.shots, replay.checksum());
        CHECK(live.x == replay.x && live.shots == replay.shots && live.y == replay.y && live.vy == replay.vy,
              "identical state");
        CHECK(live.checksum() == replay.checksum(), "identical checksum");
        CHECK(log.size() < static_cast<std::size_t>(steps) / 4, "the log is far smaller than the step count");
    }

    /* ===================================================================== */
    std::printf("\n--- Exercise answers\n");
    {
        // 10.3: allocations for a Vec2 capture (8 bytes, trivially copyable)
        // and a shared_ptr capture (16 bytes, not trivially copyable).
        using Handler = ::EventBus::Handler;
        Vec2 v{ 1.0f, 2.0f };
        auto sp = std::make_shared<int>(3);
        auto by_vec = [v](const Event&) { (void)v; };
        auto by_sp = [sp](const Event&) { (void)sp; };
        const long nv = allocations_in([&] { Handler h = by_vec; });
        const long ns = allocations_in([&] { Handler h = by_sp; });
        std::printf("Ex 10.3: Vec2 capture %zu bytes -> %ld allocations; shared_ptr capture %zu bytes -> %ld\n",
                    sizeof(by_vec), nv, sizeof(by_sp), ns);
        CHECK(sizeof(by_vec) == 8 && nv == 0, "Vec2 in place");
        CHECK(sizeof(by_sp) == 16 && ns == 1, "shared_ptr closure is not trivially copyable");

        // 10.5: sizeof(std::variant<char, double, int>).
        std::printf("Ex 10.5: sizeof(variant<char,double,int>) = %zu\n", sizeof(std::variant<char, double, int>));
        CHECK(sizeof(std::variant<char, double, int>) == 16, "8 storage + index, padded to 8");

        // 10.7: five entities.
        std::printf("Ex 10.7: 5 entities, immediate violations %d, deferred %d\n", violations_immediate(5),
                    violations_deferred(5));
        CHECK(violations_immediate(5) == 5 && violations_deferred(5) == 0, "5 and 0");

        // 10.10: a three-cycle A -> B -> C -> A.
        {
            EventBus bus;
            struct A { int hop; };
            struct B { int hop; };
            struct C { int hop; };
            std::vector<int> a_frames;
            int frame = 0;
            auto sa = bus.subscribe<A>([&](const A& e) { a_frames.push_back(frame); bus.publish(B{ e.hop + 1 }); });
            auto sb = bus.subscribe<B>([&](const B& e) { bus.publish(C{ e.hop + 1 }); });
            auto sc = bus.subscribe<C>([&](const C& e) { bus.publish(A{ e.hop + 1 }); });
            bus.publish(A{ 0 });
            for (frame = 0; frame < 7; ++frame) bus.dispatch();
            std::printf("Ex 10.10: A handled in frames");
            for (int f : a_frames) std::printf(" %d", f);
            std::printf("\n");
            CHECK(a_frames == std::vector<int>({ 0, 3, 6 }), "period 3");
        }

        // 10.11: fan-out 2 grows geometrically even with deferral.
        {
            EventBus bus;
            int depth_limit = 6;
            auto s = bus.subscribe<bk::Ping>([&](const bk::Ping& p) {
                if (p.hop + 1 < depth_limit) {
                    bus.publish(bk::Ping{ p.hop + 1 });
                    bus.publish(bk::Ping{ p.hop + 1 });
                }
            });
            bus.publish(bk::Ping{ 0 });
            std::string counts;
            std::size_t total = 0;
            for (int f = 0; f < 6; ++f) {
                const std::size_t k = bus.dispatch();
                total += k;
                counts += std::to_string(k) + " ";
            }
            std::printf("Ex 10.11: fan-out 2, events per frame %s(total %zu)\n", counts.c_str(), total);
            CHECK(counts == "1 2 4 8 16 32 ", "2^n per frame");
            CHECK(total == 63, "2^6 - 1");
        }

        // 10.15: self-move of the first theory_examples Subscription (no guard).
        {
            EventBus bus;
            auto s = bus.subscribe<bk::Damaged>([](const bk::Damaged&) {});
            // Simulate the unguarded operator= step by step: reset(), then copy
            // the (now null) bus pointer from *this.
            s.reset();
            std::printf("Ex 10.15: unguarded self-move leaves the handle %s, live handlers %zu\n",
                        s.active() ? "active" : "empty", bus.live_handlers());
            CHECK(!s.active() && bus.live_handlers() == 0, "subscription lost");
            auto t = bus.subscribe<bk::Damaged>([](const bk::Damaged&) {});
            EventBus::Subscription& alias = t;
            t = std::move(alias); // the guarded version
            CHECK(t.active() && bus.live_handlers() == 1, "guard keeps it");
        }

        // 10.17: per-delivery copies of a 24-byte handler.
        {
            EventBus bus;
            int a = 0, b = 0, c = 0;
            auto s = bus.subscribe<bk::Damaged>([&a, &b, &c](const bk::Damaged&) { ++a, ++b, ++c; });
            for (int i = 0; i < 3; ++i) bus.publish(bk::Damaged{ i, 1 });
            // Inside dispatch(): 3 deliveries, each copying the erased handler.
            // The handler stored by the bus is a lambda holding the user's
            // std::function (32 bytes): too big for 16, so each copy allocates
            // the wrapper and copies the inner std::function, which allocates
            // for its 24-byte closure: 2 per delivery.
            const long n = allocations_in([&] { bus.dispatch(); });
            std::printf("Ex 10.17: 3 deliveries of a 24-byte handler -> %ld allocations in dispatch()\n", n);
            CHECK(a == 3, "three deliveries");
            CHECK(n == 6, "two allocations per delivered copy");
        }

        // 10.18: translate "dd wq".
        {
            int bound = 0, unbound = 0;
            const std::string t = translate(bindings, "dd wq", &bound, &unbound);
            std::printf("Ex 10.18: %s\n", t.c_str());
            CHECK(t == "MoveRight MoveRight Fire Jump (unbound:'q') ", "translation");
        }

        // 10.20: held pattern 1 1 0 0 1 1 1 0.
        {
            const int pattern[] = { 1, 1, 0, 0, 1, 1, 1, 0 };
            bk::InputState in;
            std::string pressed, released;
            for (int f = 0; f < 8; ++f) {
                bk::ActionSet now;
                now[bk::bit(Action::Fire)] = pattern[f] != 0;
                in.next_frame(now);
                if (in.pressed(Action::Fire)) pressed += std::to_string(f) + " ";
                if (in.released(Action::Fire)) released += std::to_string(f) + " ";
            }
            std::printf("Ex 10.20: pressed in frames %s; released in frames %s\n", pressed.c_str(), released.c_str());
            CHECK(pressed == "0 4 " && released == "2 7 ", "edges");
        }
    }

    return book_finish(10);
}
