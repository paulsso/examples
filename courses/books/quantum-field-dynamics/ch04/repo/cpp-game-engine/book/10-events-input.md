# Chapter 10 — Events and Input

A game engine is a collection of systems that must cooperate without
knowing much about each other. When a sword hits a goblin, combat computes
the damage, audio plays a sound, the user interface flashes a health bar,
and the quest system checks whether the goblin was a target. If combat
called each of these directly, it would `#include` all of them, and every
new system would mean editing combat again. The *event bus* breaks this
web: combat announces "entity 42 took 12 damage" to the bus, and whoever
cares has told the bus in advance that it wants to hear about damage.
Input works the same way at the edge of the engine: the
keyboard announces "the `w` key went down", and a single table turns that
into the action `Jump` that gameplay understands.

The idea is simple; the details are where engines go wrong. Three
decisions make a bus correct or not: *when* handlers run (inside
`publish`, or later at one controlled point of the frame), what happens
when events trigger each other in a *cycle*, and how long a subscription
*lives* compared with the object whose code it runs. Each has a language
side (`std::function`, lambdas capturing `this`, iterator invalidation,
RAII handles) and an engine side (frame structure, feedback and delay,
determinism and replay).

After this chapter you can extend the course's `EventBus` and input
mapping in `main.cpp`; say what `std::function` stores and when it
allocates; explain why a double-buffered queue turns an infinite loop into
one hop per frame; write subscriptions that remove themselves when their
owner dies; know which container operations invalidate a dispatcher's
loop; and turn keys into actions that a fixed-step simulation consumes
exactly once and a replay reproduces. The chapter builds on RAII
([Chapter 2](02-classes-raii.md)), templates
([Chapter 4](04-templates-stl.md)), virtual dispatch
([Chapter 5](05-polymorphism.md)), move semantics
([Chapter 6](06-move-semantics.md)), the ECS ([Chapter 8](08-ecs.md)) and
above all the fixed-step loop of [Chapter 9](09-game-loop.md).

All examples come from `book/examples/ch10.cpp`, which includes the
course's `main.cpp`, checks every number quoted here, and runs under
AddressSanitizer and UndefinedBehaviorSanitizer, so code with undefined
behaviour appears only in fragments that are never run.
The platform is x86-64 Linux, GCC 13.3, libstdc++ and the Itanium C++
ABI; sizes and allocation counts quoted for `std::function` and
`std::variant` are properties of that library.

## 10.1 Decoupling Systems with Events

This sub chapter introduces the observer pattern as the course implements
it, the type that makes it work (`std::function`), and two ways of giving
events richer types than the course's pair of integers.

### 10.1.1 The Observer Pattern and the Dependency It Inverts

This section reads the course's `EventBus` and its demo, and explains the
scoped enumeration and the small record that describe an event.

#### Who Knows Whom

The *observer pattern* (Gamma et al. 1994) has two roles. A *subject* or
*publisher* produces notifications; *observers* or *subscribers* register
an interest and are called when a notification arrives. In the plain
version the subject keeps a list of its observers. An engine adds a third
party, the *bus*, which sits between them: publishers know only the bus,
subscribers know only the bus, and nobody knows anybody else.

The point is the direction of the arrows. Without a bus, `combat.cpp`
calls `audio.play_hit(id)` and depends on audio: combat cannot be compiled
or tested without it. With a bus, both depend on a small, stable
interface (the event type and the bus); the dependency that ran from
combat to audio now runs from audio to the event. This is *dependency
inversion*. A newspaper is the everyday picture: the publisher prints
without knowing who reads, and a new reader needs no change at the
printing works.

The course's bus, `class EventBus` in `main.cpp`, has three member
functions. Its first version, shown here, is the plainest statement of
the idea:

```cpp
class EventBus {
public:
    using Handler = std::function<void(const Event&)>;

    void subscribe(EventType type, Handler handler)
    {
        subscribers_[type].push_back(std::move(handler));
    }
    void publish(const Event& event) { queue_.push(event); }
    void dispatch()
    {
        while (!queue_.empty()) {
            Event event = queue_.front();
            queue_.pop();
            auto it = subscribers_.find(event.type);
            if (it == subscribers_.end()) continue;
            for (const Handler& handler : it->second) handler(event);
        }
    }
private:
    std::unordered_map<EventType, std::vector<Handler>> subscribers_;
    std::queue<Event> queue_;
};
```

`subscribe` appends a callback to the list for one event type, `publish`
appends the event to a queue and runs nothing, and `dispatch` drains the
queue, calling every subscriber of each event's type. (`main.cpp` now
has a corrected `dispatch`, which swaps the queue into a local first and
walks the handlers by index;
[§10.2.2](10-events-input.md#1022-feedback-loops-and-the-unit-delay) and
[§10.3.2](10-events-input.md#1032-changing-the-handler-list-during-dispatch)
show why.) In C you would
store function pointers plus a `void *` context per entry, as in the
callbacks of the C book, §5.4.2; `std::function` folds both into one
object, as [§10.1.2](10-events-input.md#1012-type-erasure-with-stdfunction)
explains.

**Example 10.1** (Combat publishes, three systems listen). The course's
`demo_events_and_input` subscribes an audio handler and a UI handler to
`EntityDamaged`, and a quest handler to `ItemPickedUp`. Combat then
publishes two events through a small lambda that also logs them:

```cpp
publish_logged({ EventType::EntityDamaged, 42, 12 });
publish_logged({ EventType::ItemPickedUp, 7, 0 });
std::cout << "nothing has run yet — now dispatching:\n";
bus.dispatch();
```

```text
--- Example 10.1: Combat publishes, three systems listen
queued EntityDamaged (a=42, b=12)
queued ItemPickedUp (a=7, b=0)
nothing has run yet — now dispatching:
  [audio] playing hit sound for entity 42
  [ui]    flashing health bar (-12 hp)
  [quest] item 7 collected, updating quest
```

The program checks that no handler line appears before "nothing has run
yet" and that there are exactly three handler lines. Combat's code
mentions none of the three systems.

#### Scoped Enumerations and the Tagged Event

An event needs a *type*: which kind of thing happened. The course uses a
scoped enumeration:

```cpp
enum class EventType { KeyPressed, EntityDamaged, ItemPickedUp };
struct Event {
    EventType type = EventType::KeyPressed;
    int a = 0;
    int b = 0;
};
```

A C `enum` puts its enumerators in the surrounding scope, so two enums
with a `Red` clash, and its values convert silently to `int`, so
`if (event_type == 2)` compiles. An `enum class` fixes both. Its
enumerators live in the enumeration's own scope and are written
`EventType::KeyPressed`; its values never convert implicitly, because the
integral promotion of C++20 [conv.prom] applies only to unscoped
enumerations; and when no underlying type is written, the underlying type
of a scoped enumeration is `int` (C++20 [dcl.enum]). The only way to get
the number out is to ask for it with `static_cast` (C++20
[expr.static.cast]). The companion function `event_type_name` is the usual
printing pattern: a `switch` with one `case` per enumerator, which GCC's
`-Wswitch` (part of `-Wall`) checks for completeness whenever a new
enumerator is added.

`Event` is a *tagged record*: a tag (`type`) and two payload integers whose
meaning depends on the tag. For `EntityDamaged`, `a` is the entity and `b`
the damage; for `ItemPickedUp`, `a` is the item and `b` is unused. This is
how a C programmer writes a message, and it keeps the pattern visible.
[§10.1.3](10-events-input.md#1013-giving-each-event-its-own-type) replaces
it with types the compiler can check.

**Example 10.2** (A scoped enumeration and a tagged record). The program
asks the type traits what an `EventType` is, converts one enumerator
explicitly, and measures the record:

```cpp
constexpr bool converts = std::is_convertible_v<EventType, int>;
constexpr bool is_int = std::is_same_v<std::underlying_type_t<EventType>, int>;
const int code = static_cast<int>(EventType::ItemPickedUp);
```

```text
--- Example 10.2: A scoped enumeration and a tagged record
EventType converts implicitly to int: no
underlying type is int: yes
static_cast<int>(EventType::ItemPickedUp) = 2
event_type_name(EventType::EntityDamaged) = EntityDamaged
sizeof(Event) = 12, alignof(Event) = 4
```

Enumerators count from zero, so the third is 2. The record is three
4-byte members with no padding: 12 bytes, aligned like an `int`. The
program checks each line against the traits and against
`3 * sizeof(int)`.

#### Exercises

**Exercise 10.1.** Which of these lines compile, and what does each do?
`int k = EventType::ItemPickedUp;`,
`int k = static_cast<int>(EventType::ItemPickedUp);`,
`if (e.type == 1) {}`, `EventType t = static_cast<EventType>(7);`.

<details><summary>Answer</summary>

The first and third are ill-formed: a scoped enumeration has no implicit
conversion to `int` (C++20 [conv.prom] covers only unscoped enumerations),
and comparing an `EventType` with an `int` needs that conversion. The
second gives 2. The fourth compiles and is defined: a scoped enumeration
with underlying type `int` can hold every `int` value (C++20 [dcl.enum]),
so `t` holds 7, which names no enumerator, and `event_type_name(t)` falls
through the `switch` and returns `"unknown"`. That is why the function has
a `return` after the `switch`.

</details>

**Exercise 10.2.** Draw the dependency graph of the demo of Example 10.1
with and without the bus: an arrow from A to B when A's source must name
B. Which arrows does adding an achievement system create in each design?

<details><summary>Answer</summary>

Without the bus: combat → audio, combat → UI, combat → quest. With it:
combat → bus/event, audio → bus/event, UI → bus/event, quest → bus/event.
An achievement system adds combat → achievements in the first design (and
a change to combat), but only achievements → bus/event in the second.

</details>

### 10.1.2 Type Erasure with std::function

A subscriber list must hold "anything that can be called with a
`const Event&`": free functions, lambdas with and without captures, member
functions bound to an object. These have different types and different
sizes. This section explains how one type can hold all of them, and what
that costs.

#### What std::function Stores

`std::function<R(Args...)>` (C++20 [func.wrap.func]) is a class template
that can hold any *callable* object that can be invoked with `Args...` and
whose result converts to `R`. A lambda expression creates an object of a
unique, unnamed *closure type* (C++20 [expr.prim.lambda.closure]) whose
members are the captured variables and whose `operator()` is the body. Two
lambdas with the same text still have different types. `std::function`
hides that difference: this is *type erasure*. Its constructor template
instantiates, for each callable type `F`, functions that invoke, copy and
destroy an `F`, and stores pointers to them next to the callable. A call
is one indirect call, like a virtual call through the vtable of
[§5.2.1](05-polymorphism.md#521-the-vptr-and-the-itanium-vtable), with the "vtable" generated for a type the `std::function`
never names.

The analogy is a universal power adapter: plugs of every shape on one
side, one shape on the wall side. The bus is the wall; it only knows the
shape `void(const Event&)`.

In C the same job is done by hand with a function pointer and a context
pointer:

| | C callback | `std::function` |
|---|---|---|
| storage | `void (*fn)(void *ctx, const Event *)` plus `void *ctx` | one object, 32 bytes in libstdc++ |
| captured state | cast from `void *`, unchecked | typed members of the closure |
| lifetime of the state | the caller's problem | copied into the `std::function` |
| call | one indirect call | one indirect call |

**Example 10.3** (One handler type, three kinds of callable). The course's
bus accepts a free function, a capturing lambda, and a member function
bound to an object with C++20's `std::bind_front` (C++20
[func.bind.front]):

```cpp
bus.subscribe(EventType::EntityDamaged, log_damage);                      // free function
bus.subscribe(EventType::EntityDamaged, [&lambda_calls](const Event&) { ++lambda_calls; });
bus.subscribe(EventType::EntityDamaged, std::bind_front(&Hud::on_damage, &hud));
bus.publish({ EventType::EntityDamaged, 42, 12 });
bus.publish({ EventType::EntityDamaged, 7, 3 });
bus.dispatch();
```

```text
--- Example 10.3: One handler type, three kinds of callable
  [log]   entity 42 took 12
  [hud]   flash #1 (-12 hp)
  [log]   entity 7 took 3
  [hud]   flash #2 (-3 hp)
lambda calls 2, hud flashes 2
```

The three handlers have three unrelated types, yet they sit in one
`std::vector<Handler>` and run in subscription order for each event. The
lambda `[this](const Event& e) { on_damage(e); }` written inside `Hud`
would do the same as `bind_front`; both store a pointer to the `Hud`,
which is the lifetime problem of
[§10.3.1](10-events-input.md#1031-handlers-that-outlive-their-owners).

#### The Cost of Erasure

Type erasure costs in two places. Every call is an indirect call through
the stored function pointer, which the optimizer cannot inline unless it
can see which callable was stored. And the callable has to be stored
*somewhere*. A `std::function` has a fixed size, but closures come in any
size, so the library keeps a *small buffer* inside the object and puts
larger callables on the heap. The standard only recommends this: per
C++20 [func.wrap.func.con], implementations should avoid dynamically
allocated memory for small callable objects. libstdc++'s rule is that a
callable is stored in place when it fits in 16 bytes *and* is trivially
copyable; everything else goes to the heap.

**Example 10.4** (What `std::function` costs). The program replaces the
global `operator new` with a counting version, which is allowed (C++20
[replacement.functions]), and stores closures of growing size:

```cpp
auto by_ref3 = [&a, &b, &c](const Event&) { ++a, ++b, ++c; };
auto by_str  = [s = std::string("hit")](const Event&) { (void)s.size(); };
const long n3 = allocations_in([&] { Handler h = by_ref3; });
```

```text
--- Example 10.4: What std::function costs
sizeof(std::function<void(const Event&)>) = 32
capture        closure size  heap allocations
nothing         1            0
1 reference     8            0
2 references   16            0
3 references   24            1
std::string    32            1
store + copy of the 3-reference closure: 2 allocations
```

Thirty-two bytes is four pointers: a 16-byte buffer, a pointer to the
manager function (copy, move, destroy) and a pointer to the invoker. A
reference capture is stored as a pointer, so one or two references fit and
three do not. The `std::string` closure is not trivially copyable, so it
goes to the heap whatever its size; its short string fits the string's own
internal buffer, so the closure allocation is the only one. Copying a
heap-stored `std::function` copies the closure into a new heap block,
which is why storing and then copying costs two. The program checks every
row against the rule "in place if and only if trivially copyable and at
most 16 bytes", computed from `std::is_trivially_copyable_v` and `sizeof`.

The course's `THEORY.md` says a `std::function` may allocate for captures
"larger than its small buffer". On libstdc++ that is half the rule: a
small capture that is not trivially copyable allocates too (Exercise 10.3).
The cost model of delivery is then simple: each event costs one indirect
call per subscriber of its type, so dispatching a frame costs
`O(events × subscribers of that type)`, plus whatever allocation the
dispatcher does when it copies handlers
([§10.3.2](10-events-input.md#1032-changing-the-handler-list-during-dispatch)
finds two per delivery in one design).

#### Exercises

**Exercise 10.3.** Predict the number of heap allocations when a lambda
that captures a `Vec2` by value (the two-`float` vector of
[§3.1.1](03-game-math.md#311-the-vec2-struct)) is stored
in a `Handler`, and when a lambda that captures a `std::shared_ptr<int>` by
value is stored.

<details><summary>Answer</summary>

The `Vec2` closure is 8 bytes and trivially copyable: 0 allocations. The
`shared_ptr` closure is 16 bytes, which fits, but `shared_ptr` has a
non-trivial copy constructor (it increments a reference count), so the
closure is not trivially copyable and libstdc++ puts it on the heap:
1 allocation. The program measures 0 and 1.

</details>

**Exercise 10.4.** A handler captures a `std::unique_ptr<Sound>` by move:
`[s = std::move(snd)](const Event&) { s->play(); }`. Why does
`bus.subscribe(type, that_lambda)` not compile, and what are the fixes?

<details><summary>Answer</summary>

`std::function` requires the callable to be copy constructible (C++20
[func.wrap.func.con]), because `std::function` itself is copyable, and a
closure holding a `unique_ptr` is move-only. Fixes: hold a `shared_ptr`
instead; keep the sound elsewhere and capture a pointer to it; or, in
C++23, use `std::move_only_function`, which drops the copy requirement.

</details>

### 10.1.3 Giving Each Event Its Own Type

The two integers of `Event` are a convention, and conventions fail
silently: nothing stops a handler of `ItemPickedUp` from reading `b` as a
damage amount. This section gives each event its own `struct` and shows
two ways to route them.

#### Tagged Records versus std::variant

`std::variant<Ts...>` (C++20 [variant]) is a type-safe tagged union. It
holds exactly one of its alternatives and remembers which, in an index it
stores next to the storage. `std::visit` (C++20 [variant.visit]) calls the
overload of a visitor that matches the current alternative, and fails to
compile if some alternative has no matching overload.
[§5.4.1](05-polymorphism.md#541-closed-sets-with-stdvariant) used it for a
closed set of shapes; here the closed set is the events. The tagged union
of the C book, §6.4.1, is the same layout with the tag maintained by hand.

**Example 10.5** (One variant instead of two ints). Three event structs
replace the integers, and one visitor describes any event:

```cpp
struct KeyPressed { char key; };
struct Damaged { int entity, amount; };
struct PickedUp { int item; };
using AnyEvent = std::variant<KeyPressed, Damaged, PickedUp>;
```

```text
--- Example 10.5: One variant instead of two ints
index 1: entity 42 took 12
index 2: item 7
index 0: key 'w'
sizeof: KeyPressed 1, Damaged 8, PickedUp 4, variant 12
```

The variant's storage is as large as its largest alternative (8 bytes),
plus a one-byte index, rounded up to the alignment of the most-aligned
alternative (4): 12 bytes, the same as `Event`. The program computes that
bound independently and checks it. The gain is not size but checking:
`std::get<Damaged>(e)` on a `PickedUp` throws `std::bad_variant_access`
instead of reading garbage, and adding a fourth event type makes every
`std::visit` without a matching overload a compile error.

#### Routing by Type with std::type_index

A variant still lists every event type in one place, so adding an event
recompiles every user of the variant. The alternative is a bus that routes
by C++ type: `subscribe<Damaged>(f)` and `publish(Damaged{42, 12})`. The
key is the type itself, obtained with `typeid(E)` and wrapped in a
`std::type_index` (C++20 [type.index]) so that it can be compared, ordered
and hashed. The bus written for this book, `bk::EventBus` in `ch10.cpp`
(after the one in the course's `theory_examples.cpp`), stores handlers as
erased functions of `const void*` and casts back inside a lambda that knows
`E`:

```cpp
template <typename E>
[[nodiscard]] Subscription subscribe(std::function<void(const E&)> fn, int priority = 0)
{
    const std::size_t id = next_id_++;
    std::vector<Handler>& list = handlers_[typeid(E)];
    Handler h{ id, priority, true,
               [f = std::move(fn)](const void* e) { f(*static_cast<const E*>(e)); } };
    ...
}
```

The `static_cast` back from `const void*` is safe because only `deliver`
calls the erased function, and it always passes a pointer to an object of
the type under which the handler was registered. This is the C idiom of
the `void *` context again, but the cast is written once, inside a
template, instead of in every handler.

**Example 10.6** (Routing by type with `std::type_index`). Two handlers of
`Damaged` and one of `PickedUp`, three events:

```text
--- Example 10.6: Routing by type with std::type_index
events dispatched 3, damage seen 34 (two listeners), items 1
type_index(Damaged) != type_index(PickedUp): true
```

Each `Damaged` reached both listeners, so they saw `2 × (12 + 5) = 34`
between them; the `PickedUp` reached only its own. One caution: the value
of `std::type_info::hash_code` is only required to be consistent within a
single execution (C++20 [type.info]). Finding a handler list by type is
fine; anything that iterates the map and lets the order affect the game
is not ([§10.2.3](10-events-input.md#1023-ordering-and-determinism)).

| design | adding an event type | wrong payload | per-event cost |
|---|---|---|---|
| tag + two ints (course) | new enumerator | silent misread | none extra |
| `std::variant` | edit the variant, recompile users | compile error or exception | visit |
| type-indexed bus | new struct only | impossible | hash lookup by type |

#### Exercises

**Exercise 10.5.** What is `sizeof(std::variant<char, double, int>)` on
this platform?

<details><summary>Answer</summary>

16: eight bytes of storage for the `double`, one byte of index, rounded up
to the `double`'s alignment of 8. The program prints 16.

</details>

**Exercise 10.6.** A teammate adds `struct Healed { int entity, amount; };`.
What must change, and what will the compiler catch, in each of the three
designs of the table?

<details><summary>Answer</summary>

Two ints: add an enumerator and a `case` in `event_type_name`
(`-Wswitch` warns if forgotten); misread payloads are not caught. Variant:
add `Healed` to `AnyEvent`; every visitor without a `Healed` overload stops
compiling. Type-indexed bus: just write the struct; nothing can misread
it, but nothing warns if no one subscribes either.

</details>

## 10.2 When Handlers Run

The course's bus queues events and delivers them later. This sub chapter
explains why, what goes wrong with the alternative, what happens when
events cause each other in a loop, and how to make delivery order
deterministic.

### 10.2.1 Immediate versus Deferred Dispatch

There are two answers to "when does a handler run?". *Immediate* dispatch
calls the handlers inside `publish`, before `publish` returns. *Deferred*
dispatch stores the event and calls the handlers later, at a point in the
frame that the engine chooses.

#### Immediate Dispatch and Broken Invariants

An *invariant* is a statement about an object's state that its code keeps
true between operations, for example "the cached team total equals the sum
of the team's hit points". In the middle of an operation the invariant may
be broken; that is allowed as long as nobody looks. Immediate dispatch
lets somebody look. The publisher calls `publish` in the middle of its
update, the handler runs right there, and the handler sees the
publisher's state half updated. It can also *change* that state, for
example remove the entity the publisher is iterating over. In the
analogy of a kitchen, immediate dispatch is a waiter who interrupts the
cook in the middle of a sauce to ask for the bill.

**Example 10.7** (Immediate dispatch sees a half-finished update). A
damage system applies 10 damage to each of three entities, publishing one
event per entity, and refreshes a cached `team_total` only when it has
finished. A handler checks the invariant `team_total == sum(hp)` on each
event:

```cpp
for (std::size_t i = 0; i < w.hp.size(); ++i) {
    w.hp[i] -= amount;
    publish(Event{ EventType::EntityDamaged, static_cast<int>(i), amount });
}
w.team_total = w.sum(); // the invariant holds again
```

```text
--- Example 10.7: Immediate dispatch sees a half-finished update
3 entities, 10 damage each; handler checks team_total == sum(hp)
immediate dispatch: invariant broken in 3 of 3 calls
deferred dispatch:  invariant broken in 0 of 3 calls
```

With the immediate bus every handler call happens between a change to
`hp` and the refresh of the total. With the course's queue the handlers
run in `dispatch()`, after `damage_all` has returned, so all three see a
consistent world. In a real engine the damage loop would iterate an ECS
table, and an immediate handler that destroyed a dead entity would erase
from the table being iterated: the hazard that
[§8.1.3](08-ecs.md#813-deferred-destruction) cured with deferred
destruction and [§8.3.2](08-ecs.md#832-batching-structural-changes) with
command buffers. A deferred event queue is a command buffer for
notifications.

#### The Course's Deferred Queue

Deferred dispatch costs latency: the handler runs later than the event,
at most one frame later in the design of
[§10.2.2](10-events-input.md#1022-feedback-loops-and-the-unit-delay). In
return every handler runs at one known point in the frame, between two
systems' updates, when every invariant holds, and events keep their order
because the queue is first in, first out.

**Example 10.8** (The first queue: publish now, run later). On the first
version of the bus, two `ItemPickedUp` events are published; the quest
handler reacts to each by publishing a follow-up `KeyPressed`, which a UI
handler records:

```text
--- Example 10.8: The first queue: publish now, run later
handler calls before dispatch(): 0
order inside one dispatch(): quest(item 7) quest(item 8) ui(key q) ui(key q)
```

Nothing runs at `publish` time. Inside `dispatch()` the follow-ups go to
the back of the same queue, behind the second `ItemPickedUp`, and are
delivered before `dispatch()` returns, because the loop runs
`while (!queue_.empty())`. That last property is harmless here and fatal
in the next section, which is why the course's `dispatch()` no longer
has it.

#### Exercises

**Exercise 10.7.** Repeat Example 10.7 with five entities. How many of the
handler calls see a broken invariant under each kind of dispatch?

<details><summary>Answer</summary>

Five under immediate dispatch (every call happens before the refresh) and
zero under deferred dispatch. The program checks 5 and 0.

</details>

**Exercise 10.8.** Give two situations where immediate dispatch is the
right choice despite Example 10.7.

<details><summary>Answer</summary>

When the publisher needs an answer now, as in a veto query ("may this
door open?"), and when one frame of latency is too much, as on some
input-to-camera paths. Both are better written as documented synchronous
calls than as fire-and-forget events.

</details>

### 10.2.2 Feedback Loops and the Unit Delay

Events cause other events. When a chain of them returns to its start, the
system has a *feedback loop*, and the two kinds of dispatch behave
completely differently.

#### Algebraic Loops

Suppose the handler of `Ping` publishes `Pong` and the handler of `Pong`
publishes `Ping`. Under immediate dispatch, `publish(Ping)` calls the
`Ping` handler, which calls `publish(Pong)`, which calls the `Pong`
handler, and so on: unbounded recursion that ends when the stack
overflows. Control engineers call a cycle in which an output depends
instantaneously on itself an *algebraic loop*: with no delay element in
the loop, every block needs the others' result in the same instant. A microphone held in front of its own loudspeaker is the
everyday version.

**Example 10.9** (An immediate cycle is recursion). The program builds the
cycle on an immediate bus with `KeyPressed` as `Ping` and `ItemPickedUp` as
`Pong`, counts the nesting depth, and stops republishing after 1000 hops so
that the demonstration terminates:

```cpp
return [&, next](const Event& e) {
    ++depth;
    max_depth = std::max(max_depth, depth);
    ++hops;
    if (e.a + 1 < cap) bus.publish({ next, e.a + 1, 0 });
    --depth;
};
```

```text
--- Example 10.9: An immediate cycle is recursion
hops inside one publish(): 1000, deepest nesting: 1000 handler frames
```

Every hop nests one more `publish`, invoker and lambda. Without the cap, the
stack (8 MiB by default for the main thread on Linux) eventually runs out
and the program dies with a segmentation fault: no handler did anything
wrong, yet together they crashed.

#### The Course's First dispatch() Never Returns on a Cycle

The first version's queue removes the recursion: a handler's `publish` only
pushes onto the queue and returns, so the stack depth stays constant. But
`dispatch` loops while the queue is not empty, and a cycle refills the
queue as fast as it drains. The queue never grows beyond one element and
never empties: `dispatch()` spins forever in constant memory, and the
frame never ends. `THEORY.md`'s first exercise asks for exactly this.

**Example 10.10** (The first `dispatch()` drains a cycle in one frame).
The same cycle with the same 1000-hop cap, on the first version of the
course's `EventBus`; then, with no cap, on the course's current one:

```text
--- Example 10.10: The first dispatch() drains a cycle in one frame
events delivered by one dispatch() call: 1000 (it returned only because the handlers stopped)
the course's dispatch() now, same cycle without a cap, events per call: 1 1 1 1 1
```

All 1000 hops happen inside one call. The queue converted unbounded
recursion into an unbounded loop; neither fits in a 16.7 ms frame. The
last line shows the fix that follows, which `main.cpp` now contains.

#### Double Buffering as a Unit Delay

The fix is one line: before draining, swap the queue into a local
variable. Events published during the drain then go into the (now empty)
member queue and wait for the *next* `dispatch()`. Two buffers alternate,
one being read and one being written, which is why this is called a
*double-buffered* queue;
[§12.3.2](12-renderer.md#1232-double-buffering-as-a-consistency-protocol)
uses the same idea for frame buffers.
`bk::EventBus` stores each pending event as a closure that knows its
type:

```cpp
template <typename E>
void publish(E event)  // deferred: queued for the NEXT dispatch()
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
```

In the language of signals, every edge of the event graph now contains a
*unit delay*, written `z⁻¹`: the output of a handler in frame `n` is an
input in frame `n + 1`. A cycle stops being an equation that must be
solved instantly and becomes a *difference equation*, evaluated one hop
per frame,

    hop[n + 1] = hop[n] + 1,   hop[0] = 0,

exactly as a digital filter computes `y[n]` from `y[n − 1]`. The game loop
of [Chapter 9](09-game-loop.md) is the clock of this system.

**Example 10.11** (Double buffering inserts one frame of delay). The
`Ping`/`Pong` cycle of `THEORY.md` on `bk::EventBus`, five frames:

```text
--- Example 10.11: Double buffering inserts one frame of delay
Ping<->Pong cycle, events delivered per frame: 1 1 1 1 1
hop number seen in frames 0..4: 0 1 2 3 4
```

Each `dispatch()` delivers one event and returns; hop `n` arrives in frame
`n`. The work per frame is bounded by the number of events that existed
when the frame began, so a cycle can no longer freeze the game. It can
still *grow*: a handler that publishes two events for each one it receives
doubles the work every frame (Exercise 10.11). Deferral bounds the work of
one frame, not the total.

| | immediate | single queue (first version) | double buffer (course now) |
|---|---|---|---|
| cycle A ↔ B | stack overflow | `dispatch()` never returns | one hop per frame |
| memory during a cycle | grows with depth | constant | constant |
| latency of a reply | none | none (same frame) | one frame |

#### Exercises

**Exercise 10.9.** Give the first version of the course's `EventBus`
([§10.1.1](10-events-input.md#1011-the-observer-pattern-and-the-dependency-it-inverts))
a `Ping`/`Pong` cycle. What does `dispatch()` do? Fix it with one line.

<details><summary>Answer</summary>

It never returns: each delivery refills the queue while it drains
(Example 10.10). Replace the loop's source with a local copy taken first:
`std::queue<Event> now; now.swap(queue_);` and drain `now`; events
published during the drain wait for the next call. `main.cpp` now has
exactly this line.

</details>

**Exercise 10.10.** On `bk::EventBus`, handlers form a three-cycle
`A → B → C → A`, and `A{0}` is published before frame 0. In which of
frames 0 to 6 does the `A` handler run?

<details><summary>Answer</summary>

Frames 0, 3 and 6: each edge delays by one frame, so a cycle of length 3
has period 3. The program records `0 3 6`.

</details>

**Exercise 10.11.** A handler of `Ping` publishes two new `Ping`s for every
one it receives, up to hop 5. How many events does each of the first six
frames deliver, and how many in total?

<details><summary>Answer</summary>

`1 2 4 8 16 32`, total `2⁶ − 1 = 63`. The difference equation is
`count[n + 1] = 2·count[n]`, whose solution grows geometrically, so
deferral alone does not make a fan-out cycle safe; it needs a stopping
rule, as here, or a per-frame budget. The program checks both numbers.

</details>

### 10.2.3 Ordering and Determinism

A *deterministic* engine produces the same outputs from the same inputs
on every run, which replays, lockstep networking and reproducible bug
reports depend on. A bus can break it in two places: handler order and
hash-map iteration order.

#### Delivery Order and Priorities

Within one dispatch, the course's bus delivers events in the order they
were published (the queue is FIFO), and for each event calls the
subscribers in the order they subscribed (they are appended to a
`std::vector`). Both orders are deterministic, but the second is an
accident of startup code: if audio happens to subscribe before physics,
the sound plays before the physics reaction is computed. When order
matters, say so explicitly. `bk::EventBus::subscribe` takes an integer
*priority*, smaller first, and inserts the handler after every handler of
equal or smaller priority with `std::upper_bound`, which keeps handlers of
equal priority in subscription order. This is what a *stable* sort
(C++20 [stable.sort]) guarantees, and `compact()` restores the same order
with `std::stable_sort` if handlers were appended during a delivery.

**Example 10.12** (Subscription order and priorities). Audio subscribes
before physics; then audio and UI subscribe at priority 10 and physics at
priority 0:

```text
--- Example 10.12: Subscription order and priorities
subscription order only:          audio physics
priorities physics 0, audio/ui 10: physics audio ui
```

Without priorities the order is whatever startup did. With them, physics
runs first, and audio and UI, tied at 10, keep their subscription order.
The priority numbers are the only coupling, and they can live in one
table of phases.

#### Hash Maps and Replay

The course keys its subscriber map by `EventType`. `std::unordered_map`
iterates in an order that depends on the keys' hash values, the bucket
count, and the history of insertions. For an enumeration the hash is
derived from the value (C++20 [unord.hash] requires `std::hash` for every
enumeration type; libstdc++ uses the underlying value itself), so the same
insertions give the same order on every run. Pointer keys are different.
libstdc++'s `std::hash<T*>` is the address, and addresses are chosen by
the operating system and the allocator. Address-space layout
randomization (ASLR) places the heap, the stack and each memory mapping at
random offsets on every run.

**Example 10.13** (Iteration order and replay). The program builds the
same three-entry `EventType` map twice, and a map from entity *address* to
entity id for eight entities, four in one pool and four in a second pool.
The two "runs" differ only in where the second pool was mapped, one page
apart:

```cpp
const std::string run1 = pointer_key_order(0x55d0a000, 0x7f3a2000);
const std::string run2 = pointer_key_order(0x55d0a000, 0x7f3a3000);
```

```text
--- Example 10.13: Iteration order and replay
EventType keys, run 1: ItemPickedUp EntityDamaged KeyPressed
EventType keys, run 2: ItemPickedUp EntityDamaged KeyPressed
address keys,   run 1: 7 6 5 4 3 2 1 0
address keys,   run 2: 6 7 4 5 2 1 3 0
std::map by id, any run: 0 1 2 3 4 5 6 7
std::hash<T*> is the address itself: yes
```

The `EventType` order is the same both times. The address-keyed order
changes, because with 13 buckets the entities' bucket numbers are their
addresses modulo 13, and moving the second pool by 4096 bytes changes
which entities share a bucket. (The addresses are simulated integers, so
the output is reproducible; the program checks separately that
`std::hash<int*>` returns the address.) A system that iterated that map
would visit entities in a different order on a replay, and as soon as a
result depends on that order ("the first to die drops the loot") the
replay diverges. `std::map` keyed by a stable entity id iterates in key
order (C++20 [associative.reqmts]) and is the safe choice.

`THEORY.md` says pointer keys break determinism because addresses differ
between runs. The mechanism is subtler: on libstdc++ the order depends on
which keys collide, which depends on *differences* between addresses, so a
uniform shift of every object would change nothing. Orders change when
objects come from mappings that move independently, as here, when the
allocation history changes, or under a library that scrambles the hash.
The rule stands: never let iteration order over addresses affect the
simulation.

#### Exercises

**Exercise 10.12.** Two handlers of the same event must run in a fixed
order: physics before audio. How do you express this without coupling
them?

<details><summary>Answer</summary>

Give `subscribe` an integer priority and keep the handler list stably
sorted by it, as `bk::EventBus` does (Example 10.12): physics registers at
0, audio at 10, and neither names the other. Alternatively split the frame
into phases with separate buses (a physics bus dispatched before an
audio bus). Never rely on subscription order, which is an accident of
initialization.

</details>

**Exercise 10.13.** Why is `std::unordered_map<EventType, …>` safe to
iterate here, but `std::unordered_map<Entity*, …>` would break replay
determinism? Is a map keyed by `std::type_index` like the first or the
second?

<details><summary>Answer</summary>

Iteration order follows the hash values. Enumeration keys hash to their
values, the same on every run; pointer keys hash to addresses, which ASLR
and the allocator change between runs (Example 10.13). `std::type_index` is like
the second: `type_info::hash_code` need only be consistent within one
execution (C++20 [type.info]). `bk::EventBus` uses its `type_index` map
only for lookups, and its two loops over the map (`compact` and
`live_handlers`) give the same result in any order, so it stays
deterministic.

</details>

## 10.3 Lifetimes of Subscriptions

A subscription is an edge from the bus to a piece of code, and that code
usually refers to an object. This sub chapter is about keeping the edge
and the object alive for exactly the same time, and about changing the
list of edges while the bus is walking it.

### 10.3.1 Handlers That Outlive Their Owners

A handler that refers to an object must stop being called when that object
dies. The course's bus has no way to remove a handler at all, so this
section starts with the bug and ends with an RAII handle.

#### A Lambda That Captures this

A UI panel that flashes on damage naturally subscribes in its constructor
with a lambda that captures `this`:

```cpp
struct HealthPanel {
    int flashes = 0;
    explicit HealthPanel(bk::TokenBus& bus)
    {
        bus.subscribe(EventType::EntityDamaged, [this](const Event&) { ++flashes; });
    }
};
```

The closure stores the pointer `this`, not the panel. When the panel is
destroyed, its lifetime ends (C++20 [basic.life]), but the bus still holds
the closure and the pointer in it now *dangles*: it points at storage that
no longer holds a panel. The next `EntityDamaged` writes to `flashes`
through that pointer: undefined behaviour, which AddressSanitizer reports
as stack-use-after-scope (or heap-use-after-free for a panel made with
`new`) and a shipped build turns into silent corruption. The picture is
a hotel: the panel checked out, but its key card still opens the room, and
the next guest is in it.

**Example 10.14** (A handler outlives its panel). `bk::TokenBus` is the
course's bus with a handler count. The panel is created in an inner scope,
receives one event, and goes out of scope:

```text
--- Example 10.14: A handler outlives its panel
panel open:   flashes 1, handlers 1
panel closed: handlers 1 (still holding the old this)
```

The edge outlived the node. The program does not publish another event,
since that would execute the undefined behaviour; the count is enough to
show that the bus will call into a dead object the next time.

#### Unsubscribing by Token

The C answer is a token: `subscribe` returns an id, and the panel's
destructor passes it to `unsubscribe`. It works until the panel is
copied. The implicitly generated copy constructor copies the bus pointer
and the token member by member (C++20 [class.copy.ctor]; generating it
for a class with a user-declared destructor is deprecated, C++20
[depr.impldec], because of bugs like this one). Two objects now own one
token, breaking the rule of three of
[§2.4.1](02-classes-raii.md#241-ownership-and-copying), and the first destructor
removes the subscription the other relies on.

**Example 10.15** (Unsubscribing by token, and the copy that breaks it).
A panel opens and closes; then a second panel is copied and the copy is
destroyed:

```cpp
TokenPanel original(bus);
{
    TokenPanel copy = original; // implicit copy: same token, same captured this
} // the copy's destructor removes the original's subscription
```

```text
--- Example 10.15: Unsubscribing by token, and the copy that breaks it
open 1, closed 0
after a copy is destroyed: handlers 0, original's flashes 0
```

The destructor does its job for the simple case. After the copy dies, the
original panel is alive but deaf: the damage event published afterwards
reaches nobody. Had the copy outlived the original, the opposite bug would
appear: the original's destructor would remove the subscription while the
closure still pointed at the original. Manual tokens repeat every problem
of manual `free` from the C book, §7.2.2.

#### The Subscription Handle

C++'s answer is the one [Chapter 2](02-classes-raii.md) gave with `TextureHandle`: make
the token an object whose destructor gives the resource back. `subscribe`
returns a `Subscription` that holds the bus pointer, the type and the id;
its destructor unsubscribes; it cannot be copied, only moved, so there is
always exactly one owner. Marking `subscribe` `[[nodiscard]]` (C++20
[dcl.attr.nodiscard]) makes the compiler warn when the handle is thrown
away, which would unsubscribe at the end of the full expression.

```cpp
class Subscription {
public:
    Subscription(Subscription&& o) noexcept : bus_(o.bus_), type_(o.type_), id_(o.id_) { o.bus_ = nullptr; }
    Subscription& operator=(Subscription&& o) noexcept
    {
        if (this == &o) return *this;
        reset(); bus_ = o.bus_; type_ = o.type_; id_ = o.id_; o.bus_ = nullptr;
        return *this;
    }
    Subscription(const Subscription&) = delete;
    Subscription& operator=(const Subscription&) = delete;
    ~Subscription() { reset(); }
    void reset() { if (bus_) bus_->unsubscribe(type_, id_); bus_ = nullptr; }
private:
    EventBus* bus_ = nullptr;
    std::type_index type_ = typeid(void);
    std::size_t id_ = 0;
};
```

The lifetime of the edge now equals the lifetime of the subscriber: a
panel stores its `Subscription`s as members, and the panel's destructor
destroys them. The move constructor and move assignment follow the rule of
five of [§6.2.1](06-move-semantics.md#621-the-rule-of-five-in-vertexbuffer), and a moved-from handle holds a null bus pointer, so
its destructor does nothing.

**Example 10.16** (RAII subscriptions). `THEORY.md`'s first check: audio
subscribes for the whole run, the UI only inside a block that closes after
the first event:

```cpp
auto s_audio = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { ++audio; });
{
    auto s_ui = bus.subscribe<bk::Damaged>([&](const bk::Damaged& d) { ui += d.amount; });
    bus.publish(bk::Damaged{ 42, 12 });
    bus.dispatch();
} // s_ui destroyed: the UI panel closed
bus.publish(bk::Damaged{ 42, 5 });
bus.dispatch();
```

```text
--- Example 10.16: RAII subscriptions
audio heard 2 hits, UI saw 12 damage (unsubscribed by RAII after the first)
live handlers 1
```

Audio heard both hits; the UI saw only the first 12 points of damage,
because its handle unsubscribed when the block closed. Nothing had to
remember to call `unsubscribe`.

#### Move-Only Handles and a Moved this

Because a `Subscription` can be moved but not copied, it can live in a
`std::vector`, be returned from functions and be a member of a movable
class, and there is still exactly one owner of each edge. Two lifetime
rules remain. First, the bus must outlive every handle, since a handle's
destructor calls into the bus. Automatic objects are destroyed in the
reverse order of their construction (C++20 [stmt.jump];
[§2.2.1](02-classes-raii.md#221-scope-and-destructors)), so declaring the
bus before the subscribers is enough within a function; members are
destroyed in reverse order of declaration (C++20 [class.dtor]), so a class
that owns both declares the bus first. Second, moving the *handle* does not move what the
*closure* captured. A panel whose handlers capture `this` and which is
then moved has handles that belong to the new object and closures that
still point at the old one.

**Example 10.17** (Move-only handles and a moved this). A panel holds its
two handles in a `std::vector<Subscription>`, and its handlers capture a
pointer to the panel. The panel is then moved into a second object:

```cpp
Panel first;
first.subs.push_back(bus.subscribe<bk::Damaged>([p = &first](const bk::Damaged&) { ++p->seen; }));
first.subs.push_back(bus.subscribe<bk::PickedUp>([p = &first](const bk::PickedUp&) { ++p->seen; }));
Panel second = std::move(first); // the handles move; the captured pointer does not
```

```text
--- Example 10.17: Move-only handles and a moved this
Subscription copyable: no, nothrow movable: yes
after the move: moved-to panel saw 0, moved-from panel saw 2, handles 2
after clear(): live handlers 0
```

The handles moved: `second` owns both, and clearing its vector
unsubscribes both. The events, however, were counted by `first`, the
moved-from object. That is defined here only because `first` is still
alive; had it been a temporary, the handlers would write into a dead
object. The rule: an object whose handlers capture `this` must not move.
Delete its move operations, or allocate it once with `std::make_unique`
and move only the pointer. The handle's moves are `noexcept`, so a growing
`std::vector` of handles keeps its strong exception guarantee
([§6.2.3](06-move-semantics.md#623-noexcept-and-the-containers)).

#### Exercises

**Exercise 10.14.** Find the bug:

```cpp
std::vector<HealthPanel> panels;
for (int i = 0; i < 4; ++i) panels.emplace_back(bus); // each subscribes [this]
```

<details><summary>Answer</summary>

Each panel's closure captures the panel's address inside the vector. When
`emplace_back` exceeds the capacity, the vector reallocates and moves the
panels to new storage (C++20 [vector.modifiers]), and the closures keep
pointing at the old storage, which has been freed. The next event writes
into freed memory. Fixes: `reserve(4)` first (fragile), store
`std::unique_ptr<HealthPanel>` so panels never move, or make panels
non-movable and subscribe through RAII handles.

</details>

**Exercise 10.15.** The first version of the `Subscription` in the
course's `theory_examples.cpp` had no `if (this == &o)` test in its move
assignment. What does `s = std::move(s);` do to an active subscription?

<details><summary>Answer</summary>

`reset()` runs first and unsubscribes; then `bus_ = o.bus_` copies the
pointer that `reset()` has just nulled, because `o` is `*this`. The handle
ends empty and the handler is gone. Self-move happens through aliases such
as `v[i] = std::move(v[j])` with `i == j`. The object stays valid, which is
all C++20 [lib.types.movedfrom] asks of library types, but losing the
subscription is a surprise. The program reproduces the two steps (empty
handle, 0 live handlers) and checks that the guarded version, which
`theory_examples.cpp` now has, keeps it.

</details>

### 10.3.2 Changing the Handler List During Dispatch

Handlers subscribe and unsubscribe from inside handlers all the time: a
panel closes when the player dies, a boss spawns minions that subscribe to
its events. Meanwhile the dispatcher is iterating the list they change.

#### What Invalidates an Iterator

An iterator, pointer or reference into a container is *invalidated* when
the standard no longer guarantees that it refers to the element; using it
afterwards is undefined behaviour.
[§8.1.3](08-ecs.md#813-deferred-destruction) gave the rule for erasing;
for inserting, which is what a subscribing handler does:

- `std::vector::push_back` invalidates every iterator, pointer and
  reference if the new size exceeds the capacity, because the elements
  move to a new block (C++20 [vector.modifiers]).
- `std::unordered_map` insertion that causes a *rehash* invalidates all
  iterators but no pointers or references to elements (C++20 [unord.req]):
  nodes stay where they are, only the bucket array is rebuilt.
- `std::deque::push_back` invalidates all iterators but no references to
  existing elements (C++20 [deque.modifiers]).

The course's first `dispatch` looped with `for (const Handler& handler :
it->second)`, which holds two iterators into the vector. If a handler
subscribes another handler to the same event type when the vector is
full, `push_back` reallocates, the loop continues with dangling iterators,
and the running handler itself has been moved away. That was undefined
behaviour, reachable from any handler that subscribes; the current
`main.cpp` loops by index and copies each handler before calling it.

**Example 10.18** (What invalidates an iterator). The program shows each
rule without breaking it: it counts the allocation made by a `push_back`
beyond the capacity, keeps a pointer to an `unordered_map` element across
a rehash, and a pointer to the front of a `deque` across a thousand
appends:

```text
--- Example 10.18: What invalidates an iterator
vector: capacity 2 -> 4, new blocks allocated by the third push_back: 1
unordered_map: rehashed yes, old reference still valid: yes (value 10)
deque: reference to front after 1000 push_back: valid
```

libstdc++ doubles a vector's capacity on growth, so 2 becomes 4 and all
elements move to the one new block. The map's pointer and the deque's
pointer still compare equal to the element's current address and read the
right value, as the standard promises. For the vector the program counts
the allocation instead of comparing the old pointer, because after
deallocation the old pointer is an *invalid pointer value*, and even
comparing it is implementation-defined (C++20 [basic.stc]).

#### Mark Dead, Compact Later

`bk::EventBus`, after `theory_examples.cpp`, applies three rules:

1. *Index-based iteration.* `deliver` re-reads `list[i]` and
   `list.size()` after every call, so appends are harmless.
2. *Copy before calling.* `auto fn = list[i].fn; fn(e);` calls a copy, so
   the callee survives a reallocation of the vector.
3. *Mark dead, compact later.* `unsubscribe` only sets `alive = false`;
   `compact()` erases dead handlers after the whole dispatch.

The first version of `theory_examples.cpp` needed one correction. Its
`deliver` kept the map iterator `it` across handler calls; a handler that
subscribes to a *new* event type may rehash the map, which invalidates
`it`. The book's version, like the course's code now, takes a reference
once, `std::vector<Handler>& list = it->second;`, which
survives a rehash.

**Example 10.19** (Unsubscribing and subscribing during dispatch).
`THEORY.md`'s third check: a handler unsubscribes itself while two events
are queued. Then a handler subscribes a new handler from inside a
delivery:

```cpp
EventBus::Subscription self;
self = bus.subscribe<bk::Damaged>([&](const bk::Damaged&) { ++once; self.reset(); });
bus.publish(bk::Damaged{ 1, 1 });
bus.publish(bk::Damaged{ 1, 1 });
bus.dispatch();
```

```text
--- Example 10.19: Unsubscribing and subscribing during dispatch
self-unsubscribing handler, 2 events queued: ran 1 time(s)
stored handlers before dispatch 1, after compaction 0
handler added during delivery ran in that same delivery: yes
```

The first delivery runs the handler, which marks itself dead; the second
delivery skips it; `compact()` then removes it. The handler added during a
delivery runs in that same delivery, because the index loop sees the
longer vector. Whether that is desirable is a design choice; a bus that
wants "subscriptions take effect next event" records the size before the
loop and stops there, as the course's `main.cpp` does.

#### Exercises

**Exercise 10.16.** Why does `unsubscribe` only mark the handler dead
instead of erasing it at once?

<details><summary>Answer</summary>

Because it may be called from inside `deliver`, which is iterating the
vector by index. Erasing element `j ≤ i` shifts the later elements left,
so the loop would skip the handler after the erased one; erasing the
running handler destroys the closure that is executing. Marking moves
nothing; compaction after the loop does the erasing when
nothing is iterating.

</details>

**Exercise 10.17.** `bk::EventBus` copies each handler before calling it.
How many heap allocations does `dispatch()` make for three `Damaged`
events delivered to one handler whose closure captures three references?
How would you avoid them?

<details><summary>Answer</summary>

Six, two per delivery. The stored handler is a lambda holding the user's
`std::function` (32 bytes, not trivially copyable), so its copy allocates
once for the wrapper and once more for the inner `std::function`'s 24-byte
closure. The program counts 6. To avoid them, call the handler in place
and keep handlers where appends do not move them: a `std::deque<Handler>`
(push_back keeps references, C++20 [deque.modifiers]) or a vector of
`std::unique_ptr<Handler>`.

</details>

## 10.4 Input

Input is the one event source that comes from outside the program. This
sub chapter maps raw device codes to game actions, then follows those
actions through time: held versus pressed, into a fixed-step simulation,
and into a recording that replays the game.

### 10.4.1 From Keys to Actions

Raw key codes are a property of the hardware and the player's preferences;
`Jump` is a property of the game. Keeping them apart is the whole idea.

#### The Binding Table

The course never lets gameplay code read keys. A single table maps keys
to an `enum class Action { MoveLeft, MoveRight, Jump, Fire }`, and gameplay
reads actions:

```cpp
const std::unordered_map<char, Action> bindings = {
    { 'a', Action::MoveLeft }, { 'd', Action::MoveRight },
    { 'w', Action::Jump },     { ' ', Action::Fire },
};
for (char key : keys_this_frame) {
    auto it = bindings.find(key);
    if (it != bindings.end()) std::cout << action_name(it->second) << " ";
    else std::cout << "(unbound:'" << key << "') ";
}
```

This is one more inversion of dependencies, like the bus's: gameplay
depends on `Action`, the platform layer depends on `Action`, and neither
depends on the other. A keyboard layout change, a gamepad, a touch screen
or an accessibility remapping then touches one table. The analogy is a
switchboard operator who connects whatever line rings to the right desk:
the desks never learn the phone numbers.

**Example 10.20** (The course's binding table). The last line of
`demo_events_and_input`, and a count from an independent translation:

```text
--- Example 10.20: The course's binding table
keys pressed: "adw x" -> actions: MoveLeft MoveRight Jump Fire (unbound:'x')
bound 4, unbound 1
```

Four keys map to four actions; `x` is reported as unbound rather than
silently ignored. The program translates the same string with its own
loop and checks that it matches the course's line exactly.

#### Rebinding and Several Devices

A real table is keyed by device and code, not by `char`. `bk::InputMap`
uses a small `Binding` struct as the key, which needs an equality operator
(C++20's defaulted `operator==`) and a hash function object:

```cpp
struct Binding {
    Device device;
    int code;
    bool operator==(const Binding&) const = default;
};
std::unordered_map<Binding, Action, BindingHash> table_;
```

Several keys may map to one action, and the same code on two devices
makes two different keys. Rebinding is erasing one entry and inserting
another. The reverse question, "which keys trigger `Jump`?", is needed to
draw "Press K to jump" on screen; it scans the table and sorts the answer,
so that the text does not depend on the hash map's iteration order of
[§10.2.3](10-events-input.md#1023-ordering-and-determinism).

**Example 10.21** (Rebinding keys and adding a gamepad). The four course
bindings plus four gamepad buttons; then the player rebinds Jump from `w`
to `k`, moves space from Fire to Jump, and puts Fire on `f`:

```text
--- Example 10.21: Rebinding keys and adding a gamepad
bindings: 8, keys for Jump: "w"
after rebinding: 9, keys for Jump: " k", keys for Fire: "f"
'w' is now unbound; gamepad A is Jump
```

Eight bindings become nine: `w` goes, `k` and `f` arrive, and space is
rebound in place, since a key maps to one value. Jump now has two keys,
space and `k`; the gamepad binding was never touched.

#### Exercises

**Exercise 10.18.** What does the course's loop print for the keystrokes
`"dd wq"`?

<details><summary>Answer</summary>

`MoveRight MoveRight Fire Jump (unbound:'q')`. Each character is looked up
on its own; repeated keys produce repeated actions. The program checks
the string.

</details>

**Exercise 10.19.** In a menu, `w` should move the cursor up, while in
gameplay it jumps. Design the input map for this without `if (in_menu)`
tests in gameplay code.

<details><summary>Answer</summary>

Give each *context* (menu, gameplay, vehicle) its own binding table and
keep a stack of active contexts; a key is looked up from the top down, and
the first table that binds it consumes it. Opening the menu pushes its
context, closing it pops.

</details>

### 10.4.2 Input over Time

A key is not an event but a *signal*: a value, down or up, that changes
over time. The engine samples it once per frame, and the simulation runs
at a fixed step that is not the frame rate. This section connects the
three clocks.

#### Held, Pressed and Released

Sampling each action once per frame gives a sequence of booleans.
*Held* is the level: is the button down now? *Pressed* is the rising edge:
down now, up in the previous frame. *Released* is the falling edge. With
two consecutive frames kept as bit sets, all three are bit operations:

```cpp
bool held(Action a) const     { return curr[bit(a)]; }
bool pressed(Action a) const  { return curr[bit(a)] && !prev[bit(a)]; }
bool released(Action a) const { return !curr[bit(a)] && prev[bit(a)]; }
```

Moving uses *held*: the character walks as long as the key is down.
Jumping uses *pressed*: holding the key must not make the character jump
again on every frame. In signal-processing terms the edge detector is the
difference `x[n] − x[n − 1]` of the sampled signal, positive for a press
and negative for a release. Computing it needs one frame of memory,
`prev`: the same unit delay `z⁻¹` that the double-buffered bus put into
every event edge.

**Example 10.22** (Held, pressed and released). The jump button follows
the pattern `0 1 1 1 0 1` over six frames:

```text
--- Example 10.22: Held, pressed and released
frame     0 1 2 3 4 5
held      0 1 1 1 0 1
pressed   0 1 0 0 0 1
released  0 0 0 0 1 0
```

Two presses (frames 1 and 5) and one release (frame 4), although the
button was down for four frames. A tap shorter than one frame, down and up
between two samples, is invisible to this scheme; platform layers that
receive key-down and key-up events count such taps separately so that they
are not lost.

#### Input in a Fixed-Step Loop

[§9.2.1](09-game-loop.md#921-the-accumulator-loop) decoupled the
simulation from the frame rate: each frame adds
its real duration to an accumulator and runs as many fixed steps as fit,
which may be none or several: in the course's `demo_game_loop` the 8 ms
frame runs no step and the 41 ms frame runs three. Input is sampled per frame but consumed per step, and
that mismatch has two failure modes. If gameplay asks "was jump pressed
this frame?" inside each step, a frame with zero steps loses the press, and
a frame with three steps jumps three times. The fix is to *latch* presses:
the frame adds each press to a pending count, and each step consumes at
most one.

**Example 10.23** (A tap and a fixed-step loop). Four frames run 1, 0, 3
and 1 steps; the player taps jump in frames 1 and 2. In the output, `J` is
a step that jumped, `.` a step that did not, and `|` the end of a frame:

```text
--- Example 10.23: A tap and a fixed-step loop
steps per frame 1 0 3 1, taps in frames 1 and 2
poll the frame's edge in every step: .||JJJ|.|  jumps 3
latch the edge, consume once:        .||JJ.|.|  jumps 2
```

Polling loses the first tap, because frame 1 ran no step, and triples the
second. Latching delivers both taps, each exactly once, in the first steps
that run after them. A latch is the per-step version of the deferred event
queue: the frame publishes, the step dispatches.

#### Recording and Replaying Actions

A deterministic fixed-step simulation is fully determined by its initial
state and its actions per step, so recording the actions records the
game. Engines build replays, lockstep multiplayer (every machine runs the
same steps on the same inputs) and reproducible bug reports this way. Two
choices make it work: record *actions*, not keys, so that the bindings do
not matter; and record them *per step*, not per frame, so that the frame
rate does not matter. Storing only the steps where the action set changes
keeps the log small.

**Example 10.24** (Recording and replaying actions). A seeded
`std::mt19937` plays a "player" who toggles one action at random about
once every eight steps for 600 steps (10 s at 60 Hz). A small runner
simulation consumes the actions; the log stores `(step, actions)` only on
change. The replay starts from a fresh runner and the log:

```text
--- Example 10.24: Recording and replaying actions
600 steps, 92 log entries
live:   x 56, shots 401, checksum ead94828
replay: x 56, shots 401, checksum ead94828
```

Ninety-two entries reproduce six hundred steps exactly, including the
32-bit FNV-1a checksum of the final state, the hash family that
[§9.4.3](09-game-loop.md#943-a-testable-deterministic-loop) used, in its
64-bit form, to compare replays. The seed makes the "player"
reproducible too: `std::mt19937` is fully specified by the standard
(C++20 [rand.predef]), so this output is the same with every conforming
library. A replay breaks as soon as anything outside the log influences a
step: the frame time, a `float` clock that drifts as in
[§9.4.2](09-game-loop.md#942-float-clocks), or a
hash map iterated in address order (Example 10.13).

#### Exercises

**Exercise 10.20.** The fire button follows `1 1 0 0 1 1 1 0` in frames 0
to 7, and was up before frame 0. In which frames is it *pressed* and in
which *released*?

<details><summary>Answer</summary>

Pressed in frames 0 and 4 (rising edges, counting the "up" before frame
0); released in frames 2 and 7. The program checks both lists.

</details>

**Exercise 10.21.** Why does Example 10.24 record per step rather than per
frame, and actions rather than keys? What else must be recorded for a
replay to survive a change of frame rate?

<details><summary>Answer</summary>

Per step, because the simulation consumes input per step and the number
of steps per frame depends on real frame times, which differ on every run.
Actions, because bindings can change between recording and playback. If
the simulation is purely a function of its steps and actions, nothing else
is needed; anything else it reads, such as random numbers, must come from
a seeded generator stored with the replay, and the renderer's
interpolation factor must never feed back into the simulation.

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- E. Gamma, R. Helm, R. Johnson and J. Vlissides, *Design Patterns:
  Elements of Reusable Object-Oriented Software*, Addison-Wesley, 1994.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*,
  3rd ed., Prentice Hall, 2010.
