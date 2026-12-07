# Chapter 8 — The Entity Component System

[Chapter 5](05-polymorphism.md#511-inheritance-and-overriding) built the engine's first model of a game object: an abstract
class `Enemy` with virtual functions, and derived classes `Goblin` and
`Dragon` that override them. That design answers the question "what *is*
this object?" with a type, fixed at compile time. Games keep asking a
different question: "what can this object *do* right now?" A crate that can
be destroyed, an arrow that flies but has no health, a goblin that is
frozen for two seconds and then walks again. Each of those is a different
combination of abilities, and combinations do not fit into a tree of
classes. This chapter introduces the architecture that most modern engines
use instead, the *entity component system* (ECS): an object becomes a bare
identifier, its abilities become plain data records attached to that
identifier, and its behaviour becomes a set of functions that run over all
records of the right kinds.

The ECS is also where the data-layout lessons of [Chapter 7](07-memory-performance.md#732-two-layouts-of-the-same-data) pay off. That
chapter measured that a loop over a struct of arrays (SoA) streams through
memory, while a loop over an array of structs (AoS) drags unused bytes
through the cache. An ECS is the engine-wide version of that observation.
We start from the course's own `World`, which stores each component type
in a `std::unordered_map`, and then build an *archetype* store in which
every combination of components that occurs gets its own table of dense
columns. In THEORY.md's measurement the same movement update runs eight
times faster on the second design, with bit-identical results.

After this chapter you can compose game objects from components and write
systems over them; explain why a column scan beats a hash-map join;
implement an archetype table with its entity-to-row index and the
swap-remove that keeps it correct; apply the invalidation rules
(C++20 [unord.req], C++20 [vector.modifiers]) that make structural changes
during iteration dangerous; batch those changes in a command buffer; and
choose between archetypes, sparse sets and generational handles. [Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s game loop
decides when systems run (once per fixed time step), [Chapter 10](10-events-input.md#1021-immediate-versus-deferred-dispatch)'s event
bus defers delivery for the same reason this chapter defers destruction,
and [Chapter 14](14-concurrency.md#1423-parallel-algorithms-on-the-pool) builds the job system with which an engine runs systems
such as movement on several cores.

All examples come from `book/examples/ch08.cpp`, which includes the
course's `main.cpp` and checks every number quoted here under
AddressSanitizer and UndefinedBehaviorSanitizer. The platform is x86-64
Linux with GCC 13.3 and libstdc++; where a number depends on the library
(a bucket count, a growth factor, the size of `std::function`), the text
says so.

## 8.1 Composition over Inheritance

This sub chapter replaces the class hierarchy with entities, components
and systems, reads the course's `World`, and ends with the first
structural-change problem: destroying entities during iteration.

### 8.1.1 Entities, Components and Systems

The section defines the three parts of an ECS and runs the course's
`demo_ecs`.

#### From Class Trees to Component Sets

Suppose the game has three independent abilities: an object may have a
place in the world (a *transform*), it may move (a *velocity*), and it may
take damage (a *health* value). With inheritance, each combination that
the game needs becomes a class: `MovingThing`, `MovingDamageableThing`,
`StaticDamageableThing`, and so on. Three yes-or-no abilities give `2³ = 8`
combinations. Ten abilities give 1024. Worse, the combinations do not form
a tree. A flying fire enemy is both a flying enemy and a fire enemy, which
in C++ means multiple inheritance and, when both share a base `Enemy`, the
"diamond" with its virtual base classes. And when a goblin is frozen by a
spell, its *type* cannot change at run time: the properties of a C++ object,
its type among them, are fixed when it is created (C++20 [intro.object]).

The ECS answer is *composition*. An *entity* is only an identifier. A
*component* is a plain data record of one kind (a transform, a velocity, a
health value), and an entity "has" a component when a record of that kind
is stored under its identifier. A *system* is a function that processes
every entity holding a particular set of components. The analogy is a
spreadsheet. Each row is an entity, each column is a component type, and a
cell is either filled or empty. A system is a formula that runs down the
rows where the columns it needs are all filled. Adding a new ability adds
a column; giving an existing entity an ability fills a cell.

**Example 8.1** (Component sets against class trees). The program lists
every subset of three component types, the sets an entity can have, and
counts the subsets for ten types:

```text
--- Example 8.1: Component sets against class trees
3 component types (T = transform, V = velocity, H = health):
  {} {T} {V} {T,V} {H} {T,H} {V,H} {T,V,H}
  -> 8 possible component sets, 7 non-empty
10 component types -> 1024 sets: 10 structs, or up to 1024 classes
```

With components, ten abilities cost ten `struct` definitions, and any of
the 1024 combinations is available at run time without writing code for
it. With a class per combination, the code grows with the number of
combinations the game happens to need, and none can be added while the
game runs. The program enumerates the masks `0` to `2ᵏ − 1` and checks the
counts against `2³` and `2¹⁰`.

#### Components Are Plain Data

The course's components are three small `struct`s:

```cpp
using Entity = std::uint32_t;

/* Components are pure data — no methods, no virtuals. */
struct TransformComp {
    Vec2 position;
    float rotation = 0.0f;
};

struct VelocityComp {
    Vec2 value;
};

struct HealthComp {
    int hp = 100;
};
```

"Plain data" has a precise meaning in C++, and it is worth stating,
because it is what lets an engine store, copy and move components in bulk.
Each of these types is an *aggregate* (C++20 [dcl.init.aggr]): it has no
user-declared constructors, no virtual functions, no private or protected
data members and no base classes, so
`HealthComp{ 30 }` initializes `hp` directly, member by member, exactly as
a C `struct` initializer would. Each is *trivially copyable* (C++20
[class.prop]): copying one is the same as copying its bytes with
`std::memcpy`, so a `std::vector` of them can relocate its elements with a
block copy. Each is *standard-layout* (C++20 [class.prop]), so the members
sit in declaration order with the same layout C would give them. And none
is *polymorphic*: there is no vtable pointer of the kind [Chapter 5](05-polymorphism.md#521-the-vptr-and-the-itanium-vtable) laid out,
so `sizeof` is just the fields plus padding.

One property is missing: the types are not *trivially default
constructible*. A default constructor is trivial only if no data member
has a *default member initializer* (C++20 [class.default.ctor]), and
`= 0.0f` and `= 100` are exactly that. The consequence is small but real:
`HealthComp h;` sets `hp` to 100 rather than leaving it indeterminate, so
a component is never born with garbage, at the price that creating a
million of them writes a million values.

**Example 8.2** (Components are plain data). The program prints the sizes
and asks the compiler about each property through `<type_traits>`:

```text
--- Example 8.2: Components are plain data
sizeof: Entity 4, Vec2 8, TransformComp 12, VelocityComp 8, HealthComp 4
alignof: TransformComp 4, HealthComp 4
aggregate: yes, trivially copyable: yes, standard layout: yes
trivially default constructible: no (default member initializers), polymorphic: no
HealthComp{}.hp = 100, TransformComp{}.rotation = 0.0
```

`TransformComp` is three `float`s with no padding, 12 bytes aligned to 4.
`Vec2` has member functions (`length`, `normalized`), but non-virtual
member functions occupy no storage, so `Vec2` is still two `float`s. The
program checks each size against `sizeof(float)` and `sizeof(int)`.

#### Systems Are Functions

A system in the course is a free function that takes the `World` by
reference. `movement_system` adds `velocity · dt` to the position of every
entity that has both a velocity and a transform; `poison_system` subtracts
a fixed damage from every entity with health; `reap_system` destroys every
entity whose health has dropped to zero or below. None of them mentions
players, arrows or chests. An arrow moves because it has a velocity and a
transform, not because it is an `Arrow`. Adding a new mechanic, say
regeneration, means writing one new function; nothing else in the engine
changes. Compare [Chapter 5](05-polymorphism.md), where adding an ability to some enemies meant
editing a base class and every class that overrides it.

`demo_ecs` builds three entities purely by filling cells: a player with
transform, velocity and health; an arrow with transform and velocity only;
a chest with transform and health only. It then runs three frames of
`movement_system(world, 0.5f)`, `poison_system(world, 6)` and
`reap_system(world)`.

**Example 8.3** (The course's demo_ecs). The program calls the course's
`demo_ecs` unchanged, then replays the same frames on a second `World` and
checks every position and hit point against a hand computation:

```text
--- Example 8.3: The course's demo_ecs
entities: player(move+hp), arrow(move), chest(hp) — 3 total
frame 1: player at (1.0, 0.5), arrow at (10.0, 5.0), reaped 0 entities
frame 2: player at (2.0, 1.0), arrow at (15.0, 5.0), reaped 1 entities
frame 3: player at (3.0, 1.5), arrow at (20.0, 5.0), reaped 0 entities
entities remaining: 2 (the chest died to poison on frame 2)
player hp after 3 frames: 12
```

Each frame moves the player by `(2, 1) · 0.5 = (1, 0.5)` and the arrow by
`(10, 0) · 0.5 = (5, 0)`. The chest starts with 10 hit points and loses 6
per frame: 4 after frame 1, −2 after frame 2, when `reap_system` removes
it. The player keeps `30 − 18 = 12`. The arrow is never poisoned (no
`HealthComp`) and the chest never moves (no `VelocityComp`): the data an
entity carries decides which systems touch it.

#### Exercises

**Exercise 8.1.** The game adds a fourth optional component, `SpriteComp`.
How many component sets can an entity have now, and how many new `struct`s
did that cost?

<details><summary>Answer</summary>

`2⁴ = 16` sets (15 non-empty), for one new `struct`. Each added component
type doubles the number of combinations; with inheritance, each
combination the game uses would be a class.

</details>

**Exercise 8.2.** A programmer adds `bool dirty = false;` after `rotation`
in `TransformComp`. What is the new `sizeof`? What if `dirty` is declared
first instead?

<details><summary>Answer</summary>

16 bytes in both cases. After `rotation`, 13 bytes of fields are padded to
a multiple of the alignment, 4. Declared first, `dirty` occupies byte 0,
three padding bytes follow so that `position` starts at offset 4, and the
total is again 16. The program checks both with `sizeof`.

</details>

**Exercise 8.3.** Predict the frame on which the chest is reaped if
`demo_ecs` calls `poison_system(world, 5)` instead of 6.

<details><summary>Answer</summary>

Still frame 2. The chest goes from 10 to 5 to 0, and `reap_system` tests
`hp <= 0`, so exactly zero counts as dead. Had the test been `hp < 0`, the
chest would survive until frame 3.

</details>

### 8.1.2 The Course's World: One Hash Map per Component

The course stores components in the simplest container that maps an
identifier to a record. This section looks inside that container, at one
trap in its interface, and at what a system pays to combine two of them.

#### One Hash Map per Component Type

`World` owns the entities and three public tables:

```cpp
class World {
public:
    Entity create_entity()
    {
        Entity e = next_id_++;
        alive_.push_back(e);
        return e;
    }
    void destroy_entity(Entity e)
    {
        alive_.erase(std::remove(alive_.begin(), alive_.end(), e), alive_.end());
        transforms.erase(e);
        velocities.erase(e);
        healths.erase(e);
    }
    std::size_t entity_count() const { return alive_.size(); }

    std::unordered_map<Entity, TransformComp> transforms;
    std::unordered_map<Entity, VelocityComp> velocities;
    std::unordered_map<Entity, HealthComp> healths;

private:
    Entity next_id_ = 1;
    std::vector<Entity> alive_;
};
```

A `std::unordered_map` is a *hash table* ([§4.3.1](04-templates-stl.md#431-containers) used one for the
texture registry). It computes `std::hash<Entity>{}(e)` (C++20 [unord.hash]), reduces
the result to a *bucket* index, and keeps the elements that land in the
same bucket in a chain. In libstdc++ every element is a separately
allocated *node* holding the key, the value and a pointer to the next
node, and all nodes of the table form one singly linked list; iteration
walks that list. The standard specifies none of this layout. It specifies
the interface and the complexity: average O(1) lookup, worst case O(n). It
also leaves the *iteration order* unspecified, so a system that iterates a
table must not depend on the order in which it sees entities.

Think of the hash map as a cloakroom. The ticket number (the entity)
decides the hook (the bucket), and fetching one coat is quick. Inspecting
every coat in the room is slow, because the coats hang wherever their
tickets sent them.

**Example 8.4** (Inside one component table). Five entities are inserted
in order 1 to 5, then the table is iterated; a second table holds 200 000
keys:

```text
--- Example 8.4: Inside one component table
inserted keys 1 2 3 4 5; iteration visits: 5 4 3 2 1
std::hash<Entity>{}(42) = 42; bucket_count = 13; bucket of key 3 = 3
200000 keys: bucket_count = 351061, load_factor = 0.570, max_load_factor = 1.0
```

Three library facts show up. First, libstdc++ hashes integers by the
identity function, and its bucket counts are primes (13, 351 061), with
the bucket index `hash mod bucket_count`. Second, the iteration order here
is the reverse of the insertion order; another library, or another set of
keys, gives another order, which is why the standard leaves it
unspecified. Third, the *load factor* `size / bucket_count` stays at or
below `max_load_factor()`, which is 1.0 by default (C++20 [unord.req]; the
default 1.0 is in [unord.map.cnstr]);
when an insertion would exceed it, the table *rehashes* into more buckets.

#### Reading a Component: find, contains and the operator[] Trap

There are three ways to ask a map for the component of entity `e`.
`world.healths.find(e)` returns an
iterator, `end()` if there is no entry. `world.healths.contains(e)` (new
in C++20) returns a `bool`. `world.healths[e]` returns a reference to the
value, and if there is no entry it *inserts one*: C++20 [unord.map.elem]
defines `operator[](k)` as `try_emplace(k).first->second`, which creates a
*value-initialized* `HealthComp` (C++20 [dcl.init]), here with `hp = 100`.
`operator[]` has no `const` overload for exactly this reason. Example 4.16
met the same trap in the asset registry.

In an ECS, inserting a component is a gameplay event. Asking "how healthy
is the arrow?" with `operator[]` gives the arrow a health bar, and from
the next frame on, `poison_system` and `reap_system` treat it as a living
thing. The read has silently changed what the arrow *is*. C has no
equivalent trap because C has no overloaded subscript with side effects.

**Example 8.5** (operator[] creates a component). An arrow has a transform
and a velocity. The program reads its health with `operator[]`:

```text
--- Example 8.5: operator[] creates a component
healths.size() = 0, contains(arrow): no
after reading w.healths[arrow].hp (= 100): healths.size() = 1
after poison_system(w, 6): arrow hp = 94
find() on a fresh world: end(), healths.size() = 0
```

The read returned 100, the default from `HealthComp`'s member
initializer, and the table grew to one entry. The poison system then
damaged the arrow. `find` leaves the table untouched. The course's
`demo_ecs` does use `world.transforms[player]` to print positions, which
is harmless only because every printed entity already has a transform.
The rule: use `find` or `contains` to read, `operator[]` or
`try_emplace` only when inserting is the intent.

#### The Join in movement_system

`movement_system` needs two components per entity. It iterates one table
and looks up the other:

```cpp
static void movement_system(World& world, float dt)
{
    for (auto& [entity, vel] : world.velocities) {
        auto it = world.transforms.find(entity);
        if (it != world.transforms.end()) {
            it->second.position += vel.value * dt;
        }
    }
}
```

In database terms this is a *join*: combine two tables on a shared key,
here the entity. The loop uses a *structured binding*
(C++20 [dcl.struct.bind]): `auto& [entity, vel]` names the two members of
each `std::pair<const Entity, VelocityComp>` element, by reference, so
`vel` is the stored velocity and not a copy. Every iteration then pays a
full hash lookup: hash the key, divide by the prime bucket count, load the
bucket, follow the chain, compare keys. Each of those loads depends on the
previous one, so the processor cannot start the next until the last
arrives. The pointer chase of [§7.1.2](07-memory-performance.md#712-measuring-latency-with-a-pointer-chase) measured exactly this pattern: the time
per step is the latency of wherever the next node happens to live, not the
bandwidth of streaming memory.

The loop iterates `velocities` and probes `transforms`, which is the right
choice when fewer entities move than have positions: the number of probes
equals the size of the table being iterated.

**Example 8.6** (Counting the join in movement_system). In a world of
1000 entities with ids 1 to 1000, entities not divisible by 4 get a
transform and entities divisible by 3 get a velocity. An instrumented copy
of `movement_system` counts its lookups, and its result is compared with
the course's function on an identical world:

```text
--- Example 8.6: Counting the join in movement_system
1000 entities: 750 transforms, 333 velocities
one movement frame: 333 finds, 250 hits, 83 misses; matches movement_system: yes
```

The hand count agrees. There are `⌊1000/3⌋ = 333` multiples of 3, so 333
lookups. A lookup misses when the entity is also a multiple of 4, that is
a multiple of 12: `⌊1000/12⌋ = 83` misses and 250 hits. A miss costs a
full lookup and does nothing. The join's cost is set by the table it
iterates, not by the number of entities that actually move.

#### Exercises

**Exercise 8.4.** Rewrite `movement_system` to iterate `transforms` and
probe `velocities`. How many lookups does it make in Example 8.6's world,
and which version is better there?

<details><summary>Answer</summary>

It makes 750 lookups (one per transform), of which 250 hit. The course's
version makes 333. In general, iterate the smaller table and probe the
larger one; production sparse-set ECS libraries make that choice
automatically ([§8.3.3](08-ecs.md#833-handles-and-the-design-space)).

</details>

**Exercise 8.5.** Find the bug: a debugging line
`std::cout << world.healths[entity].hp << "\n";` is added inside the loop
of `movement_system`.

<details><summary>Answer</summary>

`operator[]` inserts a `HealthComp{100}` for every moving entity that had
no health, such as arrows, which then take poison damage and can be
reaped. Use `auto it = world.healths.find(entity)` and print only when
`it != world.healths.end()`. Had the debugging line been inside a loop
over `healths` itself, the insertion could also rehash the table and
invalidate the loop's iterator (C++20 [unord.req]), which is undefined
behaviour.

</details>

**Exercise 8.6.** The course's `World` makes its tables public. Name an
invariant that this makes impossible to enforce, and say how a production
ECS interface avoids the problem.

<details><summary>Answer</summary>

"Every component belongs to a live entity." Any code can write
`world.healths[12345]` for an id that was never created, or for one that
was destroyed, and the component lives on as an orphan. A production
interface keeps storage private and offers `add<T>(e, value)`,
`get<T>(e)` returning a pointer or `nullptr`, and `remove<T>(e)`, each of
which checks that `e` is alive ([§2.1.2](02-classes-raii.md#212-encapsulation-and-invariants)'s encapsulation argument applied
to the ECS).

</details>

### 8.1.3 Deferred Destruction

Destroying an entity removes entries from tables. If a system is walking
one of those tables at the time, the walk can break. This section states
the exact rule and measures what the course's destroy costs.

#### Erasing While Iterating

The rule for unordered containers is precise (C++20 [unord.req]): `erase`
invalidates only iterators and references to the erased elements;
insertion never invalidates references to elements, but if it causes a
rehash, it invalidates every iterator. So erasing *other* elements during
a loop is fine. Erasing the element under the loop's own iterator is not,
because the loop's next step increments that iterator.

The tempting loop is exactly that mistake:

```cpp
for (auto& [e, h] : world.healths)          // not run: undefined behaviour
    if (h.hp <= 0) world.destroy_entity(e);  // erases the current element
```

A range-based `for` (C++20 [stmt.ranged]) is shorthand for a loop over a
hidden iterator `__begin` with `++__begin` at the end of each iteration.
`destroy_entity` erases the element `__begin` points to, and `++__begin`
then increments an invalid iterator. In libstdc++ that reads the `next`
pointer of a freed node, the use-after-free that AddressSanitizer reports.
There are three correct patterns. The course's `reap_system` collects the
dead into a `std::vector<Entity>` first and destroys them after the loop:
*deferred destruction*. The classic container pattern uses the iterator
that `erase` returns, which points to the element after the erased one.
And C++20 adds `std::erase_if(map, pred)` (C++20 [unord.map.erasure]),
which does the second pattern for you.

**Example 8.7** (Three ways to erase while iterating). Ten entities with
transforms and health; those with an id divisible by 3 have 0 hit points.
Three worlds are cleaned by the three patterns:

```text
--- Example 8.7: Three ways to erase while iterating
removed: reap_system 3, erase(it) loop 3, std::erase_if 3
survivors identical: yes; survivors: 1 2 4 5 7 8 10
```

All three remove entities 3, 6 and 9. Only `reap_system` can call the
general `destroy_entity`, though: the other two must erase from the walked
table through its iterator and from the other tables by key. Collecting
first separates the decision ("who dies") from the structural change ("remove them"), and that separation is the pattern
this chapter meets again in [§8.3.2](08-ecs.md#832-batching-structural-changes).

DOCUMENTATION.md says that destroying while iterating "would invalidate
the map being walked". The precise rule is narrower: only the iterator to
the erased element becomes invalid, which happens to be the loop's own.

#### The Cost of Destroying One at a Time

`destroy_entity` removes `e` from `alive_` with the *erase-remove idiom*:
`std::remove` (C++20 [alg.remove]) shifts every element not equal to `e`
forward and returns the new logical end, and `vector::erase` cuts off the
tail. `std::remove` must examine every element, so one call costs O(n) for
n live entities, and destroying k entities one at a time costs O(k · n).
The three `unordered_map::erase` calls are O(1) on average.

**Example 8.8** (The cost of destroying one at a time). In a world of
10 000 entities, every tenth has 0 hit points. `reap_system` destroys
them; a second world replays the same destroys and adds up `alive_`'s size
at each call:

```text
--- Example 8.8: The cost of destroying one at a time
reap_system destroyed 1000 of 10000; 9000 remain; transforms 9000, healths 9000
alive_ elements scanned by 1000 erase-remove calls: 9500500
one batched remove_if pass would scan: 10000
```

The closed form is `Σ_{k=0}^{999} (10000 − k) = 1000 · 10000 − 999 · 1000/2
= 9 500 500`, which the program checks against the replay. One pass of
`std::erase_if(alive_, is_dead)` with an O(1) membership test would scan
10 000 elements, 950 times fewer. Deferral solved correctness; batching
the deferred work also solves cost.

#### Exercises

**Exercise 8.7.** Explain why the following loop is undefined behaviour
even though it compiles without warnings:
`for (auto& [e, h] : world.healths) if (h.hp <= 0) world.healths.erase(e);`

<details><summary>Answer</summary>

The range-based `for` holds a hidden iterator to the current element.
`erase(e)` erases that element and invalidates exactly that iterator
(C++20 [unord.req]); the loop then increments it. Use
`it = world.healths.erase(it)` in an explicit iterator loop, or
`std::erase_if`.

</details>

**Exercise 8.8.** Rewrite the cleanup in `reap_system` so that reaping k
entities scans `alive_` once.

<details><summary>Answer</summary>

Collect the dead ids into a `std::unordered_set<Entity> dead`, erase each
from the component tables, then remove all of them from `alive_` in one
pass: `std::erase_if(alive_, [&](Entity e) { return dead.contains(e); });`.
The cost is O(n + k) instead of O(k · n): 10 000 element visits instead of
9 500 500 in Example 8.8.

</details>

**Exercise 8.9.** Inside a loop over `world.healths`, is it safe to call
`world.healths.erase(other)` for an entity `other` that is *not* the
current element? Is it safe to call `world.healths[newcomer] = {50}`?

<details><summary>Answer</summary>

Erasing another element is safe: only iterators to the erased element are
invalidated. (The loop may or may not have visited `other` already, since
the order is unspecified.) Inserting is not safe: an insertion that
triggers a rehash invalidates all iterators, including the loop's. Even
without a rehash, whether the loop visits the newcomer is unspecified.

</details>

## 8.2 Archetypes: Tables of Columns

The course's `World` stores each component type in its own hash map and
pays a lookup per entity per join. An *archetype* store keeps the
components of similar entities side by side, in the SoA layout of
[§7.3.2](07-memory-performance.md#732-two-layouts-of-the-same-data), so a system's join becomes a straight walk down a few arrays.
This sub chapter builds that store, following `theory_examples.cpp`.

### 8.2.1 Signatures and Queries

An archetype is identified by the set of components its entities have.
The section encodes that set as a bitmask and shows how a system finds the
tables it needs.

#### Component Sets as Bitmasks

Give each component type one bit: position `kPos = 1`, velocity
`kVel = 2`, health `kHp = 4`. The set of components an entity has is then
a *signature*, the bitwise OR of its bits: a moving damageable entity has
`kPos | kVel | kHp = 0b111`. An *archetype* is the set of all entities
with the same signature, and the store keeps one table per archetype. The
bitmask is the same device as the flag words of the C book, Chapter 11;
here each bit answers "does this entity have component i?".

The archetype store uses the population of THEORY.md's benchmark. Every
entity `e` has a position; odd entities also have a velocity; entities not
divisible by 3 also have health:

```cpp
static unsigned theory_sig(Entity e) { return kPos | (e % 2 ? kVel : 0u) | (e % 3 ? kHp : 0u); }
```

Whether `e` is odd and whether it is divisible by 3 together depend only
on `e mod 6`, so each archetype's size can be counted by residues.

**Example 8.9** (Four archetypes from three bits). The program creates
200 000 entities with these signatures and prints the tables in the order
they were created:

```text
--- Example 8.9: Four archetypes from three bits
signature  set       entities
0b001      {P}       33334
0b111      {P,V,H}   66667
0b101      {P,H}     66666
0b011      {P,V}     33333
```

By residue: `e ≡ 0 (mod 6)` gives `{P}`, `e ≡ 3` gives `{P,V}`, `e ≡ 2, 4`
give `{P,H}` and `e ≡ 1, 5` give `{P,V,H}`. The numbers 0 to 199 999 are
33 333 full cycles of six plus the two numbers 199 998 ≡ 0 and 199 999 ≡ 1,
so residues 0 and 1 occur 33 334 times and residues 2 to 5 occur 33 333
times. Hence `{P}` has 33 334, `{P,V}` 33 333, `{P,H}` 66 666 and
`{P,V,H}` 33 334 + 33 333 = 66 667, total 200 000.
The program checks each table against both the residue formula and a
direct count. Three bits allow eight signatures, but only four occur:
real games likewise use a small fraction of the possible combinations,
which is what makes one table per occurring combination affordable.

#### Matching Tables to a Query

A system states which components it needs as a *query* signature `Q`. An
archetype with signature `S` can serve the query when it has every
component the query needs, that is, when `Q ⊆ S`. In bits, `Q ⊆ S` is
`(S & Q) == Q`: masking `S` with `Q` keeps only the bits `Q` asks for, and
they must all be present. The archetype store's `each` applies this test
to every table and calls the system once per matching table:

```cpp
template <typename F>
void each(unsigned required, F&& f)
{
    for (Archetype& a : archs_)
        if ((a.sig & required) == required) f(a);
}
```

The cost of a query is therefore O(number of archetypes + number of
matching entities): one subset test per table, then a loop over the rows
of the tables that match. Compare the hash-map world, where the cost is
one lookup per entity in the iterated table, matching or not.

**Example 8.10** (Which tables a query visits). Four queries over the
200 000-entity store; the program also counts matching entities one by one
with the per-entity subset test and checks that both counts agree:

```text
--- Example 8.10: Which tables a query visits
query {P}      visits 4 of 4 tables, 200000 entities
query {P,V}    visits 2 of 4 tables, 100000 entities
query {H}      visits 2 of 4 tables, 133333 entities
query {V,H}    visits 1 of 4 tables, 66667 entities
```

The movement query `{P,V}` matches `{P,V}` and `{P,V,H}`: the 100 000 odd
entities. `{H}` matches `{P,H}` and `{P,V,H}`: the 133 333 entities not
divisible by 3. A query never touches a table it does not need, and
inside a matching table every row qualifies, so there are no misses of
the kind Example 8.6 counted.

#### Exercises

**Exercise 8.10.** With 600 000 entities in the same population, how many
entities does the query `{H}` visit?

<details><summary>Answer</summary>

Two thirds of them, those not divisible by 3: `600000 − 200000 = 400000`.
600 000 is a multiple of 6, so every residue class has exactly 100 000
members and the count is exact.

</details>

**Exercise 8.11.** With five component types, what is the largest number
of non-empty archetypes? Why is the number in a real game usually far
smaller?

<details><summary>Answer</summary>

`2⁵ − 1 = 31`. Only signatures that some entity actually has get a
table, and game objects come in a limited number of designs (projectile,
character, prop), each one a fixed set of components plus a few toggles.

</details>

**Exercise 8.12.** Extend the query test so that a system can also
exclude components, for example "every entity with health but without a
velocity".

<details><summary>Answer</summary>

`bool matches(unsigned s, unsigned req, unsigned excl) { return (s & req) == req && (s & excl) == 0; }`.
With `req = kHp` and `excl = kVel` it matches `{P,H}` only. Exclusion is
as cheap as inclusion because it is decided once per table.

</details>

### 8.2.2 Tables, Rows and Iteration

This section builds the archetype table and the index that finds an
entity in it, then measures the join against the hash-map version and
looks at what the query callback costs.

#### An Archetype Is a Spreadsheet

One archetype is one table:

```cpp
struct Archetype {
    unsigned sig = 0;
    std::vector<Entity> ents;
    std::vector<V2> pos, vel;
    std::vector<int> hp;
    std::size_t size() const { return ents.size(); }
};
```

Each `std::vector` is a *column*, and row `i` across the columns is one
entity: `ents[i]` is its id, `pos[i]` its position, and so on. A table
fills only the columns in its signature; the `{P}` table leaves `vel` and
`hp` empty. This is the spreadsheet of [§8.1.1](08-ecs.md#811-entities-components-and-systems) again, with one change: the
empty cells are gone, because each sheet holds only rows that fill the
same columns. Every column is a dense array of one type.

The store also needs to answer "where is entity `e`?", for example to add
a component to it. That is the *location index*
`std::vector<std::pair<int, std::size_t>> where_`, indexed by entity id,
holding `(table, row)`. It is the archetype store's invariant: for every
live entity `e`, `archs_[where_[e].first].ents[where_[e].second] == e`.
Every operation that moves rows must keep it true, and the store's
`locations_consistent` checks it for all entities.

**Example 8.11** (A small world as tables). Six entities with signatures
`{P}`, `{P,V}`, `{P,V,H}`, `{P}`, `{P,V}`, `{P,H}`:

```text
--- Example 8.11: A small world as tables
  table 0 {P}      ents [0 3]
  table 1 {P,V}    ents [1 4]
  table 2 {P,V,H}  ents [2]
  table 3 {P,H}    ents [5]
  where_: e0->(0,0) e1->(1,0) e2->(2,0) e3->(0,1) e4->(1,1) e5->(3,0)
entity 4: table 1 row 1, position (4, 0)
index consistent: yes
```

`table_for` creates a table the first time a signature appears, so the
tables are numbered in order of first use. Entity 4 is the second `{P,V}`
entity, hence row 1 of table 1, and its position is read as
`archs_[1].pos[1]`. Two array indexings replace the hash, bucket and chain
walk of a map lookup.

#### Columns against Hash Joins

The archetype store's movement system is one loop per matching table:

```cpp
void move(double dt)
{
    each(kPos | kVel, [dt](Archetype& a) {
        for (std::size_t i = 0; i < a.size(); ++i) a.pos[i] = a.pos[i] + a.vel[i] * dt;
    });
}
```

Inside the loop there is no lookup and no branch. The addresses advance
by 16 bytes per iteration, a pattern the hardware prefetcher of [Chapter 7](07-memory-performance.md)
recognizes, and every byte brought into the cache is used. The hash-map
version, `MapWorld::move`, is the course's `movement_system` with the
same `V2` type.

**Example 8.12** (Hash-map joins against columns). Both stores hold the
200 000 entities of Example 8.9 with identical initial values and run 20
movement frames with `dt = 0.01`:

```text
--- Example 8.12: Hash-map joins against columns
200000 entities, 4 archetypes, 20 movement frames
hash-map lookups: 2000000; column rows visited: 2000000
max |position difference| = 0; columns faster: yes
```

Both stores do the same arithmetic in the same order for each entity, so
the positions agree exactly (the program also checks entity 13 against
`x = 13 + 20 · 0.01`). Both do 2 000 000 updates; only the memory traffic
differs. In one run on
the book's platform at `-O2` (THEORY.md's measurement), the hash maps took
19.87 ms and the archetypes 2.49 ms, a factor of 8.0. The program,
compiled with sanitizers, asserts only that the columns are faster.

Why eight times? The column loop reads 32 bytes and writes 16 per entity,
all sequentially. The map loop walks a linked list of nodes and, for each,
performs a lookup whose loads depend on one another, plus a division by
the prime bucket count. THEORY.md calls every lookup "a dependent load to
a random bucket". Here the addresses are less random than that: with
libstdc++'s identity hash and ids inserted in order (Example 8.4),
consecutive ids land in consecutive buckets and their nodes were
allocated one after another. The loss comes from the dependent chain and
the per-lookup work, which no prefetcher can hide; a hash that scatters
keys would make it worse.

#### What a Query Callback Costs

`each` takes the system as a template parameter `F&&`. Because `F` is a
deduced template parameter, `F&&` is a *forwarding reference*
(C++20 [temp.deduct.call]): it binds to any callable, lvalue or rvalue,
without copying it. And every lambda expression has its own unique
*closure type* (C++20 [expr.prim.lambda.closure]), even when two lambdas
are written identically. So each call `each(mask, [..](Archetype& a){..})`
instantiates its own copy of `each`, in which the call `f(a)` names a
known function: the compiler can inline the lambda's body into the loop
over tables, and the whole query compiles to the loop you would write by
hand. This is the static counterpart of [§5.3.2](05-polymorphism.md#532-devirtualization)'s devirtualization.

The alternative, `std::function<void(Archetype&)>` (C++20
[func.wrap.func]), is a *type-erased* wrapper that holds any callable of
the right signature. It pays with an indirect call that the optimizer
usually cannot inline, and with a heap allocation when the captures do not
fit its internal buffer.

**Example 8.13** (What a query callback costs). The sizes of three
closures and of `std::function` on libstdc++, and a run of `each` through
each kind:

```text
--- Example 8.13: What a query callback costs
sizeof closure: [dt] 8, [&calls] 8, [] 1; std::function 32
two identical lambdas have distinct types: yes
each({P,V}) through the lambda and through std::function: 4 calls
```

A closure is a class whose data members are its captures: `[dt]` stores
one `double`, `[&calls]` a pointer on this implementation (the standard
leaves reference captures' representation unspecified,
C++20 [expr.prim.lambda.capture]), and `[]` nothing, yet has size 1
because every complete object occupies at least one byte
(C++20 [expr.sizeof]). libstdc++'s `std::function` is 32 bytes: 16 bytes
of local storage and two function pointers.

#### Exercises

**Exercise 8.13.** Entity 6 with signature `{P,V}` is added to
Example 8.11's world. What is `where_[6]`?

<details><summary>Answer</summary>

`(1, 2)`: table 1 is `{P,V}`, which already holds entities 1 and 4, so
entity 6 is appended as row 2. No new table is created.

</details>

**Exercise 8.14.** Using Example 8.12's numbers, how many bytes does the
column loop read and write per moved entity, and in total over 20 frames?

<details><summary>Answer</summary>

`V2` is two `double`s, 16 bytes. The loop reads `pos[i]` and `vel[i]`
(32 bytes) and writes `pos[i]` (16 bytes): 48 bytes per entity. Over
100 000 moving entities and 20 frames, `48 · 100000 · 20 = 96 000 000`
bytes, 96 MB.

</details>

**Exercise 8.15.** Why does `each` take `F&& f` rather than
`const std::function<void(Archetype&)>& f`? Name one situation where the
`std::function` version is the better choice.

<details><summary>Answer</summary>

With a template, each lambda's unique type gives a separate instantiation
in which the call can be inlined; `std::function` adds an indirect call
per table (cheap here) and blocks inlining of the body (expensive if the
callable is called per row). `std::function` is better when callables
must be stored in a container, chosen at run time or loaded from a
script, because a container needs one element type: [§10.1.2](10-events-input.md#1012-type-erasure-with-stdfunction)'s event bus
stores its handlers as `std::function<void(const Event&)>` for exactly that
reason.

</details>

## 8.3 Structural Change

Archetypes make iteration fast by keeping entities with the same
signature together. The price is paid when a signature changes and the
entity must move to another table. This sub chapter performs that move,
shows the invalidation bugs it invites, and compares archetypes with
sparse sets and generational handles.

### 8.3.1 Migrating an Entity Between Tables

Adding a velocity to an entity in table `{P}` makes it a `{P,V}` entity.
The section follows `add_velocity` line by line.

#### add_velocity Step by Step

```cpp
void add_velocity(Entity e, V2 v)
{
    auto [a, row] = where_[e];
    if (archs_[a].sig & kVel) return;
    const int b = table_for(archs_[a].sig | kVel);
    Archetype& from = archs_[a]; // after table_for: no more reallocation
    push_row(archs_[b], e, (from.sig & kPos) ? from.pos[row] : V2{}, v,
             (from.sig & kHp) ? from.hp[row] : 0);
    where_[e] = { b, archs_[b].size() - 1 };
    swap_remove(from, row);       // also re-points the entity moved into `row`
    ++migrations_;
}
```

The steps: find the entity's table and row; return if it already has a
velocity; find or create the destination table; append a row there with
every component the entity had plus the new velocity; record the new
location; remove the old row. The copy touches every component of
the entity, so a migration costs O(number of components), not O(1). In
the spreadsheet picture, the entity's row is cut from one sheet and pasted
into another with one more column filled in.

The first line deserves a second look. `auto [a, row] = where_[e];`
declares a structured binding *by value*: a hidden copy of the pair is
made and `a` and `row` name its members (C++20 [dcl.struct.bind]). That
copy matters, because three lines later `where_[e]` is overwritten with
the new location, and `swap_remove` still needs the *old* row.
Exercise 8.16 shows what `auto&` would do.

**Example 8.14** (add_velocity step by step). Example 8.11's world;
entity 0 gains a velocity:

```text
--- Example 8.14: add_velocity step by step
before add_velocity(0, ...):
  table 0 {P}      ents [0 3]
  table 1 {P,V}    ents [1 4]
  table 2 {P,V,H}  ents [2]
  table 3 {P,H}    ents [5]
after:
  table 0 {P}      ents [3]
  table 1 {P,V}    ents [1 4 0]
  table 2 {P,V,H}  ents [2]
  table 3 {P,H}    ents [5]
  where_: e0->(1,2) e1->(1,0) e2->(2,0) e3->(0,0) e4->(1,1) e5->(3,0)
entity 0 now at (1,2) with position (0, 0); entity 3 moved to row 0
```

Entity 0 was appended to table 1 as row 2 and kept its position. Entity
3, the last row of table 0, filled the hole, and `where_[3]` changed from
`(0,1)` to `(0,0)`: two index entries change per migration.

#### Swap-Remove and Its Invariant

Removing row `r` from the middle of a column the ordinary way, with
`vector::erase`, shifts every later element down by one: O(n) copies, and
every shifted entity's row number changes. *Swap-remove* instead copies
the last row into row `r` and pops the last row: O(1) per column, and only
one entity changes row. The table's order is not preserved, which an ECS
does not need, since systems treat the rows of a table as a set.

```cpp
void swap_remove(Archetype& a, std::size_t row)
{
    const std::size_t last = a.size() - 1;
    if (row != last) {
        a.ents[row] = a.ents[last];
        if (a.sig & kPos) a.pos[row] = a.pos[last];
        if (a.sig & kVel) a.vel[row] = a.vel[last];
        if (a.sig & kHp) a.hp[row] = a.hp[last];
        where_[a.ents[row]].second = row;
    }
    a.ents.pop_back();
    if (a.sig & kPos) a.pos.pop_back();
    if (a.sig & kVel) a.vel.pop_back();
    if (a.sig & kHp) a.hp.pop_back();
}
```

The line `where_[a.ents[row]].second = row;` is the one that is easy to
forget, and THEORY.md calls it "the invariant to test". The entity that
moved into the hole now lives at `row`; if the index still says `last`, it
points one past the end of the shrunken table, and the next lookup of that
entity reads out of bounds. Analogy: in a parking garage where the car from
the last space is moved into every space that frees up, the attendant must
also update the ticket of the car that moved.

**Example 8.15** (Forgetting to re-point the moved entity). A store with
the re-point switched off migrates entity 0 out of a four-row `{P}` table;
then the correct store adds a velocity to every fourth of 200 000
entities:

```text
--- Example 8.15: Forgetting to re-point the moved entity
without the re-point: index consistent: no (first bad entity: 3, recorded at row 3 of a 3-row table)
with it: add_velocity to every 4th of 200000 entities: 50000 migrations, index consistent: yes
entities with a velocity now: 150000
```

Without the update, entity 3 moved to row 0 but the index still says
row 3, one past the end of the three-row table. The program detects that
by checking `row >= size()` before indexing, so nothing out of bounds is
executed; a lookup through the stale entry would be undefined behaviour.
With the update, all 50 000 multiples of 4 (all even, so none had a
velocity) migrate and the index is consistent for all 200 000 entities.
The entities with a velocity are now the 100 000 odd ones plus the 50 000
multiples of 4. Checking `locations_consistent` after a random sequence of
operations is the *property test* THEORY.md sketches for this store.

#### References Invalidated by Growth

The comment in `add_velocity`, "after `table_for`: no more reallocation",
marks a real bug class. `table_for` may `push_back` a new `Archetype` onto
`archs_`. If the vector's size exceeds its capacity, `push_back` allocates
a larger array, moves the elements into it and frees the old one, which
invalidates every reference, pointer and iterator to the elements
(C++20 [vector.modifiers]). Had the code taken `Archetype& from =
archs_[a];` *before* calling `table_for`, `from` would refer to freed
memory whenever that call created a table at a reallocation point. The
moved `Archetype` objects themselves are fine (their column vectors were
moved, [§6.2.3](06-move-semantics.md#623-noexcept-and-the-containers)'s move semantics at work); it is the reference into the
old array that dangles. The defined alternative is the one the code uses:
take references only after the last operation that can grow the
container.

How often does growth reallocate? The standard requires amortized
constant time for `push_back`, which forces geometric growth, but does not
fix the factor. libstdc++ doubles.

**Example 8.16** (Growth moves every table). Six tables are created in an
empty store; the program prints the capacity after each and the table
numbers whose creation reallocated:

```text
--- Example 8.16: Growth moves every table
tables -> capacity: 1->1 2->2 3->4 4->4 5->8 6->8
reallocated when creating table number: 1 2 3 5
```

Creating table 1 allocates the first array, with nothing to move;
creating table 2, 3 or 5 moves every existing table to a new array, and a
reference taken before that call would dangle. Because the bug appears
only at specific sizes, it passes most tests, which is why the ordering in
`add_velocity` is commented rather than left to chance.

#### Exercises

**Exercise 8.16.** Find the bug: the first line of `add_velocity` is
changed to `auto& [a, row] = where_[e];`. Trace `add_velocity(1, v)` on a
store whose `{P}` table holds entities 0, 1, 2, 3 and whose `{P,V}` table
is empty.

<details><summary>Answer</summary>

Now `a` and `row` name the members of `where_[1]` itself. After
`where_[e] = { b, archs_[b].size() - 1 }`, `row` reads 0 (the new row in
the empty `{P,V}` table) instead of 1, so `swap_remove(from, 0)` removes
entity 0's row: entity 0 vanishes from every table and entity 1 appears
in both. With the by-value binding, entity 3 fills row 1, as the program
checks.

</details>

**Exercise 8.17.** Write `remove_velocity(Entity e)`.

<details><summary>Answer</summary>

The mirror image of `add_velocity`: return if the entity has no
velocity; `b = table_for(sig & ~kVel)`; take `Archetype& from = archs_[a]`
only after that; push a row into `archs_[b]` with the position and health
(`push_row` ignores the velocity because `b` has no velocity column);
update `where_[e]`; `swap_remove(from, row)`. The example program's
`remove_velocity` is exactly this.

</details>

**Exercise 8.18.** With libstdc++, what is `archs_.capacity()` after a
ninth table is created? Name two ways to make references to tables stable
under growth.

<details><summary>Answer</summary>

16: the capacity doubles from 8 when the ninth element is pushed. Stable
alternatives: store `std::vector<std::unique_ptr<Archetype>>`, so that
growth moves only the pointers ([§6.4.1](06-move-semantics.md#641-unique_ptr-ownership-as-a-tree)); or use `std::deque<Archetype>`,
whose `push_back` invalidates iterators but not references to elements
(C++20 [deque.modifiers]). Calling `reserve` with a known upper bound also
works, if the bound is really known.

</details>

### 8.3.2 Batching Structural Changes

Systems often decide on structural changes while they iterate: a spell
system freezes entities, a damage system kills them. This section shows
what happens when those changes are applied immediately, and the command
buffer that applies them later.

#### Migrating During a Query

Suppose a system visits every entity with a position and adds a velocity
to each, immediately. Swap-remove moves the last row into the current
row, and the loop advances past it. Meanwhile the migrated entity is
appended to the `{P,V}` table, which the query visits later. And if the
destination table did not exist yet, creating it may reallocate `archs_`
under the loop of `each`, whose range-based `for` holds an iterator and a
reference into the old array: undefined behaviour.

To show the wrong *result* without undefined behaviour, the example
creates the destination table in advance and iterates with indices that
re-read the table sizes, holding no reference across a structural
change.

**Example 8.17** (Migrating during a query). Eight `{P}` entities, an empty
`{P,V}` table, and a query over `{P}` that adds a velocity to every entity
it visits:

```text
--- Example 8.17: Migrating during a query
visits per entity: e0:2 e1:2 e2:2 e3:2 e4:0 e5:0 e6:0 e7:0
never 4, once 0, twice 4; migrations 4 of 8
```

Trace it. At row 0 the loop visits entity 0, which migrates; entity 7
fills row 0. The loop moves to row 1: entity 1 migrates, entity 6 fills
row 1. Then entity 2 (entity 5 fills row 2) and entity 3 (entity 4 fills
row 3). The table now has four rows and the loop index is 4, so it stops.
Entities 4 to 7 were never visited. The loop then reaches the `{P,V}`
table, finds entities 0 to 3 there, and visits each a second time. Half
the entities were processed twice and half not at all: a silent logic
error, not a crash, which makes it worse.

#### Command Buffers

The cure is the same one `reap_system` applied to destruction: separate
the decision from the change. During iteration, a system records what it
wants to do in a *command buffer*, a list of operations such as "add a
velocity to entity 5". After all systems of the frame have run, at a *sync
point*, the engine applies the commands. The tables do not change while
anyone is iterating them, so every invalidation hazard disappears at
once. The analogy is a restaurant: the waiter writes orders on a pad
during service and the kitchen cooks them in order, rather than every
diner walking into the kitchen.

**Example 8.18** (A command buffer). The same eight entities, but the query
records `e` in `std::vector<Entity> commands` and the store applies the
commands after `each` returns:

```text
--- Example 8.18: A command buffer
during the query: 8 commands recorded, 0 migrations
after the flush: every entity visited once: yes; migrations 8; index consistent: yes
```

Every entity is visited once and all eight migrate. Production engines
do the same: Unity's DOTS has `EntityCommandBuffer`, flecs defers
operations during iteration and merges them at sync points, and Bevy
queues `Commands` and applies them at a later sync point. Batching also
helps performance, because the engine can sort the commands by destination table and move many rows at once. [Chapter 14](14-concurrency.md)
adds one more reason: when systems run on several threads, a per-thread
command buffer is how they request structural changes without locking the
tables.

#### Exercises

**Exercise 8.19.** Repeat Example 8.17 with 16 entities. How many are never
visited?

<details><summary>Answer</summary>

8. Each migration from row `i` pulls the current last entity into row `i`,
and the table shrinks by one while the index grows by one, so the loop
meets the shrinking end halfway: entities 0 to 7 are visited twice,
8 to 15 never. In general `⌊n/2⌋` are skipped.

</details>

**Exercise 8.20.** In Example 8.17 the `{P,V}` table was created in
advance. Explain why, without that line, running the same query through
`each`, whose loop is `for (Archetype& a : archs_)`, would be undefined
behaviour rather than just wrong.

<details><summary>Answer</summary>

The first `add_velocity` calls `table_for`, which `push_back`s a new
table. With `archs_` at full capacity (one table, capacity 1), that
reallocates: the range-based `for`'s hidden iterators and the reference
`a` now point into freed memory, and the next access is a use-after-free
that AddressSanitizer reports.

</details>

**Exercise 8.21.** A command buffer contains "destroy entity 7" followed
by "add velocity to entity 7", recorded by two different systems. What
should the flush do, and what does the engine need to detect the problem?

<details><summary>Answer</summary>

Apply commands in order and skip commands addressed to entities that are
no longer alive. Detecting "no longer alive" requires handles that cannot
be confused with a later entity reusing the same slot: generational
handles ([§8.3.3](08-ecs.md#833-handles-and-the-design-space)).

</details>

### 8.3.3 Handles and the Design Space

The last section returns to the entity itself, asking how an id can safely
be reused, then looks at the main alternative to archetypes and compares
the designs.

#### Generational Handles

The course's `World` never reuses an id: `next_id_++` hands out 1, 2, 3
and so on, so ids grow without bound, and an archetype store's `where_`
vector, indexed by id, grows with them. Engines therefore recycle the
slots of destroyed entities, as [§7.2.3](07-memory-performance.md#723-the-object-pool)'s `ObjectPool` recycles its
slots. Recycling brings back `ObjectPool`'s problem: a stale reference to
the old occupant silently refers to the new one, a dangling pointer that
happens to point at a live object of the right type. Nothing crashes.

A *generational handle* fixes this by adding a version number. The engine
keeps one *generation* counter per slot and increments it when the slot's
entity is destroyed. A handle packs both numbers into 32 bits, the index
in the low 24 and the generation in the high 8:

```cpp
constexpr std::uint32_t make(std::uint32_t index, std::uint32_t gen) { return index | (gen << kIndexBits); }
constexpr std::uint32_t index(std::uint32_t h) { return h & kIndexMask; }
constexpr std::uint32_t generation(std::uint32_t h) { return h >> kIndexBits; }
bool alive(std::uint32_t h) const { return index(h) < gens_.size() && gens_[index(h)] == generation(h); }
```

A handle is alive only if its generation matches the slot's current one.
The arithmetic is on `std::uint32_t` on purpose. Unsigned arithmetic is
modulo `2³²` (C++20 [basic.fundamental]) and shifting an unsigned value
left never overflows (C++20 [expr.shift]). Had the generation been a
`std::uint8_t`, it would be promoted to `int` before the shift, and
`255 << 24` does not fit in a 32-bit `int`. C++20 defines the result as
the value congruent to it modulo `2³²`, a negative `int`; earlier
standards made such shifts implementation-defined or undefined. Working
in `std::uint32_t` throughout avoids the question.
Precedence also matters: `<<` binds tighter than `|`, so THEORY.md's
`index | generation << 24` means `index | (generation << 24)`, as intended,
though the parentheses cost nothing.

**Example 8.19** (Generational handles). Six entities are created; entity
5 is destroyed and its slot reused; then the slot is recycled until the
8-bit generation wraps:

```text
--- Example 8.19: Generational handles
slot 5: old handle 0x00000005, new handle 0x01000005 (index 5, generation 1)
alive(old) = no, alive(new) = yes
index bits 24: 16777216 slots; generation bits 8: 256 generations
after 256 recycles of slot 5 the old handle is alive again: yes
```

The new handle is `5 | (1 << 24) = 16 777 221`, and the stale handle is
rejected. Twenty-four index bits allow `2²⁴ = 16 777 216` simultaneous
entities. Eight generation bits allow 256 generations, and after 256
reuses of one slot the counter wraps and the original handle matches
again: an *ABA problem*, the same entity name meaning two things at two
times. The split between index and generation bits is a trade-off between
how many entities can exist and how many reuses a stale handle survives
before it is misidentified.

#### Sparse Sets

An archetype store groups entities by their whole signature. A *sparse
set* stores each component type on its own, like the course's hash maps,
but with arrays instead of hashing. It has three vectors: `dense`, the
entities that have the component, packed; `data`, their components, in
the same order; and `sparse`, indexed by entity id, giving each entity's
position in `dense` (or a "none" marker). Briggs and Torczon (1993)
described and analysed this representation for sets of small integers. Membership is
`sparse[e] != none`, one array read. Insertion appends to `dense` and
`data`. Removal is a swap-remove inside one component's arrays, with the
same re-point as [§8.3.1](08-ecs.md#831-migrating-an-entity-between-tables) applied to `sparse`. Iterating a component visits
`data` sequentially, at column speed.

The library EnTT is built on sparse sets. Its weakness is the join: to
move entities with both a position and a velocity, it iterates the smaller
set and probes the other through `sparse`. A probe is two array reads, far
cheaper than a hash lookup, but the positions it reaches are not
sequential, because the two sets order their entities independently. EnTT
offers "groups", which arrange chosen sets so that their shared entities
sit at the front in the same order, to recover sequential joins.

**Example 8.20** (A sparse set). Positions for entities 0 to 9, then
entity 3 is erased; velocities for entities 2, 7 and 3; a join moves the
entities that have both:

```text
--- Example 8.20: A sparse set
after erase(3): dense = 0 1 2 9 4 5 6 7 8; sparse[9] = 3
join of 3 velocities with 9 positions: 3 probes into positions, 2 moved
```

Erasing 3 moved entity 9, the last, into dense slot 3, and `sparse[9]` was
re-pointed to 3. The join iterates the three velocities and probes the
positions three times; entity 3 has a velocity but no position any more,
so two entities move. The program checks the joined values: entity 2
moved from `(2, 0)` to `(3, 0)` and entity 7 from `(7, 0)` to `(7, 1)`.

#### Choosing a Storage Design

The three stores in this chapter trade iteration speed against the cost
of structural change:

| Operation | Hash map per component | Archetype tables | Sparse set per component |
|---|---|---|---|
| Iterate one component | list walk | sequential | sequential |
| Join k components | hash lookup per entity | sequential, no misses | array probe per entity |
| Add or remove a component | O(1) average | move the whole row: O(#components) | O(1) |
| Find an entity's component | hash lookup | index, then row | one array read |

Archetypes (Unity's DOTS, flecs, Bevy) win when signatures are stable and
systems iterate many entities each frame: the movement of thousands of
projectiles. Sparse sets win when components come and go constantly:
status effects, "is visible" tags, a "stunned" marker toggled every few
frames. There every toggle is a migration that copies the entity's whole
row, plus another row to fill the hole, while a sparse set touches one
component.

**Example 8.21** (Toggling a component every frame). 1000 entities with
`{P,H}`; every frame for 10 frames, a velocity is added to (even frames)
or removed from (odd frames) every fourth entity, in both an archetype
store and a sparse set. The program counts element writes:

```text
--- Example 8.21: Toggling a component every frame
10 frames x 250 toggles: 2500 migrations, 13500 column writes (5.40 per toggle)
sparse set: 2500 toggles, 6875 writes (2.75 per toggle)
```

A migration writes the full row into the destination (entity id plus
two or three components) and, unless the row was last, fills the hole in
the source with another full row, between 3 and 7 writes; the program
checks those bounds. The sparse set writes three values per insertion and
one or four per removal. The ratio here is about 2, with only three
components; it grows in proportion to the number of components an entity
carries, while the sparse set's cost stays constant. Archetypes optimize
the read path, sparse sets the write path.

#### Exercises

**Exercise 8.22.** A game needs at most a million live entities. Split a
32-bit handle into index and generation bits, and say how many reuses a
stale handle survives.

<details><summary>Answer</summary>

20 index bits give `2²⁰ = 1 048 576` slots, enough for a million. The
remaining 12 bits give 4096 generations, so a stale handle is
misidentified only after exactly 4096 reuses of its slot, 16 times longer
than with the 24/8 split. A 64-bit handle with a 32-bit generation makes
wrap-around practically impossible.

</details>

**Exercise 8.23.** In the example's sparse set, how many writes does
erasing the *last* element of `dense` take? Why is it fewer?

<details><summary>Answer</summary>

One: `sparse[e] = none`, followed by `pop_back` on `dense` and `data`.
There is no hole to fill because the removed element was already at the
end, the `row != last` case of swap-remove.

</details>

**Exercise 8.24.** Describe a workload where the course's hash-map `World`
would beat both other designs.

<details><summary>Answer</summary>

Very few entities with very sparse ids, accessed one at a time, such as
a dozen scripted level objects with editor-assigned ids. The hash map's memory is proportional to the
number of components, while a sparse set's `sparse` array and an
archetype store's `where_` vector are proportional to the largest id. Once
systems iterate many entities each frame, the dense designs win.

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- M. Acton, *Data-Oriented Design and C++*, CppCon, 2014.
- P. Briggs and L. Torczon, *An Efficient Representation for Sparse Sets*,
  ACM Letters on Programming Languages and Systems, 1993.
