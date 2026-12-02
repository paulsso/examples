# Chapter 5 — Polymorphism and Virtual Dispatch

A game is full of things that are alike in what they *do* and different in
*how* they do it. Every enemy attacks and moves, but a goblin stabs and walks
while a dragon breathes fire and flies. Every renderer presents a frame, but
one writes characters to a terminal and another issues OpenGL calls. The main
loop should say "every enemy: update" once, without a `switch` over every
kind of enemy and without being edited when a new kind appears. The feature
that makes this possible is *runtime polymorphism* through *virtual
functions*: a call written against a base class runs the function of the
object's actual class, chosen while the program runs.

C programmers build this by hand. The C book, §12.5.1, builds a *vtable* (a
struct of function pointers, one per implementation), puts a pointer to it at
the start of every object, and calls `s->vt->accel(s, x)`. The keyword
`virtual` asks the C++ compiler to do all of that for you: create the table,
store the pointer in every object during construction, and generate the
double indirection at every call. This chapter teaches the language rules and
then opens the machine up: the layout of objects and vtables under the
*Itanium C++ ABI* (the binary interface GCC and Clang use on Linux and
macOS), the instructions of a virtual call, the optimizations that remove
them, and the branch predictor that decides what they cost.

After this chapter you can write hierarchies with `virtual`, `override` and
`final`; explain virtual destructors and slicing; read a vtable in assembly
and in memory; predict when GCC *devirtualizes* a call; measure a
mispredicted indirect branch; and choose between virtual functions,
`std::variant`, templates and one-array-per-type layouts. The material is the
course's own code: `Enemy`, `Goblin`, `Dragon`, `demo_polymorphism` and the
`IRenderer` interface from `main.cpp`, and the `Shape` hierarchy and
`theory_devirt.cpp` of the theory companion. It builds on classes and
destructors ([Chapter 2](02-classes-raii.md)), `Vec2`
([§3.1.1](03-game-math.md#311-the-vec2-struct)) and templates
([Chapter 4](04-templates-stl.md)).

All examples come from `book/examples/ch05.cpp`, which includes `main.cpp`
and checks every number quoted here; it runs under AddressSanitizer and
UndefinedBehaviorSanitizer, so no example executes undefined behaviour. The
platform is x86-64 Linux with GCC 13.3, libstdc++ and the Itanium C++ ABI.
Assembly listings were produced with `g++ -std=c++20 -O2 -S
-fno-asynchronous-unwind-tables -fcf-protection=none` and trimmed of
directives.

## 5.1 Virtual Functions and the Enemy Hierarchy

This sub chapter covers the language: how a derived class extends a base,
what makes a call virtual, how `override` and `final` protect the design,
what an abstract class is, and the three classic mistakes (calling virtual
functions in a constructor, a missing virtual destructor, slicing).

### 5.1.1 Inheritance and Overriding

This section defines base and derived classes, static and dynamic types,
and overriding.

#### Derived Classes and the Is-A Relationship

The course's `Enemy` holds a position and declares what every enemy can do:

```cpp
class Enemy {
public:
    explicit Enemy(Vec2 pos) : pos_(pos) {}
    virtual ~Enemy() = default;

    virtual void attack() const = 0;            /* pure: must override */

    /* Virtual with a default: derived classes may override or inherit. */
    virtual void update(float dt)
    {
        pos_ += Vec2{ 1.0f, 0.0f } * dt;        /* default: drift right */
    }

    Vec2 position() const { return pos_; }

protected:
    Vec2 pos_;
};

class Goblin : public Enemy {
public:
    using Enemy::Enemy;         /* inherit the constructor */
    void attack() const override { std::cout << "  Goblin stabs for 5 damage\n"; }
};
```

`class Goblin : public Enemy` makes `Enemy` a *base class* of `Goblin` and
`Goblin` a *derived class* of `Enemy` (C++20 [class.derived]). A `Goblin`
object contains a complete `Enemy` *base-class subobject* and then whatever
`Goblin` adds, which here is nothing. Public inheritance models *is-a*: a
goblin is an enemy, so a `Goblin*` converts implicitly to an `Enemy*` and a
`Goblin&` binds to an `Enemy&` (C++20 [conv.ptr]). That conversion is the
*upcast*, and it is always safe, because every goblin really does contain an
enemy. The member `pos_` is `protected`: visible to derived classes, hidden
from everyone else. `using Enemy::Enemy;` inherits `Enemy`'s constructor, so
`Goblin goblin({0, 0});` works without writing a forwarding constructor
(C++20 [namespace.udecl]).

Picture nested boxes: handing someone an `Enemy*` to a goblin hands them the
inner box, which they can use through the `Enemy` interface without seeing
the outer one. In C you would write `struct Goblin { struct Enemy base; }`
and pass `&g.base`, as the C book, §12.5.1, does with `System base`.

**Example 5.1** (A Goblin is an Enemy). The program prints sizes and the
position of the `Enemy` subobject inside a `Goblin`.

```text
--- Example 5.1: A Goblin is an Enemy
sizeof(Vec2) = 8, sizeof(Enemy) = 16, sizeof(Goblin) = 16, sizeof(Dragon) = 16
the Enemy subobject of a Goblin starts at byte 0
is_base_of<Enemy, Goblin>: true, is_base_of<Goblin, Enemy>: false
```

A `Vec2` is two `float`s, 8 bytes, yet an `Enemy` is 16. The extra 8 bytes
are the hidden *vtable pointer* that every object of a class with virtual
functions carries; [§5.2](05-polymorphism.md#52-object-and-vtable-layout)
takes it apart. `Goblin` and `Dragon` add no data. The base subobject sits at offset 0, so
the upcast does not change the address.

#### Static Type, Dynamic Type and the Virtual Call

Two types matter for every expression that refers to an object. The *static
type* is the type the compiler sees in the source: in `Enemy* e`, the static
type of `*e` is `Enemy`. The *dynamic type* is the type of the most derived
object that `*e` actually refers to at run time (C++20 [defns.dynamic.type]),
which can be `Goblin` or `Dragon`. For an ordinary member function the
compiler chooses the function from the static type, at compile time. For a
*virtual* function it chooses the *final overrider* for the dynamic type, at
run time (C++20 [class.virtual]). That run-time choice is *dynamic dispatch*.

The analogy is a telephone switchboard: code that calls `e->attack()` dials
the extension "attack", and the switchboard connects the call to the handler
of whichever object is on the line.

The course's `demo_polymorphism` shows it:

```cpp
std::array<Enemy*, 2> enemies = { &goblin, &dragon };
for (Enemy* e : enemies) {
    e->attack();                    /* dispatches via the vtable */
    e->update(1.0f);                /* Goblin drifts, Dragon flies */
    std::cout << "    now at " << e->position() << "\n";
}
```

A second loop then looks for the dragon with `dynamic_cast`, which
[§5.1.3](05-polymorphism.md#513-destruction-slicing-and-type-queries)
explains.

**Example 5.2** (The course's demo_polymorphism). The program calls the
course function unchanged and checks the two positions independently.

```text
--- Example 5.2: The course's demo_polymorphism
  Goblin stabs for 5 damage
    now at (1.0, 0.0)
  Dragon breathes fire for 50 damage
    now at (10.0, 8.0)
  found the dragon at 10 via dynamic_cast
```

The loop body is identical for both enemies, yet each runs its own
`attack`. `Goblin` does not override `update`, so it inherits `Enemy`'s
default and drifts one unit right; `Dragon` overrides it with
`pos_ += Vec2{0, -2} * dt` and rises from y = 10 to y = 8 (screen
coordinates grow downward). `position()` is not virtual, and does not need to
be: every enemy stores its position the same way.

**Example 5.3** (Virtual and non-virtual calls). Two small classes make the
contrast explicit. `Announcer::who()` is an ordinary member function and
`Announcer::vwho()` is virtual; `Herald` defines both again.

```cpp
struct Announcer {
    virtual ~Announcer() = default;
    const char* who() const { return "Announcer"; }
    virtual const char* vwho() const { return "Announcer"; }
};
struct Herald : Announcer {
    const char* who() const { return "Herald"; }          /* hides, does not override */
    const char* vwho() const override { return "Herald"; }
};
```

```text
--- Example 5.3: Virtual and non-virtual calls
through Announcer&: who() = Announcer, vwho() = Herald
through Herald&:    who() = Herald, vwho() = Herald
```

Through an `Announcer&` to a `Herald`, the non-virtual `who()` follows the
static type and the virtual `vwho()` follows the dynamic type. Through a
`Herald&` both agree. `Herald::who` *hides* `Announcer::who`: name lookup in
`Herald` finds it first (C++20 [class.member.lookup]), but it is a different
function, and code that holds the base sees only the base's version. This is
the silent bug that makes non-virtual functions with the same name in a base
and a derived class a code smell.

#### override and final

A function in a derived class overrides a base virtual function only if the
name, the parameter types, the `const`/`volatile` qualification and the
ref-qualifier all match (C++20 [class.virtual]). The return type must match
too, except for *covariant* returns: an override may return `Derived*` where
the base returned `Base*`. If anything else differs, the derived function is
simply a new function, and the base's version keeps running through base
pointers. Nothing warns you unless you ask.

You ask with `override`. Written after the declarator, it states "this
function overrides a virtual function", and the program is ill-formed if it
does not (C++20 [class.virtual]). Its partner `final` comes in two forms: on
a virtual function it forbids further overriding, and on a class (`class
Dragon final : public Enemy`) it forbids deriving from the class at all
(C++20 [class.pre]). Both are identifiers with special meaning, not
keywords (C++20 [lex.name]).

**Example 5.4** (A misspelled override). `TypoGoblin` means to override
`update` but misspells it:

```cpp
class TypoGoblin : public Enemy {
public:
    using Enemy::Enemy;
    void attack() const override {}
    void udpate(float dt) { pos_ += Vec2{ 5.0f, 0.0f } * dt; }
};
```

```text
--- Example 5.4: A misspelled override
TypoGoblin after e.update(1): (1.0, 0.0), Enemy::update ran
after t.udpate(1):            (6.0, 0.0), a new function, never called through Enemy&
```

The game loop calls `update` through `Enemy&`, so the typo'd goblin drifts
like any default enemy; its own movement code runs only when called by its
exact name. With `void udpate(float dt) override` the compiler rejects the
class. A wrong parameter type, `update(double)`, gets the same rejection
with `override` (the first line below), and GCC 13 flags it even without
`override` (the second line), because its `-Wall` includes
`-Woverloaded-virtual`:

```console
error: 'void TypoGoblin::update(double)' marked 'override', but does not override
warning: 'virtual void Enemy::update(float)' was hidden [-Woverloaded-virtual=]
```

The rule of thumb (Meyers 2014, Item 12) is to write `override` on every
overriding function and `virtual` only on the base declaration. The course
code follows it.

#### Exercises

**Exercise 5.1.** Add `class Orc : public Goblin` that overrides `attack` to
print `"  Orc smashes for 12 damage"` and does not override `update`. What
does the loop of `demo_polymorphism` print for an orc at (0, 0)?

<details><summary>Answer</summary>

`  Orc smashes for 12 damage` and `    now at (1.0, 0.0)`. The final overrider
of `attack` for dynamic type `Orc` is `Orc::attack`; for `update` it is still
`Enemy::update`, inherited through `Goblin`.

</details>

**Exercise 5.2.** `update` is virtual and `position()` is not. Give the
design reason, and say what would change if `position()` were virtual.

<details><summary>Answer</summary>

Behaviour that varies by kind of enemy is virtual; data access that is the
same for all is not. A virtual `position()` would cost an indirect call on
every read and block inlining (see
[§5.3](05-polymorphism.md#53-what-a-virtual-call-costs)).

</details>

**Exercise 5.3.** Find the bug: in `Dragon`, `void attack() override { … }`.

<details><summary>Answer</summary>

The base declares `virtual void attack() const = 0`. Without `const` the
signature differs, so the function does not override, and `override` makes
the compiler reject it. Without `override` the class would compile but stay
abstract, because the pure `attack() const` would still have no overrider.

</details>

### 5.1.2 Abstract Classes and Interfaces

Some base classes exist only to describe what derived classes must do.

#### Pure Virtual Functions and Abstract Classes

`virtual void attack() const = 0;` declares a *pure virtual function*. A
class with at least one pure virtual function, declared or inherited without
an overrider, is an *abstract class* (C++20 [class.abstract]). You cannot
create objects of an abstract class, by declaration, by `new`, or as an
element of an array or `std::vector`. You can have pointers and references to
it, and that is the point: an abstract class is a contract that derived
classes sign. A derived class that overrides every pure function is
*concrete* and can be instantiated.

In C, forgetting to fill in one vtable entry leaves a null pointer that
crashes at the call; in C++ forgetting an override is a compile-time error
where the object is created.

**Example 5.5** (Abstract and final, asked of the compiler). The type traits
of `<type_traits>` answer these questions at compile time.

```text
--- Example 5.5: Abstract and final, asked of the compiler
is_abstract:    Enemy true, Goblin false, Dragon false, IRenderer true
is_polymorphic: Enemy true, Vec2 false
is_final:       Goblin false, Dragon true, ConsoleRenderer true
```

A class is *polymorphic* if it declares or inherits a virtual function
(C++20 [class.virtual]); only polymorphic classes have a vptr, so `Vec2`,
with no virtual functions, stays two plain floats. `Dragon` and the course's
`ConsoleRenderer` are `final`; `Goblin` is not, which matters in
[§5.3.2](05-polymorphism.md#532-devirtualization).

#### Interfaces in the Engine: IRenderer

An abstract class with no data and only pure virtual functions (plus a
virtual destructor) is an *interface*. The course's renderer, which
[§12.1.1](12-renderer.md#1211-the-irenderer-contract) develops in full, is
one:

```cpp
class IRenderer {
public:
    virtual ~IRenderer() = default;
    virtual void clear(char background) = 0;
    virtual void draw_glyph(int x, int y, char glyph) = 0;
    /* draw_text, present, width() const and height() const likewise */
};
```

Game code such as `draw_scene(IRenderer& renderer, int hero_x, char
hero_glyph)` depends only on this contract. `ConsoleRenderer` implements it
with a character framebuffer; an SDL or OpenGL backend would implement it
with GPU calls, and `draw_scene` would compile unchanged. This is
*dependency inversion*, the idea behind the Strategy and Bridge patterns of
Gamma et al. (1994): the game code and the backends both depend on the
interface, not on each other. Think of a
wall socket: lamps and kettles depend on the socket's shape, not on the power
station.

An interface also lets tests substitute a *test double*, an implementation
that records what was asked of it instead of doing it
([§12.2.2](12-renderer.md#1222-recording-golden-and-null-renderers)).

**Example 5.6** (A test double for IRenderer). `CountingRenderer` counts
every call and reports a 20 × 5 screen:

```cpp
class CountingRenderer final : public IRenderer {
public:
    int clears = 0, glyphs = 0, texts = 0, presents = 0;
    mutable int widths = 0, heights = 0;    /* counted by const queries */
    void draw_glyph(int, int, char) override { ++glyphs; }
    int width() const override { ++widths; return 20; }
    /* clear, draw_text, present and height likewise */
};
```

```text
--- Example 5.6: A test double for IRenderer
clear 1, draw_glyph 22, draw_text 1, present 1, width 21, height 22
virtual calls made by one draw_scene: 68
```

`draw_scene` draws a ground row of 20 glyphs, a tree and the hero: 22
`draw_glyph` calls. Its loop `for (int x = 0; x < renderer.width(); x++)`
evaluates the condition 21 times, and each of those is a virtual call the
compiler cannot hoist out of the loop, because it cannot see what `width()`
does. Each of the 20 iterations also calls `height()`, and the tree and the
hero call it once more each. The test checks the game code with no terminal at
all.

#### Virtual Calls During Construction and Destruction

A derived object is built from the inside out: the base subobject's
constructor runs first, then the members of the derived class in declaration
order ([§2.3.1](02-classes-raii.md#231-members-in-declaration-order)), then
the derived constructor body. Destruction runs in exactly the reverse order. While
the base constructor runs, the derived part does not exist yet. C++ therefore
specifies that during a constructor or destructor of class `B`, a virtual
call on the object being built dispatches as if its dynamic type were `B`
(C++20 [class.cdtor]). The object "becomes" each class in turn.

**Example 5.7** (Virtual calls in constructors and destructors). `Base` and
`Derived : Base` each append `"ctor:" + name()` to a log in their
constructor and `"dtor:" + name()` in their destructor, where `name()` is
virtual and returns the class name:

```cpp
struct Base {
    Base() { cdtor_log += std::string("ctor:") + name() + " "; }
    virtual ~Base() { cdtor_log += std::string("dtor:") + name() + " "; }
    virtual const char* name() const { return "Base"; }
};
```

```text
--- Example 5.7: Virtual calls in constructors and destructors
Derived:     ctor:Base ctor:Derived dtor:Derived dtor:Base
```

Inside `Base()` the call reaches `Base::name`, even though the object will
end up a `Derived`. The rule is a safety net: `Derived::name` might read
members of `Derived` that are not constructed yet. Java and C# make the
opposite choice and dispatch to the derived override during construction,
where it sees fields that still hold zero or null. If the function called in a
constructor is *pure* in the class under construction, the call is undefined
behaviour (C++20 [class.abstract]); GCC's runtime then calls
`__cxa_pure_virtual`, which prints "pure virtual method called" and aborts.
[§5.2.1](05-polymorphism.md#521-the-vptr-and-the-itanium-vtable) shows the
mechanism: each constructor stores its own class's vptr into the object.

#### Exercises

**Exercise 5.4.** How many of the 68 virtual calls of Example 5.6 remain if
`draw_scene` reads `const int w = renderer.width();` once before the loop?

<details><summary>Answer</summary>

48. The 21 calls of `width()` become 1, so 68 − 20 = 48. The compiler cannot
make this change itself, because it cannot prove that `width()` returns the
same value each time; through an interface, only the programmer knows.

</details>

**Exercise 5.5.** Add `struct MostDerived final : Derived` with the same
logging and `name()` returning `"MostDerived"`. Predict the log of
`{ MostDerived m; }`.

<details><summary>Answer</summary>

`ctor:Base ctor:Derived ctor:MostDerived dtor:MostDerived dtor:Derived
dtor:Base`. Each constructor and destructor sees its own class as the
dynamic type.

</details>

**Exercise 5.6.** Can a pure virtual function have a body? When must it have
one?

<details><summary>Answer</summary>

Yes: `void Enemy::attack() const { … }` may be defined outside the class
and called by an override as `Enemy::attack()`. A pure virtual *destructor*
(`virtual ~I() = 0;`) must have a definition, because every derived
destructor calls it non-virtually.

</details>

### 5.1.3 Destruction, Slicing and Type Queries

Handling objects of different sizes through one base type raises three
problems: destroying them, copying them, and asking what they are.

#### The Virtual Destructor

`delete p` where `p` is an `Enemy*` must run the destructor of the dynamic
type and return the whole object's memory. If `Enemy`'s destructor is
virtual, the call dispatches like any other virtual call and reaches
`~Goblin`, which then calls `~Enemy`. If it is not, the behaviour is
undefined: C++20 [expr.delete] requires that, when the static and dynamic
types differ, the static type be a base class with a virtual destructor. In
practice the derived destructor never runs and its members leak. The
rule (Meyers 2005, Item 7) is that a base class meant to be deleted through
a pointer needs a `virtual` destructor; the alternative is a `protected`
non-virtual destructor, which forbids deletion through the base altogether.

`std::unique_ptr<Enemy>`
([§6.4.1](06-move-semantics.md#641-unique_ptr-ownership-as-a-tree)) calls
`delete` on an `Enemy*`, so it depends on the same rule.

**Example 5.8** (Destroying through a base pointer). `LootGoblin` owns a
`std::vector<int>` of three 10-coin piles and counts its live instances; it
is created as a `std::unique_ptr<Enemy>`.

```cpp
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
    std::vector<int> loot_;
};
```

```text
--- Example 5.8: Destroying through a base pointer
alive before reset: 1
alive after the unique_ptr<Enemy> died: 0, coins dropped: 30
has_virtual_destructor<Enemy>: true
```

The `unique_ptr<Enemy>` knows only the base type, yet `~LootGoblin` ran,
dropped 3 × 10 = 30 coins and freed the vector, which LeakSanitizer confirms
at exit. Remove `virtual` from `~Enemy` and the same code is undefined; the
book's program does not run that version.

#### Object Slicing

Pointers and references to a base can refer to a derived object. A base
*value* cannot. Copying a derived object into a base object runs the base's
copy constructor (C++20 [class.copy.ctor]), which copies the base subobject
and nothing else: the derived members are cut off, and the copy's vptr is the
base's, so its dynamic type is the base. This is *slicing*. It is like
photocopying only the first page of a contract: a valid page, but the
clauses on page two are gone.

**Example 5.9** (Slicing a HealthPack). `Pickup` is a concrete base with a
virtual `kind()`; `HealthPack` adds `int heal = 25` and overrides `kind()`.

```cpp
HealthPack hp;
Pickup copy = hp;           /* copies only the Pickup part */
const Pickup& ref = hp;     /* refers to the whole object */
std::vector<Pickup> bag;
bag.push_back(hp);          /* slices too */
```

```text
--- Example 5.9: Slicing a HealthPack
sizeof(Pickup) = 16, sizeof(HealthPack) = 16, heal at byte 12
ref.kind() = health pack, copy.kind() = pickup
std::vector<Pickup> holds a: pickup
```

The reference keeps the dynamic type; the copy and the vector element do
not. Nothing is undefined: the copies are valid `Pickup` objects that have
lost their 25 points of healing. A
container of polymorphic objects must therefore hold pointers, usually
`std::vector<std::unique_ptr<Pickup>>`.

The sizes hold a surprise: `HealthPack` is no bigger than `Pickup`. `Pickup`
is 8 bytes of vptr, 4 of `value` and 4 of tail padding. The Itanium ABI
(§2.4) lets a derived class place its own members in a base's tail padding
when the base is not a POD type for layout purposes, so `heal` lands at byte
12. In C (the C book, §6.2.2) tail padding is never reused.

The course's `demo_polymorphism` comments that storing enemies by value in
an `Enemy` array "would slice". For `Enemy` that is not quite right: `Enemy`
is abstract, so `std::array<Enemy, 2>` does not compile at all ("cannot
declare field ... to be of abstract type"). An abstract base rules slicing
out at compile time; it bites with concrete bases such as `Pickup`.

#### dynamic_cast and typeid

`dynamic_cast<Dragon*>(e)` asks at run time whether `*e` is a dragon: it
returns a `Dragon*` if the dynamic type of `*e` is `Dragon` (or derived from
it) and a null pointer otherwise. The reference form `dynamic_cast<Dragon&>(*e)` cannot return null,
so it throws `std::bad_cast` (C++20 [expr.dynamic.cast]). `typeid(*e)`
returns a `std::type_info` describing the dynamic type of a polymorphic
operand (C++20 [expr.typeid]); for a non-polymorphic operand, or a pointer,
it gives the static type. Both rely on *run-time type information* (RTTI),
which the vtable points to. By contrast, `static_cast<Dragon*>(e)` performs
no check; if `*e` is not a `Dragon`, the cast itself is undefined (C++20
[expr.static.cast]).

**Example 5.10** (dynamic_cast and typeid). The loop over the two enemies of
`demo_polymorphism`, with the names `typeid` reports:

```text
--- Example 5.10: dynamic_cast and typeid
typeid(*e).name() = 6Goblin  dynamic_cast<Dragon*>: nullptr
typeid(*e).name() = 6Dragon  dynamic_cast<Dragon*>: the dragon
typeid(enemies[0]).name() = P5Enemy (static type Enemy*)
dynamic_cast<Dragon&>(goblin) throws std::bad_cast
```

`type_info::name()` is implementation-defined (C++20 [type.info]). GCC
returns the *mangled* name of the Itanium ABI: `6Goblin` is a name of six
characters, and `P5Enemy` is "pointer to `Enemy`". The command `c++filt -t`
turns them back into C++. Needing `dynamic_cast` often is a design smell, as
the course comments: a chain of `dynamic_cast` tests is a hand-written
`switch` on type, the very thing virtual functions exist to remove.

#### Exercises

**Exercise 5.7.** Find the bug and fix it:
`std::vector<Pickup> bag; bag.push_back(HealthPack{}); bag[0].kind();`

<details><summary>Answer</summary>

The health pack is sliced into a `Pickup` and `kind()` returns `"pickup"`.
Store owning pointers: `std::vector<std::unique_ptr<Pickup>> bag;
bag.push_back(std::make_unique<HealthPack>());`. `Pickup`'s destructor is
virtual, so destroying the vector destroys health packs correctly.

</details>

**Exercise 5.8.** Explain, in vtable terms, why a base-class destructor must
be virtual for `delete base_ptr` to work.

<details><summary>Answer</summary>

With a virtual destructor, `delete base_ptr` loads the object's vptr and
calls the *deleting destructor* slot, which holds the derived class's
deleting destructor: it runs `~Derived`, then `~Base`, then frees the whole
object with its real size. Without `virtual`, the compiler emits a direct
call to `~Base` and `operator delete` with `sizeof(Base)`; the derived part
is never destroyed. C++20 [expr.delete] makes that case undefined.

</details>

**Exercise 5.9.** Predict `typeid(Grid<int>).name()`,
`typeid(Enemy*).name()` and `typeid(const Dragon&).name()` under GCC.

<details><summary>Answer</summary>

`4GridIiE` (the template `Grid` with argument list `I…E` holding `i`,
`int`), `P5Enemy`, and `6Dragon`: `typeid` ignores references and top-level
`const`.

</details>

## 5.2 Object and Vtable Layout

The C++ standard says what virtual functions do, not how. The ABI says how,
so that code from different compilers can call each other. This sub chapter
reads the layout from live objects and from GCC's assembly.

### 5.2.1 The vptr and the Itanium Vtable

This section uses the theory companion's minimal hierarchy:

```cpp
struct Shape {
    virtual ~Shape() = default;
    virtual float area() const = 0;
    float scale = 1;
};
struct Circle final : Shape {
    float r = 1;
    float area() const override { return 3.14159265f * r * r * scale; }
};
struct Square final : Shape { float s = 1; /* area() = s * s * scale */ };
struct Plain { float scale = 1; };
```

#### The vptr Is the First Word

Under the Itanium ABI a polymorphic object starts with a *vptr*, a pointer
to its class's vtable; the data members follow (Itanium ABI §2.4). `Plain`
is the same data without virtual functions.

**Example 5.11** (The vptr is the first word).

```text
--- Example 5.11: The vptr is the first word
sizeof(Plain) = 4, sizeof(Circle) = 16, alignof(Circle) = 8
offset of scale = 8, offset of r = 12
```

`Plain` is one float; a polymorphic class with the same one float,
`Shape`, is 16 bytes: the vptr, the float and 4 bytes of padding. One
`virtual` keyword quadrupled the object. `Circle` puts `r` in that padding:
8 bytes of vptr, `scale` at 8, `r` at 12, 16 bytes, aligned to 8 because a
pointer is, twice its 8 bytes of data. For an enemy that is irrelevant; for
a million small particles it multiplies the memory traffic, which is why
[§8.1.1](08-ecs.md#811-entities-components-and-systems) keeps hot data out
of polymorphic objects.

The constructor writes the vptr. GCC's code for `new Circle` stores the
address `16+_ZTV6Circle` (the vtable symbol plus 16 bytes) into the first
word, then both floats at once:

```asm
make_circle:
	subq	$8, %rsp
	movl	$16, %edi
	call	_Znwm@PLT
	movq	.LC82(%rip), %rdx
	leaq	16+_ZTV6Circle(%rip), %rcx
	movq	%rcx, (%rax)
	movq	%rdx, 8(%rax)
	addq	$8, %rsp
	ret
```

`.LC82` holds two copies of `1065353216`, the bits of `1.0f`. In a deeper
hierarchy each constructor stores its own class's vptr before its body runs,
which is how the rule of Example 5.7 is implemented.

#### Inside the Vtable

The vtable itself is an array of pointer-sized words in read-only memory,
one per class. GCC emits this for `Circle`:

```asm
_ZTV6Circle:
	.quad	0
	.quad	_ZTI6Circle
	.quad	_ZN6CircleD1Ev
	.quad	_ZN6CircleD0Ev
	.quad	_ZNK6Circle4areaEv
```

The vptr points 16 bytes in, at the first function, called the *address
point*. Indexed from there, the layout (Itanium ABI §2.5) is:

    vtable[-2]  offset-to-top     0 for the primary vtable
    vtable[-1]  &typeinfo         _ZTI6Circle: what typeid and dynamic_cast read
    vtable[ 0]  ~Circle()         D1, the complete-object destructor
    vtable[ 1]  ~Circle()         D0, the deleting destructor (destroy, then free)
    vtable[ 2]  Circle::area()

A virtual destructor takes *two* slots: D1 destroys the object in place (used
for a local or a member), D0 destroys it and then calls `operator delete`
(used by `delete p`). That is why `area()`, the first declared function after
the destructor, sits in slot 2 at byte offset 16. *Offset-to-top* is the
distance from this vptr's subobject to the start of the whole object; it is
0 here and becomes interesting in
[§5.2.2](05-polymorphism.md#522-multiple-inheritance-and-thunks).

**Example 5.12** (Reading the vtable). The program copies the first word of
each object with `std::memcpy` and reads the words around the address point.
This is ABI-specific, not portable C++, and is done only to see the layout.

```text
--- Example 5.12: Reading the vtable
two Circles share a vptr: yes; the Square's differs: yes
vtable[-1] == &typeid(Circle): yes; vtable[-2] (offset-to-top) = 0
slot 2 (area) differs between Circle and Square: yes
c1.area() = 3.1415927, sq.area() = 1.0
```

All objects of one dynamic type share one vtable, so the vptr *identifies*
the dynamic type: two objects with equal vptrs have the same dynamic type.
`typeid` reads the RTTI word just before the address point, and
`dynamic_cast` reads it together with offset-to-top. Sharing is safe because the table
never changes after the program is loaded; it lives in `.data.rel.ro`,
read-only after relocation. The switchboard analogy fits: there is one
switchboard per class, and each object carries only the number of its
switchboard.

#### Pointers to Virtual Member Functions

C++ has *pointers to member functions*: `void (Enemy::*step)(float) =
&Enemy::update;` names a member function without naming an object, and
`(e.*step)(1.0f)` calls it on `e` (C++20 [expr.mptr.oper]). If the member is
virtual, the call through the pointer still dispatches on the dynamic type.
So the pointer cannot hold a function address; it has to hold "slot 3". The
Itanium ABI (§2.3) represents it as two words `{ptr, adj}`. For a non-virtual
function `ptr` is the function's address; for a virtual one it is 1 plus the
slot's byte offset in the vtable. Function addresses are even (GCC aligns
member functions to at least 2 bytes), so the low bit tells the two cases
apart. `adj` is the `this` adjustment, nonzero only with multiple
inheritance.

**Example 5.13** (Pointers to virtual member functions). The program copies
the bytes of several member pointers into two integers:

```text
--- Example 5.13: Pointers to virtual member functions
sizeof(&Enemy::update) = 16 bytes
&Shape::area   ptr = 17, adj = 0 -> slot byte offset 16
&Enemy::attack ptr = 17 -> slot byte offset 16
&Enemy::update ptr = 25 -> slot byte offset 24
&Vec2::length  low bit = 0 (an ordinary function address)
(e.*step)(1) on a Dragon moved it to (10.0, 8.0)
```

`area` and `attack` both follow the two destructor slots and sit at byte 16;
`update`, declared after `attack`, sits at byte 24, slot 3. The member pointer
is twice the size of a function pointer, one reason such pointers cannot be
converted to `void*` or to ordinary function pointers. Calling through
`step` on a `Dragon` ran `Dragon::update`. In vtable terms the course's
classes are:

| slot | byte offset | Goblin | Dragon |
|---|---|---|---|
| 0 | 0 | `~Goblin` D1 | `~Dragon` D1 |
| 1 | 8 | `~Goblin` D0 | `~Dragon` D0 |
| 2 | 16 | `Goblin::attack` | `Dragon::attack` |
| 3 | 24 | `Enemy::update` | `Dragon::update` |

#### Exercises

**Exercise 5.10.** Predict `sizeof` of `struct WithVirtual { virtual
~WithVirtual() = default; char c; double d; }` and of the same struct
without the destructor.

<details><summary>Answer</summary>

24 and 16. With the vptr: 8 bytes vptr, `c` at 8, 7 bytes of padding, `d` at
16, total 24. Without: `c` at 0, padding, `d` at 8, total 16. The vptr costs
8 bytes here.

</details>

**Exercise 5.11.** A class has a virtual destructor and then virtual `f`,
`g`, `h` in that order. What are the `ptr` words of `&C::f`, `&C::g` and
`&C::h`?

<details><summary>Answer</summary>

17, 25 and 33: slots 2, 3 and 4 after D1 and D0, at byte offsets 16, 24 and
32, plus 1.

</details>

**Exercise 5.12.** Every `Circle` points to the same vtable. Why is sharing
safe, and why is there no need to copy the vtable when an object is copied?

<details><summary>Answer</summary>

The table depends only on the class and is never written after load. A
copy constructor or assignment copies only the members; the destination's
vptr was set by its own constructor. That is also why slicing (Example 5.9)
produces a base: the destination's constructor set the base's vptr.

</details>

### 5.2.2 Multiple Inheritance and Thunks

A class can have several bases (C++20 [class.mi]), which engines use
mostly for interfaces. Each polymorphic base brings its own vptr.

#### Two Bases, Two vptrs

```cpp
struct Pinger {
    virtual ~Pinger() = default;
    virtual int ping() const = 0;
};
struct Beacon final : Shape, Pinger {
    float r = 1;
    float area() const override { return 3.14159265f * r * r * scale; }
    int ping() const override { return static_cast<int>(r * 10); }
};
```

A `Pinger*` must point to something that looks exactly like a `Pinger`: a
vptr at offset 0 of the pointed-to subobject, with `ping` in its slot 2. So
a `Beacon` contains a `Pinger` subobject with its own vptr, and converting a
`Beacon*` to a `Pinger*` *adds an offset* to the address.

**Example 5.14** (Two bases, two vptrs).

```text
--- Example 5.14: Two bases, two vptrs
sizeof(Beacon) = 32; Shape at 0, scale at 8, Pinger at 16, r at 24
primary vtable offset-to-top = 0, secondary = -16
both RTTI slots point at typeid(Beacon): yes
```

The `Shape` subobject (vptr and `scale`, 12 bytes of data) comes first; the
`Pinger` subobject must be 8-aligned, so it starts at 16; `r` follows at 24,
and the size rounds up to 32. `Beacon` has one vtable *group*: the primary
table, shared with `Shape`, and a secondary table for the `Pinger` view:

```asm
_ZTV6Beacon:
	.quad	0
	.quad	_ZTI6Beacon
	.quad	_ZN6BeaconD1Ev
	.quad	_ZN6BeaconD0Ev
	.quad	_ZNK6Beacon4areaEv
	.quad	_ZNK6Beacon4pingEv
	.quad	-16
	.quad	_ZTI6Beacon
	.quad	_ZThn16_N6BeaconD1Ev
	.quad	_ZThn16_N6BeaconD0Ev
	.quad	_ZThn16_NK6Beacon4pingEv
```

and GCC's code for `new Beacon` stores two vptrs, `16+_ZTV6Beacon` at
offset 0 and the address 48 bytes further on at offset 16. The secondary
table's offset-to-top is −16: "the whole object starts 16 bytes before me". Its RTTI word points at `Beacon`'s `type_info` too, so
`typeid` through a `Pinger&` reports `Beacon`.

#### this-Adjusting Thunks

`Beacon::ping` expects `this` to point at the start of the `Beacon`, where
`r` is at offset 24. A caller holding a `Pinger*` passes the address of the
`Pinger` subobject, 16 bytes further on. The secondary vtable therefore does
not hold `Beacon::ping` itself but a *thunk*, a small function that adjusts
`this` by −16 and then does the real work. The mangled name says so:
`_ZThn16_` is "thunk, non-virtual adjustment of −16". GCC either subtracts
and jumps, as in the deleting destructor's thunk, or folds the adjustment
into the body, as in `ping`'s, where `r` is read at `8(%rdi)` = 24 − 16:

```asm
_ZThn16_N6BeaconD0Ev:
	subq	$16, %rdi
	movl	$32, %esi
	jmp	_ZdlPvm@PLT
_ZThn16_NK6Beacon4pingEv:
	movss	.LC3(%rip), %xmm0
	mulss	8(%rdi), %xmm0
	cvttss2sil	%xmm0, %eax
	ret
```

The analogy is a forwarding address: mail for the `Pinger` side door is
redirected 16 bytes down the street to the front door. Offset-to-top serves
`dynamic_cast<void*>`, which must find the front door from any side door.

**Example 5.15** (Thunks find the whole object). A `Beacon`, whose
program copy also counts live instances, is owned by a
`std::unique_ptr<Pinger>`, so its destruction goes through the secondary
vtable's deleting-destructor thunk.

```text
--- Example 5.15: Thunks find the whole object
p->ping() = 10
dynamic_cast<void*>(p) is 16 bytes before p; static_cast<Beacon*>(p) agrees: yes
beacons alive before the unique_ptr<Pinger> dies: 1
beacons alive after: 0
```

`ping` read the right `r` (1 × 10 = 10). `dynamic_cast<void*>` read
offset-to-top and returned the address 16 bytes earlier; `static_cast<Beacon*>`
computed the same address at compile time from the class layout. Deleting
through `Pinger*` reached `_ZThn16_N6BeaconD0Ev`, which moved `this` back 16
bytes and freed all 32. *Virtual inheritance* (`: virtual public B`), which
shares one copy of a base in a diamond, adds virtual-base offsets to the
table; the course does not use it.

#### Exercises

**Exercise 5.13.** Declare the bases in the other order, `struct Beacon2
final : Pinger, Shape`. Predict `sizeof`, the offsets of the `Shape`
subobject, `scale` and `r`, and the secondary offset-to-top.

<details><summary>Answer</summary>

`Pinger` (8 bytes, just a vptr) comes first at 0; `Shape` is 8-aligned and
starts at 8, so `scale` is at 16 and `r` at 20, and `sizeof` is 24. The
`Shape` vtable is now the secondary one, with offset-to-top −8. Base order
saves 8 bytes here because `r` now fills `Shape`'s tail padding at 20,
instead of following an 8-aligned `Pinger` subobject.

</details>

**Exercise 5.14.** Converting `Beacon*` to `Pinger*` adds 16. What does
converting a null `Beacon*` give, and why must the compiler emit a test?

<details><summary>Answer</summary>

A null `Pinger*` (C++20 [conv.ptr]), so the compiler emits "if non-null,
add 16". Adding 16 to null would turn it into a non-null garbage pointer.

</details>

## 5.3 What a Virtual Call Costs

A virtual call costs less than its reputation, and not where most people
expect. This sub chapter reads the instructions, shows how GCC removes them,
and measures the part that matters.

### 5.3.1 Load, Load, Indirect Branch

A one-line wrapper around the course's `Enemy::update`, compiled at `-O2`,
shows the whole mechanism.

#### The Three Instructions

```cpp
extern "C" void update_enemy(Enemy* e, float dt) { e->update(dt); }
```

```asm
update_enemy:
	movq	(%rdi), %rax
	jmp	*24(%rax)
```

The x86-64 calling convention passes `this` in `%rdi` and `dt` in `%xmm0`.
The first instruction loads the vptr from offset 0 of the object. The second
loads slot 3, at byte offset 24, and jumps to whatever address it finds:
`Enemy::update` for a goblin, `Dragon::update` for a dragon. Since the call
is the last thing the function does, GCC turns it into a jump (a *tail
call*); at `-O1`, or in a function that does more after the call, it is the
usual `call *24(%rax)`. So a virtual call is *load, load, indirect
branch*. Compare the C book's hand-made `s->vt->accel(s, x)`: also two loads and an indirect call. C++
adds no hidden cost over the C idiom; it writes the same code without the
casts and without the chance to forget the table pointer.

**Example 5.16** (Which function sits in slot 3). The program reads slot 3
of three live objects:

```text
--- Example 5.16: Which function sits in slot 3
slot 3 (update): Goblin == TypoGoblin: yes, Goblin == Dragon: no
slot 2 (attack): Goblin == TypoGoblin: no
update() is at byte offset 24 of the vtable: the 24 in jmp *24(%rax)
```

`Goblin` and `TypoGoblin` both hold `Enemy::update` in slot 3, which is the
bug of Example 5.4 seen in memory: the misspelled `udpate` never entered the
table. `Dragon`'s slot 3 holds its override.

#### The Real Cost: What the Call Prevents

The two loads almost always hit the L1 cache: the vtable is shared and
stays hot, and the object is about to be used anyway. The costs that
matter are two others. First, the compiler cannot see through the call, so
it cannot *inline* the callee. Inlining is what lets the
optimizer propagate constants, keep values in registers and vectorize loops;
a loop over virtual calls is a sequence of black boxes.
Second, the indirect branch must be *predicted*, which
[§5.3.3](05-polymorphism.md#533-indirect-branch-prediction) measures.

None of this can change what the program computes. The *as-if rule* (C++20
[intro.abstract]) lets the optimizer transform a program in any way that
keeps its observable behaviour, so every optimization of
[§5.3.2](05-polymorphism.md#532-devirtualization) produces exactly the
results of the virtual call it replaces.

**Example 5.17** (Devirtualization does not change results). Two dragons
take 60 steps of 1/60 s: one through `Enemy&` (a virtual call), one through
`Dragon&` (a direct call, since `Dragon` is `final`).

```text
--- Example 5.17: Devirtualization does not change results
60 steps of 1/60 s: through Enemy& y = 7.999974, through Dragon& y = 7.999974
bitwise identical: yes
```

Both land on the same `float`, bit for bit. Neither is exactly 8, because
1/60 has no exact binary representation and 60 roundings accumulate (the
same effect that the clocks of [§9.4.2](09-game-loop.md#942-float-clocks)
must manage); the point is that the call mechanism cannot change the arithmetic.

#### Exercises

**Exercise 5.15.** Count the memory loads of a virtual call and of the C
book's `s->vt->accel(s, x)`. Which needs more?

<details><summary>Answer</summary>

Both need two: the table pointer, then the function pointer. Storing
function pointers directly in every object needs one load, at 8 bytes per
function per object.

</details>

**Exercise 5.16.** Why does `area_via_base` in the course's
`theory_devirt.s` end with `jmp *16(%rax)` while the same function at `-O1`
ends with `call *16(%rax)` and `ret`?

<details><summary>Answer</summary>

`-O2` enables *sibling-call optimization* (`-foptimize-sibling-calls`): a
call in tail position jumps instead, and the callee's `ret` returns straight
to the original caller. `-O1` does not. The dispatch is the same: load,
load, indirect transfer.

</details>

### 5.3.2 Devirtualization

*Devirtualization* turns an indirect call into a direct one whenever the
compiler can prove, or bet on, the target. A direct call can then be inlined.
GCC knows three ways.

#### final Classes

If the static type of the object is a `final` class, or the function is
declared `final`, no further override can exist, so the target is known.
`Dragon` is `final`:

```cpp
extern "C" void update_dragon(Dragon* d, float dt) { d->update(dt); }
```

```asm
update_dragon:
	movq	.LC1(%rip), %xmm1
	shufps	$0xe0, %xmm0, %xmm0
	mulps	%xmm1, %xmm0
	movq	8(%rdi), %xmm1
	addps	%xmm1, %xmm0
	movlps	%xmm0, 8(%rdi)
	ret
```

No vptr load and no indirect jump remain. (Through a `final` type GCC's
front end emits a direct `call _ZN6Dragon6updateEf` even at `-O0`; inlining
then needs optimization.) `Dragon::update`
(`pos_ += Vec2{0, -2} * dt`) is inlined and even vectorized: `shufps`
duplicates `dt` into two lanes, `mulps` multiplies both by the velocity
constant `.LC1`, `addps` adds the 8-byte position at `8(%rdi)`, and `movlps`
stores it back. The same happens to the course's `area_via_final` on a
`final` `Circle`.

**Example 5.18** (The constant in the final call). `.LC1` is emitted as two
32-bit words, `.long 0` and `.long -1073741824`. The program prints the bits
of the dragon's velocity:

```text
--- Example 5.18: The constant in the final call
Dragon's velocity Vec2{0, -2} as two .long words: 0 -1073741824
```

−2.0f is sign 1, biased exponent 128, mantissa 0: `0xC0000000`, which read as
a signed 32-bit integer is −1073741824. The constant in the assembly is
exactly the `Vec2{0.0f, -2.0f}` written in `Dragon::update`.

#### A Known Dynamic Type

If the object was created in view of the compiler, its dynamic type is
known, and the call can be resolved even without `final`:

```cpp
extern "C" float dragon_local_y()
{
    Dragon d({ 10, 10 });
    Enemy& e = d;
    e.update(1.0f);
    return e.position().y;
}
```

```asm
dragon_local_y:
	movss	.LC84(%rip), %xmm0
	ret
```

The compiler followed the vptr that the inlined constructor stored, found
`Dragon::update`, inlined it, and computed 10 − 2 × 1 at compile time. The
whole function returns a constant. The course's `area_local_object` does the
same with a `Square` of side 3 and returns 9.0f.

**Example 5.19** (A known dynamic type folds to a constant). The program runs
the same code and checks the constants in both listings:

```text
--- Example 5.19: A known dynamic type folds to a constant
dragon_local_y() = 8.0; bits of 8.0f = 1090519040
bits of 9.0f = 1091567616, bits of 3.14159265f = 1078530011
```

`.LC84` is `.long 1090519040`, which is 8.0f (exponent 127 + 3, since
8 = 2³). The course's `theory_devirt.s` holds `1091567616` (9.0f) for
`area_local_object` and `1078530011` (π rounded to `float`) for
`area_via_final`.

#### Speculative Devirtualization

`Goblin` is not `final`, so a `Goblin*` might point to a subclass defined
elsewhere and the target cannot be proven. GCC at `-O2` *bets* instead:
every class it knows of reachable through `Goblin*` uses `Enemy::update`, so
it compares the vtable slot with that address, runs an inlined copy on a
match and falls back to the indirect jump otherwise:

```asm
update_goblin:
	movq	(%rdi), %rax
	leaq	_ZN5Enemy6updateEf(%rip), %rdx
	movq	24(%rax), %rax
	cmpq	%rdx, %rax
	jne	.L655
	pxor	%xmm1, %xmm1
	mulss	%xmm0, %xmm1
	unpcklps	%xmm1, %xmm0
	movq	8(%rdi), %xmm1
	addps	%xmm1, %xmm0
	movlps	%xmm0, 8(%rdi)
	ret
.L655:
	jmp	*%rax
```

The indirect branch became a *conditional direct* branch, which the
predictor handles cheaply, plus an inlined body. The course's
`area_via_nonfinal` on a non-final `Square` compiles to the same shape. At
`-O1`, or with `-fno-devirtualize-speculatively`, GCC emits the plain
indirect transfer through slot 3 instead.

**Example 5.20** (Both paths of a speculative call). `SprintGoblin` derives
from `Goblin` and overrides `update` to move 3 units. The program passes a
`Goblin` and a `SprintGoblin` to its own copy of `update_goblin`:

```text
--- Example 5.20: Both paths of a speculative call
Goblin (guess right):        (1.0, 0.0)
SprintGoblin (guess wrong):  (3.0, 0.0)
```

The bet costs nothing in correctness: a miss takes the indirect jump to
`SprintGoblin::update`. The program's own code holds a further lesson.
Compiled at `-O2`, its `update_goblin` is the plain `movq 24(%rax), %rax;
jmp *%rax`: with `SprintGoblin` defined in the same file, GCC sees two
candidate targets and does not bet. Speculation pays only when the hierarchy
offers one likely target. Summarizing the three strategies:

| what the compiler knows | example | code |
|---|---|---|
| nothing | `update_enemy(Enemy*)` | load, load, `jmp *24(%rax)` |
| static type is `final` | `update_dragon(Dragon*)` | inlined, no load of the vptr |
| dynamic type in view | `dragon_local_y()` | constant |
| likely target only | `update_goblin(Goblin*)` | compare slot, inline on hit |

#### Exercises

**Exercise 5.17.** Mark `Goblin` as `final` and recompile `update_goblin` at
`-O2`. What changes?

<details><summary>Answer</summary>

The compare and the fallback disappear: the listing becomes the inlined
`Enemy::update` alone (`pxor`, `mulss`, `unpcklps`, `movq`, `addps`,
`movlps`, `ret`), like `update_dragon`. With `Goblin` final the target is
proven, not guessed.

</details>

**Exercise 5.18.** Can enabling devirtualization change a program's output?

<details><summary>Answer</summary>

Not for a program without undefined behaviour: it is an as-if
transformation (C++20 [intro.abstract]), as Example 5.17 checks. A program
that, say, calls a virtual function on a destroyed object may behave
differently, because only one version reads the stale vptr.

</details>

**Exercise 5.19.** The whole game contains only `Goblin` and `Dragon`. Why
can GCC still not resolve `e->update(dt)` for an `Enemy* e` in one
translation unit?

<details><summary>Answer</summary>

Another translation unit, or a shared library loaded at run time, may define
a new class derived from `Enemy`, and the compiler sees one file at a time.
`-flto -fwhole-program` gives it the whole program.

</details>

### 5.3.3 Indirect Branch Prediction

A modern processor executes far ahead of the instruction that is currently
finishing, so at a branch it *predicts* where to go. For an indirect branch,
the *branch target buffer* remembers where it went before, combined with
recent branch history. A correct prediction makes the branch almost free. A
wrong one is discovered only when the target address arrives, and the work
done on the wrong path is discarded: a *misprediction penalty* of roughly 15
to 20 cycles on current cores.

#### How the Predictor Learns

The course's theory benchmark makes 2,000,000 virtual `area()` calls on two
objects, one `Circle` and one `Square`: *sorted* (first all circle pointers,
then all square ones) or *shuffled* (`std::mt19937` seed 1). Both objects
stay in L1, so any difference comes from the predictor. A predictor that
guesses "same as last time" misses exactly when the target changes.

**Example 5.21** (Counting target changes). The program counts changes of
dynamic type between neighbours, then repeats the arithmetic on the theory
companion's measurement:

```text
--- Example 5.21: Counting target changes
2000000 calls on 2 objects: target changes sorted 1, shuffled 998612 (0.4993 per call)
measured 2.91 vs 7.32 ns/call: ratio 2.5, extra 4.41 ns/call, 8.8 ns = 18.5 cycles per miss
```

The sorted list changes target once; the shuffled list half the time, and
no history helps with random choices. One run on the book's platform (a
Xeon at 2.1 GHz) measured 2.91 ns per call sorted and
7.32 ns shuffled, 2.5 times slower. The extra 4.41 ns per call, at a 50 %
miss rate, is about 8.8 ns per miss, or 18.5 cycles at 2.1 GHz: the
misprediction penalty, measured. Timings vary between runs and machines; the
change counts do not.

Patterns are learnable: an alternating list changes target on every call,
yet a history-based predictor soon predicts it perfectly.

#### Sorting by Type

If order does not matter, the fix is to remove the randomness before the
loop.

**Example 5.22** (Sorting by type restores the easy pattern). The program
groups the shuffled list with `std::stable_partition` on
`typeid(*p) == typeid(Circle)`:

```text
--- Example 5.22: Sorting by type restores the easy pattern
target changes after grouping: 1
sum of areas: sorted 4141592.7, shuffled 4141592.7, grouped 4141592.7
```

One change remains, and the sums agree: 10⁶ × (3.14159274 + 1) =
4141592.74, where 3.14159274 is π rounded to `float`. This is the measured
reason renderers sort their draw lists by shader and material before
submitting them
([§12.1.2](12-renderer.md#1212-what-an-indirect-draw-call-costs)), and the
reason the entity component system of [Chapter 8](08-ecs.md) replaces "a list of polymorphic
objects" with "one dense array per component type". In a real game, sorting
also groups the *data* each kind touches, which helps the caches of
[§7.3.2](07-memory-performance.md#732-two-layouts-of-the-same-data).

#### Exercises

**Exercise 5.20.** How many target changes does an alternating list of 1000
pointers have? Is it slow?

<details><summary>Answer</summary>

999, yet it is not slow: the indirect predictor uses branch history, learns
a period-2 pattern and then predicts every call. One run of the benchmark
measured 2.87 ns per call alternating against 2.68 ns sorted. Counting
changes models only the simplest "same as last time" predictor.

</details>

**Exercise 5.21.** Show that the expected number of target changes in a
random arrangement of n/2 circles and n/2 squares is exactly n/2.

<details><summary>Answer</summary>

Two neighbours differ with probability 2 · (n/2)(n/2) / (n(n − 1)) =
n / (2(n − 1)). There are n − 1 neighbouring pairs, so by linearity of
expectation the expected count is (n − 1) · n / (2(n − 1)) = n/2 =
1,000,000 for n = 2,000,000. The observed 998,612 is 0.14 % below, about two
standard deviations (σ ≈ √n / 2 ≈ 707).

</details>

## 5.4 Alternatives to Virtual Dispatch

Virtual functions suit an open set of types with a fixed set of
operations. For other cases C++ offers `std::variant`, templates, and data
layouts that need no dispatch at all.

### 5.4.1 Closed Sets with std::variant

When the set of kinds is known and closed (the handful of shapes a physics
engine supports, the event types of
[§10.1.3](10-events-input.md#1013-giving-each-event-its-own-type)), a
*sum type* holds any one of them by value.

#### A Type-Safe Tagged Union

`std::variant<CircleV, SquareV>` holds either a `CircleV` or a `SquareV`,
plus a small *index* saying which (C++20 [variant]). It is the tagged union
of the C book, §6.4.1, with the bookkeeping done by the library: the index
is always consistent with the stored object, the right destructor always
runs, and asking for the wrong alternative is a checked error rather than
undefined behaviour.

```cpp
struct CircleV { float r = 1; };
struct SquareV { float s = 1; };
using ShapeV = std::variant<CircleV, SquareV>;
```

**Example 5.23** (std::variant as a tagged union).

```text
--- Example 5.23: std::variant as a tagged union
sizeof(ShapeV) = 8, index 0, holds CircleV: yes
after v = SquareV{3}: index 1, get_if<CircleV> is nullptr
std::get<CircleV>(v) throws bad_variant_access: yes
```

Eight bytes: a 4-byte float and a 1-byte index, padded to the float's
alignment. No vptr, no heap allocation, no pointer. `get_if` returns null
for the wrong alternative and `get` throws `std::bad_variant_access`.

#### std::visit and the Overloaded Pattern

`std::visit(f, v)` calls `f` with the alternative `v` currently holds (C++20
[variant.visit]). The idiomatic `f` is a set of lambdas merged into one
overloaded function object:

```cpp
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
```

`overloaded` inherits from every lambda and brings all their `operator()`s
into one overload set. If an alternative has no matching lambda, the program
does not compile: an exhaustiveness check for free.

**Example 5.24** (std::visit with overloaded lambdas). The 2,000,000 shuffled
shapes of Example 5.21, rebuilt as a `std::vector<ShapeV>`:

```text
--- Example 5.24: std::visit with overloaded lambdas
area_of(CircleV{1}) = 3.1415927, area_of(SquareV{3}) = 9.0
sum over the shuffled list: 4141592.7 (virtual: 4141592.7)
```

The results equal the virtual version. The code is different. libstdc++ 13
turns a visit over two alternatives into a test of the index byte and a
conditional branch, with both bodies inlined:

```asm
area_of:
	cmpb	$0, 4(%rdi)
	jne	.L670
	movss	(%rdi), %xmm1
	movss	.LC2(%rip), %xmm0
	mulss	%xmm1, %xmm0
	mulss	%xmm1, %xmm0
	ret
.L670:
	movss	(%rdi), %xmm0
	mulss	%xmm0, %xmm0
	ret
```

There is no jump table and no indirect branch, but there is still a branch
on data, and a random sequence of types still mispredicts it half the time.
In one run on the book's platform, summing 2,000,000 variants took 0.72 ns
per element sorted and 5.90 ns shuffled; the virtual version in the same run
took 2.72 and 7.73 ns. Inlining made the predictable case almost four times
faster, while the mispredictions remained.

#### Choosing Between Them

Arrange the types as rows of a table and the operations as columns.
Virtual functions group code by row: a new type is one new class, but a new
operation edits every class. A variant groups code by column: a new
operation is one visitor, but a new type edits every visitor. This tension
is the *expression problem*.

**Example 5.25** (Bytes per shape).

```text
--- Example 5.25: Bytes per shape
vector<unique_ptr<Shape>>: 8-byte pointer + 16-byte heap object = 24 bytes, 1 allocation per shape
vector<ShapeV>: 8 bytes in place, 0 allocations per shape
```

The variant is a third of the size before counting the allocator's own
per-block overhead, and its elements are contiguous, so a loop streams
through memory instead of chasing pointers.

| | virtual functions | `std::variant` |
|---|---|---|
| set of types | open: add a class anywhere | closed: listed in one place |
| adding an operation | edit every class | write one visitor |
| storage | heap object behind a pointer | in place, size of largest + index |
| dispatch | indirect branch, rarely inlined | index test, inlined |
| missing case | caught only if pure virtual | compile error |

The engine uses both: `IRenderer` is open (a new platform may appear), while
events and collision shapes are closed sets.

#### Exercises

**Exercise 5.22.** The theory companion asks you to replace
`std::vector<Shape*>` by `std::vector<std::variant<Circle, Square>>` and
predict the sorted/shuffled ratio. Predict it, and say how to remove the
effect.

<details><summary>Answer</summary>

The ratio gets *larger*, not similar: the measured run gave 0.72 against
5.90 ns, about 8×, because inlining shrinks the sorted case while the
shuffled case still mispredicts the index branch. (The theory companion's
hint that `std::visit` "compiles to a jump table" is not what GCC 13 does for
two alternatives: it emits a compare and a conditional branch.) To remove the
effect, turn the type into data rather than control flow. If each element
stores its size `x` and a kind byte, `sum += factor[kind] * x * x` with
`static constexpr float factor[2] = {π, 1}` compiles at `-O2` to an indexed
load and no branch at all. (The ternary `kind == 0 ? π : 1.0f` is not
enough: GCC 13 still emits a `je` for it.) Or group by type first.

</details>

**Exercise 5.23.** Predict `sizeof(std::variant<char, double>)` and
`sizeof(std::variant<Vec2, float>)`.

<details><summary>Answer</summary>

16 and 12. The storage is as large as the largest alternative (8 and 8), the
index takes one byte after it, and the total rounds up to the strictest
alignment (8 for `double`, 4 for `float`).

</details>

**Exercise 5.24.** You add `Triangle` to the shapes. List what must change in
the virtual design and in the variant design.

<details><summary>Answer</summary>

Virtual: one new class `Triangle final : Shape` overriding `area()`; no
existing code changes. Variant: the alias `ShapeV` gains `TriangleV`, and
every `std::visit` must gain a case; the compiler reports each one that
lacks it.

</details>

### 5.4.2 Static Polymorphism and Data-Oriented Layout

If the type is known at compile time, no run-time dispatch is needed at all.
This section shows two compile-time techniques and the data layout that
makes dispatch unnecessary.

#### Templates and Concepts as Static Interfaces

A function template is instantiated separately for each type it is used with
([§4.1](04-templates-stl.md#41-function-templates)), so every call inside it
is a direct call to a known function. A *concept* states the interface the
template expects (C++20 [temp.concept];
[§4.4.1](04-templates-stl.md#441-constraining-templates)):

```cpp
template <class T>
concept HasArea = requires(const T& t) {
    { t.area() } -> std::convertible_to<float>;
};

template <HasArea T>
double total_area(std::span<const T> items)
{
    double t = 0;
    for (const T& x : items) t += x.area();
    return t;
}
```

This is *static polymorphism*: one source, many types, resolved by the
compiler, with no common base and no virtual functions.

**Example 5.26** (A concept as a static interface). `CircleS` and `SquareS`
are plain structs with a non-virtual `area()`:

```text
--- Example 5.26: A concept as a static interface
sizeof(CircleS) = 4, HasArea<CircleS> true, HasArea<int> false
circles r = 1, 2, 3: 43.9823 (14 pi = 43.9823); squares s = 2, 3: 13.0
```

π(1 + 4 + 9) = 14π and 4 + 9 = 13. Each `CircleS` is one float. The price: `total_area<CircleS>` and
`total_area<SquareS>` are separate functions, and one container cannot hold
both kinds, because the type must be known where the code is instantiated.

#### The Curiously Recurring Template Pattern

The *curiously recurring template pattern* (CRTP) gives a base class access
to its derived class at compile time: the derived class passes itself as the
base's template argument.

```cpp
template <class D>
struct ShapeBase {
    float area() const { return static_cast<const D&>(*this).area_impl(); }
};
struct CircleC : ShapeBase<CircleC> {
    float r = 1;
    float area_impl() const { return 3.14159265f * r * r; }
};
```

`ShapeBase<CircleC>::area` knows that `*this` is really a `CircleC`, so its
downcast is valid and the call is direct and inlinable;
`template <class D> float crtp_area(const ShapeBase<D>& s)` works for every
shape built this way. Engines use CRTP for mixins such as "serializable",
where the behaviour is shared but the type is always known.

**Example 5.27** (The curiously recurring template pattern).

```text
--- Example 5.27: The curiously recurring template pattern
crtp_area(circle r=2) = 12.5664, crtp_area(square s=3) = 9.0
sizeof(CircleC) = 4, sizeof(CircleCV) = 16 (with a virtual destructor)
```

4π = 12.5664 and 3² = 9. `ShapeBase` has no data, so the *empty base
optimization* gives it zero bytes inside `CircleC`. Adding a virtual
destructor to the CRTP base (`CircleCV`) brings back the vptr and quadruples
the size, which is why CRTP bases normally have a `protected` non-virtual
destructor instead.

#### One Array per Type

The fastest dispatch is the one that never happens. If the engine stores all
circles in one array and all squares in another, a loop over each array
calls one known function on contiguous data: no vptr, no prediction, and
loops the compiler can vectorize.

**Example 5.28** (One array per type).

```text
--- Example 5.28: One array per type
1000000 circles + 1000000 squares: total 4141592.7, type tests per element: 0
bytes per shape: 4 (circle), 4 (square)
```

The total equals that of Example 5.22, with 4 bytes per shape instead of 24.
This is *data-oriented* design: the program arranges memory so that it
never has to ask an object what it is. [Chapter 8](08-ecs.md) builds the course's entity component
system on this idea, and [Chapter 7](07-memory-performance.md) measures the
cache effects that make it pay. Virtual functions remain in such an engine at the
coarse level: one call per system or per frame, not one per particle.

#### Exercises

**Exercise 5.25.** What happens if `total_area` is called with a
`std::span<const Vec2>`? Where does the error point?

<details><summary>Answer</summary>

`HasArea<Vec2>` is false, so there is no viable `total_area`. The
diagnostic points at the call and names the unsatisfied requirement
`t.area()`, instead of a page of errors from inside the template body.

</details>

**Exercise 5.26.** In `ShapeBase<D>::area`, what goes wrong if a class is
declared `struct SquareC : ShapeBase<CircleC>` by mistake?

<details><summary>Answer</summary>

`static_cast<const CircleC&>(*this)` then refers to an object that is not a
`CircleC`, and calling `area_impl` through it is undefined behaviour. A
common guard is a private constructor in `ShapeBase` with `friend D;`, so
that only `D` itself can derive from `ShapeBase<D>`.

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- S. B. Lippman, *Inside the C++ Object Model*, Addison-Wesley, 1996.
- S. Meyers, *Effective C++*, 3rd ed., Addison-Wesley, 2005.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- CodeSourcery et al., *Itanium C++ ABI*, 2001 (maintained online).
- K. Driesen and U. Hölzle, *The Direct Cost of Virtual Function Calls in
  C++*, Proceedings of OOPSLA, ACM, 1996.
- E. Gamma, R. Helm, R. Johnson and J. Vlissides, *Design Patterns:
  Elements of Reusable Object-Oriented Software*, Addison-Wesley, 1994.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
