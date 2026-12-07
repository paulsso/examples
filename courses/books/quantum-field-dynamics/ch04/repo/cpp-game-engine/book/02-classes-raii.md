# Chapter 2 — Classes and RAII

A game engine juggles thousands of resources at once: textures and vertex
buffers in video memory, sound buffers in the mixer, open files in the
asset loader, locks held by worker threads. Each one has to be released
exactly once, at the right moment, on every path the program can take,
including the paths where something has gone wrong. The C book spent a
whole chapter on getting this right by hand (the C book, §7.2), with
`init`/`free` pairs and `goto cleanup` ladders, and it showed how easily
the discipline breaks: one early `return` added during a late-night bug
fix, and a texture leaks every frame.

C++ moves the discipline into the type system. A *class* bundles data with
the functions that are allowed to touch it, so that the rules about the
data (its *invariants*) are enforced in one place. A *constructor* runs
when an object comes into existence, and a *destructor* runs when it goes
away, automatically, at a point the language defines precisely. Put the
acquisition of a resource in a constructor and its release in the
destructor, and cleanup can no longer be forgotten. This idiom has an
awkward name, *Resource Acquisition Is Initialization* (RAII), coined by
Stroustrup, and it is the single most important idea in C++. Every
later chapter depends on it: the smart pointers of
[Chapter 6](06-move-semantics.md#64-smart-pointers-and-ownership), the
allocators of [Chapter 7](07-memory-performance.md#72-custom-allocators),
the entity storage of [Chapter 8](08-ecs.md) and the thread pool of
[Chapter 14](14-concurrency.md#142-the-courses-job-system) are all RAII
types.

After this chapter you can write classes whose public interface keeps an
invariant; write constructors that initialize rather than assign; predict
when every object is constructed and destroyed, including during an
exception; explain why a class owning two raw resources is not
exception-safe while one built from two RAII members is; decide whether
a type should be copyable; wrap a C library's handles with
`std::unique_ptr`; and explain why an engine cannot free a GPU texture
the moment its handle dies. The material
is the course's own `TextureHandle`, `Player` and `demo_raii` in
`main.cpp`, and the construction-order experiment of
`theory_examples.cpp`.

All examples come from `book/examples/ch02.cpp`, which includes
`main.cpp` and checks every number quoted here. It runs under
AddressSanitizer and UndefinedBehaviorSanitizer, so no example executes
undefined behaviour; code that would appears only in excerpts that are
never run. The platform is x86-64 Linux, GCC 13.3, libstdc++ and the
Itanium C++ ABI.

## 2.1 From Structs to Classes

A C++ class is a C struct that has learned three things: it can hold
functions, hide its data, and control how it is created. This sub
chapter takes them in that order.
[Chapter 1](01-from-c-to-cpp.md#143-auto-range-for-and-the-standard-containers)
already used classes from
the standard library, `std::string` and `std::vector`; here we write
our own.

### 2.1.1 Member Functions and the this Pointer

This section shows what a member function is, what the compiler makes of
it, and what a static data member is.

#### Data and Functions Together

In C, a player is a struct and the operations on it are free functions
that take a pointer to it:

```cpp
struct PlayerC { std::string name; int hp; int max_hp; };

void player_take_damage(PlayerC* p, int amount) { p->hp = std::max(0, p->hp - amount); }
void player_heal(PlayerC* p, int amount)        { p->hp = std::min(p->max_hp, p->hp + amount); }
```

The course's first version of `Player` puts the same data and the same
operations in one declaration:

```cpp
class Player {
public:
    explicit Player(std::string name, int max_hp)
        : name_(std::move(name)), hp_(max_hp), max_hp_(max_hp) {}

    void take_damage(int amount) { hp_ = std::max(0, hp_ - amount); }
    void heal(int amount)        { hp_ = std::min(max_hp_, hp_ + amount); }

    bool is_alive() const { return hp_ > 0; }
    int hp() const { return hp_; }
    const std::string& name() const { return name_; }

private:
    std::string name_;
    int hp_;
    int max_hp_;
};
```

The course's `main.cpp` now adds a guard against negative amounts to each
operation and to the constructor, for the reason Exercise 2.4 finds; the
shape is the same.

The functions declared inside the class are *member functions*
(C++20 [class.mfct]). They are called with the member-access syntax,
`p.take_damage(130)`, and inside them the members are named directly:
`hp_` means "the `hp_` of the object this call is on". The trailing
underscore is only the course's naming convention for private data; it
marks a name that outside code never sees.

A useful analogy is a vending machine. The C struct is a box of snacks
with the lid off: anyone can take anything, and the rules ("pay first")
are a notice taped to the side. The class is the machine with the lid
locked; the only way in is through the buttons on the front, and each
button enforces the rule as part of what it does.

**Example 2.1** (A C-style player and a class). The program applies the
same damage and healing to a `PlayerC` and a `Player` and compares their
sizes. It then does to the C struct what no outside code can do to the
class.

```text
--- Example 2.1: A C-style player and a class
after 130 damage: C-style hp 0, class hp 0
after heal(60):   C-style hp 60, class hp 60
sizeof(PlayerC) = 40, sizeof(Player) = 40, sizeof(std::string) = 32
C-style caller writes pc.hp = -30: accepted, hp -30
```

Both versions compute the same values, and both occupy 40 bytes: 32 for
libstdc++'s `std::string` and 4 for each `int`. Member functions add
nothing to the size of an object. They are ordinary functions stored once
in the program's code, not copies stored in every object; only *virtual*
functions, the subject of
[Chapter 5](05-polymorphism.md#521-the-vptr-and-the-itanium-vtable), add a
hidden pointer. The difference
between the two versions is the last line: the struct accepts a negative
hit-point value from anyone, while the class offers no way to write one.

#### The Hidden this Pointer

If member functions are ordinary functions, how does `take_damage` know
which player to damage? The compiler passes the object's address as a
hidden first argument. Inside a member function that address is
available as the keyword `this` (C++20 [class.this]), a prvalue of type
`Player*`, and every bare member name is shorthand: `hp_` means
`this->hp_`. So `p.take_damage(130)` is, at the machine level, exactly
`player_take_damage(&p, 130)`. Under the System V x86-64 calling
convention of [§1.2.2](01-from-c-to-cpp.md#122-references-on-the-machine)
the hidden pointer travels in `%rdi`, the register of the first argument,
and the visible `int` moves over to `%esi`.

The class name is not lost. It becomes part of the linker symbol through
*name mangling*, the Itanium C++ ABI's scheme for encoding a C++ name and
its parameter types in a plain identifier. C needs no mangling because a
C function name is unique; in C++ two classes may both have a
`take_damage`, and one class may overload a name.

**Example 2.2** (Mangled names and the this parameter). The program
demangles four symbols that GCC emits for `main.cpp`, using the ABI's own
demangler `abi::__cxa_demangle`, and checks that `this` is the address of
the object the call is made on.

```text
--- Example 2.2: Mangled names and the this parameter
_ZN6Player11take_damageEi    -> Player::take_damage(int)
_ZNK6Player2hpEv             -> Player::hp() const
_ZN13TextureHandleD1Ev       -> TextureHandle::~TextureHandle()
_ZN13TextureHandleD2Ev       -> TextureHandle::~TextureHandle()
a.self() == &a: yes, b.self() == &a: no
sizeof(Probe) = 1 (an empty class still has size 1)
```

Read the first symbol from left to right: `_Z` starts every mangled name,
`N … E` brackets a nested name, `6Player` and `11take_damage` are
length-prefixed identifiers, and `i` is the parameter type `int`. The
`this` parameter does not appear, because it is implied by the nesting.
The `K` in the second symbol records that `hp` is a `const` member
function, which is part of its type ([§2.1.2](02-classes-raii.md#212-encapsulation-and-invariants)
returns to this). The destructor has two symbols, `D1` (the
*complete-object* destructor) and `D2` (the *base-object* destructor); they
differ only for classes with virtual bases, and for `TextureHandle` GCC
emits one body under both names. The empty class `Probe` has size 1
because every complete object must occupy at least one byte
(C++20 [expr.sizeof]), so that two distinct objects have distinct
addresses.

#### Static Data Members

A *static data member* belongs to the class, not to any object. The
course's `TextureHandle` uses one to hand out unique ids:

```cpp
class TextureHandle {
public:
    explicit TextureHandle(std::string name)
        : name_(std::move(name)), id_(next_id_++) { /* "upload" and log */ }
    // ...
private:
    std::string name_;
    int id_;
    static int next_id_;      // declared here: one counter for the whole program
};

int TextureHandle::next_id_ = 1;   // defined once, outside the class
```

A static member is a global variable whose name lives inside the class
and obeys its access control (C++20 [class.static.data]). It has static
storage duration, and exists however many `TextureHandle` objects exist,
including none. In C the counter would be a file-scope `static int`,
visible to the whole file; the class version is visible only to the
class's members. Since C++17 it can also be defined inside the class as
`static inline int next_id_ = 1;`.

**Example 2.3** (One counter for all texture handles). Three handles
created in one scope draw ids from the shared counter:

```text
--- Example 2.3: One counter for all texture handles
  [gpu] uploaded texture 'a.png' (id 1)
  [gpu] uploaded texture 'b.png' (id 2)
  [gpu] uploaded texture 'c.png' (id 3)
ids: 1 2 3; sizeof(TextureHandle) = 40
  [gpu] freed texture 'c.png' (id 3)
  [gpu] freed texture 'b.png' (id 2)
  [gpu] freed texture 'a.png' (id 1)
```

The ids are 1, 2, 3, and `sizeof(TextureHandle)` is 40: 32 bytes of
`std::string`, 4 of `id_`, and 4 bytes of *padding* that round the size
up to a multiple of the class's alignment, 8 (the C book, §6.2 derives the
padding rules, which are unchanged in C++). The counter takes no space in
any object. Notice also the three "freed" lines, in the reverse order of
the "uploaded" lines, which nobody wrote a call for; they are the subject
of [§2.2](02-classes-raii.md#22-object-lifetime).

#### Exercises

**Exercise 2.1.** What is `sizeof` a struct holding a `std::string`
followed by one `char`, on our platform? Explain the number.

<details><summary>Answer</summary>

40 bytes: 32 for the string, 1 for the `char`, and 7 bytes of tail
padding, because the struct's alignment is 8 (from the pointer inside the
string) and its size must be a multiple of its alignment so that arrays
of it keep every element aligned.

</details>

**Exercise 2.2.** Demangle `_ZNK6Player8is_aliveEv` by hand.

<details><summary>Answer</summary>

`N … E` is a nested name, `K` marks a `const` member function, `6Player`
and `8is_alive` are the class and function names, and `v` is an empty
parameter list (`void`). The result is `Player::is_alive() const`.

</details>

### 2.1.2 Encapsulation and Invariants

This section covers access control, the invariant it protects, and
`const` member functions.

#### Access Control

The keywords `public` and `private` divide a class into the interface
that any code may use and the implementation that only the class's own
members may touch (C++20 [class.access]). Access control is checked at
compile time and costs nothing at run time; `private` members are laid
out in the object exactly like public ones. The only difference between
`struct` and `class` in C++ is the default access: members and base classes
of a `struct` are public until a label says otherwise, those of a `class`
private. By
convention, the course uses `struct` for plain bundles of data with no
rules to protect, such as the `Vec2` of [Chapter 3](03-game-math.md#311-the-vec2-struct), and `class` for types
with an invariant.

**Example 2.4** (What outside code may touch). C++20 *concepts*, which
[Chapter 4](04-templates-stl.md#44-concepts) treats fully, can test at compile time whether an expression is
well-formed. Access is checked inside the test, so an expression that
names a private member makes the concept false instead of producing an
error:

```cpp
template <typename T> concept reads_max_hp_member = requires(T& p) { p.max_hp_; };
template <typename T> concept calls_hp = requires(T& p) { p.hp(); };
```

```text
--- Example 2.4: What outside code may touch
Player: read p.max_hp_ no, call p.hp() yes, call p.take_damage(1) yes
struct S { int x; }: s.x public;  class C { int x; }: c.x private
```

Outside code can call the three public functions but cannot even read
`max_hp_`. Writing `p.max_hp_ = 1000;` in ordinary code fails to compile
with "'int Player::max_hp_' is private within this context". Access
control prevents accidents, not malice: a pointer cast can still reach
the bytes.

#### Class Invariants

An *invariant* is a statement about an object's state that is true
whenever no member function is running. `Player`'s invariant is
`0 ≤ hp_ ≤ max_hp_`. The constructor establishes it (`hp_` starts at
`max_hp_`), and every public member function that changes `hp_` restores
it before returning. In the first version `take_damage` clamps at 0 with
`std::max` and `heal` clamps at the maximum with `std::min`, at least for
the amounts a game passes; Exercise 2.4 checks that claim. Since no other
code can write `hp_`, only these functions can break the invariant. That is the payoff
of encapsulation: to find out why a player has negative health in C, you
search the whole program for writes to `hp`; in C++ you read three
functions.

Think of a bank account. The balance is private; deposits and
withdrawals go through a teller who checks each transaction. An auditor
who wants to know whether a negative balance is possible does not read
every customer's history, only the teller's rulebook.

**Example 2.5** (The invariant under random play). The program applies
100,000 random calls to `take_damage` and `heal`, with amounts from 0
to 59 drawn from `std::mt19937` seeded with 2024, checks the invariant
after every call, and recomputes the final hit points independently with
explicit `if`-based clamping.

```text
--- Example 2.5: The invariant under random play
100000 random take_damage/heal calls (seed 2024): min hp 0, max hp 100, violations 0
final hp 46 (an independent clamp computation agrees: yes)
```

The extremes 0 and 100 are both reached and never crossed. This style of
test, random operations followed by an invariant check, is called
*property-based* or *fuzz* testing; it is cheap to write once the
invariant is stated precisely. It also has a blind spot: it only explores
the inputs the generator produces. Exercise 2.4 finds an input this one
never tries, one that broke the first version.

#### const Member Functions

A member function declared with a trailing `const`, like `hp() const`,
promises not to modify the object. Inside it, `this` has type
`const Player*` instead of `Player*` (C++20 [class.this]), so any attempt
to assign a member is a compile error. The promise is what makes the
function usable through a `const Player&`: a function that receives
`const Player& p` may call `p.hp()` and `p.is_alive()` but not
`p.take_damage(1)`. Passing large objects by `const&` is the C++ default
for read-only parameters, so a class whose observers are not marked
`const` is nearly unusable.

**Example 2.6** (Calling through a const reference). The same concept
test, applied to `const Player`, and a small class `Probe` that reports
the type of `this` in a `const` and a non-`const` member function:

```text
--- Example 2.6: Calling through a const reference
const Player&: hp() yes, is_alive() yes, take_damage(1) no
inside a const member function this is const Probe*: yes; inside a non-const one, Probe*: yes
```

The `const` is part of the function's type, which is why the mangled name
in Example 2.2 carried a `K`, and why a class may overload a function on
it: `std::vector` has both `T& operator[](size_t)` and
`const T& operator[](size_t) const`, and the compiler picks by the
constness of the object. In C the nearest equivalent is a `const Player*`
parameter, which documents the promise but requires every function to
repeat it.

#### Exercises

**Exercise 2.3.** Why would a `const` member function
`void hit() const { hp_ -= 1; }` fail to compile, and what is the
precise type of the expression `this` inside it?

<details><summary>Answer</summary>

Inside a `const` member function `this` is `const Player*`, so `hp_`,
which means `this->hp_`, is a `const int` lvalue, and assignment to it is
ill-formed. The function must either drop the `const` or not modify the
object.

</details>

**Exercise 2.4.** The comment in `main.cpp` says `Player`'s hit points
"never go below 0 or above max". In the first version shown in
[§2.1.1](02-classes-raii.md#211-member-functions-and-the-this-pointer), find two calls
that break this, predict the hit points they produce on a fresh
`Player("Ari", 100)`, and fix the class.

<details><summary>Answer</summary>

`take_damage(-50)` computes `std::max(0, 100 + 50)` and sets `hp_` to
150, above the maximum; the program checks this value. `heal(-200)`
computes `std::min(100, 100 - 200)` and sets `hp_` to −100. The clamps
assume non-negative amounts. Fix: reject or clamp negative amounts at the
top of each function (`amount = std::max(0, amount);`), or clamp both
bounds in both functions with `std::clamp(hp_ ± amount, 0, max_hp_)`.
The course's `main.cpp` now ignores amounts that are not positive (both
calls leave its `Player` at 100, as the program checks) and clamps a
negative `max_hp` to 0 in the constructor.

</details>

### 2.1.3 Constructors and Initialization

This section covers how members get their first values, why
`TextureHandle`'s constructor is `explicit`, and how to take a string a
constructor intends to keep.

#### The Member Initializer List

A *constructor* is a member function with the class's name and no return
type. Its job is to turn raw storage into a valid object, which means
establishing the invariant. The members are initialized in the *member
initializer list*, the part between the colon and the body
(C++20 [class.base.init]):

```cpp
explicit Player(std::string name, int max_hp)
    : name_(std::move(name)), hp_(std::max(0, max_hp)), max_hp_(std::max(0, max_hp)) {}
```

This is the current `main.cpp`; the `std::max` keeps a negative
`max_hp` from starting the object outside its invariant.
By the time the body (here empty) starts, every member already exists.
A member that is not in the list is *default-initialized*, which for a
class type means its default constructor runs and for an `int` means it
has an indeterminate value. Writing `hp_ = max_hp;` in the body is
therefore not initialization but assignment to an object that was
already constructed. For an `int` the difference is cosmetic; for a
class type it costs a default construction followed by an assignment.
For some members the list is mandatory: a `const` member or a reference
member cannot be assigned at all, and a member without a default
constructor cannot be default-initialized. A member can also carry a
*default member initializer* in its declaration, as in `int hp_ = 100;`;
it is used whenever a constructor's list does not mention that member.

**Example 2.7** (Initialize, do not assign). A type `Counted` counts its
own default constructions, constructions from an `int`, and assignments.
`ListInit` initializes a `Counted` member in the list; `BodyAssign` assigns
it in the body:

```cpp
struct ListInit   { Counted c; explicit ListInit(int x) : c(x) {} };
struct BodyAssign { Counted c; explicit BodyAssign(int x) { c = x; } };
```

```text
--- Example 2.7: Initialize, do not assign
member initializer list : 0 default ctor, 1 ctor(int), 0 assignment
assignment in the body  : 1 default ctor, 1 ctor(int), 1 assignment
```

The list does one construction. The body version does three: the
default construction of `c` before the body, a temporary `Counted` built
from `x` (the assignment operator takes a `Counted`), and the assignment.
Both end with the same value; for a member whose default constructor
acquires something, the waste can be large.

#### explicit Constructors

A constructor that can be called with one argument also defines an
*implicit conversion* from the argument's type (C++20 [class.conv.ctor]).
Without `explicit`, `TextureHandle t = std::string("hero.png");` would
compile, and so would passing a string to a function that expects a
`TextureHandle`: the compiler would silently upload a texture to make the
call fit. For a type that owns a resource that is almost never wanted.
Marking the constructor `explicit` removes it from *copy-initialization*
(the `=` form and argument passing) while keeping
*direct-initialization*, `TextureHandle t("hero.png");`, where the reader
can see the construction.

**Example 2.8** (No silent conversion to a texture). The traits
`std::is_convertible_v` and `std::is_constructible_v` answer the two
questions at compile time; `Implicit` is a class with a non-`explicit`
`Implicit(std::string)` constructor.

```text
--- Example 2.8: No silent conversion to a texture
TextureHandle t = name;  error (explicit)
TextureHandle t(name);   compiles
Implicit i = name;       compiles (constructor not explicit)
```

Make every single-argument constructor `explicit` unless the conversion
is genuinely an identity, such as `const char*` to a string type.
`Player`'s two-argument constructor is `explicit` too: since C++11 that
forbids the copy-list-initialization `Player p = {"Ari", 100};`.

#### Sink Parameters and std::move

`TextureHandle` and `Player` take their `name` parameter *by value* and
then initialize the member with `std::move(name)`. A parameter that the
function intends to store is called a *sink*. `std::move` does not move
anything itself; it is a cast to an rvalue reference, which tells the
member's constructor that the source is about to die and its contents may
be taken ([§6.1.2](06-move-semantics.md#612-value-categories) covers the mechanism). The alternative is to take
`const std::string&` and copy into the member. Which costs less depends on
what the caller passes.

**Example 2.9** (Copies and moves into a member). `SinkByValue` takes a
`Counted` by value and moves it into its member; `SinkByConstRef` takes
`const Counted&` and copies. Each is called once with a named variable (an
*lvalue*) and once with a temporary:

```text
--- Example 2.9: Copies and moves into a member
                     lvalue argument   temporary argument
by value + std::move  1 copy, 1 move    0 copy, 1 move
by const&             1 copy, 0 move    1 copy, 0 move
```

With an lvalue argument both versions make one copy, because the caller
keeps its variable; the by-value version adds a cheap move. With a temporary the by-value
version makes no copy at all: since C++17 the parameter is initialized
directly from the temporary (C++20 [dcl.init]), and the only work left is
the move into the member. The `const&` version copies even a temporary
that is about to be destroyed. Hence the course's idiom: take sinks by
value and move.

One refinement is specific to `std::string`. Libstdc++ stores strings of
up to 15 characters inside the 32-byte object itself (the *small-string
optimization*), so moving `"grass.png"` copies its characters just as a
copy would; the move only saves an allocation for longer names. And the
moved-from parameter is left in a *valid but unspecified* state
(C++20 [lib.types.movedfrom];
[§6.1.3](06-move-semantics.md#613-moved-from-objects)): it may be destroyed or assigned to, and
reading it is not undefined behaviour, but its value must not be relied
upon, so the constructor never reads `name` after the move.

#### Exercises

**Exercise 2.5.** Count copies and moves for
`SinkByValue v(std::move(name));`, where `name` is a named `Counted`.

<details><summary>Answer</summary>

0 copies and 2 moves: `std::move(name)` makes the argument an rvalue, so
the parameter is move-constructed from `name`, and the member is then
move-constructed from the parameter. The program checks both counts.
Afterwards `name` is valid but unspecified.

</details>

**Exercise 2.6.** A class has a member `const int max_hp_;` and a
constructor that writes `max_hp_ = max_hp;` in its body. What does the
compiler say, and what is the fix?

<details><summary>Answer</summary>

GCC reports two errors: "uninitialized const member", because a
`const` object must be initialized and the list does not do it, and
"assignment of read-only member". The fix is to initialize it in the
list: `: max_hp_(max_hp)`.

</details>

**Exercise 2.7.** Which of these compile, given the course's
`TextureHandle`? (a) `TextureHandle a("x.png");` (b)
`TextureHandle b = std::string("x.png");` (c) `void bind(const TextureHandle&); bind(std::string("x.png"));`

<details><summary>Answer</summary>

Only (a). (b) is copy-initialization and (c) needs an implicit conversion
to bind the reference; `explicit` forbids both. Without `explicit`, (c)
would construct a temporary `TextureHandle`, upload and free a texture
just to make the call fit.

</details>

## 2.2 Object Lifetime

An object's *lifetime* begins when its initialization completes and ends
when its destructor starts (C++20 [basic.life]). RAII rests on the
language defining both ends exactly. This sub chapter shows where they
fall for each kind of object.

### 2.2.1 Scope and Destructors

This section shows destructors running at the end of a scope, in reverse
order, on every way out of it.

#### Destructors Run at the Closing Brace

A *destructor* is the member function `~ClassName()`, with no parameters
and no return value (C++20 [class.dtor]). For an object with *automatic
storage duration*, a local variable, the compiler inserts a call to the
destructor at every point where control leaves the variable's scope.
`TextureHandle`'s destructor "frees" the texture:

```cpp
~TextureHandle()
{
    std::cout << "  [gpu] freed texture '" << name_ << "' (id " << id_ << ")\n";
}
```

The course's `demo_raii` opens two nested scopes, each with a handle, and
then exercises the `Player`.

**Example 2.10** (The course's demo_raii). The program calls
`demo_raii()` from `main.cpp` unchanged:

```text
--- Example 2.10: The course's demo_raii
entering outer scope
  [gpu] uploaded texture 'grass.png' (id 4)
  [gpu] uploaded texture 'hero.png' (id 5)
  using hero.png and grass.png
  [gpu] freed texture 'hero.png' (id 5)
  inner scope closed
  [gpu] freed texture 'grass.png' (id 4)
outer scope closed — both textures freed, no manual code
Ari: hp 0, alive: no
Ari healed to 60 hp
```

No release function is called anywhere. `hero.png` is freed at the
inner closing brace, before "inner scope closed", and `grass.png` at the
outer one. The ids are 4 and 5, not the 1 and 2 that `./main` prints, because Example 2.3 already used 1 to 3: the
counter of [§2.1.1](02-classes-raii.md#211-member-functions-and-the-this-pointer)
belongs to the program, not to a scope. The last two lines repeat the
invariant of [§2.1.2](02-classes-raii.md#212-encapsulation-and-invariants):
130 damage on 100 hit points leaves 0, not −30.

This is the hotel key card. Checking in (construction) activates the
card; checking out (the closing brace) deactivates it, whether you leave
by the front door or the fire escape. The guest never has to remember to
hand the card back.

#### Reverse Order of Destruction

Objects with automatic storage duration that were constructed in a scope
are destroyed on exit from that scope in the reverse order of their
construction (C++20 [stmt.jump]). The same reverse order applies to the
elements of an array and, as [§2.3](02-classes-raii.md#23-construction-order-and-exception-safety)
shows, to the members of a class. The reason is dependency: an object
constructed later may refer to one constructed earlier (a sprite to its
texture, a lock to its mutex), so the later object must go first while
the earlier one still exists. Destruction is a stack: last in, first out.

**Example 2.11** (Locals and array elements in reverse). Three locals of
the logging type `Res`, which records `+name` when it acquires and `-name`
when it releases, and an array of three numbered `Tagged` objects:

```text
--- Example 2.11: Locals and array elements in reverse
three locals : +a +b +c -c -b -a
Tagged arr[3]: +0 +1 +2 -2 -1 -0
```

The release sequence mirrors the acquisition sequence. A careful C
programmer writes this order by hand in a `goto cleanup` ladder (the C
book, §7.2.1); in C++ the compiler writes the ladder.

#### Every Exit Path

The guarantee covers every way of leaving a scope: falling off the end,
`return`, `break`, `continue`, `goto`, and an exception passing through.
The exception case is *stack unwinding*: on its way to a matching
`catch`, the runtime destroys every fully constructed automatic object
in each scope it leaves (C++20 [except.ctor]). This function acquires two
resources and leaves in four ways:

```cpp
int load_level(int path)
{
    Res level("level");
    if (path == 0) return 0;
    Res music("music");
    if (path == 1) return 1;
    if (path == 2) throw std::runtime_error("corrupt level");
    g_log.push_back("done");
    return 3;
}
```

**Example 2.12** (Every exit path releases). Each path's log; path 2 is
caught by the caller, which logs `caught`:

```text
--- Example 2.12: Every exit path releases
path 0: +level -level
path 1: +level +music -music -level
path 2: +level +music -music -level caught
path 3: +level +music done -music -level
```

Path 0 leaves before `music` is constructed, so only `level` is released:
the compiler destroys exactly the objects whose construction completed.
Path 2 shows unwinding: both resources are released before the handler
runs. In C the same function needs a cleanup label reached by `goto`
from every exit, or a release call before every `return` (the C book,
§12.3.2 shows error handling without exceptions).

#### Exercises

**Exercise 2.8.** Predict the log of
`{ Res a("a"); { Res b("b"); } Res c("c"); }`.

<details><summary>Answer</summary>

`+a +b -b +c -c -a`. `b` dies at the end of its inner block, before `c`
is constructed; `c` then dies before `a` because it was constructed
after it.

</details>

**Exercise 2.9.** A C function opens a file, allocates a buffer and
locks a mutex, and has five `return` statements. Rewrite its resource
handling in C++ with no explicit release call, naming the standard type
for each resource.

<details><summary>Answer</summary>

Use `std::ifstream` (or `std::unique_ptr<FILE, Closer>`,
[§2.4.1](02-classes-raii.md#241-ownership-and-copying)) for the file,
`std::vector<char>` for the buffer, and `std::lock_guard<std::mutex>`
for the lock, declared in the order the C code acquires them. All five
`return`s then release the resources in reverse order with no code at
the return sites.

</details>

**Exercise 2.10.** What does path 1 of Example 2.12 log if `music` is
declared before `level`, as `Res music("music"); Res level("level");` at
the top of the function?

<details><summary>Answer</summary>

`+music +level -level -music`. The destruction order follows the order
of construction, whatever the names mean.

</details>

### 2.2.2 Storage Duration and Temporaries

Not every object is a local variable. This section covers the other ways
objects come and go: statics, temporaries, and objects created with
`new`.

#### Four Storage Durations

Every object has a *storage duration*, which bounds its lifetime
(C++20 [basic.stc]). The four match C's (the C book, §7.1.1), with C's
"allocated" renamed "dynamic":

| Storage duration | Created | Destroyed | Examples |
|---|---|---|---|
| automatic | when its declaration is reached | at the end of its block | local variables, parameters |
| static | before `main`, or at first pass through a local declaration | after `main` returns, in reverse order of construction | globals, `static` locals and members |
| thread | when its thread starts, or at first use | when its thread ends | `thread_local` variables |
| dynamic | at `new` | at `delete` | heap objects |

What C++ adds is that each of these ends runs a destructor. A static
object's destructor runs during program shutdown, after `main` returns,
which is why the "freed" messages of a global `TextureHandle` would
appear after the last line of `main`'s output. A `static` local variable
is constructed the first time control passes through its declaration,
and since C++11 that initialization is thread-safe: if two threads reach
it at once, one constructs and the other waits (C++20 [stmt.dcl]).

**Example 2.13** (A function-local static is built once). A function
returns a reference to a `static Registry` inside it; the program calls it
three times and increments a counter in the registry each time:

```text
--- Example 2.13: A function-local static is built once
registry() called 3 times: constructed 1 time(s), entries 3
```

All three calls see the same object, constructed on the first call only.
This is the *Meyers singleton*, the usual way to give an engine subsystem
such as a logger one global instance, constructed on demand. It avoids
the problem that globals in different source files are constructed in an
unspecified order relative to each other.

#### Temporaries End at the Semicolon

A *temporary* is an unnamed object created while evaluating an
expression, such as `Res("tmp")` in `Res("tmp").name.size()`. It is
destroyed at the end of the *full-expression* that created it, roughly
the next semicolon (C++20 [class.temporary]), with one exception: binding
it directly to a `const` or rvalue reference extends its lifetime to the
reference's.

**Example 2.14** (Temporaries end at the semicolon).

```text
--- Example 2.14: Temporaries end at the semicolon
Res("tmp").name.size() = 3: before +tmp -tmp after
const Res& r = Res("ext"): +ext use:ext -ext
```

The first temporary lives only long enough for `.name.size()` to read 3
from it. The second is bound to `r`, so it lives until `r`'s scope ends,
after the use. Lifetime extension does not pass through function calls:
a function that returns `const std::string&` to one of its own locals, or
to a temporary argument, returns a dangling reference, and a later read
through it is undefined behaviour. Only the direct binding extends a
lifetime. This excerpt is never run:

```cpp
const std::string& first_name(const std::string& full) { return full; }
const std::string& n = first_name(std::string("Ari Vale"));  // temporary dies at ';'
std::cout << n;                                              // UB: n dangles
```

A temporary RAII object is also a classic bug in the other direction:
`std::lock_guard<std::mutex>{m};` creates a temporary that locks `m` and
unlocks it again at the semicolon, protecting nothing. (The variant with
parentheses, `std::lock_guard<std::mutex>(m);`, parses as the declaration
of a new variable named `m` and fails to compile.) The lock must be
named: `std::lock_guard<std::mutex> lock(m);`.

#### new and delete

An object with dynamic storage duration is created by a *new-expression*
and lives until a *delete-expression* ends it (C++20 [expr.new],
[expr.delete]). Unlike C's `malloc`, `new` does two things: it obtains
storage (by calling the allocation function `operator new`) and then
runs a constructor in it. Symmetrically, `delete` runs the destructor and
then releases the storage. `new T[n]` constructs `n` elements in order,
and `delete[]` destroys them in reverse. Mixing the forms (`delete` on
memory from `new[]`, or `free` on memory from `new`) is undefined
behaviour.

The two steps can be separated, which makes the distinction between
storage and lifetime concrete: `::operator new(size)` returns raw storage
with no object in it, *placement new* `new (p) T` constructs an object in
given storage, and an explicit destructor call `p->~T()` ends the
object's lifetime without releasing the storage. [Chapter 7](07-memory-performance.md#723-the-object-pool)'s allocators
are built on exactly this split.

**Example 2.15** (Dynamic lifetime with new and delete).

```text
--- Example 2.15: Dynamic lifetime with new and delete
new/delete      : +heap work -heap
new[3]/delete[] : +0 +1 +2 -2 -1 -0
operator new + placement new: 0 events after allocation, then +7 -7
```

After the raw allocation the log is empty: storage exists, but no object
does. A dynamically allocated object is the one case where RAII does not
happen by itself: nothing destroys it when the plain pointer returned by
`new` goes out of scope. The cure is to hand the pointer to an RAII owner
at once, which is what `std::unique_ptr` ([§2.4.1](02-classes-raii.md#241-ownership-and-copying))
does; modern engine code almost never writes a bare `delete`.

#### Exercises

**Exercise 2.11.** In which order are `a`, `b` and `c` destroyed, given
`Res a("a");` at namespace scope, `static Res b("b");` inside a function
`f` that `main` calls once, and `Res c("c");` as a local of `main`?

<details><summary>Answer</summary>

`c` first, when `main` returns. Then the statics, in reverse order of the
completion of their construction: `a` was constructed before `main`
started (GCC initializes namespace-scope objects then) and `b` during the
call to `f`, so `b` is destroyed before `a`.
The order is `-c -b -a`.

</details>

**Exercise 2.12.** Is `std::string_view v = std::string("tmp");` safe to
use on the next line? Explain using the rules of this section.

<details><summary>Answer</summary>

No. `std::string_view` is not a reference, so binding it does not extend
the temporary's lifetime: the string dies at the semicolon and `v`
refers to dead characters. Reading through `v` is undefined behaviour.

</details>

## 2.3 Construction Order and Exception Safety

A class with several members is built in steps, and any step can fail.
The language fixes the order of the steps and says exactly what is
undone when one fails. This sub chapter states those rules and shows why
they make RAII members exception-safe by construction.

### 2.3.1 Members in Declaration Order

This section states the order in which a class's parts are constructed
and destroyed, and the trap that the order sets for initializer lists.

#### Declaration Order, Not List Order

The members of a class are initialized in the order in which they are
*declared* in the class, whatever order the member initializer list is
written in, and destroyed in exactly the reverse order
(C++20 [class.base.init], [class.dtor]). The experiment of
`theory_examples.cpp` uses three `Res` members, the last of which can be
told to fail:

```cpp
struct Sprite {
    Res texture{ "tex" };
    Res sound{ "snd" };
    Res shader;
    explicit Sprite(bool fail_shader) : shader("shd", fail_shader) {}
};
```

`texture` and `sound` use default member initializers, and `shader` is
initialized in the constructor's list; all three are initialized before
the (empty) body runs.

**Example 2.16** (Members in declaration order). A `Sprite` created and
destroyed with no failure:

```text
--- Example 2.16: Members in declaration order
full lifetime : +tex +snd +shd -shd -snd -tex
```

Why declaration order rather than list order? A class can have several
constructors with lists in different orders, but only one destructor,
which must undo construction in reverse. Declaration order is the one
order that every constructor and the destructor can agree on.

#### The List Does Not Reorder

Writing the initializer list in a different order changes nothing at run
time, but it misleads the reader, so GCC and Clang warn with `-Wreorder`,
which `-Wall` enables in C++. The danger is a member whose initializer
reads another member. If the read member is declared later, it has not
been initialized yet. This excerpt is never run:

```cpp
struct BadBuffer {
    std::vector<int> data_;           // declared first: initialized first
    std::size_t size_;
    explicit BadBuffer(std::size_t n) : size_(n), data_(size_, 7) {}   // reads size_ too early
};
```

The list suggests `size_` is set first, but `data_` is constructed first,
from `size_`'s indeterminate value: undefined behaviour, in practice a
vector of arbitrary size. Declare `size_` first, or better, initialize
both from the parameter `n`.

**Example 2.17** (The list does not reorder). A class `Reordered`
declares `texture`, `sound`, `shader` but writes its list as
`shader("shd"), sound("snd"), texture("tex")` (the example program
silences `-Wreorder` for this one class). `Buffer` declares `size_`
before `data_` and initializes `data_(size_, 7)` safely:

```text
--- Example 2.17: The list does not reorder
list written shd, snd, tex : +tex +snd +shd -shd -snd -tex
Buffer(4): size_ 4, data_.size() 4, data_[3] 7
```

The log is identical to Example 2.16. For the reordered list GCC warns
that "'Reordered::shader' will be initialized after" `sound`, a warning
that is always worth fixing.

#### Bases Before Members

A class can *derive* from a base class
([§5.1.1](05-polymorphism.md#511-inheritance-and-overriding) develops
inheritance). For a class without virtual bases, construction runs the
base classes in the order listed, then the members in declaration order,
then the constructor body. Destruction runs the destructor body, then the
members in reverse, then the bases in reverse (C++20 [class.base.init],
[class.dtor]). Think of a house: foundation (the base), then walls and
fittings (the members), then the house-warming party (the body).
Demolition clears up the party, strips the fittings, and removes the
foundation last.

**Example 2.18** (Bases before members, body last). `Derived` inherits
from `Base`, has two `Res` members and logs in its body and destructor
body:

```text
--- Example 2.18: Bases before members, body last
Derived d: +base +m1 +m2 body ~body -m2 -m1 -base
```

When the constructor body runs, every member and base is fully
constructed, so the body may use them all. When the destructor body runs,
they all still exist, so it may use them too. In the Itanium ABI the
destructor function `D1` contains this whole sequence: the user's body,
then calls to each member's destructor, then the base's.

#### Exercises

**Exercise 2.13.** Reorder `Sprite`'s initializer list to
`shader(...), texture(...), sound(...)` (writing all three in the list).
What changes in the log, and what does the compiler say?

<details><summary>Answer</summary>

Nothing changes at run time: the log is still
`+tex +snd +shd -shd -snd -tex`, as Example 2.17 shows for a similar
reordering. With `-Wall`, `-Wreorder` warns that the list does not match
the declaration order.

</details>

**Exercise 2.14.** Predict the log of a class that declares `Res b{"b"};`
then `Res a{"a"};`, has a constructor `C() : a("a"), b("b") {}`, and a
base class that logs `+base` and `-base`.

<details><summary>Answer</summary>

Construction: `+base +b +a`; destruction: `-a -b -base`. The base comes
first, then the members in declaration order (`b` before `a`), whatever
the list says.

</details>

### 2.3.2 Partial Construction

This section answers the question that makes RAII necessary: what
happens when a constructor fails halfway?

#### When a Constructor Throws

A constructor has no return value, so the idiomatic way for it to report
failure is to throw an exception (the alternative, a half-valid object
plus an `is_ok()` flag, puts the invariant back in the caller's hands). Suppose the k-th member's constructor throws.
The rule is: members 1 … k−1, which were completely constructed, are
destroyed in reverse order; member k is not, because its own constructor
did not complete (any of *its* subobjects that did complete are destroyed
by the same rule, one level down); members k+1 onwards were never
started; and the class's own destructor is *not* called
(C++20 [except.ctor]). The last point follows from the definition of
lifetime: an object's lifetime begins when its initialization completes
(C++20 [basic.life]), and this object's initialization never completed,
so there is no object to destroy, only parts.

**Example 2.19** (When a constructor throws). `Sprite(true)` makes the
shader's constructor throw. A second class, `LoudSprite`, has the same
members plus a destructor body that logs `~LoudSprite`:

```text
--- Example 2.19: When a constructor throws
shader throws : +tex +snd -snd -tex (no -shd: it never existed)
with a destructor body: +tex +snd -snd -tex caught:ctor failed
```

The two completed members are released in reverse order, the shader
never, and `~LoudSprite` does not run. That is right: a destructor body
assumes a complete object, and on a half-built one it would release
things that were never acquired.

#### Two Raw Resources Leak

Now suppose a class owns two raw resources and releases them in its own
destructor, as a C programmer would. The example program uses a fake
C-style GPU API, `gpu::create()` and `gpu::destroy(id)`, with
a count of live handles, and can make the n-th creation throw:

```cpp
class RawSprite {
public:
    RawSprite() : tex_(gpu::create()), shader_(gpu::create()) {}
    ~RawSprite() { gpu::destroy(shader_); gpu::destroy(tex_); }
private:
    int tex_;
    int shader_;
};
```

If the second `create` throws, `tex_` already holds a live handle. But
`tex_` is an `int`, whose "destructor" does nothing, and `~RawSprite`,
which would have released it, is not called by the rule above. The handle
leaks. The fix is not to write a `try`/`catch` in the constructor, but to
give each resource its own owner:

```cpp
class GpuHandle {
public:
    GpuHandle() : id_(gpu::create()) {}
    ~GpuHandle() { gpu::destroy(id_); }
    GpuHandle(const GpuHandle&) = delete;
    GpuHandle& operator=(const GpuHandle&) = delete;
private:
    int id_;
};

class SafeSprite { GpuHandle tex_; GpuHandle shader_; };
```

**Example 2.20** (Two raw handles leak, two RAII members do not).

```text
--- Example 2.20: Two raw handles leak, two RAII members do not
RawSprite, no failure        : live handles afterwards 0
RawSprite, 2nd create throws : live handles afterwards 1 (leaked)
SafeSprite, 2nd create throws: live handles afterwards 0
```

`SafeSprite` needs no destructor at all. When `shader_` fails, `tex_` is
a completed member, so the rule of Example 2.19 destroys it. This is the
sense in which RAII members make a class exception-safe *by
construction*: each resource is owned by an object that is either fully
constructed (and so will be destroyed) or not constructed (and so holds
nothing). There is no in-between state for a leak to hide in. The design
rule that follows is one resource per RAII object, never two.

#### Destructors Do Not Throw

Destructors run during stack unwinding. If one throws while another
exception is already propagating, the runtime cannot handle two at once
and calls `std::terminate` (C++20 [except.terminate]), ending the
program. So every destructor is implicitly `noexcept` unless it, or a
member's or base's destructor, is declared `noexcept(false)`
(C++20 [except.spec]), and an exception leaving a `noexcept` function
also calls `std::terminate`. A destructor must therefore never let an
exception escape. If releasing can fail, as closing a file with buffered
output can, the class offers an explicit `close()` that reports the
error, and the destructor calls it only as a fallback, swallowing any
failure.

**Example 2.21** (Destructors are noexcept). The trait
`std::is_nothrow_destructible_v` reports the exception specification:

```text
--- Example 2.21: Destructors are noexcept
nothrow destructible: TextureHandle yes, Player yes, Res yes, ThrowingDtor no
```

None of the course's classes says `noexcept`, yet all their destructors
are; only `ThrowingDtor`, declared `~ThrowingDtor() noexcept(false)`,
opts out. The standard library relies on this: if the destructor of a
`std::vector` element throws, the behaviour is undefined.

#### Exercises

**Exercise 2.15.** Fix `RawSprite` without changing its members' types,
using a `try` block in the constructor body. Then explain why the
`SafeSprite` version is preferable.

<details><summary>Answer</summary>

Initialize `tex_` in the list, then in the body:
`try { shader_ = gpu::create(); } catch (...) { gpu::destroy(tex_); throw; }`.
It works, but every new resource adds another nested `try`, and the
cleanup code duplicates the destructor's. `SafeSprite` gets the same
behaviour from the language rule with no code at all, and stays correct
when a third resource is added.

</details>

**Exercise 2.16.** In `SafeSprite`, what happens if the *first*
`gpu::create()` throws? How many live handles remain?

<details><summary>Answer</summary>

`tex_`'s constructor did not complete, so no member is destroyed and
nothing was acquired: 0 live handles, as the program checks. The
exception propagates to whoever tried to construct the `SafeSprite`.

</details>

## 2.4 RAII in the Engine

The rules of the last two sub chapters are general. This one applies
them to the questions an engine programmer faces: may a resource handle
be copied, how to wrap a C library, and how to free memory that a
second processor, the GPU, may still be reading.

### 2.4.1 Ownership and Copying

This section covers copying: when to forbid it, when to write it, and how
`std::unique_ptr` turns a C handle into an RAII type.

#### Why Copying a Handle Is a Double Free

A class gets a *copy constructor* and a *copy assignment operator* for
free: the implicitly defined versions copy each member in turn
(C++20 [class.copy.ctor], [class.copy.assign]). For `Player` that is
right. For `TextureHandle` it would be a disaster: a copy would hold the
same texture id, both destructors would free it, and the second free
would hit a texture that no longer exists or has been reused. This is
the C book's *double free* (the C book, §7.2.2) arriving silently through
a copy the compiler wrote. The course therefore deletes both operations:

```cpp
TextureHandle(const TextureHandle&) = delete;
TextureHandle& operator=(const TextureHandle&) = delete;
```

A *deleted function* (C++20 [dcl.fct.def.delete]) participates in overload
resolution like any other, but selecting it is a compile error. The
mistake moves from run time to compile time.

**Example 2.22** (Which types can be copied).

```text
--- Example 2.22: Which types can be copied
copy-constructible: TextureHandle no, Res no, Player yes, PlayerC yes
copy-assignable:    TextureHandle no, Player yes
```

Declaring the copy operations, even as deleted, suppresses the implicit
move operations, so `TextureHandle` can be neither copied nor moved. A
unique type that should change owners, such as a texture handed from a
loader to a renderer, needs move operations, which
[§6.2.1](06-move-semantics.md#621-the-rule-of-five-in-vertexbuffer) adds
with the `VertexBuffer` class.

#### The Rule of Zero and the Rule of Three

Two rules summarize when a class must declare its own special member
functions. The *rule of three*: a class that needs a user-written
destructor, copy constructor or copy assignment almost certainly needs all
three, because it owns something that member-wise copying gets wrong. The
*rule of zero*: a class whose members are all well-behaved owners
(`std::string`, `std::vector`, `std::unique_ptr`, RAII handles) should
declare none of them, and let the compiler generate correct ones.
`Player` follows the rule of zero. A class that owns a raw array follows
the rule of three:

```cpp
class PixelBuffer {
public:
    explicit PixelBuffer(std::size_t n) : n_(n), px_(new std::uint32_t[n]()) {}
    ~PixelBuffer() { delete[] px_; }
    PixelBuffer(const PixelBuffer& o) : n_(o.n_), px_(new std::uint32_t[o.n_])
    {
        std::copy(o.px_, o.px_ + n_, px_);
    }
    PixelBuffer& operator=(const PixelBuffer& o)
    {
        if (this != &o) {
            std::uint32_t* fresh = new std::uint32_t[o.n_];   // may throw: do it first
            std::copy(o.px_, o.px_ + o.n_, fresh);
            delete[] px_;
            px_ = fresh;
            n_ = o.n_;
        }
        return *this;
    }
    // ...
private:
    std::size_t n_;
    std::uint32_t* px_;
};
```

The assignment operator allocates the new array *before* releasing the
old one. If `new` throws, the object is untouched, which is the *strong
exception guarantee*: the operation either succeeds or has no effect.
Releasing first and then failing would leave `px_` dangling, and the
destructor would later free it a second time.

**Example 2.23** (Rule of three and rule of zero). Copies of a
`PixelBuffer` are modified independently, and so are copies of a
`Player`:

```text
--- Example 2.23: Rule of three and rule of zero
PixelBuffer: a[0] ff0000ff, b[0] 00ff00ff, c.size() 4, c[1] 5, a[1] 0
Player copy: p.hp() 100, q.hp() 60
```

Each copy has its own pixels, and AddressSanitizer confirms that every
array is freed exactly once. The `Player` result needed no code at all.
With the move operations of
[Chapter 6](06-move-semantics.md#62-the-special-member-functions) the rule of three becomes the
*rule of five*, and the advice remains to prefer zero: replace `px_` by a
`std::vector<std::uint32_t>` and remove all five declarations.

#### Standard RAII Wrappers

The standard library is a catalogue of RAII types: `std::string` and
`std::vector` own memory, `std::fstream` owns a file, `std::lock_guard`
owns a mutex lock, C++20's `std::jthread` owns a thread and joins it (the
older `std::thread` calls `std::terminate` if destroyed while joinable,
a trap [§14.1.1](14-concurrency.md#1411-threads-and-shared-memory)
returns to), and `std::unique_ptr` owns a heap object
(C++20 [unique.ptr]). `std::unique_ptr` takes an optional second template
argument, the *deleter*, which makes it an owner for anything released by
a function call. This is how C++ code wraps a C library's handles, such
as a `FILE*` closed by `fclose` (the C book, §10.1.3) or a texture
destroyed by an SDL or OpenGL call:

```cpp
struct CTextureDeleter {
    void operator()(CTexture* t) const { ctex_destroy(t); }
};
using CTexturePtr = std::unique_ptr<CTexture, CTextureDeleter>;

CTexturePtr hero(ctex_create(2));   // released by ctex_destroy at the closing brace
```

**Example 2.24** (unique_ptr with a custom deleter). Two wrapped C
textures in a scope, and the sizes of the wrappers:

```text
--- Example 2.24: unique_ptr with a custom deleter
inside scope: live C textures 2, hero id 2
after scope : live C textures 0
sizeof: CTexture* 8, unique_ptr<CTexture, CTextureDeleter> 8, unique_ptr<CTexture, void(*)(CTexture*)> 16
```

With an empty function-object deleter the `unique_ptr` is exactly the
size of a raw pointer: libstdc++ stores the deleter so that an empty
class occupies no bytes (the *empty base optimization*), and the call to
it can be inlined. A function-pointer deleter must be stored in every
object, doubling the size to 16 bytes, and the release becomes an
indirect call.
Prefer the function object. Either way the C handles now obey every
rule of this chapter, and are never copied, because `std::unique_ptr`
deletes its copy operations exactly as `TextureHandle` does.

#### Exercises

**Exercise 2.17.** Write the alias for a `std::unique_ptr` that owns a
`FILE*` and closes it with `fclose`, and use it to open a file for
reading.

<details><summary>Answer</summary>

`struct FileCloser { void operator()(std::FILE* f) const { std::fclose(f); } };`
`using FilePtr = std::unique_ptr<std::FILE, FileCloser>;`
`FilePtr f(std::fopen("level.txt", "r")); if (!f) { /* report the error */ }`.
A `unique_ptr` never calls its deleter on a null pointer, so a failed
`fopen` needs no special case.

</details>

**Exercise 2.18.** Find the bug: a class with members `int* data_;` and
`std::size_t n_;`, a constructor that allocates `data_ = new int[n_]`, a
destructor that calls `delete[] data_`, and no other special members.
The class is `Tilemap`. What happens on `Tilemap b = a;` when `a` and `b`
go out of scope?

<details><summary>Answer</summary>

The implicit copy constructor copies the pointer, so `a` and `b` own the
same array, and both destructors free it: a double free, undefined
behaviour that AddressSanitizer reports as "attempting double-free". Fix
it by the rule of three (deep copies or deleted copies) or, best, by a
`std::vector<int>` member and the rule of zero.

</details>

### 2.4.2 Deferred Destruction for the GPU

RAII as presented so far releases a resource the instant its owner dies.
This section shows why a renderer cannot do that, and how it keeps RAII's
guarantees while scheduling the release for later.

#### The GPU Runs Behind the CPU

The CPU and the GPU work in parallel. Each frame the CPU records and
submits a list of drawing commands; the GPU executes it later, while the
CPU records the next frame. Engines allow a fixed number of *frames in flight*, typically two
or three: before starting frame f, the CPU waits until the GPU has
finished frame f − N. The GPU reports completion through a *fence*, a
counter the GPU signals and the CPU can wait on (Vulkan's `VkFence` and
Direct3D 12's `ID3D12Fence` are the real versions).

This breaks the simple destructor. When gameplay destroys the
`TextureHandle` of an explosion that ended during frame 3, frames 2 and 3
have been submitted but may not have executed yet, and their commands
still sample that texture. Freeing the video memory now means the GPU
reads freed memory later: a use-after-free on another processor, which
shows up as garbage pixels or a device-lost error rather than a tidy
crash.

**Example 2.25** (Freeing immediately while the GPU lags). The example
program simulates a GPU two frames behind the CPU: frame k's commands are
executed when the CPU waits for fence k at the start of frame k + 2, the
latest moment the protocol allows. An explosion texture is drawn in frames
0 to 3 and its handle is destroyed at the end of frame 3. On execution,
the GPU counts every read of a texture that has already been freed:

```text
--- Example 2.25: Freeing immediately while the GPU lags
frames in flight 2, explosion drawn in frames 0-3, freed by gameplay in frame 3
immediate free: GPU read a freed texture 2 time(s)
```

Exactly the two frames still in flight at the moment of the free, frames
2 and 3, read the freed texture. Frames 0 and 1 had already completed.

#### A Deferred-Deletion Queue

The fix keeps the RAII decision and delays the execution. The handle's
destructor does not free the texture; it *retires* it, pushing its id
onto a *deferred-deletion queue* tagged with the current frame. The queue
is a ring of N buckets: an id retired during frame f goes into bucket
`f % N`. At the start of frame f + N the CPU has just waited for fence f,
so every command that could reference the id has completed, and the
bucket `(f + N) % N = f % N` can be freed before it is reused for the
new frame's retirements:

```cpp
void retire(int id, int frame) { buckets_[frame % N].push_back({ id, frame }); }

/* Called at the start of frame f, after the CPU waited for fence f - N. */
void collect(int frame)
{
    free_all(buckets_[frame % N]);
}
```

Think of a restaurant kitchen: a plate is not washed while a diner may
still be eating from it. Plates go onto a rack labelled with the sitting,
and a sitting's rack is washed once every table from that sitting has
left.

**Example 2.26** (The deferred-deletion queue). The same timeline, with
the destructor retiring instead of freeing:

```text
--- Example 2.26: The deferred-deletion queue
deferred free : retired in frame 3, freed at the start of frame 5, GPU hazards 0
```

The texture is freed at frame 3 + N = 5, right after the GPU finished
frame 3, its last use. The cost is memory: retired textures stay
resident for N extra frames, about 33 ms at 60 frames per second and
N = 2. The queue itself costs a vector push per release and a sweep of
one bucket per frame. The entity system defers destruction for a related
reason, a loop still walking the data
([§8.1.3](08-ecs.md#813-deferred-destruction)).

#### Who Owns What

RAII still governs every piece. The texture handle owns the *decision*
to release; its destructor retires the id exactly once, on every path.
The deleter owns the retired ids and is itself RAII, owned by the
renderer: its destructor waits for the GPU to become idle and frees
everything left. And the destruction order of
[§2.3.1](02-classes-raii.md#231-members-in-declaration-order) now
carries the design:

```cpp
struct Renderer {
    FakeGpu gpu;
    DeferredDeleter<kFramesInFlight> deleter{ gpu };   // refers to gpu: declared after it
    int frame = 0;
    std::vector<std::unique_ptr<GpuTexture>> textures;  // retire into deleter: declared after it
};
```

Destruction runs in reverse declaration order: the textures retire into
a deleter that still exists, the deleter drains while the GPU object it
waits on still exists, and the GPU goes last. Swapping the declarations
of `deleter` and `textures` would make the textures retire into a
destroyed deleter, undefined behaviour, with no other line changed.

**Example 2.27** (Shutdown drains the queue). A renderer with two
textures records three frames and is then destroyed. The log shows the
live count before shutdown, the destruction sequence, and what the
deleter saw when it drained:

```text
--- Example 2.27: Shutdown drains the queue
log: +tex0 +tex1 live2,gpu@0 ~Renderer retire retire drain
at the drain: GPU completed through frame 2, freed 2, live 0, hazards 0
```

Before shutdown both textures are live and the GPU has completed only
frame 0, two frames behind. The renderer's destructor body runs first,
then the textures retire (their two log entries carry no id, because the
standard does not specify the order in which `std::vector` destroys its
elements), and finally the deleter waits for the GPU to complete
frame 2, the last one submitted, and frees both textures. Nothing is
leaked and nothing is freed early: RAII still owns the decision, and the
release is scheduled rather than immediate.

#### Exercises

**Exercise 2.19.** With N = 3 frames in flight, in which frame is a
texture retired during frame 3 freed, and how many hazards would an
immediate free cause if the texture is drawn in frames 0 to 3?

<details><summary>Answer</summary>

It is freed at the start of frame 3 + 3 = 6, after the wait for fence 3.
An immediate free at the end of frame 3 is read by frames 1, 2 and 3,
which are still in flight: 3 hazards. The program checks both numbers
with the same simulation.

</details>

**Exercise 2.20.** Sketch a `DeferredDeleter` for real GPU handles that
frees them N frames later. Which RAII type owns what?

<details><summary>Answer</summary>

The handle's destructor moves the raw id into ring slot `frame % N`; the
deleter, RAII and owned by the renderer, frees slot `k % N` when fence
`k` completes, and its destructor does a full GPU wait and drains every
slot. The handle owns the decision, the deleter owns the ids in transit,
and the renderer declares device, deleter, handles in that order, so
they are destroyed handles first, device last.

</details>

**Exercise 2.21.** Why must the deleter's destructor wait for the GPU
before freeing, rather than freeing every bucket at once?

<details><summary>Answer</summary>

At shutdown, up to N submitted frames may still be executing and may
reference ids in any bucket, including those retired during the last
frame. Freeing without the wait recreates the hazard of Example 2.25 for
those frames. The full wait makes every outstanding command complete, so
every remaining id is then safe to free.

</details>

## Further reading

- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- B. Stroustrup, *The Design and Evolution of C++*, Addison-Wesley, 1994.
- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- S. Meyers, *Effective C++*, 3rd ed., Addison-Wesley, 2005.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- H. Sutter, *Exceptional C++*, Addison-Wesley, 2000.
- D. Abrahams, *Exception-Safety in Generic Components*, Lecture Notes in
  Computer Science 1766, Springer, 2000.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
