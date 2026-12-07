# Chapter 6 — Move Semantics and Smart Pointers

A game engine is full of objects that own something large: a vertex
buffer, an audio clip, a decoded texture, a level's entity list. In C such
objects travel as pointers, and the C book, §7.2, solved the resulting
*ownership* problem by discipline: every `malloc` has exactly one matching
`free`, and the programmer tracks which pointer is the owner. C++ keeps
the objects as values, so a vertex buffer can be returned from a function
or stored in a `std::vector` like an `int`. That raises a new question.
If a value is copied whenever it is passed around, a 4 MB buffer is duplicated on every hand-off. *Move
semantics* answers it: when the source is about to be thrown away anyway,
the destination takes over the source's internals instead of duplicating
them, and the cost drops from proportional to the size of the data to a
few pointer stores.

The second half of the answer is the *smart pointer*. Once ownership can
be transferred cheaply and safely, it can be written into the type system.
`std::unique_ptr<T>` is a pointer that owns its object exclusively and
deletes it in its destructor; `std::shared_ptr<T>` shares ownership among
several owners with a reference count; `std::weak_ptr<T>` watches a shared
object without keeping it alive. With these three, `delete` disappears
from engine code: every heap object has an owner whose destructor frees it,
which is the RAII idea of [Chapter 2](02-classes-raii.md) applied to ownership itself.

After this chapter you can classify any expression as an lvalue, xvalue or
prvalue (C++20 [basic.lval]) and predict whether initializing an object
from it copies, moves or does neither; write and audit the five special
member functions of a resource-owning class, the course's `VertexBuffer`;
explain why the compiler sometimes silently copies when you asked for a
move; say what a moved-from object may and may not be used for; and choose
between `unique_ptr`, `shared_ptr`, `weak_ptr` and plain references when
designing an engine subsystem. [Chapter 7](07-memory-performance.md) builds on it with allocators and
object pools, and every later chapter keeps engine objects in containers
that rely on cheap, non-throwing moves.

All examples come from the program `book/examples/ch06.cpp`, which includes
the course's `main.cpp` and checks every number quoted here. It is built as
C++20 with AddressSanitizer and UndefinedBehaviorSanitizer, so no example
executes undefined behaviour. The platform is x86-64 Linux, GCC 13.3 with
libstdc++, and the Itanium C++ ABI. Where a result depends on the library
rather than on the standard, the text says so.

## 6.1 Copies, Moves and Value Categories

This sub chapter measures what a copy costs, defines the value categories
that decide whether a move happens, and states what a move leaves behind.

### 6.1.1 The Cost of a Copy

The section compares a deep copy with a transfer of ownership.

#### Deep Copies of Owning Objects

The course's `VertexBuffer` is a class that owns a heap array of floats,
a stand-in for vertex data on its way to the GPU. Its two data members are
a count and a pointer:

```cpp
class VertexBuffer {
public:
    explicit VertexBuffer(std::size_t count)
        : count_(count), data_(new float[count]())
    { std::cout << "  ctor: allocated " << count_ << " floats\n"; }
    ...
private:
    std::size_t count_;
    float* data_;
};
```

The object itself is only 16 bytes, but it *owns* 4,000 more bytes on the
heap. Copying it has two possible meanings. A *shallow copy* duplicates the
16 bytes, so both objects point at the same array; this is what the C
assignment `struct vb b = a;` does, and in C++ it leads to a double free
when both destructors run. A *deep copy* allocates a new array and
duplicates the contents, so the two objects are independent. The course's
copy constructor makes a deep copy:

```cpp
VertexBuffer(const VertexBuffer& other)
    : count_(other.count_), data_(new float[other.count_])
{
    std::copy(other.data_, other.data_ + count_, data_);
    std::cout << "  copy ctor: DUPLICATED " << count_ << " floats\n";
}
```

**Example 6.1** (Copying a VertexBuffer duplicates it). Two buffers exist
after `VertexBuffer copy = original;`, each with its own allocation, and
both destructors free their own array at the closing brace.

```text
--- Example 6.1: Copying a VertexBuffer duplicates it
  ctor: allocated 1000 floats
  copy ctor: DUPLICATED 1000 floats
  sizes: original 1000, copy 1000
  dtor: freed 1000 floats
  dtor: freed 1000 floats
```

The copy cost one allocation and 4,000 bytes of memory traffic, growing
linearly with the buffer. That is the right price when the program really
needs two buffers, and pure waste when the original is about to disappear,
which is the common case: a buffer built in a loader and returned to its
caller, or a temporary pushed into a container.

#### Transferring the Representation

If the source is going away, the destination can simply take its pointer.
The source's pointer is then set to null so that its destructor frees
nothing. The heap array never moves; only the *ownership* of it changes
hands. An analogy is selling a house: the deed changes name, but nobody
carries the house down the street. A copy, by contrast, builds a second
house brick by brick.

`std::vector<float>` is the standard library's owning array. Its object
holds three pointers, conventionally called begin, end and end of storage.
Moving it copies those three pointers into the new object and sets the
source's three to null. The cost is a handful of instructions whatever the
size, which is why the standard requires the container move constructor to
run in constant time (C++20 [container.requirements.general]).

**Example 6.2** (Moving a vector transfers three pointers). The program
gives the vector an allocator that counts its calls, fills it with one
million floats, copies it and then moves it.

```text
--- Example 6.2: Moving a vector transfers three pointers
construct 1000000 floats: 1 allocation
copy: 1 allocation of 4000000 bytes, same data pointer: no
move: 0 allocations, same data pointer: yes
source after move (libstdc++): size 0, capacity 0
sizeof(std::vector<float>) = 24 bytes = 3 pointers
```

The copy allocated exactly the four megabytes it needed; the move allocated
nothing, and the destination's `data()` is the very address the source had.
On the book's platform one run of `THEORY.md`'s benchmark copied a 64 MB
vector in 34 ms (including the page faults of touching fresh memory) and
moved it in about 0.04 µs. Timings vary between machines; the allocation
counts and the preserved pointer do not. libstdc++ left the source empty;
whether you may rely on that is the subject of
[§6.1.3](#613-moved-from-objects).

#### Exercises

**Exercise 6.1.** `sizeof(VertexBuffer)` is 16 on our platform. How many
bytes does copying `VertexBuffer(1000)` duplicate on the heap, and how
many bytes does a move write into the destination object?

<details><summary>Answer</summary>

The copy duplicates `1000 × sizeof(float) = 4000` bytes of heap data. The
move writes the destination's two members, 16 bytes, and zeroes the
source's. The program checks
`sizeof(VertexBuffer) == 16` and `sizeof(std::vector<int>) == 24`.

</details>

**Exercise 6.2.** Why is moving a `std::array<float, 1000>` no cheaper
than copying it?

<details><summary>Answer</summary>

`std::array` stores its elements inside the object, so
`sizeof(std::array<float, 1000>)` is 4000 and there is no pointer to
steal. Moving it moves each element, and moving a `float` is copying it.
Move semantics helps only for types whose data lives *outside* the object,
reached through a pointer.

</details>

### 6.1.2 Value Categories

Whether an initialization copies or moves is decided by the *value
category* of the initializing expression, through overload resolution.

#### lvalues, xvalues and prvalues

Every C++ expression has a type and a value category (C++20 [basic.lval]).
There are three categories, defined by two properties: whether the
expression has *identity* (it denotes a particular object, whose address
you could in principle take) and whether its resources may be *reused*
(moved from).

| Category | Identity | May be moved from | Typical forms |
|---|---|---|---|
| lvalue | yes | no, not implicitly | a variable name, `*p`, `v[i]`, `++x`, a string literal |
| xvalue | yes | yes | `std::move(x)`, `static_cast<T&&>(x)`, a member of an rvalue |
| prvalue | no | (not an object yet) | `42`, `x + 1`, `x++`, a call returning by value |

A prvalue is a "pure rvalue"; an xvalue is an "eXpiring value", an object
that still exists but is about to die. The grouped names are *glvalue*
(lvalue or xvalue) and *rvalue* (xvalue or prvalue). A useful picture is a
moving company. An lvalue is a house that someone still lives
in: you may visit and copy its furniture, but not empty it. An xvalue is a
house with a "sold, vacate by Friday" sign: still there, but its contents
are fair game. A prvalue is a house that has only been drawn as a plan; it
is built directly on its final plot.

Since C++17, a prvalue is not an object at all but a recipe for
initializing one. The object it initializes is called its *result object*
(C++20 [basic.lval]). When a prvalue must be treated as an object, for example
when you call a member function on it, the *temporary materialization
conversion* (C++20 [conv.rval]) creates a temporary, and that temporary is
an xvalue.

**Example 6.3** (Classifying expressions). `decltype((e))`, with double
parentheses, yields `T&` for an lvalue, `T&&` for an xvalue and plain `T`
for a prvalue (C++20 [dcl.type.decltype]). The program turns that into a
string with a three-way `if constexpr`:

```cpp
template <class T>
constexpr const char* category()
{
    if constexpr (std::is_lvalue_reference_v<T>) return "lvalue";
    else if constexpr (std::is_rvalue_reference_v<T>) return "xvalue";
    else return "prvalue";
}
#define CATEGORY(...) category<decltype((__VA_ARGS__))>()
```

```text
--- Example 6.3: Classifying expressions
x                        lvalue
++x                      lvalue
x++                      prvalue
x + 1                    prvalue
42                       prvalue
"orc"                    lvalue
v[0]                     lvalue
std::move(x)             xvalue
static_cast<int&&>(x)    xvalue
std::string("orc")       prvalue
make_vec()               prvalue
make_vec().x             xvalue
std::move(s).size()      prvalue
```

`++x` is an lvalue because C++ makes it return
`x` itself (in C it is not an lvalue), while `x++` returns a copy of the
old value and is a prvalue. A string literal is an
lvalue, because it is an array object with static storage. `make_vec().x`
is an xvalue: the prvalue `make_vec()` is materialized into a temporary,
and a member of an expiring object is itself expiring. The last row shows
that calling a function on an xvalue does not make the *result* an xvalue:
`size()` returns `std::size_t` by value. The operands of `decltype` are
never evaluated, so after all thirteen rows `x` is still 5.

#### std::move Is Only a Cast

The name `std::move` is the most misleading in the language. It moves
nothing. It is specified (C++20 [forward]) as a cast to an rvalue
reference, and its whole implementation fits in one line:

```cpp
template <class T>
constexpr std::remove_reference_t<T>&& my_move(T&& t) noexcept
{
    return static_cast<std::remove_reference_t<T>&&>(t);
}
```

The result of a function call whose return type is an rvalue reference is
an xvalue, so `std::move(x)` turns the lvalue `x` into an xvalue that names
the same object. That is all. Whether anything is moved depends on what is
done with the xvalue next. A better name would have been `std::movable`
or `std::rvalue`: it is a signature on the "you may empty this house" form,
not the removal van.

**Example 6.4** (std::move moves nothing). Binding a reference to
`std::move(v)` leaves `v` untouched; only initializing a new vector from it
runs the move constructor.

```text
--- Example 6.4: std::move moves nothing
after auto&& r = std::move(v): v.size() = 3, &r == &v: yes
after w = my_move(v): w.size() = 3, v.size() = 0 (libstdc++)
```

Both `std::move(v)` and `my_move(v)` have type `std::vector<int>&&`, which
the program checks with `static_assert`. Because a bare `std::move(v);`
does nothing, libstdc++ marks `std::move` `[[nodiscard]]`.

#### Overload Resolution Selects the Move

A movable class has a copy constructor taking `const T&` and a move
constructor taking `T&&`. Which one runs is
ordinary overload resolution
([§1.3.2](01-from-c-to-cpp.md#132-overload-resolution-is-a-ranking)). An lvalue can
bind only to the `const T&` parameter; an rvalue (xvalue or prvalue) can
bind to both, and the ranking rule C++20 [over.ics.rank] (3.2.3) prefers
binding an rvalue reference to an rvalue over binding an lvalue reference.
So "move" means precisely this: *the overload taking `T&&` was selected*.
If there is no such overload, an rvalue binds to `const T&` and the copy
constructor runs, without any diagnostic.

**Example 6.5** (Overload resolution picks the move). Two overloads of
`take` print which one was chosen.

```cpp
const char* take(const std::string&) { return "take(const std::string&)"; }
const char* take(std::string&&)      { return "take(std::string&&)"; }
const char* forward_named(std::string&& r) { return take(r); }
```

```text
--- Example 6.5: Overload resolution picks the move
take(s)                 -> take(const std::string&)
take(std::move(s))      -> take(std::string&&)
take(std::string("x")) -> take(std::string&&)
take("x")               -> take(std::string&&)
take(cs)                -> take(const std::string&)
take(std::move(cs))     -> take(const std::string&)
named rvalue reference  -> take(const std::string&)
```

The fourth row is a conversion: `"x"` is not a `std::string`, so a
temporary string is created, and a temporary is an rvalue. In the fifth and
sixth rows `cs` is a `const std::string`, and `std::move(cs)` has type `const std::string&&`, which cannot bind to
`std::string&&` because that would drop the `const` (C++20 [dcl.init.ref]),
so the copy overload wins. The last row is the rule most often forgotten:
inside `forward_named`, the parameter `r` has type `std::string&&`, but the
*expression* `r` is a name, and a name of a variable is an lvalue (C++20
[expr.prim.id.unqual]) whatever its declared type. "If it has a name, it is
an lvalue." To pass `r` on as an rvalue, write `take(std::move(r))`.
Binding references moves nothing, so `s` and `cs` keep their values.

(In a template, `T&&` with `T` deduced is a *forwarding reference*, C++20
[temp.deduct.call], which binds to anything; `my_move` uses one.)

#### Exercises

**Exercise 6.3.** Classify `*p`, `p + 1`, `a[0] = 4`, `std::move(a)[0]`
and `std::string("a") + "b"`, where `int a[3]` and `int* p = a`.

<details><summary>Answer</summary>

`*p` is an lvalue (indirection always yields one). `p + 1` is a prvalue
pointer. `a[0] = 4` is an lvalue: built-in assignment returns its left
operand. `std::move(a)[0]` is an xvalue, an element of an expiring array.
`std::string("a") + "b"` is a prvalue, because `operator+` returns by
value. The program checks all five with `CATEGORY`.

</details>

**Exercise 6.4.** Find the bug:
`void store(std::vector<std::string>& v, std::string&& s) { v.push_back(s); }`

<details><summary>Answer</summary>

`s` is a named rvalue reference, hence an lvalue, so `push_back(const
std::string&)` is chosen and the string is copied although the caller
handed it over to be moved. Write `v.push_back(std::move(s));`.

</details>

**Exercise 6.5.** With the overloads of Example 6.5 and
`std::string s = "orc";`, which overload does `take(s + "!")` call?

<details><summary>Answer</summary>

`take(std::string&&)`: `s + "!"` returns a new string by value, a prvalue,
and a prvalue prefers the rvalue reference. The program checks it.

</details>

### 6.1.3 Moved-From Objects

After a move, the source still exists, and its destructor will run. This
section states exactly what else may be done with it.

#### Valid but Unspecified

For the standard library the rule is C++20 [lib.types.movedfrom]: unless a
function says otherwise, an object of a library type that has been moved
from is "placed in a valid but unspecified state". The definition of that
phrase (C++20 [defns.valid]) is: the object's invariants hold, and every
operation on it behaves as specified for its type, but its value is not
specified. Three consequences follow.

1. Using a moved-from object is **not undefined behaviour**. It is a
   perfectly good object of its type. Destroying it, assigning a new value
   to it, and calling functions with no preconditions on it (`size()`,
   `empty()`, `clear()`) are all well defined.
2. Its **value is unknown** in portable code. A moved-from `std::string`
   may be empty or may hold anything; you may print it, but you cannot
   predict what will be printed.
3. Calling a function **with a precondition** is only correct if the
   precondition happens to hold, and you cannot know that. `v.front()`
   requires `!v.empty()`; on a moved-from vector that turns out to be
   empty, `front()` is undefined behaviour, but the UB comes from violating
   `front()`'s precondition, not from the move.

Some library types do specify the moved-from state. `std::unique_ptr`'s
move constructor guarantees that the source is null afterwards (C++20
[unique.ptr.single.ctor]); `std::shared_ptr`'s guarantees that the source
is empty (C++20 [util.smartptr.shared.const]). The containers and
`std::string` make no such promise (for `basic_string`'s move constructor
C++20 [string.cons] says explicitly that the source is left valid but
unspecified).

**Example 6.6** (Moved-from library objects). The program moves from five
objects, prints what libstdc++ leaves behind, and reuses three of them.

```text
--- Example 6.6: Moved-from library objects
unique_ptr  : get() == nullptr        yes  (specified)
shared_ptr  : empty, use_count() = 0  yes  (specified)
vector      : size() = 0                       (unspecified; libstdc++)
short string: size() = 0                       (unspecified; libstdc++)
long string : size() = 0                       (unspecified; libstdc++)
after reuse : v.size() = 2, shortstr = goblin, longstr.empty() = yes
```

On libstdc++ every source ended up empty. For the vector and the long
string that is natural, since the heap buffer went to the destination. The
short string is more interesting: libstdc++ stores strings of up to 15
characters inside the object (the *small-string optimization*), so moving
`"orc"` has to copy the three characters, and the library then chooses to
clear the source. Another implementation could legally leave `"orc"` in it.
Code that prints or tests the moved-from value is therefore not portable,
though not undefined. The robust habit: after moving from an object, let it
die or give it a new value before reading it.

#### Moving Elements Out of a Container

Moving the *elements* of a container is different from moving the
container. The container keeps its size; each element is moved from.

**Example 6.7** (Moving elements out of a vector). Three strings are moved
from `names` into `roster`, then `names` is cleared and reused.

```cpp
for (std::string& n : names) roster.push_back(std::move(n));
names.clear();
names.push_back("bat");
```

```text
--- Example 6.7: Moving elements out of a vector
roster.size() = 3, names.size() = 3 (each element moved from)
after clear and push_back: names.size() = 1, names[0] = bat
```

`names` still holds three strings after the loop; their values are
unspecified. `clear()` has no precondition, so it puts the vector back
into a known state. The mini game of [Chapter 15](15-mini-game.md) uses the whole-container form,
`asteroids = std::move(survivors);`, at the end of each frame: the vector
of survivors built during collision handling replaces the old list without
copying a single asteroid, and `survivors`, a local about to be destroyed,
is never read again.

#### A Class Chooses Its Own Moved-From State

For your own types, the moved-from state is whatever your move operations
leave. The guarantee "valid but unspecified" is a contract the standard
library makes about *its* types; your class can promise less (as long as
destruction and assignment still work) or, better, more. `VertexBuffer`
promises the most useful thing, an empty buffer: its move constructor sets
`other.data_ = nullptr` and `other.count_ = 0`, so a moved-from buffer has
`size() == 0`, fully specified by the class.

**Example 6.8** (VertexBuffer specifies its moved-from state). The program
moves a buffer, then copies the moved-from source.

```text
--- Example 6.8: VertexBuffer specifies its moved-from state
  ctor: allocated 1000 floats
  move ctor: STOLE the buffer (no allocation)
  original.size() = 0, moved.size() = 1000
  copy ctor: DUPLICATED 0 floats
  copy of the moved-from buffer: size 0
  dtor: freed 0 floats
  dtor: freed 1000 floats
```

Copying an empty buffer is legal, but the output reveals a subtlety. The
destructor logs only when `data_` is not null, and `new float[0]` returns a
non-null pointer (C++20 [basic.stc.dynamic.allocation]), so the copy logs "freed 0 floats"
while the moved-from original stays silent. The course comment calls the
original "empty (valid but unspecified)"; for `VertexBuffer` it is better
than that, because the class specifies the state exactly. Write the
moved-from state down as part of the class invariant, and make every member
function either work in it or state a precondition that excludes it.

#### Exercises

**Exercise 6.6.** After `std::vector<int> w = std::move(v);`, which of
`v.size()`, `v.clear()`, `v = {1, 2}`, `v.front()` and `v.pop_back()` may
portable code call?

<details><summary>Answer</summary>

`size()`, `clear()` and assignment have no preconditions and are always
fine. `front()` and `pop_back()` require a non-empty vector; portable code
cannot know whether that holds, and on libstdc++ it does not, so both would
be undefined behaviour. Call `clear()` or assign first.

</details>

**Exercise 6.7.** Find the bug:

```cpp
for (auto& e : enemies) graveyard.push_back(std::move(e));   // unique_ptr<Enemy>
for (auto& e : enemies) e->update(dt);
```

<details><summary>Answer</summary>

Here the moved-from state is *specified*: every `unique_ptr` in `enemies`
is null after the first loop. The second loop dereferences null pointers,
which is undefined behaviour. Clear `enemies` after moving its elements, or
erase the moved entries.

</details>

## 6.2 The Special Member Functions

A class has five *special member functions* concerned with copying,
moving and destruction: the destructor, the copy constructor, the copy
assignment operator, the move constructor and the move assignment operator
(C++20 [class.copy.ctor], [class.copy.assign], [class.dtor]). This sub
chapter reads the course's five, says when the compiler writes them, and
shows why `noexcept` changes how `std::vector` behaves.

### 6.2.1 The Rule of Five in VertexBuffer

The *rule of five* extends the rule of three of
[§2.4.1](02-classes-raii.md#241-ownership-and-copying): a class that needs
a user-written destructor, copy constructor or copy assignment owns a raw
resource and almost always needs all five members.

#### The Five Members

`VertexBuffer` owns a `new[]` array, so the course writes all five. The
move constructor copies the two members and then disarms the source:

```cpp
VertexBuffer(VertexBuffer&& other) noexcept
    : count_(other.count_), data_(other.data_)
{
    other.data_ = nullptr;
    other.count_ = 0;
    std::cout << "  move ctor: STOLE the buffer (no allocation)\n";
}
```

Disarming is not optional. If the source kept its pointer, both destructors
would `delete[]` the same array, the double free of the C book, §7.2. The
destructor handles a disarmed object for free, because `delete[]` of a null
pointer does nothing (C++20 [expr.delete]).

| Member | Signature | Cost | Job |
|---|---|---|---|
| destructor | `~VertexBuffer()` | O(1) | `delete[] data_` |
| copy constructor | `VertexBuffer(const VertexBuffer&)` | O(n) | allocate and duplicate |
| copy assignment | `operator=(const VertexBuffer&)` | O(n) | allocate, duplicate, then release the old array |
| move constructor | `VertexBuffer(VertexBuffer&&) noexcept` | O(1) | steal the pointer, null the source |
| move assignment | `operator=(VertexBuffer&&) noexcept` | O(1) | release own array, steal, null the source |

**Example 6.9** (The five members at work). The first lines of
`demo_move_and_smart_pointers`, run in a scope of their own:

```cpp
VertexBuffer original(1000);
VertexBuffer copy = original;               /* copy ctor: expensive  */
VertexBuffer moved = std::move(original);   /* move ctor: pointer steal */
```

```text
--- Example 6.9: The five members at work
  ctor: allocated 1000 floats
  copy ctor: DUPLICATED 1000 floats
  move ctor: STOLE the buffer (no allocation)
  -- leaving scope --
  dtor: freed 1000 floats
  dtor: freed 1000 floats
```

Three objects are destroyed at the closing brace, in reverse order of
construction, but only two arrays exist, so only two destructors log. In C
the same program would call `vb_init`, `vb_copy` and `vb_free` by hand,
and a forgotten or doubled `vb_free` would be invisible to the compiler.

#### Copy Assignment and Exception Safety

Assignment differs from construction because the target already owns
something. The course writes copy assignment in the order "acquire, then
release":

```cpp
VertexBuffer& operator=(const VertexBuffer& other)
{
    if (this != &other) {
        float* fresh = new float[other.count_];
        std::copy(other.data_, other.data_ + other.count_, fresh);
        delete[] data_;
        data_ = fresh;
        count_ = other.count_;
    }
    return *this;
}
```

The order matters for two reasons. First, *self-assignment*: if the code
deleted `data_` first, `a = a` would copy from freed memory; in this order
it is correct even without the `this != &other` guard. Second,
*exceptions*: `new` can throw `std::bad_alloc`. Because the allocation
happens before anything is changed, a failed allocation leaves the target
untouched. This is the *strong exception guarantee*: the operation either
succeeds or has no effect (Abrahams, 2000). Course documentation calls the
technique "copy-then-swap-style"; strictly it is not the *copy-and-swap
idiom*, which writes `VertexBuffer tmp(other); swap(tmp);` and gets the
same guarantee by reusing the copy constructor (Exercise 6.8).

**Example 6.10** (Copy assignment, including self-assignment). `a = b`
duplicates eight floats; `a = alias`, where `alias` refers to `a`, does
nothing.

```text
--- Example 6.10: Copy assignment, including self-assignment
  ctor: allocated 4 floats
  ctor: allocated 8 floats
  copy assign: DUPLICATED 8 floats
  a.size() = 8, b.size() = 8
  dtor: freed 8 floats
  dtor: freed 8 floats
```

Notice that `a`'s original four floats were released inside the assignment
without a log line: the course logs the copy, not the release. The program
writes the self-assignment through a reference, which is how it happens in
real code (`buffers[i] = buffers[j]` with `i == j`); a literal `a = a` is
rare, and Clang warns about it.

#### Move Assignment

Move assignment releases the target's array, steals the source's pointer,
and disarms the source:

```cpp
VertexBuffer& operator=(VertexBuffer&& other) noexcept
{
    if (this != &other) {
        delete[] data_;
        data_ = other.data_;
        count_ = other.count_;
        other.data_ = nullptr;
        other.count_ = 0;
    }
    return *this;
}
```

Here the self-check is essential. Without it, `a = std::move(a)` would
delete `a`'s array and then store the dangling pointer back into `a`. The
standard library handles this case differently: a library function may
assume that an rvalue reference parameter is the only reference to its
argument (C++20 [res.on.arguments]), so self-move-assignment of a library
type need not be meaningful; it must only leave the object valid.

**Example 6.11** (Move assignment). `a = std::move(b)` makes `a` the owner
of eight floats and leaves `b` empty; a self-move through `alias` is
skipped by the guard.

```text
--- Example 6.11: Move assignment
  ctor: allocated 4 floats
  ctor: allocated 8 floats
  move assign: STOLE the buffer
  a.size() = 8, b.size() = 0
  dtor: freed 8 floats
```

Only one array remains, so only one destructor logs at the end.

#### Exercises

**Exercise 6.8.** Rewrite `VertexBuffer`'s copy assignment with the
copy-and-swap idiom. Which guarantee does it give, and what does it cost
for self-assignment?

<details><summary>Answer</summary>

Add a `noexcept` member `swap` that exchanges `count_` and `data_`, then
write `VertexBuffer& operator=(const VertexBuffer& other) { VertexBuffer
tmp(other); swap(tmp); return *this; }`. If the copy throws, `*this` was
never touched: strong guarantee, and no self-assignment check is needed.
The cost is that self-assignment makes a full copy instead of returning
immediately, which is harmless because it is rare.

</details>

**Exercise 6.9.** Predict the log of `VertexBuffer a(2); a =
VertexBuffer(3);` up to and including the end of `a`'s scope.

<details><summary>Answer</summary>

Four lines: `ctor: allocated 2 floats`, `ctor: allocated 3 floats`,
`move assign: STOLE the buffer`, and at the end of the scope
`dtor: freed 3 floats`. The temporary is a prvalue, materialized and bound
to the move assignment's `VertexBuffer&&`. Its destructor runs at the end of the full
expression and is silent, because it was disarmed. `a`'s destructor frees
the three floats. The program captures and checks this log.

</details>

### 6.2.2 What the Compiler Declares for You

Most classes should write none of the five. This section gives the rules
by which the compiler declares them, and shows where they silently copy.

#### The Implicit Declaration Rules

If you declare none of the five, the compiler declares all of them, and
each one does the obvious memberwise thing: the implicit move constructor
move-constructs each base and member in declaration order, the implicit
copy constructor copies each one, and so on. Declaring some of them
suppresses others (C++20 [class.copy.ctor] paragraph 8, [class.copy.assign]
paragraph 4):

| You declare | Implicit copy operations | Implicit move operations |
|---|---|---|
| nothing | declared | declared |
| destructor | declared (deprecated) | **not declared** |
| copy constructor or copy assignment | the other one declared (deprecated) | **not declared** |
| move constructor or move assignment | **deleted** | the other one not declared |

"Not declared" for the move operations is the dangerous entry. When there is
no move constructor, an rvalue still binds to `const T&`, so moving the
object silently copies it. The deprecation (C++20 [depr.impldec]) means the
committee wants these implicit copies to go away one day. GCC's `-Wextra`
warns when a deprecated implicit copy operation is used next to a
user-provided one (`-Wdeprecated-copy`), but not in the destructor case,
which needs the separate `-Wdeprecated-copy-dtor`. And when the user
declares the copy constructor itself, as `WithCopy` below does, nothing
warns at all: the copy runs in place of a move by design.

**Example 6.12** (A destructor silently disables moves). Three structs hold
a `Tracer` member that counts how it is copied and moved. `Plain` declares
nothing, `WithDtor` declares an empty destructor (a typical leftover from
debugging), and `WithCopy` declares a copy constructor. Each is moved once.

```text
--- Example 6.12: A destructor silently disables moves
Plain    { Tracer t; }                     copies 0  moves 1  is_move_constructible true
WithDtor { Tracer t; ~WithDtor(); }        copies 1  moves 0  is_move_constructible true
WithCopy { Tracer t; WithCopy(const&); }   copies 1  moves 0  is_move_constructible true
```

Only `Plain` moves; the `PixelBuffer` of
[§2.4.1](02-classes-raii.md#241-ownership-and-copying), which follows the rule of
three, likewise copies whenever it is "moved". `std::is_move_constructible`
reports `true` for all three, because it asks only whether a `T` can be *constructed from an
rvalue* `T`, and a copy constructor can do that. The fix for `WithDtor` is
to delete the pointless destructor, or to default the move operations
explicitly (`WithDtor(WithDtor&&) = default;` and its companions).

#### The Rule of Zero

The *rule of zero* is the positive version of the table: a class whose
members already manage themselves should declare none of the five. All the
resource management happens in a small number of dedicated owning types
(`std::vector`, `std::string`, `std::unique_ptr`, or a class like
`VertexBuffer`), and every other class is composed from them. Copying,
moving and destruction then follow from the members, and they are correct
because the members are.

**Example 6.13** (The rule of zero). `Mesh` writes no special members:

```cpp
struct Mesh {
    std::string name;
    std::vector<float, CountingAlloc<float>> vertices;
};
```

```text
--- Example 6.13: The rule of zero
copy: 1 allocation (12000 bytes); move: 0 allocations
Mesh nothrow-movable: yes, copyable: yes, special members written: 0
```

Copying a mesh of 3000 vertices allocates 12,000 bytes (the name "hero"
fits in the string's internal buffer); moving it allocates nothing, and
the implicit move constructor is `noexcept` because the members' are. If
`VertexBuffer` held a `std::vector<float>` instead of a raw `float*`, it
could drop all five members it writes, at the price of its log lines; the
course writes them out to show what the library does for you.

#### Deleted Copies Mean No Moves

A function can be *deleted* with `= delete` (C++20 [dcl.fct.def.delete]):
it takes part in overload resolution, and selecting it is a compile-time
error. A special member can be *defaulted* with `= default` (C++20
[dcl.fct.def.default]), which asks for the implicit definition explicitly.
The course's `TextureHandle`
([§2.4.1](02-classes-raii.md#241-ownership-and-copying)) deletes its copy operations,
because two handles freeing the same GPU texture would be a double free:

```cpp
TextureHandle(const TextureHandle&) = delete;
TextureHandle& operator=(const TextureHandle&) = delete;
```

A deleted function is still *declared*, so by the table above the move
operations are not declared either.

**Example 6.14** (TextureHandle can be neither copied nor moved).

```text
--- Example 6.14: TextureHandle can be neither copied nor moved
TextureHandle: copy-constructible no, move-constructible no
unique_ptr<TextureHandle>: copy-constructible no, move-constructible yes
```

An rvalue `TextureHandle` would bind to the deleted copy constructor, which
is an error, so the class cannot be returned from a named local, stored in
a growing `std::vector`, or moved at all. This is why
`demo_move_and_smart_pointers` holds its texture through
`std::make_unique<TextureHandle>("atlas.png")`: the handle stays where it
was constructed, and the move-only `unique_ptr` carries ownership of it.
The alternative is to give the handle a move constructor that disarms the
source, exactly as `VertexBuffer` does (Exercise 6.10).

#### Exercises

**Exercise 6.10.** Give `TextureHandle` move operations. What should a
moved-from handle's destructor do, and how many textures are freed when a
handle is moved twice and then pushed into a vector together with a second
handle?

<details><summary>Answer</summary>

Mark the moved-from state with a sentinel, for example `id_ == 0`, set by
`id_(std::exchange(other.id_, 0))` in the move constructor; the destructor
frees only when `id_ != 0`. Move assignment frees the target's own
texture first. Each texture is then freed exactly once: two handles, two
frees, however many moves. The program's `MovableHandle` checks this.

</details>

**Exercise 6.11.** Does declaring a default constructor,
`Named() = default;`, suppress the implicit move constructor of
`struct Named { std::string s; Tracer t; Named() = default; };`?

<details><summary>Answer</summary>

No. Only the destructor and the copy and move operations affect the move
operations. The program moves a `Named` and counts one move of its
`Tracer` and no copies.

</details>

### 6.2.3 noexcept and the Containers

`noexcept` on a move constructor looks like documentation. It is not:
`std::vector` reads it and chooses between moving and copying.

#### Why vector Asks Whether a Move Can Throw

When `push_back` or `emplace_back` exceeds the capacity, the vector
allocates a larger array and relocates the existing elements into it. The
standard requires this to give the strong exception guarantee for
copyable types: if an exception is thrown, the vector is unchanged (C++20
[vector.modifiers]). With copies that is easy, since the old elements are
untouched until the new array is complete. With moves it is not: if the
fifth move throws, four old elements are already gutted and the original
state cannot be restored. So the vector moves only when moving cannot
throw, and otherwise copies. The selection is made by
`std::move_if_noexcept` (C++20 [forward]), which yields an rvalue if the
move constructor is `noexcept` *or* the type cannot be copied, and an
lvalue otherwise. The second condition means that a move-only type is
moved even if its move may throw; the guarantee is then weakened to "the
effects are unspecified".

**Example 6.15** (vector reallocation and noexcept). Three types are
emplaced nine times each into an empty vector.

```text
--- Example 6.15: vector reallocation and noexcept
capacity after each growth (libstdc++): 1 2 4 8 16
9 emplace_backs, element relocations = 1 + 2 + 4 + 8 = 15
noexcept move        : 15 moves,  0 copies
throwing move        :  0 moves, 15 copies
move-only, throwing  : 15 moves
```

libstdc++ doubles the capacity (the standard requires only amortized
constant time; the C book, §7.4, analyses growth factors), so the four
reallocations relocate 1, 2, 4 and 8 elements. A type whose move
constructor lacks `noexcept` is copied all fifteen times; for a
`VertexBuffer` that is fifteen allocations nobody asked for. Every array
of particles, sprites or components kept in a `std::vector` grows this way.

#### Checking noexcept

The `noexcept` *operator* (C++20 [expr.unary.noexcept]) asks at compile
time whether an expression can throw, and the type traits
`std::is_nothrow_move_constructible_v<T>` and
`std::is_nothrow_move_assignable_v<T>` wrap it for the special members. An
implicitly declared or defaulted move constructor is `noexcept` exactly
when the members' move constructors are (C++20 [except.spec]).

**Example 6.16** (Asking whether a move can throw).

```text
--- Example 6.16: Asking whether a move can throw
VertexBuffer               nothrow move: true
Texture (implicit)         nothrow move: true
Sprite (implicit)          nothrow move: true
std::string                nothrow move: true
std::vector<float>         nothrow move: true
std::shared_ptr<Texture>   nothrow move: true
ThrowingMove               nothrow move: false
WithDtor (copies)          nothrow move: false
noexcept(VertexBuffer(std::declval<VertexBuffer>())) = true
```

The course's `Texture` (a `std::string`) and `Sprite` (a
`std::shared_ptr<Texture>` and a `Vec2`) get `noexcept` moves without
writing anything. `WithDtor` from Example 6.12 is not nothrow-movable,
because "moving" it calls the copy constructor of its member, which may
allocate. A good habit is to state the intent in the code,

```cpp
static_assert(std::is_nothrow_move_constructible_v<VertexBuffer>);
```

next to every type that will live in a vector, so that a later edit that
loses the `noexcept` fails to compile instead of silently slowing the
engine down.

#### Exercises

**Exercise 6.12.** How many element relocations does `emplace_back` do
when 17 elements are added to an empty vector on libstdc++? How many if
`reserve(17)` is called first?

<details><summary>Answer</summary>

Reallocations happen when the size reaches 1, 2, 4, 8 and 16, relocating
`1 + 2 + 4 + 8 + 16 = 31` elements. With `reserve` there are none. The
program checks both counts (with `reserve(9)` for nine elements as well).

</details>

**Exercise 6.13.** A wrapper `template <class T> struct Box { T value;
Box(Box&& o) : value(std::move(o.value)) {} };` writes its own move
constructor. Make it `noexcept` exactly when `T`'s move is.

<details><summary>Answer</summary>

`Box(Box&& o) noexcept(std::is_nothrow_move_constructible_v<T>)`. Better,
write `Box(Box&&) = default;`, which computes the same specification
automatically.

</details>

## 6.3 Copy Elision and Returning Objects

C programmers return large results through output pointers to avoid
copies. In C++17 a returned prvalue is never copied or moved, and a
returned local usually is not either. This sub chapter separates what the
standard guarantees from what the compiler merely may do.

### 6.3.1 Elision

*Copy elision* means that the compiler constructs an object directly in
the place where it will end up, skipping a copy or move constructor. One
form is guaranteed, one is optional, and when the optional one does not
happen a move is used instead.

#### Guaranteed Elision of Prvalues

Because a prvalue is a recipe rather than an object
([§6.1.2](#612-value-categories)), initializing an object from a prvalue of
the same type simply runs the recipe on the target (C++20 [dcl.init]
paragraph 17.6.1). In `Buffer a = make_prvalue();` with `return
Buffer(1000);` inside the function, the `Buffer` is constructed once,
directly in `a`'s storage. Under the Itanium ABI the caller passes the
address of `a` as a hidden argument in register `rdi`, and the callee
constructs the result there. "Guaranteed copy elision" is a misnomer:
there is no copy to elide.

**Example 6.17** (Guaranteed elision). `Buffer` is `THEORY.md`'s counting
type, with a `std::vector<float>` member and counters in its copy and move
constructors. `Pinned` has deleted copy *and* move constructors.

```cpp
Pinned make_pinned() { return Pinned{ 7 }; }
Pinned p = make_pinned();             // compiles since C++17
```

```text
--- Example 6.17: Guaranteed elision
return prvalue : 0 copies, 0 moves
Buffer(Buffer(Buffer(10))) : 0 copies, 0 moves
Pinned (no copy, no move) returned by value: value 7
```

Nested prvalues collapse into one construction. Because no copy or move
constructor is called, none needs to exist: a type that can be neither
copied nor moved can still be returned from a factory, as long as the
return operand is a prvalue (Exercise 6.16).

#### Named Return Value Optimization

When a function returns a *named* local, `return b;`, the standard
*permits* but does not require the compiler to construct `b` directly in
the return slot (C++20 [class.copy.elision] paragraph 1.1). This is the
*named return value optimization*, NRVO. GCC performs it whenever it can,
even at `-O0`; it is disabled only by the explicit option
`-fno-elide-constructors`, which in C++17 mode affects only the optional
elisions.

**Example 6.18** (Named return value optimization).

```cpp
Buffer make_named()
{
    Buffer b(1000);
    b.data[0] = 1;
    return b;                      /* NRVO: permitted, not guaranteed */
}
```

```text
--- Example 6.18: Named return value optimization
return named   : 0 copies, 0 moves (NRVO applied by GCC)
```

`b` *is* the caller's object. Because NRVO is optional, the move
constructor must still be accessible.

#### When NRVO Cannot Apply

NRVO needs a single object that can live in the return slot from the
start. When that is impossible, C++20 [class.copy.elision] paragraph 3
provides the next best thing: if the operand of `return` names a local
variable or a parameter of the function, overload resolution first treats
it as an rvalue, so the move constructor is chosen. This *implicit move*
on return corrects `THEORY.md`'s phrase that an lvalue "cannot be moved
from implicitly": a returned local is exactly the case where it can.

**Example 6.19** (When NRVO cannot apply). Four functions: one returns one
of two locals depending on a flag, one returns its by-value parameter, one
returns a member `h.b` of a local struct, and one returns
`std::move(h.b)`.

```text
--- Example 6.19: When NRVO cannot apply
one of two locals    : 0 copies, 1 moves
return a parameter   : 0 copies, 1 moves
return h.b           : 1 copies, 0 moves
return std::move(h.b): 0 copies, 1 moves
```

With two candidate locals the compiler cannot know which one to build in
the return slot, so it builds neither there and moves the chosen one. A parameter lives in storage the caller provides for arguments, not
in the return slot, so it is moved too. A member of a local is not "a local
variable", so implicit move does not apply and the member is *copied*;
here, and only in cases like it, `return std::move(...)` is correct and
saves a full copy.

#### Exercises

**Exercise 6.14.** (`THEORY.md`, Exercise 1.) Make `make_named` return
one of two named locals depending on a flag. What happens to NRVO, and
what do the counters show for each value of the flag?

<details><summary>Answer</summary>

The compiler cannot place both locals in the return slot, so NRVO is
abandoned and the selected local is implicitly moved: 0 copies, 1 move,
for `true` and for `false` alike. The program checks both.

</details>

**Exercise 6.15.** For `Buffer make_by_value(Buffer b) { return b; }`,
count copies and moves for `make_by_value(std::move(x))` and for
`make_by_value(y)` with lvalues `x` and `y`.

<details><summary>Answer</summary>

With `std::move(x)` the parameter is move-constructed and the return
implicitly moves it out: 0 copies, 2 moves. With `y` the parameter is
copy-constructed and then moved out: 1 copy, 1 move. Both are checked by
the program.

</details>

**Exercise 6.16.** Why does `Pinned p = make_pinned();` compile in C++17
but not in C++14, and why would `Pinned make() { Pinned q{7}; return q; }`
fail in both?

<details><summary>Answer</summary>

In C++17 the prvalue `Pinned{7}` initializes `p` directly and no
constructor is needed. In C++14 a temporary was formally copied or moved,
so the deleted move constructor made the program ill-formed even when the
copy was elided. Returning the named `q` requires an accessible move or
copy constructor in every standard, because NRVO is optional, so it fails
everywhere.

</details>

### 6.3.2 Two Silent Pessimizations

A *pessimization* is a change meant to speed code up that slows it down.
Both cases here compile cleanly and look reasonable.

#### return std::move(local)

Programmers who have just learned that moves are cheap sometimes write
`return std::move(b);` to "make sure" the local is moved. The effect is
the opposite. NRVO applies only when the return operand is the *name* of a
local; `std::move(b)` is a function call whose result is an xvalue, so the
operand is no longer a name and NRVO is impossible. The result is
move-constructed from `b`, one move where there would have been none.

**Example 6.20** (return std::move(local) is a pessimization). The program
compares `make_named` with an otherwise identical function ending in
`return std::move(b);`.

```text
--- Example 6.20: return std::move(local) is a pessimization
return b            : 0 copies, 0 moves
return std::move(b) : 0 copies, 1 moves
```

GCC detects the pattern: `-Wall` includes `-Wpessimizing-move`, which
reports "moving a local object in a return statement prevents copy
elision", and the example program has to silence it with
`#pragma GCC diagnostic`. The rule is short: return locals and parameters by
name; use `std::move` in a return only for something that is not a local
variable, such as the member in Example 6.19.

#### std::move of a const Object

The second pessimization is quieter. `std::move` of a `const` object has
type `const T&&`. That cannot bind to the move constructor's `T&&`, but it
binds happily to the copy constructor's `const T&`
([§6.1.2](#612-value-categories), Example 6.5), so the "move" is a copy
and nothing warns. The same thing happens one level down when a class has
a `const` data member: the implicit move constructor initializes the member
from `static_cast<const M&&>(other.m)`, which selects `M`'s copy
constructor.

**Example 6.21** (std::move of a const object copies).

```cpp
const Buffer frozen(10);
Buffer c = std::move(frozen);   // const&& binds to the COPY constructor
```

```text
--- Example 6.21: std::move of a const object copies
std::move(const Buffer) : 1 copies, 0 moves
move of struct { const Tracer t; } : 1 copies, 0 moves
```

This is a good reason to avoid `const` data members in classes that will
be moved or stored in containers (a `const` member also deletes the
implicit assignment operators). Protect an invariant with a private member
and a public getter instead, as `Player` does with its hit points
([§2.1.2](02-classes-raii.md#212-encapsulation-and-invariants)).

#### Exercises

**Exercise 6.17.** (`THEORY.md`, Exercise 2.) Explain why
`return std::move(local);` is a pessimization.

<details><summary>Answer</summary>

It turns the return operand into an xvalue that is not the name of a
local, which disables NRVO and forces a move where none was needed
(Example 6.20: 1 move instead of 0). Without the `std::move`, the return
already moves implicitly whenever NRVO cannot be applied, so the cast never
helps. GCC warns with `-Wpessimizing-move`.

</details>

**Exercise 6.18.** An entity type is `struct Entity { const std::string
name; Vec2 pos; };` and the game keeps a `std::vector<Entity>`. What does
every reallocation of the vector cost, and what is the fix?

<details><summary>Answer</summary>

The implicit move constructor copies `name` (Example 6.21), so every
reallocation allocates and copies every name that does not fit in the
small-string buffer. In addition, `Entity` cannot be assigned, so
algorithms such as `std::sort` and `erase` will not compile. Make `name`
non-`const` and private, with a getter.

</details>

## 6.4 Smart Pointers and Ownership

With moves understood, ownership can be put into types. This sub chapter
relates each smart pointer to the shape of the *ownership graph*: the
directed graph with an edge from each owner to each object it keeps alive.

### 6.4.1 unique_ptr: Ownership as a Tree

`std::unique_ptr<T>` (C++20 [unique.ptr]) holds a pointer and deletes the
object in its destructor. It is move-only: its copy operations are
deleted, so at any moment exactly one `unique_ptr` owns a given object.
Ownership is passed on by moving, which leaves the source null.

#### Exclusive Ownership

Because every object has exactly one owner, an ownership graph built from
`unique_ptr` edges is a forest of trees. Destroying a root destroys its
subtree, every node exactly once, and no cycle can keep anything alive.
`std::make_unique<T>(args...)` creates the object and the pointer in one
step, so no raw `new` appears in the code. The hotel key card of
[§2.2.1](02-classes-raii.md#221-scope-and-destructors) extends naturally: a `unique_ptr` is a key card that cannot be
duplicated, only handed over, and the room is cleaned when the last
holder checks out.

**Example 6.22** (A unique_ptr tree destroys itself). A scene graph of
`Node`s, each owning its children through
`std::vector<std::unique_ptr<Node>>`. Each destructor appends the node's
name to a log in its body.

```cpp
auto world = std::make_unique<Node>("world");
Node* player = world->add("player");   // non-owning pointer to a child
player->add("sword");
world->add("enemy");
```

```text
--- Example 6.22: A unique_ptr tree destroys itself
destruction order: world player sword enemy
```

When `world` goes out of scope, its destructor body runs first and then
its members are destroyed, which destroys the children: a pre-order walk.
`THEORY.md` says the tree is "why destruction order is well defined"; the
precise statement is narrower. Every node is destroyed exactly once, and
each parent's destructor body runs before its children's, but the standard
does not say in which order a vector destroys its elements; libstdc++
happens to go from first to last. The raw pointer `player` is a
*non-owning* observer, fine as long as it does not outlive the tree.

#### What unique_ptr Costs

A `unique_ptr` with the default deleter stores only the pointer. The
deleter is an empty class, and libstdc++ stores it so that it takes no
space. A deleter with state does take space.

**Example 6.23** (What a smart pointer occupies).

```text
--- Example 6.23: What a smart pointer occupies
int*                                      8 bytes
std::unique_ptr<int>                      8 bytes
std::unique_ptr<int, decltype(lambda)>    8 bytes
std::unique_ptr<int, void(*)(int*)>      16 bytes
std::shared_ptr<int>                     16 bytes
std::weak_ptr<int>                       16 bytes
unique_ptr<int> trivially copyable: no
```

A captureless lambda is an empty class, so a lambda deleter is free; a
function pointer deleter is a second pointer that must be stored.
Dereferencing a `unique_ptr` compiles to the same load as a raw pointer. There is one
cost that the size table hides. The Itanium C++ ABI passes a class in
registers only if its copy and move constructors and destructor are
trivial. `unique_ptr`'s are not, so a `unique_ptr` passed by value is
placed in memory and its address is passed, where a raw pointer would
travel in a register. That matters only for hot, tiny functions. The `shared_ptr` and
`weak_ptr` rows, two pointers each, are explained in
[§6.4.2](#642-shared_ptr-and-weak_ptr).

#### Passing Ownership Through Functions

Function signatures can now say what happens to ownership:

| Parameter or return | Meaning |
|---|---|
| `std::unique_ptr<T>` returned by value | a factory: the caller becomes the owner |
| `std::unique_ptr<T>` parameter by value | a *sink*: the function takes ownership |
| `T&` or `const T&` | a borrow: the function uses the object, ownership unchanged |
| `T*` | a borrow that may be null |
| `std::unique_ptr<T>&` | the function may reseat or reset the caller's pointer (rare) |

The course already uses the sink pattern for values
([§2.1.3](02-classes-raii.md#213-constructors-and-initialization)): `TextureHandle`'s
constructor takes `std::string name` by value and moves it into the
member, and `EventBus::subscribe` takes its handler by value and does
`subscribers_[type].push_back(std::move(handler));`. A caller with an
lvalue pays one copy, a caller with an rvalue pays only moves.

**Example 6.24** (Passing ownership in and out of functions). A factory
returns `std::unique_ptr<Enemy>` to either kind of enemy from
[Chapter 5](05-polymorphism.md); a sink
stores it; a borrowing function reads it.

```cpp
void adopt(std::vector<std::unique_ptr<Enemy>>& zoo, std::unique_ptr<Enemy> e)
{
    zoo.push_back(std::move(e));
}
std::unique_ptr<Enemy> g = spawn("goblin", Vec2{ 0, 0 });
adopt(zoo, std::move(g));
adopt(zoo, spawn("dragon", Vec2{ 10, 10 }));
```

```text
--- Example 6.24: Passing ownership in and out of functions
g after adopt: nullptr; zoo.size() = 2
  Goblin stabs for 5 damage
  Dragon breathes fire for 50 damage
heights after update(1): 0.0 8.0
```

The call `adopt(zoo, g)` without `std::move` does not compile, because it
would need the deleted copy constructor; the transfer of ownership is
visible at the call site. After it, `g` is null, as `unique_ptr` specifies.
Virtual dispatch works through the smart pointer as through a raw one, and
destroying a `unique_ptr<Enemy>` that owns a `Dragon` is correct only
because `Enemy` has a virtual destructor
([§5.1.3](05-polymorphism.md#513-destruction-slicing-and-type-queries)).

#### Exercises

**Exercise 6.19.** What is wrong with `p.release();` as a statement on its
own, and how do `release` and `reset` differ?

<details><summary>Answer</summary>

`release()` gives up ownership and returns the raw pointer without
deleting; discarding the result leaks the object, and GCC 13 does not
warn about it. `reset()` deletes the owned object and leaves the
pointer null. The program checks that after `release()` the
`unique_ptr` is null and the object is still alive.

</details>

**Exercise 6.20.** Why is `std::unique_ptr<int, void(*)(int*)>` 16 bytes,
and how can a custom deleter that calls `std::fclose` be made free?

<details><summary>Answer</summary>

A function pointer is a value that each `unique_ptr` must store next to
its own pointer. Use an empty class, `struct FileCloser { void
operator()(std::FILE* f) const { std::fclose(f); } };`, or a captureless
lambda type; the deleter then occupies no space and the `unique_ptr` is
8 bytes.

</details>

### 6.4.2 shared_ptr and weak_ptr

Some resources have no single owner: a texture used by many sprites must
live while any of them is drawn. `std::shared_ptr<T>` (C++20
[util.smartptr.shared]) shares ownership; `std::weak_ptr<T>` (C++20
[util.smartptr.weak]) refers to a shared object without owning it.

#### Shared Ownership in the Course Demo

Every `shared_ptr` that owns an object contributes one to its *use count*.
Copying a `shared_ptr` increments the count, destroying or resetting one
decrements it, and when the count reaches zero the object is destroyed. A
library book with a borrowing list is a fair picture: the book stays on
loan while any name is on the list and goes back to the shelf when the
last borrower returns it.

**Example 6.25** (The course demo). The whole of
`demo_move_and_smart_pointers`, run unchanged:

```text
--- Example 6.25: The course demo
-- rule of five --
  ctor: allocated 1000 floats
  copy ctor: DUPLICATED 1000 floats
  move ctor: STOLE the buffer (no allocation)
  after move: moved.size()=1000, original is empty (valid but unspecified)
-- unique_ptr: exclusive ownership --
  [gpu] uploaded texture 'atlas.png' (id 1)
  unique_ptr owns 'atlas.png'
  [gpu] freed texture 'atlas.png' (id 1)
-- shared_ptr: shared asset ownership --
  'tileset.png' use_count = 3 (tex + 2 sprites)
  after all owners reset, weak_ptr expired: yes — texture was freed
  dtor: freed 1000 floats
  dtor: freed 1000 floats
```

The first block is Example 6.9 again. In the second, a `unique_ptr`
frees the `TextureHandle` at the end of its scope with no `delete` written.
In the third, `std::make_shared<Texture>` creates the texture, and the
local `tex` and two `Sprite`s each hold a `shared_ptr` to it: three owners.
A `std::weak_ptr` named `watcher` observes it; after all three owners are
reset, `watcher.expired()` reports that the texture has been destroyed.
The two buffers of the first block are freed when the function returns.

#### The Control Block

A `shared_ptr` is two pointers (Example 6.23): one to the object and one
to a *control block*, shared by all owners and observers, that holds the
use count, a *weak count* and the deleter.
`std::make_shared` and `std::allocate_shared` allocate the object and the
control block in a single allocation (C++20 [util.smartptr.shared.create]
recommends that implementations do so, and libstdc++ does); constructing
`std::shared_ptr<T>(new T)` needs one allocation for the object and another
for the control block.

The counts are updated with atomic read-modify-write instructions, because
copies of one `shared_ptr` may be made and destroyed on different threads
at once. On x86-64 that is a `lock`-prefixed instruction, which becomes
expensive when several cores contend for the cache line
([§14.3.2](14-concurrency.md#1432-cache-coherence-and-false-sharing)).
Moving a `shared_ptr` or passing it by `const&` touches no count. Only the
control block is thread-safe; the pointed-to object is not protected.

**Example 6.26** (Counting owners and allocations).

```text
--- Example 6.26: Counting owners and allocations
use_count: alone 1, inside f(shared_ptr) 2, inside f(const shared_ptr&) 1
after copying into a sprite 2, after moving it to another sprite 2
allocate_shared: 1 allocation; shared_ptr(new T, ...): 2 allocations
```

Passing by value made a temporary second owner for the call, two atomic
operations for nothing if the function does not keep it; the `const&`
version made none. Moving the sprite's pointer to another sprite left the
count unchanged. The allocations were counted with Example 6.2's counting
allocator, which `allocate_shared` and the three-argument `shared_ptr`
constructor use for the control block; the separate `new Texture` is the
second allocation.

#### Cycles Leak

`shared_ptr` turns the ownership graph from a tree into a directed graph
in which an object may have several owners. As long as the graph is
acyclic, a *DAG*, every object is freed when its last owner goes. A
*cycle* breaks this: if A owns B and B owns A, each keeps the other's count
at least 1 after every outside owner has gone, and neither is ever freed.
Reference counting cannot detect cycles; a tracing garbage collector
could, and C++ has none.

**Example 6.27** (A reference cycle and its fix). A scene node owns its
children, and each child holds its parent. In `SceneNode` the parent
pointer is a `shared_ptr`; in `SafeNode` it is a `weak_ptr`. A counter of
live nodes shows the leak. To keep LeakSanitizer quiet, the program breaks
the first cycle by hand after observing it.

```text
--- Example 6.27: A reference cycle and its fix
shared_ptr parent: root.use_count() = 2, live nodes after scope = 2
after breaking the cycle by hand: live nodes = 0
weak_ptr parent: child sees parent 'root'
weak_ptr parent : root.use_count() = 1, live nodes after scope = 0
```

With a `shared_ptr` parent, the root has two owners, the local variable
and its own child, and when the scope ends both nodes survive with no way
to reach them: a leak in exactly the C sense. With a `weak_ptr` parent the
root has one owner, and both nodes die at the end of the scope. The rule of thumb is that ownership edges
point *down* the hierarchy (parent to child, scene to entity, cache user
to asset) and back-references are `weak_ptr` or plain non-owning pointers.

#### weak_ptr and the Asset Cache

A `weak_ptr` is created from a `shared_ptr` and does not change the use
count. It cannot be dereferenced directly. `lock()` returns a
`shared_ptr` that owns the object if it is still alive and an empty one if
it is not; `expired()` reports whether the use count has reached zero. The
control block outlives the object as long as any `weak_ptr` refers to it,
which is what the weak count is for. With `make_shared`, the object's
storage is inside the control block, so the object's *memory* (not its
resources) stays allocated until the last `weak_ptr` is gone.

The classic engine use is an *asset cache*: a map from file name to
`weak_ptr<Texture>`. The cache can hand out the same texture to everyone
who asks while it is loaded, but it does not keep a texture alive on its
own, so a level change that drops all sprites of a tileset frees the
tileset automatically.

**Example 6.28** (A texture cache of weak_ptr).

```cpp
std::shared_ptr<Texture> get(const std::string& name)
{
    std::weak_ptr<Texture>& slot = cache_[name];
    if (std::shared_ptr<Texture> alive = slot.lock()) { ++hits; return alive; }
    auto fresh = std::make_shared<Texture>(Texture{ name });
    slot = fresh;
    ++loads;
    return fresh;
}
```

```text
--- Example 6.28: A texture cache of weak_ptr
two gets: loads 1, hits 1, same object yes, use_count 2
after both owners reset: expired yes
third get: loads 2, hits 1
```

The second request was a hit; once both users released the texture, the
entry expired and the third request loaded it again. The cache calls
`lock()` and tests the result rather than calling `expired()` first: with
threads, the last owner could let go between `expired()` and `lock()`,
whereas `lock()` checks and acquires in one atomic step.

#### Exercises

**Exercise 6.21.** (`THEORY.md`, Exercise 3.) Build a parent/child scene
graph with `shared_ptr` both ways, show the leak with a counter, and fix
it with `weak_ptr`.

<details><summary>Answer</summary>

Example 6.27 is the solution: the parent owns its children through
`std::vector<std::shared_ptr<Node>>`, the child observes the parent through
`std::weak_ptr<Node>`. With `shared_ptr` both ways, two nodes stay alive
after their scope; with the `weak_ptr` back-edge, none do. A child that
needs its parent calls `parent.lock()` and checks the result.

</details>

**Exercise 6.22.** Predict `t.use_count()` after
`auto t = std::make_shared<Texture>(Texture{"x"});
std::vector<std::shared_ptr<Texture>> v(5, t); std::weak_ptr<Texture> w = t;`.

<details><summary>Answer</summary>

6: `t` itself plus five copies in the vector. The `weak_ptr` increments the
weak count, not the use count. After `v.clear(); t.reset();` the texture is
destroyed and `w.lock()` returns an empty pointer. The program checks all
three facts.

</details>

**Exercise 6.23.** Two threads share a `std::shared_ptr<Texture>` global
`g`; one thread runs `g = other;` while the other copies `g`. Is this safe?

<details><summary>Answer</summary>

No. The control block's counts are atomic, but the `shared_ptr` object
`g` is an ordinary object, and writing it on one thread while reading it on
another is a data race, which is undefined behaviour; ThreadSanitizer
reports it. Distinct `shared_ptr` objects that share one control block may
be used freely on different threads. For one shared variable, protect it
with a mutex or use C++20's `std::atomic<std::shared_ptr<T>>`
([§14.1.2](14-concurrency.md#1412-data-races-and-atomics)).

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- N. M. Josuttis, *C++ Move Semantics: The Complete Guide*, self-published,
  2020.
- H. E. Hinnant, P. Dimov and D. Abrahams, *A Proposal to Add Move
  Semantics Support to the C++ Language*, WG21 paper N1377, 2002.
- R. Smith, *Guaranteed Copy Elision Through Simplified Value Categories*,
  WG21 paper P0135R1, 2016.
- D. Abrahams, *Exception-Safety in Generic Components*, Lecture Notes in
  Computer Science 1766, Springer, 2000.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
