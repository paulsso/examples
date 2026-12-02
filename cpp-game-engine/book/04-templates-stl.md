# Chapter 4 — Templates and the Standard Library

A game engine handles many kinds of things in the same way. A tilemap, a
pathfinding map and a framebuffer are all two-dimensional grids; a draw
list, a list of enemies and a queue of jobs are all sorted by some key.
In C the choices are to write the code once per type, to write it once
with `void *` and give up type checking (the C book, §12.4.1), or to
write a macro and give up function semantics. C++ adds the *template*:
code written once with a placeholder for a type, from which the compiler
generates a separate, fully typed version for each type the program
uses. The C++ *standard library*, whose containers, iterators and
algorithms grew out of the Standard Template Library (the STL), is built
from templates and replaces most of the C course's hand-written
containers.

This chapter teaches templates through the course's own code: the
function template `my_clamp`, the class template `Grid<T>` that stores a
2D grid as one flat vector, and `demo_templates_and_stl`, a tour of the
containers and algorithms an engine uses every frame. It explains what
the compiler does with a template (deduction, two-phase lookup,
instantiation, specialization) and why the result costs nothing at run
time. It then teaches C++20 *concepts*, which state a template's
requirements in its signature, constrains a small math library by the
algebraic structure each algorithm needs, and shows how the compiler
picks the most capable overload by *subsumption*.

After this chapter you can write function and class templates, predict
what the compiler deduces, use `std::vector`, `std::unordered_map`, the
algorithms and lambdas with a sense of their costs, and write concepts
that reject a wrong type at the call site. The chapter builds on overload
resolution from [§1.3.2](01-from-c-to-cpp.md#132-overload-resolution-is-a-ranking)
and on `Vec2` and `lerp` from [Chapter 3](03-game-math.md); [Chapter 12](12-renderer.md) and
[Chapter 13](13-pathfinding-ai.md) reuse `Grid<T>` as framebuffer and
pathfinding map. All output comes from `book/examples/ch04.cpp`, which
includes `main.cpp` and checks every number quoted here; code that does
not compile, or would be undefined, appears only in excerpts that are
not built. The platform is x86-64 Linux, GCC 13.3, libstdc++ and the
Itanium C++ ABI.

## 4.1 Function Templates

A function template is a recipe for functions. This sub chapter starts
from the C alternatives, follows `my_clamp` from its definition to the
machine code, explains how the compiler works out the template's type
argument from a call, and ends with the rules for looking up names
inside a template, which are the source of its most confusing errors.

### 4.1.1 From Macros and void * to Templates

C has two ways to write code once for many types. Both have costs that
templates remove.

#### Generic Code in C

The first C tool is the function-like macro. The preprocessor expands it
as text, so it works for any type with the right operators, but it is
not a function: each argument is evaluated as many times as it appears
in the expansion (the C book, §12.2.1). The second is `void *`, as in
`qsort`: one compiled function takes untyped pointers, an element size
and a function pointer that knows the real type. It evaluates everything
once, but the compiler checks nothing, and every comparison is an
indirect call the optimizer cannot see through (the C book, §9.4.1).

A *function template* keeps the function semantics and the type
checking. The course's `my_clamp` is the whole idea in seven lines:

```cpp
template <typename T>
static T my_clamp(T value, T lo, T hi)
{
    if (value < lo) return lo;
    if (value > hi) return hi;
    return value;
}
```

`template <typename T>` introduces a *template parameter* `T` that
stands for a type (C++20 [temp.param]); `typename` and `class` mean the
same thing here. The body is ordinary C++ in which `T` is used like any
type. Calling `my_clamp(15, 0, 10)` makes the compiler substitute `int`
for `T` and compile the result as an ordinary function, with ordinary
parameters, each evaluated once.

**Example 4.1** (A macro evaluates its argument more than once). The
program defines the C-style macro

```cpp
#define CLAMP(v, lo, hi) ((v) < (lo) ? (lo) : (v) > (hi) ? (hi) : (v))
```

and a function `roll` that counts its calls, then clamps `roll(5)` and
`roll(15)` both ways:

```text
--- Example 4.1: A macro evaluates its argument more than once
CLAMP(roll(5), 0, 10)    = 5   roll() called 3 times
my_clamp(roll(5), 0, 10) = 5   roll() called 1 time
CLAMP(roll(15), 0, 10)   = 10  roll() called 2 times
```

The expansion contains `(v)` three times. In the range, all three are
evaluated, once per test and once for the result; above it, the second
test succeeds and returns `hi`. Were `roll` a random number generator,
the macro would test one number and return another. The template
evaluates `roll(5)` once, because a parameter is an object initialized
from its argument. The conditional operator sequences its condition
before the chosen branch (C++20 [expr.cond]), so the macro is not
undefined here, only wrong.

#### Instantiation and Monomorphization

A template is not a function. It is a pattern from which the compiler
produces functions on demand. Producing one is called *instantiation*
(C++20 [temp.inst]), and the function produced is a *specialization* of
the template, here `my_clamp<int>`. Each distinct list of template
arguments produces a distinct function. Language designers call this
strategy *monomorphization*: generic code becomes many single-type
("monomorphic") copies. The analogy is a cookie cutter. The template is
the cutter, and each instantiation is a separate cookie cut from a
different dough; the cutter never goes in the oven.

Each copy is ordinary code for one type: `my_clamp<int>` compiles to two
integer compares, and at a visible call site it is inlined into a couple
of conditional moves, with no dispatch, no `void *` and no function
pointer. That is the meaning of "zero runtime cost". The cost is paid in
compile time, because every translation unit that uses `my_clamp<int>`
compiles it again, and in code size, because ten element types produce
ten copies of `Grid<T>::at`. Templates live in headers, since the
compiler needs the body to instantiate it, and the linker merges the
identical copies.

**Example 4.2** (One template, two instantiations). The course's demo
clamps an `int` and a `float`. The program repeats the two calls,
checks the deduced type of each result, and compares with `std::clamp`,
the standard version since C++17 (C++20 [alg.clamp]):

```text
--- Example 4.2: One template, two instantiations
my_clamp(15, 0, 10)      = 10    (T = int)
my_clamp(3.7f, 0.f, 1.f) = 1     (T = float)
std::clamp agrees: yes
```

The two calls look alike, but they call two different functions,
`my_clamp<int>` and `my_clamp<float>`, compiled separately: the first
uses integer comparisons, the second the floating-point comparisons of
the SSE unit. `std::clamp` differs in one detail: it takes and returns
`const T&`. That avoids copying a large `T`, but the returned reference
may refer to a temporary argument, so `const int& r = std::clamp(x, 0,
10);` leaves `r` dangling when `x` is out of range. `my_clamp` returns by
value and has no such trap.

**Example 4.3** (Each instantiation is a separate function). A static
local variable belongs to one function. A template with a static
counter therefore gets one counter per instantiation. The program also
asks the C++ runtime to *demangle* the symbol name GCC gives
`my_clamp<int>`:

```text
--- Example 4.3: Each instantiation is a separate function
instantiation_calls<int>  : third call returns 3
instantiation_calls<float>: first call returns 1
_Z8my_clampIiET_S0_S0_S0_ demangles to: int my_clamp<int>(int, int, int)
```

The two counters are independent, so `instantiation_calls<int>` and
`instantiation_calls<float>` are two functions, and the linker sees two
symbols. The Itanium ABI builds the symbol from the length-prefixed name
(`8my_clamp`), the template arguments (`IiE`, "<int>"), the return type
`T_` ("the first template parameter") and three parameters `S0_`, each a
back-reference to an earlier component. `nm` on an object file built
from `main.cpp` lists exactly two such symbols, for `int` and `float`.

#### Exercises

**Exercise 4.1.** With `int i = 5;`, what are the value of
`CLAMP(i++, 0, 10)` and the final value of `i`? Is the expression
undefined?

<details><summary>Answer</summary>

The expansion is `((i++) < (0) ? (0) : (i++) > (10) ? (10) : (i++))`.
The first `i++` yields 5 (and `i` becomes 6); `5 < 0` is false. The
second yields 6 (`i` becomes 7); `6 > 10` is false. The third yields 7
and `i` becomes 8. The result is 7 and `i` is 8. It is defined, because
the conditional operator sequences its first operand before the second
or third, but the macro clamps 5 and returns 7.

</details>

**Exercise 4.2.** `my_clamp` takes its three arguments by value. Is
that the right choice for `int` and `float`? For `std::string`? What
would change if it returned `const T&` like `std::clamp`?

<details><summary>Answer</summary>

For small trivially copyable types, passing by value is the right call:
on x86-64 they travel in registers, as
[§1.2.2](01-from-c-to-cpp.md#122-references-on-the-machine) shows for
`Vec2`. For `std::string` each call copies three strings, possibly
allocating. Taking `const T&` avoids the copies; returning `const T&`
avoids a fourth, but then the result may refer to a temporary argument
that is destroyed at the end of the full-expression, and a caller who
binds the result to a reference keeps a dangling one.

</details>

**Exercise 4.3.** How many specializations of `my_clamp` and of `Grid`
does the course's `main.cpp` instantiate? Search the file for the uses.

<details><summary>Answer</summary>

Two of each: `my_clamp<int>` and `my_clamp<float>`; `Grid<char>`
(tilemap, framebuffer, path view) and `Grid<int>` (the A* cost map).

</details>

### 4.1.2 Template Argument Deduction

The calls in Example 4.2 never say `my_clamp<int>`: the compiler works
out `T` from the arguments.

#### Deduction from the Call Arguments

*Template argument deduction* (C++20 [temp.deduct.call]) compares each
function parameter type that mentions `T` with the type of the matching
argument and solves for `T`. In `my_clamp(15, 0, 10)` each of the three
parameters has type `T` and each argument has type `int`, so every
parameter yields the deduction `T = int`; they agree, and deduction
succeeds.

Two rules surprise C programmers. Deduction considers each parameter
separately and requires the results to agree exactly, and it never
applies conversions to make them agree: the usual arithmetic conversions,
which would turn `15` into `15.0`, play no part. Only after `T` is fixed
does the call go through overload resolution, where conversions are
allowed. `my_clamp(15, 0, 10.5)` deduces `int` twice and `double` once,
and fails:

```cpp
my_clamp(15, 0, 10.5);   // error: no matching function for call to 'my_clamp(int, int, double)'
                         // note: deduced conflicting types for parameter 'T' ('int' and 'double')
```

There are two repairs. Naming the template argument explicitly
(C++20 [temp.arg.explicit]) skips deduction for `T`, after which the
arguments convert to the now-known parameter types. Alternatively, the
caller converts the odd argument so that all three agree.

**Example 4.4** (Deduction must agree, or be told). The program uses
both repairs:

```text
--- Example 4.4: Deduction must agree, or be told
my_clamp<double>(15, 0, 10.5)           = 10.5
my_clamp(15, 0, static_cast<int>(10.5)) = 10
```

The repairs give different answers, which is why the compiler refuses
to guess. With `T = double` the 15 becomes 15.0 and is clamped to 10.5;
with the cast the bound becomes 10 and the computation stays in integers.

#### What Deduction Strips

When a parameter is declared by value, `T`, the argument's type is
adjusted before matching (C++20 [temp.deduct.call]): top-level `const`
is dropped, since the function gets its own copy, and arrays and
functions decay to pointers. A reference parameter, `T&`, binds to the
argument itself, so nothing is stripped: `const` stays in `T`, and an
array stays an array. A third form, `T&&`, is a *forwarding reference*:
it deduces an lvalue reference type for lvalues and a plain type for
rvalues; [Chapter 6](06-move-semantics.md) builds on it. `auto` is
deduced by the same rules ([§1.4.3](01-from-c-to-cpp.md#143-auto-range-for-and-the-standard-containers)).

| Parameter | Argument `const int ci` | Argument `int arr[4]` | Argument `"goblin"` |
|---|---|---|---|
| `T` (by value) | `T = int` | `T = int*` | `T = const char*` |
| `T&` | `T = const int` | `T = int[4]` | `T = const char[7]` |

**Example 4.5** (What deduction strips). Three function templates
report the deduced `T` as a string, computed at compile time with
`std::is_same_v`:

```text
--- Example 4.5: What deduction strips
by_value(T):  ci -> int, arr -> int*, "goblin" -> const char*
by_ref(T&):   ci -> const int, arr -> int[4]
by_fwd(T&&):  n -> int&, 5 -> int
```

By value, the array becomes a pointer, as when C passes an array to a
function (the C book, §5.2.3). By reference it keeps its length, which is
how `template <typename T, std::size_t N> std::size_t count(T (&)[N])`
can return `N`.

#### Templates in Overload Resolution

A function template and ordinary functions can share a name. Overload
resolution then sees one *candidate* per template, the
specialization deduction produced, next to the non-template functions,
and ranks them by the usual conversion sequences. When a template
specialization and a non-template tie on every argument, the
non-template wins (C++20 [over.match.best]); when two templates tie, the
*more specialized* one wins (C++20 [temp.func.order]). The tie-breaker
makes a non-template overload the way to handle a special case.

**Example 4.6** (Templates and non-templates in one overload set). The
program declares `template <typename T> pick(T)` and a non-template
`pick(int)`, and adds to the course's `my_clamp` a non-template overload
for C strings that compares with `std::strcmp`:

```text
--- Example 4.6: Templates and non-templates in one overload set
pick(7)   -> non-template pick(int)
pick(7L)  -> template pick<T>
pick('a') -> template pick<T>
my_clamp("zombie", "goblin", "orc") = "orc"
```

For `pick(7)` both candidates are exact matches, and the tie goes to the
non-template. For `pick(7L)` the template deduces `T = long`, an exact
match, while `pick(int)` needs a conversion; the template wins on rank,
and likewise for `'a'`, where it beats the promotion `char → int`. The
C-string overload shows why the tie-breaker matters. The template would
deduce `T = const char*` and compare *addresses*, which for unrelated
objects gives an unspecified result (C++20 [expr.rel]). The non-template
is an equally good match, wins the tie, and compares the text.

#### Exercises

**Exercise 4.4.** `my_clamp(hp, 0, max_hp)` fails to compile, where
`hp` is `int` and `max_hp` is `std::size_t`. Explain the error and give
two fixes, saying which one you would choose.

<details><summary>Answer</summary>

Deduction gives `T = int` from the first two arguments and
`T = unsigned long` from the third; they conflict and no conversion is
attempted. Fixes: name the type, `my_clamp<int>(hp, 0, max_hp)`, after
which `max_hp` converts to `int`; or store `max_hp` as `int` in the
first place. The second is better: mixing
signed and unsigned values in comparisons is the real bug, and the
template's error exposed it.

</details>

**Exercise 4.5.** Predict `T` for `by_ref("goblin")` and for
`by_value("goblin")`.

<details><summary>Answer</summary>

A string literal is an lvalue of type `const char[7]` (six letters and
the terminating zero). `by_ref` binds a reference to it and deduces
`T = const char[7]`; `by_value` decays it and deduces
`T = const char*`. The program checks both.

</details>

**Exercise 4.6.** Someone adds `template <typename T> T my_clamp(T, int,
int)` next to the course's template. Which one does `my_clamp(2.5, 0, 1)`
call? What happens with `my_clamp(5, 0, 1)`?

<details><summary>Answer</summary>

For `(2.5, 0, 1)` the original cannot deduce (`double` against `int`),
so only the new template is viable, with `T = double`. For `(5, 0, 1)`
both are viable with `T = int` and identical conversions, so partial
ordering (C++20 [temp.func.order]) must choose. It cannot: each template
accepts argument lists the other rejects (`(2.5, 0, 1)` against three
`std::string`s), so neither is more specialized, and GCC 13 and
Clang 18 both report the call as ambiguous.

</details>

### 4.1.3 Name Lookup in Templates

Inside a template some names mean the same thing for every `T` and some
cannot be resolved until `T` is known. The compiler treats them
differently, and the difference explains a family of puzzling errors.

#### Two-Phase Lookup

A name in a template is *dependent* if its meaning depends on a template
parameter (C++20 [temp.dep]): `t.size()`, `T::value_type`, or a call
such as `label(t)` whose argument has a dependent type. Every other name
is *non-dependent*. The compiler processes a template in two phases.
At the definition it parses the template and looks up and binds every
non-dependent name (C++20 [temp.nondep]); at instantiation, when `T` is
known, it looks up the dependent names. A non-dependent call is
therefore bound to whatever is visible where the template is written,
and later declarations cannot change it.

The analogy is a form letter. The fixed text ("Dear customer, your order
has shipped") is printed when the form is designed. The blanks
("customer name") are filled in for each letter. Changing the
company's address after the forms were printed changes no letter
already in the stack.

**Example 4.7** (Two-phase lookup). The program declares `g(double)`,
then a template that calls `g(1)`, then `g(int)`:

```cpp
static const char* g(double) { return "g(double)"; }
template <typename T> const char* call_g(T) { return g(1); }
static const char* g(int) { return "g(int)"; }
```

```text
--- Example 4.7: Two-phase lookup
g(1) called directly      -> g(int)
g(1) inside call_g<int>   -> g(double)
```

The argument `1` does not depend on `T`, so `g(1)` was bound at the
definition, when only `g(double)` existed. A direct call written after
both declarations sees both and picks the exact match `g(int)`. Older
compilers (MSVC before its `/permissive-` mode) parsed templates only
at instantiation and would print `g(int)` twice; GCC and Clang follow
the standard.

#### Dependent Names, ADL and typename

A dependent unqualified call such as `label(t)` is resolved at
instantiation, but not by a fresh ordinary lookup. The candidates are
those found by ordinary lookup from the *definition*, plus those found
by *argument-dependent lookup* (ADL, C++20 [basic.lookup.argdep]) in the
namespaces associated with the argument types, from both the definition
and the point of instantiation (C++20 [temp.dep.candidate]). ADL is what
lets a template call a function declared later, next to the type it
works on. The rule is easy to state wrongly as "dependent names are
looked up at instantiation": a plain global function declared after the
template is *not* found for an `int` argument, because `int` has no
associated namespace.

```cpp
template <typename T> const char* describe_dep(const T& t) { return label(t); }
const char* label(int);        // declared too late for describe_dep<int>
describe_dep(3);               // error: 'label' was not declared in this scope, and no declarations
                               // were found by argument-dependent lookup at the point of instantiation
```

A second dependent-name rule concerns types. In `T::value_type* p;` the
compiler cannot know, before `T` is known, whether `T::value_type` is a
type (making this a pointer declaration) or a static data member
(making it a multiplication). C++20 [temp.res] settles it: a dependent
qualified name is assumed not to name a type unless it is preceded by
`typename`. C++20 relaxed the rule where only a type can appear, such as
a return type, but inside a function body it is still needed.

**Example 4.8** (Dependent names: ADL and typename). `describe_dep` is
defined before namespace `game` and its `label(const Tile&)` exist; ADL
finds `label` through the argument's namespace. `first_or` uses
`typename C::value_type` to name the element type of any container:

```cpp
template <typename C>
typename C::value_type first_or(const C& c, typename C::value_type fallback)
{
    return c.empty() ? fallback : *c.begin();
}
```

```text
--- Example 4.8: Dependent names: ADL and typename
describe_dep(Tile)         -> game::label(Tile)
first_or({40, 25}, -1)     -> 40
first_or({}, -1)           -> -1
```

ADL is the same mechanism that lets `std::cout << v` find the
`operator<<` for `Vec2`: the operator is looked up in the namespace of
its operands. A library that wants users to customize it, such as
`std::swap` or `std::ranges::begin`, relies on it.

#### Exercises

**Exercise 4.7.** A header defines
`template <typename T> void log_value(T v) { print(v); }`, and a later
source file declares `void print(int);` at global scope before calling
`log_value(3)`. The build fails. Explain, and give the fix.

<details><summary>Answer</summary>

`print(v)` is dependent, so the candidates are those found by ordinary
lookup at the template's definition (none) plus those found by ADL for
`int` (none: a fundamental type has no associated namespace). Declare
`print(int)` before the template, or, for a user type, declare `print`
in that type's namespace so ADL finds it.

</details>

**Exercise 4.8.** Why does `T::iterator it = c.begin();` inside a
template fail to compile, and what is the corrected line?

<details><summary>Answer</summary>

`T::iterator` is a dependent qualified name, which is assumed not to be
a type, so the declaration does not parse. Write
`typename T::iterator it = c.begin();`, or simply `auto it = c.begin();`.

</details>

## 4.2 Class Templates: The Grid

A class can be a template too. The engine's most reused class template
is `Grid<T>`, the 2D array behind the tilemap, the renderer's
framebuffer and the A* cost map. This sub chapter reads it line by
line, measures why it stores one flat vector, and then shows what the
compiler instantiates, when, and how a template can be specialized for
a particular argument.

### 4.2.1 Grid: One Flat Vector

`Grid<T>` is a thin wrapper around `std::vector<T>` that adds 2D
coordinates and a bounds test. Its design choices are the subject of
this section.

#### A Class Template

```cpp
template <typename T>
class Grid {
public:
    Grid(int width, int height, T fill = T{})
        : width_(width), height_(height),
          cells_(static_cast<std::size_t>(width) * static_cast<std::size_t>(height), fill)
    {
    }

    T& at(int x, int y)
    {
        return cells_[static_cast<std::size_t>(y) * static_cast<std::size_t>(width_)
                      + static_cast<std::size_t>(x)];
    }
    const T& at(int x, int y) const { /* same index */ }
    bool in_bounds(int x, int y) const
    {
        return x >= 0 && x < width_ && y >= 0 && y < height_;
    }
    int width() const { return width_; }
    int height() const { return height_; }

private:
    int width_;
    int height_;
    std::vector<T> cells_;
};
```

`Grid` alone is not a type; `Grid<char>` is. The default argument
`T fill = T{}` *value-initializes* a `T`: zero for `int` and `char`, the
empty string for `std::string`. The member initializer builds `cells_`
with `vector(n, value)`, which allocates once and copies `fill` into all
`n` cells; the casts to `std::size_t` keep a large `width * height` from
overflowing `int`, which would be undefined. `Grid` declares no
destructor, copy or move: the vector manages the memory, which is the
*rule of zero* of [§2.4.1](02-classes-raii.md#241-ownership-and-copying)
applied to a template.

**Example 4.9** (The course's templates and STL tour). The program
calls the course's `demo_templates_and_stl` unchanged:

```text
--- Example 4.9: The course's templates and STL tour
my_clamp(15, 0, 10)       = 10
my_clamp(3.7f, 0.f, 1.f)  = 1
tilemap (6x3):
  ......
  ..##..
  ......
draw order   : background(0) tree(3) player(5) ui_healthbar(10)
texture_ids["slime.png"] = 3
first sprite above layer 4: player
total damage dealt: 54
```

The tilemap is a `Grid<char>` of 6 columns and 3 rows, filled with
`'.'`, with two wall tiles written through `at(2, 1)` and `at(3, 1)`.
The rest of the output is the STL tour, which
[§4.3](04-templates-stl.md#43-the-standard-library-in-engine-terms)
takes apart line by line.

#### Row-Major Storage

Cell (x, y) lives at index `y * width + x`. Rows are stored one after
another, so moving one step in `x` moves one element in memory and
moving one step in `y` moves `width` elements. This is the *row-major*
layout of C's two-dimensional arrays (the C book, §4.1.2), with the
width known at run time.

The alternative, `std::vector<std::vector<char>>`, indexes as
`rows[y][x]`, but each row is a separate heap block: one allocation per
row plus one for the outer vector, rows scattered through memory, and
two pointers followed per access. A flat vector is one block with
neighbouring rows adjacent, which is what the cache wants when a loop
walks the grid ([§7.1.1](07-memory-performance.md#711-caches-and-cache-lines)). The analogy is a bound book
against a folder of loose pages: the same text, but one binding, and the
pages in order.

**Example 4.10** (Counting allocations: flat against nested). The
program counts heap allocations by replacing the global `operator new`,
which the standard permits (C++20 [replacement.functions]); every
allocation of the default `std::allocator` goes through it. It also
measures distances between cell addresses:

```text
--- Example 4.10: Counting allocations: flat against nested
Grid<char>(6, 3)            : 1 allocation
vector<vector<char>>(3, row): 5 allocations (1 temporary row + 1 outer + 3 rows)
&at(1,0) - &at(0,0) = 1, &at(0,1) - &at(0,0) = 6, &at(0,1) - &at(5,0) = 1
```

The flat grid allocates once. The nested one allocates five times: once
for the temporary row passed as the fill value, once for the outer
vector, and once for each of the three copies of the row; four blocks
stay live. The distances confirm the layout: one element per step in
`x`, `width` = 6 per step in `y`, and the last cell of row 0 sits
directly before the first cell of row 1.

#### Bounds and const Access

`at` has two overloads that differ only in `const`. The `const` one can
be called on a `const Grid` and returns `const T&`, so a function that
receives `const Grid<int>&` can read the map but not change it; overload
resolution picks it because the hidden object parameter is `const Grid&`
there and `Grid&` in the other. Like `std::vector::operator[]`, `at`
does not check bounds; the predicate `in_bounds` lets the caller test
first. The search of [§13.1.1](13-pathfinding-ai.md#1311-the-tile-grid-as-a-graph)
calls it for each neighbour of a cell, and the renderer of
[Chapter 12](12-renderer.md) uses it to clip drawing.

**Example 4.11** (in_bounds and the neighbours of a cell). On the
course's 10 × 6 pathfinding map, the program counts how many of each
cell's four neighbours lie inside the grid, through a `const Grid<int>&`:

```text
--- Example 4.11: in_bounds and the neighbours of a cell
neighbours inside a 10x6 grid: corner 2, edge 3, interior 4
sum over all 60 cells = 208 = 2 * (6*9 + 10*5)
```

The sum is checked against a count by hand. A grid of width w and
height h has `h(w − 1)` horizontal adjacencies and `w(h − 1)` vertical
ones, and each is counted once from each end, so the sum is
`2(6·9 + 10·5) = 208`. The program also asserts at compile time that
`view.at(0, 0)` has type `const int&` while `map.at(0, 0)` has type `int&`.

#### Exercises

**Exercise 4.9.** In a 6 × 3 `Grid`, what is the vector index of cell
(4, 2)? Which cell has index 13?

<details><summary>Answer</summary>

`2·6 + 4 = 16`. Index 13 is `x = 13 mod 6 = 1`, `y = 13 div 6 = 2`, so
cell (1, 2).

</details>

**Exercise 4.10.** A loop sums a large `Grid<float>`. Should the outer
loop run over `y` or over `x`? Explain in terms of memory.

<details><summary>Answer</summary>

Outer over `y`, inner over `x`. Then consecutive iterations read
consecutive addresses, and each 64-byte cache line delivers 16 floats
that are all used. With `x` outer, consecutive reads are `width` floats
apart, and for a wide grid each one touches a different cache line
(the C book, §4.4.1; [Chapter 7](07-memory-performance.md)).

</details>

### 4.2.2 Instantiation and Specialization

A class template raises questions a function template does not: which
members get compiled, what happens when one does not compile for a
given `T`, and how to give one argument a different implementation.

#### Instantiation Is Lazy

Naming `Grid<char>` instantiates the class's *declaration*: its data
members and member function declarations, enough to know its size and
interface. Member function *definitions* and default arguments are
instantiated only if used (C++20 [temp.inst]). This is deliberate: a
`std::vector` of a move-only type works as long as no one calls its
copy constructor. The same rule lets `Grid<std::unique_ptr<int>>` exist
as a type although its constructor cannot compile, since
`vector(n, fill)` copies `fill`. The error appears only when the
constructor is called, deep inside the vector.

Lazy instantiation has a side effect that surprises people. A type
trait such as `std::is_constructible_v` asks only whether the
*declaration* is usable. It never instantiates the body, so it answers
"yes" for a constructor whose body would fail. Traits report what the
signature promises, not what the body can deliver.

**Example 4.12** (Instantiation is lazy, and traits can be fooled):

```text
--- Example 4.12: Instantiation is lazy, and traits can be fooled
sizeof(Grid<char>) = 32, sizeof(Grid<unique_ptr<int>>) = 32
is_constructible_v<Grid<unique_ptr<int>>, int, int> = true
is_copy_constructible_v<vector<unique_ptr<int>>>   = true
```

Both grids are two `int`s and a 24-byte `std::vector` (three pointers
in libstdc++): the size never depends on `T`, because the cells live on
the heap. Both traits answer `true`, and both are wrong in practice:
`Grid<std::unique_ptr<int>>(3, 3)` does not compile, and neither does
copying a `std::vector<std::unique_ptr<int>>`. The standard library's
copy constructor is not constrained on the element type, so the trait
sees a declared, non-deleted copy constructor. [§4.4.1](04-templates-stl.md#441-constraining-templates)
repairs `Grid` with a constraint, after which the trait answers `false`.

#### Specialization

A template can be given a separate definition for particular arguments.
An *explicit* (full) *specialization* (C++20 [temp.expl.spec]),
`template <> struct X<bool> { … };`, replaces the template for one
argument list. A *partial specialization* (C++20 [temp.class.spec],
for class and variable templates only) replaces it for a family, for
example all `Grid<T>`:

```cpp
template <typename T> struct is_grid : std::false_type {};
template <typename T> struct is_grid<Grid<T>> : std::true_type {};
```

The compiler chooses the most specialized definition that matches; the
traits of `<type_traits>` are built this way. The best-known
specialization in the standard library is `std::vector<bool>`
(C++20 [vector.bool]), which stores one bit per element. A bit has no
address, so its `operator[]` returns a proxy object instead of `bool&`,
which breaks generic code: `Grid<bool>::at` returns `T&`, and binding
`bool&` to the temporary proxy does not compile. The engine stores flags
as `Grid<char>` or `Grid<std::uint8_t>`.

**Example 4.13** (Specializations: is_grid and vector<bool>):

```text
--- Example 4.13: Specializations: is_grid and vector<bool>
is_grid_v<Grid<int>> = 1, is_grid_v<std::vector<int>> = 0
vector<bool>::reference is bool&: no
vector<bool>(1).capacity() = 64 bits
```

The partial specialization matches every `Grid`, and nothing else.
libstdc++ stores `vector<bool>` in 64-bit words, so a vector of one
flag already has room for 64.

#### Non-Type Template Parameters

A template parameter can also be a value (C++20 [temp.param]): an
integer or enumerator, a pointer, and, new in C++20, a floating-point
value or an object of a *structural* class type (a literal class whose
members are all public). The value becomes part of the
type, so it must be a constant expression. `std::array<T, N>` is the
standard example, and the `ObjectPool<T, Capacity>` of
[§7.2.3](07-memory-performance.md#723-the-object-pool) another. A
grid whose size is fixed at compile time can store its cells inline,
with no heap allocation at all:

```cpp
template <typename T, int W, int H>
struct FixedGrid {
    std::array<T, static_cast<std::size_t>(W) * static_cast<std::size_t>(H)> cells{};
    T& at(int x, int y) { return cells[static_cast<std::size_t>(y * W + x)]; }
};
```

**Example 4.14** (The size as a template argument):

```text
--- Example 4.14: The size as a template argument
sizeof(FixedGrid<char, 6, 3>) = 18, sizeof(FixedGrid<int, 10, 6>) = 240
FixedGrid<char,6,3> and FixedGrid<char,3,6> are different types: yes
heap allocations to create one: 0
```

The object is exactly its cells, 6 · 3 = 18 bytes and
10 · 6 · 4 = 240 bytes, with no width fields, because the dimensions
live in the type. The trade-off against `Grid<T>` is the same as that
between a C array and `malloc` (the C book, §4.3): a fixed size gives
inline storage, constant folding of `y * W + x` and no allocation, at
the cost of one instantiation per size and no resizing.

#### Exercises

**Exercise 4.11.** Constrain `Grid<T>` so that
`Grid<std::unique_ptr<int>>` fails with a clear message, and say which
member would otherwise fail to compile.

<details><summary>Answer</summary>

Add `requires std::copy_constructible<T>` after the template parameter
list (or on the constructor). Without it, the constructor fails: its
member initializer `cells_(n, fill)` copies `fill` into every cell.
Example 4.22 checks both forms.

</details>

**Exercise 4.12.** Why does `Grid<bool> flags(8, 8, false);` compile,
while `flags.at(1, 1) = true;` does not?

<details><summary>Answer</summary>

The constructor only fills a `std::vector<bool>`, which works. `at` is
instantiated when it is called, and its body binds `bool&` to the proxy
`vector<bool>::reference` that `operator[]` returns, a temporary; a
non-`const` lvalue reference cannot bind to it. Lazy instantiation hides
the error until the first call.

</details>

**Exercise 4.13.** What is `sizeof(FixedGrid<int, 10, 6>)` compared
with `sizeof(Grid<int>)` for the same map, and where do the cells of each
live?

<details><summary>Answer</summary>

240 bytes against 32: the `FixedGrid` object contains its 60 cells, while
the `Grid` object holds two `int`s and a vector whose 240 bytes of cells
are on the heap.

</details>

## 4.3 The Standard Library in Engine Terms

The standard library supplies containers, which own elements;
iterators, which designate positions in them; algorithms, which work on
ranges of iterators; and function objects, which customize algorithms.
The design separates the three, so `N` containers and `M` algorithms
need `N + M` pieces of code, not `N · M`. This sub chapter covers the
parts an engine uses every frame and what each one costs.

### 4.3.1 Containers

Two containers carry most of an engine's data: `std::vector` for
sequences and `std::unordered_map` for lookups by key.

#### vector: Growth and Invalidation

`std::vector<T>` is a growable array: a pointer to a heap block, a size
and a *capacity*, the number of elements the block can hold. When
`push_back` finds the block full, it allocates a larger one, moves the
elements across (copying them instead if the move constructor is not
`noexcept`, [§6.2.3](06-move-semantics.md#623-noexcept-and-the-containers))
and frees the old one. With doubling, filling a vector to `n` elements
moves `1 + 2 + 4 + …` elements, fewer than `2n` in all, so each
`push_back` costs a constant on average: *amortized O(1)* (C++20 [vector.overview]). The
factor is unspecified: libstdc++ and libc++ double, MSVC grows by 1.5.

A reallocation moves the elements, so every pointer, reference and
iterator into the vector becomes invalid. Using one afterwards is
undefined, and it is one of the classic engine bugs: a system keeps an
`Enemy&` from `enemies[i]`, another system spawns an enemy, and the
reference now points into freed memory.

```cpp
Enemy& target = enemies[0];
enemies.push_back(spawn());   // may reallocate
target.hp -= 10;              // undefined if it did: use an index instead
```

**Example 4.15** (How a vector grows). The program pushes 1000 `int`s
and records each new capacity, then repeats with `reserve`:

```text
--- Example 4.15: How a vector grows
capacities: 1 2 4 8 16 32 64 128 256 512 1024
11 allocations (10 of them reallocations) for 1000 push_backs; 1023 elements moved in total
with reserve(1000): 1 allocation
```

The capacities double from 1 to 1024, which is 11 allocations, 10 of them
reallocations that move elements, and the moved elements sum to `1 + 2 + … + 512 = 2¹⁰ − 1 = 1023`, fewer than
two per element. When the final size is known, as for a particle buffer
of fixed maximum size, `reserve` allocates once and nothing ever moves.

#### unordered_map: The Asset Registry

`std::unordered_map<K, V>` is a hash table with separate chaining, the
structure of the C book, §8.4.3: an array of *buckets*, each holding a
list of the entries whose key hashes there. The standard keeps the
*load factor* (entries per bucket) at or below `max_load_factor()`,
1.0 by default, by rehashing into more buckets as it fills
(C++20 [unord.req]; the default 1.0 is in [unord.map.cnstr]). Lookup, insertion and removal are O(1) on average,
the shape of every asset registry: a texture name goes in and a texture
id comes out.

The trap is `operator[]`. On a missing key it does not fail: it inserts
the key with a value-initialized value and returns a reference to it
(C++20 [unord.map.elem]). That is convenient for counting
(`++counts[word]`), but it makes a lookup of a misspelt name silently
grow the registry and return id 0. For that reason `operator[]` is not
available on a `const` map. For lookups, use `find` (returns `end()` on
a miss), `contains` (C++20) or `at` (throws `std::out_of_range`).

**Example 4.16** (The asset registry and operator[]). Starting from the
course's three textures:

```text
--- Example 4.16: The asset registry and operator[]
size 3; contains("missing.png") = false; find == end: yes
at("missing.png") throws std::out_of_range
operator[]("missing.png") returns 0, and size is now 4
load factor <= max_load_factor (1.0): yes
```

Three lookups leave the map alone; the fourth inserts a fourth entry.
The course's `texture_ids["slime.png"]` is safe only because the key
exists.

#### Exercises

**Exercise 4.14.** On libstdc++, how many allocations does a vector
perform while 100 elements are pushed into it one at a time, and what is
its final capacity?

<details><summary>Answer</summary>

Capacities 1, 2, 4, …, 128: 8 allocations (7 of them reallocations),
final capacity 128.

</details>

**Exercise 4.15.** Find the bug:
`const Sprite* p = &sprites.back(); sprites.push_back(s); draw(*p);`

<details><summary>Answer</summary>

If `push_back` reallocates, `p` points into the freed block and `*p` is
undefined. Store an index (`sprites.size() - 1`) or call `reserve`
first so that no reallocation can happen.

</details>

**Exercise 4.16.** Why does `int lookup(const std::unordered_map<std::string,
int>& m) { return m["hero.png"]; }` not compile?

<details><summary>Answer</summary>

`operator[]` may insert, so it is a non-`const` member function and
cannot be called on a `const` map. Use `m.at("hero.png")` or `find`.

</details>

### 4.3.2 Iterators and Algorithms

Algorithms do not take containers; they take *ranges*, described by
iterators. This decoupling is what lets one `std::sort` serve every
container that can supply the right kind of iterator.

#### Iterators Generalize Pointers

An *iterator* designates a position in a sequence and supports a subset
of pointer operations: `*it`, `++it`, `==`. A *range* is a half-open
pair `[first, last)`, as in the pointer loops of the C book, §5.2.2:
`last` is one past the end and never dereferenced. Iterators come in
categories (C++20 [iterator.concepts]): a `std::list` iterator can only
step (*bidirectional*), while a `std::vector` iterator can jump by `n` in
O(1) and is *contiguous*, a pointer in all but name. `std::accumulate`
needs only *input* iterators; `std::sort` needs *random-access* ones.

`std::accumulate(first, last, init)` (C++20 [accumulate]) folds a range
with `+`, starting from `init`. Its accumulator has the type of `init`,
not of the elements, which leads to a common bug.

**Example 4.17** (Iterators, ranges and accumulate). The damage log is
summed with the algorithm, with a raw pointer loop over `data()`, and
with the algorithm over a `std::list` copy; then three halves are summed
with integer and floating-point initial values:

```text
--- Example 4.17: Iterators, ranges and accumulate
damage total: accumulate 54, pointer loop 54, list 54
accumulate({0.5, 0.5, 0.5}, 0)   = 0
accumulate({0.5, 0.5, 0.5}, 0.0) = 1.5
```

The same algorithm runs over a vector and a linked list, and both agree
with the pointer loop. With `init = 0` the accumulator is an `int`:
`0 + 0.5` is computed in `double` and truncated back to `0` at each
step, so the sum is 0. Writing `0.0` makes it 1.5.

#### Sorting the Draw List

A 2D renderer draws back to front: background first, user interface
last. The course sorts its draw list by layer with `std::sort` and a
*lambda*, an inline function object (see
[§4.3.3](04-templates-stl.md#433-lambdas-and-function-objects)):

```cpp
std::sort(draw_list.begin(), draw_list.end(),
          [](const SpriteInfo& a, const SpriteInfo& b) {
              return a.layer < b.layer;
          });
```

The comparator must be a *strict weak ordering* (C++20 [alg.sorting]):
irreflexive (`comp(a, a)` is false), transitive, and with transitive
equivalence. `a.layer <= b.layer` violates the first rule, and passing
it is undefined. The standard requires O(n log n) comparisons (libstdc++
uses introsort), and `std::sort` is *not stable*: equal elements may be
reordered, so sprites on one layer could flicker between frames, and a
renderer that cares uses `std::stable_sort` (the C book, §9.3.2). C++20's
`std::ranges::sort` takes the container itself and a *projection*, the
member to compare by. Against `qsort` (the C book, §9.4.1), `std::sort`
has the decisive advantage that the comparator's type is a template
argument: the compiler sees its body and inlines it.

**Example 4.18** (Sorting the draw list):

```text
--- Example 4.18: Sorting the draw list
std::sort        : background(0) tree(3) player(5) ui_healthbar(10)
std::ranges::sort: background(0) tree(3) player(5) ui_healthbar(10)
stable_sort ties : grass(0) bush(0) rock(3) tree(3)
```

`std::ranges::sort(draw_list, {}, &SpriteInfo::layer)` gives the same
order with less code. The tie test sorts
`grass(0) rock(3) tree(3) bush(0)`; `stable_sort` keeps `grass` before
`bush` and `rock` before `tree`, as in the input.

#### Searching and Removing

`std::find_if` returns an iterator to the first element that satisfies a
predicate, or `last` if none does; the caller must compare with `end()`
before dereferencing. Removing is subtler. An algorithm sees only
iterators, not the container, so it cannot change the container's size.
`std::remove` therefore shifts the kept elements to the front and returns
the new logical end; the elements after it are valid but unspecified,
and the container is the same size. The classic idiom erases that tail:
`v.erase(std::remove(v.begin(), v.end(), 0), v.end())`. C++20 wraps the
idiom as `std::erase` and `std::erase_if` (C++20 [vector.erasure]).

**Example 4.19** (find_if, remove and erase_if). A sorted draw list is
searched, and a list of enemy hit points is cleaned of the dead:

```text
--- Example 4.19: find_if, remove and erase_if
first sprite above layer 4: player (index 2)
first sprite above layer 99: end()
after std::remove: size 6, kept 3: 30 12 7
std::erase_if: erased 3, size 3: 30 12 7
```

`std::remove` kept the three survivors in order but left the size at 6.
`std::erase_if` does the whole job and returns the number erased.

#### Exercises

**Exercise 4.17.** A programmer sorts enemies by distance with the
comparator `[](auto& a, auto& b) { return a.dist <= b.dist; }`. It works
in testing and crashes in production. Explain.

<details><summary>Answer</summary>

`<=` is not irreflexive: `comp(a, a)` is true, so it is not a strict
weak ordering, and calling `std::sort` with it is undefined. With many
equal distances the unguarded inner loop of the libstdc++ introsort can
run past the end of the range. Use `<`.

</details>

**Exercise 4.18.** What does
`std::accumulate(hits.begin(), hits.end(), 0)` return when `hits` holds
four `float`s equal to 2.5?

<details><summary>Answer</summary>

8, not 10. The accumulator is an `int`: 2, 4, 6, 8 after each truncated
step. With `0.0f` it returns 10.

</details>

**Exercise 4.19.** Using `std::count_if`, count the sprites in the
course's draw list whose layer is above 4.

<details><summary>Answer</summary>

`std::count_if(dl.begin(), dl.end(), [](const SpriteInfo& s) { return
s.layer > 4; })` returns 2 (`player` and `ui_healthbar`).

</details>

### 4.3.3 Lambdas and Function Objects

The comparators and predicates of the last section were lambdas. This
section shows what a lambda is, and why passing it to a template costs
nothing while storing it in `std::function` costs something.

#### Closures Are Objects

A *lambda expression* creates an object of a unique, unnamed class type,
the *closure type* (C++20 [expr.prim.lambda.closure]). The class has an
`operator()` whose body is the lambda's body, and one data member per
variable *captured by copy*. `[hp, dt](float s) { return hp - s * dt; }`
is shorthand for a struct with members `hp` and `dt` and a `const`
call operator, the struct `DamageOverTime` the program writes by hand. A
capture by reference, `[&hp]`, stores a way to reach `hp`; GCC stores a
pointer, although the standard leaves the representation unspecified
(C++20 [expr.prim.lambda.capture]). A lambda that captures nothing has
no state, and it converts to an ordinary function pointer, so it can be
passed to C's `qsort`.

The analogy is a packed lunch. A capture by copy packs the sandwich into
the box; a capture by reference packs a note saying where the fridge is.
The note is lighter, but if the fridge is gone when you open the box,
you have nothing. A lambda that captures a local variable by reference
and outlives the function returns exactly such a note: a dangling
reference.

**Example 4.20** (A lambda is an object):

```text
--- Example 4.20: A lambda is an object
sizeof: [] 1, [hp, dt] 8, [&hp] 8, struct DamageOverTime 8
by_val(10) = 95, by_hand(10) = 95
after hp = 40: by_val(0) = 100, by_ref() = 40
```

The captureless closure is an empty class, which C++ gives size 1. The
value capture is an `int` and a `float`, 8 bytes like the hand-written
struct, and computes `100 − 10 · 0.5 = 95`. After `hp` changes, the copy
still holds 100 while the reference sees 40.

#### Templates Against std::function

There are two ways to accept "any callable". A template parameter,
`template <typename F> void apply(F f)`, instantiates `apply` for the
exact closure type, so `f(x)` is a direct call that inlines.
`std::function<int(int)>` (C++20 [func.wrap.func]) is one class that
holds any callable with a matching signature. It hides the type, *type
erasure*, behind an indirect call, the pattern of the C book's `void *`
callbacks (the C book, §12.4.2) packaged safely, and it allocates when the closure is
too large for its internal buffer. Every lambda expression has its own
closure type, so a template is instantiated per lambda while
`std::function` is one type for all. Engines use templates in inner loops
and `std::function` for stored callbacks such as the event bus of
[§10.1.2](10-events-input.md#1012-type-erasure-with-stdfunction).

**Example 4.21** (Templates against std::function). The same lambda is
called through a template and through `std::function`; then two
closures of 16 and 24 bytes are stored in `std::function` while the
program counts allocations:

```text
--- Example 4.21: Templates against std::function
apply_twice(add3, 1) = 7, through std::function = 7
two identical lambdas have the same type: no
sizeof(std::function<int(int)>) = 32
std::function heap allocations: 16-byte closure 0, 24-byte closure 1
```

In libstdc++ a `std::function` is 32 bytes: a 16-byte buffer and two
function pointers (the invoker and the manager that copies and
destroys). A closure of four `int`s fits in the buffer; one more `long`
and it goes to the heap. [§5.3.1](05-polymorphism.md#531-load-load-indirect-branch)
costs such an indirect call, and
[§5.4.2](05-polymorphism.md#542-static-polymorphism-and-data-oriented-layout)
sets templates against virtual dispatch.

#### Exercises

**Exercise 4.20.** Predict `sizeof` of a lambda that captures a
`double` and a `char` by copy.

<details><summary>Answer</summary>

16 on x86-64: 8 for the `double`, 1 for the `char`, 7 bytes of padding
so that the size is a multiple of the 8-byte alignment, as in a struct.

</details>

**Exercise 4.21.** Find the bug:
`std::function<int()> make_counter() { int n = 0; return [&n] { return ++n; }; }`

<details><summary>Answer</summary>

The closure captures `n` by reference, and `n` is destroyed when
`make_counter` returns; calling the returned function uses a dangling
reference, which is undefined. Capture by copy and make the lambda
mutable: `[n]() mutable { return ++n; }`.

</details>

## 4.4 Concepts

A template is *structurally typed*: it accepts any type for which its
body compiles. Until C++20 that requirement was written nowhere except
in the body, and a wrong type produced an error from deep inside the
instantiation. A *concept* is a named compile-time predicate on types
that states the requirement in the template's signature. This sub
chapter shows how to write one, how the compiler checks it, and how it
orders overloads by subsumption.

### 4.4.1 Constraining Templates

Constraints move the error from the body to the call, and they make
traits such as `std::is_constructible` tell the truth.

#### Requirements Made Explicit

A constrained template names a concept in place of `typename`, or adds
a *requires-clause* (C++20 [temp.pre]). The standard library defines
the common concepts in `<concepts>`: `std::totally_ordered<T>`
requires `<`, `>`, `<=`, `>=`, `==` and `!=`; `std::copy_constructible<T>`
requires copying. Applied to the clamp and the grid:

```cpp
template <std::totally_ordered T>
T clamp_c(T value, T lo, T hi);

template <typename T>
class CheckedGrid {
public:
    CheckedGrid(int w, int h, T fill = T{}) requires std::copy_constructible<T>;
};
```

The compiler checks a constraint before it instantiates anything. If
the constraint is not satisfied, the template is not a candidate. A call
`clamp_c(Vec2{}, Vec2{}, Vec2{})` now fails at the call site, with a
note that `std::totally_ordered<Vec2>` is not satisfied, instead of an
error in the body. Because the rejection happens before anything is
instantiated, traits and other concepts see it too. The analogy is a sign on a club's door
listing the dress code: guests are turned away at the door, not halfway
through dinner.

**Example 4.22** (Constraints stated in the signature). The concept
`Clampable<T>` asks whether `clamp_c(v, v, v)` is a valid expression.
`StrictGrid` puts the constraint on the class itself:

```text
--- Example 4.22: Constraints stated in the signature
Clampable<int> = 1, Clampable<std::string> = 1, Clampable<Vec2> = 0
is_constructible_v<CheckedGrid<unique_ptr<int>>, int, int> = false
StrictGrid<int> valid: 1, StrictGrid<unique_ptr<int>> valid: 0
```

Strings are totally ordered (lexicographically), vectors in the plane
are not. With its constructor constrained, `CheckedGrid` makes the trait
of Example 4.12 answer `false`. A constraint on the class goes further:
the type `StrictGrid<std::unique_ptr<int>>` cannot even be named, and a
type-requirement `requires { typename StrictGrid<T>; }` reports it as
invalid.

#### Requires-Expressions and the VectorSpace Concept

A *requires-expression* (C++20 [expr.prim.req]) lists expressions that
must be valid, optionally with a constraint on each result type:

```cpp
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
```

The parameters `a`, `b`, `s` are never created; they exist only to write
the expressions. `{ a + b } -> std::same_as<V>` means that `a + b` must
compile and its type must satisfy `std::same_as<…, V>`. A math library
is the natural place for concepts, because its algorithms require
algebraic structures: `lerp` needs a vector space, a norm needs an inner
product, and the quaternion `slerp` of
[§3.4.3](03-game-math.md#343-interpolating-rotations) needs a group action.
Constraining each algorithm by its structure documents the mathematics
and rejects nonsense: `std::string` has `+` but neither `-` nor scaling,
so `lerp` of two strings fails at the call site.

```cpp
template <VectorSpace V>
constexpr V lerp(V a, V b, double t) { return a + (b - a) * t; }
```

Because `lerp` is `constexpr` (C++20 [dcl.constexpr]), for `double` the
compiler can evaluate it during compilation, and
`static_assert(lerp(0.0, 10.0, 0.25) == 2.5)` is checked before the
program exists.

**Example 4.23** (The VectorSpace concept and lerp). The course's `Vec2`
(two `float`s, with the free operators of
[§3.1.2](03-game-math.md#312-operator-overloading)) satisfies the
concept without any change:

```text
--- Example 4.23: The VectorSpace concept and lerp
lerp<Vec2>((0,0), (10,20), 0.25) = (2.5, 5)
lerp<double>(0, 10, 0.25) = 2.5, computed by the compiler
VectorSpace: double 1, Vec2 1, std::string 0, int 0
```

`(0, 0) + ((10, 20) − (0, 0)) · 0.25 = (2.5, 5)`. `Vec2`'s
`operator*(Vec2, float)` accepts the `double` scale by an implicit
conversion, which is allowed because the requirement only asks that
`a * s` be valid. `int` fails for a subtler reason: `a * s` with `s` a
`double` has type `double`, not `int`, so `std::same_as<int>` rejects it.

#### Structural, Not Nominal

C++ concepts are *structural*: a type satisfies a concept if the
expressions are valid, whatever its author intended. Rust traits and
Java interfaces are *nominal*: a type qualifies only if its author says
so (`impl VectorSpace for Color`). Structural matching lets existing
types such as `std::complex<double>` satisfy new concepts unedited; its
weakness is accidental satisfaction by operators with the wrong meaning.
A concept checks syntax only; *semantic* requirements, such as the
vector-space axioms or the strict weak ordering of
[§4.3.2](04-templates-stl.md#432-iterators-and-algorithms), remain the
programmer's promise. Where opt-in matters, a library adds a variable
template that types must specialize, as the standard does with
`std::ranges::enable_borrowed_range`.

**Example 4.24** (Structural satisfaction). A `Color` with `+`, `-` and
scaling is a vector space by structure; `DeclaredVectorSpace` also
requires an explicit `enable_vector_space<Color> = true`:

```text
--- Example 4.24: Structural satisfaction
VectorSpace<Color> = 1, InnerProductSpace<Color> = 0, VectorSpace<complex<double>> = 1
lerp(red, blue, 0.5) = (0.5, 0, 0.5)
DeclaredVectorSpace: Color 1, Vec2 0
```

Blending red and blue halfway gives purple, so `lerp` is useful for
colours, a happy accident of structure. `Vec2` satisfies the structural
concept but not the nominal one, because nobody opted it in.

#### Exercises

**Exercise 4.22.** A quaternion type `Quat` has `+`, `-` and
multiplication by a `double`, all returning `Quat`. Is it a
`VectorSpace`? Is `lerp` of two unit quaternions a rotation?

<details><summary>Answer</summary>

Yes: the quaternions form the vector space ℝ⁴. But the result of `lerp`
leaves the unit sphere: `lerp(1, i, 0.5) = (1 + i)/2`, whose norm is
`1/√2 ≈ 0.7071`, so it is not a rotation. That is why `nlerp`
normalizes the result ([§3.4.3](03-game-math.md#343-interpolating-rotations)).

</details>

**Exercise 4.23.** Is `VectorSpace<int>` satisfied? Is
`VectorSpace<float>`?

<details><summary>Answer</summary>

`int`: no, because `a * s` with `s` a `double` has type `double`.
`float`: no, for the same reason. Among the arithmetic types only
`double` and `long double` satisfy it: the scalar was fixed as
`double`, and the product has the wider of the two types.

</details>

**Exercise 4.24.** `Clampable<const char*>` is true. Does that make
`clamp_c("zombie", "goblin", "orc")` correct?

<details><summary>Answer</summary>

No. Pointers have all six comparison operators, so
`std::totally_ordered` is satisfied syntactically, but `<` on pointers
to different string literals compares addresses and has an unspecified
result (C++20 [expr.rel]). The concept checked syntax, not meaning; the
non-template `strcmp` overload of Example 4.6 is the correct tool.

</details>

### 4.4.2 Subsumption and Overload Ordering

When two constrained templates both accept an argument, the compiler
picks the one whose constraints are stricter, as long as it can prove
that they are stricter. How it proves this decides how concepts must be
written.

#### Partial Ordering by Constraints

The compiler reduces each constraint to a *normal form*
(C++20 [temp.constr.normal]): it expands every concept name into its
definition until only *atomic constraints*, joined by `&&` and `||`,
remain. An atomic constraint is an expression that is not itself a
conjunction, disjunction or concept name: a requires-expression or a
type trait such as `std::is_trivially_copyable_v<V>`. For
`InnerProductSpace<V>` the normal form is

    VectorSpace's requires-expression  ∧  the dot requires-expression

A constraint P *subsumes* Q (C++20 [temp.constr.order]) if the normal
form of P implies that of Q, decided by matching atomic constraints, not
by understanding them. Here `InnerProductSpace<V>` contains every atom
of `VectorSpace<V>` and one more, so it subsumes `VectorSpace<V>`; the
overload constrained by it is *more constrained* and wins whenever both
are viable. Concepts thus build a hierarchy, the more capable overload
is chosen automatically, and no tag dispatch or `enable_if` is needed.
The standard library's iterator concepts work the same way:
`std::random_access_iterator` subsumes `std::bidirectional_iterator`.

```cpp
template <VectorSpace V>       GenericTag norm_kind(V);
template <InnerProductSpace V> EuclidTag  norm_kind(V);   // wins by subsumption
```

**Example 4.25** (Subsumption picks the more constrained overload):

```text
--- Example 4.25: Subsumption picks the more constrained overload
norm_kind(Vec2{}) -> InnerProductSpace overload
norm_kind(1.0)    -> VectorSpace overload
norm_kind(Color{}) -> VectorSpace overload
```

`Vec2` satisfies both constraints, and the more constrained overload
wins. `double` and `Color` have no `dot`, so only the `VectorSpace`
overload is viable for them. The program also checks the choice at
compile time: `static_assert(std::is_same_v<decltype(norm_kind(Vec2{})), EuclidTag>)`.

#### Atomic Constraints Are Compared by Identity

Two atomic constraints are *identical* only if they come from the same
expression at the same place in the source (C++20 [temp.constr.atomic]).
Two requires-expressions with the same text in two places are different
atoms; the compiler does not compare meanings, which is undecidable in
general. If `InnerProductSpace` copies the three requirements into its
own requires-expression instead of naming `VectorSpace<V>`, neither
constraint subsumes the other, and a call that satisfies both is
ambiguous. Hence the rule: build a concept from the concepts it refines,
by name. For the same reason `std::is_same_v<T, int>` does not subsume
`std::is_integral_v<T>`, although it implies it.

**Example 4.26** (A re-typed constraint is a different constraint).
`InnerProductSpaceCopy` re-types the requirements; `NormKind2Callable<V>`
asks whether `norm_kind2(v)` compiles, turning ambiguity into a
boolean:

```text
--- Example 4.26: A re-typed constraint is a different constraint
InnerProductSpaceCopy<Vec2> = 1
norm_kind2(Vec2{}) well-formed: 0 (ambiguous)
norm_kind2(1.0)    well-formed: 1 (only one candidate viable)
```

`Vec2` satisfies both constraints, so both overloads are viable, and
neither is more constrained: the call is ambiguous. For `double` only
one is viable, so there is nothing to order.

#### From enable_if to Concepts

Before C++20, libraries selected overloads with `std::enable_if`, which
exploits *SFINAE* ("substitution failure is not an error",
C++20 [temp.deduct]): a template whose signature fails to form during
deduction is silently dropped. The C++17 version of `norm_kind` needs a
hand-written trait and two mutually exclusive conditions, because SFINAE
can remove candidates but cannot rank them:

```cpp
template <typename V, std::enable_if_t<has_dot<V>::value, int> = 0>
const char* norm_kind17(V);
template <typename V, std::enable_if_t<!has_dot<V>::value, int> = 0>
const char* norm_kind17(V);
```

Adding a third level means editing every existing condition. With
concepts, a third overload constrained by
`InnerProductSpace<V> && std::is_trivially_copyable_v<V>` simply
subsumes the second. Inside one function, `if constexpr` on a concept
selects code without any overloads: the discarded branch is not
instantiated, so it may contain code that would not compile for that
type.

```cpp
template <VectorSpace V>
double length(V v)
{
    if constexpr (InnerProductSpace<V>) return std::sqrt(dot(v, v));
    else return v < 0 ? -v : v;
}
```

**Example 4.27** (enable_if, if constexpr and concepts):

```text
--- Example 4.27: enable_if, if constexpr and concepts
norm_kind17(Vec2{}) -> Euclidean (enable_if)
norm_kind17(1.0)    -> generic (enable_if)
length(Vec2{3, 4}) = 5, length(-2.5) = 2.5
```

The `enable_if` version gives the same choices as Example 4.25 with more
machinery. `length` returns `√(3² + 4²) = 5` for the vector and `|x|`
for the scalar; for `Vec2` the `else` branch, which compares a vector
with 0, is discarded and never compiled.

| Technique | Rejects bad types | Ranks overloads | Error message |
|---|---|---|---|
| Unconstrained template | in the body | no | deep in the instantiation |
| `enable_if` / SFINAE | at the signature | no (needs exclusive conditions) | "no matching function" |
| Concepts | at the signature | yes, by subsumption | names the unsatisfied requirement |

#### Exercises

**Exercise 4.25.** Why does subsumption fail if `InnerProductSpace` is
written with its own copy of the `a + b` requirement instead of naming
`VectorSpace<V>`?

<details><summary>Answer</summary>

Subsumption compares atomic constraints by identity, meaning the same
expression at the same place in the source, not by meaning. A re-typed
copy is a different atomic constraint, so neither overload's constraint
subsumes the other's, and a call that satisfies both is ambiguous
(Example 4.26).

</details>

**Exercise 4.26.** Add a third overload of `norm_kind` constrained by
`requires InnerProductSpace<V> && std::is_trivially_copyable_v<V>`.
Which overload does `norm_kind(Vec2{})` choose now?

<details><summary>Answer</summary>

The new one. Its normal form contains all the atoms of
`InnerProductSpace<V>` plus `std::is_trivially_copyable_v<V>`, so it
subsumes the second overload, which subsumes the first. `Vec2` (two
`float`s) is trivially copyable, so all three are viable and the most
constrained wins. The program checks this.

</details>

**Exercise 4.27.** Write compile-time tests of this chapter's concepts
as three `static_assert`s, and explain why such tests cost nothing at run
time.

<details><summary>Answer</summary>

`static_assert(VectorSpace<Vec2> && InnerProductSpace<Vec2>);`,
`static_assert(!VectorSpace<std::string>);` and
`static_assert(std::is_same_v<decltype(norm_kind(Vec2{})), EuclidTag>);`.
Concepts are `bool` constant expressions and `decltype` is unevaluated,
so all three are decided during compilation; a failure stops the build,
and nothing is left in the executable.

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- D. Vandevoorde, N. M. Josuttis and D. Gregor, *C++ Templates: The
  Complete Guide*, 2nd ed., Addison-Wesley, 2017.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- A. A. Stepanov and P. McJones, *Elements of Programming*,
  Addison-Wesley, 2009.
- A. Sutton, B. Stroustrup and G. Dos Reis, *Concepts Lite: Constraining
  Templates with Predicates*, WG21 N3580, 2013.
- N. M. Josuttis, *The C++ Standard Library: A Tutorial and Reference*,
  2nd ed., Addison-Wesley, 2012.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
