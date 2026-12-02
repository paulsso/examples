# Chapter 1 — From C to C++

A C programmer who opens the course's `main.cpp` finds much that is
familiar: `int`, `float`, `for` loops, structs, `static` functions,
`#include`. The body of the first engine function, `apply_damage`, is
`hp -= amount;`, valid C. Only its parameter list gives it away:
`int& hp`. That ampersand, and a few dozen features like it, are what this
chapter is about. C++ grew out of C,
and it still compiles most C, but it changes the meaning of a handful of old
constructs, forbids several unsafe ones, and adds tools that turn the
conventions of the C book into rules the compiler enforces.

The chapter goes feature by feature through the course's Chapter 1 code:
`apply_damage`, the three overloads of `describe`, `spawn_enemy` with its
default arguments, the `units` namespace and its `constexpr` constants, and
the `auto`, range-`for`, `std::string` and `std::vector` of
`demo_cpp_basics`. Each feature is set against the C it replaces, the
fastest way to see what it does and why it exists, and each is taken down
to the machine:
what a reference is in the ABI, what name the linker sees for an overloaded
function, what a `const std::string&` parameter costs.

After this chapter you can predict which overload the compiler picks, and
explain why `describe(2.5)` does not compile while `describe(3.5f)` does
(C++20 [over.ics.rank]); choose between pass-by-value and
pass-by-const-reference from the calling convention rather than by habit;
recognise a dangling reference; and replace `#define` constants and macros
with typed, scoped, compile-time alternatives. The
[Introduction](00-introduction.md) set out the book's platform and
conventions ([Conventions](00-introduction.md#conventions)) and the way each
chapter's program checks the chapter
([How to use the code](00-introduction.md#how-to-use-the-code)); this
chapter is the first to use them. [Chapter 2](02-classes-raii.md) builds on
it with classes and destructors, the feature that most separates C++ from C,
and [Chapter 3](03-game-math.md) uses its overloading to give `Vec2` the
operators of a mathematics library.

All examples come from `book/examples/ch01.cpp`, which checks every number
quoted here; code that would be undefined, such as a dangling reference,
appears only in excerpts that are never run.

## 1.1 The Same Machine, a Stricter Language

C and C++ compile to the same instructions, use the same calling
convention, and on Linux link with the same linker. What differs is the
language the compiler accepts and the checks it makes. This sub chapter
maps the border between the two languages and introduces the course
program.

### 1.1.1 A Common Subset, Not a Superset

It is often said that C++ is a superset of C. It is not quite. There is a
large common subset, and the C++ standard lists every difference in its
Annex C (C++20 [diff.iso]). Most differences fall into two groups: C code
that C++ rejects, and C code that compiles in both but means something
different.

#### Valid C That C++ Rejects

The C book's allocation idiom is `int *hp = malloc(4 * sizeof *hp);`. In C
the `void *` that `malloc` returns converts silently to any object pointer
type (C11 §6.3.2.3p1). C++ allows the conversion only in the safe direction:
any object pointer converts to `void*`, but `void*` converts to `int*` only
through an explicit cast (C++20 [conv.ptr], [expr.static.cast]). The reason
is type safety. `void*` has forgotten what it points to; converting it back
is a claim by the programmer, and C++ wants that claim written down.

The following C11 program compiles with
`gcc -std=c11 -Wall -Wextra -pedantic` without errors; its only warnings are
for the four variables it never uses:

```c
#include <stdlib.h>
struct Enemy { int hp; };
int main(void)
{
    int *hp = malloc(4 * sizeof *hp);   /* void* converts implicitly in C   */
    char tag[3] = "orc";                /* no room for '\0': legal in C     */
    char *name = "slime";               /* literal is char[6] in C          */
    int new = 1, class = 2;             /* keywords in C++                  */
    free(hp);
}
```

Compiled as C++, g++ 13.3 rejects three of its lines and warns about a
fourth:

    error: invalid conversion from 'void*' to 'int*' [-fpermissive]
    error: initializer-string for 'char [3]' is too long [-fpermissive]
    warning: ISO C++ forbids converting a string constant to 'char*' [-Wwrite-strings]
    error: expected unqualified-id before 'new'

The second line relies on a C rule that lets a string literal fill an array
exactly, dropping the terminating `'\0'` (C11 §6.7.9p14); C++ requires room
for the terminator (C++20 [dcl.init.string]). The third binds a
`char *` to a string literal. In C a literal has type `char[6]` but writing
to it is undefined; C++ gives it the honest type `const char[6]`
(C++20 [lex.string]), so the conversion to `char*` would discard `const`.
It is ill-formed since C++11, though GCC only warns. The fourth uses `new`
and `class`, which are C++ keywords.

**Example 1.1** (C++ rejects implicit conversions C allows). The type
traits of `<type_traits>` ask the compiler about conversions without
writing code that fails to compile.
`std::is_convertible_v<From, To>` is true when an implicit conversion
exists:

```cpp
constexpr bool void_to_int = std::is_convertible_v<void*, int*>;
constexpr bool int_to_void = std::is_convertible_v<int*, void*>;
int* hp = static_cast<int*>(std::malloc(4 * sizeof *hp));
```

```text
--- Example 1.1: C++ rejects implicit conversions C allows
void* -> int* implicitly: no
int* -> void* implicitly: yes
type of "orc": const char[4]
static_cast<int*>(malloc(...)) compiles: yes
```

The conversion is one-way, and the literal `"orc"` has three characters
plus the terminator, four `const char` in all. In practice C++ code rarely
calls `malloc`: [Chapter 2](02-classes-raii.md) introduces `new` and
classes that own memory, and [§1.4.3](01-from-c-to-cpp.md#143-auto-range-for-and-the-standard-containers)
introduces `std::vector`, which together make the cast unnecessary.

#### Valid in Both, Different Meaning

The more dangerous group compiles in both languages and gives different
answers. A C character constant such as `'a'` has type `int` (C11
§6.4.4.4p10). In C++ it has type `char` (C++20 [lex.ccon]), because C++ overloads
functions on argument types: `describe('a')` should be able to select a
`char` overload, and that requires `'a'` to be a `char`. Similarly `true`
in C11 is a macro from `<stdbool.h>` that expands to the `int` constant 1;
in C++ it is a keyword of type `bool`. C23 has since moved C towards C++ on
this point, but the C book's C11 has not.

A third difference concerns empty structs. C11's grammar requires at least
one member, so `struct S {};` is not valid C11 and the compiler must diagnose
it (a struct whose members are all unnamed is undefined, C11 §6.7.2.1p8);
GCC accepts an empty struct as an extension and gives it size 0. C++ allows empty classes and gives every complete object a nonzero
size (C++20 [intro.object]), so that two distinct objects always have
distinct addresses. Otherwise the elements of an array of empty objects
would share one address, and `&a[1] - &a[0]` would be zero.

**Example 1.2** (Valid in both, different meaning). The program prints the
three sizes, set beside what C would give:

```text
--- Example 1.2: Valid in both, different meaning
sizeof('a') = 1   (C: sizeof(int) = 4)
sizeof(true) = 1  (C11: true is the int 1)
sizeof(struct Empty) = 1
```

A table summarises the differences that matter most to a C programmer
reading the course code.

| Construct | C11 | C++20 |
|---|---|---|
| `'a'` | `int` | `char` |
| `"orc"` | `char[4]`, writing is UB | `const char[4]` |
| `void*` to `int*` | implicit | needs `static_cast` |
| `true` | macro, `int` 1 | keyword, `bool` |
| `int f();` | no information about parameters | no parameters |
| `struct S {};` | not valid C11 (GCC extension: size 0) | size 1 |
| `struct Enemy e;` | tag needs `struct` | `Enemy e;` also works |

In C++ a struct's name is a type name on its own, so the C book's
`typedef struct Enemy Enemy;` is unnecessary.

#### Exercises

**Exercise 1.1.** Predict what
`printf("%zu %zu\n", sizeof('a'), sizeof("a"));` prints when the file is
compiled as C11 and when it is compiled as C++20 on the book's platform.

<details><summary>Answer</summary>

C11 prints `4 2`: `'a'` is an `int` and `"a"` is a `char[2]`. C++20 prints
`1 2`: `'a'` is a `char`, and `"a"` is a `const char[2]`, still two bytes.
The C++ values are checked in the program's exercise section.

</details>

**Exercise 1.2.** Rewrite the C11 program at the start of this section so
that it compiles as both C11 and C++20 without errors, changing as little
as possible.

<details><summary>Answer</summary>

Cast the result of `malloc`: `int *hp = (int *)malloc(4 * sizeof *hp);`
(a C-style cast is valid in both languages; in C++-only code prefer
`static_cast<int*>`). Give the array room for the terminator:
`char tag[4] = "orc";`. Make the pointer const: `const char *name =
"slime";`. Rename the two variables, for example to `fresh` and `kind`.

</details>

### 1.1.2 The Course Program and the Book's Build

This section compares `main.cpp` in outline with the C course's `main.c`,
and shows how the book's programs compile it.

#### From main.c to main.cpp

The course program begins with standard headers in their C++ form:
`<cmath>` instead of `<math.h>`, `<cstdint>` instead of `<stdint.h>`. The
C++ headers declare the same functions inside namespace `std`, so the code
writes `std::sqrt` and `std::size_t`. Its first function replaces the C
course's banner macro with a function:

```cpp
static void chapter(const std::string& title)
{
    std::cout << "\n=============================================\n"
              << " " << title << "\n"
              << "=============================================\n";
}
```

Three novelties appear in five lines: a parameter of type
`const std::string&`, a reference to a constant string
([§1.2.1](01-from-c-to-cpp.md#121-references-as-aliases)); the `std::`
prefix, a namespace ([§1.4.1](01-from-c-to-cpp.md#141-namespaces)); and
`std::cout <<`, the output stream, whose `<<` is an overloaded operator
([§1.3.1](01-from-c-to-cpp.md#131-one-name-several-functions)). Where
`printf` trusts its format string to match the arguments, `<<` selects a
function for each argument's type at compile time, so a `%d` for a `double`
cannot occur. The two may be
mixed, as the book's programs do: by default the C++ streams are
synchronised with C's `stdout`.

**Example 1.3** (The course's Chapter 1 demo). The course's driver,
`demo_cpp_basics`, uses every feature of this chapter once. The book's
program calls it directly:

```text
--- Example 1.3: The course's Chapter 1 demo
after apply_damage(hp, 35): hp = 65
  int: 42
  float: 3.5
  string: "goblin"
  spawned slime (hp 100, level 1)
  spawned orc (hp 250, level 1)
  spawned dragon (hp 5000, level 20)
3 meters = 96 pixels (units::PIXELS_PER_METER)
loot (3 items): sword potion gem
```

Each line is the work of one feature: a reference, three overloads,
default arguments, a namespaced `constexpr` constant, and a vector of
strings with `auto` and range-`for`. The demo never calls `malloc` or
`free`, yet releases every byte, or LeakSanitizer would fail the run.

#### The Book's Build

The course compiles with `-std=c++17`; the book's programs use
`-std=c++20` with the sanitizers, and include `main.cpp` with `main`
renamed to `course_main`, as the
[Introduction](00-introduction.md#how-to-use-the-code) describes. The
whole course thus becomes part of one *translation unit* (one source file
after preprocessing), so the program can call `static` functions such as
`demo_cpp_basics`, which are invisible to other files.

Which language a file is compiled as is visible inside it. C++ compilers
define the macro `__cplusplus`, whose value is the year and month of the
standard: `201703L` for C++17, `202002L` for C++20. A header shared between
C and C++ uses it to decide, for instance, whether to wrap its declarations
in `extern "C"` ([§1.3.1](01-from-c-to-cpp.md#131-one-name-several-functions)).

**Example 1.4** (Which language the compiler is speaking). The program
prints the macro and the sizes that define the platform's data model:

```text
--- Example 1.4: Which language the compiler is speaking
__cplusplus = 202002L (C++20)
sizeof(int) = 4, sizeof(long) = 8, sizeof(void*) = 8 (LP64)
```

The data model is the C book's *LP64*: `long` and pointers are 64 bits,
`int` is 32. The sizes come from the platform's ABI, which C and C++
share.

#### Exercises

**Exercise 1.3.** What does `__cplusplus` expand to when the course's own
`Makefile` builds `main.cpp`? Write a `static_assert` that fails to compile
under anything older than C++17.

<details><summary>Answer</summary>

The course uses `-std=c++17`, so `__cplusplus` is `201703L`.
`static_assert(__cplusplus >= 201703L, "C++17 required");` stops an older
build at compile time. The program checks that C++20's value is the larger.

</details>

**Exercise 1.4.** The book's programs `#include` the course's `.cpp` file
instead of linking against a compiled copy. Give two things this makes
possible, and one reason a real engine would not organise its code this way.

<details><summary>Answer</summary>

It makes the course's `static` functions callable (they have internal
linkage, so a separately compiled file could not reach them), and it lets
the program rename `main`, which matters because a program has one `main`
and may not call it (C++20 [basic.start.main]). A real engine is split into many translation
units with headers, so that a change recompiles only one file and internal
functions stay private.

</details>

## 1.2 References

A *reference* is a second name for an existing object. It is the C++
answer to the most common use of pointers in C: letting a function change
its caller's variable without copying it. This sub chapter covers what a
reference means in the language and what it is on the machine.

### 1.2.1 References as Aliases

In C a function that must change its caller's variable receives the
variable's address (the C book, §5.1.2). C++ adds a second mechanism,
written with `&` in a declaration.

#### Binding and Using a Reference

The course's first engine function is this:

```cpp
static void apply_damage(int& hp, int amount)
{
    hp -= amount;
}
```

`int& hp` declares `hp` as a reference to `int` (C++20 [dcl.ref]). When
`demo_cpp_basics` calls `apply_damage(hp, 35)`, the parameter is *bound* to
the caller's variable: for the duration of the call the name `hp` inside
the function and the name `hp` in the caller are two names for one object.
The analogy is a nickname. A player called "Robert" on the team sheet and
"Bob" on the pitch is one person; a tackle on Bob injures Robert. Nothing is
copied and nothing needs dereferencing: the function writes `hp -= amount`,
not `*hp -= amount`, and the caller writes `hp`, not `&hp`.

The C version needs both the `*` and the `&`:

```cpp
static void apply_damage_c(int* hp, int amount)
{
    *hp -= amount;
}
```

**Example 1.5** (apply_damage by reference and by pointer). The program
calls both forms on a fresh `hp` of 100:

```text
--- Example 1.5: apply_damage by reference and by pointer
C++ apply_damage(hp, 35):   hp = 65
C   apply_damage_c(&hp, 35): hp = 65
```

The results agree, and so does the machine code. Compiled with
`g++ -O2 -S` on the book's platform (as non-`static` functions, so the
symbols lack the `L` of [§1.3.1](01-from-c-to-cpp.md#131-one-name-several-functions)),
the two are the same single instruction:

```asm
_Z12apply_damageRii:            # apply_damage(int&, int)
        subl    %esi, (%rdi)    # *(rdi) -= esi
        ret
_Z14apply_damage_cPii:          # apply_damage_c(int*, int)
        subl    %esi, (%rdi)
        ret
```

The reference arrives in `%rdi` as an address, exactly as the pointer
does: a reference changes the *contract*, not the mechanism. One cost is
visibility: the call site no longer shows that `hp` may change.

#### No Null, No Reseating

Three rules separate a reference from a pointer. A reference must be
initialised when it is declared: `int& r;` is an error ("'r' declared as
reference but not initialized"). It cannot be *reseated*, that is, made to
refer to another object later. And it cannot be null: the standard notes
that a null reference cannot exist in a well-defined program, because the
only way to make one is to dereference a null pointer, which is already
undefined (C++20 [dcl.ref]). A function that takes `int&` therefore needs
no `if (hp == NULL)` check, which the C version strictly does.

The second rule surprises newcomers, because the syntax that would reseat a
pointer does something else to a reference. After `int& r = a;` the
statement `r = b;` does not make `r` refer to `b`. `r` *is* `a`, so the
statement means `a = b`: it copies `b`'s value into `a`.

**Example 1.6** (Assigning through a reference).

```cpp
int a = 1, b = 2;
int& r = a;
r = b;      // copies b's value into a; r still names a
b = 7;
```

```text
--- Example 1.6: Assigning through a reference
after r = b; b = 7:  a = 2, b = 7, r = 2
&r == &a: true
```

`a` took the value 2, and the later change of `b` did not reach `r`,
because `r` never referred to `b`. The address of a reference is the
address of the object it names. The table compares the two mechanisms.

| | Pointer `int* p` | Reference `int& r` |
|---|---|---|
| Must be initialised | no | yes |
| Can be null | yes | no (in a valid program) |
| Can be reseated | `p = &b;` | no: `r = b;` assigns to the referent |
| Access to the object | `*p` | `r` |
| Arithmetic | `p + 1` | none |
| Is an object with its own address | yes | unspecified; `&r` is the referent's |

#### const References and Temporaries

A non-const reference must bind to an *lvalue*, an expression that names an
object with an address, such as a variable. A call `apply_damage(100, 35)`
fails ("cannot bind non-const lvalue reference of type 'int&' to an rvalue
of type 'int'"), and the rule is a good one: the function intends to change
its argument, and changing the literal 100 would be meaningless.

A reference to `const` relaxes the rule (C++20 [dcl.init.ref]). It may bind
to an *rvalue*, a value with no name such as `2 + 3`, because the function
promises not to change it. The compiler then creates a *temporary object*
holding the value and binds the reference to that. A temporary normally
dies at the end of the *full-expression* that created it, roughly at the
semicolon (C++20 [class.temporary]). The main exception: a temporary bound
directly to a local `const` reference lives as long as the reference.
This *lifetime extension* makes `const int& five = 2 + 3;` safe.

The same mechanism lets `describe("goblin")` work: the literal is a
`const char[7]`, so the compiler constructs a temporary `std::string` from
it, passes a reference to the temporary, and destroys it after the call. The analogy is a visitor's
badge: issued at the door for one visit, valid while you are inside,
destroyed when you leave.

**Example 1.7** (A const reference to a temporary). A class `Tracked` logs
its construction and destruction ([Chapter 2](02-classes-raii.md) covers
constructors and destructors). The function `show(const Tracked&)` is
called with a string literal:

```text
--- Example 1.7: A const reference to a temporary
const int& five = 2 + 3;  five = 5
show("goblin"):
  construct Tracked("goblin")
  inside show: goblin
  destroy   Tracked("goblin")
  back in main
```

The temporary is constructed before the call, alive throughout it, and
destroyed before the next statement runs. This is why passing a literal to
`describe(const std::string&)` is correct, and also why it is not free: it
constructs and destroys a string.

#### Exercises

**Exercise 1.5.** Write `swap(int& x, int& y)` and show that after
`int x = 3, y = 8; swap(x, y);` the values are exchanged. Compare it with the
C book's `swap(int *a, int *b)`.

<details><summary>Answer</summary>

`void swap(int& x, int& y) { int t = x; x = y; y = t; }`. After the call
`x == 8` and `y == 3` (checked in the program). The body is the C body
without the `*`s, the call is `swap(x, y)` without the `&`s, and the
generated code is identical. The standard library already provides
`std::swap` in `<utility>`.

</details>

**Exercise 1.6.** Which of these compile, and why?
(a) `apply_damage(hp + 0, 5);` (b) `const int& c = hp + 0;`
(c) `int& m = hp; const int& k = m;`

<details><summary>Answer</summary>

(a) No: `hp + 0` is an rvalue, and a non-const `int&` cannot bind to it.
(b) Yes: a `const int&` binds to a temporary holding the value, whose
lifetime is extended to that of `c`. (c) Yes: `k` refers to `hp` through
`m`, adding `const`; there is no "reference to reference", only a second
name for the same `int`.

</details>

### 1.2.2 References on the Machine

The standard leaves unspecified whether a reference needs storage at all
(C++20 [dcl.ref]). The ABI says more, and what it says decides how to pass
arguments efficiently.

#### A Reference Member Is a Pointer

A local reference usually disappears: the compiler uses the referent
wherever the reference is named. A reference member cannot disappear,
because each object of the struct must remember its referent, and the only
way to remember an object is to store its address.

Beware `sizeof`: applied to a reference *type* it gives the size of the
referenced type (C++20 [expr.sizeof]), so `sizeof(int&)` is 4. The storage
shows only in the size of a struct that contains a reference.

**Example 1.8** (A reference member is a pointer underneath).

```cpp
struct HoldsRef    { int& r; };
struct CharThenRef { char c; int& r; };
```

```text
--- Example 1.8: A reference member is a pointer underneath
sizeof(HoldsRef) = 8, sizeof(int*) = 8
alignof(HoldsRef) = 8, sizeof(CharThenRef) = 16
but sizeof(int&) = 4 = sizeof(int)
```

`HoldsRef` is pointer-sized and pointer-aligned, and `CharThenRef` pays
seven bytes of padding so that the hidden pointer is 8-aligned (the C book,
§6.2.2).
The nickname analogy holds in the language; on the machine a reference is a
pointer whose `*` the compiler writes for you. A function taking `HoldsRef` by value compiles to
`movl (%rdi), %eax`: load from the address the struct contains.

#### Pass by Value or by const Reference

`chapter` and `describe` take `const std::string&`; the math functions of
[Chapter 3](03-game-math.md), such as `dot(Vec2 a, Vec2 b)`, take `Vec2`
*by value*. Both choices are deliberate, and the calling convention
explains them.

The System V x86-64 calling convention, which the C book described for C
(the C book, §2.3.1), classifies a small struct by its fields. `Vec2`, two
`float`s in 8 bytes, is class SSE: it travels in the low half of one
vector register, `%xmm0` for the first argument. A `const Vec2&` parameter
is an address, so the caller must first store the vector in memory, and the
callee must load it back. For `std::string` the situation reverses. The
Itanium C++ ABI says that a class with a non-trivial copy constructor or
destructor is "non-trivial for the purposes of calls" and is never passed
in registers: passing it by value makes the caller construct a full copy in
memory, then pass that copy's address. A `const std::string&` passes the
address of the original and copies nothing.

**Example 1.9** (Vec2 and std::string at a call). The program checks the
properties that the decision rests on, and that both forms of `dot` agree:

```text
--- Example 1.9: Vec2 and std::string at a call
Vec2:        sizeof 8, alignof 4, trivially copyable yes
std::string: sizeof 32, trivially copyable no
dot by value = 9.5, dot by const& = 9.5
```

A type is *trivially copyable* (C++20 [class.prop]) when copying it is a
plain byte copy, as for every C struct; `Vec2` is, and `std::string`, which
must allocate a new buffer for a long copy, is not. The assembly confirms
the analysis. In a test file with a `noinline` `dot_val(Vec2, Vec2)` and
`dot_ref(const Vec2&, const Vec2&)`, compiled with `-O2`, a caller of the
by-value version packs the two floats into `%xmm0` and jumps straight to
`dot_val`; a caller of the by-reference version needs a stack slot:

```asm
_Z8call_valff:                  # dot_val(a, a): by value
        unpcklps  %xmm1, %xmm0  # pack x and y into one register
        movdqa    %xmm0, %xmm1
        jmp       _Z7dot_val4Vec2S_
_Z8call_refff:                  # dot_ref(a, a): by const reference
        subq      $16, %rsp     # make room on the stack
        unpcklps  %xmm1, %xmm0
        leaq      8(%rsp), %rdi # address of the stack copy
        movlps    %xmm0, 8(%rsp)
        movq      %rdi, %rsi
        call      _Z7dot_refRK4Vec2S1_
        addq      $16, %rsp
        ret
```

For an inlined function the difference disappears. Otherwise the rule of
thumb is this table.

| Parameter type | Pass as | Why |
|---|---|---|
| `int`, `float`, pointers | value | fits a register |
| small trivially copyable struct (`Vec2`) | value | one or two registers |
| `std::string`, `std::vector`, large structs | `const T&` | a copy allocates or is large |
| any type the function must change | `T&` | the caller sees the change |

A `const T&` is the C++ spelling of the C book's `const Student *s`,
without the null case.

#### Dangling References

A reference must not outlive the object it refers to. A reference whose
object has died is *dangling*, and using it is undefined behaviour, exactly
like a dangling pointer in the C book (the C book, §5.1.3). The classic
case returns a reference to a local:

```cpp
int& bad()
{
    int hp = 100;
    return hp;      // warning: reference to local variable 'hp' returned
}
```

GCC warns (`-Wreturn-local-addr`); the fix is to return `int` by value.
Lifetime extension does not help here: it applies only to a temporary bound
directly to a local reference, not to a reference returned from a function.

The subtler case is a reference into a container that later moves its
elements. A `std::vector` ([§1.4.3](01-from-c-to-cpp.md#143-auto-range-for-and-the-standard-containers))
stores its elements in one heap block. When `push_back` finds the block
full, it allocates a larger one, moves the elements, and frees the old
block, which invalidates every reference, pointer and iterator to the old
elements (C++20 [vector.modifiers]). The C book met the same hazard with
`realloc` (the C book, §7.4.1).

```cpp
std::vector<int> hp(4, 100);
int& first = hp[0];
hp.push_back(100);  // may reallocate
first -= 10;        // undefined if it did: writes into freed memory
```

**Example 1.10** (push_back can move every element). The program runs the
defined part of that excerpt: it reserves room for four elements, fills
them, and records the capacity before and after the fifth `push_back`.

```text
--- Example 1.10: push_back can move every element
capacity before the 5th push_back: 4, after: 8
a reference taken before is dangling; index 0 still reads 100
```

The capacity changed, so the elements moved: a reference taken before would
point into the freed block, and AddressSanitizer would report a
*heap-use-after-free* on its first use. An index survives, because it is
re-applied to the new block at each use; that is why engines keep indices
into growing arrays, an idea [Chapter 8](08-ecs.md) builds on.

#### Exercises

**Exercise 1.7.** Predict `sizeof` for `struct { char c; int& r; char d; }`
and for `struct { char c; char d; int& r; }` on the book's platform.

<details><summary>Answer</summary>

24 and 16. In the first, `c` is at 0, the hidden pointer at 8 after seven
bytes of padding, `d` at 16, and the size rounds up to a multiple of the
alignment 8, giving 24. In the second, `c` and `d` share the first eight
bytes. The program checks both.

</details>

**Exercise 1.8.** Find the bug, and fix it:

```cpp
const std::string& enemy_label(int level)
{
    std::string s = "level " + std::to_string(level);
    return s;
}
```

<details><summary>Answer</summary>

The function returns a reference to the local `s`, which is destroyed when
the function returns; the caller receives a dangling reference. Return
`std::string` by value. That costs no copy: the compiler constructs `s`
directly in the caller's return slot or moves it there, as
[Chapter 6](06-move-semantics.md) explains.

</details>

## 1.3 Overloading and Default Arguments

C requires every function to have a unique name. C++ allows several
functions to share a name if their parameter types differ, and lets a
function supply values for trailing parameters that a caller omits. This sub
chapter covers both features, the rules that decide which function a call
reaches, and what the linker sees.

### 1.3.1 One Name, Several Functions

The course's second example is an *overload set*: three functions named
`describe`.

#### Overload Sets

```cpp
static void describe(int value)
{
    std::cout << "  int: " << value << "\n";
}

static void describe(float value)
{
    std::cout << "  float: " << value << "\n";
}

static void describe(const std::string& value)
{
    std::cout << "  string: \"" << value << "\"\n";
}
```

At each call the compiler collects every function named `describe` that is
visible, discards those that cannot accept the arguments, and picks the
best of the rest. The process is *overload resolution* (C++20 [over.match]),
and it happens entirely at compile time; at run time the call is an
ordinary direct call.

In C the same set needs three names, `describe_int`, `describe_float`,
`describe_string`, and every caller must pick the right one. C11's `_Generic`
selection (the C book, §12.2.2) lets a macro dispatch on one expression's
type; overloading does the same for any number of parameters and any
types, and it is what makes `std::cout << x` work for every type of `x`. The analogy is a receptionist who routes a parcel
by its shape: one address, "describe", and the parcel's type decides the
room.

**Example 1.11** (Three functions named describe). The program calls the
course's overloads as `demo_cpp_basics` does:

```cpp
describe(42);
describe(3.5f);
describe(std::string("goblin"));
```

```text
--- Example 1.11: Three functions named describe
  int: 42
  float: 3.5
  string: "goblin"
```

Notice the `f` in `3.5f`. Without it the literal is a `double`, and
[§1.3.2](01-from-c-to-cpp.md#132-overload-resolution-is-a-ranking) shows
that `describe(3.5)` does not compile.

#### Name Mangling and extern "C"

A linker knows nothing about types. It matches symbols by name, and a C
object file can contain only one symbol called `describe`. C++ makes
overloading link by encoding the parameter types into the symbol name, a
scheme called *name mangling*. On the book's platform the scheme is the one
the Itanium C++ ABI specifies. A mangled name starts with `_Z`; for a
function with internal linkage, such as a `static` function, GCC adds `L`;
then comes the name prefixed by its length, `8describe`; then one code per
parameter type: `i` for `int`, `f` for `float`, `R` for a reference, `K`
for `const`, `P` for a pointer, `c` for `char`. The return type of an
ordinary function is not encoded, which is why two functions may not differ
only in return type. The name and its parameter list act like a full postal
address: two people called Smith on different streets get different
letters.

**Example 1.12** (Mangled names, demangled). Running `nm` on the compiled
program lists the course's functions under symbols such as
`_ZL8describei`. The C++ runtime exports the ABI's demangler,
`abi::__cxa_demangle` from `<cxxabi.h>`, which turns a symbol back into a
declaration; the program demangles five of them and checks the results:

```text
--- Example 1.12: Mangled names, demangled
_ZL8describei            -> describe(int)
_ZL8describef            -> describe(float)
_ZL12apply_damageRii     -> apply_damage(int&, int)
_Z11course_mainiPPc      -> course_main(int, char**)
_ZL8describeRKNSt7__cxx11...EE -> describe(std::__cxx11::basic_string<char, std::char_traits<char>, std::allocator<char> > const&)
apply_damage_c           -> not a C++ mangled name (status -2)
```

The string overload reveals that `std::string` is a class template,
`basic_string`, instantiated for `char` with a traits class and an
allocator. The renamed `main` appears as `course_main(int, char**)`, since
`char* argv[]` is adjusted to `char**` as in C; the real `main` is never
mangled, because the C runtime's startup code calls it by that name.

The last line demangles a C-style name and fails, with status `-2`,
"not a valid name under the C++ ABI". This is the key to mixing C and C++. A
C library's object files contain unmangled names, so a C++ program that
calls one must declare the functions with *C language linkage*
(C++20 [dcl.link]):

```cpp
extern "C" {
#include "physics_c.h"   // a C library: symbols are plain names
}
```

Inside `extern "C"` the compiler emits and expects unmangled symbols, at the
price of overloading. The C headers of the standard library already contain
this wrapping, guarded by `#ifdef __cplusplus`.

#### Exercises

**Exercise 1.9.** Demangle by hand
`_ZL11spawn_enemyRKNSt7__cxx1112basic_stringIcSt11char_traitsIcESaIcEEEii`,
the symbol of the course's `spawn_enemy`. What does the absence of the
defaults in the symbol tell you?

<details><summary>Answer</summary>

`_Z`, `L` (internal linkage), `11spawn_enemy`, then the parameters: a
reference to a `const std::string` (the same long encoding as `describe`'s),
`i`, `i`. So `spawn_enemy(const std::string&, int, int)`; the program
checks this with `abi::__cxa_demangle`. Default arguments are not part of a
function's type, so they leave no trace in the symbol
([§1.3.3](01-from-c-to-cpp.md#133-default-arguments)).

</details>

**Exercise 1.10.** A C library exports `void lib_init(int)`. A C++ file
declares `void lib_init(int);` without `extern "C"`, calls it, and links
against the library. What happens, and why?

<details><summary>Answer</summary>

The link fails with an undefined reference: the C++ declaration makes the
compiler emit a call to `_Z8lib_initi`, but the library defines only the
plain symbol `lib_init`. Declaring the function inside `extern "C"` makes
the call use the unmangled name.

</details>

### 1.3.2 Overload Resolution Is a Ranking

The compiler does not pick "the overload whose type is closest to the
argument". The real rule is more precise, and it explains `describe(3.5f)`.

#### Conversion Sequences and Their Ranks

For each argument and each candidate function, the compiler works out the
*implicit conversion sequence* that turns the argument into the parameter
type (C++20 [over.best.ics]). A sequence made only of built-in conversions
is a *standard conversion sequence*, and each has a *rank*
(C++20 [over.ics.scs]):

| Rank | Conversions | Examples |
|---|---|---|
| Exact Match | none, lvalue-to-rvalue, array-to-pointer, adding `const` | `float` to `float`, `int` lvalue to `const int&` |
| Promotion | small integers to `int`, `float` to `double` | `char`, `short`, `bool` to `int` |
| Conversion | every other built-in conversion | `double` to `float`, `double` to `int`, `long` to `int`, derived to base |

Promotions are the conversions the C book called *integer promotions* and
*default argument promotions* (the C book, §1.3.2 and §12.1.2): the ones
that never lose information.
`bool` promotes to `int`, `char` and `short` promote to `int`
(C++20 [conv.prom]), and `float` promotes to `double` (C++20 [conv.fpprom]).
Everything else, even a widening such as `int` to `double`, is a
Conversion.

Below every standard conversion sequence comes a *user-defined conversion
sequence*, one that calls a converting constructor or a conversion
function, such as `std::string`'s constructor from `const char*`
(C++20 [over.ics.user]). The standard keeps these as a separate category
rather than a fourth rank, but the effect is a ladder of four steps: a
standard sequence always beats a user-defined one, and the ranks order the
standard sequences (C++20 [over.ics.rank]).

Think of grades: each candidate is graded on each argument, A for exact
match, B for promotion, C for conversion, D for user-defined. The grades
decide; how "close" the types feel to a human does not.

**Example 1.13** (Ranking conversion sequences). The program declares
`pick(int)`, `pick(float)` and `pick(const std::string&)`, each returning a
different empty tag type, and asks the compiler with `decltype` which
overload a call would select, without making the call:

```cpp
IntTag pick(int);
FloatTag pick(float);
StrTag pick(const std::string&);
static_assert(std::is_same_v<decltype(pick('a')), IntTag>, "promotion beats conversion");
```

```text
--- Example 1.13: Ranking conversion sequences
pick('a')      -> pick(int)   char -> int is a promotion
pick(short{1}) -> pick(int)   short -> int is a promotion
pick(true)     -> pick(int)   bool -> int is a promotion
pick(2.5f)     -> pick(float) exact match
pick("goblin") -> pick(const std::string&) user-defined conversion
pick(2.5)      -> ambiguous    double -> int and double -> float tie
```

For `'a'`, the `int` candidate gets a B (promotion) and the `float`
candidate a C (`char` to `float` is a floating-integral conversion), so B
wins. For `"goblin"` neither numeric candidate is viable at all, and the
string candidate wins with its D. For `2.5` both numeric candidates get a C,
and nothing separates them.

#### Ambiguity: Why main.cpp Writes 3.5f

When two candidates tie, the call is *ambiguous* and the program is
ill-formed. With the course's set, `describe(2.5)` gives:

    error: call of overloaded 'describe(double)' is ambiguous
    note: candidate: 'void describe(int)'
    note: candidate: 'void describe(float)'

`double` to `float` and `double` to `int` are both Conversions
(C++20 [conv.double] and [conv.fpint]). That one of them keeps the
fraction and the other truncates it does not matter to the ranking. This is
why the course writes `describe(3.5f)`: the `f` suffix makes the literal a
`float` and gives the `float` overload an exact match.

How can a program test that a call is ambiguous, when an ambiguous call does
not compile? C++20's *concepts* (the subject of
[Chapter 4](04-templates-stl.md)) answer it. A `requires` expression asks
whether an expression would be well-formed and yields `true` or `false`
instead of an error:

```cpp
template <typename T>
concept Describable = requires(T t) { describe(t); };
```

`Describable<double>` is `false`, because `describe(t)` for a `double t`
would be ambiguous.

**Example 1.14** (Which describe calls compile). The program tabulates the
concept for eight argument types:

```text
--- Example 1.14: Which describe calls compile
describe(int)          compiles
describe(float)        compiles
describe(char)         compiles
describe(bool)         compiles
describe(const char*)  compiles
describe(double)       ambiguous
describe(long)         ambiguous
describe(unsigned)     ambiguous
```

`long` and `unsigned` surprise many readers. Neither promotes to `int`:
the integer promotions apply only to types ranked below `int`, and a
`long` or `unsigned int` may hold values an `int` cannot. So `long` to
`int` is a Conversion, `long` to `float` is a Conversion, and they tie.
The moral for an engine API: overload on types that cannot convert into
each other (`int` and `const std::string&`), or cover every arithmetic type
the callers will use.

#### Several Arguments

With more than one argument the grades are compared argument by argument.
Candidate F is better than candidate G if F's sequence is *no worse* than
G's for every argument and *strictly better* for at least one
(C++20 [over.match.best]). If neither function is better than the other,
and no third function is better than both, the call is ambiguous. The rule
is like ranking two athletes in a decathlon without adding up the scores:
one athlete beats the other only by doing at least as well in every event.

**Example 1.15** (Two arguments, two candidates). The program declares
`place(int, double)` and `place(double, int)`:

```text
--- Example 1.15: Two arguments, two candidates
place(1, 1.0)   -> place(int, double)
place(1.0, 1)   -> place(double, int)
place(1, 1)     -> ambiguous
place(1.0, 1.0) -> ambiguous
```

For `place(1, 1.0)` the first candidate has two exact matches and the second
two Conversions, an easy win. For `place(1, 1)` the first candidate is exact
on the first argument but converts the second (`int` to `double`); the
second candidate does the reverse. Each wins one event, so neither wins.
`place(1.0, 1.0)` is ambiguous for the same reason.

#### Exercises

**Exercise 1.11.** Add `describe(double)` to the course's set. Which calls
change meaning? Does any existing call site of `demo_cpp_basics` become
ambiguous? Is `describe(42L)` now valid?

<details><summary>Answer</summary>

`describe(2.5)` becomes an exact match for the new overload.
`describe(3.5f)` still calls the `float` version (exact match beats the
promotion to `double`), and `describe('a')` still calls the `int` version
(promotion beats conversion to `double`). Nothing in the demo becomes
ambiguous. `describe(42L)` remains ambiguous, now three ways: `long` to
`int`, `float` and `double` are all Conversions. The program checks these
with a second set, `pick2`.

</details>

**Exercise 1.12.** Which overload does `pick(nullptr)` select under
`-std=c++20`? What happens at run time if the selected function actually
constructs the string, and what changed in C++23?

<details><summary>Answer</summary>

It selects `pick(const std::string&)`. `std::nullptr_t` converts to
neither `int` nor `float`, but it converts to `const char*` (a null pointer
conversion), and that feeds `std::string`'s constructor from
`const char*`: a valid user-defined sequence, so the call compiles. The
constructor's precondition, a pointer to a null-terminated string, is
violated, so the behaviour is undefined. libstdc++ 13 checks for this case
and throws `std::logic_error` ("basic_string: construction from null is not
valid"); other libraries may call `strlen(nullptr)` and crash. C++23 adds a
deleted constructor `basic_string(std::nullptr_t)`, so with `-std=c++23`
g++ 13 rejects the call at compile time.

</details>

**Exercise 1.13.** With `place(int, double)` and `place(double, int)`,
predict `place(1, 2.0f)` and `place(2.0f, 2.0f)`.

<details><summary>Answer</summary>

`place(1, 2.0f)` calls `place(int, double)`: exact match and a `float` to
`double` promotion, against `int` to `double` and `float` to `int`
conversions. `place(2.0f, 2.0f)` is ambiguous: the first candidate has a
Conversion then a Promotion, the second a Promotion then a Conversion.

</details>

### 1.3.3 Default Arguments

The course spawns enemies with a function whose last two parameters have
default values. This section explains where the defaults live and when they
are evaluated.

#### Trailing Defaults

```cpp
static void spawn_enemy(const std::string& name, int hp = 100, int level = 1)
```

A caller may omit any number of trailing arguments, and the compiler fills
in the defaults (C++20 [dcl.fct.default]). Defaults must be trailing,
because arguments are matched to parameters by position: a call
`spawn_enemy("orc", , 3)` is not C++, so there is no way to omit `hp` while
giving `level`. The analogy is a form with pre-filled fields at the end,
which you may overwrite from the left but not skip.

**Example 1.16** (spawn_enemy with defaults).

```text
--- Example 1.16: spawn_enemy with defaults
  spawned slime (hp 100, level 1)
  spawned orc (hp 250, level 1)
  spawned dragon (hp 5000, level 20)
```

In C the same convenience takes three functions
(`spawn_enemy`, `spawn_enemy_hp`, `spawn_enemy_hp_level`) or an options
struct. C++ overloading could do it too; default arguments say it in one
declaration.

#### Defaults Belong to the Call Site

A default argument is not stored in the function. The compiler inserts it
*at each call that omits the argument*, and it is evaluated afresh at each
such call (C++20 [dcl.fct.default]). Three consequences follow.

First, the default can be any expression, and its side effects happen once
per call that uses it. Second, the defaults are not part of the function's
type: a pointer to `spawn_enemy` has type
`void (*)(const std::string&, int, int)`, and a call through it must supply
all three arguments ("too few arguments to function" otherwise). Third,
since the caller supplies the defaults, they belong in the declaration the
callers see, the header; a definition that repeats them is an error. For the
virtual functions of [Chapter 5](05-polymorphism.md), the default comes
from the static type of the call, not the dynamic one, a well-known trap.

**Example 1.17** (A default argument is evaluated at each call). The
program's `spawn_with_id(const char* name, int id = next_id())` takes its
default from a counter:

```cpp
static int g_next_id = 0;
static int next_id() { return ++g_next_id; }
```

```text
--- Example 1.17: A default argument is evaluated at each call
  slime gets id 1
  bat gets id 2
  boss gets id 99
  rat gets id 3
next_id() was called 3 times
```

The explicit `99` replaced the default expression, so `next_id` did not run
for the boss, and the rat received id 3, not 4: automatic identifiers that a
level file can still pin.

#### Exercises

**Exercise 1.14.** With `g_next_id` reset to 0, what do
`spawn_with_id("a")` and then `spawn_with_id("b", next_id() + 10)` print,
and how many times does `next_id` run?

<details><summary>Answer</summary>

`a gets id 1`, then `b gets id 12`. `next_id` runs twice: once as the
default for `a`, and once inside the explicit argument for `b`, which
returns 2; the default is not evaluated for `b`. The program checks the
values.

</details>

**Exercise 1.15.** A header declares
`void spawn_enemy(const std::string& name, int hp = 100, int level = 1);`
and the `.cpp` file defines
`void spawn_enemy(const std::string& name, int hp = 100, int level = 1) { … }`.
What goes wrong, and what is the fix?

<details><summary>Answer</summary>

The definition redeclares default arguments that are already visible, which
is ill-formed (g++: "default argument given for parameter 2 of 'void
spawn_enemy(const std::string&, int, int)'"). Keep the defaults in the header declaration only, where
every caller sees them, and define the function as
`void spawn_enemy(const std::string& name, int hp, int level)`.

</details>

## 1.4 Names, Constants and Types

The last sub chapter covers the remaining features of the course's
Chapter 1: namespaces, `constexpr` constants and functions, and the type
deduction and containers that make `demo_cpp_basics` free of manual memory
management.

### 1.4.1 Namespaces

A game links its own code with physics, audio, windowing and standard
libraries. In C their external names share one global space, and
collisions are avoided by convention: SDL's functions begin `SDL_`,
OpenGL's `gl`. C++ makes the prefix part of the language.

#### Collisions and Qualified Names

A *namespace* (C++20 [basic.namespace]) is a named scope for declarations.
The course puts its unit constants in one:

```cpp
namespace units {
constexpr float PIXELS_PER_METER = 32.0f;
constexpr float GRAVITY = 9.81f;
}
```

Outside the namespace the constants are named with the scope-resolution
operator, `units::GRAVITY`, a *qualified name*. Another module may define
its own `GRAVITY` in its own namespace without conflict, just as two cities
may both have a Station Road. Namespaces are open: the standard library's
declarations are spread across dozens of headers, all adding to `std`.
Namespaces also mangle: a function `units::to_pixels(float)` would have the
symbol `_ZN5units9to_pixelsEf`, with the `N…E` bracketing a nested name, so
the separation reaches the linker too.

**Example 1.18** (The same name in three namespaces). The program adds
`physics::GRAVITY` and `moon::GRAVITY` beside the course's constant:

```text
--- Example 1.18: The same name in three namespaces
3 m = 96 px; g on Earth 9.81, on the Moon 1.62, units::GRAVITY 9.81
```

Three objects called `GRAVITY` coexist, and each use says which it means.
The conversion `3 × 32 = 96` is exact in `float`, since all three numbers
are small integers.

Two shortcuts bring namespace names into scope. A *using-declaration*,
`using units::GRAVITY;`, imports one name. A *using-directive*,
`using namespace std;`, makes every name of the namespace visible to
unqualified lookup. The directive undoes the namespace, in a header for
every file that includes it, so the course writes `std::` in full.

#### Argument-Dependent Lookup

When a function name is used unqualified, as in `describe(e)`, the compiler
searches the enclosing scopes as in C. It also searches the namespaces
associated with the argument types: for an argument of type
`engine::Entity`, the namespace `engine`. This *argument-dependent lookup*
(ADL, C++20 [basic.lookup.argdep]) is what makes
`std::cout << "text"` work without writing `std::operator<<(std::cout,
"text")`: the stream's type lives in `std`, so `std`'s `operator<<`
overloads are found. The analogy is a parcel whose sender's address is
printed on it: the courier looks for the right desk not only in the local
office but also in the office the parcel came from.

**Example 1.19** (Argument-dependent lookup finds engine::describe). The
program declares a namespace `engine` with an `Entity` type and its own
`describe(const Entity&)`, then calls `describe` unqualified from the
global namespace, where the course's three overloads also live:

```text
--- Example 1.19: Argument-dependent lookup finds engine::describe
  entity #7
  int: 7
```

For `describe(e)` the candidate set is the union of the global overloads
and `engine::describe`, found by ADL; only the latter is viable. For
`describe(7)` an `int` has no associated namespace, so only the global
functions are candidates. ADL is why the operators of
[Chapter 3](03-game-math.md) can be declared next to `Vec2` and still be
found wherever a `Vec2` is used.

#### Exercises

**Exercise 1.16.** A header `engine.h` contains `using namespace std;` and
`#include <algorithm>`. A source file includes it, declares a global
`int count = 0;` for its spawned enemies, and later writes `count++;`. What
does g++ report, and what is the fix?

<details><summary>Answer</summary>

"reference to 'count' is ambiguous": the directive made the function
template `std::count` from `<algorithm>` visible to unqualified lookup
alongside the global variable, so the name `count` names two entities. The
file never mentioned `std`, and the error appears only because of what the
header does; adding a header to `engine.h` later can break files the same
way. Keep using-directives out of headers, and in source files prefer
using-declarations for the few names you need.

</details>

**Exercise 1.17.** In Example 1.19, what happens to `describe(e)` if
`engine::describe` is deleted?

<details><summary>Answer</summary>

It no longer compiles. The global candidates take `int`, `float` and
`const std::string&`, and `engine::Entity` converts to none of them (it has
no conversion function, and `std::string` has no constructor from it), so
there is no viable function.

</details>

### 1.4.2 constexpr Instead of #define

The C book's constants are `#define`s, and its small helpers are often
function-like macros. C++ keeps the preprocessor but offers replacements
that obey the language's rules for types and scope.

#### Typed, Scoped Constants

`constexpr float PIXELS_PER_METER = 32.0f;` declares a variable that is
`const`, must be initialised with a *constant expression*, and is therefore
usable wherever the language demands a compile-time value
(C++20 [dcl.constexpr]). The C equivalent, `#define PIXELS_PER_METER 32.0f`,
is a text substitution performed before compilation. The difference shows
in four places:

| | `#define G 9.81f` | `constexpr float G = 9.81f;` |
|---|---|---|
| Type | none; the text is pasted | `const float` |
| Scope | from the `#define` to the end of the file | the enclosing block or namespace |
| Debugger | invisible | a named object |
| Collisions | replaces every later token `G`, even `units::G` | only the name in its scope |

The collision row is the serious one. A header that defines `GRAVITY` as a
macro rewrites `units::GRAVITY` into `units::9.81f` in every file that
includes it, producing an error about code nobody wrote. A `constexpr` variable at namespace scope has internal linkage
(C++20 [basic.link]), so defining it in a header gives each translation
unit its own copy without a duplicate-symbol error, the behaviour a
`#define` user expects.

**Example 1.20** (What the type of a constant is). `decltype` gives the
declared type of a name:

```text
--- Example 1.20: What the type of a constant is
decltype(units::PIXELS_PER_METER) is const float: yes; sizeof 4
units::GRAVITY / 2 = 4.905
```

The arithmetic is done in `float`, the declared type, which is the same
promise the C programmer makes with the `f` suffix in `9.81f`, except that
here the compiler holds the programmer to it.

#### Macros Versus Functions

A function-like macro pastes its argument text; a function evaluates its
argument once and receives a value. Two classic defects follow from the
pasting (the C book, §12.2.1). Without parentheses, operator precedence
rearranges the expansion. With an argument that has a side effect, the side
effect may happen twice.

```cpp
#define SQUARE(x) x * x
#define MAX(a, b) ((a) > (b) ? (a) : (b))
static int square(int x) { return x * x; }
static int max_int(int a, int b) { return a > b ? a : b; }
```

**Example 1.21** (A macro is text, a function is a function). With
`a = b = 5`:

```text
--- Example 1.21: A macro is text, a function is a function
SQUARE(1 + 2) = 5,  square(1 + 2) = 9
MAX(a, ++b) = 7, b = 7;  max_int(a, ++b) = 6, b = 6
```

`SQUARE(1 + 2)` expands to `1 + 2 * 1 + 2`, which is 5. `MAX(a, ++b)`
expands to `((a) > (++b) ? (a) : (++b))`: the condition increments `b` to 6,
finds `5 > 6` false, and the chosen branch increments it again to 7. The
behaviour is defined, since the conditional operator sequences its operands,
but it is not what anyone meant. The functions give 9 and 6. An optimising
compiler inlines `square` and `max_int`, so the function costs nothing that
the macro saved.

Macros have a third defect, which this chapter's own example program ran
into while it was being written. The preprocessor splits macro arguments at commas
without understanding C++'s angle brackets, so

```cpp
CHECK(std::is_same_v<decltype(pick(nullptr)), StrTag>, "nullptr -> string");
```

hands `CHECK` three arguments, `std::is_same_v<decltype(pick(nullptr))`,
`StrTag>` and the string, and g++ reports "parse error in template argument
list". The fix is an extra pair of parentheses around the condition. A
function template would not have the problem, which is one reason the
standard library offers so few macros.

#### Compile-Time Evaluation

A function declared `constexpr` may be evaluated by the compiler when its
arguments are constants and its result is needed in a constant expression,
and by the processor at run time otherwise (C++20 [dcl.constexpr],
[expr.const]). One definition serves both:

```cpp
constexpr float meters_to_pixels(float meters)
{
    return meters * units::PIXELS_PER_METER;
}
static_assert(meters_to_pixels(3.0f) == 96.0f, "evaluated by the compiler");

constexpr int tiles_for(int width_px, int tile_px)
{
    return (width_px + tile_px - 1) / tile_px;  // round up
}
```

`static_assert` is a compile-time `assert`: if the condition is false, the
program does not compile. Where C needs a macro expression to size an
array, here an ordinary function's result can size a `std::array`, the
fixed-size array of [Chapter 4](04-templates-stl.md). C++20 adds
`consteval` for functions that must run only at compile time.

**Example 1.22** (Constants computed by the compiler). The program sizes an
array from a screen width:

```cpp
constexpr int tiles = tiles_for(800, 32);
std::array<int, tiles> column_heights{};
```

```text
--- Example 1.22: Constants computed by the compiler
meters_to_pixels(3) = 96 (static_assert'ed)
800x600 screen in 32-px tiles: 25 x 19; std::array size 25
```

`800 / 32` is exactly 25, while `600 / 32 = 18.75` rounds up to 19, because
a partly visible tile must still be drawn. The program also calls
`meters_to_pixels` on a value read at run time and checks the same 96, so
the one definition has served both the compiler and the processor.

#### Exercises

**Exercise 1.18.** With `int x = 4;`, what are `SQUARE(x + 1)` and
`square(x + 1)`? Rewrite `SQUARE` so that it gives the right answer for this
argument, and name an argument for which even the corrected macro fails.

<details><summary>Answer</summary>

`SQUARE(x + 1)` expands to `x + 1 * x + 1`, which is `4 + 4 + 1 = 9`;
`square(x + 1)` is 25. With `#define SQUARE(x) ((x) * (x))` the result is
25, but `SQUARE(x++)` still evaluates `x++` twice, and the two unsequenced
modifications of `x` are undefined behaviour. The function has neither
problem.

</details>

**Exercise 1.19.** Using `tiles_for`, how many 32-pixel tiles cover a
1280 × 720 screen? Write the `static_assert` that pins the answer.

<details><summary>Answer</summary>

`1280 / 32 = 40` exactly and `720 / 32 = 22.5`, which rounds up to 23, so
`40 × 23 = 920` tiles. `static_assert(tiles_for(1280, 32) * tiles_for(720,
32) == 920);` The program checks it.

</details>

### 1.4.3 auto, Range-for and the Standard Containers

The end of `demo_cpp_basics` builds a list of loot and prints it:

```cpp
std::vector<std::string> loot = { "sword", "potion", "gem" };
auto total = loot.size();
std::cout << "loot (" << total << " items): ";
for (const auto& item : loot) {
    std::cout << item << " ";
}
```

#### auto

`auto` declares a variable whose type is deduced from its initialiser
(C++20 [dcl.spec.auto]); C++11 reused C's unused storage-class keyword. The deduction follows the rules for a
function template parameter taken by value (C++20 [temp.deduct.call]): a
reference and a top-level `const` on the initialiser are dropped, because
the new variable is a fresh copy. To keep them, write `auto&` or
`const auto&`. The analogy is a photocopier: `auto` gives you a copy of the
document, without the "do not edit" stamp, because it is your copy.

**Example 1.23** (What auto deduces).

```cpp
const int hp = 100;
const int& cref = hp;
auto a = cref;      // int
auto& b = cref;     // const int&
auto d = { 1, 2 };  // std::initializer_list<int>
```

```text
--- Example 1.23: What auto deduces
auto total = loot.size();  -> std::size_t, value 3
auto a = cref;  -> int (a = 1 compiles); auto& b = cref; -> const int&
auto d = {1, 2}; -> std::initializer_list<int> of size 2
```

`loot.size()` returns `std::vector<std::string>::size_type`, which is
`std::size_t`. Here `auto` helps most: it cannot pick a mismatched type the
way `int total = loot.size();` does, narrowing 64 bits to 32. The braced
form is a special case: `auto d = { 1, 2 }` makes a
`std::initializer_list`, while `auto e{ 1 }` is an `int` since C++17. The
program `static_assert`s every deduction.

#### Range-for

A *range-based for statement* (C++20 [stmt.ranged]) iterates over every
element of a container or array. The standard defines it by rewriting:

```cpp
{
    auto&& __range = loot;
    auto __begin = __range.begin();
    auto __end = __range.end();
    for (; __begin != __end; ++__begin) {
        const auto& item = *__begin;
        // loop body
    }
}
```

The *iterators* `__begin` and `__end` are generalised pointers
([Chapter 4](04-templates-stl.md)); for a `std::vector` they behave like
pointers to the first element and one past the last, the C book's idiom
for walking an array (the C book, §5.2.2). There is no index to get wrong.

The declaration in the loop header decides whether each element is copied.
`for (auto item : loot)` declares `item` by value, so each iteration copies
one `std::string`, which for a long string means a heap allocation.
`for (const auto& item : loot)` binds a reference to each element in place.

**Example 1.24** (Copies made by a range-for). The program loops twice over
a vector of three `Item`s whose copy constructor counts its calls:

```text
--- Example 1.24: Copies made by a range-for
for (auto item : loot):        3 copies
for (const auto& item : loot): 0 copies
characters counted (twice): 28
```

Both loops read the same 14 characters of `sword`, `potion` and `gem`; only
the first copied each element to do so. Use `const auto&` to read, `auto&`
to modify, and plain `auto` for cheap trivially copyable elements such as
`int` or `Vec2`.

#### std::string and std::vector

`std::string` and `std::vector` are the C++ replacements for the C book's
character arrays and its hand-written growable array (the C book, §7.4.1).
Each object owns a heap buffer, tracks its size and capacity, grows the
buffer when needed and frees it when destroyed. `name += " king"` replaces
a length computation, a possible `realloc` and a `strcat`. How an object can free its buffer automatically is
[Chapter 2](02-classes-raii.md)'s subject, RAII.

Two implementation details of libstdc++ are worth knowing. A
`std::string` is 32 bytes: a pointer to the characters, the size, and a
16-byte area that holds either the capacity or, for strings of up to 15
characters, the characters themselves. This *small-string optimisation*
means that most entity names, tags and short labels never touch the heap.
A `std::vector` doubles its capacity when it runs out of room, so `n`
`push_back`s cost amortised constant time each, the analysis the C book
made for its `IntVector` (the C book, §7.4.2).

**Example 1.25** (std::string and std::vector manage their own memory). The
program builds a name, checks whether a string's characters lie inside the
32-byte object itself, and records a vector's capacity after each of nine
`push_back`s:

```text
--- Example 1.25: std::string and std::vector manage their own memory
name = "goblin king", size 11
empty capacity 15; "fifteen chars!!" (15 chars) in the object: yes
16 chars in the object: no
vector capacity after each push_back: 1 2 4 4 8 8 8 8 16
```

Fifteen characters and the terminating `'\0'` fit in the 16-byte buffer;
the sixteenth character forces a heap allocation. The capacities double, so
nine elements cost five allocations; `reserve` allocates once when the size
is known, as in Example 1.10. Neither number is set by the standard: both
are libstdc++'s choices. Nothing is freed by hand, and LeakSanitizer
confirms that nothing leaks.

#### Exercises

**Exercise 1.20.** What types do `auto lit = "orc";` and `auto one{ 1 };`
deduce?

<details><summary>Answer</summary>

`lit` is `const char*`: deduction by value applies the array-to-pointer
conversion to the `const char[4]` literal, as a by-value function parameter
would. `one` is `int`: since C++17, direct-list-initialisation with a
single element deduces that element's type. Both are `static_assert`ed in
the program.

</details>

**Exercise 1.21.** Starting from an empty `std::vector<int>`, 100 calls to
`push_back` are made. Under libstdc++'s doubling, how many allocations
happen, how many element moves do the reallocations make in total, and what
is the final capacity? What changes with `reserve(100)` first?

<details><summary>Answer</summary>

The capacities are 1, 2, 4, 8, 16, 32, 64 and 128: eight allocations. Each
reallocation moves the elements present, `1 + 2 + 4 + 8 + 16 + 32 + 64 =
127` moves in all, fewer than 128, which is the amortised-constant bound.
The final capacity is 128. With `reserve(100)` there is one allocation and no
moves, and the capacity is 100. The program checks the first three numbers.

</details>

**Exercise 1.22.** Find the bug:

```cpp
for (auto enemy : enemies) {
    apply_damage(enemy.hp, 10);
}
```

<details><summary>Answer</summary>

`enemy` is a copy of each element, so the damage is applied to the copy and
lost at the end of the iteration; the vector is unchanged. Declare the loop
variable as `auto& enemy`. The code compiles silently, because binding the
non-const `int&` parameter to `enemy.hp`, a member of the copy, is legal.

</details>

## Further reading

- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- B. Stroustrup, *The Design and Evolution of C++*, Addison-Wesley, 1994.
- S. Meyers, *Effective Modern C++*, O'Reilly Media, 2014.
- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
