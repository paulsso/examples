# Chapter 5 — Pointers

A *pointer* is a value that tells you where another object lives. Every
earlier chapter already used them without saying so.
`__builtin_add_overflow(a, b, &w)` in
[§1.3.3](01-fundamentals.md#133-overflow) received the address of `w` so
that it could store the result into it; the array functions of [Chapter 3](03-arrays-strings.md) received `const int *arr`
rather than an array; the matrix functions of [Chapter 4](04-matrices.md) received a
pointer to the first row. This chapter makes the mechanism explicit. It
explains what a pointer is in the C abstract machine, what the hardware
does with it, which operations the standard defines, and which ones it
leaves undefined even though they appear to work.

Pointers are the feature that makes C a systems language. They let a
function modify its caller's variables, let a program walk through an
array without copying it, let one routine accept "any comparison" or "any
operation" as an argument, and let data structures link to each other.
They are also the source of most serious C bugs: reading past the end of
a buffer, writing through a pointer to an object that no longer exists,
and the subtler failures that come from assuming a pointer is "just a
number". A programmer coming from Python already uses references
constantly, but Python hides them: every name refers to an object, the
interpreter checks every access, and no reference ever points outside a
live object. C exposes the reference as a value of its own, lets you do
arithmetic with it, and checks nothing.

After this chapter you can declare and use pointers of every kind,
including pointers to pointers and pointers to functions; return several
results from one function; walk arrays with pointers and know exactly
which pointer values are valid (C11 §6.5.6p8); explain why two pointers
with the same bits can still differ (*provenance*); use `restrict` and
`const` to state promises the compiler can rely on; and build callback
interfaces and dispatch tables. The course's own code is the material
throughout: `swap`, `find_max_ptr`, `demo_pointers`, `apply_operation`
and `demo_function_pointers` in `main.c`, plus a few functions from later
chapters that use the same ideas. [Chapter 6](06-structs-enums-unions.md) builds on this chapter with
structure layout and strict aliasing, [Chapter 7](07-dynamic-memory.md) with pointers that come
from `malloc`, and [Chapter 8](08-data-structures.md) with linked structures built entirely out
of pointers.

All examples come from the program `book/examples/ch05.c`, which
includes `main.c` and checks every number quoted here. It runs under
AddressSanitizer and UndefinedBehaviorSanitizer, so no example executes
undefined behaviour; code that does is shown only in fragments that are
never run. The platform is x86-64 Linux with GCC and glibc, an *LP64*
platform: `int` is 32 bits, `long` and all pointers are 64 bits.

## 5.1 Addresses, Pointers and Indirection

This sub chapter builds the basic picture: objects as runs of bytes, a
pointer as a value that names an object, and the operators `&` and `*`
that move between them. It then explains how a function changes its
caller's variables, and ends with pointers that point at nothing or at
something that no longer exists.

### 5.1.1 Objects, Addresses and the Address-of Operator

This section defines objects and addresses, the two pointer operators,
and the size of a pointer.

#### Memory as Numbered Bytes

The C standard describes programs in terms of an *abstract machine*
(C11 §5.1.2.3), and that machine stores data in *objects*. An object is a
"region of data storage in the execution environment, the contents of
which can represent values" (§3.15). A variable `int n;` declares an
object of four bytes on our platform; an array `int arr[4];` is one
object of sixteen bytes made of four element objects. Every object is a
contiguous run of bytes (§6.2.6.1p2), and every byte has an *address*.
The unary operator `&` (§6.5.3.2) yields the address of its operand, and
that address is a value of pointer type: `&n` has type `int *`, read
"pointer to int".

The everyday analogy is a street. Each house is an object, and each
house has a street address. Knowing someone's address is not the same as
being in their house, but with the address you can go there, look
inside, and rearrange the furniture. Houses on a street come in sizes:
a `char` is a one-byte cottage, an `int` takes four lots, a `double`
eight. An array is a terrace of identical houses built side by side,
which is why the address of element `i` is exactly `i` house-widths from
the address of element 0.

The real machine underneath is close to this picture. On x86-64 the
processor sees a flat, byte-addressed *virtual address space*: a pointer
is held in a 64-bit register and names one byte. The operating system
maps virtual pages to physical memory, and that mapping is invisible to
the program. The abstract machine is more cautious than the hardware.
It never promises that addresses are numbers you can freely compute
with; it only promises particular operations. The difference matters in
[§5.3](05-pointers.md#53-provenance-aliasing-and-restrict), where two
pointers with the same numerical value behave differently.

**Example 5.1** (Objects occupy consecutive bytes). The program prints
the sizes of a few types and the distance in bytes of each element of
`int arr[4]` from the first. It never prints the addresses themselves,
which change from run to run because the operating system randomizes
the location of the stack (*address-space layout randomization*, ASLR);
the distances do not change.

```c
int arr[4] = { 10, 20, 30, 40 };
for (size_t i = 0; i < 4; i++) {
    ptrdiff_t off = (char *)&arr[i] - (char *)&arr[0];
    printf(" %td", off);
}
```

```text
--- Example 5.1: Objects occupy consecutive bytes
sizeof: char 1, int 4, double 8, int[4] 16
byte offset of &arr[i] from &arr[0]: 0 4 8 12
```

The elements sit four bytes apart with no gaps, and the whole array is
16 bytes, exactly four times `sizeof(int)`. Converting both addresses to
`char *` before subtracting makes the difference count bytes rather than
`int`s; [§5.2.1](05-pointers.md#521-arithmetic-scales-by-the-pointed-to-type)
explains why. `sizeof(char)` is 1 by definition (C11 §6.5.3.4p4); the other
sizes are properties of the platform.

#### Declaring and Dereferencing Pointers

A pointer variable is declared by putting `*` in front of the name:
`int *ptr;` declares `ptr` as a pointer to `int`. The declaration is
designed to mimic use. It says "`*ptr` is an `int`", so `ptr` itself must
be something that, when the `*` operator is applied, yields an `int`.
This reading explains a classic trap: in `int *p, q;` only `p` is a
pointer, because the `*` belongs to the declarator `*p`, not to the type
`int`. Declare one pointer per line, or write `int *p, *q;`.

The unary `*` operator is *indirection*, also called *dereferencing*
(C11 §6.5.3.2p4). If `ptr` points to an object, `*ptr` *is* that object: an
lvalue that can be read or assigned. The two operators undo each other.
`*&value` is `value`, and `&*ptr` is `ptr`; the standard even says that
in `&*ptr` neither operator is evaluated (§6.5.3.2p3), so `&*ptr` is
valid when `ptr` is null.

The course's `demo_pointers` starts with exactly this:

```c
int value = 10;
int *ptr = &value;              /* ptr holds the ADDRESS of value */

printf("value = %d, &value = %p\n", value, (void *)&value);
printf("ptr   = %p, *ptr = %d\n", (void *)ptr, *ptr);

*ptr = 99;                      /* writing through the pointer */
printf("after *ptr = 99, value = %d\n", value);
```

Two details deserve comment. The `%p` conversion of `printf` expects a
`void *` (C11 §7.21.6.1p8), so the course casts every pointer it prints; a
`void *` is a pointer to "something unspecified" that any object pointer
converts to and back from (§6.3.2.3p1). And the cast is not decoration:
passing an `int *` where `printf` expects a `void *` is undefined, even
though on x86-64 both have the same representation.

**Example 5.2** (Address-of and dereference). The same steps, without
printing addresses:

```text
--- Example 5.2: Address-of and dereference
value = 10, *ptr = 10, ptr == &value: yes
after *ptr = 99: value = 99
*&value == value: yes, &*ptr == ptr: yes
```

The assignment `*ptr = 99` never mentions `value`, yet `value` changes.
That is the whole point of indirection: `ptr` is a second route to the
same object. In Python, `b = a` where `a` is a list makes `b` a second
name for the same list, and `b.append(1)` changes what `a` shows. C
pointers give the same sharing, but the sharing is explicit in the type
(`int *` rather than `int`) and visible at every use (`*ptr` rather than
`ptr`).

#### Pointer Types and Their Size

A pointer type is *derived* from the type it points to, its *referenced
type* (C11 §6.2.5p20). `int *`, `double *` and `Student *` are three
different types, and the compiler will not silently convert one into
another. The referenced type tells the compiler two things: how many
bytes `*p` reads or writes, and how far `p + 1` moves
([§5.2.1](05-pointers.md#521-arithmetic-scales-by-the-pointed-to-type)).
The pointer itself is just an address, and on our platform every
address is 64 bits whatever it points to.

The standard guarantees less. `void *` and `char *` have the same
representation, all pointers to structures have the same representation,
and pointers to compatible types that differ only in qualifiers do too
(C11 §6.2.5p28), but "pointers to other types need not have the same
representation or alignment requirements". Word-addressed machines once
had `char *` wider than `int *`, and on some embedded architectures
function addresses and data addresses live in different memories of
different widths. Portable code does not assume that all pointers have
one size.

**Example 5.3** (Every pointer here is 8 bytes).

```text
--- Example 5.3: Every pointer here is 8 bytes
sizeof: char* 8, int* 8, double* 8, Student* 8, void* 8, int(*)(int,int) 8
sizeof(Student) = 48, but a pointer to one is still 8
```

A `Student` from [Chapter 6](06-structs-enums-unions.md) is 48 bytes, but a pointer to one is 8. This
is why the course's `student_print(const Student *s)` takes a pointer:
it passes 8 bytes in a register instead of copying 48 bytes onto the
stack. The last entry, `int(*)(int,int)`, is a pointer to a function,
the subject of [§5.4](05-pointers.md#54-function-pointers). All of these
sizes are properties of LP64; on a 32-bit platform each pointer would be
4 bytes.

#### Exercises

**Exercise 5.1.** For `double d[3]`, what is
`(char *)&d[2] - (char *)&d[0]`? What is `&d[2] - &d[0]`?

<details><summary>Answer</summary>

The byte distance is `2 × sizeof(double) = 16`. Without the casts the
difference is counted in elements of the referenced type, so
`&d[2] - &d[0]` is 2.

</details>

**Exercise 5.2.** What do these declarations declare?
`int *p, q;` and `int *a[3];` and `int (*b)[3];`

<details><summary>Answer</summary>

`p` is a pointer to `int`, `q` is a plain `int`. `a` is an array of three
pointers to `int`, because `[]` binds tighter than `*`. `b` is a pointer
to an array of three `int`s; the parentheses force `*` to apply first.
Read declarations from the name outwards: postfix `[]` and `()` before
prefix `*`.

</details>

**Exercise 5.3.** Predict the value of `v` after
`int v = 5; int *p = &v; *p += 1; (*p)++;`. Then explain what `*p++;`
would do instead of `(*p)++;`.

<details><summary>Answer</summary>

`v` is 7. Postfix `++` binds tighter than unary `*`, so `*p++` means
`*(p++)`: it reads `v`, discards the value, and advances `p` by one
`int`. Since a non-array object behaves like an array of one element
(C11 §6.5.6p7), `p` then holds a valid one-past-the-end pointer, but any
later `*p` would be undefined behaviour. `v` stays 6 in that version.

</details>

**Exercise 5.4.** What is `sizeof(int **)` on our platform, and which
part of the standard lets a different platform make it differ from
`sizeof(char *)`?

<details><summary>Answer</summary>

8 bytes. C11 §6.2.5p28 requires the same representation only for `void *`
and `char *`, for pointers to qualified and unqualified versions of
compatible types, for all structure pointers and for all union pointers.
Other pointer types, `int **` among them, may differ in size and
alignment.

</details>

### 5.1.2 Pass-by-Value and the swap Function

The first reason most C programmers meet pointers is that a function
cannot otherwise change its caller's variables. This section shows why,
using the course's `swap`, and turns the fix into a general technique
for returning several results.

#### Why a Function Cannot Change Its Arguments

C passes every argument *by value*: "in preparing for the call to a
function, the arguments are evaluated, and each parameter is assigned the
value of the corresponding argument" (C11 §6.5.2.2p4). The parameter is a new
object, local to the function, that starts as a copy. Changing it
changes the copy. The analogy is a photocopy: give a colleague a copy of
a form and they can scribble on it as much as they like, while your
original stays clean. [Chapter 2](02-functions.md) showed the machine-level form of the same
rule: under the System V AMD64 calling convention the first six integer
or pointer arguments travel in the registers `rdi`, `rsi`, `rdx`, `rcx`,
`r8` and `r9`, so the callee receives the *values* in registers and has
no idea where the caller kept them.

To let the callee change the original, the caller sends the address
instead, the equivalent of telling your colleague where the form is
filed. The address is still passed by value (the callee gets a copy of
the address), but a copy of an address leads to the same house. The
course calls `swap` "THE canonical pointer example":

```c
static void swap(int *a, int *b)
{
    int tmp = *a;
    *a = *b;
    *b = tmp;
}
```

**Example 5.4** (swap by value and by address). `swap_by_value` is the
same body written without pointers.

```c
static void swap_by_value(int a, int b)
{
    int tmp = a;
    a = b;
    b = tmp;
}
```

```text
--- Example 5.4: swap by value and by address
swap_by_value(x, y): x = 1, y = 2
swap(&x, &y):        x = 2, y = 1
```

The first version exchanges its own two copies and then discards them
when it returns; at `-O2` GCC deletes its body entirely, because nothing
observable happens. The second writes through the addresses into `x`
and `y`. The call site shows the difference: `swap(&x, &y)` announces,
with its ampersands, that `x` and `y` may change. Python has no direct
equivalent, because Python cannot hand out a reference to a variable,
only to an object. Its idiom `a, b = b, a` swaps two names in the
calling scope, and a Python function that wants to "swap" its caller's
integers has to return the pair. [Chapter 9](09-algorithms.md)'s `bubble_sort` calls
`swap(&arr[i], &arr[i + 1])` and its `selection_sort` calls
`swap(&arr[i], &arr[min_index])`, which works because `&arr[i]` is the
address of an element inside the caller's array.

#### Output Parameters and Multiple Results

A C function returns one value. When it needs to deliver more, the
caller passes addresses for the extra results, called *output
parameters* or *out-parameters*. The course's error-handling chapter uses
the pattern in `safe_divide`, which separates "did it work" from "what is
the answer":

```c
static bool safe_divide(int numerator, int denominator, int *result)
{
    if (denominator == 0) {
        return false;               /* refuse instead of crashing */
    }
    /* INT_MIN / -1 overflows on two's-complement machines. */
    if (numerator == INT_MIN && denominator == -1) {
        return false;
    }
    *result = numerator / denominator;
    return true;
}
```

The convention is worth stating as a rule: the function writes through
`result` only on success, so on failure the caller's variable keeps
whatever it held. Both refusals guard against undefined behaviour.
Division by zero is undefined (C11 §6.5.5p5), and so is `INT_MIN / -1`
(§6.5.5p6), whose mathematical result `2³¹` does not fit in a 32-bit
`int`: the signed overflow of [Chapter 1](01-fundamentals.md). On x86-64 both trap with `SIGFPE`.

**Example 5.5** (Output parameters). `safe_divide` with three inputs,
then a two-result function `min_max(const int *arr, size_t len, int *lo,
int *hi)` written for this chapter, checked against the course's
`array_min` and `array_max`.

```text
--- Example 5.5: Output parameters
safe_divide(17, 5, &q)       -> true, q = 3
safe_divide(1, 0, &q)        -> false, q = -1 (untouched)
safe_divide(INT_MIN, -1, &q) -> false
min_max({7, -3, 12, 0, 5}) -> lo = -3, hi = 12
```

`min_max` makes one pass where calling `array_min` and `array_max`
makes two. Output parameters have a cost the reader should know about:
the compiler must assume that a store through `lo` might change `*hi`
(they could point to the same `int`), which can block optimizations.
[§5.3.2](05-pointers.md#532-aliasing-and-the-restrict-qualifier) returns
to this. When the results belong together, returning a small struct by
value, as [Chapter 6](06-structs-enums-unions.md) does with `Point`, is often clearer.

#### Exercises

**Exercise 5.5.** Write `void sort3(int *a, int *b, int *c)` that puts
the three pointed-to values in ascending order using only the course's
`swap`. Test it on `(3, 1, 2)` and on `(9, 9, 1)`.

<details><summary>Answer</summary>

Three compare-and-swaps form a sorting network for three elements:

```c
if (*a > *b) swap(a, b);
if (*b > *c) swap(b, c);
if (*a > *b) swap(a, b);
```

`(3, 1, 2)` becomes `1 2 3` and `(9, 9, 1)` becomes `1 9 9`. Note that
`a`, `b`, `c` are already pointers, so they are passed to `swap`
without `&`.

</details>

**Exercise 5.6.** Find the bug:
`void reset(int *p) { p = NULL; }` is meant to make the caller's pointer
null. Fix it.

<details><summary>Answer</summary>

`p` is a copy of the caller's pointer, so assigning to it changes only
the copy. To change a pointer, pass a pointer to it:
`void reset(int **pp) { *pp = NULL; }`, called as `reset(&ptr)`. This is
the pointer-to-pointer pattern of
[§5.1.3](05-pointers.md#513-null-invalid-pointers-and-pointers-to-pointers).

</details>

**Exercise 5.7.** Write `bool div_mod(int n, int d, int *q, int *r)`
returning quotient and remainder through `q` and `r`, refusing the same
inputs as `safe_divide`. What does it give for `n = -7`, `d = 2`?

<details><summary>Answer</summary>

`q = -3`, `r = -1`. Division truncates toward zero (C11 §6.5.5p6), and
the remainder satisfies `(n/d)*d + n%d == n`, so it takes the sign of
`n`. Python's `divmod(-7, 2)` gives `(-4, 1)`, because Python rounds
toward negative infinity.

</details>

**Exercise 5.8.** Why does `scanf("%d", &n)` need the `&`, while
`scanf("%15s", name)` with `char name[16]` does not?

<details><summary>Answer</summary>

`scanf` must store into the caller's objects, so it needs their
addresses. `n` is an `int` and must be passed as `&n`. `name` is an
array, and an array used as a function argument is converted to a
pointer to its first element (C11 §6.3.2.1p3), so `name` already is a
`char *`. Writing `&name` passes a `char (*)[16]`, which has the same
address but the wrong type for `%s`.

</details>

### 5.1.3 NULL, Invalid Pointers and Pointers to Pointers

A pointer value is useful only while it leads somewhere. This section
covers the pointer that deliberately leads nowhere, the pointers that
lead to places that no longer exist, and pointers that lead to other
pointers.

#### The Null Pointer

Every pointer type has a *null pointer* value that is guaranteed to
compare unequal to a pointer to any object or function (C11 §6.3.2.3p3). It
is written with a *null pointer constant*: the integer constant `0`, or
that constant cast to `void *`. The macro `NULL` from `<stddef.h>`
expands to one of these (§7.19p3); glibc uses `((void *)0)`. A null pointer is a promise of
absence, like an envelope marked "no address": checking for it is
cheap, and acting on it as if it held an address is always a mistake.
Dereferencing a null pointer is undefined behaviour (§6.5.3.2p4). On
Linux the lowest pages of the address space are left unmapped, so the
usual result is a segmentation fault, but an optimizer may also assume
the dereference never happens and delete a later null check, an
outcome [§1.1.3](01-fundamentals.md#113-four-kinds-of-behaviour)
warned about.

Null pointers are the standard way to say "no result". The course's
`demo_pointers` ends with the reminder that `NULL` "means points at
nothing; always check before dereferencing", and `malloc` in [Chapter 7](07-dynamic-memory.md)
returns a null pointer when it fails
([§7.1.2](07-dynamic-memory.md#712-the-allocation-functions)). A pointer used as a condition is
compared against null, so `if (p)` means `if (p != NULL)` and `!p` means
`p == NULL` (C11 §6.5.3.3p5).

**Example 5.6** (NULL as a search result). `find_first` returns a
pointer to the first element equal to the key, or `NULL`:

```c
static int *find_first(int *arr, size_t len, int key)
{
    for (size_t i = 0; i < len; i++) {
        if (arr[i] == key) return &arr[i];
    }
    return NULL;
}
```

```text
--- Example 5.6: NULL as a search result
find_first(30): found at index 2
find_first(99): NULL, not found
!miss = 1, (miss == 0) = 1, hit ? 1 : 0 = 1
```

The function returns a pointer rather than an index for two reasons. A
pointer can be written through, and a null pointer is a natural "not
found" that needs no magic value such as `-1`. Returning a pointer into
the caller's array is safe because that array outlives the call; the
next topic shows what happens when the pointed-to object does not. The
index is recovered by subtraction, `hit - arr`, which
[§5.2.1](05-pointers.md#521-arithmetic-scales-by-the-pointed-to-type)
explains.

#### Dangling and Uninitialized Pointers

Every object has a *lifetime*, the part of the execution during which
storage is reserved for it (C11 §6.2.4). A local variable has *automatic*
storage duration: it lives until its block ends. A string literal or a
variable declared `static` lives for the whole program. When an
object's lifetime ends, every pointer to it becomes *indeterminate*
(§6.2.4p2): it is now a *dangling pointer*, and using it, even just
reading its value, is undefined. The analogy is a hotel room after
checkout: you may still remember the room number, and the door may even
open, but the room belongs to someone else now.

The classic dangling pointer is the address of a local returned from a
function. GCC warns about it, and the program below is never run:

```c
char *greeting(void)
{
    char buf[16] = "hello";
    return buf;              /* buf dies here; the caller gets a dangling pointer */
}
```

The caller may even see "hello" for a while, because nothing has reused
that stack memory yet. The next function call will. AddressSanitizer
detects such uses with its `detect_stack_use_after_return` option, which
moves locals into heap-like storage so that their death can be
observed.

An *uninitialized* pointer is worse still: `int *p; *p = 1;` writes to
whatever address the register or stack slot happened to hold. There are
three defined ways to hand storage back to a caller: return the value
itself rather than a pointer, let the caller supply the buffer, or point
at storage with static duration.

**Example 5.7** (Storage that outlives the call). The course's
`weekday_name` returns a pointer to a string literal, which has static
storage duration (C11 §6.4.5p6). `format_celsius` writes into a buffer the
caller owns, using `snprintf`, which never writes more than the given
size and returns the length the full output would have had.

```c
static int format_celsius(char *buf, size_t size, double t)
{
    return snprintf(buf, size, "%.1f C", t);
}
```

```text
--- Example 5.7: Storage that outlives the call
weekday_name(3) -> "Wednesday" (a string literal: static storage)
format_celsius(buf, 16, 21.5) -> "21.5 C" (6 chars, caller's buffer)
format_celsius(tiny, 4, 21.5) -> "21." (needed 6 chars, truncated)
```

With a 4-byte limit `snprintf` stores three characters and the
terminating `'\0'`, and reports that 6 characters were needed, so the
caller can detect truncation by comparing the result against the size.
This is the comparison of `strcpy` against `snprintf` from [Chapter 3](03-arrays-strings.md) in
another form: the callee is told how much room it has. The caller-buffer
pattern puts ownership where lifetime is obvious. The static pattern is
simple but shared: a function that returns a pointer to its own `static
char buf[...]` overwrites the previous result on each call and is not
safe to call from two threads, which is why POSIX added reentrant
versions of such library functions, `asctime_r` beside `asctime`.
(`strtok` is non-reentrant for a related reason: it returns pointers into
the caller's own string but keeps its position in hidden static state,
which `strtok_r` moves into a caller-supplied pointer.)

#### Pointers to Pointers

A pointer is an object too, so it has an address, and that address has
type "pointer to pointer". In `demo_pointers`:

```c
/* Pointer to pointer: pp -> ptr -> value. */
int **pp = &ptr;
printf("pointer to pointer: **pp = %d\n", **pp);
```

`*pp` is `ptr`, and `**pp` is `*ptr`, which is `value`. The picture is a
directory: `pp` tells you where to find the card that tells you where
`value` lives. The point of the extra level is not reading values twice
removed. It is that through `pp` you can change *which object `ptr`
points to*. That is the pass-by-value argument of the previous section
applied one level up: to let a function modify an `int`, pass `int *`;
to let it modify an `int *`, pass `int **`. [Chapter 8](08-data-structures.md)'s
`list_push_front(ListNode **head, int value)` takes the address of the
caller's head pointer for exactly this reason.

**Example 5.8** (Pointers to pointers). First the course's `**pp`, then
a redirect through `pp`. Then the standard library's best-known `char **`
parameter: `strtol(const char *nptr, char **endptr, int base)` (C11 §7.22.1.4)
stores, through `endptr`, a pointer to the first character it did not
consume, so a loop can parse a string piece by piece.

```c
const char *s = text;
char *end;
for (;;) {
    long v = strtol(s, &end, 10);
    if (end == s) break;         /* nothing consumed: no more numbers */
    got[count++] = v;
    s = end;
}
```

```text
--- Example 5.8: Pointers to pointers
**pp = 99
after *pp = &other: *ptr = 7
strtol over "12 345 6": 12, 345, 6; stopped at offset 8
```

The assignment `*pp = &other` never names `ptr`, yet `ptr` now points
at `other`. The `strtol` loop advances a *cursor* through the string;
each call reports how far it got, and the loop stops when a call
consumes nothing, at offset 8, the end of the string. The `char **`
type of `endptr` is a historical wart: the input is `const char *`, but
`endptr` is `char **`, so the library hands back a non-`const` pointer
into a string it promised not to change.
[§5.3.3](05-pointers.md#533-const-and-pointers) explains why C could not
do better.

#### Exercises

**Exercise 5.9.** Find the bug and give three fixes:
`char *greet(void) { char buf[16] = "hi"; return buf; }`

<details><summary>Answer</summary>

`buf` has automatic storage duration and dies when `greet` returns, so
the caller receives a dangling pointer. Fixes: return a pointer to a
string literal (`const char *greet(void) { return "hi"; }`); let the
caller pass a buffer and its size and fill it with `snprintf`; or
allocate with `malloc` and document that the caller must `free` the
result ([Chapter 7](07-dynamic-memory.md)). Declaring `buf` `static` also works but shares one
buffer among all calls.

</details>

**Exercise 5.10.** Write `void advance_past(const char **s, char c)`
that moves the caller's cursor `*s` to just after the first `c`, leaving
it unchanged if there is none. What is left of `"key=value"` after
`advance_past(&s, '=')`?

<details><summary>Answer</summary>

```c
static void advance_past(const char **s, char c)
{
    const char *hit = strchr(*s, c);
    if (hit != NULL) *s = hit + 1;
}
```

The cursor then points at `"value"`. The function takes `const char **`
because it changes the caller's pointer, not the characters.

</details>

**Exercise 5.11.** Predict `a` and `b`:
`int a = 1, b = 2; int *p = &a; int **pp = &p; *pp = &b; **pp = 5;`

<details><summary>Answer</summary>

`*pp = &b` makes `p` point at `b`, so `**pp = 5` stores into `b`. The
result is `a = 1`, `b = 5`.

</details>

**Exercise 5.12.** Is `free(NULL)` safe? Is `printf("%d", *p)` safe when
`p` is null? Is `&*p` safe when `p` is null?

<details><summary>Answer</summary>

`free(NULL)` does nothing (C11 §7.22.3.3p2), so cleanup code may call it
unconditionally. `*p` with a null `p` is undefined (§6.5.3.2p4). `&*p` is
defined and equals `p`, because §6.5.3.2p3 says that neither `&` nor `*`
is evaluated in that combination.

</details>

## 5.2 Pointer Arithmetic and Arrays

C lets you add integers to pointers and subtract pointers from each
other. This arithmetic is what array subscripting is made of, and it is
also where the standard draws its sharpest line between defined and
undefined behaviour.

### 5.2.1 Arithmetic Scales by the Pointed-to Type

Pointer arithmetic counts in elements, not bytes. This section shows the
scaling, the identity that makes `a[i]` a pointer operation, and the
subtraction that turns a pointer back into an index.

#### p + 1 Moves by sizeof *p

If `p` points to element `i` of an array, `p + k` points to element
`i + k` (C11 §6.5.6p8). The compiler multiplies `k` by the size of the
referenced type, so the same source text `p + 1` adds 1 to the address
for a `char *`, 4 for an `int *` and 48 for a `Student *`. On the street
of [§5.1.1](05-pointers.md#511-objects-addresses-and-the-address-of-operator),
`p + 1` means "the next house", whatever its width. This is also why
arithmetic on `void *` is not allowed in ISO C (GCC accepts it as an
extension and `-pedantic` warns): a `void` has no size, so "the next
one" means nothing.

**Example 5.9** (p + 1 advances by sizeof *p). The program forms `a + 1`
for arrays of four types and measures the step in bytes, by converting
both pointers to `char *`:

```text
--- Example 5.9: p + 1 advances by sizeof *p
p+1 advances: char 1, int 4, double 8, Student 48 bytes
(ia + 1) - ia = 1 element, not 4 bytes
```

The `Student` step of 48 bytes includes 4 bytes of padding between `id`
and `gpa` ([Chapter 6](06-structs-enums-unions.md) explains why), and pointer arithmetic includes it
automatically. Measuring through `char *` is legitimate because any
object may be viewed as an array of bytes (C11 §6.3.2.3p7), so both
converted pointers point into the same byte array.

#### Subscripting Is Pointer Arithmetic

The subscript operator is defined in terms of pointers: `E1[E2]` is
identical to `(*((E1)+(E2)))` (C11 §6.5.2.1p2). When `arr` is an array, the
expression `arr[i]` first converts `arr` to a pointer to its first
element (the *decay* of [Chapter 3](03-arrays-strings.md)), adds `i`, and dereferences. Indexing
is therefore not a special array operation at all, and the course's
`demo_pointers` says so in a comment: "arr[i] is literally *(arr + i)".

```c
int arr[] = { 10, 20, 30, 40 };
int *p = arr;                   /* arrays decay to a pointer to [0] */
for (size_t i = 0; i < ARRAY_LEN(arr); i++) {
    printf("%d ", *(p + i));
}
```

**Example 5.10** (Subscripting is pointer arithmetic). The pointer walk
from `demo_pointers`, four spellings of one element, and a walk that
increments the pointer itself:

```text
--- Example 5.10: Subscripting is pointer arithmetic
pointer walk : 10 20 30 40
arr[2] = 30, *(arr + 2) = 30, 2[arr] = 30, p[2] = 30
increment walk: 10 20 30 40
```

`2[arr]` compiles because addition is commutative: it is `*(2 + arr)`.
Nobody should write it, but it proves the definition. `p[2]` shows that
subscripts work on any pointer, not only on arrays. The increment walk,
`for (const int *q = arr; q != arr + 4; q++)`, is the idiom of
[§5.2.2](05-pointers.md#522-the-bounds-of-an-array).

#### Pointer Subtraction and ptrdiff_t

Subtracting two pointers into the same array gives the number of
elements between them, as a value of the signed type `ptrdiff_t` from
`<stddef.h>` (C11 §6.5.6p9). It is the inverse of addition: if `q == p + k`
then `q - p == k`. The course's `find_max_ptr` returns a pointer to the
largest element, and the caller recovers the index by subtraction:

```c
static int *find_max_ptr(int *arr, size_t len)
{
    int *best = &arr[0];
    for (size_t i = 1; i < len; i++) {
        if (arr[i] > *best) {
            best = &arr[i];
        }
    }
    return best;
}
```

**Example 5.11** (find_max_ptr and pointer subtraction). The
`demo_pointers` call, then the tie case from THEORY.md's test sketch:

```text
--- Example 5.11: find_max_ptr and pointer subtraction
max element is 40 at index 3
after zeroing max: [10, 20, 30, 0]
ties {5, 9, 2, 9}: find_max_ptr returns index 1 (first occurrence)
sizeof(ptrdiff_t) = 8, PTRDIFF_MAX = 9223372036854775807
```

The course prints the index with `%td`, the conversion for `ptrdiff_t`.
`*max = 0` modifies the array through the returned pointer, which a
function returning only the value could not offer. Ties go to the first
occurrence because the comparison is strict (`>`). `find_max_ptr`
assumes `len ≥ 1`: with an empty array, `&arr[0]` is a one-past-the-end
pointer and the caller's `*max` would be undefined. Subtraction is
defined only when both pointers point into (or one past) the same array
object, and only if the result fits in `ptrdiff_t`; on LP64 it is
64 bits, so the limit is never reached in practice.

#### Exercises

**Exercise 5.13.** For `short s[8]` and `long long q[8]`, what are
`(char *)(s + 3) - (char *)s` and `(char *)(q + 3) - (char *)q`?

<details><summary>Answer</summary>

6 and 24 bytes: `3 × sizeof(short)` and `3 × sizeof(long long)`, with
`sizeof(short) = 2` and `sizeof(long long) = 8` on our platform.

</details>

**Exercise 5.14.** Explain why `3[arr]` compiles and means `arr[3]`.

<details><summary>Answer</summary>

`E1[E2]` is defined as `*((E1)+(E2))` (C11 §6.5.2.1p2), and adding an
integer to a pointer is allowed in either order (§6.5.6p2). So `3[arr]`
is `*(3 + arr)`, which is `*(arr + 3)`.

</details>

**Exercise 5.15.** Write `ptrdiff_t index_of(const int *arr, size_t len,
int key)` with a pointer loop, returning `-1` if `key` is absent. Test it
on `{3, 1, 4, 1, 5, 9}` with keys 9 and 7.

<details><summary>Answer</summary>

```c
for (const int *p = arr; p != arr + len; p++) {
    if (*p == key) return p - arr;
}
return -1;
```

Key 9 gives 5, key 7 gives `-1`. Key 1 gives 1, the first occurrence.

</details>

**Exercise 5.16.** Change one character of `find_max_ptr` so that ties
return the *last* occurrence. What does `{5, 9, 2, 9}` give then?

<details><summary>Answer</summary>

Use `>=` instead of `>`. Every later equal element then replaces
`best`, and the result is index 3.

</details>

### 5.2.2 The Bounds of an Array

The standard does not merely forbid reading outside an array. It
forbids even *computing* most pointers outside it. This section states
the rule, shows the idioms that respect it, and shows a common loop that
does not.

#### From the Start to One Past the End

THEORY.md puts the rule in one line: pointer arithmetic is defined only
inside an array (C11 §6.5.6p8). For a pointer into an array of `n` elements,
`p + k` is defined only if the result lies between the first element and
*one past the last*. The one-past-the-end pointer may be formed,
compared and subtracted, but not dereferenced. A non-array object counts
as an array of one element (§6.5.6p7), so `&x + 1` is valid too.

The one-past-the-end exception exists for loops. It is the street's end
sign: you can point at it and say "stop when you get there", but there
is no house to knock on. It allows the *half-open range* `[begin, end)`,
which C++ iterators use and which every C function that takes a
pointer and a length describes: the range contains
`begin` and excludes `end`, its length is `end - begin`, and the empty
range is simply `begin == end`.

**Example 5.12** (Half-open ranges and the one-past-the-end pointer).

```c
static long sum_range(const int *begin, const int *end)
{
    long total = 0;
    for (const int *p = begin; p != end; p++) {
        total += *p;
    }
    return total;
}
```

```text
--- Example 5.12: Half-open ranges and the one-past-the-end pointer
sum over [a, a + 8)      = 31, end - begin = 8
sum over [a + 2, a + 5)  = 10
sum over [a + 8, a + 8)  = 0 (empty range)
```

The array is `{3, 1, 4, 1, 5, 9, 2, 6}`. The total 31 agrees with the
course's `array_sum`, and the middle range covers `a[2]`, `a[3]`, `a[4]`
= 4 + 1 + 5. The loop never dereferences `end`. Half-open ranges also
split without overlap or gaps: `[a, m)` and `[m, end)` cover the array
exactly, which is why binary search and merge sort in [Chapter 9](09-algorithms.md) are
written with them.

#### Out-of-Range Arithmetic Is Undefined Without a Dereference

Anything outside `[start, one past the end]` is undefined behaviour,
*even if never dereferenced*: `p - 1` at the start, or `p + 2` past the
end. The rule surprises programmers who think of pointers as integers,
because on x86-64 the subtraction is just an instruction that cannot
fail. The reasons are historical and current. On segmented machines,
`a - 1` could wrap around inside a segment or trap when loaded into an
address register. Today, the rule licenses the optimizer: from
`p + k` being valid it may conclude that `k` is in range or that `p + k
> p`, and fold comparisons accordingly.

THEORY.md's first exercise asks whether this backward loop is correct:

```c
for (int *p = a + n - 1; p >= a; p--)    /* WRONG: final p-- forms a - 1 */
    use(*p);
```

It is not. After `a[0]` is processed, `p--` forms `a - 1`, which is
undefined, and the comparison `p >= a` then compares an invalid pointer.
(For `n == 0` the very first `a + n - 1` is already `a - 1`.) THEORY.md's
suggested fix, `for (int *p = a + n; p-- > a; )`, has the same defect:
postfix `--` decrements `p` even when the comparison `a > a` fails, so
the last test forms `a - 1` too. That idiom is correct with an
*unsigned index*, `for (size_t i = n; i-- > 0; )`, because unsigned
arithmetic wraps by definition (C11 §6.2.5p9), but not with pointers. A
correct pointer version decrements only after a successful test.

**Example 5.13** (Walking backwards without forming a - 1).

```c
for (const int *p = a + n; p != a; ) {
    --p;
    printf("%d ", *p);
}
for (size_t i = n; i-- > 0; ) {
    printf("%d ", a[i]);
}
```

```text
--- Example 5.13: Walking backwards without forming a - 1
pointer loop : 6 2 9 5 1 4 1 3
index loop   : 6 2 9 5 1 4 1 3
```

The pointer loop starts at one past the end, a valid value, and stops
when `p` reaches `a`, so the smallest pointer it ever forms is `a`
itself. The index loop's final test leaves `i` at `SIZE_MAX`, a defined
unsigned value that is never used as a subscript. Neither UBSan nor
AddressSanitizer would catch the wrong version at run time: forming
`a - 1` does not touch memory and does not wrap the address space, so
only reading the code reveals it.

#### Comparing Pointers

The equality operators `==` and `!=` work on any two pointers of
compatible type and on null pointers (C11 §6.5.9p6). The relational
operators `<`, `<=`, `>`, `>=` are defined only for pointers into the
same array (or one past it), or into the same structure (§6.5.8p5).
Comparing pointers into two unrelated objects with `<` is undefined in
C11, even though every mainstream compiler simply compares addresses.

**Example 5.14** (Relational comparison inside one array). `reverse_ptr`
reverses an array with two pointers that walk towards each other, the
pointer form of the course's index-based `array_reverse`:

```c
int *lo = arr, *hi = arr + len - 1;
while (lo < hi) {
    swap(lo++, hi--);
}
```

```text
--- Example 5.14: Relational comparison inside one array
reverse_ptr({1, 2, 3, 4, 5}) -> [5, 4, 3, 2, 1]
&u == &v: false (equality across objects is defined)
a < a + 5: true, a + 5 > a + 2: true
```

`reverse_ptr` returns early when `len < 2`, which is not only an
optimization: with `len == 0`, `arr + len - 1` would form `arr - 1`. The
course's `array_reverse` has the same guard for the unsigned version of
the problem, where `len - 1` would wrap to `SIZE_MAX`. For an odd
length the two pointers meet on the middle element; for an even length
`hi` ends one element below `lo`. Either way both stay inside the
array. GCC and Clang can check cross-object
comparisons at run time with `-fsanitize=address,pointer-compare,pointer-subtract`
together with the environment setting
`ASAN_OPTIONS=detect_invalid_pointer_pairs=1`, the sanitizer job of
THEORY.md's test sketch.

#### Exercises

**Exercise 5.17.** Is `for (int *p = a + n - 1; p >= a; p--)` correct?
Rewrite it so that it is.

<details><summary>Answer</summary>

No. The last `p--` forms `a - 1`, which is undefined (C11 §6.5.6p8), and
for `n == 0` the initializer already does. The often-quoted fix
`for (int *p = a + n; p-- > a; )` still forms `a - 1` on the final
test. Correct versions: `for (int *p = a + n; p != a; ) { --p; ... }`,
or an unsigned index, `for (size_t i = n; i-- > 0; )`.

</details>

**Exercise 5.18.** For `int a[5]`, which of these are defined:
`a + 5`, `*(a + 5)`, `a + 6`, `a - 1`, `&a[5]`?

<details><summary>Answer</summary>

`a + 5` is defined (one past the end). `*(a + 5)` is undefined.
`a + 6` and `a - 1` are undefined even without a dereference. `&a[5]`
is defined and equal to `a + 5`: by C11 §6.5.3.2p3, `&a[5]` is evaluated as
`a + 5`, and the `*` hidden in `[]` is not performed.

</details>

**Exercise 5.19.** Write `size_t count_if(const int *begin, const int
*end, bool (*pred)(int))` over a half-open range. How many even values
does `{3, 1, 4, 1, 5, 9, 2, 6}` contain?

<details><summary>Answer</summary>

```c
size_t n = 0;
for (const int *p = begin; p != end; p++) {
    if (pred(*p)) n++;
}
return n;
```

Three: 4, 2 and 6. The `pred` parameter is a function pointer
([§5.4](05-pointers.md#54-function-pointers)).

</details>

**Exercise 5.20.** Why is `p == q` always defined for two valid object
pointers of the same type, while `p < q` is not?

<details><summary>Answer</summary>

Equality has a meaning for any two objects: same object or not
(C11 §6.5.9p6). Order has a meaning only within one array or structure,
where it reflects element or member order (§6.5.8p5). Between unrelated
objects the standard gives no order, because on segmented or tagged
architectures addresses need not be totally ordered.

</details>

### 5.2.3 Arrays Versus Pointers

Arrays and pointers are used together so constantly that it is easy to
believe they are the same thing. They are not, and the differences show
up in `sizeof`, in `&`, and in function parameters.

#### Decay and Its Three Exceptions

An expression of array type is converted to a pointer to its first
element in almost every context (C11 §6.3.2.1p3). The exceptions are the
operand of `sizeof`, the operand of unary `&`, and a string literal used
to initialize an array. (C11's text also lists `_Alignof`, but `_Alignof` accepts only a type
name, never an expression, so C17 removed it from the list.) An array is the terrace of houses itself; a
pointer is a note with one house's address on it. You can measure the
terrace (`sizeof arr`), or take the address of the whole terrace
(`&arr`), and in both cases no decay happens.

**Example 5.15** (Arrays are not pointers).

```text
--- Example 5.15: Arrays are not pointers
sizeof arr = 16, sizeof p = 8, ARRAY_LEN(arr) = 4
arr + 1 is 4 bytes on, &arr + 1 is 16 bytes on
type of arr after decay: int *; type of &arr: int (*)[4]
```

The type names come from a C11 `_Generic` selection that maps a type to
a string. `arr` and `&arr` have the same address but different types:
`int *` against `int (*)[4]`, "pointer to array of 4 int". Arithmetic
scales by the referenced type, so `&arr + 1` steps over the whole
16-byte array. The course's `ARRAY_LEN(a)` macro, `sizeof(a) /
sizeof((a)[0])`, relies on the `sizeof` exception and is therefore
"only valid on true arrays, never on pointers", as its comment says.

#### Array Parameters Are Pointers

A function parameter declared with array type is *adjusted* to a
pointer (C11 §6.7.6.3p7). `void f(int a[10])` declares exactly the same
function as `void f(int *a)`; the 10 is ignored. Inside, `sizeof a` is
the size of a pointer, and GCC warns about it
(`-Wsizeof-array-argument`, on by default). This is why every course
function that takes an array also takes its length, as `array_sum(const
int *arr, size_t len)` does. C99's `int a[static 10]` adds a promise
that at least ten elements exist, which compilers may check at call
sites.

**Example 5.16** (Array parameters are pointers). `param_type(int
a[10])` returns `_Generic` on its parameter. A two-dimensional array
decays once, to a pointer to its first row
([§4.1.2](04-matrices.md#412-row-major-layout)):

```text
--- Example 5.16: Array parameters are pointers
inside param_type(int a[10]), a has type int *
int m[3][3] decays to int (*)[3]; m + 1 is 12 bytes on
array_sum(arr, ARRAY_LEN(arr)) = 55
```

`m + 1` steps over one row of three `int`s, 12 bytes. The comparison
with Python is instructive: a Python list carries its length, so
`len(lst)` works anywhere. A C array carries its length only in its
*type*, and that type is lost the moment the array is passed to a
function. The pointer that arrives knows where the data starts and
nothing about where it ends.

#### Exercises

**Exercise 5.21.** Predict `sizeof s`, `sizeof t`, `strlen(s)` and
`strlen(t)` for `char s[] = "hello";` and `const char *t = "hello";`.

<details><summary>Answer</summary>

6, 8, 5, 5. `s` is an array of six `char`s including the terminating
`'\0'`; `t` is a pointer. Both strings have five characters before the
terminator.

</details>

**Exercise 5.22.** Find the bug:
`long total(int a[]) { long s = 0; for (size_t i = 0; i < ARRAY_LEN(a); i++) s += a[i]; return s; }`.
How many elements does it sum on our platform?

<details><summary>Answer</summary>

`a` is an `int *`, so `ARRAY_LEN(a)` is `sizeof(int *) / sizeof(int) =
8 / 4 = 2`, whatever the caller's array holds. GCC warns with
`-Wsizeof-pointer-div`. Pass the length as a separate parameter.

</details>

**Exercise 5.23.** For `int m[3][4]`, how many bytes apart are `m` and
`m + 1`? `&m` and `&m + 1`?

<details><summary>Answer</summary>

`m` decays to `int (*)[4]`, so `m + 1` is one row on: 16 bytes. `&m` is
`int (*)[3][4]`, so `&m + 1` is the whole matrix on: 48 bytes.

</details>

**Exercise 5.24.** Declare a pointer `row` to an array of four `double`s
and make it point at row 2 of `double g[3][4]`. How do you write element
`g[2][1]` through it?

<details><summary>Answer</summary>

`double (*row)[4] = &g[2];` (equivalently `g + 2`). Then `(*row)[1]`,
or `row[0][1]`, is `g[2][1]`. The parentheses in the declaration are
required: `double *row[4]` is an array of four pointers.

</details>

## 5.3 Provenance, Aliasing and restrict

So far a pointer has been an address with a type. This sub chapter shows
that the abstract machine tracks more: where a pointer came from, which
other pointers may reach the same object, and what the program has
promised about writing through it. Optimizers depend on all three.

### 5.3.1 Pointer Provenance

Two pointers can hold the same bits and still not be interchangeable.
This section explains why, and what that means for code that converts
pointers to integers.

#### A Pointer Is More Than an Address

THEORY.md states the idea directly: a pointer carries the identity of
the object it was derived from, its *provenance*. The standard says a
one-past-the-end pointer *may compare equal* to the address of an
adjacent object (C11 §6.5.9p6). Even when it does, writing through it is
undefined, because it was derived from the first object and may not be
dereferenced (§6.5.6p8). The analogy is a key cut for one house: the
house next door may happen to have the same lock, but the key does not
give you the right to enter it.

**Example 5.17** (Same address, different provenance).

```c
struct Pair { int x[4]; int y[4]; };
struct Pair pair;
int *past_x = pair.x + 4;   /* legal to form and compare, not to dereference */
```

```text
--- Example 5.17: Same address, different provenance
pair.x + 4 == pair.y ? yes (same bits, different provenance)
past_x - pair.x = 4; offsetof(struct Pair, y) = 16
```

There is no padding between the members, so `y` starts exactly where
`x` ends, at offset 16, and the equality holds on this machine. Yet
`*past_x = 1` would be undefined. The program does not execute it.

#### What the Optimizer Concludes

Provenance is not pedantry; compilers rely on it. If `p` was derived
from `pair.x`, a store through `p` cannot modify `pair.y`, so a value of
`pair.y[0]` held in a register survives the store and need not be
reloaded. The fragment below, which is never run, can print the old
value of `pair.y[0]` at `-O2` even though the store "hit" its address:

```c
int *p = pair.x + 4;
pair.y[0] = 1;
*p = 2;                  /* undefined: p may not be dereferenced */
printf("%d\n", pair.y[0]);   /* the compiler may print 1 */
```

When code genuinely needs to move between members by byte offsets, the
defined route is to start from a pointer to the *whole* object, whose
provenance covers every member. A `char *` to a struct may reach every
byte of it (C11 §6.3.2.3p7), and `offsetof` from `<stddef.h>` gives the
member's byte offset.

**Example 5.18** (Reaching y through the whole object).

```c
unsigned char *base = (unsigned char *)&pair;
int *py = (int *)(base + offsetof(struct Pair, y));
*py = 50;
```

```text
--- Example 5.18: Reaching y through the whole object
via (char *)&pair + offsetof(y): pair.y[0] = 50
memcpy from byte 16 of pair reads 50
```

The address computed here is the same as `pair.x + 4`, but its history
is different. This is exactly the advice of
[§4.1.3](04-matrices.md#413-indexing-beyond-a-row-the-formal-rule) for matrices:
compute through `(char *)m`, the whole object, rather than running a
row pointer past the end of its row.

#### Integers and Pointers: uintptr_t

A pointer may be converted to an integer and back; the mapping is
implementation-defined (C11 §6.3.2.3p5–6). The optional types `intptr_t`
and `uintptr_t` of `<stdint.h>` are wide enough that a `void *`
converted to one and back "will compare equal to the original pointer"
(§7.20.1.4p1). Programs use this to test alignment, to hash pointers,
or to store tag bits in the low bits of aligned addresses.

**Example 5.19** (Round trip through uintptr_t).

```text
--- Example 5.19: Round trip through uintptr_t
(double *)(void *)(uintptr_t)p == p: yes, *back = 2.0
address mod _Alignof(double) = 0; integer distance d[1]-d[0] = 8
```

The guarantee is stated for `void *`, so the program converts through
`void *` in both directions. That the integer difference of two
addresses equals their byte distance is true of GCC on x86-64, not of
C. Round trips are where the provenance rules are subtle: once a
pointer has been an integer, which object may it reach? Memarian,
Sewell and colleagues formalized an answer, the *PNVI-ae-udi* model:
an integer carries no provenance, and on conversion back to a pointer
it picks up the provenance of an object whose address was previously
*exposed* by a pointer-to-integer cast. The C committee has taken the
model up as a Technical Specification, ISO/IEC TS 6010.

#### Exercises

**Exercise 5.25.** Why is "the two pointers compare equal" not enough
to conclude that they can be used interchangeably?

<details><summary>Answer</summary>

Equality compares addresses, but the right to access an object comes
from provenance. A one-past-the-end pointer of one array may equal a
pointer to the next object (C11 §6.5.9p6) and still may not be dereferenced
(§6.5.6p8), and the optimizer may assume it does not alias that object.

</details>

**Exercise 5.26.** For `struct Pair { int x[4]; int y[4]; } s;`, what
is `offsetof(struct Pair, y)`? Write a defined expression for a pointer
to `s.y[0]` that starts from `&s`.

<details><summary>Answer</summary>

16. `(int *)((unsigned char *)&s + offsetof(struct Pair, y))`. The
`unsigned char *` derived from `&s` may reach every byte of `s`. Of
course `&s.y[0]` is simpler; the byte route matters in generic code
that has only an offset.

</details>

**Exercise 5.27.** Is `(int *)(uintptr_t)p == p` guaranteed for an
`int *p`? What does the standard guarantee instead?

<details><summary>Answer</summary>

Not in so many words. C11 §7.20.1.4p1 guarantees the round trip for
`void *`: `(int *)(void *)(uintptr_t)(void *)p` compares equal to `p`.
On every mainstream platform the direct version works too, and
`uintptr_t` itself is optional, though present everywhere that matters.

</details>

### 5.3.2 Aliasing and the restrict Qualifier

Two lvalues *alias* when they refer to the same object. Aliasing is what
pointers are for, and it is also what makes them expensive to optimize.

#### When Two Pointers Name the Same Object

A function that receives two pointers usually cannot know whether they
point to the same object. It must then behave correctly in both cases,
and the compiler must generate code that does.

**Example 5.20** (Aliasing changes the answer).

```c
static void add_twice(int *a, const int *b) { *a += *b; *a += *b; }
static int update_and_read(int *p, int *q) { *q = 1; *p = 2; return *q; }
```

```text
--- Example 5.20: Aliasing changes the answer
add_twice(&x, &y) with x = y = 1: x = 3
add_twice(&x, &x) with x = 1:     x = 4
update_and_read(&a, &b) = 1, update_and_read(&a, &a) = 2
```

When `a` and `b` alias, the first `*a += *b` also changes `*b`, so the
second adds 2 instead of 1. Because of that possibility the compiler
must reload `*b` after the first store, and in `update_and_read` it
must reload `*q` after `*p = 2` rather than return the constant 1. The
`const` in `add_twice` does not help: it says that `add_twice` will not
write through `b`, not that nobody else will write to `*b`. [Chapter 6](06-structs-enums-unions.md)
adds the other half of the story, the *strict aliasing* rule (C11 §6.5p7),
which lets the compiler assume that an `int *` and a `float *` never
alias.

#### The restrict Promise

C99 added the qualifier `restrict` (C11 §6.7.3.1) to let the programmer
rule aliasing out. THEORY.md summarizes it as "during the block, the
object reached through a restrict pointer is accessed only through that
pointer". The precise rule is narrower: if an object accessed through a
`restrict` pointer is *modified* during the block, then every access to
that object in the block must go through that pointer (or pointers
based on it). Objects that are only read may be reached through several
`restrict` pointers. A `restrict` pointer is an exclusive key: while you
hold it, nobody else changes what is behind the door, and the compiler
may keep values in registers and reorder loads and stores accordingly.

THEORY.md's example is the BLAS routine `axpy`, `y ← a·x + y`:

```c
static void axpy(size_t n, double a, const double *restrict x, double *restrict y)
{
    for (size_t i = 0; i < n; i++) {
        y[i] += a * x[i];
    }
}
```

**Example 5.21** (restrict in axpy and dot). `axpy` on two separate
arrays, and a dot product whose two `restrict` parameters receive the
*same* array:

```text
--- Example 5.21: restrict in axpy and dot
axpy(4, 2.0, x, y): y = {12, 24, 36, 48}
dot(4, x, x) = 30 (both restrict, read-only: allowed)
```

`dot(4, x, x)` is `1 + 4 + 9 + 16 = 30`, and the call is valid because
nothing is modified. Calling `axpy(n, a, x, x)` would be undefined.
Without `restrict`, GCC at `-O3` still vectorizes `axpy`, but it first
emits a runtime check that compares the address ranges of `x` and `y`
and falls back to a scalar loop when they overlap; with `restrict` the
check disappears. Fortran has always made this assumption about array
arguments, which is one reason Fortran compilers vectorized numerical
loops long before C compilers could.

#### memcpy Versus memmove

The standard library declares `void *memcpy(void *restrict s1, const
void *restrict s2, size_t n)`, and states that copying between
overlapping objects is undefined (C11 §7.24.2.1p2); the `restrict` in the
prototype expresses the same contract. `memmove` (§7.24.2.2) has no
`restrict` and works "as if" through a temporary array, so it handles
overlap. The freedom matters: `memcpy` may copy forwards, backwards, or
in wide blocks in any order.

**Example 5.22** (memmove versus a forward copy on overlap).
`forward_copy` is a byte loop of the kind a naive `memcpy` might use;
calling it on overlapping buffers is defined because it is the
program's own loop.

```text
--- Example 5.22: memmove versus a forward copy on overlap
memmove(buf + 2, buf, 5)      -> 121234589
forward_copy(buf + 2, buf, 5) -> 121212189
memmove(buf, buf + 2, 5)      -> 345676789
```

Copying `"12345"` two places to the right, the forward loop reads
`buf[2]` after it has already overwritten it, so the pattern `12`
smears across the destination. `memmove` gives the result of copying
through a temporary: in effect it copies backwards in that case and
forwards in the other, which the third line shows. This is
why THEORY.md's third exercise says `memmove` can be implemented with
one comparison of the two pointers "in practice, but not in strictly
conforming C": the relational comparison of pointers into different
objects is undefined (C11 §6.5.8p5). The library itself may compare
addresses as integers, because it is part of the implementation and
knows the platform's rules.

#### Exercises

**Exercise 5.28.** Write `axpy` with and without `restrict` and compare
the output of `gcc -O3 -S`. Find the runtime overlap check in the
version without.

<details><summary>Hint</summary>

Look, before the vector loop, for a comparison of `x + n` against `y`
(and `y + n` against `x`), followed by a branch to a scalar loop. The
`restrict` version goes straight to the vector loop.

</details>

**Exercise 5.29.** Explain why `memmove` can be implemented with a
single comparison of the two pointers in practice, but not in strictly
conforming C.

<details><summary>Answer</summary>

If `dst < src`, a forward copy is safe; otherwise a backward copy is.
But `dst < src` for pointers into different objects is undefined
(C11 §6.5.8p5), and the buffers passed to `memmove` are often different
objects. Real implementations compare the addresses as integers, which
the implementation is allowed to do for itself.

</details>

**Exercise 5.30.** Predict `update_and_read(&a, &b)` and
`update_and_read(&a, &a)`, and say what the compiler could do if both
parameters were declared `restrict`.

<details><summary>Answer</summary>

1 and 2. With `restrict`, the second call is undefined, and the
compiler may compile the function as `*q = 1; *p = 2; return 1;`.

</details>

**Exercise 5.31.** Is `dot(n, x, x)` valid when both parameters are
`const double *restrict`? Is `axpy(n, a, x, x)`?

<details><summary>Answer</summary>

`dot(n, x, x)` is valid: `restrict` constrains only objects that are
modified, and `dot` modifies nothing. `axpy(n, a, x, x)` is undefined,
because `y` modifies objects that are also accessed through `x`.

</details>

### 5.3.3 const and Pointers

`const` is the other promise a pointer declaration can make. With
pointers it can apply to two different things, and the placement
decides which.

#### Reading Pointer Declarations

In `const int *p` the `const` belongs to the `int`: `p` is a *pointer
to const int*, so `*p = 1` is an error, but `p` itself may be
reassigned. In `int *const q` it belongs to the pointer: `q` is a
*const pointer to int*, fixed in place, but `*q` may be written. The
reliable reading rule is to start at the name and read outwards, right
before left: `q` is a const pointer to int; `p` is a pointer to int
that is const. `const int *const r` fixes both. Picture a museum
display: `const int *` is a window you may walk past from case to case
but never reach through; `int *const` is a hatch fixed to one case that
you may reach through.

**Example 5.23** (Where const goes).

```c
const int *p = &a;     /* pointer to const int */
p = &b;                /* fine: the pointer itself may change */
int *const q = &a;     /* const pointer to int */
*q = 5;                /* fine: the int may change */
```

```text
--- Example 5.23: Where const goes
const int *p = &b: *p = 2; int *const q = &a after *q = 5: a = 5
type of p: const int *, type of q: int *
```

`_Generic` reports `q` as plain `int *` because its controlling
expression undergoes lvalue conversion, which drops *top-level*
qualifiers, the ones that apply to the pointer itself. A
pointer-to-const does not make the object constant: `a` was changed
through `q` while `p` could have been pointing at it.

#### const-Correct Interfaces

A parameter of type `const T *` documents that the function only reads
through it, and lets callers pass pointers to `const` data. Conversion
from `int *` to `const int *` is implicit (C11 §6.3.2.3p2); the reverse
needs a cast, and modifying an object *defined* `const` through such a
cast is undefined (§6.7.3p6). The course's array readers, `array_sum`,
`array_max` and `print_int_array`, all take `const int *`; `swap` and
`find_max_ptr` take `int *` because they write.

String literals are the famous hole. Their type is `char[N]`, not
`const char[N]`, for compatibility with pre-standard C, but modifying
one is undefined (C11 §6.4.5p7): literals may live in read-only memory, and
equal literals may share storage. Point at them with `const char *`.
The library has a hole of its own: `char *strchr(const char *s, int c)`
returns a non-`const` pointer into a string it promised not to modify,
because C has no way to say "the same qualifiers as the argument".

**Example 5.24** (const-correct interfaces).

```text
--- Example 5.24: const-correct interfaces
strchr("hello, world", ',') at offset 5; my_strlen = 12
char s[] = "hello"; s[0] = 'j' -> "jello" (an array copy may be modified)
array_sum(view, 3) = 12 through a const int * view
```

`char s[] = "hello"` copies the literal into a modifiable array of six
`char`s, so changing `s[0]` is fine; `char *s = "hello"` would point at
the literal itself. The course's `my_strlen(const char *s)` accepts
both. The `strtol` `endptr` of
[§5.1.3](05-pointers.md#513-null-invalid-pointers-and-pointers-to-pointers)
is the same hole: a `const char **` parameter would have rejected
callers holding `char *` cursors, because `char **` does not convert to
`const char **` (doing so would let a `const char *` be stored where a
`char *` was expected).

#### Exercises

**Exercise 5.32.** Read the declaration `const char *const *names`.
Which assignments are allowed: `names = 0`, `*names = 0`, `**names =
'x'`?

<details><summary>Answer</summary>

`names` is a pointer to a const pointer to const char. Only
`names = 0` is allowed. `*names` is a `const` pointer, and `**names` is
a `const char`.

</details>

**Exercise 5.33.** Find the bug: `char *s = "hello"; s[0] = 'j';`

<details><summary>Answer</summary>

`s` points at a string literal, and modifying a literal is undefined
(C11 §6.4.5p7). On Linux literals are in a read-only segment and the store
crashes. Fix: `char s[] = "hello";` makes a modifiable copy. Declaring
`const char *s` makes the compiler reject the store.

</details>

**Exercise 5.34.** Why does `strchr` take `const char *` but return
`char *`?

<details><summary>Answer</summary>

It must accept both modifiable and `const` strings, and it must return a
pointer the caller can write through when the string was modifiable. C11
cannot express "same qualifiers as the argument", so the return type is
the permissive one, and the burden of not writing through it when the
input was `const` falls on the caller. C23 makes `strchr` and similar
functions generic, so the result keeps the argument's qualifier.

</details>

**Exercise 5.35.** Count the commas in `"a,b,,c"` with a loop around
`strchr`.

<details><summary>Answer</summary>

```c
size_t n = 0;
while ((s = strchr(s, ',')) != NULL) {
    n++;
    s++;
}
```

Three. The `s++` steps past each comma found, so the next search starts
after it.

</details>

## 5.4 Function Pointers

A function has an address too. A pointer to it can be stored, passed
and called, which gives C its version of higher-order functions:
callbacks, comparators and tables of operations.

### 5.4.1 Functions as Values

This section declares function pointers, tames their syntax with
`typedef`, and uses the most famous callback in the library, `qsort`'s
comparator.

#### Declaring and Calling Function Pointers

The course's `apply_operation` takes the operation itself as a
parameter:

```c
static int op_add(int a, int b) { return a + b; }
static int op_sub(int a, int b) { return a - b; }
static int op_mul(int a, int b) { return a * b; }

static int apply_operation(int a, int b, int (*op)(int, int))
{
    return op(a, b);
}
```

The declarator `int (*op)(int, int)` reads, from the name outwards,
"`op` is a pointer to a function taking two `int`s and returning
`int`". The parentheses around `*op` matter: `int *op(int, int)`
declares a function returning `int *`. A function name used as a value
decays to a pointer to the function (C11 §6.3.2.1p4), just as an array name
decays, so `op_add` and `&op_add` are the same pointer. A call needs a
pointer to function (§6.5.2.2p1), so `op(a, b)` and `(*op)(a, b)` are
equivalent; `*op` designates the function, which decays straight back.

**Example 5.25** (apply_operation).

```text
--- Example 5.25: apply_operation
apply_operation(6, 7, op_add) = 13
apply_operation(6, 7, op_sub) = -1
apply_operation(6, 7, op_mul) = 42
fp == fq: yes; fp(6, 7) = 42, (*fp)(6, 7) = 42, (**fp)(6, 7) = 42
```

A function pointer is like a phone number for a service: whoever holds
it can call, without knowing who answers. Compared with Python, where
functions are objects and `lambda` builds new ones at run time, C
function pointers can only point to functions written in the program
and carry no captured variables; the next section shows how C makes up
for the missing closures.

#### typedef and Functions That Return Functions

The declarator syntax becomes hard to read when function pointers
appear in return types. A `typedef` names the type once:

```c
typedef int (*BinOp)(int, int);

static BinOp op_for(char symbol)
{
    switch (symbol) {
    case '+': return op_add;
    case '-': return op_sub;
    case '*': return op_mul;
    default:  return NULL;
    }
}

/* The same function declared without the typedef. */
static int (*op_for_raw(char symbol))(int, int);
```

`op_for_raw` is a function taking a `char` and returning a pointer to a
function taking two `int`s and returning `int`. The standard library's
`signal` has exactly this shape, and its declaration is the usual
argument for the `typedef`.

**Example 5.26** (A function that returns a function). A tiny
calculator for single-digit expressions:

```text
--- Example 5.26: A function that returns a function
8+5 -> 13
8-5 -> 3
8*5 -> 40
8/5 -> no operation for '/'
```

`op_for` returns `NULL` for an unknown symbol, and the caller checks
before calling: a call through a null function pointer is undefined and
crashes on Linux.

#### qsort and Its Comparator

`qsort` (C11 §7.22.5.2) sorts an array of any element type. It knows only
the base address, the count, the element size, and a comparator
`int (*compar)(const void *, const void *)` that returns a negative,
zero or positive value. The course's comparators for [Chapter 9](09-algorithms.md):

```c
static int compare_ints_asc(const void *a, const void *b)
{
    int x = *(const int *)a;
    int y = *(const int *)b;
    return (x > y) - (x < y);           /* avoids overflow of x - y */
}
```

The `void *` parameters are how C writes generic code: `qsort` moves
elements as raw bytes, the way the course's `generic_swap` does with
`memcpy`, and only the comparator knows the real type.

**Example 5.27** (qsort and its comparator).

```text
--- Example 5.27: qsort and its comparator
ascending : -2147483648 -2 0 5 9 2147483647
descending: 2147483647 9 5 0 -2 -2147483648
5 - INT_MIN = 2147483653 exceeds INT_MAX = 2147483647: x - y would overflow
```

The tempting comparator `return x - y;` overflows when the signs
differ and the magnitudes are large, which is signed overflow and
undefined; even where it wraps, it would return a positive value for
`INT_MIN - 5` and sort wrongly. `(x > y) - (x < y)` returns −1, 0 or 1
and cannot overflow. `compare_ints_desc` simply swaps its arguments.

#### Exercises

**Exercise 5.36.** Declare an array `fns` of three pointers to functions
taking a `double` and returning a `double`, initialize it with `sin`,
`cos` and `sqrt`, and evaluate each at 0.

<details><summary>Answer</summary>

`double (*fns[3])(double) = { sin, cos, sqrt };` Read outwards:
`fns` is an array of 3 pointers to functions of `double` returning
`double`. The values are 0, 1 and 0.

</details>

**Exercise 5.37.** Find the bug:
`int cmp(const void *a, const void *b) { return *(const int *)a - *(const int *)b; }`

<details><summary>Answer</summary>

The subtraction overflows for inputs such as `5` and `INT_MIN`
(`5 − INT_MIN = 2147483653 > INT_MAX`), which is undefined. Return
`(x > y) - (x < y)`.

</details>

**Exercise 5.38.** What does `void (*signal(int sig, void (*func)(int)))(int);`
declare? Rewrite it with a `typedef`.

<details><summary>Answer</summary>

`signal` is a function taking an `int` and a pointer to a function of
`int` returning `void`, and returning a pointer of that same type. With
`typedef void (*Handler)(int);` it reads
`Handler signal(int sig, Handler func);`.

</details>

**Exercise 5.39.** Sort `const char *names[] = {"pear", "apple",
"fig"}` with `qsort` and `strcmp`. What does the comparator receive?

<details><summary>Answer</summary>

Pointers to the *elements*, and each element is itself a pointer, so
the comparator receives `const char *const *` disguised as
`const void *`:

```c
return strcmp(*(const char *const *)a, *(const char *const *)b);
```

Passing `strcmp` directly, or casting `a` to `const char *`, compares
the bytes of the pointers instead. The result is `apple fig pear`.

</details>

### 5.4.2 Dispatch Tables and Type Safety

Function pointers are most powerful in data structures: an array of them
chooses behaviour by index or by name, and a context pointer stands in
for closures.

#### Dispatch Tables

The course's `demo_function_pointers` ends with a *dispatch table*, an
array of name and function pairs searched at run time:

```c
struct {
    const char *name;
    int (*fn)(int, int);
} ops[] = {
    { "add", op_add },
    { "sub", op_sub },
    { "mul", op_mul },
};
for (size_t i = 0; i < ARRAY_LEN(ops); i++) {
    printf("table dispatch %s(9, 4) = %d\n", ops[i].name, ops[i].fn(9, 4));
}
```

**Example 5.28** (A dispatch table). Each entry is also checked
against the direct call, as THEORY.md's test sketch asks:

```text
--- Example 5.28: A dispatch table
table dispatch add(9, 4) = 13
table dispatch sub(9, 4) = 5
table dispatch mul(9, 4) = 36
sizeof ops = 48 bytes for 3 entries
```

Each entry is two 8-byte pointers. A table replaces a `switch` with
data: adding an operation means adding a row, not editing control flow.
This is the switchboard behind command interpreters, the opcode tables
of virtual machines, and, with one table per type, the virtual-function
tables of C++, which [Chapter 12](12-advanced-topics.md) builds by hand.

#### Callbacks with a Context Pointer

A C callback cannot capture variables, so libraries pass a `void *`
*context* argument through to it. The course's `for_each_int` applies
`void (*fn)(int *element, void *context)` to every element; the caller
decides what `context` points to:

```c
static void scale_element(int *element, void *context)
{
    int factor = *(int *)context;
    *element *= factor;
}
```

**Example 5.29** (Callbacks with a context pointer).

```text
--- Example 5.29: Callbacks with a context pointer
for_each_int(scale_element, &factor = 3) -> [3, 6, 9, 12]
for_each_int(accumulate_element, &total) -> total = 30
```

The context is the state a Python closure would capture: here a factor
to read and a running total to update. The price is type safety: each
callback must convert `void *` back to the type the caller really
passed, and nothing checks that it does.

#### Function Pointers Are Not Data Pointers

THEORY.md notes that function pointers have their own address space
conceptually. ISO C defines no conversion between a function pointer
and `void *` (it is a common extension, §J.5.7), and `gcc -pedantic`
warns on it, although POSIX `dlsym` requires it to work. Between
function pointer types, conversion is defined, provided the pointer is
converted back before the call: calling through a pointer of the wrong
function type is undefined (C11 §6.3.2.3p8). That is exactly what
Control-Flow Integrity checks, Clang's `-fsanitize=cfi-icall`, which
traps indirect calls whose target type does not match.

**Example 5.30** (Converting between function pointer types).

```text
--- Example 5.30: Converting between function pointer types
round trip through void (*)(void): back == op_mul: yes, back(6, 7) = 42
sizeof(void (*)(void)) = 8, sizeof(void *) = 8 (equal on this platform only)
```

`void (*)(void)` serves as a generic function pointer type, and GCC's
`-Wcast-function-type` exempts it. The common mistake is to pass a
comparator of type `int (*)(const int *, const int *)` to `qsort` with a
cast: it works on x86-64, where both pointer types travel in the same
registers, but it is undefined and CFI aborts it.

#### Exercises

**Exercise 5.40.** Add a `"max"` row to the dispatch table using the
course's `MAX` macro. What does `max(9, 4)` return?

<details><summary>Answer</summary>

`static int op_max(int a, int b) { return MAX(a, b); }` and a row
`{ "max", op_max }`. A macro has no address, so it must be wrapped in a
function. The result is 9.

</details>

**Exercise 5.41.** Use `for_each_int` with a context pointer to count
the negative elements of `{3, -1, 4, -1, -5}`.

<details><summary>Answer</summary>

```c
static void count_negative(int *element, void *context)
{
    if (*element < 0) ++*(size_t *)context;
}
```

Called with a `size_t` counter as context, it counts 3.

</details>

**Exercise 5.42.** Find the bug:
`qsort(a, n, sizeof *a, (int (*)(const void *, const void *))cmp_ints);`
where `int cmp_ints(const int *x, const int *y)`.

<details><summary>Answer</summary>

`qsort` calls the comparator through a pointer of a type incompatible
with `cmp_ints`, which is undefined (C11 §6.3.2.3p8). It happens to work on
x86-64 and traps under `-fsanitize=cfi-icall`. Write the comparator with
`const void *` parameters and convert inside it.

</details>

## Further reading

- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- S. P. Harbison and G. L. Steele, *C: A Reference Manual*, 5th ed.,
  Prentice Hall, 2002.
- P. van der Linden, *Expert C Programming: Deep C Secrets*, Prentice
  Hall, 1994.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- K. Memarian, V. B. F. Gomes, B. Davis, S. Kell, A. Richardson,
  R. N. M. Watson and P. Sewell, *Exploring C Semantics and Pointer
  Provenance*, Proceedings of the ACM on Programming Languages (POPL),
  2019.
- C. Lattner, *What Every C Programmer Should Know About Undefined
  Behavior*, LLVM Project Blog, 2011.
