# Chapter 1 — Fundamentals: Types, Operators and Control Flow

Every C program, from a ten-line exercise to an operating-system kernel,
is built from the same parts: values of a few built-in *types*,
*operators* that combine them into expressions, and *statements* that
choose what runs next. A programmer coming from Python knows most of these
ideas by name. What is new in C is how closely each is tied to the
machine. An `int` is a fixed number of bits, not an arbitrarily large
number; `a + b` may wrap around, or may be a bug the compiler is entitled
to assume never happens; `0.1 + 0.2` is not `0.3`. The course's first
chapter in `main.c` (`demo_data_types`, `demo_operators`,
`demo_control_flow`, `demo_loops`) looks like a tour of syntax. Read
carefully, it is a tour of the rules that decide whether a C program means
what its author thinks it means.

Those rules are written in the C standard, ISO/IEC 9899:2011 ("C11"),
cited here by section (C11 §6.5p2 is section 6.5, paragraph 2). The standard
describes an *abstract machine*, not a processor, and it grades behaviour
as defined, implementation-defined, unspecified or *undefined*. The
chapter therefore teaches each feature twice: as you write it, and as the
compiler and the hardware treat it. The book's platform for every measured
number is x86-64 Linux, GCC 13, glibc and the LP64 model (`int` 32 bits,
`long` and pointers 64 bits); where a value would differ elsewhere, the
text says so, following the conventions of the
[Introduction](00-introduction.md#conventions).

After this chapter you can write small complete programs, predict the
type and value of any arithmetic expression, recognize and avoid the
classic undefined behaviours (signed overflow, unsequenced side effects),
and explain by how much floating-point results differ from exact
arithmetic. [§1.1](#11-programs-compilers-and-the-abstract-machine)
follows a program from source file to process;
[§1.2](#12-types-and-their-representations) shows how values are stored as
bits; [§1.3](#13-operators-and-conversions) covers operators and conversions;
[§1.4](#14-control-flow) decisions and loops;
[§1.5](#15-floating-point-arithmetic-in-practice) rounding in real
computations.
The ideas return throughout the book: function calls and the stack in
[Chapter 2](02-functions.md), `size_t` indices in [Chapter 3](03-arrays-strings.md), reading
an object's bytes in [Chapter 6](06-structs-enums-unions.md), shifts and
masks in [Chapter 11](11-bit-manipulation.md), macros in
[Chapter 12](12-advanced-topics.md). Every
output quoted below is printed, and every number checked, by the
chapter's program `book/examples/ch01.c`, which includes the course's
`main.c` and calls its functions directly.

## 1.1 Programs, Compilers and the Abstract Machine

Python reads a program while it runs. C does its reading in advance: a
*compiler* translates the source into machine code once, and the machine
code then runs on its own. This sub chapter follows that translation and
asks what, exactly, the compiler promises to preserve.

### 1.1.1 From Source File to Running Program

A C program is plain text in one or more `.c` files. Turning it into
something the processor can run takes several stages, and knowing them
explains many error messages.

#### Anatomy of a C Program

The smallest useful program has one function, `main`, which the operating
system calls at start-up:

```c
#include <stdio.h>

int main(void)
{
    for (int f = 0; f <= 100; f += 20) {
        int c_int = 5 * (f - 32) / 9;          /* integer arithmetic  */
        double c_real = 5.0 * (f - 32) / 9.0;   /* floating arithmetic */
        printf("%3d F = %4d C (int)  = %6.1f C (double)\n", f, c_int, c_real);
    }
    return 0;
}
```

`#include <stdio.h>` asks the *preprocessor* to paste in the declarations
of the standard I/O library, among them `printf`. `int main(void)` defines
a function that takes no arguments and returns an `int`; the braces hold
its *body*, a sequence of statements ending in semicolons. `int c_int`
*declares* a variable and fixes its type for its whole life: in Python
`x = 5` followed by `x = "five"` is fine, in C an `int` holds integers and
nothing else. `return 0` hands an *exit status* to the operating system
(0 means success; the shell shows it as `$?`). Comments `/* … */` and
`// …` and all layout are discarded: the compiler sees a stream of
*tokens*.

**Example 1.1** (A first complete program). This is Kernighan and
Ritchie's (1988) Fahrenheit-to-Celsius table, computed once in `int` and
once in `double` arithmetic:

```text
--- Example 1.1: A first complete program
  0 F =  -17 C (int)  =  -17.8 C (double)
 20 F =   -6 C (int)  =   -6.7 C (double)
 40 F =    4 C (int)  =    4.4 C (double)
 60 F =   15 C (int)  =   15.6 C (double)
 80 F =   26 C (int)  =   26.7 C (double)
100 F =   37 C (int)  =   37.8 C (double)
```

The columns disagree by up to 0.8 degrees because of the first rule of C
arithmetic: when both operands of `/` are integers, the division is an
integer division. At 0 °F the exact value is `−160/9 = −17.78`, and the
`int` version gives `−17`, not `−18`: C truncates toward zero. Writing
`5.0` makes one operand a `double`, the others are converted to match, and
the division is real. [§1.3.1](#131-arithmetic-logical-and-relational-operators)
and [§1.3.2](#132-promotions-and-the-usual-arithmetic-conversions) state
both rules precisely. In the format string, `%3d` prints an `int` three
characters wide and `%6.1f` a `double` six wide with one decimal
([§1.2.2](#122-constants-and-formatted-output)).

#### Preprocessing, Compiling and Linking

`gcc -std=c11 -Wall -Wextra -pedantic -O2 -o main main.c` runs four
programs in turn, each catching a different kind of mistake:

1. The **preprocessor** obeys the `#` lines: it pastes in headers,
   expands *macros* and removes comments. Its output (`gcc -E`) is still
   C. A header holds *declarations*, promises that a function exists with
   a given type, not the function itself.
2. The **compiler proper** checks one *translation unit* (one
   preprocessed `.c` file) and translates it to assembly (`gcc -S`). Type
   errors and most warnings come from here.
3. The **assembler** produces an *object file* of machine code, with holes
   where it calls functions defined elsewhere.
4. The **linker** joins object files and libraries into an executable and
   fills the holes. `printf` comes from the C library, `sqrt` and `cos`
   from the maths library, which is why the course's `Makefile` adds
   `-lm`. "Undefined reference to `sqrt`" is a linker error: the
   declaration was found, the definition was not.

The course's flags select the C11 language (`-std=c11`), turn on most
warnings (`-Wall -Wextra`), reject non-standard extensions (`-pedantic`)
and optimize (`-O2`). Treat every warning as an error: many bugs in this
chapter produce one under exactly these flags.

`main.c` uses the preprocessor from its first lines. A *function-like
macro* is a text substitution with parameters:

```c
#define ARRAY_LEN(a) (sizeof(a) / sizeof((a)[0]))
#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define CHAPTER(title)                                                \
    printf("\n=============================================\n"       \
           " %s\n"                                                    \
           "=============================================\n", title)
```

The preprocessor does not know C. Like a word processor's
find-and-replace, it turns `MAX(3, 7)` into `((3) > (7) ? (3) : (7))`
before the compiler sees anything. The parentheses around every parameter
and around the body protect the substitution from the precedence of the
surrounding expression (Exercise 1.1). `CHAPTER` shows two more facts: a
trailing backslash continues the definition, and adjacent string literals
are joined into one (translation phase 6, C11 §5.1.1.2).

**Example 1.2** (What the preprocessor hands to the compiler). The
program calls `CHAPTER` and applies the other macros to the sample array
of `demo_control_flow`:

```text
--- Example 1.2: What the preprocessor hands to the compiler

=============================================
 CHAPTER 1 - FUNDAMENTALS
=============================================
sizeof samples = 16, sizeof samples[0] = 4, ARRAY_LEN = 4
MAX(3, 7) = 7, MIN(3, 7) = 3
```

`sizeof` is an operator evaluated by the compiler: the array of four
`int`s occupies 16 bytes and one element 4, so `ARRAY_LEN` gives 4. It
works only on a true array. Passed to a function, an array *decays* to a
pointer, `sizeof` measures the pointer (8 bytes), and the macro is
silently wrong ([§3.2.1](03-arrays-strings.md#321-the-decay-rule)).

#### Exercises

**Exercise 1.1.** Suppose `MAX` were written without parentheses, as
`#define BADMAX(a, b) a > b ? a : b`. Expand `2 * BADMAX(3, 7)` by hand
and compare its value with `2 * MAX(3, 7)`.

<details><summary>Answer</summary>

The expansion `2 * 3 > 7 ? 3 : 7` parses as `(6 > 7) ? 3 : 7`, which is
7. The parenthesized macro gives `2 * 7 = 14`. The example program checks
both.

</details>

**Exercise 1.2.** One build fails with "undefined reference to `sqrt`",
another with "implicit declaration of function `sqrt`". Which stage
reports each, and what is missing?

<details><summary>Answer</summary>

The first is the linker: the header declared `sqrt`, but `-lm` was not
given, so no definition was found. The second is the compiler: `<math.h>`
was not included. C99 removed implicit declarations, so this is a
constraint violation (an error by default since GCC 14). An undeclared
function is assumed to return `int`, and its `double` result would be read
from the wrong register.

</details>

**Exercise 1.3.** Write a program that prints a Celsius-to-Fahrenheit
table from −40 °C to 100 °C in steps of 20, using `F = 9C/5 + 32`. Where
do the scales cross?

<details><summary>Hint</summary>

Loop with `for (int c = -40; c <= 100; c += 20)` and print
`9.0 * c / 5 + 32` with `%6.1f`. The first row shows −40 on both scales.

</details>

### 1.1.2 The Abstract Machine

The C standard defines what a program means without mentioning registers,
caches or instructions. This section explains how, and why that gives
optimizing compilers so much freedom.

#### Observable Behaviour and the As-If Rule

The standard describes an *abstract machine* (C11 §5.1.2.3) that executes
the program literally: every expression evaluated, every variable in
memory, every statement in order. A real implementation must only
reproduce its **observable behaviour** (§5.1.2.3p6): accesses to
`volatile` objects, the data written to files, and the input and output
of interactive devices, in order. Everything else may be rearranged,
merged or deleted under the **as-if rule**. A building contractor works
the same way: the client inspects the finished house, not the order in
which the walls went up or the scaffolding that was never needed.

GCC 13 at `-O2` compiles

```c
void unused_loop(long long n) { long long s = 0; for (long long i = 1; i <= n; i++) s += i; }
void two_stores(int *p) { *p = 1; *p = 2; }
```

into this x86-64 code (Intel syntax, `endbr64` landing pads removed):

```asm
unused_loop:
	ret
two_stores:
	mov	DWORD PTR [rdi], 2
	ret
```

A loop whose result is never used has vanished, and two stores to the
same variable have become one, because no observer can tell.

**Example 1.3** (A loop the compiler may replace by a formula). `sum_to`
adds the integers from 1 to `n` in a loop. Gauss's formula `n(n + 1)/2`
gives the same value, and Clang 18 at `-O2` uses it: its code contains a
`mul` and no loop. GCC 13 keeps the loop, unrolled twice. Both are
correct, because only the returned value is guaranteed:

```text
--- Example 1.3: A loop the compiler may replace by a formula
sum_to(1000000) = 500000500000, n(n+1)/2 = 500000500000
```

The sum exceeds `INT_MAX = 2147483647`, hence `long long`
([§1.2.1](#121-the-integer-types)).

#### volatile, and Why Benchmarks Need Sinks

The as-if rule bites anyone who times code: a benchmark that discards its
result may measure an empty loop. The remedy is a *sink* that makes the
result observable, such as a `volatile` object. The qualifier `volatile`
makes every read and write of the object observable, in program order
(C11 §6.7.3p7). Its original purpose is *memory-mapped I/O*: a hardware
register at a fixed address, where two stores are two bytes sent down a
serial line and must not be merged. The same function on a
`volatile int *` keeps both stores:

```asm
two_vstores:
	mov	DWORD PTR [rdi], 1
	mov	DWORD PTR [rdi], 2
	ret
```

**Example 1.4** (A volatile sink keeps the work observable). The program
stores the loop's sum in `static volatile long long sink`, so GCC can no
longer delete the loop:

```text
--- Example 1.4: A volatile sink keeps the work observable
stored 500000500000 in the volatile sink and read back 500000500000
```

`volatile` is **not** a tool for sharing variables between threads: it
makes no access atomic and orders nothing else around it. C11's
`_Atomic` and `<stdatomic.h>` do that (Exercise 1.6).

#### Exercises

**Exercise 1.4.** Which may an optimizing compiler delete: (a) a loop
summing into a local that is never used; (b) the first of `x = 1; x = 2;`
on a global `int x`; (c) the same on a `volatile int`; (d) a call
`printf("hi\n")` whose result is ignored?

<details><summary>Answer</summary>

(a) Yes. (b) Yes, if nothing in between can read `x`. (c) No, volatile
accesses are observable. (d) No, terminal output is observable, though GCC
may replace the call by the equivalent `puts("hi")`.

</details>

**Exercise 1.5.** Write a harness that calls `sum_to(100)` a million times
and stores every result in a `volatile` sink. What should one call
return, and why must the store sit inside the loop?

<details><summary>Answer</summary>

`100 · 101/2 = 5050`. If only the last result is stored, the compiler may
keep only the last call. Even with the store inside, it may compute
`sum_to(100)` once at compile time; a robust benchmark also reads `n`
from a volatile variable.

</details>

**Exercise 1.6.** A flag shared between two threads is declared
`volatile bool done`. Why is this not enough in C11?

<details><summary>Answer</summary>

`volatile` does not order the threads' *other* memory operations, so
seeing `done` set does not guarantee seeing the data written before it,
and an unsynchronized concurrent read and write of a non-atomic object is
a data race, which is undefined (C11 §5.1.2.4p25). Use `_Atomic bool`.

</details>

### 1.1.3 Four Kinds of Behaviour

Programmers from other languages expect every program to have one
meaning. C instead grades behaviour by how much the standard pins down,
and the grade matters more than any other fact in this chapter.

#### Defined, Implementation-Defined, Unspecified and Undefined

The standard's definitions (C11 §3.4) give four grades:

| Kind | What the standard says | Example |
|---|---|---|
| Defined | exactly one result | `17 / 5 == 3`, `UINT_MAX + 1u == 0` |
| Implementation-defined (C11 §3.4.1) | one of several; the compiler documents its choice | `sizeof(int)`, signedness of `char`, `-7 >> 1` |
| Unspecified (§3.4.4) | one of several; undocumented, may vary | order of evaluation of function arguments |
| Undefined (§3.4.3) | no requirements at all | `INT_MAX + 1`, `i = i++ + 1`, reading past an array |

A program that executes *undefined behaviour* (UB) has no meaning, before
or after the offending operation. The compiler may assume UB never
happens, and optimizers use that assumption constantly
([§1.3.3](#133-overflow)): a check can be deleted, a loop can run forever,
or the program can work until the next compiler upgrade. As an analogy,
defined behaviour is a train timetable; implementation-defined is a
timetable that differs by country but is posted at every station;
unspecified is a bus that takes one of two routes without saying which;
undefined is a car with no driver.

**Example 1.5** (One behaviour of each kind):

```text
--- Example 1.5: One behaviour of each kind
CHAR_MIN = -128, CHAR_MAX = 127  (plain char is signed here)
sizeof(int) = 4, sizeof(long) = 8, sizeof(void *) = 8
-7 >> 1 = -4  (implementation-defined: GCC shifts arithmetically)
-7 / 2 = -3  (defined: C99 and later truncate toward zero)
```

On ARM Linux plain `char` is unsigned; on 64-bit Windows `long` is 4
bytes. Right-shifting a negative value is implementation-defined
(C11 §6.5.7p5); GCC copies the sign bit, so `-7 >> 1` rounds toward minus
infinity to −4, while `-7 / 2` truncates to −3. For negative numbers the
two are not interchangeable. The unspecified case gets its own example in
[§1.3.4](#134-side-effects-and-sequencing).

#### Warnings and Sanitizers

UB cannot be found by looking at output, because "appears to work" is one
of the things UB may do. Two tools do better. *Warnings* catch suspicious
patterns at compile time: `-Wsequence-point` (in `-Wall`) reports
`i = i++ + 1` as "operation on 'i' may be undefined", `-Wsign-compare` (in
`-Wextra`) flags signed–unsigned comparisons, `-Wformat` checks `printf`
arguments, `-Wparentheses` flags precedence traps. *Sanitizers* make the
program check itself at run time. `-fsanitize=undefined` (UBSan) checks
signed arithmetic, shifts and more; `-fsanitize=address` (ASan) checks
every memory access. Under UBSan, `INT_MAX + 1` produces a runtime error
naming the line and saying "signed integer overflow: 2147483647 + 1
cannot be represented in type 'int'"; with
`-fno-sanitize-recover=undefined` the program stops there. The book's
example programs, like the course's `theory_examples.c`, are built that
way, with ASan and LeakSanitizer too.

Not every bug is UB. A defined program can compute the wrong thing.

**Example 1.6** (An unsigned loop bound that wraps). `size_t` is the
unsigned type of `sizeof` and of the library's sizes, 64 bits on LP64. A
loop over adjacent pairs is often written
`for (size_t i = 0; i < len - 1; i++)`. For an empty array:

```text
--- Example 1.6: An unsigned loop bound that wraps
len = 0, len - 1 = 18446744073709551615 (SIZE_MAX = 18446744073709551615)
len = 0: 'i + 1 < len' runs 0 times
len = 1: 'i + 1 < len' runs 0 times
len = 5: 'i + 1 < len' runs 4 times
```

`0 − 1` wraps, by definition, to `2⁶⁴ − 1`, and the naive loop would run
about 1.8×10¹⁹ times, far past the array. No sanitizer objects to the
subtraction; ASan catches only the out-of-bounds read that follows. The
fix, `i + 1 < len`, moves the arithmetic to the side that cannot wrap.

#### Exercises

**Exercise 1.7.** Classify each as defined, implementation-defined,
unspecified or undefined: (a) `sizeof(long)`; (b) `i = i++ + 1;`; (c)
which of `f()` and `g()` runs first in `f() + g()`; (d) `INT_MAX + 1`;
(e) `(unsigned)-1`; (f) `-7 >> 1`.

<details><summary>Answer</summary>

(a) Implementation-defined. (b) Undefined (C11 §6.5p2). (c) Unspecified. (d)
Undefined (§6.5p5). (e) Defined: `UINT_MAX`. (f) Implementation-defined
(§6.5.7p5).

</details>

**Exercise 1.8.** Find the bug in
`for (size_t i = len - 1; i >= 0; i--) process(a[i]);` and write a
correct downward loop.

<details><summary>Answer</summary>

An unsigned `i >= 0` is always true, so at 0 the decrement wraps to
`SIZE_MAX` and the loop reads far out of bounds; GCC's `-Wtype-limits`
(in `-Wextra`) warns. Write `for (size_t i = len; i-- > 0; )`, as Example 1.32 does.

</details>

**Exercise 1.9.** A program is right at `-O0` and wrong at `-O2`. Is the
optimizer buggy?

<details><summary>Answer</summary>

Almost certainly the program executes UB that the optimizer exploits.
Rebuild with `-fsanitize=address,undefined -fno-sanitize-recover=undefined`,
rerun the failing input, and read every `-Wall -Wextra` warning.

</details>

## 1.2 Types and Their Representations

Every value in C has a *type*, which decides how many bytes it occupies,
how its bits are read, and which operations apply. A Python integer grows
as needed and a Python float is always a 64-bit double; C offers a family
of each, of fixed widths, and asks the programmer to choose.

### 1.2.1 The Integer Types

The integer types differ in width and in whether they hold negative
values. Choosing among them is the first design decision of most C
programs.

#### Sizes and Guaranteed Ranges

The standard integer types are `char`, `short`, `int`, `long` and
`long long`, each `signed` or `unsigned`, plus `_Bool` (`bool` after
`#include <stdbool.h>`). The standard fixes not their sizes but *minimum
ranges* (C11 §5.2.4.2.1) and an ordering: each type's range contains the
previous one's (§6.2.5p8).

| Type | Minimum range (standard) | Width on LP64 |
|---|---|---|
| `signed char` | −127 … 127 | 8 bits |
| `short`, `int` | −32767 … 32767 | 16, 32 bits |
| `long` | −2147483647 … 2147483647 | 64 bits |
| `long long` | −(2⁶³ − 1) … 2⁶³ − 1 | 64 bits |

The minimums are symmetric because C11 still allowed non-two's-complement
machines; C23 requires two's complement. The platform's actual limits are
macros in `<limits.h>`: `INT_MIN`, `INT_MAX`, `UINT_MAX`, `CHAR_BIT` (bits
per byte, 8 everywhere today). LP64 (Linux, macOS) makes `long` and
pointers 64 bits; LLP64 (64-bit Windows) keeps `long` at 32. When an exact
width matters, use `<stdint.h>`: `int32_t`, `uint64_t`, `uint8_t`
([Chapter 10](10-file-io.md) and [Chapter 11](11-bit-manipulation.md)).

**Example 1.7** (The course's demo_data_types). `demo_data_types` declares
one variable of each fundamental type, from `char letter = 'A'` to
`bool flag = true`, using the suffixes `42u`, `1234567890L`,
`9876543210LL` and `3.14f`, and prints each with its `sizeof`:

```text
--- Example 1.7: The course's demo_data_types
char      A   (size 1 byte)
int       -42  (size 4 bytes, range -2147483648..2147483647)
unsigned  42   (size 4 bytes)
long      1234567890 (size 8 bytes)
long long 9876543210 (size 8 bytes)
float     3.140000 (size 4 bytes)
double    2.718281828 (size 8 bytes)
bool      true (size 1 byte)
```

`sizeof(char)` is 1 by definition (C11 §6.5.3.4p4): the byte is C's unit of
size. `long` would be 4 bytes on Windows. `int`'s negative range has one
more value than its positive range, the fingerprint of two's complement.
And `float 3.140000` hides the fact that the nearest `float` to 3.14 is
3.1400001049…; `%f` shows only six decimals
([§1.2.3](#123-floating-point-types)).

#### Unsigned Integers and Two's Complement

An *unsigned* N-bit type represents 0 to 2ᴺ − 1 in plain binary. A
*signed* type in two's complement uses the same patterns but gives the top
bit the weight −2ᴺ⁻¹: with 32 bits, `0xffffffff` is 4294967295 unsigned
and −1 signed. Picture a five-digit odometer: wound back one mile from
00000 it shows 99999, and if we agree to read the upper half of the dial
as negative, 99999 is −1 and the same gears still add correctly. That is
why one adder serves both kinds, and why the range is asymmetric: of the
2³² patterns, 2³¹ are negative. Negation is "invert and add one",
`−x = ~x + 1`, because `x + ~x` is all ones, which is −1.

**Example 1.8** (Bit patterns of int values). Conversion to `unsigned` is
always defined (modulo 2³², C11 §6.3.1.3p2), so it exposes the bits:

```text
--- Example 1.8: Bit patterns of int values
         42  0x0000002a          42
        -42  0xffffffd6  4294967254
         -1  0xffffffff  4294967295
 2147483647  0x7fffffff  2147483647
-2147483648  0x80000000  2147483648
~42 + 1 = -42
```

−42 is stored as `2³² − 42`; `INT_MIN` is the sign bit alone. Use signed
types for quantities that can be negative or are subtracted, unsigned ones
for bit patterns, sizes and arithmetic that must wrap. Mixing them is
where trouble starts ([§1.3.2](#132-promotions-and-the-usual-arithmetic-conversions)).

#### Characters Are Small Integers

A `char` is a one-byte integer, and a *character constant* such as `'A'`
is the integer code of the character, 65 in ASCII. Two facts surprise
newcomers. A character constant has type `int`, not `char` (C11 §6.4.4.4p10),
so `sizeof 'a'` is 4 (C++ differs). And plain `char` may be signed or
unsigned; use `unsigned char` for raw bytes.

**Example 1.9** (Characters are small integers). C11's `_Generic` selects
an expression by the type of its operand. The example program's
`TYPE_NAME(x)` maps each arithmetic type to its name,

```c
#define TYPE_NAME(x) _Generic((x), char: "char", int: "int", unsigned: "unsigned", \
    long: "long", float: "float", double: "double", /* ... */ default: "other")
```

which makes the compiler's type rules visible:

```text
--- Example 1.9: Characters are small integers
'A' = 65, 'a' - 'A' = 32, '7' - '0' = 7
sizeof c = 1, sizeof 'a' = 4, CHAR_BIT = 8
type of c: char, type of 'a': int, type of c + 1: int
```

`'7' − '0' = 7` converts a digit to its value, guaranteed for every
character set because the digits are contiguous (C11 §5.2.1p3). The letters
are not guaranteed contiguous, so portable code calls `toupper`, as the
course's `string_to_upper` does
([§3.4.1](03-arrays-strings.md#341-characters-and-ctypeh)). `c + 1` is an `int`: the
promotions of [§1.3.2](#132-promotions-and-the-usual-arithmetic-conversions)
widen `c` first.

#### Exercises

**Exercise 1.10.** State `SCHAR_MIN`, `SHRT_MAX`, `UCHAR_MAX` and
`LLONG_MAX` on this platform, with the formula behind each.

<details><summary>Answer</summary>

`−2⁷ = −128`, `2¹⁵ − 1 = 32767`, `2⁸ − 1 = 255`,
`2⁶³ − 1 = 9223372036854775807`. Signed N-bit types span
`−2ᴺ⁻¹ … 2ᴺ⁻¹ − 1`, unsigned ones `0 … 2ᴺ − 1`.

</details>

**Exercise 1.11.** What is the bit pattern of the `signed char` −128, and
what is `(signed char)0xff` here?

<details><summary>Answer</summary>

`0x80`, the sign bit alone. `0xff` is the `int` 255, out of range for
`signed char`; the conversion is implementation-defined (C11 §6.3.1.3p3) and
GCC reduces it modulo 2⁸ to −1.

</details>

**Exercise 1.12.** Convert the string `"2026"` to the `int` 2026 with
character arithmetic only.

<details><summary>Answer</summary>

`int v = 0; for (const char *p = "2026"; *p; p++) v = v * 10 + (*p - '0');`
Each step shifts the digits so far one place left and adds the next. It
checks neither non-digits nor overflow; `strtol` does both.

</details>

### 1.2.2 Constants and Formatted Output

Literal numbers have types too, chosen by rules few programmers read, and
`printf` must be told the type of each value it prints.

#### Integer Constants Have Types

A decimal constant has the first type in `int`, `long`, `long long` that
can represent it (C11 §6.4.4.1p5). A suffix `u` makes it unsigned, `l` starts
at `long`, `ll` at `long long`. Octal and hex constants (leading `0` or
`0x`) alternate signed and unsigned: `int`, `unsigned int`, `long`, …
Floating constants are `double` unless suffixed `f` or `L`. Two traps: a
leading zero means octal (`010` is eight), and there are no negative
constants (`-5` is unary minus applied to `5`).

**Example 1.10** (Integer constants have types):

```text
--- Example 1.10: Integer constants have types
42             int
42u            unsigned
1234L          long
2147483647     int
2147483648     long
0x7fffffff     int
0x80000000     unsigned
-2147483648    long
3.14           double
3.14f          float
```

`2³¹` does not fit in `int`: written in decimal it becomes `long`, in hex
`unsigned int`. `-2147483648` is a negated `long` and stays `long`, which
is why `<limits.h>` defines `INT_MIN` as `(-2147483647 - 1)`, an `int`
expression.

#### printf Conversion Specifiers

`printf` cannot see its arguments' types
([§12.1](12-advanced-topics.md#121-variadic-functions)), so each *conversion specification* (`%`, optional flags,
width, precision and length, then a letter) says what to expect
(C11 §7.21.6.1):

| Specifier | Argument type | Prints |
|---|---|---|
| `%d` | `int` | signed decimal |
| `%u`, `%x`, `%o` | `unsigned int` | decimal, hex, octal |
| `%ld`, `%lld`, `%zu` | `long`, `long long`, `size_t` | decimal |
| `%c`, `%s` | `int`, `char *` | a character, a string |
| `%f`, `%e`, `%g`, `%a` | `double` (`float` is promoted) | fixed, exponent, shorter of the two, hex |

A width pads on the left, `-` on the right, `0` with zeros; `+` forces a
sign, `#` adds a base prefix. The precision is the number of decimals for
`%f` and `%e`, of significant digits for `%g`.

**Example 1.11** (printf conversion specifiers):

```text
--- Example 1.11: printf conversion specifiers
[42] [   42] [42   ] [00042] [+42]
[ff] [FF] [377] [0xff] [255]
[3.141590] [3.14] [3.141590e+04] [0.0001] [1e-05]
[C] [text] [8] [%] [   0.667]
```

`%g` switches to exponent form when the exponent is below −4, so 0.0001
stays fixed and 0.00001 does not. `%%` prints a percent sign. A mismatch
between specifier and argument is undefined (C11 §7.21.6.1p9), not a
conversion: `printf("%d", 3.0)` passes the `double` in a floating-point
register while `%d` reads an integer register, and prints garbage. GCC's
`-Wformat` catches such mismatches.

#### Exercises

**Exercise 1.13.** Give the type of `4294967295`, `4294967295u`,
`0xffffffff`, `07` and `'\n'` on LP64, and the value of `010`.

<details><summary>Answer</summary>

`long` (decimal constants never become unsigned without a suffix),
`unsigned int`, `unsigned int`, `int`, `int`. `010` is 8.

</details>

**Exercise 1.14.** Predict `printf("%6.2f|%-4d|%x", 3.14159, 7, 4095)`.

<details><summary>Answer</summary>

`  3.14|7   |fff`: six wide with two decimals, 7 left-justified in four,
and `4095 = 0xfff`.

</details>

**Exercise 1.15.** Find both bugs in
`long n = 10; printf("%d items, %f each\n", n, 2);`.

<details><summary>Answer</summary>

`%d` receives a `long` (use `%ld`) and `%f` receives an `int` (write
`2.0`). Both are undefined; `-Wformat` reports both.

</details>

### 1.2.3 Floating-Point Types

On every mainstream platform, `float` and `double` are the binary32 and
binary64 formats of IEEE 754 (C11 Annex F, in force when
`__STDC_IEC_559__` is defined, as with GCC on x86-64). Their layout
explains every surprise of [§1.5](#15-floating-point-arithmetic-in-practice).

#### Anatomy of a binary64

A `double` has 1 sign bit, 11 exponent bits and 52 fraction bits. For
normal numbers its value is

    x = (−1)^s × (1 + f/2⁵²) × 2^(e − 1023).

The leading 1 is implicit, so the *significand* has 53 bits of precision
from 52 stored ones. The exponent carries a *bias* of 1023; `e = 0` and
`e = 2047` are reserved for zeros, subnormals, infinities and NaN. It is
scientific notation in base 2 with a fixed number of digits, like a
calculator that always shows 16 significant figures.

The key consequence is the *spacing*: in `[2^E, 2^(E+1))` consecutive
doubles are `2^(E−52)` apart, so the spacing doubles at every power of
two. Between 1 and 2 it is the *machine epsilon* `DBL_EPSILON = 2⁻⁵²`;
near 10⁶ it is `2⁻³³`; above `2⁵³` it is 2 or more. A `float` has 8
exponent bits, 23 fraction bits and `FLT_EPSILON = 2⁻²³`.

**Example 1.12** (Decoding doubles bit by bit). The program copies each
`double` into a `uint64_t` with `memcpy` (the safe way to reinterpret
bytes; [§6.4.3](06-structs-enums-unions.md#643-legal-type-punning)
explains why a pointer cast is not), extracts the fields
with shifts and masks, and checks that the formula rebuilds the value:

```text
--- Example 1.12: Decoding doubles bit by bit
1      bits 0x3ff0000000000000  sign 0  exponent 1023 - 1023 =     0  fraction 0x0000000000000
-2.5   bits 0xc004000000000000  sign 1  exponent 1024 - 1023 =     1  fraction 0x4000000000000
0.1    bits 0x3fb999999999999a  sign 0  exponent 1019 - 1023 =    -4  fraction 0x999999999999a
1e+300 bits 0x7e37e43c8800759c  sign 0  exponent 2019 - 1023 =   996  fraction 0x7e43c8800759c
DBL_MANT_DIG = 53, DBL_EPSILON = 2.2204460492503131e-16 = 2^-52
```

1.0 is `1 × 2⁰`; −2.5 is `−1.25 × 2¹`. 0.1 is `1.6 × 2⁻⁴`, and 1.6 in
binary repeats `1001` forever; the format keeps 52 bits and rounds the
last hex digit from 9 up to `a`.

#### Representation Error

A binary fraction can only represent numbers `m/2ᵏ`. One tenth has a
factor 5 in its denominator, so its binary expansion `0.000110011…` is
infinite, as 1/3 is in decimal. The double called `0.1` is the nearest
representable number, an error made before any arithmetic.

**Example 1.13** (0.1 is not one tenth). `%a` prints a double exactly, in
hex:

```text
--- Example 1.13: 0.1 is not one tenth
0.1 is stored as 0x1.999999999999ap-4 = 0.1000000000000000055511151
0.1 + 0.2 = 0.30000000000000004, 0.3 = 0.29999999999999999, ulp distance 1
0.1 + 0.2 == 0.3 is 0
```

The stored 0.1 and 0.2 are slightly too large, the stored 0.3 slightly too
small, and `0.1 + 0.2` rounds to the double just above 0.3: exactly one
*ulp* (unit in the last place) away. The program counts ulps by reading
both doubles' bits as integers and subtracting, which works because IEEE
754 orders same-sign doubles like their bit patterns. `%.17g` always
distinguishes two doubles; the default six digits would print `0.3` for
both. The comparison is false in Python too: the inputs were never one
tenth and two tenths.

#### Exact Integers and Special Values

Every integer up to `2⁵³` in magnitude fits exactly in a `double`;
`2⁵³ + 1` needs 54 bits. For `float` the limit is `2²⁴ = 16777216`. IEEE
754 also defines `±∞` (overflow, or a nonzero number divided by zero);
*NaN*, the result of invalid operations such as `0/0`, which compares
unequal to everything including itself; and a *signed zero*:
`−0.0 == 0.0`, but `1/−0.0 = −∞`. Branch cuts of complex functions such as
`csqrt` depend on the sign of zero.

**Example 1.14** (Exact integers and special values):

```text
--- Example 1.14: Exact integers and special values
(float)16777217 = 16777216.0, (double)9007199254740993 = 9007199254740992.0
NAN == NAN is 0, -0.0 == 0.0 is 1, 1/-0.0 = -inf
signbit(-0.0) = 1, isnan(NAN) = 1, isinf(1/-0.0) = 1
```

`2²⁴ + 1` and `2⁵³ + 1` are exact ties and round to the even neighbour
([§1.5.1](#151-the-rounding-model)). Unlike integer division by zero,
`1.0/−0.0` is defined under Annex F. `NAN`, `INFINITY`, `signbit`,
`isnan` and `isinf` come from `<math.h>`.

#### Exercises

**Exercise 1.16.** Write the bit patterns of `2.0` and `-0.0` in hex.

<details><summary>Answer</summary>

`2.0 = 1 × 2¹` has biased exponent `1024 = 0x400`:
`0x4000000000000000`. `−0.0` is the sign bit alone: `0x8000000000000000`.

</details>

**Exercise 1.17.** What is the smallest positive integer a `float` cannot
represent?

<details><summary>Answer</summary>

`2²⁴ + 1 = 16777217`. Smaller integers need at most 24 significant bits;
this one needs 25 and rounds to `2²⁴` (Example 1.14).

</details>

**Exercise 1.18.** Which of 0.375, 0.75 and 0.2 are exact doubles? Check
with `printf("%a")`.

<details><summary>Answer</summary>

`0.375 = 3/8` and `0.75 = 3/4` are exact (`0x1.8p-2`, `0x1.8p-1`).
`0.2 = 1/5` is not: `0x1.999999999999ap-3`.

</details>

## 1.3 Operators and Conversions

An expression such as `a * b + c` looks like algebra, but each C
operator works in one particular type, chosen by conversion rules that
run first. This sub chapter covers the operators, those rules, overflow,
and the order of evaluation.

### 1.3.1 Arithmetic, Logical and Relational Operators

C's operators resemble Python's, with different spellings (`&&` for
`and`, `!` for `not`) and a few different meanings.

#### The Operator Families

The course's `demo_operators` walks through the families: arithmetic
(`+ - * / %`), relational and equality (`< > <= >= == !=`), logical
(`&& || !`), increment (`++ --`), compound assignment (`+= -= *= /=` and
others) and the conditional operator `c ? a : b`, an `if` that yields a
value. Relational and logical operators yield the `int` 1 or 0
(C11 §6.5.8p6), and any nonzero scalar counts as true.

**Example 1.15** (The course's demo_operators):

```text
--- Example 1.15: The course's demo_operators
a = 17, b = 5
a + b = 22, a - b = 12, a * b = 85
a / b = 3      (integer division truncates)
a % b = 2      (remainder / modulo)
(double)a / b = 3.40 (cast forces real division)
a > b: 1, a == b: 0, a != b: 1
(a > 0 && b > 0): 1, (a < 0 || b > 0): 1, !(a > b): 0
x = 5; x++ evaluates to 5, then x is 6
x = 5; ++x evaluates to 6, then x is 6
acc += 5  -> 15
acc -= 3  -> 12
acc *= 2  -> 24
acc /= 4  -> 6
ternary: bigger of 17 and 5 is 17
```

`(double)a` is a *cast*, an explicit conversion, and makes the division
real. `demo_operators` computes `x++` into its own variable before
printing, because `printf("%d %d", x++, x)` would be undefined
([§1.3.4](#134-side-effects-and-sequencing)).

#### Division Truncates Toward Zero

For integers, `a / b` discards the fractional part, rounding toward zero
(C11 §6.5.5p6, fixed in C99; C89 left negative cases implementation-defined).
`a % b` is then defined so that the identity

    (a/b)·b + a%b = a

holds whenever `a/b` is representable. The remainder therefore takes the
sign of the dividend `a`. Python's `//` instead rounds toward minus
infinity, and its `%` takes the sign of the divisor: in Python `-7 // 2`
is −4 and `-7 % 2` is 1. Dividing by zero, and computing `INT_MIN / -1`
(whose result does not fit), are undefined.

**Example 1.16** (Division truncates toward zero):

```text
--- Example 1.16: Division truncates toward zero
  7 /  2 =  3     7 %  2 =  1   (a/b)*b + a%b =   7
  7 / -2 = -3     7 % -2 =  1   (a/b)*b + a%b =   7
 -7 /  2 = -3    -7 %  2 = -1   (a/b)*b + a%b =  -7
 -7 / -2 =  3    -7 % -2 = -1   (a/b)*b + a%b =  -7
```

The practical trap is the parity test `n % 2 == 1`, false for every
negative odd `n`. Test `n % 2 != 0`, or `n % 2 == 0` as
`classify_number` does.

#### Precedence and Associativity

*Precedence* decides which operator binds first and *associativity*
groups operators of equal precedence; the grammar of C11 §6.5 defines both.
Most of it matches algebra, but three places do not.
The bitwise operators `& ^ |` bind more loosely than `==`, a historical
accident from before C had `&&`. Shifts bind more loosely than `+`.
Relational operators associate left to right, so `a < b < c` is
`(a < b) < c`, which compares 0 or 1 with `c`.

**Example 1.17** (Precedence surprises, parsed the way the compiler parses
them). Each unparenthesized form draws a `-Wparentheses` warning, so the
program writes out the parse explicitly:

```text
--- Example 1.17: Precedence surprises, parsed the way the compiler parses them
x & 1 == 0   parses as x & (1 == 0)  = 0;  (x & 1) == 0 = 1
3 < 2 < 1    parses as (3 < 2) < 1   = 1
1 << 2 + 1   parses as 1 << (2 + 1)  = 8;  (1 << 2) + 1 = 5
```

With `x = 4` the intended test `(x & 1) == 0` is true, but the written
one is `4 & 0 = 0`. Parenthesize whenever bitwise, shift and comparison
operators mix, as
[§11.1.3](11-bit-manipulation.md#1113-shifts-and-the-rules-of-657) does.

#### Exercises

**Exercise 1.19.** Write `floor_div(a, b)` and `floor_mod(a, b)` that
behave like Python's `//` and `%`, using C's `/` and `%`. Check
`floor_div(-7, 2) = −4`, `floor_mod(-7, 2) = 1`, `floor_div(7, -2) = −4`,
`floor_mod(7, -2) = −1`.

<details><summary>Answer</summary>

C's quotient is one too large exactly when the division is inexact and
the operands have opposite signs:
`q = a / b; if (a % b != 0 && ((a < 0) != (b < 0))) q--;`. Likewise
`r = a % b; if (r != 0 && ((r < 0) != (b < 0))) r += b;`. The example
program checks all four values.

</details>

**Exercise 1.20.** With `a = 6` and `b = 3`, evaluate `a & b`, `a | b`,
`a ^ b`, `a && b` and `a || b`. Why is confusing `&` with `&&` dangerous
in a condition?

<details><summary>Answer</summary>

`6 & 3 = 2` (`110 & 011 = 010`), `6 | 3 = 7`, `6 ^ 3 = 5`; both logical
forms are 1. `&` works on bits and evaluates both operands: `2 & 1` is 0
although both are "true", and `(p != NULL) & (*p > 0)` dereferences a null
`p` that `p != NULL && *p > 0` would protect.

</details>

**Exercise 1.21.** Binary search computes the midpoint of two `int`
indices as `(lo + hi) / 2`. Show that this can overflow, and give a form
that cannot when `0 ≤ lo ≤ hi`.

<details><summary>Answer</summary>

If `lo + hi > INT_MAX` the addition overflows, which is undefined; with
`lo = INT_MAX − 2` and `hi = INT_MAX` it does. `lo + (hi - lo) / 2`
never exceeds `hi`, and gives `INT_MAX − 1` here. This bug lived for years
in widely used library code;
[§9.1.2](09-algorithms.md#912-binary-search-and-its-invariant) returns to it.

</details>

### 1.3.2 Promotions and the Usual Arithmetic Conversions

C never adds two `unsigned char`s, or an `int` to a `long`. It first
converts the operands by the *integer promotions* (C11 §6.3.1.1) and the
*usual arithmetic conversions* (§6.3.1.8), which decide whether a
comparison is true and whether a product overflows.

#### Integer Promotions

Each integer type has a *rank*: `_Bool` < `char` < `short` < `int` <
`long` < `long long`, with signed and unsigned versions of a type sharing
its rank. The promotions apply to any operand whose rank is below that of
`int` (and to bit-fields of type `_Bool`, `int` or `unsigned int`): if
`int` can represent every value of the original type, the operand becomes
`int`, otherwise `unsigned int` (C11 §6.3.1.1p2). On every common platform
this means `char`, `short` and their unsigned versions become `int`.
Arithmetic in C therefore never happens in a type narrower than `int`, the
size the hardware's registers handle most naturally. An analogy is a
bank that converts every small coin into a standard note before counting.

**Example 1.18** (Integer promotions):

```text
--- Example 1.18: Integer promotions
type of uc1 + uc2 = int, value 300, sizeof 4
stored back in an unsigned char: 44
type of (short)1 + (unsigned short)1 = int
type of -uc1 = int, value -200
```

`200 + 100` is computed in `int` as 300, though neither operand could
hold it; stored back in an `unsigned char` it becomes `300 mod 256 = 44`.
Even unary minus promotes: `-uc1` is the `int` −200.

#### The Usual Arithmetic Conversions

After promotion, a binary operator with operands of different types
converts them to a common type, in this order (C11 §6.3.1.8):

1. If either operand is floating, convert to the wider floating type
   (`long double`, then `double`, then `float`).
2. Otherwise, if both are signed or both unsigned, convert to the type of
   higher rank.
3. Otherwise, if the unsigned operand's rank is greater than or equal to
   the signed one's, convert the signed operand to the unsigned type.
   *This is the `-1 < 0u` trap.*
4. Otherwise, if the signed type can represent every value of the
   unsigned type, convert the unsigned operand to the signed type.
5. Otherwise, convert both to the unsigned version of the signed type.

Rule 3 is the dangerous one. Converting −1 to `unsigned int` gives
`UINT_MAX = 4294967295`, so `-1 < 0u` is false. Rule 4 depends on the
platform: `-1L < 1u` compares a `long` with an `unsigned int`. On LP64 a
64-bit `long` holds every 32-bit unsigned value, rule 4 applies, and the
comparison is the true `−1 < 1`. On LLP64 Windows `long` is 32 bits, rule
5 applies, both become `unsigned long`, and the comparison is false. The
same source line has different meanings on two mainstream platforms.

**Example 1.19** (The usual arithmetic conversions):

```text
--- Example 1.19: The usual arithmetic conversions
1u + 1L      long
1u + 1LL     long long
1u + 1       unsigned
1L + 1ul     unsigned long
0.1f * 2     float
1L + 1.0     double
-1 < 0u is 0, -1L < 1u is 1, (unsigned)-1 = 4294967295
```

`1u + 1` and `1L + 1ul` follow rule 3, `1u + 1L` rule 4, the floating
cases rule 1. GCC's `-Wsign-compare` (in `-Wextra`) flags the mixed
comparisons: "comparison of integer expressions of different signedness:
'int' and 'unsigned int'". The example program silences it locally with
`#pragma GCC diagnostic`, because here the warning is the lesson.

#### When Two Unsigned Operands Overflow a Signed int

The most vicious consequence of the promotions: with
`uint16_t a = 65535`, the product `a * a` promotes *both* operands to
**signed** `int`, because `int` can represent every `uint16_t`. The exact
product is `4294836225 > INT_MAX`, so the multiplication is signed
overflow, which is undefined, although both operands are unsigned and the
programmer expected wrapping. The fix is to widen one operand to a type
that cannot overflow before multiplying: `(uint32_t)a * a`.

**Example 1.20** (Two unsigned shorts that overflow an int). The program
prints the type of `us * us` without evaluating it (`_Generic` and
`sizeof` never evaluate their operand), and computes the safe version:

```text
--- Example 1.20: Two unsigned shorts that overflow an int
type of us * us = int; 65535 * 65535 = 4294836225 > INT_MAX = 2147483647
(uint32_t)us * us = 4294836225, type unsigned
```

Under UBSan the unwidened product stops the program with a "signed
integer overflow" report, so the example program never computes it.

#### Exercises

**Exercise 1.22.** Predict `TYPE_NAME((short)1 + (unsigned short)1)` and
`TYPE_NAME(1u + 1L)` on LP64 and on LLP64.

<details><summary>Answer</summary>

The first is `int` on both: the operands promote to `int` before any other
rule runs. The second is `long` on LP64 (rule 4: a 64-bit `long` holds
every `unsigned`) but `unsigned long` on LLP64 (rule 5: a 32-bit `long`
cannot).

</details>

**Exercise 1.23.** With `uint8_t x = 200, y = 100;`, what are the type and
value of `x + y`, and what is stored by `uint8_t z = x + y;`?

<details><summary>Answer</summary>

`x + y` is the `int` 300. Assigning it to `uint8_t` converts modulo 256,
so `z` is 44. The comparison `x + y > 255` is true, which surprises anyone
who expects 8-bit arithmetic.

</details>

**Exercise 1.24.** Find the bug:
`int idx = find(s); if (idx < strlen(s)) use(s[idx]);`, where `find`
returns −1 when nothing is found.

<details><summary>Answer</summary>

`strlen` returns the unsigned `size_t`, so rule 3 converts `idx`: −1
becomes `SIZE_MAX` and the test is false, which handles not-found only by
accident: the similar `idx <= strlen(s) - 1` accepts −1 for an empty `s`,
where both sides are `SIZE_MAX`. Test `idx >= 0` first.
`-Wsign-compare` flags the comparison.

</details>

### 1.3.3 Overflow

Every integer type has a largest value. What happens when an operation
passes it depends on whether the type is signed or unsigned, and the
difference is one of the most consequential rules in C.

#### Unsigned Arithmetic Wraps

Unsigned arithmetic is arithmetic modulo 2ᴺ (C11 §6.2.5p9): "a computation
involving unsigned operands can never overflow", because results are
reduced modulo one more than the largest value. The odometer of
[§1.2.1](#121-the-integer-types) rolls over, by definition.

**Example 1.21** (Unsigned arithmetic wraps modulo 2^N):

```text
--- Example 1.21: Unsigned arithmetic wraps modulo 2^N
UINT_MAX + 1u = 0, 0u - 1u = 4294967295
4000000000u + 500000000u = 205032704
(uint8_t)(250 + 10) = 4
```

`4.5×10⁹ − 2³² = 205032704`, and 260 converts to the `uint8_t` 4.
Wrapping suits hashes and checksums and ruins size computations: a
wrapped `n * sizeof(double)` allocates a tiny buffer, which [Chapter 7](07-dynamic-memory.md)
checks for before calling `malloc`.

#### Signed Overflow Is Undefined

Signed overflow is undefined behaviour (C11 §6.5p5), even though C23 now
mandates a two's-complement *representation*: how values are stored and
what overflow does are separate questions. Converting an out-of-range value *to* a
signed type is merely implementation-defined (§6.3.1.3p3), and GCC
documents reduction modulo 2ᴺ.

Compilers use the undefinedness to optimize. Since `x + 1` "cannot"
overflow, `x + 1 > x` is always true. Here is what GCC 13 emits at `-O2`
for `int plus_one_greater(int x) { return x + 1 > x; }`, without and with
`-fwrapv` (the option that defines signed overflow to wrap):

```asm
plus_one_greater:            ; default                 ; with -fwrapv
	mov	eax, 1                                      ; xor eax, eax
	ret                                                 ; cmp edi, 2147483647
	                                                    ; setne al
```

**Example 1.22** (What -O2 makes of x + 1 > x). For every input where the
behaviour is defined, the folded function is right:

```text
--- Example 1.22: What -O2 makes of x + 1 > x
plus_one_greater(0) = 1
plus_one_greater(41) = 1
plus_one_greater(2147483646) = 1
wrapping INT_MAX + 1 gives -2147483648, so a wrapping x + 1 > x would be 0
```

The last line computes what wrapping hardware would produce, in unsigned
arithmetic (defined) converted back (implementation-defined), to show
that the optimized and the "naive" programs disagree exactly at
`INT_MAX`, the one input whose behaviour is undefined. The same reasoning
deletes the classic overflow check `if (x + 1 < x)`: GCC compiles a
function containing it to `return 0`. This is a real security bug
pattern, studied by Wang et al. (2012): a check written *after* the
overflow tests a condition the compiler is entitled to assume false.

#### Checking Before You Compute

Correct checks test *before* the operation, comparing against the limits
with arithmetic that cannot overflow. For addition: `a + b` overflows
exactly when `b > 0 && a > INT_MAX - b`, or `b < 0 && a < INT_MIN - b`.
C23 standardizes this as `ckd_add(&r, a, b)` in `<stdckdint.h>`; GCC and
Clang have long provided `__builtin_add_overflow(a, b, &r)`, which
returns whether the mathematically exact result failed to fit and stores
the wrapped value.

**Example 1.23** (Checking before computing). The example program's
`checked_add`:

```c
static bool checked_add(int a, int b, int *out)
{
    if ((b > 0 && a > INT_MAX - b) || (b < 0 && a < INT_MIN - b)) return false;
    *out = a + b;
    return true;
}
```

```text
--- Example 1.23: Checking before computing
checked_add(INT_MAX, 1)  -> refused
checked_add(INT_MAX, -1) -> ok, 2147483646
checked_add(INT_MIN, -1) -> refused
__builtin_add_overflow(INT_MAX, 1, &w) = 1, w = -2147483648
```

The builtin's result is stored before `w` is printed; reading `w` in the
call that writes it would be unsequenced
([§1.3.4](#134-side-effects-and-sequencing)). Treat `-fwrapv` (overflow
wraps) and `-ftrapv` (overflow aborts) as diagnostics, not fixes: the
source still has UB under any other compiler. A good CI matrix builds
once with `-fsanitize=undefined -fno-sanitize-recover` and once with
`-fwrapv`; any difference in behaviour is a latent signed-overflow bug.

**Example 1.24** (Converting out-of-range values). Conversions differ from
arithmetic. To an unsigned type they are defined (modulo 2ᴺ); to a signed
type, implementation-defined; from floating to integer, they truncate
toward zero, and are undefined if the truncated value does not fit
(C11 §6.3.1.4p1):

```text
--- Example 1.24: Converting out-of-range values
(int)3000000000u = -1294967296  (implementation-defined; GCC reduces mod 2^32)
(signed char)200 = -56, (unsigned char)300 = 44
(int)3.99 = 3, (int)-3.99 = -3
```

`3000000000 − 2³² = −1294967296` and `200 − 256 = −56`. A float-to-int
conversion such as `(int)1e10` is undefined, and on x86-64 the
instruction returns `INT_MIN`; check the range first.

#### Exercises

**Exercise 1.25.** How many times does
`for (unsigned i = 10; i < 11; i--)` run, and why does it stop at all?

<details><summary>Answer</summary>

Eleven times, for `i = 10, 9, …, 0`. Decrementing 0 wraps to `UINT_MAX`,
which fails `i < 11`. It is a correct but obscure way to count down with an
unsigned variable; `for (unsigned i = 11; i-- > 0; )` says the same more
plainly.

</details>

**Exercise 1.26.** Write `checked_mul(int a, int b, int *out)` for
non-negative operands, and find the largest `n` with `n * n ≤ INT_MAX`.

<details><summary>Answer</summary>

For `a, b ≥ 0`, refuse when `b != 0 && a > INT_MAX / b`. The largest
square root is 46340: `46340² = 2147395600 ≤ INT_MAX`, while
`46341² = 2147488281` exceeds it. `__builtin_mul_overflow` agrees.

</details>

**Exercise 1.27.** Why is `abs(INT_MIN)` undefined, and what are
`(unsigned short)70000` and `(short)40000` on this platform?

<details><summary>Answer</summary>

`|INT_MIN| = 2³¹` exceeds `INT_MAX = 2³¹ − 1`, so negating it overflows
(C11 §7.22.6.1 says so explicitly for `abs`). `(unsigned short)70000` is
`70000 − 65536 = 4464`, defined; `(short)40000` is
`40000 − 65536 = −25536`, implementation-defined.

</details>

### 1.3.4 Side Effects and Sequencing

An expression in C can do more than compute a value: `x++` also changes
`x`, and `f()` may print. C11 defines precisely when such *side effects*
take place relative to each other, and leaves some combinations undefined.

#### Increment, Decrement and Side Effects

A *side effect* is a change to the state of the execution environment:
modifying an object, writing to a file, accessing a volatile object
(C11 §5.1.2.3p2). Assignment and the increment operators are expressions with
side effects. Postfix `x++` yields the *old* value of `x` and, as a side
effect, increments it; prefix `++x` yields the *new* value.

**Example 1.25** (Prefix and postfix increment):

```text
--- Example 1.25: Prefix and postfix increment
x = 5; a = x++; b = ++x; c = x--; d = --x;
a = 5, b = 7, c = 7, d = 5, x = 5
```

As a standalone statement or in a `for` header, `i++` and `++i` do the
same thing, and an optimizing compiler generates identical code.

#### Unsequenced and Indeterminately Sequenced Evaluations

C11 replaced "sequence points" with a *sequenced-before* relation
(C11 §5.1.2.3p3). Two evaluations are sequenced (one finishes first),
*indeterminately sequenced* (one finishes first, unspecified which), or
*unsequenced* (they may overlap). The rules that bite:

- If a side effect on a scalar object is unsequenced relative to another
  side effect, or to a value computation using the same object, the
  behaviour is **undefined** (C11 §6.5p2). `i = i++ + 1`, `a[i] = i++` and
  `printf("%d %d", x++, x)` are all UB.
- The order in which function arguments are evaluated is **unspecified**,
  and calls are indeterminately sequenced with each other: they do not
  interleave, but nothing says which runs first (§6.5p3, §6.5.2.2p10).
  That is unspecified, not undefined, behaviour.

Picture two cooks: "fry the onions" and "boil the pasta" may happen in
either order with the same dinner, but "salt the soup" and "taste the
soup" given to both at once, unordered, have no defined outcome.

**Example 1.26** (Argument evaluation order is unspecified). The function
`logged(tag, value)` appends `tag` to a global string and returns `value`;
`add3` adds its three arguments:

```text
--- Example 1.26: Argument evaluation order is unspecified
add3(logged a, logged b, logged c) = 6, evaluation order "cba"
sequenced next_id() calls: 1, 2, 3
```

The sum is defined, but GCC evaluated the arguments right to left. The
course's own demo hit this rule: `main.c` once printed
`printf("%d, %d, %d", next_id(), next_id(), next_id())`, where `next_id`
counts up from a `static` counter
([§12.3.1](12-advanced-topics.md#1231-storage-duration-and-static)), and GCC printed
`3, 2, 1`. `main.c` now stores the calls in separate statements.
While the course's `theory_examples.c` was written, GCC's `-Wsequence-point` (part of
`-Wall`) caught the same class of bug in a draft
`CHECK(__builtin_add_overflow(..., &r) && ..., "%d", r)`, where `r` is
written in one argument and read in another.

#### Operators That Sequence

Four operators sequence their left operand before the right: `&&`, `||`,
the conditional `?:` (the condition before the chosen branch) and the
comma operator (C11 §6.5.13–§6.5.17). `&&` and `||` also *short-circuit*:
they skip the right operand when the left one decides the result, which
makes guards such as `p != NULL && *p > 0` safe.

**Example 1.27** (Operators that sequence: && || ?: and comma). A counter
records how often `positive_counted` is called:

```text
--- Example 1.27: Operators that sequence: && || ?: and comma
f(-1) && f(2) = 0 after 1 call(s)
f(1)  || f(2) = 1 after 1 call(s)
f(-1) || f(2) = 1 after 2 call(s)
p != NULL && *p > 0 with p == NULL: 0 (no dereference)
i = 5; i = (i++, i + 1);  ->  i = 7
MAX(m++, 7) with m = 3: 7, m = 4;  with q = 9: 10, q = 11
```

`i = (i++, i + 1)` is well-defined: the comma sequences `i++` before
`i + 1`, which reads 6. The same sequencing makes `MAX(i++, j)`
well-defined, if surprising. It expands to
`((i++) > (j) ? (i++) : (j))`: the condition is sequenced before the
branch, so when `q = 9` wins, it is incremented twice and the result is
10, not 9.
[§12.2.2](12-advanced-topics.md#1222-safer-alternatives-to-function-like-macros)
returns to this as the main argument for
`static inline` functions over macros.

#### Exercises

**Exercise 1.28.** Which of these are UB, unspecified, or fine?
`a[i] = i++;` `f(i++, i++);` `i = (i++, i + 1);` `x = x++ ? 1 : 2;`

<details><summary>Answer</summary>

UB (the read of `i` for the index is unsequenced with the increment); UB
(two unsequenced modifications; the evaluation order of the arguments is
irrelevant); fine (the comma operator sequences); fine (`?:` sequences the
condition, including its side effect, before the branch, and the
assignment comes after both; with `x = 5` the result is 1).

</details>

**Exercise 1.29.** Fix `printf("%d %d\n", x++, x);` so that it prints the
old and the new value, with defined behaviour.

<details><summary>Answer</summary>

Sequence the side effect in its own statement:
`int old = x++; printf("%d %d\n", old, x);`. This is exactly what
`demo_operators` does.

</details>

**Exercise 1.30.** Explain why `MAX(i++, j)` can increment `i` twice, and
write a replacement without that flaw.

<details><summary>Answer</summary>

The macro text names `a` twice, so `i++` appears twice in the expansion
and runs twice when it is the larger value. A function evaluates each
argument once:
`static inline int max_int(int a, int b) { return a > b ? a : b; }`.
C11's `_Generic` can dispatch such functions by type ([Chapter 12](12-advanced-topics.md)).

</details>

## 1.4 Control Flow

Statements run one after another unless a *control-flow* statement says
otherwise. C has two kinds: *selection* (`if`, `switch`) chooses among
paths, and *iteration* (`for`, `while`, `do`) repeats one. Both test a
*controlling expression* of scalar type, which is true when it compares
unequal to 0 (C11 §6.8.4.1p2, §6.8.5p4).

### 1.4.1 Selection

#### if and else

`if (condition) statement else statement` runs one of two statements.
A chain of `else if` tests conditions in order and takes the first that
holds, so later tests may assume the earlier ones failed. The course's
`classify_number` relies on that:

```c
static const char *classify_number(int n)
{
    if (n < 0) {
        return "negative";
    } else if (n == 0) {
        return "zero";
    } else if (n % 2 == 0) {
        return "positive even";
    } else {
        return "positive odd";
    }
}
```

A string literal has *static storage duration* (C11 §6.4.5p6), so returning
a pointer to it is safe, unlike a pointer to a local array
([Chapter 5](05-pointers.md)).
Always use braces: an `else` belongs to the nearest unmatched `if`,
whatever the indentation says (Exercise 1.32).

**Example 1.28** (The course's demo_control_flow). `demo_control_flow`
runs `classify_number` over four samples and `weekday_name` over a valid
and an invalid day:

```text
--- Example 1.28: The course's demo_control_flow
 -7 is negative
  0 is zero
  4 is positive even
  9 is positive odd
day 3 is Wednesday, day 9 is invalid day
```

#### switch and Fall-Through

`switch (expr)` evaluates an integer expression once and jumps to the
matching `case` label, or to `default`. Labels are only entry points,
like the floor buttons of a lift: execution continues downward through
later labels until a `break`, a `return` or the closing brace
(*fall-through*). The course's `weekday_name` ends every case with
`return`, and its `default` arm handles invalid input. A missing `break`
is a classic bug; `-Wimplicit-fallthrough` (in `-Wextra`) warns unless a
comment such as `/* fall through */` marks it deliberate.

**Example 1.29** (switch: stacked labels and deliberate fall-through).
`days_in_month` stacks the labels of the 30-day months and asks
`is_leap` about February; the Gregorian rule
`(y % 4 == 0 && y % 100 != 0) || y % 400 == 0` is a single expression.
`countdown_from` falls through on purpose:

```c
switch (level) {
case 3: used += (size_t)snprintf(buf + used, size - used, "three ");
        /* fall through */
case 2: used += (size_t)snprintf(buf + used, size - used, "two ");
        /* fall through */
case 1: snprintf(buf + used, size - used, "one");
        break;
default: snprintf(buf, size, "nothing");
        break;
}
```

```text
--- Example 1.29: switch: stacked labels and deliberate fall-through
1900: leap 0, February 28 days, year 365 days
2000: leap 1, February 29 days, year 366 days
2024: leap 1, February 29 days, year 366 days
2025: leap 0, February 28 days, year 365 days
countdown_from(3): three two one
countdown_from(2): two one
countdown_from(1): one
countdown_from(0): nothing
```

1900 is divisible by 100 but not by 400, so it is not a leap year; 2000
is. For dense case values the compiler can build a *jump table*, one
indexed load instead of a chain of comparisons.

#### Exercises

**Exercise 1.31.** Using `is_leap`, count the leap years from 1901 to
2000 inclusive.

<details><summary>Answer</summary>

25: every fourth year from 1904 to 2000, and 2000 counts because it is
divisible by 400.

</details>

**Exercise 1.32.** With `x = 5` and `y = -1`, what does this print?

```c
if (x > 0)
    if (y > 0)
        printf("both positive\n");
else
    printf("x is not positive\n");
```

<details><summary>Answer</summary>

`x is not positive`, which is false. The `else` belongs to the inner
`if` (C11 §6.8.4.1p3), despite the indentation. GCC's `-Wdangling-else` (in
`-Wall`) suggests explicit braces, which remove the ambiguity.

</details>

**Exercise 1.33.** Rewrite `weekday_name` as a lookup in a
`static const char *const names[]` array. What must the function check
first, and what does it return for 0 and 8?

<details><summary>Answer</summary>

It must check `day >= 1 && day <= 7` before indexing `names[day - 1]`;
reading outside the array is undefined ([Chapter 3](03-arrays-strings.md)). For 0 and 8 it
returns `"invalid day"`, as the `switch` version's `default` does.

</details>

### 1.4.2 Iteration

#### for, while and do-while

`while (cond) body` tests before each pass and may run zero times.
`do body while (cond);` tests after, so the body runs at least once.
`for (init; cond; step) body` is `init; while (cond) { body step; }`,
except that `continue` still runs `step` and a variable declared in
`init` is local to the loop. Python's `for i in range(n)` is
`for (int i = 0; i < n; i++)`; C loops run over indices or pointers.

**Example 1.30** (The course's demo_loops). `demo_loops` shows each loop,
`break` and `continue`, and two nested loops that print a multiplication
table:

```text
--- Example 1.30: The course's demo_loops
for      : 0 1 2 3 4 
while    : 5 4 3 2 1 
do-while : 0 1 2 
break    : 0 1 2 3 
continue : 1 3 5 7 9 (odd numbers only)
nested loops (3x3 multiplication table):
   1   2   3
   2   4   6
   3   6   9
```

#### break, continue and Loop Exits

`break` leaves the innermost loop (or `switch`); `continue` skips to the
next test, after the `step` in a `for`. To leave an outer loop, move the
loops into a function and `return`.

**Example 1.31** (while, break and continue at work). The *Collatz*
iteration replaces `n` by `n/2` if it is even and by `3n + 1` if odd; it
is conjectured, not proven, to reach 1 from every start, so the loop
cannot be a counted `for`. An infinite `for (;;)` with a `break` finds
the first square above 2026, and a `continue` skips the multiples of 3 in
a sum:

```text
--- Example 1.31: while, break and continue at work
Collatz from 27: 111 steps, peak 9232
smallest n with n*n > 2026: 46  (45*45 = 2025)
sum of 1..100 skipping multiples of 3: 3367  (5050 - 3*561 = 3367)
```

The check on the sum is independent: the multiples of 3 up to 100 are
`3 × (1 + … + 33) = 3 × 561 = 1683`, and `5050 − 1683 = 3367`.

#### Loop Counters and Off-by-One Errors

The commonest loop bug is the *fencepost* error: a 100 m fence with
posts every 10 m needs 11 posts. The half-open `for (i = a; i < b; i++)`
runs exactly `b − a` times, a step `s` gives `⌈(b − a)/s⌉`, and counting
down with an unsigned index must test before decrementing (Exercise 1.8).

**Example 1.32** (Counting loops and fenceposts):

```text
--- Example 1.32: Counting loops and fenceposts
i = 3; i < 10: 7 trips   i = 3; i <= 10: 8 trips   i = 0; i < 10; i += 3: 4 trips
countdown with size_t: 4 3 2 1 0 (5 values)
```

`for (size_t i = 5; i-- > 0; )` tests the old value, then decrements, so
the body sees 4 down to 0.

#### Exercises

**Exercise 1.34.** Using `collatz_steps`, find the start below 100 with
the longest trajectory.

<details><summary>Answer</summary>

97, which takes 118 steps. The example program checks it under
"Exercise answers".

</details>

**Exercise 1.35.** Count the decimal digits of a non-negative `int` by
repeated division by 10. Why is `do`-`while` the right loop?

<details><summary>Answer</summary>

`int d = 0; do { d++; n /= 10; } while (n != 0);`. The number 0 has one
digit; a `while` loop would test `n != 0` first and report zero digits.
2026 gives 4.

</details>

**Exercise 1.36.** Write nested loops that print a triangle of `*`, one in
the first row and four in the fourth. How many stars are printed for
`n` rows?

<details><summary>Answer</summary>

`for (int r = 1; r <= n; r++) { for (int c = 1; c <= r; c++) putchar('*'); putchar('\n'); }`.
Row `r` prints `r` stars, so the total is `1 + 2 + … + n = n(n + 1)/2`:
10 for four rows. The inner loop's bound depends on the outer variable,
as in the course's multiplication table.

</details>

## 1.5 Floating-Point Arithmetic in Practice

[§1.2.3](#123-floating-point-types) showed how a `double` is stored. This
sub chapter shows what happens when it is computed with: each operation
rounds, rounding errors combine, and simple formulas can lose all their
accuracy. The physics version of every point here, the simulation clock
that drifts, closes the chapter.

### 1.5.1 The Rounding Model

#### Correct Rounding and the Unit Roundoff

IEEE 754 requires the basic operations `+ − × ÷` and `√` to be
**correctly rounded**: the result is the exact mathematical result,
rounded to the nearest representable number (ties going to the neighbour
whose last significand bit is 0, *round half to even*). Since the gap
between neighbours at `x` is at most `2⁻⁵²|x|`, the relative error of one
operation is at most half that:

    fl(a ∘ b) = (a ∘ b)(1 + δ),   |δ| ≤ u = 2⁻⁵³ ≈ 1.11×10⁻¹⁶.

`u` is the *unit roundoff*, half of `DBL_EPSILON = 2⁻⁵²`. This model, every
operation exact and then perturbed by at most `u`, underlies all
rounding-error analysis (Higham 2002). Picture a ruler whose marks spread
out with distance from zero; every result is read to the nearest mark.

**Example 1.33** (Correct rounding and ties to even). The program adds
fractions of `eps = DBL_EPSILON` to 1 and reports where the sum landed:

```text
--- Example 1.33: Correct rounding and ties to even
eps = 2^-52 = 2.2204460492503131e-16, u = 2^-53 = 1.1102230246251565e-16
1 + eps/2    -> 1 + 0 eps
1 + 0.75 eps -> 1 + 1 eps
1 + 1.5 eps  -> 1 + 2 eps
```

`1 + eps/2` is exactly halfway between 1 and `1 + eps`. The tie goes to 1,
whose significand ends in 0. `1 + 0.75 eps` is past the midpoint and
rounds up. `1 + 1.5 eps` is again a tie, between `1 + eps` (odd last bit)
and `1 + 2 eps` (even), and goes up. Ties to even avoids the upward bias
that "round half up" would add to long sums.

#### Addition Is Not Associative

Because every operation rounds, `(a + b) + c` and `a + (b + c)` can
differ. Compilers may therefore not reassociate floating-point
expressions, even to vectorize a sum, without `-ffast-math`.

How intermediates are rounded is reported by `FLT_EVAL_METHOD` in
`<float.h>`. On x86-64 with SSE2 it is 0: every operation rounds to its
own type. On the old x87 unit (`FLT_EVAL_METHOD = 2`) intermediates are
kept in 80-bit `long double` and rounded only when stored to memory, and
storing depends on register pressure. That is the source of the folklore
bug "the result changes when I add a `printf`": the call forces a value
out of an 80-bit register into a 64-bit variable.

**Example 1.34** (Addition is not associative):

```text
--- Example 1.34: Addition is not associative
(1e16 + 1) - 1e16 = 0, (1e16 - 1e16) + 1 = 1
spacing of doubles at 1e16: 2
0.1 added ten times = 0.99999999999999989
FLT_EVAL_METHOD = 0 (0: each operation rounds to its own type)
```

`10¹⁶` lies in `[2⁵³, 2⁵⁴)`, where doubles are 2 apart, so `10¹⁶ + 1` is a
tie and rounds to the even `10¹⁶`; the 1 is lost before the subtraction.
Ten additions of the stored 0.1 land one ulp below 1.

#### Comparing Floating-Point Numbers

Since computed results carry rounding errors, `==` between them is rarely
the right test. Nor is `fabs(a − b) <= DBL_EPSILON`: `DBL_EPSILON` is the
spacing at 1, and for `a ≈ 10⁶` the spacing is `2⁻³³ ≈ 1.2×10⁻¹⁰`, so the
test is either exact equality or nothing. A tolerance must scale with the
operands. The standard pattern, used by Python's `math.isclose`, combines
a relative and an absolute tolerance:

    |a − b| ≤ max(abs_tol, rel_tol · max(|a|, |b|)).

The absolute part is needed near zero, where no relative tolerance can
accept `10⁻²⁰` as equal to 0.

**Example 1.35** (Comparing doubles with a tolerance):

```text
--- Example 1.35: Comparing doubles with a tolerance
0.1 + 0.2 == 0.3: 0;  nearly_equal(0.1 + 0.2, 0.3, 1e-12, 0): 1
neighbours at 1e6 differ by 1.1641532182693481e-10; |a - b| <= DBL_EPSILON: 0
nearly_equal(1e-20, 0, 1e-12, 1e-15): 1;  with abs_tol 0: 0
```

#### Exercises

**Exercise 1.37.** Show that `fabs(a − b) <= DBL_EPSILON` is a meaningless
equality test for `a ≈ 10⁶`, and write a relative-plus-absolute tolerance
test.

<details><summary>Answer</summary>

`10⁶` lies in `[2¹⁹, 2²⁰)`, where the spacing of doubles is
`2^(19−52) = 2⁻³³ ≈ 1.16×10⁻¹⁰`, much larger than `DBL_EPSILON`. Two
distinct doubles there differ by at least that, so the test accepts only
`a == b`. Use `|a − b| ≤ max(abs_tol, rel_tol · max(|a|, |b|))`, as
`nearly_equal` in Example 1.35 does.

</details>

**Exercise 1.38.** Is `3 * 0.1 == 0.3`? If not, how many ulps apart are
the two sides?

<details><summary>Answer</summary>

No. `3 * 0.1` rounds to `0.30000000000000004`, the same double as
`0.1 + 0.2`, one ulp above the double nearest 0.3.

</details>

**Exercise 1.39.** A `double` loop counter `c` is incremented by 1.0 per
event. At what value does it stop increasing, and where would a `float`
counter stop?

<details><summary>Answer</summary>

At `2⁵³ = 9007199254740992`: there the spacing becomes 2, `2⁵³ + 1` is a
tie, and it rounds back to the even `2⁵³`. A `float` stalls at
`2²⁴ = 16777216`, only about 17 million events. Count with an integer
type.

</details>

### 1.5.2 Cancellation and Accumulation

#### Catastrophic Cancellation

Subtracting two nearly equal numbers is exact (Sterbenz' lemma: if
`a/2 ≤ b ≤ 2a`, then `a − b` is representable), but it exposes the errors
already present in the operands. If `a` and `b` agree in their first 12
digits, their difference has only the remaining 4 correct digits: the
leading digits *cancel*, and the relative error grows by the ratio
`|a|/|a − b|`. Think of measuring the thickness of a page by measuring a
book with and without it.

The standard example is `(1 − cos x)/x²`, which tends to 1/2 as `x → 0`.
At `x = 10⁻⁸`, `cos x = 1 − 5×10⁻¹⁷ + …`, and the double nearest that is
1, because the spacing below 1 is `2⁻⁵³ ≈ 1.1×10⁻¹⁶`. The numerator
computes `1 − 1 = 0`. The algebraically equal form `2 sin²(x/2)/x²`, from
`1 − cos x = 2 sin²(x/2)`, contains no subtraction and is accurate.

**Example 1.36** (Catastrophic cancellation in (1 - cos x)/x^2):

```text
--- Example 1.36: Catastrophic cancellation in (1 - cos x)/x^2
x = 1e-02  naive 0.49999583334736641  stable 0.49999583334722214
x = 1e-04  naive 0.49999999696126451  stable 0.49999999958333341
x = 1e-06  naive 0.50004445029117051  stable 0.49999999999995831
x = 1e-08  naive 0.00000000000000000  stable 0.50000000000000000
```

The stable column matches the Taylor series `1/2 − x²/24 + x⁴/720` to
10⁻¹⁵. The naive one loses digits steadily: at `x = 10⁻⁴` the numerator
is about `5×10⁻⁹` with an error near `10⁻¹⁶`, so half the digits are
gone; at `10⁻⁸` all are. The cure is to rewrite the formula.

#### The Simulation Clock and Compensated Summation

Naive summation of `n` terms has error up to about `(n − 1)u Σ|xᵢ|`.
*Kahan's compensated summation* carries the rounding error of each
addition into the next. It rests on *Fast2Sum*: for `|a| ≥ |b|`, with `s = a + b` and
`e = b − (s − a)`, `e` is exactly the rounding error, `a + b = s + e`
(Exercise 1.40). Kahan's loop subtracts the previous step's error from the
next term before adding it:

```c
double y = dt - comp;        /* the term, corrected by the last error */
double tmp = kt + y;         /* the rounded sum */
comp = (tmp - kt) - y;       /* what the rounding lost (negated) */
kt = tmp;
```

Its error bound is about `2u Σ|xᵢ|`, independent of `n` (Higham 2002).

The physics version is the **simulation clock**: every time-stepping
code that does `t += dt` accumulates rounding error.

**Example 1.37** (A simulation clock: t += dt drifts). The program runs
10⁷ steps of 0.001 s in `double`, in `float`, and with Kahan's loop, and
compares each clock with `t = n·dt`:

```text
--- Example 1.37: A simulation clock: t += dt drifts
t += 0.001, 10^7 steps: double err 1.579e-06, float err -2.198e+02, Kahan err 0.000e+00
t = n*dt at n = 10^7: 10000
float spacing at 8192: 0.000976562, at 16384: 0.001953125
```

After 10⁷ steps the double clock is off by 1.6 μs and the float clock by
220 s. A float's spacing near `t = 8192` s is `2⁻¹⁰ ≈ 0.000977` s,
comparable to `dt` itself, so each increment there is mostly rounding.
The Kahan clock is exact here. The simplest cure is an integer step
counter: `t = n * dt` has one rounding error however long the run.

#### Exercises

**Exercise 1.40.** Prove that Fast2Sum (`s = a + b; e = b − (s − a)`,
with `|a| ≥ |b|`) recovers the rounding error *exactly*. Kahan summation
is built on it.

<details><summary>Answer</summary>

The rounding error `a + b − s` of a correctly rounded sum is itself
representable. With `|b| ≤ |a|`, `z = s − a` is exact: by Sterbenz' lemma
when the signs agree (`s` lies between `a` and `2a`), and by a short case
analysis on exponents otherwise (Higham 2002, section 4.3). Then `b − z` equals
the representable error, so it too is computed exactly. The example
program checks `e` against `long double`.

</details>

**Exercise 1.41.** Repeat the clock experiment with `dt = 1/1024` and
1 024 000 steps. Why does the naive double clock now end at exactly
1000?

<details><summary>Answer</summary>

`1/1024 = 2⁻¹⁰` is exact, and every partial sum `k·2⁻¹⁰ ≤ 1000` is a
multiple of `2⁻¹⁰` below `2⁵³·2⁻¹⁰`, so it is representable and no
addition rounds. Choosing power-of-two time steps is a real technique in
simulation codes.

</details>

**Exercise 1.42.** Compute `√(x + 1) − √x` at `x = 10¹²` directly, and
find a form without cancellation.

<details><summary>Answer</summary>

Multiply by the conjugate: `√(x+1) − √x = 1/(√(x+1) + √x)`. At
`x = 10¹²` the stable form gives `4.9999999999987493e-07`; the direct
difference gives `5.0000380724668503e-07`, wrong in the sixth digit.

</details>

## Further reading

- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011. The final public
  draft N1570 is the usual working reference.
- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- S. P. Harbison and G. L. Steele, *C: A Reference Manual*, 5th ed.,
  Prentice Hall, 2002.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- X. Wang, H. Chen, A. Cheung, Z. Jia, N. Zeldovich and M. F. Kaashoek,
  *Undefined Behavior: What Happened to My Code?*, Proceedings of APSys,
  2012.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd
  ed., SIAM, 2002.
- IEEE, *IEEE Standard for Floating-Point Arithmetic* (IEEE 754-2019),
  IEEE, 2019.
