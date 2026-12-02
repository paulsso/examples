# Introduction

C is a small language with a large shadow. Its core can be learned in a few
weeks, yet programs written in it run the operating system on your laptop,
the interpreter behind your Python scripts and the firmware in your car. This
book teaches C from the first `printf` to interfaces built from function
pointers. It also teaches what the syntax does not show: what the language
standard actually promises, what the compiler and the hardware do with your
code, and how to write C that is correct, safe and fast, with evidence for
each claim.

The book follows a course whose code checks itself. Every number in the
book, from the size of a struct to the comparisons merge sort makes, is
printed by a program that also asserts it. When the text says that a
linked-list node occupies 32 bytes of heap, a line of C has measured that
fact on the book's platform and a second line has compared it with an
independent value.

## Why learn C

Most of the software stack rests on C. The Linux kernel, SQLite, CPython,
the core of NumPy, most embedded firmware and the system libraries of every
major operating system are written in it. Code that is not written in C
usually *talks* in C: when Python calls a compiled library, or Rust calls the
operating system, they meet at the C calling convention. Knowing C means
being able to read the layer everything else stands on.

C is also the most direct way to learn how a computer runs a program. In
Python a list grows by itself, an integer never overflows, and a bad index
raises an `IndexError`. In C each of those conveniences is visible work that
the programmer does, or forgets to do.

| Operation | Python | C |
|---|---|---|
| Add two large integers | exact, any size | fixed width; signed overflow is undefined |
| Index past the end | raises `IndexError` | no check; undefined behaviour |
| Grow a list | `append` reallocates for you | you call `realloc` and track capacity |
| Free memory | garbage collector | one `free` per allocation, by you |
| Report an error | raise an exception | return a status code, set `errno` |
| Know a value's type at run time | always | never; types exist at compile time |

These differences are the price of C's strengths: a program whose memory
layout and cost you can predict to the byte and the cycle, and which needs no
garbage collector or interpreter, so it can sit underneath them. A Python
programmer who learns C gains a picture of what `list.append` and a `dict`
lookup really cost.

## What this book teaches beyond syntax

C's grammar fits on a few pages. The hard part is the *meaning* of a program,
and five themes recur in every chapter.

**The abstract machine.** The C standard does not describe your CPU. It
describes an imaginary computer, the *abstract machine* (C11 §5.1.2.3), and
promises only that your program's *observable behaviour* (its input, output
and `volatile` accesses) matches what that machine would do. Everything else
the compiler may rearrange, merge or delete under the *as-if rule*. Picture a
restaurant kitchen: the menu says what reaches the table, and the chef may
cook in any order, or skip a garnish no one sees, as long as the plates match
the menu.

**Undefined behaviour.** For some operations, such as signed overflow,
reading past an array or using freed memory, the standard imposes no
requirements at all (C11 §3.4.3). This does not mean "some unknown result";
it means the rules of the game no longer apply. Compilers assume undefined
behaviour never happens and optimize on that assumption: GCC at `-O2`
compiles `return x + 1 > x;` to `return 1;`, and the same reasoning deletes
overflow checks written after the fact, a classic security bug. The book
names each rule with its section number and shows the defined way to get
what you meant.

**Memory.** You will see how `int m[3][3]` lies in memory row by row, why
`struct { char a; double b; char c; }` takes 24 bytes while the same members
reordered take 16, what `malloc` does underneath (glibc turns a 100-byte
request into a 112-byte chunk), and what it means for each allocation to have
exactly one owner and exactly one `free`.

**Performance.** Speed in C comes less from clever instructions than from
how data moves between memory and processor. Memory travels in 64-byte cache
lines, and a chain of dependent pointer loads cannot be overlapped; one
measurement in [Chapter 8](08-data-structures.md) found a shuffled linked list
about 76 times slower to sum than an array of the same values. Asymptotics
matter too: `strlen` in a loop condition turns a linear scan quadratic.

**Safety.** Most security bugs in C are memory bugs: buffer overflows,
use-after-free, overflow in a size calculation. The book treats safety as a
habit: bounds passed with every array, `snprintf` instead of `strcpy`, the
size check before `malloc(n * size)`, return codes always checked, and
sanitizers that catch what reviews miss.

## Who this book is for

The book is written for first- and second-year university students in
computer science, physics or engineering who have programmed before, in
Python, MATLAB or Java, and are new to C. It suits a first course in systems
programming, a C course for scientists and engineers, or self-study by anyone
who will write operating-system, embedded or numerical code. Readers who
already write some C will find that the second half of most sections, on
what the standard and the compiler really do, is new to them.

The prerequisites are modest.

- **Programming experience** in any language: variables, loops,
  conditionals, functions, arrays or lists.
- **Binary and hexadecimal**: what a bit is, that 2¹⁰ = 1024.
  [Chapter 1](01-fundamentals.md) and [Chapter 11](11-bit-manipulation.md)
  develop the rest.
- **Elementary mathematics**: logarithms and sums for the cost of algorithms,
  matrix multiplication for [Chapter 4](04-matrices.md), and complex numbers
  for a few physics-flavoured examples. Proofs, such as the amortized cost of
  a growing array, are done step by step.
- **A little mechanics**, only for the integrators of
  [Chapter 12](12-advanced-topics.md): the harmonic oscillator and its energy.

No course in computer architecture or compilers is assumed; every term, from
*lvalue* to *cache line*, is defined where it first appears. To run the code
you need `gcc`, `make` and `python3` on Linux (a virtual machine or the
Windows Subsystem for Linux works too).

## How the book is organized

Each chapter has four levels, numbered so that any passage can be referred to
exactly.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three to five **sub chapters**, numbered `N.k`, each covering one
  major idea, such as integer conversions or struct layout.
- Each sub chapter has two to four **sections**, numbered `N.k.m`, and each
  section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

A reference such as `§5.2` means sub chapter 2 of [Chapter 5](05-pointers.md), and `§5.2.1` a
section within it. References to the book's chapters and sections are
always links, which become page numbers in print; examples and exercises
are named in plain text. References to the C standard are never links: they
are plain text, introduced by "C11" (C11 §6.5p2). So an unlinked § always
means the C standard, and a linked § always means this book.

**Worked examples** are numbered through the chapter as **Example N.j**. An
example poses a concrete question, works it in prose and code, and shows the
output of the chapter's program in a shaded block starting with a line such
as `--- Example 6.13: The course's Student and TaggedValue`. That block is a verbatim copy
of the program's output, compared with a fresh run whenever the book is
built.

**Exercises** are numbered **Exercise N.j.**, at least two and usually three
to five at the end of every section. They mix programs to write, bugs to find in a short listing,
outputs to predict before running the code, and conceptual questions (why is
this undefined, and what might a compiler do with it?). Every exercise has an
answer or, for open-ended ones, a hint: folded away on the web, printed in
full in the book. Try each exercise before opening its answer. Answers that
state a number are checked like the examples.

Each chapter ends with **Further reading**. Works are cited in the text by
author and year, such as Kernighan and Ritchie (1988) or Goldberg (1991),
and the chapter lists are merged into one numbered **Bibliography** at the
end of the book. Two appendices precede it.

- **Appendix A, Running the course**: building and running the course
  program and its companions.
- **Appendix B, Code reference**: a function-by-function account of the
  course program `main.c` (`safe_divide`, `vec_push`, `list_delete`,
  `merge_sort` and the rest), with the idioms and pitfalls each one teaches.
  The chapters quote this code; the appendix is where to look up a
  function's contract.

## A roadmap

One paragraph per chapter follows. Every number quoted is printed and checked
by the course's programs, and the chapter named derives it.

**[Chapter 1](01-fundamentals.md), Fundamentals: Types, Operators and Control
Flow.** Types, operators, `if`, `switch` and loops, and beneath them the
abstract machine. Sequencing rules make `i = i++ + 1` undefined and the order
of function arguments unspecified, which is why the course's `printf` of
three `next_id()` calls once printed `3, 2, 1`. The usual arithmetic
conversions explain why `-1 < 0u` is false, and why `uint16_t` times
`uint16_t` can overflow a *signed* `int`. IEEE 754 follows: machine epsilon
`2⁻⁵²`, `0.1 + 0.2` landing one unit in the last place above `0.3`, and a
clock advanced by `t += 0.001` that after 10⁷ steps is off by 1.6 μs in
`double` and by 220 s in `float`.

**[Chapter 2](02-functions.md), Functions and Recursion.** Parameters, return
values, scope and recursion, and the calling convention that passes the first
six integer arguments in registers. Euclid's algorithm is proved with a loop
invariant, and Lamé's worst case measured: `gcd(F(n+1), F(n))` takes `n − 1`
steps. The 64-bit limits are located exactly, `F(92)` and `20!`;
exponentiation by squaring computes `2⁶²` with 9 multiplications where
`int_power` uses 62; and trial division and the sieve agree that 9592 primes
lie below 100,000.

**[Chapter 3](03-arrays-strings.md), Arrays and Strings.** Arrays, their decay
to pointers (C11 §6.3.2.1p3), and strings as a protocol of bytes ended by
`'\0'`. Ten `int`s have `sizeof` 40 in their own scope but become an 8-byte
pointer when passed to a function. Hand-written `my_strlen`, `my_strcpy`,
`my_strcmp` and `my_strcat` show what the library does, and `strlen` left in a
loop condition scans 4,004,001 bytes of a 2000-character string where hoisting
it scans 2001.

**[Chapter 4](04-matrices.md), Matrices and Two-Dimensional Arrays.**
Row-major layout verified byte by byte, variable-length array parameters,
one-block heap matrices, and the `const` quirk fixed only in C23. The course's
`matrix_multiply` and `matrix_transpose` are tested with an identity that
catches index bugs, `(AB)ᵀ = BᵀAᵀ`, and the Pauli matrices satisfy
`σ_x σ_y = iσ_z` with *exact* equality, because every entry is exactly
representable. Loop order and cache blocking close the chapter.

**[Chapter 5](05-pointers.md), Pointers.** Addresses, dereferencing, pointer
arithmetic that scales by the pointed-to size (`p + 1` advances 4 bytes for an
`int`, 8 for a `double`, 48 for a `Student`), pointers to pointers, and
function pointers with dispatch tables. Arithmetic is defined only within an
array and one past its end (C11 §6.5.6p8). *Provenance* follows: `pair.x + 4`
may compare equal to `pair.y`, yet writing through it is undefined. `restrict`
explains why `memcpy` may not be given overlapping buffers while `memmove` may.

**[Chapter 6](06-structs-enums-unions.md), Structs, Enums and Unions.**
User-defined types and their layout. The course's `Student` is 48 bytes with 4
bytes of padding after `id`; the tagged union `TaggedValue` is 16. Strict
aliasing (C11 §6.5p7) lets a compiler assume an `int *` and a `float *` never
meet, and the chapter shows the legal ways to reinterpret bytes: `memcpy`, a
union, or `unsigned char`. The fast inverse square root, rewritten without
undefined behaviour, has a maximum relative error of 0.175%.

**[Chapter 7](07-dynamic-memory.md), Dynamic Memory.** `malloc`, `calloc`,
`realloc`, `free` and the ownership rule, and glibc's allocator underneath. A
toy first-fit allocator shows external fragmentation: 3744 bytes free, no hole
larger than 3600. The course's `IntVector` doubles its capacity, so a million
pushes need 19 reallocations; a potential-function proof shows O(1) amortized
cost, and measurement agrees: 1.05 element copies per push for doubling, 2.10
for growth by 1.5, 31,249.5 for growth by a fixed 16. The `n * size` overflow
that turns a huge request into a 4-byte one ends the chapter.

**[Chapter 8](08-data-structures.md), Data Structures.** The course's linked
list, stack, circular queue, binary search tree and hash table, and how caches
decide between them. Ring buffers with free-running unsigned counters stay
correct across the wrap at 2³². The djb2 hash sends every anagram to the same
one of 16 buckets, because 33 leaves remainder 1 on division by 16. A tree of 1023
keys inserted in sorted order has height 1023; shuffled, 24; balanced, 10.

**[Chapter 9](09-algorithms.md), Algorithms: Searching and Sorting.** Linear
and binary search, bubble, selection, insertion and merge sort, and `qsort`.
Merge sort over all 40,320 orderings of eight values needs at most 17
comparisons, against the bound `⌈log₂ 8!⌉ = 16` no comparison sort can beat.
Insertion sort makes one shift per inversion, 2563 of each for a random array
of 100. A comparator written `return x − y` overflows at `INT_MIN − 1`; the
course's `(x > y) − (x < y)` does not.

**[Chapter 10](10-file-io.md), File I/O.** Streams, buffering, text and binary
modes, and checking `fclose`. Writing a `Student` with `fwrite` dumps 48
bytes: the host's byte order (`id` 1001 appears as `e9 03 00 00`), its padding,
and whatever that padding held. An explicit 44-byte little-endian format
replaces it and reads back identically on any machine.

**[Chapter 11](11-bit-manipulation.md), Bit Manipulation.** Masks, shifts and
the single-bit operations, on unsigned types because shifting signed values or
shifting too far is undefined (C11 §6.5.7). Two's-complement identities give
`x & (x − 1)` and `x & −x`; popcount by Kernighan's loop, by SWAR arithmetic
and by the hardware agree on 65,536 words. Gray codes and the bit-reversal
behind the fast Fourier transform close the chapter; the FFT matches a direct
transform to within `10⁻¹³` and obeys Parseval's theorem.

**[Chapter 12](12-advanced-topics.md), Advanced Topics: Variadics, Macros,
Generic Code and Interfaces.** Variadic functions, whose `float` arguments
arrive as `double`; macros that evaluate arguments repeatedly, so `MAX(i++, j)`
with `i = 5`, `j = 3` yields 6 and leaves `i` at 7; `static` state, `errno`,
and generic code with `void *`. Last come interfaces as structs of function
pointers, as in the Linux kernel. One client drives four integrators through
one interface: explicit Euler multiplies the oscillator's energy by exactly
`1 + h²` per step, about 20,959 over 1000 steps, while velocity Verlet keeps
its error bounded near `h²/4`.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend on
one another equally. The table lists what each chapter uses; parentheses mark
a light dependence, one section or comparison that can be taken on trust.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Fundamentals | (none) | 2, 3, 11, (4), (6), (8), (12) |
| 2 Functions | 1 | 3, 5, (6), (8), (9), (12) |
| 3 Arrays and strings | 1, 2 | 4, 5, 9, (6), (7), (10) |
| 4 Matrices | 3, (1) | (5) |
| 5 Pointers | 2, 3, (4) | 6, 7, 9, 12, (10) |
| 6 Structs, enums, unions | 5, (1), (2), (3) | 7, 8, 10, 11, 12, (9) |
| 7 Dynamic memory | 5, 6, (3) | 8, (9), (10), (12) |
| 8 Data structures | 6, 7, (1), (2) | (9), (12) |
| 9 Algorithms | 3, 5, (2), (6), (7), (8) | (12) |
| 10 File I/O | 6, (3), (5), (7) | (11) |
| 11 Bit manipulation | 1, 6, (10) | (none) |
| 12 Advanced topics | 5, 6, (1), (2), (7), (8), (9) | (none) |

In a looser sense [Chapter 1](01-fundamentals.md) underlies every page: its distinction between
defined, unspecified and undefined behaviour is used throughout. Some reading
paths follow.

- **The core**: [Chapter 1](01-fundamentals.md), [Chapter 2](02-functions.md), [Chapter 3](03-arrays-strings.md) and [Chapter 5](05-pointers.md), the language
  itself.
- **Memory and data structures**: [Chapter 5](05-pointers.md), [Chapter 6](06-structs-enums-unions.md), [Chapter 7](07-dynamic-memory.md) and
  [Chapter 8](08-data-structures.md), before writing any program that manages its own memory.
- **Algorithms**: [Chapter 2](02-functions.md), [Chapter 3](03-arrays-strings.md), [Chapter 5](05-pointers.md) and [Chapter 9](09-algorithms.md), with [Chapter 7](07-dynamic-memory.md)
  for merge sort's buffer.
- **Systems and data formats**: [Chapter 6](06-structs-enums-unions.md), [Chapter 10](10-file-io.md) and [Chapter 11](11-bit-manipulation.md), where
  layout, byte order and bits meet.
- **Scientific computing**: [Chapter 1](01-fundamentals.md) (floating point), [Chapter 4](04-matrices.md)
  (matrices and the cache), [Chapter 11](11-bit-manipulation.md) (the FFT) and [Chapter 12](12-advanced-topics.md)
  (integrators behind an interface).

A semester can take one chapter a week and leave time for a project, such as
a resizable hash table, a CSV parser or a small allocator.

## How to use the code

Three kinds of program accompany the book. All are deterministic: random
numbers come from seeded generators, and no quoted output contains a timing
or an address.

**The course program.** `main.c` holds the twelve chapters of the course in
about 2,400 lines of commented C, each chapter a set of small functions and a
`demo_` driver. From the course directory:

```bash
make run      # build with -std=c11 -Wall -Wextra -pedantic -O2 and run
make debug    # rebuild with -g -O0 for stepping through in gdb
make clean    # remove the binary and the demo's files
```

The run walks through the course chapter by chapter and ends with
`All chapters completed successfully.` It compiles without a single warning.

**The theory examples.** `theory_examples.c` holds deeper experiments: the
conversion rules made visible with `_Generic`, the toy allocator, the cache
measurements, the integrators. It does not copy the course code; it
includes it:

```c
#define main course_main
#include "main.c"
#undef main
```

Renaming `main` lets a second program call the course's `static` functions,
so every check tests the real code. `make theory` builds it with the
sanitizers and runs it; a passing run ends:

```text
73 checks, 0 failed
ALL THEORY CHECKS PASSED
```

**The chapter example programs.** Each chapter has its own program,
`book/examples/chNN.c`, which includes the course code the same way, computes
every worked example, and checks every number the chapter states. Each
example begins with a call such as
`example("6.13", "The course's Student and TaggedValue")`,
which prints the `--- Example` header line; the program then prints the
quoted output and asserts each fact with macros from
`book/examples/book_check.h`:

```c
#define CHECK(cond, ...) book_check_((cond) ? 1 : 0, __FILE__, __LINE__, __VA_ARGS__)
```

`CHECK(cond, message, …)` tests a condition; `CHECK_CLOSE(got, want, tol,
message)` compares two numbers, with a relative tolerance for values above
one. A failure is reported on standard error, leaving the quoted output
intact, and makes the program exit nonzero. To check the book:

```bash
make book-check          # every chapter
make book-check CH=7     # one chapter
```

This builds each program with the sanitizers, runs it, confirms that every
output block in the chapter appears verbatim in its output, and checks the
chapter's structure. A chapter passes only with zero failed checks.

**The sanitizers.** The theory and book programs add
`-fsanitize=address,undefined -fno-sanitize-recover=undefined` to the course
flags, which switch on three run-time checkers built into GCC.

- **AddressSanitizer** (ASan) surrounds objects with poisoned memory and
  tracks every `free`, so an out-of-bounds access, a use after `free` or a
  double `free` stops the program with a report naming the line.
- **UndefinedBehaviorSanitizer** (UBSan) checks for signed overflow,
  out-of-range shifts, null and misaligned pointer accesses, out-of-bounds
  indexes into arrays of known size, and more. With `-fno-sanitize-recover`
  the first report aborts the run.
- **LeakSanitizer**, part of ASan on Linux, fails the run if any allocation
  is still unfreed when the program exits.

The sanitizers are the nearest thing C has to Python's run-time checks, and
the book runs them on every test. One consequence shapes the book: its
programs *never execute* undefined behaviour, because the sanitizers would
abort them. When a chapter shows undefined behaviour, the code is an excerpt
that is not run, set beside the defined alternative that is, and the text
describes in words what a sanitizer reports.

**The principle.** *Every number and every output in this book comes from a
program that asserts it.* If a chapter states that `Student` has 4 padding
bytes, one line of C computes that number and another compares it with an
independent value: a hand calculation, a second method, `sizeof` or
`offsetof`, a limit from the headers. If the code changes and the number moves,
the build fails before the text can go out of date. Timings are the one
exception, since they vary between machines and runs. Where a chapter
discusses one, such as the 76× linked-list slowdown, it says the figure is a
single measurement, explains the mechanism, and invites you to measure it
yourself; the program checks only what does not vary.

## What the checks have already caught

A C program with undefined behaviour can print plausible numbers for years,
then change its output when the compiler is upgraded. The checking above is
not decoration: while the course's companion text was written, it found three
real bugs in `main.c`.

The `printf` of three `next_id()` calls printed `3, 2, 1` because it relied on
an argument order that C leaves unspecified; [Chapter 1](01-fundamentals.md)
explains the rule. `array_reverse(arr, 0)` computed the last index as
`len − 1`, which for the unsigned `size_t` wraps to its largest value, and then
read far outside the array; the demo never reversed an empty array, so only a
test of the edge case exposed it ([Chapter 3](03-arrays-strings.md)). And
`bst_height` computed `1 + MAX(bst_height(left), bst_height(right))`. The
macro pastes its arguments in textually, so the larger recursive call ran
twice at every level. On the demo's balanced 7-node tree this was invisible;
on 1023 sorted keys it meant on the order of 2¹⁰²³ calls, and the first draft
of the test never finished. [Chapter 8](08-data-structures.md) tells the story
and [Chapter 12](12-advanced-topics.md) gives the rule.

Each bug was found by checking a result against something independent. That
is the habit this book teaches: test the edge cases, compare with a second
method, and explain every surprise rather than loosening the test until it
passes.

## Conventions

**The platform.** C leaves many properties to the implementation: the sizes
of `int` and `long`, whether `char` is signed, byte order, struct padding.
Every number in this book was produced on one platform:

- **x86-64 Linux**, little-endian, with plain `char` signed;
- **GCC 13.3**, as `gcc -std=c11 -Wall -Wextra -pedantic -O2`;
- **glibc 2.39**, whose allocator gives the chunk sizes of
  [Chapter 7](07-dynamic-memory.md);
- the **LP64** data model: `int` is 32 bits; `long`, `long long`, pointers
  and `size_t` are 64 bits.

Where a value depends on this choice, the text says so. On 64-bit Windows,
whose LLP64 model has a 32-bit `long`, `-1L < 1u` is false where on LP64 it is
true. On macOS or with Clang, allocator sizes and generated code differ, but
the rules of the language do not.

**The standard.** The book teaches C11, ISO/IEC 9899:2011, and cites it by
section and paragraph: C11 §6.5p2 is section 6.5, paragraph 2. The final
public draft, N1570, is freely available and has the same numbering. Three
kinds of behaviour recur, named with the standard's terms:

- **Implementation-defined** (C11 §3.4.1): the implementation chooses and
  documents its choice. Converting the unsigned value 3000000000 to `int`
  gives −1294967296 under GCC, which documents reduction modulo 2³².
- **Unspecified** (C11 §3.4.4): one of several outcomes, with no obligation
  to say which, such as the order in which function arguments are evaluated.
- **Undefined** (C11 §3.4.3): no requirements at all, as for signed overflow,
  an out-of-bounds access or use after `free`.

Where C23 changes something relevant, such as mandating two's complement or
adding `ckd_add`, the text says so, but the code is C11.

**Code.** Code appears in shaded blocks marked as C. Excerpts are short, real
extracts of `main.c` or of a chapter's program, never pseudocode. The course's
style shows in one of its smallest functions, `safe_divide`, which refuses the
two divisions C leaves undefined:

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

The status is returned and the value delivered through a pointer, because C
has no exceptions; the check comes *before* the operation, because after an
undefined operation there is nothing left to check.

**Output.** Program output has its own blocks, set apart from code. In the
chapters each starts with the header line `--- Example N.j: title` and is a
verbatim copy of a run, with no comments, edits or elisions.

**Mathematics.** Formulas in the text are set in a mathematical face, such as
`O(n log n)`, `2⁶⁴` or `⌈log₂ n!⌉`. Displayed equations stand on their own
line, indented:

    total copies = 4 + 8 + … + cap/2 < cap ≤ 2n.

`log₂` is the base-2 logarithm and `ln` the natural one. `O(f(n))` means
bounded above by a constant times `f(n)` for large `n`, and `Θ(f(n))` bounded
above and below. Sizes are in bytes; 1 KiB is 1024 bytes. Hexadecimal is
written as in C, `0x3f800000`.

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd ed.,
  Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- K. N. King, *C Programming: A Modern Approach*, 2nd ed., W. W. Norton, 2008.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- S. P. Harbison and G. L. Steele, *C: A Reference Manual*, 5th ed., Prentice
  Hall, 2002.
- R. E. Bryant and D. R. O'Hallaron, *Computer Systems: A Programmer's
  Perspective*, 3rd ed., Pearson, 2016.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat, 2007.
