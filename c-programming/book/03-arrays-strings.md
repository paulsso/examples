# Chapter 3 — Arrays and Strings

Almost every program holds more than one value of the same kind: the
samples of a signal, the pixels of an image, the characters of a file
name. C has exactly one built-in way to hold such a collection, the
*array*, and it builds its text handling on top of it: a C *string* is
nothing more than an array of `char` that follows a convention about
where it ends. There is no list type with a length attached, no string
object, no bounds checking. What C gives instead is a guarantee about
layout (the elements sit side by side in memory, with no gaps and no
header) and a set of rules about how array names turn into pointers.
Those two things make C arrays as fast as the hardware allows, and they
are also behind a large share of the security bugs ever reported in C
programs.

This chapter teaches both halves. The first two sub chapters are about
arrays: how they are laid out, how the course's functions `array_sum`,
`array_max`, `array_average` and `array_reverse` walk over them, and the
rule that defines most of C's behaviour here, *array decay* (C11
§6.3.2.1p3). Decay explains why a function that receives an array cannot
ask how long it is, why `arr[i]` and `i[arr]` mean the same thing, and
why `arr` and `&arr` print the same address but behave differently. The
last two sub chapters are about strings: the null-terminated convention,
the course's re-implementations `my_strlen`, `my_strcpy`, `my_strcmp` and
`my_strcat`, the hidden quadratic costs that the convention invites, and
the character-level algorithms `is_palindrome`, `count_vowels` and
`count_words`, together with the `unsigned char` rule that every call into
`<ctype.h>` must respect.

After this chapter you can write array and string functions with the
right signatures (`const`, an explicit `size_t` length, a destination
size), predict what `sizeof` returns on any array expression, recognize
the off-by-one and unsigned-wrap bugs before a sanitizer does, choose
between `strcpy`, `strncpy`, `snprintf` and a length-prefixed string, and
explain why a loop that looks linear can scan four million bytes to
process two thousand. The chapter builds on the integer types, `size_t`
and the unsigned arithmetic of [Chapter 1](01-fundamentals.md#121-the-integer-types), and on the pass-by-value
function calls of [Chapter 2](02-functions.md). Arrays of arrays return in [Chapter 4](04-matrices.md)
(matrices), the pointer arithmetic behind decay is the subject of
[Chapter 5](05-pointers.md#521-arithmetic-scales-by-the-pointed-to-type), and the growable arrays and heap strings that remove the
fixed sizes used here come in [Chapter 7](07-dynamic-memory.md#741-the-intvector).

Every example is printed and checked by `book/examples/ch03.c`, which
runs the course's own code under AddressSanitizer and UBSan, on x86-64
Linux with GCC and glibc (LP64: 32-bit `int`, 64-bit `long` and
pointers).

## 3.1 Arrays as Contiguous Objects

An array is the simplest data structure there is: a row of identical
boxes with consecutive numbers. This sub chapter defines what C promises
about that row, then works through the course's aggregation and
reversal functions, the patterns later array algorithms reuse.

### 3.1.1 Declaring, Initializing and Indexing

The declaration `int a[5];` creates one object, an array of five `int`,
named `a`: here is its layout, its initialization and its legal
indices.

#### Contiguous Storage

C11 §6.2.5p20 defines an *array type* as a "contiguously allocated
nonempty set of objects with a particular member object type". Three
consequences follow directly from that sentence:

- The elements are adjacent. Element `i + 1` starts exactly
  `sizeof(int)` bytes after element `i`; there is no padding between
  elements and no hidden header in front of the first.
- The size of the whole array is the element size times the count:
  `sizeof a == 5 * sizeof a[0]`. Nothing else is stored, in particular not
  the length.
- The length is part of the *type*. `int[5]` and `int[6]` are different
  types, and the compiler knows the length only where it can see the
  declaration.

An everyday picture is a row of numbered post-office boxes. Box 0 is at
the left end, every box has the same width, and to find box `i` the clerk
walks `i` box-widths from the left. There is no sign at either end saying
how many boxes the row has; whoever installed the row has to remember.
That is the whole difference between a C array and a Python `list`. A
Python list is an object that carries its length and a pointer to its
elements, checks every index, and can grow. A C array is the raw row of
boxes, and the program must carry the length separately.

This is why arrays are fast. To read `a[i]` the machine computes
`base + i × 4`, folded into one x86-64 load instruction, whatever `i`
is. Walking in order touches consecutive bytes, the best pattern for the
caches: a 64-byte cache line holds sixteen `int`s, so one miss brings in
fifteen more elements for free. [Chapter 8](08-data-structures.md#832-measuring-array-against-list) measures what a linked list
loses by giving this up.

**Example 3.1** (Layout of an int array). The program declares
`int a[5] = { 10, 20, 30, 40, 50 };` and prints `sizeof a`, `sizeof a[0]`,
the count from the course's `ARRAY_LEN` macro, and the byte distance of
each `&a[i]` from `&a[0]` (both converted to `char *` and subtracted;
raw addresses change from run to run and are never printed).

```text
--- Example 3.1: Layout of an int array
sizeof a = 20, sizeof a[0] = 4, elements = 5
byte offset of a[i] from a[0]: 0 4 8 12 16
```

The offsets grow in steps of exactly `sizeof(int)` = 4, and the total is
5 × 4 = 20 bytes. The course macro

```c
#define ARRAY_LEN(a) (sizeof(a) / sizeof((a)[0]))
```

recovers the count 5 from these two sizes. It works only because `a` is
still an array here, in the scope of its declaration; [§3.2.2](#322-array-parameters) shows
the same formula silently failing on a pointer.

#### Initializers

An array may be given an *initializer*, a brace-enclosed list of values
(C11 §6.7.9). The rules a student needs are four:

1. Values fill the elements in order from index 0.
2. If the list is shorter than the array, the remaining elements are
   initialized "the same as objects that have static storage duration"
   (C11 §6.7.9p21), which for arithmetic types means zero. So `int z[4] = {0};`
   zeroes all four elements: the explicit 0 sets `z[0]`, and the rule sets
   the rest.
3. A *designator* `[k] =` (C99) jumps to index `k`, and following values
   continue from `k + 1` (§6.7.9p17).
4. If the size is omitted, `int g[] = {...}`, the array gets exactly as
   many elements as the largest index initialized, plus one.

A character array may also be initialized from a string literal:
`char w[] = "hi";` copies the two characters and the terminating null
byte, so `w` has three elements (C11 §6.7.9p14). String literals are the
subject of [§3.3.1](#331-the-null-terminated-convention).

An array *without* an initializer at file scope, or with `static`, is
zeroed before the program starts (C11 §6.7.9p10). Inside a function it is
uninitialized: its elements are indeterminate, and reading them before
writing gives garbage. `{0}` removes the question.

**Example 3.2** (Partial and designated initializers). Five declarations,
each showing one rule:

```c
int p[6] = { 1, 2 };              /* rule 2: the rest are zero        */
int d[6] = { [4] = 7, [1] = 3 };  /* rule 3: designators, any order   */
int z[4] = { 0 };                 /* rule 2 again: all zero           */
int g[] = { [9] = 1 };            /* rule 4: size from largest index  */
char w[] = "hi";                  /* 'h', 'i', '\0'                   */
```

```text
--- Example 3.2: Partial and designated initializers
p = [1, 2, 0, 0, 0, 0]
d = [0, 3, 0, 0, 7, 0]
z = [0, 0, 0, 0]
ARRAY_LEN(g) = 10, sizeof w = 3
```

In `d`, order does not matter and every element not named is zero;
`g` has ten elements because `[9]` names index 9. Designated
initializers are the readable way to build lookup tables indexed by an
enumeration ([Chapter 6](06-structs-enums-unions.md#631-named-integer-constants)).

#### Staying in Bounds

The valid indices of `int a[5]` are 0 through 4. C does not check them.
Reading or writing `a[5]` or `a[-1]` is *undefined behaviour* (UB): the
standard places no requirement at all on what the program does
afterwards (C11 §3.4.3; see [§1.1.3](01-fundamentals.md#113-four-kinds-of-behaviour)). The precise rule is in the definition of pointer
arithmetic, §6.5.6p8. For a pointer into an array of `n` elements,
adding an integer may produce a pointer to any element *or one past the
last element*; any other result is undefined, and dereferencing the
one-past-the-end pointer is undefined too.

Why does the standard allow the one-past-the-end pointer at all? Because
the most natural loop needs it. A loop that walks a pointer from the
first element "while it is not at the end" must be able to form the end
pointer and compare against it, even though it never reads through it.
The address `a + 5` is like the kerb just beyond the last house: you may
point to it and say "stop here", but nobody lives there.

Without sanitizers, an out-of-bounds write to `a[5]` on the stack lands
on whatever the compiler placed next (another variable, a saved
register, the return address), and the program fails later and
elsewhere. An optimizer may even reason from the UB: if a loop reads
`a[i]` for `i` up to 5, it may assume `i` never reaches 5 and delete a
check the programmer relied on. Under AddressSanitizer (`-fsanitize=address`, used for every
program of this book) the access is caught at once: ASan surrounds every
stack array with poisoned *redzones* and reports a "stack-buffer-overflow"
with the line of the bad access and the variable it hit, then aborts.

The defensive alternative checks the index and reports failure
through the return value, C's version of Python's `IndexError`:

```c
static bool get_checked(const int *arr, size_t len, size_t i, int *out)
{
    if (i >= len) return false;
    *out = arr[i];
    return true;
}
```

Because `i` is a `size_t`, which is unsigned, a single comparison
rejects both "too large" and what would have been a negative index: a
negative value converted to `size_t` becomes a huge positive one
(the modular rule of [§1.3.3](01-fundamentals.md#133-overflow)).

**Example 3.3** (A checked accessor and the one-past-the-end pointer).
The program asks `get_checked` for indices 3, 4 and 5 of the array from
Example 3.1, then sums the array with a pointer loop whose end condition
is `q != a + 5`:

```c
long total = 0;
for (const int *q = a; q != a + ARRAY_LEN(a); q++) total += *q;
```

```text
--- Example 3.3: A checked accessor and the one-past-the-end pointer
get_checked(a, 5, 3) -> true, value 40
get_checked(a, 5, 4) -> true, value 50
get_checked(a, 5, 5) -> false
sum by pointer loop up to a + 5 = 150
```

#### Exercises

**Exercise 3.1.** On the book's platform, what is `sizeof v` for
`double v[7]`, and how many bytes from `&v[0]` is `&v[5]`?

<details><summary>Answer</summary>

`sizeof(double)` is 8, so `sizeof v` = 7 × 8 = 56 and `&v[5]` is
5 × 8 = 40 bytes from `&v[0]`. Both are checked in `ch03.c`.

</details>

**Exercise 3.2.** Predict the contents of
`int a[5] = { [1] = 4, 9, [0] = 2 };`.

<details><summary>Answer</summary>

`[1] = 4` sets `a[1]`; the undesignated `9` continues at the next
index, `a[2]`; `[0] = 2` sets `a[0]`; the rest are zero. The result is
`{2, 4, 9, 0, 0}`.

</details>

**Exercise 3.3.** Find the bug, say what the standard says about it, and
say what AddressSanitizer reports:

```c
int a[5];
for (int i = 0; i <= 5; i++) a[i] = 0;
```

<details><summary>Answer</summary>

The condition `i <= 5` runs the body for `i = 5`, which writes one
element past the end. Forming `a + 5` is allowed, but storing through it
is undefined behaviour (C11 §6.5.6p8). ASan reports a stack-buffer-overflow
write of 4 bytes just past the 20-byte object `a`, and aborts. The fix is
`i < 5`, or better `i < ARRAY_LEN(a)`, so the bound is written once.

</details>

### 3.1.2 Aggregating an Array

The course's first array functions compute a sum, a maximum, a minimum
and an average. They are small, but each one teaches a decision every C
programmer makes daily: how the length is passed, what the empty array
means, how wide the accumulator must be, and where the conversion to
floating point happens.

#### Sum, Maximum and Minimum

All four functions share one signature pattern:

```c
static long array_sum(const int *arr, size_t len)
{
    long total = 0;
    for (size_t i = 0; i < len; i++) {
        total += arr[i];
    }
    return total;
}
```

The parameter list is the C idiom for "an array of `int` that this
function only reads". `const int *arr` points to the first element, and
`const` promises, enforceably, that the elements are not modified.
`size_t len`, the unsigned type `sizeof` produces, is the
element count, passed separately because the array's own length cannot
travel through the call ([§3.2](#32-array-decay)).

The maximum keeps a "best so far" value:

```c
static int array_max(const int *arr, size_t len)
{
    int best = arr[0];
    for (size_t i = 1; i < len; i++) {
        if (arr[i] > best) best = arr[i];
    }
    return best;
}
```

Starting from `arr[0]` rather than a sentinel such as 0 (wrong for
all-negative arrays) is correct for every non-empty input, at the cost
of a precondition, `len >= 1`: with `len == 0`, reading `arr[0]` is
undefined behaviour. The maximum of an empty set is undefined in
mathematics too. `array_min` is the mirror
image.

The loop is a talent-show judge who sees contestants one at a time and
keeps only the best so far on a card: one pass, O(n) time, O(1)
memory.

**Example 3.4** (The course's demo_arrays). The course's `demo_arrays`
runs all four functions, then `array_reverse` ([§3.1.3](#313-reversal-and-the-two-pointer-technique)), on
`{ 8, 3, 5, 1, 9, 2 }`. The book's program calls it unchanged:

```text
--- Example 3.4: The course's demo_arrays
array          : [8, 3, 5, 1, 9, 2]
sum = 28, max = 9, min = 1, average = 4.67
reversed       : [2, 9, 1, 5, 3, 8]
```

The average 28/6 = 4.666… prints as 4.67 under `%.2f`.

#### Integer and Floating Division

The average is one line:

```c
static double array_average(const int *arr, size_t len)
{
    return (double)array_sum(arr, len) / (double)len;
}
```

The casts are the point. In C the type of a division is decided by the
types of its operands, not by where the result is stored. `28 / 6` with
two integer operands is an integer division, which truncates toward
zero and gives 4 (C11 §6.5.5p6, since C99). Storing that 4 into a `double`
afterwards cannot bring back the lost fraction. Converting an operand to
`double` *before* dividing makes the usual arithmetic conversions
([§1.3.2](01-fundamentals.md#132-promotions-and-the-usual-arithmetic-conversions)) convert the other operand too, and the division is done in
floating point.

Python 3 has two operators, `/` and `//`; in C one operator does both,
and the operand types choose. Python's `//` also rounds toward negative
infinity where C truncates toward zero: Python gives `-7 // 2 == -4`,
C gives `-7 / 2 == -3`. C keeps the identity `(a/b)*b + a%b == a`
(C11 §6.5.5p6), so the remainder takes the sign of the dividend: `-7 % 2` is
−1.

**Example 3.5** (Where the cast goes). The sum 28 and length 6 from
Example 3.4 are divided twice, once with the cast on an operand and once
with the cast around the finished integer division:

```c
double right = (double)s / (double)n;
double wrong = (double)(s / (long)n);
```

```text
--- Example 3.5: Where the cast goes
(double)sum / len   = 4.666667
(double)(sum / len) = 4.000000
-7 / 2 = -3, -7 % 2 = -1
```

Both lines compile without a warning. The misplaced cast is a classic
bug because the program "works" whenever the true average is an
integer.

#### Choosing the Accumulator Type

The course's documentation says that `array_sum` returns `long` to
prevent overflow. That is true on the book's platform and worth making precise.
Adding `int` values can exceed `INT_MAX` (2 147 483 647), and signed
overflow is undefined behaviour (C11 §6.5p5), not wrap-around. Accumulating
into a wider type moves the limit. On LP64 systems (Linux, macOS) `long`
is 64 bits, and the sum of `n` values of `int` cannot overflow until
`n` exceeds about 4.3 × 10⁹, more elements than most arrays have. On
64-bit Windows, which uses the LLP64 model, `long` is only 32 bits, the
same as `int`, and the `long` return protects nothing. Portable code that
needs 64 bits says so: `long long` (at least 64 bits by §5.2.4.2.1) or
`int64_t` from `<stdint.h>`.

Widening must happen before the addition. In `total += arr[i]` each
`arr[i]` is converted to `long` first. In `long total = a + b;` with two
`int` operands, the addition happens in `int`, may overflow, and only
the result is widened.

**Example 3.6** (A wide accumulator). Four elements, each `INT_MAX`:

```text
--- Example 3.6: A wide accumulator
INT_MAX = 2147483647, LONG_MAX = 9223372036854775807
array_sum of four INT_MAX = 8589934588 (33 value bits + sign = 34 bits)
```

The sum 4 × 2 147 483 647 = 8 589 934 588 lies between 2³² and 2³³, so it
needs 33 value bits plus a sign bit. It does not fit in a 32-bit `int`;
in a 64-bit `long` it has thirty bits to spare. Summing the same array
into an `int` would be undefined behaviour, which the book's program does
not execute; under UBSan it would stop with a "signed integer overflow"
report naming the line.

#### Exercises

**Exercise 3.4.** Write `size_t array_argmax(const int *arr, size_t len)`,
which returns the index of the first maximum. What does it return for
`{ 8, 3, 5, 1, 9, 2 }`?

<details><summary>Answer</summary>

```c
size_t best = 0;
for (size_t i = 1; i < len; i++)
    if (arr[i] > arr[best]) best = i;
return best;
```

The strict `>` keeps the first of several equal maxima. For the course's
array it returns 4 (the 9). Like `array_max`, it requires `len >= 1`.

</details>

**Exercise 3.5.** Predict the values of `(double)(7 / 2)`, `7 / 2.0`,
`-7 / 2` and `-7 % 2`.

<details><summary>Answer</summary>

3.0 (the integer division happens first), 3.5 (the `int` 7 is converted
to `double`), −3 (truncation toward zero), and −1 (the remainder has the
sign of the dividend, so that `(-7/2)*2 + (-7%2) == -7`).

</details>

**Exercise 3.6.** `array_max(arr, 0)` is undefined behaviour. Design a
signature that makes the empty case impossible to ignore, without
choosing an arbitrary return value.

<details><summary>Answer</summary>

Return success separately from the value:
`bool array_max_checked(const int *arr, size_t len, int *out)`, which
returns `false` for `len == 0` and otherwise stores the maximum in
`*out`, exactly like `get_checked` in Example 3.3. Returning `INT_MIN`
for the empty array would be indistinguishable from an array that
contains `INT_MIN`.

</details>

### 3.1.3 Reversal and the Two-Pointer Technique

Reversing an array in place is the first algorithm in the course that
moves data rather than just reading it. Its technique, two indices that
start at the ends and walk toward each other, returns throughout the
chapter (string reversal, palindromes) and in many classic array
algorithms, such as the partition step of quicksort.

#### Two Indices Meeting in the Middle

```c
static void array_reverse(int *arr, size_t len)
{
    if (len < 2) return;            /* len - 1 would wrap to SIZE_MAX at 0 */
    for (size_t i = 0, j = len - 1; i < j; i++, j--) {
        int tmp = arr[i];
        arr[i] = arr[j];
        arr[j] = tmp;
    }
}
```

The picture is two people tidying a bookshelf from opposite ends. Each
takes the book at their end, they swap them, and both step one place
inward. They stop when they meet. With an odd number of books, the
middle book is swapped with itself, which is pointless, so they stop
when `i < j` fails; with an even number they stop when they pass each
other. Either way every pair is swapped exactly once, so the number of
swaps is `⌊n/2⌋`, the running time is O(n), and the extra memory is the
single `tmp` variable, O(1).

Python's `arr[::-1]` builds a reversed copy, with O(n) extra memory;
in C, where every array's storage must be found somewhere, in place is
natural. The swap through `tmp` returns as `swap` in [§5.1.2](05-pointers.md#512-pass-by-value-and-the-swap-function).

**Example 3.7** (Tracing the two-pointer reversal). The program runs a
copy of `array_reverse`'s loop with a `printf` added inside, on the six
elements of Example 3.4, and checks that the result equals what the
course's own `array_reverse` produces. It then counts the swaps for a
seven-element array.

```text
--- Example 3.7: Tracing the two-pointer reversal
  swap a[0]=8 <-> a[5]=2
  swap a[1]=3 <-> a[4]=9
  swap a[2]=5 <-> a[3]=1
result: [2, 9, 1, 5, 3, 8]
n = 6: 3 swaps; n = 7: 3 swaps, middle element a[3] = 4 untouched
```

Six elements give three swaps, and so do seven: `⌊7/2⌋ = 3`, and the
middle element of `{1, …, 7}`, the 4 at index 3, is never moved.

#### The Unsigned Wrap at Zero

The first line of `array_reverse`, `if (len < 2) return;`, was added to
the course while its theory notes were written, and the bug it fixes is
instructive. Without it, a call with `len == 0` initializes
`j = len - 1`. Because `len` is a `size_t`, the subtraction is done in
unsigned arithmetic, which is defined to wrap modulo 2⁶⁴ (C11 §6.2.5p9): the
result is not −1 but `SIZE_MAX` = 18 446 744 073 709 551 615. The loop
condition `0 < SIZE_MAX` is true, and the first iteration reads
`arr[SIZE_MAX]`, billions of gigabytes past the start of the array.

Unsigned wrap-around is defined, so UBSan does not flag the
subtraction; ASan catches the out-of-bounds access one step later. It
is an odometer rolling back from 000000 to 999999: well defined, and
wrong for the question being asked.

The course's fix is an early return for lengths too small to need
work. Another is half-open bounds, where `j` means "one past the right
element" and is never decremented below zero; `string_reverse`
([§3.4.2](#342-two-pointer-string-algorithms)) tests `len > 0` in the loop condition instead.

**Example 3.8** (The unsigned wrap at zero). The program computes
`len - 1` for `len == 0` and compares it with `SIZE_MAX` from
`<stdint.h>`, then calls `array_reverse` on the two edge cases, a null
pointer with length 0 and a one-element array:

```text
--- Example 3.8: The unsigned wrap at zero
len = 0: len - 1 = 18446744073709551615
SIZE_MAX       = 18446744073709551615
array_reverse(NULL, 0) and array_reverse({42}, 1): no-ops, one[0] = 42
```

Passing `NULL` with length 0 is safe only because the function returns
before touching the pointer. Do not assume it elsewhere: even `memcpy`
with a null pointer and size 0 is undefined behaviour in C11
(C11 §7.24.1p2).

#### Exercises

**Exercise 3.7.** Rotate an array left by `k` places, in place, using
only `array_reverse`. Apply your method to `{1, 2, 3, 4, 5, 6, 7}` with
`k = 2`.

<details><summary>Answer</summary>

Reverse the first `k` elements, reverse the remaining `n − k`, then
reverse the whole array:

```c
array_reverse(r, k);
array_reverse(r + k, n - k);
array_reverse(r, n);
```

`{2,1, 7,6,5,4,3}` reversed whole is `{3, 4, 5, 6, 7, 1, 2}`. Each
element moves twice, so the cost is O(n) time and O(1) extra memory.

</details>

**Exercise 3.8.** How many swaps does `array_reverse` perform for
`len = 1000` and for `len = 1001`?

<details><summary>Answer</summary>

`⌊n/2⌋`: 500 in both cases. For 1001 the middle element, index 500, is
left in place.

</details>

**Exercise 3.9.** This loop is meant to print an array backwards. What
does it do, what does GCC say about it with `-Wextra`, and how is it
fixed?

```c
for (size_t i = len - 1; i >= 0; i--) printf("%d\n", arr[i]);
```

<details><summary>Answer</summary>

An unsigned `i` is always `>= 0`, so the loop never ends: after
`i = 0`, `i--` wraps to `SIZE_MAX` and the next access is far out of
bounds. With `len == 0` it fails at once. GCC's `-Wtype-limits`
(enabled by `-Wextra`) warns that the comparison of an unsigned
expression `>= 0` is always true. The idiomatic fix tests before
decrementing: `for (size_t i = len; i-- > 0; )`, which visits
`len − 1` down to 0 and is correct for `len == 0`.

</details>

## 3.2 Array Decay

One rule, *decay*, explains why a function cannot ask how long its
array argument is, why arrays cannot be assigned, why `a[i]` is pointer
arithmetic, and why `arr` and `&arr` differ.

### 3.2.1 The Decay Rule

C11 §6.3.2.1p3 reads, in substance: except when it is the operand of
`sizeof` or unary `&`, or is a string literal used to initialize an
array, an expression of type "array of T" is converted to an expression
of type "pointer to T" that points to the initial element of the array.

#### When an Array Becomes a Pointer

The conversion is automatic and silent, and happens almost everywhere
an array's name appears. The exceptions are the places where the whole
array is needed:

| Context | Decays? | Result |
|---|---|---|
| `sizeof arr` | no | size of the whole array |
| `&arr` | no | pointer to the whole array, type `int (*)[10]` |
| `char s[] = "abc";` (initializer) | no | the literal's bytes are copied into `s` |
| `arr + 1`, `*arr`, `arr[i]`, `f(arr)`, `p = arr` | yes | `int *` to element 0 |

(C11's text lists `_Alignof` as a third operator that prevents decay.
`_Alignof` accepts only a parenthesized type name, never an expression,
so that exception can never apply; C17 removed it from the sentence.)

Picture a terrace of houses. The terrace is the array, with a length
and a stretch of street. To say where it is, you give the address of the
first house, and an address has no length. Decay is C writing down "the
address of the first house" whenever it needs a value, because a whole
array is not a value that can be copied around.

That last point is why array assignment is forbidden. An array is an
lvalue (it designates an object) but not a *modifiable* lvalue
(C11 §6.3.2.1p1), so `a = b;` for two arrays is a compile-time error.
Structures do not decay, so a structure that contains an array can be
assigned, and the array is copied as part of it (Exercise 3.12).

**Example 3.9** (Types before and after decay). C11's `_Generic`
selection (C11 §6.5.1.1) chooses one of several expressions according to the
type of its controlling expression. The program uses it as a "type
printer":

```c
#define ARR_TYPE(x) _Generic((x), int *: "int *", int (*)[10]: "int (*)[10]", \
                             int (*)[3]: "int (*)[3]", char *: "char *", default: "other")
```

The controlling expression undergoes the usual conversions, decay
included (C17 made this explicit; GCC and Clang do it in C11 mode too).
For `int arr[10]`:

```text
--- Example 3.9: Types before and after decay
arr      : int *
&arr     : int (*)[10]
arr + 0  : int *
sizeof arr = 40, sizeof (arr + 0) = 8, sizeof &arr = 8, sizeof *&arr = 40
```

`sizeof arr` sees the whole 40 bytes. Adding 0 forces decay, giving a
pointer of 8 bytes. `&arr` is also 8 bytes, but points to the whole
array, so `sizeof *&arr` is 40 again.

#### Subscripting Is Pointer Arithmetic

C does not define indexing as a separate operation on arrays. C11 §6.5.2.1p2
defines `E1[E2]` to be identical to `(*((E1)+(E2)))`. So `arr[i]`
means: decay `arr` to a pointer to element 0, add `i` (which, by the
rules of pointer arithmetic, moves `i` *elements*, not `i` bytes), and
dereference. Since addition commutes, `i[arr]` is `*(i + arr)`, the same
expression. It compiles and works, and nobody writes it in real code;
it is the best demonstration that the brackets are only notation.

Because indexing is defined on pointers, `arr[i]` works on any pointer
into an array, which is why `array_sum` can index its pointer parameter.
A string literal, being an array, can be indexed directly:
`"0123456789abcdef"[d]` turns a digit from 0 to 15 into its hexadecimal
character.

**Example 3.10** (Subscripting is pointer arithmetic). With
`int b[5] = { 10, 20, 30, 40, 50 };` and
`const char *hex = "0123456789abcdef";`:

```text
--- Example 3.10: Subscripting is pointer arithmetic
b[3] = 40, *(b + 3) = 40, 3[b] = 40
"0123456789abcdef"[11] = 'b', 11[hex] = 'b'
```

All three spellings read the same element, the fourth, 40. Index 11 of
the digit string is `'b'`, the hexadecimal digit for eleven.

#### Exercises

**Exercise 3.10.** For `int arr[4]; char s[] = "xyz";`, which of these
expressions involve decay: `sizeof arr`, `arr + 1`, `&arr`, `*arr`,
`"xyz"` in the initializer of `s`, and `f(arr)`?

<details><summary>Answer</summary>

`arr + 1`, `*arr` and `f(arr)` decay. `sizeof arr` and `&arr` are the
two operator exceptions, and the literal initializing `s` is the
string-literal exception: its four bytes are copied into `s`.

</details>

**Exercise 3.11.** Predict `"hello"[4]`, `*("hello" + 1)` and
`2["abc"]`.

<details><summary>Answer</summary>

`'o'`, `'e'` and `'c'`. Each literal is an array of `char` that decays
to a pointer to its first character, and `2["abc"]` is
`*(2 + "abc")`.

</details>

**Exercise 3.12.** Why is `a = b;` an error for two `int[3]` arrays,
while `w2 = w1;` compiles for `struct Wrap { int a[3]; } w1, w2;`? With
`w1.a` holding `{1, 2, 3}`, what happens to `w2.a` if `w1.a[0]` is
changed after the assignment?

<details><summary>Answer</summary>

An array is not a modifiable lvalue (C11 §6.3.2.1p1), so it cannot appear on
the left of `=`. A structure is a modifiable lvalue and assignment copies
all its members, the array included. The copy is independent:
changing `w1.a[0]` afterwards leaves `w2.a` as `{1, 2, 3}`.

</details>

### 3.2.2 Array Parameters

The consequence of decay that matters most in daily programming is what
happens at a function call.

#### The Adjusted Parameter Type

A function argument is an expression, so an array passed to a function
decays to a pointer to its first element, and the function receives
only that pointer, by value ([Chapter 2](02-functions.md)'s calling convention: every
argument is copied). To keep declarations consistent with this, C also
rewrites parameter declarations: a parameter declared as "array of T" is
*adjusted* to "pointer to T" (C11 §6.7.6.3p7). These three declarations
declare the same function:

```c
long f(int arr[10]);
long f(int arr[]);
long f(int *arr);
```

The 10 is ignored. Inside the function `arr` is an ordinary pointer
variable, and `sizeof arr` is 8 whatever the caller passed; GCC warns
about that use by default (`-Wsizeof-array-argument`).

Passing an array is like posting someone the address of the first
post-office box. They can find every box from there, but the slip does
not say how many there are, and writing "10 boxes" in the margin (the
`[10]`) has no legal force. A Python function receives a reference to
the list object, and `len(xs)` works inside it; a C function receives
an address, and the length has nowhere to come from.

**Example 3.11** (The parameter is a pointer). The program passes
`int arr[10]` to

```c
static bool param_is_pointer(int arr[10])
{
    return _Generic(arr, int *: true, default: false);
}
```

which asks `_Generic` for the parameter's type instead of using `sizeof`
(and triggering the warning):

```text
--- Example 3.11: The parameter is a pointer
caller: sizeof arr = 40; inside f(int arr[10]): int *, sizeof is 8
```

The same object is 40 bytes in the caller and a pointer of 8 bytes in
the callee.

#### Carrying the Length

There are three ways to give a function the length it cannot recover.

1. **Pass it explicitly**, as a `size_t len` computed with `ARRAY_LEN`
   where the array is declared. This is the course's choice and the
   universal C convention (`memcpy`, `qsort`, `fwrite`).
2. **Use a sentinel**, a value that cannot otherwise occur: `'\0'` for
   strings ([§3.3](#33-strings-as-a-protocol)), a null pointer at the end of `argv`. Finding
   the length then costs a scan.
3. **Put the length in the type**: `int (*a)[6]` keeps the 6, so
   `sizeof *a` is 24 inside the function, but only for that one length.

The trap is `ARRAY_LEN` on a pointer: `sizeof(p) / sizeof(p[0])`
compiles for an `int *` and returns 8 / 4 = 2 on LP64, whatever the
array had. GCC's `-Wsizeof-pointer-div` (in `-Wall`) catches the
pattern; standard C has no way to make the macro reject a pointer.

C99 added a declaration that documents a minimum length:
`void g(int a[static 10])` promises that every call passes a pointer to
the first of at least 10 elements. The type is still `int *`, but the
compiler may use the promise for optimization and to warn at call sites.
GCC 13 at `-O2` goes further than the standard requires: it warns with
`-Wstringop-overflow` when an `int[5]` is passed to a parameter declared
`int arr[10]` even *without* `static`, reporting that the call accesses
40 bytes in a region of size 20.

**Example 3.12** (Carrying the length). The program evaluates the macro
on the true array, the same formula on pointer sizes, and a function
that takes a pointer to a whole `int[6]`:

```c
static long sum6(int (*a)[6])
{
    long s = 0;
    for (size_t i = 0; i < sizeof *a / sizeof (*a)[0]; i++) s += (*a)[i];
    return s;
}
```

```text
--- Example 3.12: Carrying the length
ARRAY_LEN(numbers) = 6
the same formula on an int *: sizeof(int *) / sizeof(int) = 2
sum6(&numbers) = 28, sizeof *(&numbers) = 24
```

The 2 is what `ARRAY_LEN` on a parameter would give (the program
divides a variable holding `sizeof(int *)`, since GCC warns even on the
literal formula). Inside `sum6`, `*a` is the whole array again.

Why not the read-only `const int (*a)[6]`? In C11, `int (*)[6]` does
not convert implicitly to it, because `const` qualifies the elements
rather than the array, and `gcc -pedantic` warns on the call. C23 fixed
the rule; until then pointers to whole arrays and `const` mix badly
([§4.2.3](04-matrices.md#423-the-const-quirk)).

#### Exercises

**Exercise 3.13.** What type does the parameter `int a[][4]` have after
adjustment? Why may the first dimension be omitted but not the second?

<details><summary>Answer</summary>

`int (*a)[4]`, a pointer to an array of four `int`. Adjustment replaces
only the outermost "array of" by "pointer to". The second dimension is
part of the element type, `int[4]`, and the compiler needs the element
size (16 bytes) to compute `a + i` and therefore `a[i][j]`. [Chapter 4](04-matrices.md#421-fixed-size-parameters-the-courses-functions)
builds its matrix functions on exactly this.

</details>

**Exercise 3.14.** A student writes
`size_t count(int a[]) { return sizeof a / sizeof a[0]; }`. What does it
return on the book's platform, and what does GCC say?

<details><summary>Answer</summary>

It returns `sizeof(int *) / sizeof(int)` = 2 for every argument. GCC
warns twice: `-Wsizeof-array-argument` (on by default) because `sizeof`
is applied to an array parameter, and `-Wsizeof-pointer-div` because the
division does not compute an element count.

</details>

**Exercise 3.15.** For `const char *names[] = { "ann", "bob", "cy" };`,
what are `ARRAY_LEN(names)` and `ARRAY_LEN(names[0])`?

<details><summary>Answer</summary>

`names` is an array of three pointers, so `ARRAY_LEN(names)` is
24 / 8 = 3. `names[0]` is a `const char *`, not an array, so
`ARRAY_LEN(names[0])` is `sizeof(const char *) / sizeof(char)` = 8, not
the length of `"ann"`. The macro has no way to notice.

</details>

### 3.2.3 Pointers to Whole Arrays

Decay produces a pointer to the first *element*. The unary `&` operator,
one of the exceptions, produces a pointer to the whole *array*. The two
start at the same byte and then go their separate ways.

#### arr Versus &arr

For `int arr[10]`, the expressions `arr` (after decay) and `&arr` hold
the same address, because the array begins where its first element
begins. Their types differ: `int *` against `int (*)[10]`. Pointer
arithmetic scales by the size of the pointed-to type (C11 §6.5.6p8), so
`arr + 1` is `sizeof(int)` = 4 bytes further on, and `&arr + 1` is
`sizeof(int[10])` = 40 bytes further on, one past the end of the whole
array.

On a map, "the first house of Elm Terrace" and "Elm Terrace" are the
same spot, but "the next house" is a few metres on and "the next
terrace" a block away.

The declaration needs parentheses, `int (*whole)[10] = &arr;`; without
them, `int *whole[10]` is an array of ten pointers. Read declarations
from the name outward, right when you can, left when you must: `whole`
is a pointer, to an array of 10, of `int`.

**Example 3.13** (arr + 1 against &arr + 1). With
`int (*whole)[10] = &arr;`, the program measures both steps in bytes
and compares the addresses after converting both to `void *`:

```text
--- Example 3.13: arr + 1 against &arr + 1
arr + 1 is 4 bytes on; &arr + 1 is 40 bytes on
(void *)arr == (void *)&arr: true
```

The `void *` conversions are needed: comparing `int *` with
`int (*)[10]` directly violates a constraint (C11 §6.5.9p2), and GCC reports
a comparison of distinct pointer types.

#### Arrays of Arrays

C has no separate two-dimensional array type. `int m[3][3]` is an array
of 3 elements, each of which is an array of 3 `int`. All nine `int`s are
contiguous, row after row (*row-major* order), and the whole object is
36 bytes. Decay applies once, to the outer array: `m` in an expression
becomes a pointer to its first element, and that element is a row, so
the type is `int (*)[3]`. `m[1]` is the second row, itself an array of
three `int`, which decays in turn when used: `m[1] + 1` is an `int *` to
`m[1][1]`.

By C11 §6.5.2.1, `m[1][2]` is `*(*(m + 1) + 2)`: `m + 1` moves one row,
12 bytes; `*` gives the row, which decays to `int *`; `+ 2` moves 8
bytes; the element at offset 20 is the sixth `int`, 6.

**Example 3.14** (An array of arrays decays once). For
`int m[3][3] = { {1,2,3}, {4,5,6}, {7,8,9} };`:

```text
--- Example 3.14: An array of arrays decays once
m decays to: int (*)[3]
sizeof m = 36, sizeof m[0] = 12, sizeof m[0][0] = 4
m + 1 steps 12 bytes; m[1] + 1 steps 4 bytes
m[1][2] = 6, *(*(m + 1) + 2) = 6
```

A function receiving `int m[MAT_N][MAT_N]` therefore receives an
`int (*)[MAT_N]`: the row length stays in the type, and only the number
of rows is lost.

#### Exercises

**Exercise 3.16.** For `int a[4][5]`, give `sizeof a`, `sizeof a[0]`,
`sizeof a[0][0]`, and the byte steps of `a + 1` and `&a + 1`.

<details><summary>Answer</summary>

80, 20 and 4. `a + 1` steps one row, 20 bytes; `&a + 1` steps the whole
array, 80 bytes.

</details>

**Exercise 3.17.** Declare a pointer `p` that can be assigned
`p = g;` for `double g[3][8]`. How many bytes from the start of `g` is
`p[2][7]`?

<details><summary>Answer</summary>

`double (*p)[8] = g;`. `p[2][7]` is row 2, column 7: element number
2 × 8 + 7 = 23, at byte offset 23 × 8 = 184.

</details>

**Exercise 3.18.** Why is `int **pp = m;` wrong for `int m[3][3]`, even
though `pp[1][2]` "looks" like `m[1][2]`?

<details><summary>Answer</summary>

`m` decays to `int (*)[3]`, a pointer to a row of three `int`s stored in
place. `int **` is a pointer to a *pointer*: `pp[1]` would read 8 bytes
of `m` and interpret them as an address, and `pp[1][2]` would follow
that garbage address. The types are incompatible: GCC 13 warns with
`-Wincompatible-pointer-types`, and GCC 14 makes it an error by default. An array
of arrays is not an array of pointers; [Chapter 4](04-matrices.md#412-row-major-layout) contrasts the two
layouts.

</details>

## 3.3 Strings as a Protocol

C has no string type. The library defines a *string* (C11 §7.1.1p1) as "a
contiguous sequence of characters terminated by and including the first
null character": a protocol about the contents of a `char` array, which
every text function agrees to follow.

### 3.3.1 The Null-Terminated Convention

The terminator is the zero byte, written `'\0'`; the first one marks
the end.

#### Character Arrays and String Literals

A *string literal* such as `"abc"` creates an array of static storage
duration containing the characters followed by a null byte
(C11 §6.4.5p6). Its type is `char[4]`: one more element than the visible
characters. Because it is an array, all of [§3.2](#32-array-decay) applies.
`sizeof "abc"` does not decay and gives 4; almost any other use decays it to a
`char *` to the `'a'`.

Initializing a character array from a literal copies the bytes, which is
the third decay exception. Three sizes behave differently (C11 §6.7.9p14):

- `char s[] = "abc";` takes its size from the literal: 4 elements,
  terminator included.
- `char t[10] = "abc";` copies four bytes and zero-fills the remaining
  six by the partial-initializer rule of [§3.1.1](#311-declaring-initializing-and-indexing).
- `char u[3] = "abc";` is legal C: when the array has exactly room for
  the characters, the terminator is silently dropped. `u` is then a
  character array that is *not* a string, and passing it to `strlen` or
  `printf("%s")` reads past its end. (C++ rejects this declaration; C
  keeps it for fixed-width fields such as file signatures.)

Adjacent literals are joined at compile time (translation phase 6,
C11 §5.1.1.2): `"ab" "cd"` is the single literal `"abcd"`, five bytes. The
course's `CHAPTER` macro uses this to build its banner from pieces.

**Example 3.15** (Character arrays from string literals). The program
prints the sizes and every byte of the three arrays above, printing the
null byte as `\0`:

```text
--- Example 3.15: Character arrays from string literals
sizeof "abc" = 4, sizeof (char *)"abc" = 8
char s[] = "abc":    sizeof 4, bytes 'a' 'b' 'c' \0
char t[10] = "abc":  sizeof 10, bytes 'a' 'b' 'c' \0 \0 \0 \0 \0 \0 \0
char u[3] = "abc":   sizeof 3, bytes 'a' 'b' 'c'
sizeof "ab" "cd" = 5
```

The first line's label uses the spelling found in many notes, including
the course's own, but the expression `sizeof (char *)"abc"` does not
compile: after `sizeof`, a parenthesized type name is parsed as the
`sizeof (type-name)` form, and the literal that follows is a syntax
error. The program writes `sizeof ((char *)"abc")`, which casts first;
the label in its output keeps the familiar spelling. The cast forces
decay, so the result is the size of a pointer, 8.

#### Length by Scanning

Since nothing stores the length, it must be counted. The course's
`my_strlen` is the definition made executable:

```c
static size_t my_strlen(const char *s)
{
    size_t len = 0;
    while (s[len] != '\0') {
        len++;
    }
    return len;
}
```

It is like counting the carriages of a train by walking from the
engine to the guard's van: every length query costs O(n), and every
function that needs the end (`strcat`, `printf("%s")`) walks the
carriages again. And a string cannot contain a zero byte, so binary data
belongs to the `mem` functions (`memcpy`, `memcmp`), which take a
length.

**Example 3.16** (Length by scanning). Three lengths, including an empty
string and an array with a zero byte in the middle:

```text
--- Example 3.16: Length by scanning
my_strlen("hello world") = 11
my_strlen("") = 0
"ab\0cd": sizeof 6, my_strlen 2
```

The array `"ab\0cd"` occupies six bytes (five characters and the
terminator the literal always adds), but as a string it is `"ab"`: the
scan stops at the first null. glibc's `strlen` agrees on all three; it
scans many bytes per step with vector instructions, but the cost is
still linear in the length.

#### Literals Are Read-Only

Modifying a string literal is undefined behaviour, and identical
literals may share storage (C11 §6.4.5p7). GCC on Linux places literals in
the read-only `.rodata` section, so a write segfaults. Yet the type is
`char[N]`, not `const char[N]`, for compatibility with old code, and
`char *p = "abc"; p[0] = 'X';` compiles silently (`-Wwrite-strings`
changes that). Write `const char *` for any pointer to a literal.

`const char *p = "abc"` points into the library's printed book, which
you may read and must not annotate; `char s[] = "abc"` is your own
photocopy, to scribble on freely.

**Example 3.17** (A writable copy of a literal). The program modifies
its array copy and prints both:

```c
char copy[] = "abc";
const char *lit = "abc";
copy[0] = 'X';
```

```text
--- Example 3.17: A writable copy of a literal
copy = "Xbc", lit = "abc"
```

Writing `lit[0] = 'X'` instead is rejected by the compiler because of the
`const`; without the `const`, it would compile and crash.

#### Exercises

**Exercise 3.19.** Explain why `sizeof "abc"` is 4 while
`sizeof ((char *)"abc")` is 8. Why must the cast be inside its own
parentheses?

<details><summary>Answer</summary>

A string literal is an array `char[4]`, and `sizeof` is a decay
exception. The cast converts it to a pointer, whose size is 8 on LP64.
Without the inner parentheses, `sizeof (char *)` is read as the size of
the type `char *`, and the literal after it is a syntax error.

</details>

**Exercise 3.20.** Give `sizeof` and `strlen` of `"a\0b\0"`.

<details><summary>Answer</summary>

`sizeof` is 5: four characters written in the literal plus the
terminator the compiler appends. `strlen` is 1: the scan stops at the
first null byte, after the `a`.

</details>

**Exercise 3.21.** What is wrong with `char name[5]; strcpy(name, "Alice");`?

<details><summary>Answer</summary>

`"Alice"` needs six bytes, five letters and the terminator. `strcpy`
writes the sixth byte past the end of `name`, which is undefined
behaviour; ASan reports a stack-buffer-overflow. Size the buffer as
`char name[sizeof "Alice"]`, or use a bounded copy ([§3.3.2](#332-copying-concatenating-and-comparing)).

</details>

### 3.3.2 Copying, Concatenating and Comparing

The course rewrites `strcpy`, `strcat` and `strcmp` from scratch, to
show that there is no magic in them. Seeing their loops is also the
fastest way to see why the first two are dangerous.

#### Copy and Concatenate

```c
static char *my_strcpy(char *dst, const char *src)
{
    char *start = dst;
    while ((*dst++ = *src++) != '\0') {
        /* the copy happens in the loop condition itself */
    }
    return start;
}

static char *my_strcat(char *dst, const char *src)
{
    char *start = dst;
    while (*dst != '\0') {
        dst++;
    }
    my_strcpy(dst, src);
    return start;
}
```

The condition of `my_strcpy` does three things: it copies one byte,
advances both pointers (postfix `++` yields the old value, so the copy
uses the current positions), and tests the byte just copied. Because the
test comes after the copy, the terminator itself is copied before the
loop stops. This is the famous one-line copy from Kernighan and Ritchie,
and it is correct, but notice what it does not do: it never asks how
large `dst` is. The caller must guarantee that `dst` has room for
`strlen(src) + 1` bytes. `my_strcat` walks to the end of `dst` and then
copies there, so its requirement is room for both strings plus one
terminator.

Both return the original `dst`, which the caller already has; POSIX
`stpcpy` returns the *end* instead, which [§3.3.3](#333-the-cost-of-not-knowing-the-length) shows is more
useful.

**Example 3.18** (The course's demo_strings). The program runs the
course's whole string demo, which uses a 64-byte `buffer`:

```text
--- Example 3.18: The course's demo_strings
my_strlen("hello world")   = 11
copy + concat              = "hello, world"
my_strcmp("apple","banana") = -1 (negative: apple < banana)
reversed                   = "dlrow ,olleh"
is_palindrome("Racecar!")  = true
is_palindrome("hello")     = false
count_vowels("programming") = 3
count_words("the quick brown fox") = 4
string_to_upper            = "MAKE IT LOUD"
```

`"hello, world"` uses 13 of the 64 bytes, leaving 51 spare. The other
lines are explained in the rest of the chapter.

#### Comparing as unsigned char

```c
static int my_strcmp(const char *a, const char *b)
{
    while (*a != '\0' && *a == *b) {
        a++;
        b++;
    }
    return (unsigned char)*a - (unsigned char)*b;
}
```

The loop advances while the strings agree and have not ended. It stops
at the first difference or at the end of `a` (if `b` ended first, the
terminator of `b` differs from the character of `a`, which also stops
it). The result is the difference of the two bytes where they stopped:
negative if `a` sorts first, zero if the strings are equal, positive if
`b` sorts first. This three-way contract is the one `qsort` and `bsearch`
comparators follow ([§9.1.3](09-algorithms.md#913-searching-in-practice-bsearch-and-lower-bounds)).

The casts implement a rule of the standard: the sign of `strcmp`'s
result is determined by the difference of the first differing
characters "both interpreted as `unsigned char`" (C11 §7.24.4p1). The rule
matters because plain `char` may be signed or unsigned, at the
implementation's choice (§6.2.5p15); on x86-64 Linux it is signed. A
byte such as `0xFF` is then −1 as a `char`, and subtracting plain chars
would sort it before `'a'` (97), while as `unsigned char` it is 255 and
sorts after. Without the casts, the order of non-ASCII text would depend
on the platform, and would disagree with the C library.

**Example 3.19** (Comparing as unsigned char). The program compares five
pairs with `my_strcmp`, with the library's `strcmp` (whose exact value is
unspecified, so only its sign is printed), and with a naive version that
returns `*a - *b` on plain `char`:

```text
--- Example 3.19: Comparing as unsigned char
apple    banana   my_strcmp   -1  sign(strcmp) -1  naive signed   -1
abc      abd      my_strcmp   -1  sign(strcmp) -1  naive signed   -1
abc      ab       my_strcmp   99  sign(strcmp)  1  naive signed   99
abc      abc      my_strcmp    0  sign(strcmp)  0  naive signed    0
"\xff"   a        my_strcmp  158  sign(strcmp)  1  naive signed  -98
```

`'a' − 'b'` = −1. For `"abc"` against `"ab"` the loop stops at `'c'`
against the terminator: 99 − 0 = 99. In the last row the bytes are 255
and 97, giving 158; the naive version computes −1 − 97 = −98, the wrong
sign. Every row's sign agrees between `my_strcmp` and `strcmp`, and the
program checks it.

#### Bounded Copies

Since `strcpy` cannot know the destination's size, safe code uses a
function that is told it. The candidates differ in ways that matter:

| Function | Always terminates? | Detects truncation? | Standard |
|---|---|---|---|
| `strcpy(d, s)` | yes, if it fits; overflows otherwise | no | C |
| `strncpy(d, s, n)` | **no**: not if `strlen(s) >= n` | no | C |
| `snprintf(d, n, "%s", s)` | yes, if `n > 0` | yes: returns the full length | C |
| `strlcpy(d, s, n)` | yes, if `n > 0` | yes: returns `strlen(s)` | BSD; glibc 2.38, POSIX 2024 |
| `memcpy(d, s, k)` | copies exactly `k` bytes | caller's job | C |

`strncpy` is the trap. Designed for fixed-width, null-*padded* fields
in early Unix directory entries, it writes no terminator when the source
is too long and zero-pads the whole rest of the buffer when it is short
(C11 §7.24.2.4). `snprintf` (§7.21.6.5) is the portable safe copy in
standard C: it writes at most `n − 1` characters plus a terminator and
returns the number of characters the full output would have had, so
`ret >= n` means truncation. C11's optional Annex K offers `strcpy_s`,
but glibc does not implement Annex K, so portable code cannot rely on
it.

**Example 3.20** (Bounded copies). The 12-character `"hello, world"` is
copied into `char[8]` buffers four ways (`my_strlcpy` is the book's
implementation of Exercise 3.22):

```text
--- Example 3.20: Bounded copies
snprintf into char[8]: "hello, ", returned 12 -> truncated
my_strlcpy into char[8]: "hello, ", returned 12
strncpy(d, "hello, world", 8): bytes 'h' 'e' 'l' 'l' 'o' ',' ' ' 'w'
strncpy(d, "hi", 8):           bytes 'h' 'i' \0 \0 \0 \0 \0 \0
```

`snprintf` and `my_strlcpy` keep seven characters and a terminator and
both report 12, so the caller can tell that five characters were lost.
`strncpy` fills all eight bytes with characters and leaves no
terminator, so printing the result with `%s` would read past the buffer.
GCC recognizes that call and warns with `-Wstringop-truncation`; the
program silences the warning around that one line, because the missing
terminator is the point of the demonstration.

#### Exercises

**Exercise 3.22.** Write `size_t my_strlcpy(char *dst, const char *src,
size_t size)` with BSD semantics: copy as much as fits, always
terminate when `size > 0`, and return `strlen(src)`.

<details><summary>Answer</summary>

```c
size_t n = strlen(src);
if (size > 0) {
    size_t k = n < size - 1 ? n : size - 1;
    memcpy(dst, src, k);
    dst[k] = '\0';
}
return n;
```

The test `size > 0` must guard the copy as well as the terminator.
The course notes' hint, "copy `min(strlen(src), size − 1)` bytes, then
write `'\0'` if `size > 0`", is imprecise on that point: with `size == 0`,
`size − 1` wraps to `SIZE_MAX` and the minimum is the whole source,
written into a zero-byte buffer. The program checks the truncating
case (`"hello, world"` into 6 bytes gives `"hello"` and returns 12), the
fitting case, and that `size == 0` writes nothing.

</details>

**Exercise 3.23.** Predict `my_strcmp("Zebra", "apple")`,
`my_strcmp("app", "apple")` and `my_strcmp("", "")`.

<details><summary>Answer</summary>

`'Z' − 'a'` = 90 − 97 = −7: in ASCII every capital letter sorts before
every lowercase one. `"app"` ends where `"apple"` has `'l'`, so the result
is 0 − 108 = −108: a prefix sorts first. Two empty strings give 0.

</details>

**Exercise 3.24.** A student writes
`if (answer == "yes")`. What does it compare, and what does GCC say?

<details><summary>Answer</summary>

Both operands decay to pointers, so it compares two addresses, not two
strings. Whether a literal shares storage with other strings is
unspecified, so the result is meaningless. GCC warns that a comparison
with a string literal results in unspecified behaviour (`-Waddress`, in
`-Wall`). Use `strcmp(answer, "yes") == 0`.

</details>

### 3.3.3 The Cost of Not Knowing the Length

A protocol in which the length must be discovered invites code that
discovers it again and again. This section measures two famous cases
and the data layout that removes them.

#### strlen in the Loop Condition

The loop

```c
for (size_t i = 0; i < strlen(s); i++) { /* … */ }
```

looks linear, but the condition runs `n + 1` times and each `strlen`
reads `n + 1` bytes, terminator included: `(n + 1)²` bytes for `n`
iterations. The compiler may hoist the call only if it proves the body
never modifies the string; a write through any `char *` that might alias
`s`, or a call it cannot see into, defeats the proof. The fix is one line: compute
`size_t len = strlen(s);` before the loop.

**Example 3.21** (Bytes scanned with strlen in the loop condition). The
program uses a `counting_strlen` that adds the number of bytes it reads
to a global counter, and runs both loop shapes over strings of `n`
`'x'` characters:

```text
--- Example 3.21: Bytes scanned with strlen in the loop condition
n =   10: in condition      121 bytes, hoisted    11 bytes
n =  100: in condition    10201 bytes, hoisted   101 bytes
n = 1000: in condition  1002001 bytes, hoisted  1001 bytes
n = 2000: in condition  4004001 bytes, hoisted  2001 bytes
```

Each row matches `(n + 1)²` against `n + 1` exactly. At `n = 2000`, the
loop in the condition reads 4 004 001 bytes to do the work that 2001
bytes allow, a factor of 2001. Doubling `n` from 1000 to 2000
quadruples the cost: the signature of O(n²).

#### Schlemiel the Painter

The same trap appears when a string is built by repeated `strcat`.
Joel Spolsky named it after a joke: Schlemiel is hired to paint the
centre line of a road. On the first day he paints 300 metres, on the
second 150, on the third 30. Asked why, he explains that every day he
gets farther from the paint can. Each `strcat` call is a trip back to
the can: it scans `dst` from the beginning to find its end, then
appends. Appending `k` pieces of length `L` makes the `i`-th call (from
`i = 0`) read `iL` characters and one terminator before copying, so the
total scanning is

    Σ_{i=0}^{k−1} (iL + 1) = L·k(k − 1)/2 + k,

which is O(k²). For `L = 2` it simplifies to `k(k − 1) + k = k²`.

The fix is to remember where the end is. POSIX `stpcpy` copies a string
and returns a pointer to the terminator it wrote, the next place to
append; the book's `my_stpcpy` is the same three lines:

```c
static char *my_stpcpy(char *dst, const char *src)
{
    while ((*dst = *src++) != '\0') dst++;
    return dst;
}
```

and the append loop becomes `end = my_stpcpy(end, piece);`, which never
rescans. (`stpcpy` is in POSIX.1-2008, not in C11, which is why the book
writes its own.)

**Example 3.22** (Schlemiel the painter). `k` copies of `"ab"` are
appended, first with a counting `strcat`, then with the end pointer,
and the final lengths are compared:

```text
--- Example 3.22: Schlemiel the painter
k =   10 pieces of "ab": strcat scans     100 bytes, end pointer scans 0; length 20
k =  100 pieces of "ab": strcat scans   10000 bytes, end pointer scans 0; length 200
k = 1000 pieces of "ab": strcat scans 1000000 bytes, end pointer scans 0; length 2000
```

The scanning equals `k²` as derived. Both versions build the same
string; only the rescanning differs, growing a hundredfold when `k`
grows tenfold.

#### Length-Prefixed Strings

Both traps come from one design decision, and the alternative is to
store the length next to the characters. A *length-prefixed* string is a
structure:

```c
typedef struct {
    size_t len;
    char data[64];
} Str;
```

Length becomes an O(1) field read, appending goes straight to
`data + len`, the capacity check is one comparison, and zero bytes may
appear inside the data because nothing scans for them. Pascal stored a
length byte in front of its strings; Python's `str` and `bytes`, C++'s
`std::string` and Rust's `String` all store the length. C's ancestor
BCPL did too, in a count byte; Ritchie (1993) recalls that B switched
to a terminator, and C kept it, partly to escape the length limit of that byte
and partly because maintaining the count seemed less convenient. Today
the trade-off usually favours the length, but C interfaces (the C library, POSIX, `argv`) still speak null-terminated
strings, so real C code often keeps both: a length for its own use, and
a terminator for passing to the library.

| | C string | Length-prefixed | Python `str` |
|---|---|---|---|
| length query | O(n) scan | O(1) field | O(1) |
| may contain zero bytes | no | yes | yes |
| append | O(n) to find end | O(1) to find end | builds a new object (immutable) |
| bounds known to the code | no | yes, if capacity stored | yes, checked |

**Example 3.23** (A length-prefixed string). The program appends
`"ab"`, a single zero byte and `"cd"` with a `str_append` that checks
capacity, then fills the buffer to its 64-byte capacity:

```text
--- Example 3.23: A length-prefixed string
len = 5, bytes 'a' 'b' \0 'c' 'd'
strlen of the same bytes = 2
append 59 more: ok (len 64); append 1 more: refused
```

The `Str` knows it holds five bytes, the zero among them; `strlen`
applied to the same storage stops at the zero and reports 2. The
capacity check refuses the 65th byte instead of overflowing. [Chapter 7](07-dynamic-memory.md)
replaces the fixed 64 bytes with a heap buffer that grows by doubling.

#### Exercises

**Exercise 3.25.** How many bytes does the strlen-in-condition loop
read for `n = 10⁵`?

<details><summary>Answer</summary>

`(n + 1)² = 100001² = 10 000 200 001`, about 10 GB of reads for a
100 kB string, against 100 001 bytes for the hoisted loop.

</details>

**Exercise 3.26.** Using the formula of this section, how many bytes
does the `strcat` loop scan when appending `k = 200` pieces of length
`L = 5`?

<details><summary>Answer</summary>

`L·k(k − 1)/2 + k = 5 · 200 · 199/2 + 200 = 99 500 + 200 = 99 700`.
The program's counting `strcat` measures the same number.

</details>

**Exercise 3.27.** Rewrite `my_strcpy(buf, "ab"); my_strcat(buf, "cd");
my_strcat(buf, "ef");` with `my_stpcpy` so that no call rescans `buf`.

<details><summary>Answer</summary>

```c
char *end = buf;
end = my_stpcpy(end, "ab");
end = my_stpcpy(end, "cd");
end = my_stpcpy(end, "ef");
```

Afterwards `buf` holds `"abcdef"`, `end - buf` is 6, and `*end` is the
terminator, ready for the next append.

</details>

## 3.4 Character-Level Algorithms

The last course functions work one character at a time. Each hides a
rule that separates correct text handling from code that works only on
ASCII test data.

### 3.4.1 Characters and ctype.h

`<ctype.h>` classifies and converts single characters: `isalpha`,
`isdigit`, `isspace`, `isalnum`, `toupper`, `tolower`. Their parameter
type, `int`, hides a trap.

#### The unsigned char Rule

C11 §7.4p1: the argument of every `<ctype.h>` function is an `int`
whose value "shall be representable as an `unsigned char` or shall
equal the value of the macro `EOF`"; anything else is undefined
behaviour. The functions are designed to classify the result of
`getchar`, which returns each byte as a value 0–255, or `EOF` (−1)
at end of input.

Plain `char` is signed on x86-64 Linux (C11 §6.2.5p15 leaves the choice to
the implementation), so a byte such as `0xE9` (é in Latin-1) is stored
as 0xE9 − 256 = −23, neither `EOF` nor an `unsigned char` value. Many
libraries implement `isalpha(c)` as `table[c]`, so −23 indexes before
the table. glibc tolerates indices from −128, which hides the bug on
Linux. The fix is a cast at every call, as the course does:

```c
isalnum((unsigned char)s[i])
```

The cast converts −23 back to 233 by the modular rule for unsigned
types. A second trap hides in the same corner. The byte `0xFF` stored in
a signed `char` is −1, equal to `EOF`. That is why `getchar` returns
`int`: a program that writes `char c = getchar();` cannot tell a `0xFF`
byte from end of file.

**Example 3.24** (A byte above 0x7F in a plain char). The program
converts `0xE9` and `0xFF` to `char` (an implementation-defined
conversion, C11 §6.3.1.3p3; GCC reduces modulo 256):

```text
--- Example 3.24: A byte above 0x7F in a plain char
CHAR_MIN = -128, CHAR_MAX = 127
(char)0xE9 = -23, (unsigned char) of it = 233
isalpha((unsigned char)c) in the "C" locale = 0
(char)0xFF = -1, EOF = -1, equal: true
```

`CHAR_MIN` = −128 confirms that plain `char` is signed here; on ARM
Linux, where it is unsigned, every line but the third would differ. In the
default `"C"` locale only the 52 ASCII letters are alphabetic, so byte
233 is not a letter even after the cast; the cast makes the call
defined, not locale-aware.

#### Case Conversion and Set Membership

```c
static void string_to_upper(char *s)
{
    for (; *s != '\0'; s++) {
        *s = (char)toupper((unsigned char)*s);
    }
}

static size_t count_vowels(const char *s)
{
    size_t count = 0;
    for (const char *p = s; *p != '\0'; p++) {
        if (strchr("aeiouAEIOU", *p) != NULL) {
            count++;
        }
    }
    return count;
}
```

`string_to_upper` modifies in place, so it takes `char *` and needs a
writable array, never a literal. `count_vowels` uses `strchr(set, c)` as a set-membership test: it
returns a pointer to the first occurrence of `c` in `set`, or `NULL`.
One subtlety makes this correct only because of the loop condition.
`strchr` treats the terminator as part of the string (C11 §7.24.5.2p2), so
`strchr("aeiouAEIOU", '\0')` is *not* `NULL`: it finds the terminator
at offset 10. Had the loop called `strchr` on the terminator, it would
have counted it as a vowel. A lookup table indexed by
`(unsigned char)c` is the faster alternative for hot loops: one load
instead of a scan of ten characters.

**Example 3.25** (Case conversion and set membership).

```text
--- Example 3.25: Case conversion and set membership
string_to_upper("make it loud") = "MAKE IT LOUD"
count_vowels("programming") = 3
count_vowels("rhythm") = 0
count_vowels("AEIOU aeiou") = 10
strchr("aeiouAEIOU", '\0') finds offset 10
```

"programming" has three vowels (o, a, i); "rhythm" none, since `y` is
not in the set; the ten vowels of "AEIOU aeiou" are all found, and the
space is not.

#### Exercises

**Exercise 3.28.** What is wrong with
`char c; while ((c = getchar()) != EOF) putchar(c);` on x86-64 Linux,
and on a platform where `char` is unsigned?

<details><summary>Answer</summary>

On x86-64 Linux a `0xFF` byte becomes −1 when stored in `c` and compares
equal to `EOF`, so the loop stops early. Where `char` is unsigned, `c`
can never be −1, so `c != EOF` is always true and the loop never ends.
Declare `int c`.

</details>

**Exercise 3.29.** What does `count_vowels("Queueing")` return?

<details><summary>Answer</summary>

5: u, e, u, e, i. The capital Q is not a vowel and is skipped like
any consonant.

</details>

**Exercise 3.30.** `string_to_upper` stores `(char)toupper(...)`. Is the
conversion back to `char` safe?

<details><summary>Answer</summary>

`toupper` returns a value representable as `unsigned char` (or `EOF`,
which cannot occur here). Values 128–255 do not fit in a signed `char`,
and the conversion is implementation-defined (C11 §6.3.1.3p3); GCC
documents it as modulo 256, which restores the original byte. In the
`"C"` locale `toupper` changes only `a`–`z`, so the question arises only
in other locales.

</details>

### 3.4.2 Two-Pointer String Algorithms

The two-pointer technique of [§3.1.3](#313-reversal-and-the-two-pointer-technique) applies to strings once the
length is known.

#### Reversing a String

```c
static void string_reverse(char *s)
{
    size_t len = my_strlen(s);
    for (size_t i = 0, j = len - 1; len > 0 && i < j; i++, j--) {
        char tmp = s[i];
        s[i] = s[j];
        s[j] = tmp;
    }
}
```

The terminator stays put. For the empty string `j` wraps to `SIZE_MAX`
as in [§3.1.3](#313-reversal-and-the-two-pointer-technique), but `len > 0` is tested first, so `j` is never
used.

**Example 3.26** (string_reverse at its edges).

```text
--- Example 3.26: string_reverse at its edges
"hello, world" -> "dlrow ,olleh"; "" -> ""; "a" -> "a"
reversed twice -> "hello, world"
```

Reversal is its own inverse, which gives a cheap test: reverse twice,
compare with the original.

#### Palindromes with Skipping

`is_palindrome` reads a phrase the way a person does, ignoring case,
spaces and punctuation, so `"Racecar!"` counts:

```c
while (i < j) {
    while (i < j && !isalnum((unsigned char)s[i])) i++;
    while (i < j && !isalnum((unsigned char)s[j])) j--;
    if (tolower((unsigned char)s[i]) != tolower((unsigned char)s[j])) {
        return false;
    }
    i++;
    if (j > 0) j--;
}
```

Each pointer skips characters that do not count, then the two are
compared case-folded. The inner `i < j` tests stop the pointers
crossing, and the empty string returns `true` before `j` could wrap. The
`if (j > 0)` guard is required, not defensive: the skip loops can bring `j`
down to `i`, and `i` can be 0. For `"a!"` the second skip loop moves `j`
from 1 to 0, `s[0]` is compared with itself, and an unguarded `j--` would
wrap to `SIZE_MAX`; the loop would continue and the first skip loop would
read past the terminator, a heap-buffer-overflow under AddressSanitizer.

**Example 3.27** (is_palindrome against an oracle). The program checks
every verdict against an independent *oracle*: a second implementation
that copies the alphanumeric characters, lowercased, into a buffer, then
compares the buffer with its own reverse. Two different methods that
agree are much stronger evidence than one method and a hand-written
expected answer.

```text
--- Example 3.27: is_palindrome against an oracle
Racecar!                           true
hello                              false
A man, a plan, a canal: Panama     true
(empty)                            true
ab                                 false
!!                                 true
No 'x' in Nixon                    true
```

The string `"!!"` has no alphanumeric characters at all; like the empty
string, it reads the same both ways, and both implementations say
`true`.

#### Exercises

**Exercise 3.31.** Predict `is_palindrome` for
`"Was it a car or a cat I saw?"`, `"0P"` and `"Ab,a"`.

<details><summary>Answer</summary>

true, false, true. `"0P"` compares `'0'` with `'p'`: digits count as
alphanumeric, and they differ. `"Ab,a"` filters to `aba`.

</details>

**Exercise 3.32.** Write a recursive palindrome test on a lowercase
string without punctuation, `bool pal_rec(const char *s, size_t i,
size_t j)`, checking the half-open range `[i, j)`.

<details><summary>Answer</summary>

```c
if (j <= i + 1) return true;
if (s[i] != s[j - 1]) return false;
return pal_rec(s, i + 1, j - 1);
```

The half-open range avoids the wrap at zero: `j − 1` is computed only
when `j > i + 1 >= 1`. The recursion depth is `n/2`; the call is a tail
call, which GCC at `-O2` compiles into a loop.

</details>

**Exercise 3.33.** Why does `string_reverse` need no `len < 2` early
return, unlike `array_reverse`?

<details><summary>Answer</summary>

For `len == 0` the wrapped `j` is never used, because `len > 0` is
tested first in the condition. For `len == 1`, `j = 0` and `i < j` is
false at once. In `array_reverse` the condition is only `i < j`, so
before the fix `len == 0` gave `0 < SIZE_MAX` and a wild read.

</details>

### 3.4.3 State Machines and Testing

The last function counts words. It is the smallest example of a
*finite-state machine*, the technique behind every tokenizer and
parser.

#### Counting Words

```c
static size_t count_words(const char *s)
{
    size_t count = 0;
    bool in_word = false;
    for (; *s != '\0'; s++) {
        if (isspace((unsigned char)*s)) {
            in_word = false;
        } else if (!in_word) {
            in_word = true;
            count++;
        }
    }
    return count;
}
```

The machine has two states, "between words" and "inside a word", and
counts *transitions* into a word, like a turnstile that clicks once on
entry. Leading, trailing and repeated whitespace need no special cases.

**Example 3.28** (count_words as a state machine). The oracle here
counts non-space bytes that are at the start or follow a space, a
definition that looks at two characters instead of keeping state:

```text
--- Example 3.28: count_words as a state machine
count_words("the quick brown fox") = 4
count_words("  two   words ") = 2
count_words("") = 0
count_words("\tone\n") = 1
count_words("a b c") = 3
```

`isspace` accepts tab and newline as well as space, so `"\tone\n"` holds
one word.

#### Bytes Versus Characters in UTF-8

Every function in this chapter counts bytes. Modern text is mostly
*UTF-8*, which encodes each Unicode code point in one to four bytes:
ASCII characters as one byte `0xxxxxxx`, others as a lead byte
`110xxxxx`, `1110xxxx` or `11110xxx` followed by *continuation bytes*
`10xxxxxx`. So `strlen` gives the number of bytes, not characters. To
count code points, count the bytes that are not continuation bytes:

```c
if (((unsigned char)*s & 0xC0u) != 0x80u) n++;
```

The mask keeps the top two bits, and `10` there marks a continuation.
`count_words` survives UTF-8 unchanged: all bytes of a multi-byte
character are ≥ `0x80`, and `isspace` in the `"C"` locale says none of
them is whitespace, so they stay inside words.

**Example 3.29** (Bytes against code points in UTF-8). "naïve café"
spelled with the escapes `\xc3\xaf` (ï) and `\xc3\xa9` (é), and the
euro sign `\xe2\x82\xac` followed by `5`:

```text
--- Example 3.29: Bytes against code points in UTF-8
naive cafe (ASCII)       bytes 10, code points 10, count_words 2
naive cafe with accents  bytes 12, code points 10, count_words 2
euro sign + '5'          bytes  4, code points  2, count_words 1
```

Each accented letter costs two bytes and the euro sign three, while the
accented phrase has the same code-point and word counts as its ASCII
spelling. Reversing such a
string byte by byte, as `string_reverse` does, would break it, since the
continuation bytes would land before their lead byte.

#### Testing String Code

The course's test sketch lists three kinds of test, all used in this
chapter. *Edge cases*: empty strings, length 0 and 1, `NULL` with
length 0 (Example 3.8 and Example 3.26). *Differential tests*: compare against
an independent implementation, such as the oracles above or the C
library. *Fuzzing*: tools like libFuzzer and AFL generate millions of
inputs, guided by which branches each one reaches, and run the code
under ASan, which turns any out-of-bounds byte into an immediate report.

**Example 3.30** (Random differential test of my_strcmp). Pairs of
random strings of length 0 to 8, over the six bytes `a`, `b`, `z`,
`0x80`, `0xE9`, `0xFF`, from a seeded xorshift64* generator so every run
draws the same pairs. A small alphabet makes common prefixes and equal
strings frequent, and the high bytes test the `unsigned char` rule:

```text
--- Example 3.30: Random differential test of my_strcmp
pairs 100000, sign agreements with strcmp 100000, equal pairs 1480
pairs where the naive signed version gets the sign wrong: 56743
```

`my_strcmp` agrees with glibc on all 100 000 pairs; the naive signed
comparison is wrong on 56 743. An ASCII-only test would pass both.

#### Exercises

**Exercise 3.34.** What does `count_words("hello,world  foo")` return?

<details><summary>Answer</summary>

2. A comma is not whitespace, so `hello,world` is one word.

</details>

**Exercise 3.35.** To count code points rather than bytes, which bytes start a code point, and how many bytes and code
points has 日本語, encoded `\xe6\x97\xa5\xe6\x9c\xac\xe8\xaa\x9e`?

<details><summary>Answer</summary>

Every byte that is not `10xxxxxx`, i.e. `(b & 0xC0) != 0x80`. The
string has 9 bytes and 3 code points, each with lead byte `1110xxxx`.
A UTF-8 `count_words` needs no change in the `"C"` locale, as
Example 3.29 shows, but `count_vowels` and `string_to_upper` see only
ASCII letters.

</details>

**Exercise 3.36.** Design a differential test for `count_words`.

<details><summary>Answer</summary>

Generate random strings over `{'a', ' ', '\t', '\n', 0xE9}` and compare
with the two-character oracle of Example 3.28 or a `strtok`-based count
on a copy; include the empty string. Run under ASan, then fuzz with
libFuzzer.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- S. P. Harbison and G. L. Steele, *C: A Reference Manual*, 5th ed.,
  Prentice Hall, 2002.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- P. van der Linden, *Expert C Programming: Deep C Secrets*, Prentice
  Hall, 1994.
- D. M. Ritchie, *The Development of the C Language*, ACM SIGPLAN
  Notices (HOPL-II), 1993.
- U. Drepper, *What Every Programmer Should Know About Memory*, Red Hat,
  2007.
- F. Yergeau, *UTF-8, a transformation format of ISO 10646*, RFC 3629,
  IETF, 2003.
