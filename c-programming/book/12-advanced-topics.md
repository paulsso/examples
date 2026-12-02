# Chapter 12 — Advanced Topics: Variadics, Macros, Generic Code and Interfaces

Eleven chapters have built C one feature at a time. Real programs combine
those features, and a handful of techniques recur in every large C code
base. `printf` accepts any number of arguments of any type. The Linux
kernel calls a different `read` for a disk, a pipe and a terminal without
a single `if`. `qsort` sorts integers, strings and structs it has never
heard of. This chapter takes these techniques apart and shows where each
one breaks.

The four themes follow the course's own Chapter 12 code in `main.c` and
the interface example of `theory_examples.c`. Variadic functions
(`sum_variadic`) show how C passes an argument list the callee cannot see,
and why a `float` never arrives as a `float`. Macros (`MAX`, `ARRAY_LEN`)
show what the preprocessor really does, and how one innocent `MAX` once
made a linear tree walk in the course exponential. `static` state and
error handling (`next_id`, `safe_divide`, `errno`) show how C functions
remember things and report failure without exceptions. Generic code
(`generic_swap`, `for_each_int`) shows how `void *` and callbacks let one
function serve every type. The last sub chapter assembles all of it into
*interfaces*, structs of function pointers, the C version of classes and
virtual methods, and uses them to swap physical systems and time
integrators behind a single simulation loop.

Each technique rests on earlier chapters: function pointers and `void *` from [Chapter 5](05-pointers.md#541-functions-as-values), struct layout and `offsetof` from [Chapter 6](06-structs-enums-unions.md#622-the-layout-rules), heap ownership from [Chapter 7](07-dynamic-memory.md#721-ownership), the binary search tree of [Chapter 8](08-data-structures.md#841-binary-search-trees) and `qsort` from [Chapter 9](09-algorithms.md#941-qsort-and-the-comparator-contract). Where the C11 standard (ISO/IEC 9899:2011) decides what is
legal, the text cites its section. The platform for every printed number
is the book's: x86-64 Linux, GCC, glibc, LP64. The example program
`book/examples/ch12.c` includes `main.c`, so every course function quoted
here is the real one, checked under AddressSanitizer and UBSan.

## 12.1 Variadic Functions

A *variadic function* accepts a variable number of arguments; its
prototype ends in `...` after at least one named parameter. Python's
`*args` is the same idea in a far safer form: Python passes a tuple that
knows its length and elements that know their types. C passes raw values
and tells the callee nothing.

### 12.1.1 How `<stdarg.h>` Walks an Argument List

`<stdarg.h>` (C11 §7.16) provides the type `va_list`, which records a position
in the unnamed arguments, and the macros `va_start`, `va_arg`, `va_copy`
and `va_end`.

#### Declaring and Walking an Argument List

The course's `sum_variadic` is the smallest useful variadic function:

```c
static long sum_variadic(int count, ...)
{
    va_list args;
    long total = 0;

    va_start(args, count);
    for (int i = 0; i < count; i++) {
        total += va_arg(args, int);
    }
    va_end(args);
    return total;
}
```

`va_start` is given the *last named parameter*, because the unnamed
arguments are defined as "the ones after `count`". Each
`va_arg(args, int)` returns the next argument read as an `int` and
advances. `va_end` must match every `va_start` before the function
returns (C11 §7.16.1.3).

Picture a row of envelopes on a desk. `va_start` puts your finger on the
first envelope after the one labelled `count`; `va_arg(args, int)` opens
the envelope under your finger, reads its contents *as an int*, and moves
right. Nothing says how many envelopes there are or what they hold, and
reading past the last one is undefined behaviour (C11 §7.16.1.1p2).

**Example 12.1** (sum_variadic walks its argument list).

```text
--- Example 12.1: sum_variadic walks its argument list
sum_variadic(3, 1, 2, 3)            = 6
sum_variadic(5, 10, 20, 30, 40, 50) = 150
sum_variadic(0)                     = 0
```

The totals are 6 and 150, as the program asserts; `sum_variadic(0)` is
legal because it never calls `va_arg`.

The hardware explains why `va_list` is not a plain pointer. Under the x86-64 System V calling convention
([§2.3.1](02-functions.md#231-the-system-v-amd64-calling-convention)) the first six integer arguments travel
in registers `rdi` … `r9` and the first eight floating-point ones in
`xmm0`–`xmm7`. A variadic function therefore spills all argument
registers into a *register save area* on its stack, and `va_list` is a
24-byte structure tracking the walk through the integer registers, the
vector registers and the stack separately, so `va_arg(ap, int)` and
`va_arg(ap, double)` look in different places. The caller also sets `al`
to the number of vector registers it used. A variadic function must
therefore be called through a prototype that shows the `...`
(C11 §6.5.2.2p6); without one, the call is undefined, and on x86-64 it
really breaks.

#### Telling the Function Where the List Ends

The callee cannot count its arguments, so the caller must say. There are
three conventions: an explicit *count* (`sum_variadic`), a *format
string* whose conversions give the number and types (`printf`), and a
*sentinel*, a special final value such as a null pointer (the POSIX
`execl`). In all three the description of the list travels separately
from the list, and nothing checks that the two agree.

**Example 12.2** (a sentinel ends the list). `join_words` appends words
with `snprintf`, which never writes past `cap` bytes, until it meets a
null pointer. The `v` functions (`vprintf`, `vsnprintf`, …) take a
`va_list` instead of `...`; Example 12.5 uses one.

```c
static size_t join_words(char *dst, size_t cap, const char *sep, ...)
{
    va_list ap;
    size_t used = 0, words = 0;
    dst[0] = '\0';
    va_start(ap, sep);
    for (const char *w = va_arg(ap, const char *); w != NULL; w = va_arg(ap, const char *)) {
        int n = snprintf(dst + used, cap - used, "%s%s", words ? sep : "", w);
        if (n < 0 || (size_t)n >= cap - used) {   /* would not fit: undo, stop */
            dst[used] = '\0';
            break;
        }
        used += (size_t)n;
        words++;
    }
    va_end(ap);
    return words;
}

join_words(buf, sizeof buf, ", ", "red", "green", "blue", (const char *)NULL);
```

```text
--- Example 12.2: a sentinel ends the list
join_words -> "red, green, blue" (3 words)
join_words -> "solo" (1 word)
```

The cast on the sentinel matters. `NULL` may be defined as the integer
constant `0` (C11 §7.19p3); through `...` that is a 4-byte `int` in a slot
where `va_arg(ap, const char *)` reads 8 bytes. glibc defines `NULL` as
`((void *)0)`, which happens to work, but portable code writes
`(const char *)NULL`. This is the chapter's recurring theme: through
`...` the compiler cannot convert arguments to the right type, because it
does not know the right type.

#### Exercises

**Exercise 12.1.** Write `int max_of(int count, ...)` returning the
largest of `count` `int` arguments. What should it do when `count` is 0?

<details><summary>Answer</summary>

Loop `count` times over `int v = va_arg(ap, int);`, keeping the largest,
starting from `INT_MIN`, the identity element of `max`. For `count == 0`
there is no largest element; returning `INT_MIN` is one convention, and
returning a `bool` with the result in an out-parameter, as `safe_divide`
does in [§12.3.2](#1232-error-handling-without-exceptions), is cleaner.

</details>

**Exercise 12.2.** On a platform whose `NULL` is `0` and whose pointers
have 64 bits, `join_words(buf, sizeof buf, "-", "a", "b", NULL)` sometimes
crashes. Why?

<details><summary>Answer</summary>

The last argument is the `int` 0, four bytes, while the callee reads a
pointer, eight bytes: undefined behaviour (C11 §7.16.1.1p2). The upper four
bytes may hold garbage, so the "pointer" is non-null and the loop reads a
wild address. Write `(const char *)NULL`.

</details>

**Exercise 12.3.** Predict `buf` and the result of
`join_words(buf, 10, ", ", "red", "green", "blue", (const char *)NULL)`.

<details><summary>Answer</summary>

After "red" (3 characters), ", green" needs 7 more, so `snprintf` reports
7 ≥ 10 − 3 and truncates. The function restores the terminator after
"red" and stops: `buf` is `"red"`, the result 1. Checked in the program.

</details>

### 12.1.2 Default Argument Promotions

For arguments matching named parameters, the compiler converts to the
parameter types. For arguments matching `...` there is no parameter type,
and C applies a fixed rule instead.

#### What the Promotions Do

The *default argument promotions* (C11 §6.5.2.2p6–7) apply to every argument
that matches `...`: the *integer promotions* turn `char`, `short`,
`_Bool` and their signed and unsigned variants into `int` (or `unsigned
int` if `int` cannot hold all their values, which never happens on our
platform), and `float` becomes `double`. Other types pass unchanged.
These are the integer promotions of
[§1.3.2](01-fundamentals.md#132-promotions-and-the-usual-arithmetic-conversions), where `char + char` had
type `int`. The rule dates from C before prototypes, when every argument
was passed this way and a callee could always expect an `int` or a
`double`.

**Example 12.3** (default argument promotions). `sum_doubles`, from
`theory_examples.c`, reads every argument with `va_arg(ap, double)`:

```c
float f1 = 1.25f, f2 = 2.5f;
char c = 'A';
short sh = 1;
double sd = sum_doubles(3, f1, f2, 4.0);     /* floats arrive as doubles */
long si = sum_variadic(2, c, sh);            /* char and short arrive as int */
```

```text
--- Example 12.3: default argument promotions
sum_doubles(3, 1.25f, 2.5f, 4.0) = 7.75
sum_variadic(2, (char)'A', (short)1) = 66
TYPE_NAME(c) = char, TYPE_NAME(+c) = int, TYPE_NAME(+sh) = int
TYPE_NAME(f1) = float, TYPE_NAME(f1 * 2) = float, TYPE_NAME(f1 * 2.0) = double
```

1.25 + 2.5 + 4.0 = 7.75 exactly, and `'A' + 1` = 65 + 1 = 66.
`TYPE_NAME`, built with `_Generic` ([§12.2.2](#1222-safer-alternatives-to-function-like-macros)), names an expression's type;
unary `+` applies the integer promotions, so `+c` and `+sh` are `int`.
The last line warns against over-generalizing: in ordinary arithmetic a
`float` is *not* promoted, so `f1 * 2` is a `float`. The float-to-double
promotion happens at `...` and nowhere else.

#### Why `va_arg(ap, float)` Is Undefined

`va_arg(ap, T)` must name a type compatible with the *promoted* type
(C11 §7.16.1.1p2). So `va_arg(ap, float)`, `va_arg(ap, char)` and
`va_arg(ap, short)` are undefined: no such argument can ever arrive. GCC
knows this and says, for `float`:

    warning: 'float' is promoted to 'double' when passed through '...'
    note: (so you should pass 'double' not 'float' to 'va_arg')
    note: if this code is reached, the program will abort

and compiles the `va_arg` into a trap. Read `double` or `int` and convert:
`char ch = (char)va_arg(ap, int);`.

The same rule explains `printf`. There are no `float` arguments to print,
so `%f` serves both `1.0f` and `1.0`; `%c` reads an `int`; and `%hd` reads
an `int` and converts it back to `short` (C11 §7.21.6.1p7).

**Example 12.4** (printf's conversions see promoted types).

```c
snprintf(out, sizeof out, "%f|%c|%hd|%5.2f|%d", f, c, s, 2.5f, c);
```

```text
--- Example 12.4: printf's conversions see promoted types
"%f|%c|%hd|%5.2f|%d" -> "1.000000|A|-2| 2.50|65"
sizeof(float) = 4, sizeof(double) = 8
```

The `char` prints as `A` under `%c` and as 65 under `%d`, legally both
times, since both conversions expect an `int`. The mirror image is the
bug: a `double` where the format says `%d`, or an `int` for `%ld`, is
undefined (C11 §7.21.6.1p9). On x86-64, `printf("%d", 3.0)` puts 3.0 in
`xmm0` while `printf` reads `rsi`, and prints whatever that register
held. `printf("%ld", 1)` often prints 1 because the register's upper half
happens to be zero, and that luck is the worst outcome, since the bug
survives testing.

#### Compile-Time Checking with a Format Attribute

The bits of a variadic argument carry no type, so run-time checking is
impossible. Compile-time checking is possible when the format is a
literal, and GCC and Clang do it for the standard functions under
`-Wformat` (part of `-Wall`). The GCC extension
`__attribute__((format(printf, m, n)))` extends it to your own functions:
argument `m` is the format, and checking starts at argument `n`.

**Example 12.5** (a printf-like function the compiler checks).

```c
static int log_msg(const char *tag, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
static int log_msg(const char *tag, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    int n = printf("[%s] ", tag);
    n += vprintf(fmt, ap);
    n += printf("\n");
    va_end(ap);
    return n;
}
```

```text
--- Example 12.5: a printf-like function the compiler checks
[ch12] integrated 1000 steps, energy error 2.50e-03
log_msg wrote 52 characters
```

The count, 52, is the line plus its newline, checked against `strlen`.
The attribute pays off when a call is wrong: `log_msg("ch12", "%s\n", 42)`
now draws `warning: format '%s' expects argument of type 'char *', but
argument 3 has type 'int'`, where before it compiled silently and crashed
when `vprintf` dereferenced address 42. A function taking a `va_list`
instead of `...` uses `format(printf, 2, 0)`: the format is checked, the
arguments cannot be.

#### Exercises

**Exercise 12.4.** Predict
`sum_variadic(2, (unsigned char)200, (signed char)-56)` and the type of
`+uc` for an `unsigned char uc`.

<details><summary>Answer</summary>

Both arguments are promoted to `int` with their values kept, so the sum
is 200 − 56 = 144, and `+uc` is an `int`, since `int` holds every
`unsigned char` value. Both are checked in the program.

</details>

**Exercise 12.5.** A colleague writes `char ch = va_arg(ap, char);`,
arguing that `char` and `int` both fit in a register. What does the
standard say, and what does GCC do?

<details><summary>Answer</summary>

`char` is not compatible with the promoted type `int`, so the behaviour
is undefined (C11 §7.16.1.1p2). GCC warns that `char` is promoted to `int`
through `...` and, as for `float`, compiles a trap. Write
`char ch = (char)va_arg(ap, int);`.

</details>

**Exercise 12.6.** Which calls are correct?
(a) `printf("%f", 2.5f)`; (b) `printf("%f", 2)`; (c) `printf("%c", 66)`;
(d) `printf("%zu", sizeof(int))`; (e) `printf("%d", sizeof(int))`.

<details><summary>Answer</summary>

(a) is correct: the `float` arrives as a `double`. (b) is undefined: an
`int` where `%f` expects a `double`; on x86-64 `printf` reads `xmm0` and
prints a leftover value. Write `2.0`. (c) is correct and prints `B`: `%c`
expects an `int`. (d) is correct and prints 4. (e) is undefined, because
`size_t` is `unsigned long` on LP64 (C11 §7.21.6.1p9); `-Wall` warns about
both (b) and (e).

</details>

## 12.2 The Preprocessor and Its Pitfalls

Before the compiler proper sees a C file, the *preprocessor* rewrites it:
it pastes in `#include`d files, evaluates `#if`, and replaces macro names
by their definitions. It works on *tokens*, the words and symbols of the
source, and knows nothing of types, scopes or values. That makes a macro
work on any type, and it makes a macro mean something other than what it
looks like.

### 12.2.1 Macro Expansion and Its Pitfalls

`main.c` opens with the macros it uses throughout the course:

```c
#define ARRAY_LEN(a) (sizeof(a) / sizeof((a)[0]))
#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define MIN(a, b) ((a) < (b) ? (a) : (b))
```

These are *function-like* macros. Their parentheses are the scar tissue
of decades of bugs.

#### Textual Substitution and Parentheses

A function-like macro call is replaced by the body, with each parameter
replaced by the *tokens* of its argument (C11 §6.10.3.1). Nothing is evaluated
first and nothing is grouped. It is a mail-merge letter: the template
says "Dear NAME", and whatever text NAME holds is pasted in verbatim.

**Example 12.6** (parentheses in macro bodies).

```c
#define SQ_BAD(x) x * x
#define SQ(x) ((x) * (x))
#define DOUBLE_BAD(x) (x) + (x)
#define DOUBLE(x) ((x) + (x))
```

```text
--- Example 12.6: parentheses in macro bodies
SQ_BAD(1 + 2) = 5   SQ(1 + 2) = 9
3 * DOUBLE_BAD(2) = 8   3 * DOUBLE(2) = 12
ARRAY_LEN(arr) = 7
```

`SQ_BAD(1 + 2)` becomes `1 + 2 * 1 + 2` = 5. Parenthesizing each
parameter fixes that, but `3 * DOUBLE_BAD(2)` becomes `3 * (2) + (2)` = 8:
the surrounding expression splits the body, and only parentheses around
the whole body help. Hence `main.c`'s rule: parenthesize every use of
every parameter, and the whole expansion. A macro of several statements
needs a different wrapper, `do { … } while (0)`, which makes it one
statement that takes a semicolon and works as the body of an unbraced
`if`.

`ARRAY_LEN` (7 for a seven-element `int` array: 28 / 4) has a trap no
parenthesis can fix. On a pointer, `sizeof(a)` is 8, the size of the
pointer, and the macro silently returns nonsense. A parameter declared
`int arr[]` *is* a pointer (C11 §6.7.6.3p7), the array decay of
[§3.2.2](03-arrays-strings.md#322-array-parameters), so
`ARRAY_LEN` inside such a function is wrong; GCC warns with
`-Wsizeof-array-argument`.

#### Arguments Evaluated More Than Once

A parameter that appears twice in the body has its argument evaluated
twice. If the argument has a side effect, it happens twice.

**Example 12.7** (MAX evaluates an argument twice).

```c
int i = 5, j = 3;
int m = MAX(i++, j);     /* ((i++) > (j) ? (i++) : (j)) */
```

```text
--- Example 12.7: MAX evaluates an argument twice
MAX(i++, j) with i=5, j=3 -> 6, and i is now 7
MAX(p++, q) with p=2, q=3 -> 3, and p is now 3
```

The condition compares 5 with 3 and leaves `i` = 6; it is true, so the
second operand `i++` yields 6 and leaves 7. A function `max(i++, j)` would
return 5 and leave 6. In the second line the other argument wins and
`p++` runs once: the number of side effects depends on the *values*, so
the bug hides in half the tests.

Is modifying `i` twice even legal? It would be undefined if the two
modifications were *unsequenced* (C11 §6.5p2), as in `i++ + i++`. Here the
conditional operator has a sequence point after its first operand
(§6.5.15p4), so the result is well-defined, and wrong. Sanitizers stay
silent, since nothing is undefined. The `clang-tidy` check
`bugprone-macro-repeated-side-effects` exists for this pattern.

#### The Exponential Tree Height

A function call is also an expression with a cost, and pasting it twice
runs it twice. The course's `bst_height`
([§8.4.2](08-data-structures.md#842-the-macro-that-made-height-exponential)) records the lesson
in its comment:

```c
/*
 * Height = 1 + max(height(left), height(right)); empty tree is 0.
 * The two recursive results go into variables first: MAX() would evaluate
 * the larger call TWICE, making this exponential on a degenerate tree.
 */
static int bst_height(const TreeNode *root)
{
    if (root == NULL) return 0;
    int left = bst_height(root->left);
    int right = bst_height(root->right);
    return 1 + MAX(left, right);
}
```

**Example 12.8** (the doubled recursive call in a tree height). The
program keeps both versions with a call counter. `height_macro` returns
`1 + MAX(height_macro(t->left), height_macro(t->right))`. Inserting
1, 2, …, n in order with `bst_insert` sends every key right, giving a
*degenerate chain*, a linked list in a tree's clothing:

```text
--- Example 12.8: the doubled recursive call in a tree height
 nodes MAX(h(l),h(r))    variables  3*2^n - 2
     5             94           11         94
    10           3070           21       3070
    20        3145726           41    3145726
```

Both versions return the right height. Let `T(n)` count the calls for a
chain of `n` nodes. The macro version makes one call for itself, one for
the empty left subtree, and evaluates the right subtree in the condition,
which is false (0 is not greater than n − 1), so it evaluates it *again*
as the result. With `T(0) = 1`:

    T(n) = 2 + 2 T(n−1),   so   T(n) + 2 = 2 (T(n−1) + 2),   T(n) = 3·2ⁿ − 2.

The variable version has `T(n) = 2 + T(n−1)`, so `T(n) = 2n + 1`. For
twenty nodes that is 3,145,726 calls against 41, and each extra node
doubles it; at n = 40 the macro version would need 3.3 × 10¹² calls to
measure a list of forty numbers. The program asserts both closed forms.
When a macro's argument is a function call, the macro may call it twice,
and the reader cannot tell without reading the macro's body. Hence the
course's rule: assign to variables first, and give macros only plain
variables and constants.

#### Exercises

**Exercise 12.7.** Predict `m`, `x` and `y` after
`int x = 1, y = 2; int m = MAX(x++, y++);`.

<details><summary>Answer</summary>

`((x++) > (y++) ? (x++) : (y++))`: the condition compares 1 with 2, false,
leaving x = 2, y = 3; then `y++` yields 3 and leaves y = 4. So m = 3,
x = 2, y = 4. Checked in the program.

</details>

**Exercise 12.8.** Evaluate `SQ_BAD(2 + 3)`, `100 / SQ_BAD(5)` and
`100 / SQ(5)`.

<details><summary>Answer</summary>

`2 + 3 * 2 + 3` = 11; `100 / 5 * 5` = `(100 / 5) * 5` = 100, since `/` and
`*` associate left to right; `100 / ((5) * (5))` = 4. All checked.

</details>

**Exercise 12.9.** Count the calls `height_macro` makes on a perfectly
balanced tree of height `k` (2ᵏ − 1 nodes), against the variable version,
for k = 10.

<details><summary>Answer</summary>

Both subtrees have equal height, so the condition is false and the right
call runs twice: `T(k) = 1 + 3T(k−1)`, `T(0) = 1`, so
`T(k) = (3^{k+1} − 1)/2`. The variable version makes `2^{k+1} − 1` calls.
For k = 10: 88,573 against 2,047. Still exponential in the height, though
the balanced tree has only 10 levels where the chain had one per node.
Checked in the program.

</details>

### 12.2.2 Safer Alternatives to Function-like Macros

C99 and C11 removed most reasons to write function-like macros.

#### `static inline` Functions

A `static inline` function is an ordinary function with internal linkage
([§12.3.1](#1231-storage-duration-and-static)) and a hint to expand calls in place (C11 §6.7.4). At `-O2` GCC
inlines small functions anyway, so the call overhead that motivated `MAX`
is gone. What remains is function semantics: each argument evaluated
once, converted and type-checked.

**Example 12.9** (a static inline function evaluates once).

```c
static inline int max_int(int a, int b) { return a > b ? a : b; }
```

```text
--- Example 12.9: a static inline function evaluates once
max_int(i++, j) with i=5, j=3 -> 5, and i is now 6
```

The price is a single type: `max_int` on two `double`s truncates them,
and C has no overloading.

#### `_Generic` and the Type of an Expression

A *generic selection* (C11 §6.5.1.1) chooses an expression by the type of a
controlling expression, at compile time and without evaluating it:
`_Generic((x), int: "int", double: "double", default: "other")`. It is
C11's overloading; `<tgmath.h>` uses it so that `sqrt(x)` calls `sqrtf`,
`sqrt` or `sqrtl`. The program's `TYPE_NAME` lists every arithmetic type.

**Example 12.10** (_Generic and the type of MAX). `GMAX` selects a
function by the type of `(a) + (b)`, the common type of the pair:

```c
#define GMAX(a, b) _Generic((a) + (b),        \
    int: max_int, long: max_long, double: max_double)((a), (b))
```

```text
--- Example 12.10: _Generic and the type of MAX
TYPE_NAME(MAX(1, 2.0)) = double, MAX(3, 2.0) = 3.0
TYPE_NAME(GMAX(2, 7)) = int, GMAX(2, 7) = 7
TYPE_NAME(GMAX(2.5, 1)) = double, GMAX(2.5, 1) = 2.5
TYPE_NAME(GMAX(4L, 9)) = long, GMAX(4L, 9) = 9
```

The first line exposes the old macro. The conditional operator applies
the usual arithmetic conversions to its second and third operands
(C11 §6.5.15p5), so `MAX(1, 2.0)` is a `double` *even when the int wins*:
`MAX(3, 2.0)` is 3.0. Printed with `%d`, that is the promotion bug of
[§12.1.2](#1212-default-argument-promotions) again. `GMAX` evaluates each argument once and lets the selected
function's parameters convert. A type with no association, such as
`unsigned`, is a compile-time error: refusing beats guessing.

#### Statement Expressions with `__typeof__`

GCC and Clang also offer, outside ISO C, *statement expressions*
`({ … })`, whose last expression gives the value, and `__typeof__`
(standardized as `typeof` in C23):

```c
#define SMAX(a, b) __extension__ ({            \
    __typeof__(a) a_ = (a);                    \
    __typeof__(b) b_ = (b);                    \
    a_ > b_ ? a_ : b_; })
```

`__extension__` keeps `-pedantic` from warning about the extension.

**Example 12.11** (a GCC statement-expression MAX).

```text
--- Example 12.11: a GCC statement-expression MAX
SMAX(i++, j) with i=5, j=3 -> 5, and i is now 6
TYPE_NAME(SMAX(1, 2.0)) = double
```

One evaluation, any type; the Linux kernel's `max()` is built this way.
The costs are portability (MSVC rejects it) and name capture:
`SMAX(a_, x)` declares an inner `a_` initialized from itself.

| Form | Evaluates args | Any type | Type-checked | Portable |
|---|---|---|---|---|
| `MAX` macro | once or twice | yes | no | yes |
| `static inline` function | once | one type | yes | C99 |
| `_Generic` + functions | once | listed types | yes | C11 |
| statement expression | once | yes | partly | GCC/Clang |

New code should default to inline functions, and `_Generic` when several
types are really needed. Macros keep the jobs only they can do:
stringizing with `#`, token pasting with `##`, `__FILE__` and `__LINE__`
(which `book_check.h`'s `CHECK` uses), conditional compilation and
include guards.

#### Exercises

**Exercise 12.10.** What does `GMAX(1u, 2)` do, and how would you extend
`GMAX` to handle it?

<details><summary>Answer</summary>

`1u + 2` is `unsigned int`, which has no association and there is no
`default`, so compilation fails (C11 §6.5.1.1p2). Add `unsigned: max_unsigned`.
Do not add `default: max_long`, which would quietly accept pointers and
mixed signedness.

</details>

**Exercise 12.11.** Using GCC builtins, write an `ARRAY_LEN` that fails
to compile when given a pointer.

<details><summary>Answer</summary>

An array's type differs from the type of `&a[0]`; a pointer's does not:

```c
#define ARRAY_LEN_SAFE(a)                                                  \
    (sizeof(a) / sizeof((a)[0])                                            \
     + 0 * sizeof(struct { _Static_assert(                                 \
           !__builtin_types_compatible_p(__typeof__(a), __typeof__(&(a)[0])), \
           "ARRAY_LEN of a pointer"); int dummy; }))
```

The Linux kernel's `ARRAY_SIZE` uses the same test.

</details>

**Exercise 12.12.** Write `SUM3(a, b, c)` that calls `sum_doubles` with
each argument converted to `double`, and rejects at compile time any
argument that is not `int`, `float` or `double`.

<details><summary>Answer</summary>

```c
#define AS_DOUBLE(x) _Generic((x), double: (x), float: (double)(x), int: (double)(x))
#define SUM3(a, b, c) sum_doubles(3, AS_DOUBLE(a), AS_DOUBLE(b), AS_DOUBLE(c))
```

With no `default`, any other type has no association and fails to
compile. An `int`, which would otherwise arrive as an `int` and be read as
a `double` (undefined), is converted first.

</details>

## 12.3 State and Errors

Where does a function keep information between calls, and how does it
tell its caller that something failed? Languages with objects and
exceptions have machinery for both. C has storage classes and
conventions, and the conventions are only as reliable as the programmer.

### 12.3.1 Storage Duration and `static`

Every object has a *storage duration* (C11 §6.2.4). *Automatic* objects, the
local variables, live from entry to their block until exit: the plates
pushed and popped on the stack of
[§2.2.2](02-functions.md#222-the-call-stack). *Allocated* objects live
from `malloc` to `free`. *Static* objects live for the whole program, and
`_Thread_local` objects as long as their thread. The keyword `static` is
overloaded: inside a function it gives static storage duration; at file
scope it gives *internal linkage*, making a name private to its
translation unit (its `.c` file after preprocessing).

#### Static Local Variables

A `static` local is initialized once, before the program starts
(C11 §5.1.2p1), and keeps its value between calls, which is why its
initializer must be a constant (§6.7.9p4). The course's `next_id`:

```c
static int next_id(void)
{
    static int counter = 0;
    return ++counter;
}
```

A hotel room makes the analogy: the luggage rack (automatic variables) is
cleared at every checkout, while the room safe (a static local) keeps its
contents for the next guest, and only the room knows the combination.

**Example 12.12** (a static local keeps its value).

```c
int id1 = next_id();
int id2 = next_id();
int id3 = next_id();
```

```text
--- Example 12.12: a static local keeps its value
next_id() three times: 1, 2, 3
```

The calls are separate statements for a reason the course's
`demo_static_and_macros` gives. In
`printf("%d, %d, %d\n", next_id(), next_id(), next_id())` the order of
evaluation of the arguments is *unspecified* (C11 §6.5p3, §6.5.2.2p10;
[§2.1.3](02-functions.md#213-evaluation-order-at-a-call)); GCC
on x86-64 goes right to left and prints `3, 2, 1`. This is not undefined,
since function calls do not interleave (they are *indeterminately
sequenced*), but the output depends on the compiler.

Every function in `main.c` is `static`, so how does `ch12.c` call
`next_id`? It includes the course's source, as `theory_examples.c` does:

```c
#define main course_main
#include "../../main.c"
#undef main
```

`main.c`'s text becomes part of `ch12.c`'s translation unit, so its
internal names are visible, and the `#define` renames its `main`. This is
the standard way to unit-test static functions. It also means there is
one `counter` in the program: had the course's `main` run first, the ids
here would start later. Compared with a global, a static local has the
same lifetime but a smaller *scope*, so no other function can corrupt
it. Compared with a Python closure it is crude: there is exactly one
counter, and [§12.4.2](#1242-callbacks-with-context) shows the flexible alternative, a context pointer.
Static objects without an initializer start at zero, `0.0` or null
(C11 §6.7.9p10); on Linux they live in the zero-filled `.bss` section.

#### Static Buffers and Reentrancy

A function is *reentrant* if it still works when called again before an
earlier call's result is finished with, from another thread or just from
a second call. Static state breaks this. Several old library functions
return pointers into static buffers (`strerror`, `asctime`,
`localtime`), and `strtok` keeps a hidden static position between calls
while returning pointers into the caller's own string.

**Example 12.13** (one static buffer, two callers).

```c
static const char *fmt_celsius(double c)
{
    static char buf[32];          /* one buffer, shared by every call */
    snprintf(buf, sizeof buf, "%.1f C", c);
    return buf;
}

const char *morning = fmt_celsius(12.5);
const char *noon = fmt_celsius(21.0);
```

```text
--- Example 12.13: one static buffer, two callers
morning = "21.0 C", noon = "21.0 C", same buffer: yes
```

The pointer does not dangle, unlike a pointer to a local array
([§5.1.3](05-pointers.md#513-null-invalid-pointers-and-pointers-to-pointers)), because the buffer outlives the call. But both pointers share 32
bytes, and the second call overwrote the morning's value. Two threads
calling it at once would be worse: unsynchronized writes to one object
are a *data race*, undefined behaviour (C11 §5.1.2.4p25), and `next_id`'s
`++counter` has the same problem. There are three fixes. The caller can
supply the buffer, as `snprintf` and the POSIX `_r` ("reentrant")
functions such as `strerror_r` do. The buffer can be `_Thread_local`
(§6.7.1), one per thread, which fixes threads but not two calls in a row.
A counter can be `_Atomic int` (§6.7.2.4), making `++` indivisible.

#### Exercises

**Exercise 12.13.** Two threads each call `next_id()` 1,000 times. What
can the final counter be, and what change makes it exactly 2000?

<details><summary>Answer</summary>

The program has a data race, so the standard allows anything. In
practice `++counter` is load, add, store; two threads can load the same
value and lose an increment, so the result is usually 2000 but can be
less. `static _Atomic int counter` (from `<stdatomic.h>`) makes it exactly
2000. `_Thread_local` would instead give each thread its own 1 … 1000.

</details>

**Exercise 12.14.** After the three calls of Example 12.12, a program
runs `printf("%d %d %d\n", next_id(), next_id(), next_id());`. Which
outputs does the standard permit, and which does GCC produce?

<details><summary>Answer</summary>

The calls return 4, 5 and 6 in the order they are made, and the order is
unspecified, so any of the 3! = 6 permutations may appear. GCC on x86-64
evaluates right to left, giving the last argument 4: `6 5 4`.

</details>

**Exercise 12.15.** Make `fmt_celsius` reentrant, so that both
temperatures of Example 12.13 survive.

<details><summary>Answer</summary>

Let the caller own the buffer and report truncation:

```c
static bool fmt_celsius_r(double c, char *buf, size_t cap)
{
    int n = snprintf(buf, cap, "%.1f C", c);
    return n >= 0 && (size_t)n < cap;
}
char morning[32], noon[32];
fmt_celsius_r(12.5, morning, sizeof morning);
fmt_celsius_r(21.0, noon, sizeof noon);
```

</details>

### 12.3.2 Error Handling Without Exceptions

C has no exceptions. A function that can fail must say so through its
ordinary interface, and the caller must look. Three conventions dominate.

#### Status Codes and Out-Parameters

When every value of the result type is a legitimate answer, none is left
to signal an error: any `int` can be a quotient. The course's
`safe_divide` returns *whether* it worked and delivers the quotient
through a pointer:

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

The refusals guard the two undefined cases of `/`: division by zero
(C11 §6.5.5p5) and a quotient that is not representable (§6.5.5p6), which
with 32-bit `int` happens only for `INT_MIN / -1` = 2³¹, one more than
`INT_MAX`. On x86-64 both raise `SIGFPE` and kill the process.

**Example 12.14** (status code plus out-parameter).

```text
--- Example 12.14: status code plus out-parameter
safe_divide(10, 3) -> ok, 3
safe_divide(-7, 2) -> ok, -3
safe_divide(10, 0) -> refused
safe_divide(-2147483648, -1) -> refused
safe_divide(-2147483648, 1) -> ok, -2147483648
```

−7 / 2 is −3, not −4: C11 truncates toward zero (§6.5.5p6,
[§1.3.1](01-fundamentals.md#131-arithmetic-logical-and-relational-operators)), and `%` takes
the dividend's sign so that `(a/b)*b + a%b == a`, giving −7 % 2 = −1; the
program asserts the identity. Python's `//` rounds toward minus infinity
and gives −4. After a refusal `result` is untouched and must not be read,
a rule only convention enforces; `__attribute__((warn_unused_result))`,
`[[nodiscard]]` in C23, at least makes ignoring the `bool` a warning.

#### `errno` and `strerror`

The C library uses a second convention: a failing function returns a
special value (`NULL`, `EOF`, −1) and stores the reason in `errno`
(C11 §7.5), an `int` lvalue that is per thread. Two rules (§7.5p3) govern it:
no library function sets `errno` to zero, and a function may set it
nonzero even when it succeeds. So `errno` means something only right
after a call that reported failure, and when the return value cannot
report failure the caller must zero `errno` before the call.

**Example 12.15** (errno says why).

```c
errno = 0;
long big = strtol("99999999999999999999", &end, 10);
```

```text
--- Example 12.15: errno says why
fopen: NULL, errno = 2 (No such file or directory)
strtol("99999999999999999999") = 9223372036854775807, errno = 34 (Numerical result out of range)
strtol("12345") = 12345, errno = 0
```

`fopen` signals failure with `NULL`; `errno` adds `ENOENT`. `strtol`
cannot signal overflow through its value, since `LONG_MAX` =
2⁶³ − 1 = 9,223,372,036,854,775,807 is also a valid result; it returns
`LONG_MAX` and sets `ERANGE` (C11 §7.22.1.4p8), and only the preceding
`errno = 0` makes the test meaningful. The numbers 2 and 34 and the texts
are Linux's and glibc's: C defines only `EDOM`, `EILSEQ` and `ERANGE`,
POSIX the rest. Compare with the names and print with `strerror`.

#### Cleanup with `goto` and Error Enums

A function that acquires several resources must release them on every
exit, including each early failure. The idiom of the Linux kernel and
most C libraries is a single *cleanup label*: every failure jumps forward
to it, and the code there releases what was acquired, in reverse order,
as in [§7.2.1](07-dynamic-memory.md#721-ownership). Think of a climber's rope: from whatever height you fall, you fall back
onto the same rope, clipped through every point placed so far.

**Example 12.16** (one exit path releases everything). `run_pipeline`
acquires an array, a temporary file and a line buffer, writes five
numbers, reads them back and sums them. `fail_at` injects a failure at
step 1 to 4 (*fault injection*), and `g_live` counts resources held.

```c
typedef enum { PIPE_OK, PIPE_NOMEM, PIPE_IO, PIPE_PARSE } PipeStatus;

static PipeStatus run_pipeline(int fail_at, long *out)
{
    PipeStatus st = PIPE_OK;
    int *nums = NULL;
    FILE *f = NULL;
    char *line = NULL;

    nums = (fail_at == 1) ? NULL : malloc(5 * sizeof *nums);
    if (nums == NULL) { st = PIPE_NOMEM; goto done; }
    ...                                /* likewise f = tmpfile(), line = malloc(32) */
done:
    if (line) { free(line); g_live--; }
    if (f)    { fclose(f);  g_live--; }
    if (nums) { free(nums); g_live--; }
    return st;
}
```

```text
--- Example 12.16: one exit path releases everything
fail_at=0: ok            sum=165 live resources after return: 0
fail_at=1: out of memory sum=-1  live resources after return: 0
fail_at=2: I/O error     sum=-1  live resources after return: 0
fail_at=3: out of memory sum=-1  live resources after return: 0
fail_at=4: parse error   sum=-1  live resources after return: 0
```

Success gives 11 + 22 + 33 + 44 + 55 = 165. Each failure returns its own
status, leaves `*out` alone, and releases exactly what it acquired;
LeakSanitizer would fail the run otherwise. Every resource starts as
`NULL` so the cleanup can tell what was acquired, `free(NULL)` does
nothing (C11 §7.22.3.3p2), and the status is an `enum` with a table of names
for messages.

| Convention | Failure signalled by | Reason in | Used by |
|---|---|---|---|
| status + out-parameter | return value | status code | `safe_divide`, pthreads |
| special value + `errno` | `NULL`, `EOF`, −1 | `errno` | C library, POSIX |
| cleanup label | (inside a function) | local status | kernels, libraries |

#### Exercises

**Exercise 12.16.** Write `safe_modulo`, and evaluate `7 / -2`, `7 % -2`,
`-7 / 2` and `-7 % 2`.

<details><summary>Answer</summary>

C11 §6.5.5p6 makes *both* `a/b` and `a%b` undefined when `a/b` is not
representable, so `INT_MIN % -1` must be refused although its value
would be 0. The guard is `if (b == 0 || (a == INT_MIN && b == -1)) return
false;`. Truncation toward zero gives −3, 1, −3 and −1: the remainder has
the dividend's sign. Checked in the program.

</details>

**Exercise 12.17.** Find the bug:
`FILE *f = fopen(path, "r"); if (errno != 0) { perror("fopen"); return false; }`

<details><summary>Answer</summary>

It tests `errno` instead of the return value. `errno` may be stale from an
earlier failure, or set by a successful `fopen` (C11 §7.5p3), so the code can
report a failure that did not happen and leak the open `FILE`. Test
`f == NULL`.

</details>

**Exercise 12.18.** Add a fourth resource, a second buffer acquired after
`line`, to `run_pipeline`. Where do its parts go, and why does release
order matter in general?

<details><summary>Answer</summary>

Declare it `NULL` at the top, acquire and check it after `line` with
`goto done` on failure, and release it first under `done:`. Reverse order
matters when resources depend on each other: a buffer given to a stream
with `setvbuf` must outlive the `fclose`. Independent `malloc` blocks may
be freed in any order.

</details>

## 12.4 Generic Code with `void *`

A *generic* function works for many types. C++ gets this from templates,
which stamp out one copy per type; Python from dynamic typing, where
every value carries its type. C has `void *`, a pointer that can hold the
address of any object, and the fact that every object is a sequence of
bytes. Together they give *type erasure*: generic code handles addresses
and sizes, and only the caller knows what the bytes mean.

### 12.4.1 Type Erasure with `void *` and `memcpy`

#### Swapping Bytes: `generic_swap`

A `void *` converts to and from any object pointer type without a cast
or loss (C11 §6.3.2.3p1). It cannot be dereferenced, and ISO C forbids
arithmetic on it, since `void` has no size (GCC allows it as an
extension; `-pedantic` warns). Generic code therefore works through
`unsigned char *`, which may access any object byte by byte (§6.2.6.1p4,
§6.5p7), or through `memcpy`. The course's `generic_swap`:

```c
static void generic_swap(void *a, void *b, size_t size)
{
    unsigned char tmp[64];
    if (size > sizeof tmp) {
        fprintf(stderr, "generic_swap: object too large (%zu bytes)\n", size);
        exit(EXIT_FAILURE);
    }
    memcpy(tmp, a, size);
    memcpy(a, b, size);
    memcpy(b, tmp, size);
}
```

It is a removal company moving sealed boxes: it needs the two addresses
and the size of the load, never the contents.

**Example 12.17** (generic_swap on three types).

```text
--- Example 12.17: generic_swap on three types
ints    : a=2 b=1
doubles : da=2.5 db=1.5
Students: s1=Brian s2=Ada (sizeof(Student) = 48)
```

The course's `Student`
([§6.2.2](06-structs-enums-unions.md#622-the-layout-rules)) holds `char name[32]`, `int id` and
`double gpa`: 32 + 4 bytes, 4 bytes of padding so that `gpa` sits at
offset 40, a multiple of the 8-byte alignment of `double`, then 8, for 48
on our platform. The program checks the size and `offsetof`. The 64-byte
limit is a teaching simplification; production swaps, like the one
inside glibc's `qsort`, work in chunks (Exercise 12.20).

#### A Generic Algorithm: Insertion Sort for Any Type

`qsort`
([§9.4.1](09-algorithms.md#941-qsort-and-the-comparator-contract)) needs four facts: where the array starts, how many
elements, how big each one is, and how to compare two. The first three
locate element `i` at `(char *)base + i * size`; the comparator supplies
the only knowledge of the type. The course's comparator returns
`(x > y) - (x < y)`, which cannot overflow, unlike `x - y`.

**Example 12.18** (a generic insertion sort). The insertion sort of
[§9.2.2](09-algorithms.md#922-insertion-sort-and-inversions), rewritten on bytes:

```c
static void isort_generic(void *base, size_t n, size_t size,
                          int (*cmp)(const void *, const void *))
{
    unsigned char *b = base;
    for (size_t i = 1; i < n; i++)
        for (size_t j = i; j > 0 && cmp(b + (j - 1) * size, b + j * size) > 0; j--)
            generic_swap(b + (j - 1) * size, b + j * size, size);
}
```

```text
--- Example 12.18: a generic insertion sort
isort_generic: [-100, -7, 0, 3, 8, 19, 19, 42]  (21 comparisons)
by GPA, best first: Dana(3.95) Ada(3.90) Chen(3.70) Brian(3.10)
inversions in the input: 16
```

One function sorts eight `int`s (checked against `qsort`) and four
`Student`s by descending GPA. The count checks the algorithm. An
*inversion* is a pair in the wrong order, and each neighbour swap removes
one, so there are 16 swaps. Every comparison either swaps or ends an
insertion, except that an element reaching the front stops without a
final, failing comparison. With 7 insertions, two of which (−7 and −100) reach the front,
the count is 16 + 7 − 2 = 21. The comparisons are counted by a wrapper
around `compare_ints_asc`, a small decorator ([§12.5.3](#1253-long-runs-and-the-cost-of-a-step)).

Generic code has a speed cost: each comparison is an indirect call the
compiler cannot inline, and each swap three `memcpy`s of a run-time size.
That is why C++'s `std::sort`, specialized per type, usually beats
`qsort` on integers.

#### What `void *` Gives Up

Type erasure erases the type checking too. Any object pointer is accepted
as `void *`, any number as a size. If they disagree, the code compiles,
runs and is wrong.

**Example 12.19** (the wrong size compiles and runs).

```c
double a = 3.14159, b = 2.71828;
generic_swap(&a, &b, sizeof(int));    /* bug: should be sizeof a */
```

```text
--- Example 12.19: the wrong size compiles and runs
after generic_swap(&a, &b, sizeof(int)): a = 3.141589326171875, b = 2.7182806738281249
bits: a was 0x400921F9F01B866E, now 0x400921F995AAF790
```

Only 4 of the 8 bytes moved. x86-64 is little-endian, so the first bytes
in memory are the *least* significant, and the low halves of the bit
patterns traded places. The sign, exponent and top 20 significand bits
are intact, so each value is off by a relative 2 × 10⁻⁷, and printed with
`%g`'s six digits both still read 3.14159 and 2.71828. The program
rebuilds the expected bits with integer masks and checks them. Nothing is
undefined, since every bit pattern is some `double`, so no sanitizer can
help. Three habits limit the damage: take sizes from the object
(`sizeof *p`, `sizeof a`), keep pointer, count and size together, and wrap
generic code in a typed function at the boundary.

#### Exercises

**Exercise 12.19.** How many comparisons does `isort_generic` make on a
sorted array of 8 elements, and on `{8, 7, …, 1}`?

<details><summary>Answer</summary>

Sorted: no inversions, one comparison per insertion, 7. Reversed:
8·7/2 = 28 inversions, and all 7 elements reach the front, so
28 + 7 − 7 = 28. Both checked in the program.

</details>

**Exercise 12.20.** Rewrite `generic_swap` to handle any size without
`exit`, keeping a 64-byte buffer.

<details><summary>Answer</summary>

Swap in chunks: while `size > 0`, let `n` be the smaller of `size` and 64,
do the three `memcpy`s on `n` bytes, then advance both `unsigned char`
pointers by `n` and subtract `n` from `size`. The objects must not
overlap, as for `memcpy`.

</details>

**Exercise 12.21.** What is wrong with the comparator
`return *(const int *)a - *(const int *)b;`?

<details><summary>Answer</summary>

The subtraction overflows when the operands have opposite signs and the
difference leaves the `int` range, which is undefined (C11 §6.5p5). `INT_MIN - 1` typically wraps to `INT_MAX`, a positive
result, so `INT_MIN` sorts after 1. Use `(x > y) - (x < y)`.

</details>

### 12.4.2 Callbacks with Context

A comparator is a *callback*: a function the caller supplies and the
library calls back. It turns an algorithm into a skeleton with a hole the
caller fills. One more ingredient makes the pattern general: a way to
give the callback data of its own.

#### Function Pointers as Parameters: `for_each_int`

```c
static void for_each_int(int *arr, size_t len,
                         void (*fn)(int *element, void *context), void *context)
{
    for (size_t i = 0; i < len; i++) {
        fn(&arr[i], context);
    }
}

static void scale_element(int *element, void *context)
{
    int factor = *(int *)context;
    *element *= factor;
}
```

`fn` is a pointer to a function taking `int *` and `void *`
([§5.4.1](05-pointers.md#541-functions-as-values)).
`context` is an opaque pointer that `for_each_int` passes through without
looking; only the callback knows what it points to. `scale_element`
reads its factor through it, and `accumulate_element` adds into a `long`
through it.

**Example 12.20** (for_each_int with a context pointer). Scale by 10, sum,
then count the elements above a threshold with a struct context:

```c
typedef struct { int threshold; size_t count; long sum; } AboveCtx;

static void tally_above(int *element, void *context)
{
    AboveCtx *c = context;
    if (*element > c->threshold) {
        c->count++;
        c->sum += *element;
    }
}
```

```text
--- Example 12.20: for_each_int with a context pointer
scale x10  : [10, 20, 30, 40]
accumulate : total = 100
tally_above(threshold 15): count = 3, sum = 90
```

`[1, 2, 3, 4]` scaled by 10 sums to 100, and the three elements above 15
sum to 20 + 30 + 40 = 90. `AboveCtx *c = context;` needs no cast: `void *` converts implicitly in
C, unlike C++.

#### Context Structs as Hand-Made Closures

In Python, `lambda e: e > threshold` captures `threshold`; code plus
captured variables is a *closure*. C has none, and the pair (function
pointer, context pointer) is a closure taken apart: the caller packs the
captured variables into a struct, the callback unpacks them. Without the
context, the data would have to live in a global, which fails as soon as
two uses overlap: two threads, or a callback that itself calls
`for_each_int`. It is the reentrancy lesson of [§12.3.1](#1231-storage-duration-and-static) again. Standard
`qsort` lacks a context parameter; glibc and BSD each added a `qsort_r`
with the comparator's arguments in *different* orders, C11's optional
Annex K added `qsort_s`, and POSIX.1-2024 adopted the glibc form.

**Example 12.21** (a generic reduce over structs). Both halves of this sub
chapter at once: elements of any size, a context of any type.

```c
static void reduce_generic(const void *base, size_t n, size_t size,
                           void (*fn)(const void *elem, void *acc), void *acc)
{
    const unsigned char *b = base;
    for (size_t i = 0; i < n; i++) fn(b + i * size, acc);
}
static void add_gpa(const void *elem, void *acc) { *(double *)acc += ((const Student *)elem)->gpa; }
```

```text
--- Example 12.21: a generic reduce over structs
mean GPA = 3.6625, largest id = 7
```

(3.9 + 3.1 + 3.7 + 3.95)/4 = 3.6625, and a second callback, `max_id`,
finds the largest of the ids 1, 2, 7, 4. Note where the type safety went:
`add_gpa` *assumes* a `Student` and a `double`. Pass it `&best_id` and it
writes a `double` into an `int`, undefined behaviour the compiler cannot
see. The next sub chapter wins some checking back by bundling functions
with the data they belong to.

#### Exercises

**Exercise 12.22.** With `for_each_int` and one new callback, count the
even elements and record the index of the first. What goes in the
context?

<details><summary>Answer</summary>

The callback sees only the element, so it must count calls itself: a
context `{ size_t calls, evens; long first_even; }` initialized to
`{ 0, 0, -1 }`, where the callback records `calls` as `first_even` at the
first even element, increments `evens` for each, and increments `calls`
every time. Alternatively store the array's base and compute `e - arr`.

</details>

**Exercise 12.23.** glibc's comparator for `qsort_r` is
`int (*)(const void *, const void *, void *)` with the context last; BSD's
was `int (*)(void *, const void *, const void *)` with the context first,
and the context argument of `qsort_r` itself also moves. What happens to
code written for one and built against the other?

<details><summary>Answer</summary>

With a prototype in scope the call fails to compile, which is the good
case. If someone casts the comparator to silence the error, it receives
the context where it expects an element, and the sort reads garbage
(undefined). Portable code wraps both in `#ifdef`s or carries its own
sort with a context parameter.

</details>

**Exercise 12.24.** Rewrite `scale_element` to take its factor from a
global `g_factor`, and give a call sequence where it goes wrong.

<details><summary>Answer</summary>

`*e *= g_factor;`. A second thread setting `g_factor = 3` midway through
the first thread's array scales the rest of that array by 3 (and is a data
race). So does a callback that sets `g_factor` and calls `for_each_int`
from inside another `for_each_int`. With a context, each call carries its
own factor.

</details>

## 12.5 Interfaces as Structs of Function Pointers

C has no classes, yet the Linux kernel reads disks, pipes and sockets
through one `read`, SQLite runs on every operating system through one
file layer, and CPython adds integers, floats and user objects with one
`+`. All three use the same technique: an *interface* is a struct of
function pointers, an *implementation* fills one in, and client code calls
through the pointers without knowing which implementation it holds. This
is *runtime polymorphism*. The sub chapter builds it with the example of
`theory_examples.c`: physical systems and time integrators, swapped
freely behind one simulation loop.

### 12.5.1 Vtables in C

#### An Interface and Its Implementations

The interface `System` describes a mechanical system with coordinate `x`
and velocity `v` that reports its acceleration `a(x)` and energy
`E(x, v)`:

```c
typedef struct System System;
typedef struct {                       /* the vtable: one per implementation */
    const char *name;
    double (*accel)(const System *self, double x);
    double (*energy)(const System *self, double x, double v);
} SystemVtbl;
struct System { const SystemVtbl *vt; };   /* the interface: a vtable pointer */
```

`SystemVtbl` is a *virtual method table* (*vtable*), a dispatch table
like those of [§5.4.2](05-pointers.md#542-dispatch-tables-and-type-safety): the list
of operations every system provides. `System` holds only a pointer to one.
Each operation takes `self`, the object it acts on, like Python's `self`
or C++'s `this`. An implementation is a struct whose *first member* is a
`System`, plus one `static const` vtable:

```c
typedef struct { System base; double omega2; } Harmonic;
typedef struct { System base; double g_over_l; } Pendulum;

static double harmonic_accel(const System *self, double x)
{
    const Harmonic *h = (const Harmonic *)self;   /* legal: base is the first member */
    return -h->omega2 * x;
}
static const SystemVtbl HARMONIC_VT = { "harmonic", harmonic_accel, harmonic_energy };

Harmonic sho = { { &HARMONIC_VT }, 1.0 };
Pendulum pend = { { &PENDULUM_VT }, 1.0 };
```

The oscillator has `a = −ω²x`, `E = v²/2 + ω²x²/2`; the pendulum
`a = −(g/l) sin x`, `E = v²/2 + (g/l)(1 − cos x)`. A client holding
`const System *s` calls `s->vt->accel(s, x)`: it follows the object's
vtable pointer, picks the slot, and calls whatever is there. Which
function runs is decided at run time, *dynamic dispatch*. Think of a
universal remote: the buttons are the same for every device, and each
device decides what "volume up" means.

**Example 12.22** (dispatch through the vtable). One loop over
`const System *systems[] = { &sho.base, &pend.base }`:

```text
--- Example 12.22: dispatch through the vtable
harmonic accel(0) = -0.000000  accel(1) = -1.000000  energy(1, 0) = 0.500000  energy(0, 0) = 0.0
pendulum accel(0) = -0.000000  accel(1) = -0.841471  energy(1, 0) = 0.459698  energy(0, 0) = 0.0
```

Both systems rest at the origin with zero force and energy. At `x = 1` the
pendulum's force is −sin 1 = −0.841471 and its energy 1 − cos 1 =
0.459698, both below the oscillator's because `sin x < x`. (`-0.000000` is
IEEE negative zero, `−1 × 0.0`, equal to zero; see
[§1.2.3](01-fundamentals.md#123-floating-point-types).) The loop
never names `Harmonic` or `Pendulum`, so a system added tomorrow runs
through it unchanged.

#### Why the Downcast Is Legal, and `container_of`

`harmonic_accel` converts a `const System *` to a `const Harmonic *`, a
*downcast*. Treating an object as another type is normally forbidden (the
aliasing rule C11 §6.5p7, see
[§6.4.2](06-structs-enums-unions.md#642-effective-type-and-strict-aliasing)),
but §6.7.2.1p15 makes this one legal:
"A pointer to a structure object, suitably converted, points to its
initial member … and vice versa. There may be unnamed padding within a
structure object, but not at its beginning." The `System` and the
`Harmonic` start at the same address. Putting `base` first is C's
*single inheritance*: a `Harmonic` *is a* `System`, plus more.

When the interface is not the first member, for instance because a struct
implements two interfaces, the Linux kernel's `container_of`, met in
[§8.3.3](08-data-structures.md#833-what-production-code-does), subtracts the
member's `offsetof` (C11 §7.19p3) from its address:

```c
#define const_container_of(ptr, type, member) \
    ((const type *)(const void *)((const char *)(ptr) - offsetof(type, member)))

typedef struct { double g_over_l; System base; } Pendulum2;
static double pendulum2_accel(const System *self, double x)
{
    const Pendulum2 *p = const_container_of(self, Pendulum2, base);
    return -p->g_over_l * sin(x);
}
```

A character pointer may address every byte of an object (C11 §6.3.2.3p7), so
stepping back from the member to the start of the enclosing struct stays
inside one object. That is the reading GCC, Clang and the kernel rely on,
although the standard's pointer-arithmetic wording, phrased for arrays, is
less explicit than one would like.

**Example 12.23** (first member, and container_of).

```text
--- Example 12.23: first member, and container_of
(void *)&sho == (void *)&sho.base: yes
offsetof(Pendulum2, base) = 8, container_of recovers &p2: yes
pendulum2 accel(1) = -0.841471, same as pendulum: yes
```

The first line is C11 §6.7.2.1p15 made visible. In `Pendulum2` the `System`
follows one `double`, at offset 8, and `const_container_of` steps back 8
bytes. The program also checks that 2000-step simulations of the two
pendulum layouts agree bit for bit.

#### Vtables in Memory and in Real Systems

One vtable per implementation is shared by all its objects, and each
object carries only a pointer. Being `static const`, the tables go into
the read-only section `.rodata`.

**Example 12.24** (what an object and a vtable cost).

```text
--- Example 12.24: what an object and a vtable cost
sizeof(System) = 8, sizeof(Harmonic) = 16, sizeof(SystemVtbl) = 24
1000 Harmonic objects: 16000 bytes + one 24-byte vtable = 16024 bytes
pointers copied into each object instead: 32 bytes each, 32000 in all
```

With 8-byte pointers (LP64), `Harmonic` is 8 + 8 bytes, and the
three-pointer vtable is paid once. Copying the pointers into every object
would double the size. The price of the vtable is one extra load per
call, table pointer then function pointer, which branch predictors handle
well when the same object is used repeatedly. Read-only tables are also a
security measure: an attacker with a heap overflow can redirect an
object's vtable pointer but cannot rewrite the tables themselves. C++
compilers lay out their vtables the same way.

| System | Interface struct | Example slots |
|---|---|---|
| Linux kernel | `struct file_operations` | `read`, `write`, `open`, `release` |
| SQLite | `sqlite3_io_methods` | `xRead`, `xWrite`, `xClose` |
| CPython | `PyTypeObject` slots | `tp_repr`, `tp_hash`, `tp_as_number` |
| this chapter | `SystemVtbl`, `IntegratorVtbl` | `accel`, `energy`, `step` |

#### Exercises

**Exercise 12.25.** In `Pendulum2` the `System` is the second member. Why
is the plain cast `(const Pendulum2 *)self` wrong there?

<details><summary>Answer</summary>

`self` points to `base`, at offset 8. The plain cast treats that address
as the start of the struct, so `p->g_over_l` reads `base`'s vtable
pointer as a `double`: undefined behaviour and a nonsense force.
`container_of` subtracts `offsetof(Pendulum2, base)` = 8 and recovers the
true start, as Example 12.23 checks.

</details>

**Exercise 12.26.** Add a `destroy` slot to `SystemVtbl` for
implementations that own heap memory. Who calls it, and how does the
client stay unaware of the concrete type?

<details><summary>Answer</summary>

A constructor such as `System *table_system_new(size_t n)` allocates the
derived struct and its scratch memory, sets the vtable and returns
`&obj->base`. The owner calls `s->vt->destroy(s)` when done; the
implementation converts back to its own type and frees both. The client
sees only `System *` in both directions: the ownership rule of [§7.2.1](07-dynamic-memory.md#721-ownership)
through an interface. Static objects like `sho` get a `destroy` that does
nothing.

</details>

**Exercise 12.27.** Add the quartic oscillator `U(x) = x⁴/4`. Which lines
of the client loop change?

<details><summary>Answer</summary>

`typedef struct { System base; } Quartic;` with
`quartic_accel` returning `-x * x * x` (`a = −dU/dx`), `quartic_energy`
returning `0.5 * v * v + 0.25 * x * x * x * x`, a vtable
`QUARTIC_VT`, and an object `{ { &QUARTIC_VT } }`. The loop is unchanged;
only `systems[]` gains `&q.base`.

</details>

### 12.5.2 Integrators Behind One Interface

The second interface is the time-stepping scheme, which advances
`(x, v)` by a step `h` using only the system's `accel`.

#### The Integrator Interface and the Client

```c
typedef struct Integrator Integrator;
typedef struct {
    const char *name;
    bool symplectic;
    void (*step)(const Integrator *self, const System *sys, double *x, double *v, double h);
} IntegratorVtbl;
struct Integrator { const IntegratorVtbl *vt; };

#define ACC(sys, x) ((sys)->vt->accel((sys), (x)))

static void euler_step(const Integrator *self, const System *sys, double *x, double *v, double h)
{
    (void)self;
    double a = ACC(sys, *x);
    *x += h * *v;
    *v += h * a;
}
static void symplectic_euler_step(const Integrator *self, const System *sys, double *x, double *v, double h)
{
    (void)self;
    *v += h * ACC(sys, *x);       /* kick with the old position ... */
    *x += h * *v;                 /* ... drift with the NEW velocity */
}
static void verlet_step(const Integrator *self, const System *sys, double *x, double *v, double h)
{
    (void)self;
    *v += 0.5 * h * ACC(sys, *x); /* kick-drift-kick (velocity Verlet) */
    *x += h * *v;
    *v += 0.5 * h * ACC(sys, *x);
}
```

The fourth, `rk4_step`, is classical fourth-order Runge–Kutta with four
`accel` calls. `(void)self` silences the unused-parameter warning; these
integrators have no data, but the interface allows for ones that do.
`ACC` names `sys` twice, safe by [§12.2.1](#1221-macro-expansion-and-its-pitfalls) only because callers pass plain
variables.

The client `simulate` is written once against both interfaces. It wraps
the system in a *decorator*, an object that implements `System` by
forwarding to another `System` and counting the calls:

```c
typedef struct { System base; const System *inner; long calls; } CountingSystem;

static double counting_accel(const System *self, double x)
{
    CountingSystem *c = (CountingSystem *)self;   /* the object itself is not const */
    c->calls++;
    return c->inner->vt->accel(c->inner, x);
}

static SimResult simulate(const Integrator *in, const System *sys, double x, double v,
                          double h, long steps)
{
    CountingSystem counter = { { &COUNTING_VT }, sys, 0 };
    const System *s = &counter.base;
    double e0 = s->vt->energy(s, x, v), max_rel = 0;
    for (long i = 0; i < steps; i++) {
        in->vt->step(in, s, &x, &v, h);
        max_rel = fmax(max_rel, fabs(s->vt->energy(s, x, v) / e0 - 1));
    }
    SimResult r = { s->vt->energy(s, x, v) / e0 - 1, max_rel, counter.calls };
    return r;
}
```

Casting away `const` in `counting_accel` is defined because `counter` was
not *defined* `const`; modifying an object that was is undefined
(C11 §6.7.3p6). The integrator never learns it is talking to a decorator.

**Example 12.25** (one client, four integrators). Oscillator with `ω = 1`
from `x = 1`, `v = 0`, `h = 0.1`, 1000 steps (`t = 100`, about 16
periods):

```text
--- Example 12.25: one client, four integrators
harmonic oscillator, omega=1, h=0.1, 1000 steps:
  integrator           final dE/E     max |dE/E|  force calls
  explicit Euler     2.095816e+04   2.095816e+04         1000
  symplectic Euler   4.264217e-02   5.263133e-02         1000
  velocity Verlet   -5.521681e-04   2.499991e-03         2000
  RK4               -1.387143e-05   1.387143e-05         4000
```

Euler multiplies the energy by about 21,000. Symplectic Euler, at the
*same* cost of one force per step, stays within about 5%; Verlet within
0.25%; RK4 loses 0.0014% for four forces per step. The decorator's column
reads 1, 1, 2, 4 per step, as the code does. The next topics derive the
other columns from the step functions.

#### Explicit Euler's Exact Energy Growth

With `a = −x`, one Euler step is the linear map
`(x, v) → (x + hv, v − hx)`, and

    (x + hv)² + (v − hx)² = x² + 2hxv + h²v² + v² − 2hxv + h²x² = (1 + h²)(x² + v²).

The cross terms cancel, so *every* step multiplies the energy by exactly
`1 + h²`, and after `n` steps by `(1 + h²)ⁿ`.

**Example 12.26** (explicit Euler's exact energy growth).

```text
--- Example 12.26: explicit Euler's exact energy growth
one step: energy ratio 1.010000000000000 (1 + h^2 = 1.01)
predicted (1+h^2)^n - 1 = 2.095816e+04, measured 2.095816e+04, rel. diff 6.1e-15
```

`1.01¹⁰⁰⁰ − 1 = 20,958`. Prediction and simulation agree to 6 × 10⁻¹⁵,
the rounding level of a thousand steps; the course notes' "10 significant
digits" is the bound the program checks. Since `(1 + h²)ⁿ ≈ e^{nh²} =
e^{ht}` at fixed `t = nh`, a smaller step only slows the exponential
(Exercise 12.28).

#### Determinants, Area and Bounded Error

On the oscillator each integrator's step is linear, a 2 × 2 matrix whose
columns are the images of (1, 0) and (0, 1). Its determinant is the
factor by which one step scales phase-space area. Hamiltonian flows
preserve area (Liouville's theorem), so the determinant measures how
faithfully a method copies that property.

**Example 12.27** (determinants of the one-step maps).
`step_determinant` steps the two unit states through the interface and
forms `x₁v₂ − x₂v₁`:

```text
--- Example 12.27: determinants of the one-step maps
  explicit Euler   det = 1.0100000000000
  symplectic Euler det = 1.0000000000000
  velocity Verlet  det = 1.0000000000000
  RK4              det = 0.9999999861285
  symplectic Euler max |dE/E| 5.263133e-02 vs (h/2)/(1-h/2) = 5.263158e-02
  velocity Verlet  max |dE/E| 2.499991e-03 vs h^2/4         = 2.500000e-03
```

Euler's matrix `[[1, h], [−h, 1]]` has determinant `1 + h²`: it inflates
area with the energy. Symplectic Euler's `[[1 − h², h], [−h, 1]]` has
determinant `1 − h² + h² = 1`, and so does Verlet's. A determinant-1 map
of the plane is *symplectic*. More strongly, each symplectic method
exactly conserves a nearby quadratic quantity, a *shadow Hamiltonian*
`H̃ = H + O(hᵖ)`: `x² + v² − hxv` for symplectic Euler and
`(1 − h²/4)x² + v²` for Verlet (Exercises 12.29 and 12.30). The orbit
stays on that ellipse, and the energy error oscillates in a fixed band
instead of drifting. The form `x² + v² − hxv` has eigenvalues `1 ± h/2`,
so `x² + v²` ranges from `1/(1 + h/2)` to `1/(1 − h/2)` and the largest
error is `(h/2)/(1 − h/2)` = 0.0526316, first order in `h`. On Verlet's
ellipse `x² + v²` lies between `1 − h²/4` and 1, so its largest error is
`h²/4` = 0.0025, second order. The measured 5.263133 × 10⁻² and
2.499991 × 10⁻³ sit just inside, since no step lands exactly on the
extreme point.

#### RK4: Accurate but Not Symplectic

Write the oscillator as `z′ = −iz` with `z = x + iv`. One RK4 step
multiplies `z` by `R(−ih) = 1 − ih − h²/2 + ih³/6 + h⁴/24`, the series of
`e^{−ih}` cut after `h⁴`, and the energy by `|R(−ih)|²`, which equals
`|R(ih)|²` since the two are complex conjugates:

    |R(ih)|² = (1 − h²/2 + h⁴/24)² + (h − h³/6)² = 1 − h⁶/72 + h⁸/576,

since the `h²` and `h⁴` terms cancel. This is the determinant above,
slightly below 1 at every step: RK4 is fourth-order accurate but slightly
*dissipative*, like a pendulum in air.

**Example 12.28** (RK4's slow energy decay).

```text
--- Example 12.28: RK4's slow energy decay
|R(ih)|^2 = 1 - h^6/72 + h^8/576 = 0.999999986128472
predicted |R|^(2n) - 1 = -1.387143e-05, first-order n*h^6/72 = 1.388889e-05
measured final dE/E   = -1.387143e-05
```

To first order the loss is `n·h⁶/72` = 1000 × 10⁻⁶/72 = 1.389 × 10⁻⁵; the
exact power gives −1.387143 × 10⁻⁵, matched by the simulation to every
printed digit. The program also checks that RK4's largest error is its
last: on the oscillator the decay is strictly monotone.

#### Exercises

**Exercise 12.28.** Keep `t = 100` with `h = 0.05` (2000 steps). Predict
Euler's final `dE/E` and compare with `e^{ht} − 1`.

<details><summary>Answer</summary>

`1.0025²⁰⁰⁰ − 1 = 146.49`, against `e⁵ − 1 = 147.41`. Halving `h` cuts the
growth from 21,000 to about 147, but it stays exponential in `t`. Checked
in the program.

</details>

**Exercise 12.29.** Show that symplectic Euler conserves
`Q = x² + v² − hxv` on the oscillator, and give the range of `dE/E` from
(1, 0) with `h = 0.1`.

<details><summary>Answer</summary>

Substitute `v′ = v − hx`, `x′ = x + hv − h²x` into `x′² + v′² − hx′v′`;
all terms with powers of `h` cancel, leaving `x² + v² − hxv`. From (1, 0),
`Q = 1`, and with eigenvalues `1 ± h/2` the range is
[−4.761905 × 10⁻², 5.263158 × 10⁻²]; the final 4.264217 × 10⁻² of
Example 12.25 lies inside. Checked in the program.

</details>

**Exercise 12.30.** Show that velocity Verlet conserves
`(1 − h²/4)x² + v²`, and deduce that from rest its energy never rises.

<details><summary>Answer</summary>

With `v½ = v − (h/2)x`, `x′ = x + hv½`, `v′ = v½ − (h/2)x′`, expansion
gives `(1 − h²/4)x′² + v′² = (1 − h²/4)x² + v²`. From (1, 0) the value is
`1 − h²/4`, so `x² + v² = 1 − h²/4 + (h²/4)x² ≤ 1`: `dE/E` lies in
`[−h²/4, 0]`, and the final −5.521681 × 10⁻⁴ is negative. The program
checks both invariants and that no step raises the energy.

</details>

### 12.5.3 Long Runs and the Cost of a Step

The pendulum is nonlinear, so no closed form predicts its errors. The
interface makes the experiment free: `simulate` runs on it unchanged.

#### A Nonlinear System: the Pendulum at 2.5 rad

Released from rest at 2.5 rad (143°), the pendulum has energy
`1 − cos 2.5 = 1.80` with `g/l = 1`, close to the 2 at which it would
swing over the top. Near that *separatrix* the motion lingers at the top
of each swing and rushes through the bottom.

**Example 12.29** (the pendulum at amplitude 2.5 rad). `h = 0.05`, 20,000
steps:

```text
--- Example 12.29: the pendulum at amplitude 2.5 rad
pendulum, amplitude 2.5 rad, h=0.05, 20000 steps:
  symplectic Euler final dE/E +1.419e-02, max |dE/E| 1.988e-02
  velocity Verlet  final dE/E +6.677e-05, max |dE/E| 4.375e-04
  RK4              final dE/E -1.956e-06, max |dE/E| 1.974e-06
```

The symplectic methods again oscillate within bounds, about 2% and 0.04%.
RK4's error is more than 200 times smaller than Verlet's, and a run that
stopped here would crown it. But its final error is negative and within
1% of its largest: the energy is draining. Here the decay is not strictly
monotone step by step, since a small oscillation rides on it, but the
trend is one-way.

#### Bounded Against Monotone

A bounded error and a growing one must cross. The program doubles the run
four times to see when.

**Example 12.30** (bounded against monotone).

```text
--- Example 12.30: bounded against monotone
   steps     RK4 final dE/E  Verlet max |dE/E|
   20000         -1.956e-06          4.375e-04
   40000         -3.852e-06          4.375e-04
   80000         -7.748e-06          4.375e-04
  160000         -1.550e-05          4.375e-04
  320000         -3.099e-05          4.375e-04
growth over 16x the steps: RK4 15.84x, Verlet 1.00x
RK4 reaches Verlet's bound after about 4.5e+06 steps
```

RK4's error doubles with each doubling, linear in time; Verlet's maximum
does not move. At RK4's rate it reaches Verlet's bound after
20,000 × 4.375 × 10⁻⁴ / 1.956 × 10⁻⁶ ≈ 4.5 million steps, and keeps going.
Molecular dynamics runs 10⁶ to 10⁹ steps and solar-system integrations far
more, which is why those fields use symplectic methods and accept lower
order: over a long run what matters is not the error after one period but
whether it can grow. The course notes' "RK4 drifts monotonically" is exact on
the oscillator and true of the trend here.

#### Decorators and Stateful Integrators

`CountingSystem` measured cost without touching integrators or systems:
the *decorator pattern* of Gamma, Helm, Johnson and Vlissides (1994). The
integrators are their *strategy pattern*, interchangeable algorithms
behind one interface. Force calls dominate real simulations, where one
can mean summing forces over millions of atoms, and the count exposes a
waste: Verlet's second force, at the new `x`, is the first force of the
next step. Production codes cache it, which needs an integrator with
*state*, the reason `step` receives `self`.

**Example 12.31** (counting force evaluations, and caching one).

```c
typedef struct { Integrator base; double x_cached, a_cached; bool valid; } CachedVerlet;
static void cached_verlet_step(const Integrator *self, const System *sys, double *x, double *v, double h)
{
    CachedVerlet *cv = (CachedVerlet *)self;     /* the object itself is not const */
    double a0 = (cv->valid && cv->x_cached == *x) ? cv->a_cached : ACC(sys, *x);
    *v += 0.5 * h * a0;
    *x += h * *v;
    double a1 = ACC(sys, *x);
    *v += 0.5 * h * a1;
    cv->x_cached = *x;
    cv->a_cached = a1;
    cv->valid = true;
}
```

```text
--- Example 12.31: counting force evaluations, and caching one
velocity Verlet : 2000 force calls, final dE/E -5.521681e-04
cached Verlet   : 1001 force calls, final dE/E -5.521681e-04
per step: 1.001 against 2.000
```

One force per step plus one to start, and a trajectory bit-for-bit equal
to plain Verlet's, as the program checks. `CachedVerlet` derives from
`Integrator` as `Harmonic` does from `System`, and `simulate` did not
change.

| Integrator | Order | Symplectic | Forces per step | Long-run energy error |
|---|---|---|---|---|
| explicit Euler | 1 | no | 1 | grows exponentially |
| symplectic Euler | 1 | yes | 1 | bounded, O(h) |
| velocity Verlet | 2 | yes | 2, or 1 cached | bounded, O(h²) |
| RK4 | 4 | no | 4 | grows linearly in time |

#### Exercises

**Exercise 12.31.** Add Yoshida's fourth-order integrator: Verlet
substeps of `w₁h`, `w₀h`, `w₁h` with `w₁ = 1/(2 − 2^{1/3})`,
`w₀ = 1 − 2w₁`. Show bounded error scaling as `h⁴`, and count forces.

<details><summary>Answer</summary>

`yoshida_step` calls `verlet_step` three times with those lengths
(`w₀ ≈ −1.70`: the middle substep runs backward). On the oscillator to
`t = 1000` the largest `|dE/E|` is 7.664 × 10⁻⁶ at `h = 0.1` and
4.763 × 10⁻⁷ at `h = 0.05`, a ratio of 16.09 ≈ 2⁴. The decorator counts
6 forces per step, 3 with caching, and the determinant is 1. Checked in
the program.

</details>

**Exercise 12.32.** If both step sizes in Example 12.30 are halved, how
does the crossover change?

<details><summary>Answer</summary>

Verlet's bound falls by about 4 (O(h²)). RK4's loss per unit time falls
by about 32: its energy error per step is O(h⁶), as
[§12.5.2](#1252-integrators-behind-one-interface) derived for the
oscillator, so per unit time it is O(h⁵). The crossover *time* therefore
grows about eightfold and, with twice as many steps per unit time, the
step count about sixteenfold. The program measures 31.7 and 4.00 for the
two ratios over `t = 1000`, and a crossover time 7.9 times later. RK4
wins longer but still loses.

</details>

**Exercise 12.33.** One `CachedVerlet` object is used for a harmonic run
and then a pendulum run. What can go wrong, and how should the design
change?

<details><summary>Answer</summary>

The cache is keyed only on `x`. If the stale `x_cached` equals the new
run's starting `x`, the first pendulum step uses a *harmonic* force.
Store the `System` pointer in the cache and compare it too, or give the
interface a `reset` slot that `simulate` calls at the start of each run.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages —
  C*, International Organization for Standardization, 2011.
- S. P. Harbison and G. L. Steele, *C: A Reference Manual*, 5th ed.,
  Prentice Hall, 2002.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- D. R. Hanson, *C Interfaces and Implementations: Techniques for
  Creating Reusable Software*, Addison-Wesley, 1996.
- E. Gamma, R. Helm, R. Johnson and J. Vlissides, *Design Patterns:
  Elements of Reusable Object-Oriented Software*, Addison-Wesley, 1994.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*,
  2nd ed., Springer, 2006.
- H. Yoshida, *Construction of higher order symplectic integrators*,
  Physics Letters A, 1990.
