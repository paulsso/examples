# Chapter 2 — Functions and Recursion

A function is the unit in which C programs are written, tested and
compiled; even the program itself starts as a call to `main`. Python
programmers already know functions, so this chapter concentrates on what C
does differently: every argument is copied, a *prototype* fixes the types
of a call and silently converts arguments to fit, there is one return
value, and recursion is limited by a fixed-size region of memory that the
C standard never mentions by name.

The chapter works through the course's Chapter 2 functions in `main.c`:
`add`, `factorial_recursive`, `factorial_iterative`, `fibonacci`, `gcd`,
`int_power` and `is_prime`. Each is a few lines long and holds a lesson
larger than itself. `factorial_recursive` shows what a call costs and why
GCC compiles it into a loop. `gcd` is Euclid's algorithm, whose correctness
proof is a model for reasoning about every loop, and whose worst case is a
pair of consecutive Fibonacci numbers (Lamé, 1844). `fibonacci` and
`factorial_iterative` locate where 64-bit integers run out, at `F(92)` and
`20!`. `int_power` multiplies 62 times to compute `2⁶²`, where
*exponentiation by squaring* needs 9 multiplications. `is_prime` tests one
number by trial division; the sieve of Eratosthenes tests a whole range far
faster, and both find 9592 primes below 100,000.

After this chapter you can write and declare functions with correct
prototypes, return several results through pointers or structs, predict
where the arguments of a call travel on an x86-64 machine, decide when
recursion is safe and when it must become a loop, prove a loop correct with
an invariant, and detect integer overflow before it happens.
[Chapter 1](01-fundamentals.md) supplies the conversions, sequencing rules
and overflow rules used here. [Chapter 3](03-arrays-strings.md) shows what
happens when an array is passed to a function,
[Chapter 5](05-pointers.md) develops the pointers that let a function
change its caller's variables, and [Chapter 9](09-algorithms.md) returns
to recursion with merge sort.

Every printed result comes from the chapter's program,
`book/examples/ch02.c`, which includes the course's `main.c` (see the
[Introduction](00-introduction.md#how-to-use-the-code)) and checks each
number independently. The platform is the book's: x86-64 Linux, GCC 13,
glibc, LP64.

## 2.1 Defining and Calling Functions

A call looks the same in C and in Python, but C does more work at compile
time. The compiler must know the type of every parameter and of the result
before it compiles the call, it converts each argument to the parameter's
type, and the callee works on copies. This sub chapter covers those three
facts and the bugs that follow from forgetting them.

### 2.1.1 Anatomy of a Function

A C function has a *declaration*, which announces its name and types, and a
*definition*, which supplies its body. The two may be the same text, as they
are for every function in `main.c`.

#### Declarations, Definitions and Prototypes

The course's first Chapter 2 function is the smallest useful one:

```c
static int add(int a, int b)
{
    return a + b;
}
```

`static` makes the name private to this source file (see below), `int` is
the *return type*, `(int a, int b)` is the *parameter list*, and the braces
hold the *body*. `return a + b;` ends the call and hands back a value. C11
§6.9.1 defines this form, a *function definition*.

A *declaration* without a body ends in a semicolon:

```c
int add(int a, int b);     /* a prototype: names and types of all parameters */
```

A declaration that lists the parameter types is a *prototype* (C11
§6.7.6.3). The compiler needs one before the first call. Header files such
as `<stdio.h>` consist mostly of prototypes, and the parameter names in a
prototype are optional.

Python checks nothing until the call runs: `add("a", 3)` fails at run time
with a `TypeError`. C checks at compile time, against the prototype, and
then *converts*. C11 §6.5.2.2p7 says that when a prototype is in scope, each
argument is converted to the type of its parameter "as if by assignment".
Passing a `double` to an `int` parameter therefore compiles, and the value
is truncated toward zero, exactly as `int i = 3.9;` would truncate it
(§6.3.1.4).

**Example 2.1** (Calling add through its prototype). The program calls
`add(3, 4)` and then `add(x, 4)` with `double x = 3.9`:

```text
--- Example 2.1: Calling add through its prototype
add(3, 4)   = 7
add(3.9, 4) = 7   (3.9 converted to int 3 before the call)
```

The second call never sees 3.9: the conversion happens at the call site.
Neither `-Wall` nor `-Wextra` warns about it; `-Wconversion` does. Where
Python would stop with a `TypeError`, C continues with a different number.

Two traps remain from pre-standard C. In C11, `int f();` with empty
parentheses is *not* a prototype: the parameters are unspecified
(C11 §6.7.6.3p14), so the compiler checks nothing at a call. Say "no
parameters" as `int f(void);` (C23 finally made `()` mean `(void)`). And a
call with no declaration in scope at all, allowed by C90, was removed in
C99; GCC 14 rejects it by default.

#### Return Values

A function returns at most one value, of the type named before its name.
`return expression;` evaluates the expression, converts it to the return
type as if by assignment (C11 §6.8.6.4p3), and ends the call. A function
declared `void` returns nothing and may use a bare `return;` or simply run
off the end of its body.

Running off the end of a *non-void* function is legal by itself, but if the
caller then uses the result, the behaviour is undefined (C11 §6.9.1p12). GCC
warns with `-Wreturn-type`, part of `-Wall`. The one exception is `main`,
which returns 0 if its closing brace is reached (§5.1.2.2.3).

**Example 2.2** (Return values are converted to the return type). Two tiny
functions show the conversions at the `return`:

```c
static int half(int x)     { return x / 2; }  /* int division */
static int to_int(double x) { return x; }      /* double -> int at return */
```

```text
--- Example 2.2: Return values are converted to the return type
half(7)  = 3   half(-7) = -3
to_int(2.99) = 2   to_int(-2.99) = -2
```

Both truncate *toward zero*. For integer division that is C11 §6.5.5p6
([§1.3.1](01-fundamentals.md#131-arithmetic-logical-and-relational-operators)),
which also fixes the remainder by the identity `(a/b)*b + a%b == a`, so
`-7 % 2` is `-1`. For the conversion from `double` it is §6.3.1.4p1. Python
differs on the first: `-7 // 2` is `-4` in Python, because `//` rounds
toward minus infinity. A conversion whose result does not fit, such as
returning `1e10` from a function declared `int`, is undefined behaviour,
not a wrap-around.

#### Scope, Linkage and the static Keyword

Three properties of a name are easy to confuse. Its *scope* is the region
of program text where it can be used (C11 §6.2.1): a parameter or a variable
declared in a block is visible from its declaration to the closing brace,
and a name declared outside every function has *file scope*. Its *linkage*
decides whether the same name in two source files means the same thing
(§6.2.2). Functions have *external linkage* by default, and the linker
joins a call in one file to the definition in another; `static` on a
file-scope declaration gives *internal linkage*, private to its source file
(its *translation unit*). An object's *storage duration* decides how long
it lives (§6.2.4): *automatic* objects, the ordinary locals and parameters,
die when their block exits, while *static* ones live for the whole run.

Every function in `main.c` is `static`. That helps the optimizer, which
may inline and delete a `static` function that no other file can call, but
it also means no test file can call it. The book's example programs, like
the course's `theory_examples.c`, include the source file itself:

```c
#define main course_main
#include "../../main.c"
#undef main
```

After the `#include`, the course's functions are part of the example's own
translation unit, and the macro renames the course's `main` so the example
can define its own.

**Example 2.3** (The course's demo_functions). The program calls the
course's driver for Chapter 2 unchanged:

```text
--- Example 2.3: The course's demo_functions
add(3, 4)                = 7
factorial_recursive(10)  = 3628800
factorial_iterative(10)  = 3628800
fibonacci(20)            = 6765
gcd(48, 36)              = 12
int_power(2, 16)         = 65536
primes below 30          : 2 3 5 7 11 13 17 19 23 29
```

The program checks each line independently: `10!` by a separate product
loop, `F(20) = 6765` by a second Fibonacci loop, `2¹⁶` as `1LL << 16`, and
the ten primes by counting.

#### Exercises

**Exercise 2.1.** What is the difference between the declarations
`int f();` and `int f(void);` in C11? What does a call `f(1, 2)` do with
each?

<details><summary>Answer</summary>

`int f(void);` is a prototype with no parameters, so `f(1, 2)` is a
constraint violation and must be diagnosed. `int f();` leaves the
parameters unspecified (C11 §6.7.6.3p14): `f(1, 2)` compiles silently, and if
the definition does not take two `int`s the behaviour is undefined
(§6.5.2.2p6).

</details>

**Exercise 2.2.** Predict what `add(INT_MAX, 1)` does.

<details><summary>Answer</summary>

`INT_MAX + 1` is not representable in `int`, so it is signed overflow,
undefined behaviour (C11 §6.5p5). No rule of C makes it wrap to `INT_MIN`,
and the optimizer may assume it never happens. UBSan reports it and, with
`-fno-sanitize-recover`, stops the program.

</details>

**Exercise 2.3.** Write `int clamp(int x, int lo, int hi)`, which returns
`x` limited to the range `[lo, hi]`. What are `clamp(-5, 0, 10)`,
`clamp(5, 0, 10)` and `clamp(15, 0, 10)`?

<details><summary>Answer</summary>

```c
static int clamp(int x, int lo, int hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}
```

The three calls return 0, 5 and 10.

</details>

### 2.1.2 Pass by Value

C has exactly one way of passing arguments: *by value*. The parameter is a
new local variable, initialized with a copy of the argument's value
(C11 §6.5.2.2p4). Every other passing style a programmer might want is built
from this one.

#### Copies, Not Variables

Think of a call as handing someone a photocopy of a document. They may
scribble on the copy as much as they like; your original is untouched. The
course's comment on `add` says it plainly: "the function gets copies".
A footnote to C11 §6.5.2.2p4 says the same: a function may change its
parameters, but "these changes cannot affect the values of the arguments".

**Example 2.4** (Arguments are copies). The first function below assigns to
its parameter; the second receives the *address* of the caller's variable
and writes through it:

```c
static void try_to_reset(int x)     { x = 0; }
static void reset_via_pointer(int *p) { *p = 0; }
```

```text
--- Example 2.4: Arguments are copies
before:                   value = 42
after try_to_reset(value): value = 42
after reset_via_pointer(&value): value = 0
```

`try_to_reset` zeroes its own copy, which disappears when it returns. The
second call still passes by value: the value copied is an address, `&value`,
and through the address the callee reaches the original. To return to the
document analogy, you hand over a slip of paper with your home address
written on it. The slip is a copy, but the house it names is not.
[§5.1.2](05-pointers.md#512-pass-by-value-and-the-swap-function) returns
to this; for now, `int *p` is "the address of an `int`",
`&value` takes an address and `*p` follows one.

Python passes references to objects ("call by sharing"): assigning to a
parameter leaves the caller alone, as in C, but *mutating* a list argument
changes the caller's list. In C the only way to share an object is to pass
its address explicitly. Arrays look like an exception, because an array
argument decays to a pointer to its first element
([§3.2.2](03-arrays-strings.md#322-array-parameters)); structs are
not, and passing one copies every member.

#### Returning Several Results

A function has one return value, but many computations produce two or
more: a quotient and a remainder, a minimum and a maximum, a result and an
error code. C offers two idioms. The first passes the addresses of the
caller's variables as *output parameters*.

**Example 2.5** (Two results through output parameters). C's `/` and `%`
truncate toward zero. Many algorithms (hashing into buckets, calendar
arithmetic, periodic boundary conditions in simulations) want *floor*
division instead, whose remainder is never negative for a positive
divisor. `floor_divmod` computes both results and stores them through two
pointers:

```c
static void floor_divmod(int a, int b, int *q, int *r)
{
    int qq = a / b, rr = a % b;
    if (rr != 0 && ((rr < 0) != (b < 0))) {   /* signs differ: step down */
        qq -= 1;
        rr += b;
    }
    *q = qq;
    *r = rr;
}
```

```text
--- Example 2.5: Two results through output parameters
C operators : -7 / 2 = -3   -7 % 2 = -1
floor_divmod: q = -4   r = 1
```

When the remainder is nonzero and its sign differs from the divisor's, the
truncated quotient is one too large. The program checks `q·b + r == a` and
compares with `floor((double)a / b)` on a grid of pairs. This is what
Python's `//` and `%` compute: `-7 // 2 == -4`, `-7 % 2 == 1`.

The second idiom returns a struct, which is copied back to the caller like
any other value. The standard library uses it for `div`, which returns a
`div_t` holding a quotient and a remainder (C11 §7.22.6.2).

**Example 2.6** (Returning a struct). The program calls `div(-7, 2)` and a
small `min_max` that returns a two-member struct:

```c
typedef struct { int min; int max; } MinMax;
static MinMax min_max(const int *a, size_t n);
```

```text
--- Example 2.6: Returning a struct
div(-7, 2) = { quot = -3, rem = -1 }   sizeof(div_t) = 8
min_max({4, -2, 17, 9, 0}) = { min = -2, max = 17 }
```

`div` truncates exactly like `/` and `%`. A `div_t` is 8 bytes, two
`int`s, and
[§2.3.1](02-functions.md#231-the-system-v-amd64-calling-convention)
shows that it comes back in a single register, so returning a small struct
costs no more than returning an `int`. Output
parameters leave the return value free for an error code; a returned struct
needs no pointers and raises no aliasing questions.

#### Exercises

**Exercise 2.4.** Find the bug:

```c
void swap_ints(int a, int b) { int t = a; a = b; b = t; }
```

<details><summary>Answer</summary>

`a` and `b` are copies, so the function swaps its copies and the caller sees
no change. The fix passes addresses: `void swap_ints(int *a, int *b)
{ int t = *a; *a = *b; *b = t; }`, called as `swap_ints(&x, &y)`. The
course's `swap` in [Chapter 5](05-pointers.md) is exactly this.

</details>

**Exercise 2.5.** Predict the members of `div(7, -2)`.

<details><summary>Answer</summary>

Truncation toward zero gives `quot = -3`, and the identity
`quot·(−2) + rem = 7` gives `rem = 1`. In C the remainder takes the sign of
the *dividend*.

</details>

**Exercise 2.6.** Write `void min_max_out(const int *a, size_t n, int *lo,
int *hi)` that returns the minimum and maximum through pointers. What
should it do when `n == 0`?

<details><summary>Answer</summary>

Initialize `*lo = *hi = a[0]` and update from index 1. With `n == 0` there
is no `a[0]`: document `n > 0` as a precondition, or, more robustly,
return a `bool` and leave `*lo` and `*hi` unchanged.

</details>

### 2.1.3 Evaluation Order at a Call

Before the body of a function runs, the caller evaluates the arguments and
converts them. The standard pins down less about this step than most
programmers assume.

#### Unspecified Argument Order

C11 does not say in which order the arguments of a call are evaluated.
Evaluations of subexpressions are unsequenced unless a rule says otherwise
(C11 §6.5p3), and the rule for calls (§6.5.2.2p10) adds only that all of them
happen before the call itself, with a sequence point between. If two
arguments are themselves function calls, the calls do not interleave, but
either may run first: they are *indeterminately sequenced*. This is
*unspecified* behaviour, not undefined behaviour
([§1.3.4](01-fundamentals.md#134-side-effects-and-sequencing)).

The course met this rule in its own code. `next_id` is a function with
memory:

```c
static int next_id(void)
{
    static int counter = 0;
    return ++counter;
}
```

On a *local* variable, `static` means static storage duration: `counter`
is initialized once and keeps its value between calls. An early version of
the course printed `printf("%d, %d, %d", next_id(), next_id(), next_id())`,
and GCC printed `3, 2, 1`, evaluating the arguments right to left. Clang
prints `1, 2, 3`. Both are correct.

**Example 2.7** (Sequencing calls with side effects). The fix, now in
`main.c`, puts the calls in separate statements, which are sequenced in
order:

```c
int id1 = next_id();
int id2 = next_id();
int id3 = next_id();
```

```text
--- Example 2.7: Sequencing calls with side effects
next_id() three times: 1, 2, 3
```

When the order matters, say so with statements. The same applies to
`x = f() + g();`, where `f` and `g` may run in either order. Arguments
that are not calls are worse off: in `printf("%d %d", i++, i)` the side effect on `i` and the read of `i` are
unsequenced, and that *is* undefined behaviour (C11 §6.5p2). GCC's
`-Wsequence-point`, part of `-Wall`, catches the simple cases.

#### Conversions at the Call Boundary

With a prototype in scope, every argument is converted to its parameter's
type. The conversions are those of
[§1.3.2](01-fundamentals.md#132-promotions-and-the-usual-arithmetic-conversions),
applied silently. The most
treacherous is from a signed to an unsigned type, which is defined (the
value is reduced modulo 2ᴺ, C11 §6.3.1.3p2) and therefore never diagnosed at
run time. The course's `int_power` takes an `unsigned int` exponent:

```c
static long long int_power(int base, unsigned int exponent)
{
    long long result = 1;
    for (unsigned int i = 0; i < exponent; i++) {
        result *= base;
    }
    return result;
}
```

A caller who writes `int_power(2, -1)` expecting `0.5`, or an error, gets
neither: `-1` becomes `4294967295` and the loop multiplies about four
billion times, overflowing `long long` after 63 of them.

**Example 2.8** (Conversions at the call boundary). The program performs
the conversion `int_power(2, -1)` would perform, without making the call,
and then shows the *default argument promotions* that apply to the
variable arguments of `printf`:

```text
--- Example 2.8: Conversions at the call boundary
-1 passed as unsigned  = 4294967295 (UINT_MAX = 4294967295)
int_power(2, 10)       = 1024
sizeof 1.5f = 4, sizeof (1.5f + 0.0) = 8
```

The first line is the modular conversion `−1 + 2³²`. The third concerns
the arguments matched by the `...` of a variadic function such as `printf`.
With no parameter type to convert to, they get the *default argument
promotions* (C11 §6.5.2.2p6–7): narrow integers become `int` and `float`
becomes `double`, just as `1.5f + 0.0` is a `double`. That is why `printf`
needs only one `%f` for both types; it never receives a `float`.

#### Exercises

**Exercise 2.7.** What value does a parameter of type `unsigned` receive
when the argument is `-3`?

<details><summary>Answer</summary>

`−3 + 2³² = 4294967293`, by the modular conversion of C11 §6.3.1.3p2.

</details>

**Exercise 2.8.** Is `printf("%d %d\n", i++, i);` unspecified or undefined?
What about `printf("%d %d\n", f(), g());` where both functions print
something?

<details><summary>Answer</summary>

The first is undefined: the side effect of `i++` and the value computation
of `i` in the other argument are unsequenced (C11 §6.5p2). The second is merely
unspecified: function calls are indeterminately sequenced, so either `f` or
`g` prints first, but each runs completely before the other starts.

</details>

**Exercise 2.9.** In `double area = width(r) * height(r);`, both functions
log a line to a file. Rewrite the line so that the log order is guaranteed.

<details><summary>Answer</summary>

```c
double w = width(r);
double h = height(r);
double area = w * h;
```

The end of each full declaration is a sequence point, so the calls run in
textual order.

</details>

## 2.2 Recursion

A function is *recursive* when it calls itself, directly or through other
functions. C11 permits both (§6.5.2.2p11), and each active call gets fresh
parameters and locals: "if the block is entered recursively, a new instance
of the object is created each time" (§6.2.4p6). Recursion suits any
computation defined by a smaller copy of itself: factorials, trees, divide
and conquer, nested expressions. This sub chapter covers writing it
correctly, its memory cost, and the shape that costs exponential time.

### 2.2.1 Thinking Recursively

A recursive function is a promise: "if you can solve the smaller problem, I
can solve this one". Two parts make the promise good.

#### Base Case and Recursive Case

The course's `factorial_recursive` follows the mathematical definition
`n! = n × (n−1)!` with `1! = 0! = 1`:

```c
static long long factorial_recursive(int n)
{
    if (n <= 1) {
        return 1;               /* base case stops the recursion */
    }
    return (long long)n * factorial_recursive(n - 1);
}
```

The *base case*, `n <= 1`, answers without calling anything. The
*recursive case* reduces the problem from `n` to `n − 1` and combines the
smaller answer with one multiplication. Every recursive case must move
toward a base case; a recursion that never reaches one runs out of stack
([§2.2.2](02-functions.md#222-the-call-stack)).

Picture Russian nesting dolls. To count them, open the outer doll, count
the dolls inside (the same problem, one doll smaller), and add one; the
innermost doll, which does not open, is the base case. The work has two
phases: *descending*, as the calls nest deeper, and *ascending*, as each
call returns and adds its contribution.

**Example 2.9** (Tracing factorial(4)). A copy of `factorial_recursive`
that prints a line on entry and on return, indented by depth, shows both
phases:

```text
--- Example 2.9: Tracing factorial(4)
fact(4)
  fact(3)
    fact(2)
      fact(1)
        = 1 (base case)
    = 2
  = 6
= 24
```

No multiplication happens until `fact(1)` returns. Then the ascent
multiplies `2 × 1`, `3 × 2` and `4 × 6`, each in the call that was waiting
for it. The pending work is stored in the waiting calls, and that storage
is the cost of recursion.

#### Proof by Induction and Termination

Recursion and mathematical induction are the same idea seen from two
sides. To prove `factorial_recursive(n) = n!` for all `n ≥ 0`:

- *Base*: for `n ≤ 1` the function returns 1, and `0! = 1! = 1`.
- *Step*: assume the call `factorial_recursive(n − 1)` returns `(n−1)!`.
  Then the function returns `n × (n−1)! = n!`.

The inductive hypothesis is exactly "the recursive call works", which is
why one writes recursion by *trusting* the recursive call rather than
tracing it. Termination needs a *variant*: a nonnegative integer that
strictly decreases at every call, here `n`. A strictly decreasing sequence
of nonnegative integers is finite, so the recursion stops.

Euclid's algorithm, studied in [§2.4.1](02-functions.md#241-euclids-algorithm), is a second example:

```c
static int gcd_rec(int a, int b)
{
    if (b == 0) return a;
    return gcd_rec(b, a % b);
}
```

For nonnegative arguments the variant is `b`: the next call's second
argument is `a % b`, which is smaller than `b`. The correctness argument is
that `gcd(a, b) = gcd(b, a mod b)`, which [§2.4.1](02-functions.md#241-euclids-algorithm) proves.

**Example 2.10** (A recursive gcd and induction). The program compares
`gcd_rec` with the course's iterative `gcd` on every pair
`0 ≤ a, b ≤ 200`:

```text
--- Example 2.10: A recursive gcd and induction
gcd_rec(48, 36) = 12
gcd_rec == gcd on 40401 of 40401 pairs 0 <= a, b <= 200
```

All 201² = 40401 pairs agree, including those with a zero argument.
Exhaustive testing over a small range is a cheap complement to proof.

#### Recursion Versus Iteration

Any recursion can be rewritten as a loop, if necessary with an explicit
stack to hold what the call stack held. The course pairs
`factorial_recursive` with `factorial_iterative` to make the point:

```c
static long long factorial_iterative(int n)
{
    long long result = 1;
    for (int i = 2; i <= n; i++) {
        result *= i;
    }
    return result;
}
```

The loop multiplies in the opposite order and keeps one running product
where the recursion kept `n` waiting calls.

**Example 2.11** (Recursive and iterative factorial agree). The program
compares the two for every `n` from 0 to 20 and also tries a negative
argument:

```text
--- Example 2.11: Recursive and iterative factorial agree
  n   n!
  0   1
  5   120
 10   3628800
 15   1307674368000
 20   2432902008176640000
recursive == iterative for 21 of 21 values n = 0..20
both return 1 for n = -3
```

Integer multiplication is exact, so the order does not matter;
[§2.3.2](02-functions.md#232-tail-calls-and-compiler-transformations)
shows that floating point is different. The last line records a
design decision: both course functions quietly return 1 for a negative
argument, where a library function would document `n ≥ 0` or report an
error.

| | Recursion | Iteration |
|---|---|---|
| Mirrors a recursive definition | directly | after rewriting |
| State between steps | in the call stack, one frame per level | in variables the programmer chooses |
| Memory | O(depth) | O(1) for a simple loop |
| Risk | stack overflow at large depth | none from depth |
| Natural for | trees, divide and conquer, nested syntax | counting, accumulating, scanning arrays |

#### Exercises

**Exercise 2.10.** Write a recursive `int digit_sum(unsigned n)` returning
the sum of the decimal digits of `n`. What are `digit_sum(2026)` and
`digit_sum(4294967295)`?

<details><summary>Answer</summary>

```c
static int digit_sum(unsigned n)
{
    return n < 10 ? (int)n : (int)(n % 10) + digit_sum(n / 10);
}
```

The base case is a single digit; the variant is the number of digits. The
results are 10 and 57.

</details>

**Exercise 2.11.** A student writes the base case of factorial as
`if (n == 0) return 1;`. What happens for `factorial(-1)`?

<details><summary>Answer</summary>

The variant `n` is no longer bounded below: the calls go to −2, −3, … and
never reach 0. Without optimization the stack overflows and the program
dies with a segmentation fault; at `-O2`, GCC may turn the recursion into
a loop that runs until `n − 1` overflows, which is undefined. The course's
`n <= 1` catches every negative argument.

</details>

**Exercise 2.12.** Prove that `gcd_rec(a, b)` terminates for all `a ≥ 0`,
`b ≥ 0`. Does it terminate for negative arguments?

<details><summary>Answer</summary>

For `a ≥ 0` and `b > 0`, `0 ≤ a % b < b`, so `b` is a variant. For
negative arguments `|a % b| < |b|` still holds, so `|b|` is a variant and
the recursion terminates, though the result may be negative
([§2.4.1](02-functions.md#241-euclids-algorithm)). One call is undefined: `gcd_rec(INT_MIN, -1)`, since
`INT_MIN / -1` overflows (C11 §6.5.5p6).

</details>

### 2.2.2 The Call Stack

Every active call needs somewhere to keep its parameters, its local
variables and the place to return to. C implementations keep these in a
*stack*, and its size is the real limit on recursion.

#### Frames on a Pile of Plates

Picture a pile of plates. Each call puts a plate on top, its *stack frame*,
holding the call's locals, saved registers and *return address*, the
instruction in the caller where execution continues. When the call
returns, its plate comes off. Only the top plate is in use; the ones below
are waiting calls. This *last-in, first-out* order is exactly the nesting
of function calls.

On x86-64 Linux the stack grows *downward*, toward lower addresses, and the
register `rsp`, the *stack pointer*, holds the top. `call` pushes the
8-byte return address and jumps; the function lowers `rsp` to make room for
its frame; `ret` pops the return address and jumps back. Allocating a frame
is one subtraction, which is why locals are nearly free.

The C standard describes none of this. It speaks only of *automatic storage
duration* (C11 §6.2.4p5–6): an object declared in a block lives until the
block exits, and a recursive entry creates a new instance. A stack is
simply the cheapest way to implement that rule.

**Example 2.12** (Measuring recursion depth). Instrumented copies of
factorial and gcd increment a counter on entry, decrement it on exit, and
record the maximum:

```text
--- Example 2.12: Measuring recursion depth
fact(10) = 3628800: 10 calls, maximum depth 10
gcd(F41, F40) = 1: maximum depth 40 (Euclid steps: 39)
```

`fact(10)` stacks 10 frames, one for each `n = 10, 9, …, 1`. The gcd of
`F(41)` and `F(40)` needs 39 division steps, so 40 nested calls. Factorial's
depth grows linearly with its argument, gcd's only with the *number of
digits* ([§2.4.1](02-functions.md#241-euclids-algorithm)), and that difference decides which recursions are
safe.

#### Stack Overflow

The main thread's stack on Linux has a fixed maximum size, the resource
limit `RLIMIT_STACK`, by default 8 MiB (`ulimit -s` prints `8192`, in KiB).
When a recursion goes deeper, the next frame lands on an unmapped *guard
page*, the processor faults, and the kernel kills the process with
`SIGSEGV`. There is no exception to catch. AddressSanitizer at least names
the culprit, reporting a `stack-overflow` with the repeating frames.

**Example 2.13** (How deep an 8 MiB stack goes). The maximum depth is the
stack size divided by the frame size. Three frame sizes illustrate the
range: 32 bytes for a small function, 48 bytes for one that saves a few
registers, and 1056 bytes for one with a 1 KiB local array:

```text
--- Example 2.13: How deep an 8 MiB stack goes
stack = 8388608 bytes
frame   32 bytes -> at most 262144 nested calls
frame   48 bytes -> at most 174762 nested calls
frame 1056 bytes -> at most   7943 nested calls
```

The real limit is lower, since the C library and the environment already
use part of the stack, and frame sizes depend on the optimization level.
The lesson: recursion of depth `n` is safe only when `n` times the frame
size is far below the stack. Recursing once per element of a million-item
array is a crash waiting for its input; recursing once per *halving*, as
merge sort does, goes 21 levels deep.

CPython instead stops recursion at depth 1000 by default and raises a
catchable `RecursionError`. C makes no such check.

#### Exercises

**Exercise 2.13.** A thread has a 1 MiB stack and a recursive function uses
64-byte frames. What is the deepest recursion that can possibly fit?

<details><summary>Answer</summary>

`1048576 / 64 = 16384` levels, less in practice because the thread's
start-up code uses part of the stack.

</details>

**Exercise 2.14.** A recursive sum splits an array of `n` elements into two
halves, sums each recursively, and stops at one element. How deep does it
go for `n = 10⁶`? Compare with a recursion that peels off one element per
call.

<details><summary>Answer</summary>

Each level halves the size, so the depth is `⌈log₂ n⌉ + 1` calls counting
the leaf: `2¹⁹ < 10⁶ ≤ 2²⁰` gives 21. Peeling one element per call needs
10⁶ nested frames, about 48 MB at 48 bytes each, six times the default
stack.

</details>

**Exercise 2.15.** Why can a stack overflow not be reported as an ordinary
error return, the way `malloc` reports failure with `NULL`?

<details><summary>Answer</summary>

Frame allocation is one instruction, `sub rsp, N`, emitted by the
compiler; there is no call that could return a status, and C has no syntax
for a call that fails for lack of stack. The failure appears only when the
new frame is touched, as a fault on the guard page.

</details>

### 2.2.3 Exponential Recursion and Memoization

Some recursions are not merely deep but wasteful: they solve the same
subproblem over and over. The textbook case is the Fibonacci sequence.

#### Naive Fibonacci's Call Tree

The Fibonacci numbers are defined by `F(0) = 0`, `F(1) = 1` and
`F(n) = F(n−1) + F(n−2)`. Transcribing the definition into C gives a
two-way recursion:

```c
static long long fib_naive(int n)
{
    return n < 2 ? n : fib_naive(n - 1) + fib_naive(n - 2);
}
```

It is correct and catastrophically slow. `fib_naive(5)` calls
`fib_naive(4)` and `fib_naive(3)`, and `fib_naive(4)` calls `fib_naive(3)`
again: the calls form a binary tree full of repeated subtrees. Count the
calls: `C(0) = C(1) = 1` and `C(n) = 1 + C(n−1) + C(n−2)`. Adding 1 to
both sides shows that `C(n) + 1` obeys the Fibonacci recurrence, starting
from `2, 2`. Hence

    C(n) + 1 = 2 F(n+1),   i.e.   C(n) = 2 F(n+1) − 1.

Since `F(n) ≈ φⁿ/√5` with the golden ratio `φ = (1 + √5)/2 ≈ 1.618`, the
cost grows like `φⁿ`: each increase of `n` by one multiplies the work by
1.6.

**Example 2.14** (The exponential call tree of naive Fibonacci). An
instrumented copy counts the calls:

```text
--- Example 2.14: The exponential call tree of naive Fibonacci
fib(10) = 55: 177 calls, 2F(11) - 1 = 177
fib(20) = 6765: 21891 calls, 2F(21) - 1 = 21891
fib(30) = 832040: 2692537 calls, 2F(31) - 1 = 2692537
```

The count matches the formula. The tree's *depth* is only `n`; time, not
stack, explodes. The course's `fibonacci` uses two rolling variables:

```c
static long long fibonacci(int n)
{
    long long prev = 0, curr = 1;
    if (n == 0) return 0;
    for (int i = 2; i <= n; i++) {
        long long next = prev + curr;
        prev = curr;
        curr = next;
    }
    return curr;
}
```

That is `n − 1` additions in place of 2.7 million calls for `n = 30`:
`O(n)` against `O(φⁿ)` for the same function, a first lesson in
algorithmic complexity.

#### Memoization

The repeated subtrees suggest a cure that keeps the recursive shape:
remember every answer the first time it is computed, and look it up after
that. The technique is called *memoization*, from Michie's "memo
functions" (1968). In C a table with static storage duration does the
job:

```c
static long long fib_memo_table[100];          /* zero-initialized */

static long long fib_memo(int n)
{
    if (n < 2) return n;
    if (fib_memo_table[n] != 0) return fib_memo_table[n];
    return fib_memo_table[n] = fib_memo(n - 1) + fib_memo(n - 2);
}
```

Static objects start as zero (C11 §6.7.9p10), so 0 can mean "not yet
computed". Now `fib_memo(n−1)` fills the table below `n`, and the
following `fib_memo(n−2)` is a single lookup, so `C(n) = C(n−1) + 2` with
`C(1) = 1`, giving `C(n) = 2n − 1`.

**Example 2.15** (Memoized Fibonacci). The table is cleared before each
run:

```text
--- Example 2.15: Memoized Fibonacci
fib_memo(10) = 55: 19 calls
fib_memo(50) = 12586269025: 99 calls
fib_memo(90) = 2880067194370816120: 179 calls
```

Memoization turned exponential time into linear time at the price of a
table. The loop in `fibonacci` is better still: it fills the table in an
order where only the last two entries are ever needed. That step, from
memoized recursion to a bottom-up loop, is the essence of *dynamic
programming*.

#### Exercises

**Exercise 2.16.** How many calls does `fib_naive(40)` make? Answer with
the formula, not by running it.

<details><summary>Answer</summary>

`2F(41) − 1 = 2 × 165580141 − 1 = 331160281` calls.

</details>

**Exercise 2.17.** The binomial coefficients satisfy Pascal's rule
`C(n, k) = C(n−1, k−1) + C(n−1, k)` with `C(n, 0) = C(n, n) = 1`. How many
calls does the direct recursion make for `C(20, 10) = 184756`?

<details><summary>Answer</summary>

Every leaf returns 1, so the value is the number of leaves, `L = 184756`.
Every internal call has two children, so the tree has `2L − 1 = 369511`
nodes, that is, calls. Memoizing on `(n, k)` leaves at most about `n·k`.

</details>

**Exercise 2.18.** `fib_memo` uses 0 to mean "not computed". Would the
trick still work for a function whose values can be zero? Suggest a fix.

<details><summary>Answer</summary>

No: a genuine zero would be recomputed every time. Use a separate
`bool known[]` array, or a sentinel the function never returns, such as −1.

</details>

## 2.3 Functions on the Machine

The C standard defines what a call means, not how it happens. The "how" is
the platform's *application binary interface* (ABI), a contract that lets
code compiled by GCC call code compiled by Clang. On x86-64 Linux, macOS
and the BSDs it is the System V AMD64 ABI; Windows uses another. The
convention explains what a call costs, why small structs are cheap to
pass, and what the optimizer can do to a recursive function.

### 2.3.1 The System V AMD64 Calling Convention

The convention answers four questions: where the arguments go, where the
result comes back, which registers a function may overwrite, and what the
stack must look like at a call.

#### Arguments and Results in Registers

Memory is slow compared with registers, so the ABI passes as much as it can
in registers:

| Value | Registers, in argument order | Result |
|---|---|---|
| Integers and pointers | `rdi`, `rsi`, `rdx`, `rcx`, `r8`, `r9` | `rax` (and `rdx` for a second eightbyte) |
| `float` and `double` | `xmm0` … `xmm7` | `xmm0` (and `xmm1`) |
| Anything left over | pushed on the stack, right to left | (large structs: see below) |

The two classes are counted separately: in
`double mixed(int a, double b, int c, float d)`, `a` travels in `edi` (the
low half of `rdi`), `b` in `xmm0`, `c` in `esi` and `d` in `xmm1`.

Compiled with `gcc -O2 -masm=intel`, the course's `add` is the convention
in miniature (here and below, the `endbr64` marker that Ubuntu's GCC puts
at each function entry is omitted):

```asm
add:
        lea     eax, [rdi+rsi]     ; eax = a + b, both from registers
        ret
```

No memory is touched and no frame is built. A function this small is
usually *inlined*: the compiler replaces the call with the body, and the
call costs nothing.

**Example 2.16** (Eight arguments, six registers). The function `sum8`
takes eight `long` arguments, two more than there are integer argument
registers:

```c
static long sum8(long a, long b, long c, long d, long e, long f, long g, long h)
{
    return a + b + c + d + e + f + g + h;
}
```

```text
--- Example 2.16: Eight arguments, six registers
sum8(1, 2, 3, 4, 5, 6, 7, 8) = 36
```

GCC compiles it to six register additions and two loads from the stack:

```asm
sum8:
        add     rdi, rsi
        add     rdi, rdx
        add     rdi, rcx
        add     rdi, r8
        lea     rax, [rdi+r9]
        add     rax, QWORD PTR 8[rsp]    ; g: 7th argument
        add     rax, QWORD PTR 16[rsp]   ; h: 8th argument
        ret
```

At entry, `[rsp]` holds the return address, so the seventh argument sits
at `rsp + 8` and the eighth at `rsp + 16`. Long parameter lists cost
memory traffic, one reason C APIs group parameters into a struct and pass
its address.

#### Structs and Floating-Point Values

A struct argument or result is split into *eightbytes* (8-byte chunks) and
each chunk is classified. Chunks of integers or pointers go in general
registers; chunks of `double`s go in `xmm` registers; a struct larger than
16 bytes goes in memory. For a large result the caller reserves space and
passes its address as a hidden first argument in `rdi`, and the callee
returns the same address in `rax`.

**Example 2.17** (Struct sizes decide how they travel). Three struct types
of 8, 16 and 24 bytes:

```c
typedef struct { double x, y; } Vec2;      /* two SSE eightbytes  */
typedef struct { long a, b, c; } Triple;   /* 24 bytes: in memory */
```

```text
--- Example 2.17: Struct sizes decide how they travel
sizeof(div_t)  =  8  -> returned in rax
sizeof(Vec2)   = 16  -> returned in xmm0 and xmm1
sizeof(Triple) = 24  -> returned in memory via a hidden pointer
vec2_scale({1.5, -2.0}, 2.0) = {3.0, -4.0}   triple_make(7) = {7, 14, 21}
```

The generated code confirms it: `triple_make(long a)` receives `a` in
`rsi`, not `rdi`, because `rdi` carries the hidden pointer, and it stores
the three members through that pointer before returning it in `rax`. A
`div_t` or a `Vec2` comes back as cheaply as a scalar. Struct layout is a
platform property; [§6.2](06-structs-enums-unions.md#62-layout-alignment-offsets-and-padding)
explains the rules.

#### The Stack at a Call: Alignment and the Red Zone

The stack pointer must be a multiple of 16 at every `call`, so `rsp + 8`
is one at every function entry, after the return address is pushed;
16-byte `xmm` loads and stores rely on it. A function that calls others
must adjust `rsp` to restore the alignment, counting the return address
and any registers it pushes.

The registers form two teams. *Callee-saved* registers (`rbx`, `rbp`,
`r12`–`r15`) must be preserved, so a function that uses them pushes and
later pops them. All others, including the argument registers and every
`xmm` register, are *caller-saved*: a call may destroy them, so values
that must survive a call are spilled to memory around it. That, not the
few cycles of `call` and `ret`, is the real cost of a call.

**Example 2.18** (Keeping the stack 16-byte aligned). With `k` pushed
registers and `L` bytes of locals, a function needs the smallest
adjustment `s ≥ L` with `8 + 8k + s ≡ 0 (mod 16)`. The program computes it
by formula and checks it by search:

```text
--- Example 2.18: Keeping the stack 16-byte aligned
pushes  locals  sub rsp
     0      20       24
     1      20       32
     2       0        8
     0      32       40
     0      48       56
```

The last two rows are real: at `-O2`, a recursive harmonic sum in `double`
([§2.3.2](02-functions.md#232-tail-calls-and-compiler-transformations)) keeps 32 bytes across its call and begins with
`sub rsp, 40`; a recursive `double` factorial uses offsets 8 to 47 and
begins with `sub rsp, 56`.

A *leaf* function, one that calls nothing, may use the 128 bytes below
`rsp` without moving it. Signal handlers never overwrite this *red zone*.
GCC's `vec2_scale` keeps its temporaries at `-24[rsp]` and `-16[rsp]` for
this reason. The Linux kernel compiles with `-mno-red-zone`, since
interrupts there write below `rsp`.

#### Exercises

**Exercise 2.19.** Where do the arguments of
`double f(int a, double b, int c, float d)` travel, and where does the
result come back?

<details><summary>Answer</summary>

`a` in `edi`, `b` in `xmm0`, `c` in `esi`, `d` in `xmm1` (as a `float` in
its low 32 bits); the result in `xmm0`. Integer and floating registers are
counted independently.

</details>

**Exercise 2.20.** A function with nine `int` parameters is called. Which
are on the stack, and at what offsets from `rsp` at the function's entry?

<details><summary>Answer</summary>

Parameters 7, 8 and 9, at `rsp + 8`, `rsp + 16` and `rsp + 24`. Each stack
argument occupies a full 8-byte slot even though an `int` is 4 bytes, and
`[rsp]` holds the return address.

</details>

**Exercise 2.21.** Why may the kernel not use a red zone, while user
programs may?

<details><summary>Answer</summary>

In user space, a signal handler runs on a frame that the kernel places
below the red zone, so the 128 bytes are preserved. In the kernel, an
interrupt pushes its state directly at the current `rsp`, which would
overwrite anything stored below it.

</details>

### 2.3.2 Tail Calls and Compiler Transformations

The deeper costs of recursion are stack depth and the optimizations a call
prevents. A compiler can remove both for one shape of call.

#### Tail Position and Accumulators

A call is in *tail position* when its result is returned at once, with no
work left to do after it. In `gcd_rec`, `return gcd_rec(b, a % b);` is a
*tail call*: the caller's frame holds nothing that is needed afterwards. In
`factorial_recursive`, `return n * factorial_recursive(n - 1);` is *not*,
because the multiplication by `n` waits for the result. A tail call can
reuse the caller's frame: overwrite the parameters with the new arguments
and jump to the start of the function. That is precisely a loop, and the
transformation is called *tail-call elimination*.

A non-tail recursion can often be rewritten into a tail recursion by
passing the pending work forward in an extra parameter, the
*accumulator*:

```c
static long long fact_acc(int n, long long acc)
{
    if (n <= 1) return acc;
    return fact_acc(n - 1, acc * n);     /* tail call */
}
```

The product so far travels down with the call, instead of each call
remembering "multiply by `n` later". The nesting dolls have become a relay
race: each runner hands the baton on and is finished.

**Example 2.19** (An accumulator makes factorial tail-recursive). The
initial accumulator is 1:

```text
--- Example 2.19: An accumulator makes factorial tail-recursive
fact_acc(20, 1)         = 2432902008176640000
factorial_recursive(20) = 2432902008176640000
```

The program checks agreement for every `n` from 0 to 20.

#### What GCC Does to factorial_recursive

At `-O2`, GCC compiles the course's `factorial_recursive`, which is *not*
tail-recursive, into a loop:

```asm
factorial_recursive:
        mov     edx, 1
        cmp     edi, 1
        jle     .L3                 ; n <= 1: return 1
        movsx   rcx, edi            ; rcx = n
        lea     edx, -2[rdi]
        lea     rax, -1[rcx]
        mov     rsi, rax
        sub     rsi, rdx            ; rsi = 1, the loop's stopping value
        mov     edx, 1              ; rdx = accumulator
        jmp     .L6
.L7:    sub     rax, 1
.L6:    imul    rdx, rcx            ; acc *= current factor
        mov     rcx, rax
        cmp     rax, rsi
        jne     .L7
.L3:    mov     rax, rdx
        ret
```

There is no `call` anywhere. The compiler introduced the accumulator
itself, which is legal because integer multiplication (in a program
without overflow) is exact, associative and commutative. At `-O0` the same
source contains `call factorial_recursive`, so recursion depth can depend
on the optimization level.

Floating-point arithmetic is not associative: every operation rounds, and
the rounding depends on the order. Without `-ffast-math` GCC may not
reassociate, and the same functions written in `double` keep their
recursive `call`, though a few levels are unrolled.

**Example 2.20** (Reassociation changes floating-point sums). The harmonic
number `H(n) = 1 + 1/2 + … + 1/n` written as a plain recursion and as an
accumulator recursion:

```c
static double harmonic_rec(int n)
{
    if (n == 0) return 0.0;
    return 1.0 / n + harmonic_rec(n - 1);
}

static double harmonic_acc(int n, double acc)
{
    if (n == 0) return acc;
    return harmonic_acc(n - 1, acc + 1.0 / n);
}
```

The plain recursion's additions happen during the ascent, starting with the
innermost `1 + 0`, so it sums from the large terms down. The accumulator
version starts with `0 + 1/n`, so it sums from the small terms up:

```text
--- Example 2.20: Reassociation changes floating-point sums
H(6) recursive   1/6 + (1/5 + (... + (1/2 + 1))) = 2.4499999999999997
H(6) accumulator ((1/6 + 1/5) + ...) + 1         = 2.4500000000000002
exact 49/20 = 2.45; the two orders differ for 12 of n = 1..30
```

`2.45` has no exact binary representation; the nearest double prints as
`2.4500000000000002`, and the accumulator lands exactly on it, while the
plain recursion lands one unit in the last place below. Summing small
terms first is generally more accurate for positive series, because the
partial sums, and with them the rounding errors, stay small while the
small terms are added;
[§1.5.2](01-fundamentals.md#152-cancellation-and-accumulation) gives the
error bound of naive summation and Kahan's compensated alternative. A
compiler that turned one function into the other would change the output,
which the as-if rule forbids.

#### No Guarantee in the Standard

C11 says nothing about tail calls. GCC and Clang eliminate them at `-O2`
when they can, but not at `-O0`, and not when a local's address has
escaped or the callee needs more stack arguments than the caller has.
Code whose *correctness* depends on the elimination is therefore
compiler-specific; Clang's `[[clang::musttail]]` at least makes failure a
compile error. Scheme requires tail-call elimination; Python refuses it by
design.

The robust rule for C is to recurse only when the depth is small and
known, as it is for Euclid's algorithm.

**Example 2.21** (Euclid's worst case bounds the recursion depth). The
largest Fibonacci number that fits in an `int` is `F(46)`, and by Lamé's
theorem ([§2.4.1](02-functions.md#241-euclids-algorithm)) consecutive Fibonacci numbers are the worst case:

```text
--- Example 2.21: Euclid's worst case bounds the recursion depth
F(46) = 1836311903 <= INT_MAX = 2147483647 < F(47) = 2971215073
gcd(F46, F45) = 1: 44 steps, depth 45
```

No pair of nonnegative `int`s with `a ≥ b` makes `gcd_rec` go deeper, at
any optimization level. With `a < b` the first call only swaps the
arguments, so `gcd_rec(F(45), F(46))` takes one step more, 45 steps and 46
nested calls: still a few hundred bytes of stack.

| Recursion | Depth for input `n` | Safe in C? |
|---|---|---|
| `factorial_recursive(n)` | `n` | only because `n ≤ 20` before overflow |
| `fib_naive(n)` | `n` | depth yes; time `O(φⁿ)` no |
| `gcd_rec(a, b)` | `O(log b)`, at most 46 for `int` | yes |
| merge sort of `n` elements | `⌈log₂ n⌉ + 1` | yes |
| linked-list traversal, one call per node | length of list | no; use a loop |

#### Exercises

**Exercise 2.22.** Is `return count(node->next) + 1;` a tail call? Rewrite
the list-length function so that it is.

<details><summary>Answer</summary>

No: the `+ 1` happens after the call returns. With an accumulator,
`return p ? count_acc(p->next, acc + 1) : acc;` is a tail call. Better
still, write the loop: a million-node list must not depend on the
optimizer.

</details>

**Exercise 2.23.** What is the worst-case recursion depth of `gcd_rec`
rewritten for `unsigned long long`? Find the worst pair.

<details><summary>Answer</summary>

The largest Fibonacci number below `2⁶⁴` is `F(93) =
12200160415121876738`, so the worst pair with `a ≥ b` is `(F(93), F(92))`,
which takes 91 steps and so 92 nested calls. `F(94)` exceeds `2⁶⁴`. The
swapped pair `(F(92), F(93))` adds one swapping step: 92 steps, 93 calls.

</details>

**Exercise 2.24.** Explain why GCC may introduce an accumulator into the
integer `factorial_recursive` but not into the `double` version.

<details><summary>Answer</summary>

The accumulator multiplies the factors in a different order. Integer
multiplication without overflow is exact and associative, and overflow
cannot occur in a valid program because it is undefined, so the result is
unchanged. Floating-point multiplication rounds after every operation, the
result depends on the order, and the as-if rule forbids changing the
program's output.

</details>

## 2.4 Integer Algorithms: Euclid, Powers and Primes

The course's `gcd`, `fibonacci`, `int_power` and `is_prime` are small
integer loops, and each illustrates a technique that reaches far beyond
it: a loop invariant that proves an algorithm correct, a worst-case bound
on its running time, the exact point where fixed-width integers fail, and
algorithms exponentially faster than the obvious ones.

### 2.4.1 Euclid's Algorithm

The greatest common divisor `gcd(a, b)` is the largest integer that divides
both `a` and `b`. Euclid described the algorithm for computing it around
300 BC, in Book VII of the *Elements*.

#### The Invariant

The course's version is a loop:

```c
static int gcd(int a, int b)
{
    while (b != 0) {
        int remainder = a % b;
        a = b;
        b = remainder;
    }
    return a;
}
```

The key is a *loop invariant*, a statement true before the loop starts and
after every iteration. Here it is

    gcd(a, b) = gcd(a₀, b₀),

where `a₀` and `b₀` are the original arguments. The loop changes the pair,
but never its greatest common divisor. To see that one iteration preserves
it, write `a = qb + r` with `q = ⌊a/b⌋` and `r = a mod b`. Any `d` that
divides both `a` and `b` divides `r = a − qb`. Conversely any `d` that
divides `b` and `r` divides `a = qb + r`. So the pairs `(a, b)` and
`(b, r)` have exactly the same common divisors, and in particular the same
greatest one.

The invariant needs the exit condition to say anything about the answer.
When the loop stops, `b = 0`, and `gcd(a, 0) = a` because every integer
divides 0, so `a = gcd(a₀, b₀)`. Termination needs the *variant* of
[§2.2.1](02-functions.md#221-thinking-recursively): for nonnegative inputs, `0 ≤ r < b`, so `b` strictly
decreases. Invariant, exit condition and variant together are the standard
proof of any loop, and in a buggy loop one of the three usually fails.

**Example 2.22** (Euclid on 1071 and 462). The program prints each division
`a = q·b + r`:

```text
--- Example 2.22: Euclid on 1071 and 462
1071 = 2 * 462 + 147
 462 = 3 * 147 +  21
 147 = 7 *  21 +   0
gcd = 21 after 3 steps
```

The program checks the result independently: 21 divides both numbers, and
the cofactors `1071/21 = 51` and `462/21 = 22` have greatest common divisor
1, so no larger common divisor exists.

#### Lamé's Theorem

How many steps can Euclid's algorithm take? Each step replaces `(a, b)` by
`(b, a mod b)`, and a step makes the least progress when its quotient
`⌊a/b⌋` is 1, that is, when `a mod b = a − b`. Run the algorithm backwards
to find the smallest inputs that need many steps. Undoing a step turns
`(b, r)` into `(qb + r, b)` for a quotient `q ≥ 1`, and the pair grows least
when every quotient is 1, except the last, which must be at least 2 when
`a > b`. Starting from `(1, 0)` this gives `(2, 1)`, `(3, 2)`, `(5, 3)`,
`(8, 5)`, …: each new number is the sum of the two before it, so the pairs
are consecutive Fibonacci numbers. Lamé proved in 1844 that consecutive Fibonacci numbers
are the worst case: if the algorithm takes `k` steps on `a > b ≥ 1`, then
`a ≥ F(k+2)` and `b ≥ F(k+1)`.

For `k ≥ 3`, `F(k+1) = F(k) + F(k−1)` with `F(k−1) < F(k)`, so one step
maps `(F(k+1), F(k)) → (F(k), F(k−1))`. From `(F(n+1), F(n))`, `n − 2`
steps reach `(F(3), F(2)) = (2, 1)` and one more reaches `(1, 0)`: `n − 1`
steps in all. Since `F(n) ≈ φⁿ/√5`, the step count for an input `b` is
about `log_φ b`, and because `log_φ 10 ≈ 4.785 < 5` it is at most 5 times
the number of decimal digits of the smaller argument, the usual statement
of Lamé's theorem.

**Example 2.23** (Lamé's worst case: consecutive Fibonacci numbers). The
program counts steps on Fibonacci pairs and then searches all pairs up to
1000 for the worst case:

```text
--- Example 2.23: Lame's worst case: consecutive Fibonacci numbers
gcd(F11, F10) = gcd(89, 55): 9 steps
gcd(F21, F20) = gcd(10946, 6765): 19 steps
gcd(F31, F30) = gcd(1346269, 832040): 29 steps
gcd(F41, F40) = gcd(165580141, 102334155): 39 steps
most steps for 1 <= b <= a <= 1000: 14, first at (987, 610)
```

Every Fibonacci pair takes `n − 1` steps. The search over half a million
pairs finds a maximum of 14 steps, first at
`(987, 610) = (F(16), F(15))`, within Lamé's bound of `5 × 3 = 15` for
three-digit numbers. The work grows with the number of digits, not the
size of the numbers, which is why Euclid's algorithm runs happily on the
hundred-digit numbers of RSA.

#### Negative Arguments and the Sign of %

Mathematics defines `gcd` as nonnegative. The course's `gcd` follows C's
`%`, whose result has the sign of the dividend (C11 §6.5.5p6), so the sign of
its answer depends on the signs of its arguments.

**Example 2.24** (Negative arguments and a fixed gcd). The course's
function on three sign patterns, and a fixed version:

```text
--- Example 2.24: Negative arguments and a fixed gcd
course gcd(-48, 36) = -12   gcd(48, -36) = 12   gcd(-48, -36) = -12
gcd_u  (-48, 36) = 12   gcd_u(INT_MIN, 0) = 2147483648   gcd_u(0, 0) = 0
```

Trace `gcd(-48, 36)`: `-48 % 36 = -12` gives `(36, -12)`, then
`36 % -12 = 0` gives `(-12, 0)`, and the result is −12. Taking `abs` of
the arguments fails for `INT_MIN`, since `2³¹` does not fit in an `int`.
The fix computes magnitudes in `unsigned`, where negation is defined:

```c
static unsigned magnitude(int x)
{
    return x < 0 ? 0u - (unsigned)x : (unsigned)x;
}

static unsigned gcd_u(int a, int b)
{
    unsigned x = magnitude(a), y = magnitude(b);
    while (y != 0) {
        unsigned t = x % y;
        x = y;
        y = t;
    }
    return x;
}
```

For `INT_MIN`, `0u − 2³¹` wraps to `2³¹`, the correct magnitude, and the
result must be `unsigned` because `gcd(INT_MIN, 0) = 2³¹`. The convention
`gcd(0, 0) = 0` keeps `gcd(a, 0) = |a|` true at zero. The signed course
version has one more trap: `gcd(INT_MIN, -1)` evaluates `INT_MIN % -1`,
undefined because `INT_MIN / -1` overflows (C11 §6.5.5p6); on x86-64, `idiv`
traps and the process dies with `SIGFPE`.

#### Exercises

**Exercise 2.25.** Why is `gcd(0, 0) = 0` the right convention, and what
does the course's `gcd` return?

<details><summary>Answer</summary>

Every integer divides 0, so no common divisor is greatest in the usual
order; in the divisibility order 0 is the greatest, and `gcd(0, 0) = 0`
keeps `gcd(a, 0) = |a|` true. The course's loop never runs and returns 0.

</details>

**Exercise 2.26.** How many steps does `gcd(F(46), F(45))` take, and why is
that the most any pair of nonnegative `int`s with `a ≥ b` can need?

<details><summary>Answer</summary>

`n − 1 = 44` steps (Example 2.21). By Lamé's theorem a pair with `a > b`
needing 45 steps must be at least `(F(47), F(46))`, and
`F(47) = 2971215073 > INT_MAX`. With `a < b` the first step only swaps the
arguments, so `gcd(F(45), F(46))` takes one more, 45 steps.

</details>

**Exercise 2.27.** Write `lcm(a, b)` using `gcd_u`. In which order must the
operations go, and what are `lcm(4, 6)` and `lcm(65536, 65537)`?

<details><summary>Answer</summary>

`lcm = |a| / gcd · |b|`, dividing *first* so that the intermediate cannot
overflow when the lcm fits; return `long long`, and 0 if either argument
is 0. The results are 12 and 4295032832, which exceeds `INT_MAX`.

</details>

### 2.4.2 Where Integers Run Out

Factorials and Fibonacci numbers grow quickly, factorials faster than any
exponential. A 64-bit `long long` holds them only up to a point, and the
point can be located exactly.

#### The Limits of long long

`LLONG_MAX = 2⁶³ − 1 ≈ 9.22 × 10¹⁸`. The course's `factorial_recursive`
returns `long long` because, as its comment says, `13!` already overflows a
32-bit `int`. To find the exact limits, the program grows each sequence
with GCC's overflow-checking builtins, which compute the exact result and
report whether it fits:

```c
long long fact = 1;
for (int n = 2; n < 100; n++) {
    if (__builtin_mul_overflow(fact, (long long)n, &fact)) { last_fact = n - 1; break; }
}
```

`__builtin_mul_overflow(a, b, &r)` stores the wrapped product in `r` and
returns `true` if the exact product does not fit. GCC and Clang provide
it with `add` and `sub` siblings, and C23 standardizes them as `ckd_mul`,
`ckd_add` and `ckd_sub` in `<stdckdint.h>`.

**Example 2.25** (Where long long runs out).

```text
--- Example 2.25: Where long long runs out
LLONG_MAX = 9223372036854775807
largest n with F(n) in long long: 92 (F = 7540113804746346429)
largest n with n! in long long  : 20 (n! = 2432902008176640000)
largest n with n! in int        : 12 (n! = 479001600; 13! = 6227020800)
```

`F(93) ≈ 1.22 × 10¹⁹` is too large for a signed 64-bit integer, and
`21! ≈ 5.1 × 10¹⁹` is more than five times `LLONG_MAX`. For `int` the
limit is `12!`. These limits bite in practice: computing `C(n, k)` from
factorials fails at `n = 21`. Python never meets them, because its
integers grow to any size; C trades that for a multiplication that is one
instruction, and leaves the range to the programmer.

#### Checking Before the Operation

The course's `int_power(2, 63)` is undefined behaviour: its last
multiplication computes `2⁶² × 2 = 2⁶³ > LLONG_MAX`. The rule of
[§1.3.3](01-fundamentals.md#133-overflow) applies: detect overflow *before* the operation, or with a builtin, never
by inspecting the result. A test such as `if (r * b / b != r)` executes
the overflow it means to detect, and the optimizer may delete it.

**Example 2.26** (A power function that detects overflow). This version
reports failure instead of overflowing:

```c
static bool int_power_checked(long long base, unsigned exp, long long *out)
{
    long long r = 1;
    for (unsigned i = 0; i < exp; i++) {
        if (__builtin_mul_overflow(r, base, &r)) return false;
    }
    *out = r;
    return true;
}
```

```text
--- Example 2.26: A power function that detects overflow
 2^62 = 4611686018427387904
 2^63 overflows long long
 3^39 = 4052555153018976267
 3^40 overflows long long
-2^63 = -9223372036854775808
```

The last line traps hand-written checks: `(−2)⁶³ = LLONG_MIN` fits,
because the two's complement range is asymmetric, but a pre-check such as
`r > LLONG_MAX / base` handles negative bases only with a case for each
combination of signs. The builtin gets them all right. The program checks
`3³⁹` by computing it in `unsigned long long`, and the `bool` result
([§2.1.2](02-functions.md#212-pass-by-value)) keeps errors apart from values, since every `long long` is
a possible power.

#### Exercises

**Exercise 2.28.** What is the largest Fibonacci number that fits in an
`int`?

<details><summary>Answer</summary>

`F(46) = 1836311903`. `F(47) = 2971215073` exceeds `INT_MAX = 2147483647`.

</details>

**Exercise 2.29.** Does switching to `unsigned long long` let the
factorial table go further?

<details><summary>Answer</summary>

No: `ULLONG_MAX ≈ 1.84 × 10¹⁹ < 21! ≈ 5.1 × 10¹⁹`, so the limit stays at
`20!`. For Fibonacci the extra bit gains one term, `F(93)`.

</details>

**Exercise 2.30.** A colleague writes `if (a > 0 && b > 0 && a + b < 0)
puts("overflow");`. Explain what GCC at `-O2` may do with it, and fix it.

<details><summary>Answer</summary>

The compiler may assume `a + b` does not overflow, so the sum of two
positives is positive, the test is always false, and it may be deleted.
Test before adding, `if (a > 0 && b > INT_MAX - a)`, or use
`__builtin_add_overflow(a, b, &sum)`.

</details>

### 2.4.3 Exponentiation by Squaring

`int_power` multiplies `n` times to compute `xⁿ`. Writing the exponent in
binary does far better, and the resulting algorithm is one of the most
widely used in computing.

#### Squaring the Binary Exponent

The idea fits in two identities:

    x²ᵏ = (xᵏ)²,        x²ᵏ⁺¹ = (xᵏ)² · x.

Read the exponent's bits from the least significant, square a running
power of `x` at each step, and multiply it into the result whenever the
bit is set. For `n = 13 = 1101₂`, `x¹³ = x⁸ · x⁴ · x`: three squarings make
`x², x⁴, x⁸`, and two multiplications combine the selected powers. In general
there are `⌊log₂ n⌋` squarings and `popcount(n) − 1` products, where
`popcount(n)` counts the 1 bits, for a total of

    ⌊log₂ n⌋ + popcount(n) − 1.

For `n = 62 = 111110₂` that is `5 + 5 − 1 = 9`, against 62 for
`int_power`. (A loop that starts from `result = 1` spends one more,
trivial multiplication `1 · x²`, and counts 10.)

**Example 2.27** (Counting the multiplications of exponentiation by
squaring). The program implements the loop in `unsigned long long`, where
wrap-around is defined, counts the two kinds of multiplication and compares
with the formula:

```text
--- Example 2.27: Counting the multiplications of exponentiation by squaring
   n  squarings  products  total  floor(log2 n) + popcount(n) - 1
  15          3         3      6  6
  16          4         0      4  4
  62          5         4      9  9
  63          5         5     10  10
1000          9         5     14  14
```

Powers of two are the best case and `2ᵏ − 1` the worst; the program also
checks the values against `int_power`. The binary method is not always
optimal: `x¹⁵` takes 6 multiplications by squaring but only 5 by the
*addition chain*
`x², x³, x⁵ = x³·x², x¹⁰, x¹⁵ = x¹⁰·x⁵`. Shortest chains are hard to find
(Knuth's *Seminumerical Algorithms* treats them at length), and the binary
method is always within a factor of two.

#### Modular Exponentiation

The same loop works in any setting where multiplication is associative.
The most important is arithmetic modulo `m`, where reducing after every
multiplication keeps the numbers small:

```c
static uint64_t pow_mod(uint64_t b, uint64_t e, uint64_t m)
{
    if (e == 0) return 1 % m;
    uint64_t h = pow_mod(b, e / 2, m);       /* b^(e/2) mod m */
    uint64_t h2 = h * h % m;
    return (e % 2) ? h2 * (b % m) % m : h2;
}
```

This is the recursive form: `bᵉ = (b^{⌊e/2⌋})²`, times `b` if `e` is odd.
The depth is the number of bits of `e`, at most 64, so recursion is safe.
With `m < 2³²` every product is below `2⁶⁴`, so `uint64_t` never wraps;
larger moduli need a 128-bit product such as GCC's `unsigned __int128`.

**Example 2.28** (Modular exponentiation: Fermat and Diffie–Hellman).
Fermat's little theorem says `aᵖ⁻¹ ≡ 1 (mod p)` for a prime `p` that does
not divide `a`, which gives an independent check. The program also computes
`3²⁰⁰ mod 1000` by squaring and by 200 multiplications, and performs a toy
Diffie–Hellman key exchange modulo the prime `2³¹ − 1` with generator 7:

```text
--- Example 2.28: Modular exponentiation: Fermat and Diffie-Hellman
is_prime(1000003) = 1   2^1000002 mod 1000003 = 1
is_prime(2147483647) = 1   7^2147483646 mod 2147483647 = 1
3^200 mod 1000 = 1 (squaring) = 1 (200 multiplications)
Diffie-Hellman mod 2^31-1, g = 7: A^b = 1328560214, B^a = 1328560214
```

The second line raises 7 to a power above two billion with about 60
modular multiplications, since the exponent has 31 bits. In the key
exchange one party publishes `A = gᵃ mod p`, the other `B = gᵇ`, and each
computes `gᵃᵇ = Bᵃ = Aᵇ` from the other's public value, while an
eavesdropper faces the discrete-logarithm problem. Diffie and Hellman
(1976) published the scheme; RSA (Rivest, Shamir and Adleman, 1978) also
rests on modular exponentiation. Real implementations use numbers of
thousands of bits and constant-time loops that do not leak the exponent.

#### Matrix Powers

Matrix multiplication is associative too, so the binary method computes
`Aⁿ` in `O(log n)` matrix products. Fibonacci numbers satisfy

    [[1, 1], [1, 0]]ⁿ = [[F(n+1), F(n)], [F(n), F(n−1)]],

which follows by induction from the recurrence: multiplying the right side
by `[[1, 1], [1, 0]]` gives `[[F(n+1) + F(n), F(n+1)], [F(n) + F(n−1),
F(n)]]`, the same matrix for `n + 1`. So `F(n)` takes `O(log n)` 2×2
matrix products instead of `n` additions.

**Example 2.29** (Fibonacci by matrix powers). The program raises the
matrix to the 92nd power with entries in `unsigned long long`:

```text
--- Example 2.29: Fibonacci by matrix powers
M^92: F(92) = 7540113804746346429, F(93) = 12200160415121876738, 9 matrix products
F(93) > LLONG_MAX: yes (ULLONG_MAX = 18446744073709551615)
```

The 9 matrix products are `⌊log₂ 92⌋ + popcount(92) − 1 = 6 + 4 − 1`, and
the result agrees with the course's loop for every `n` from 1 to 92. The
entries must be unsigned because computing `F(92)` also computes `F(93)`,
which overflows a signed `long long`. At this size the loop's 91 additions
are faster; the matrix method wins with big integers or modular
arithmetic, where `n` can be `10¹⁸`. Physics uses the same technique for
*transfer matrices* in statistical mechanics, where a chain's partition
function is the trace of a matrix power, and in the scaling-and-squaring
method for the matrix exponential `e^{AΔt}` of a linear system.

#### Exercises

**Exercise 2.31.** How many multiplications does the binary method use for
`x¹⁵`, and how many does the best addition chain use?

<details><summary>Answer</summary>

Binary: `⌊log₂ 15⌋ + popcount(15) − 1 = 3 + 4 − 1 = 6`. The chain
`x², x³, x⁵, x¹⁰, x¹⁵` uses 5.

</details>

**Exercise 2.32.** Write `fibonacci` with signed `long long` matrix
exponentiation. For which `n` does it first overflow?

<details><summary>Answer</summary>

`Mⁿ` contains `F(n+1)`, which overflows one step before `F(n)`: the signed
version works up to `n = 91` and overflows at `n = 92`, although `F(92)`
fits. Compute in `unsigned long long`, as Example 2.29 does.

</details>

**Exercise 2.33.** `pow_mod` requires `m < 2³²`. Show that `m = 2³²`
would still be safe, and that `m = 2³² + 1` would not.

<details><summary>Answer</summary>

With `m = 2³²` the largest residue is `2³² − 1`, and
`(2³² − 1)² = 18446744065119617025 < 2⁶⁴`, so no product wraps. With
`m = 2³² + 1` a residue can be `2³²`, and `2³² · 2³² = 2⁶⁴` wraps to 0
in `uint64_t`, giving a wrong answer without any warning.

</details>

### 2.4.4 Primes: Trial Division and the Sieve

A *prime* is an integer `p ≥ 2` whose only positive divisors are 1 and
`p`. The course's `is_prime` tests one number; the sieve of Eratosthenes
tests every number up to a limit.

#### Trial Division up to √n

If `n = a·b` with `1 < a ≤ b`, then `a² ≤ a·b = n`, so `a ≤ √n`: every
composite number has a divisor no larger than its square root. Trial
division therefore stops at `√n`:

```c
static bool is_prime(int n)
{
    if (n < 2) return false;
    if (n < 4) return true;         /* 2 and 3 are prime */
    if (n % 2 == 0) return false;
    for (int d = 3; (long long)d * d <= n; d += 2) {
        if (n % d == 0) return false;
    }
    return true;
}
```

The test `d * d <= n` avoids the rounding of `sqrt`, and the product is
formed in `long long` because for `n` near `INT_MAX` the loop reaches
`d = 46341`, whose square exceeds `INT_MAX`. Skipping even divisors halves
the work.

**Example 2.30** (Trial division up to the square root). The program lists
the primes below 30 and tests `2³¹ − 1 = INT_MAX`, a Mersenne prime, with a
copy of `is_prime` that counts its divisions:

```text
--- Example 2.30: Trial division up to the square root
primes below 30: 2 3 5 7 11 13 17 19 23 29
is_prime(2147483647) = 1 after 23170 trial divisions
46340^2 = 2147395600 <= INT_MAX < 46341^2 = 2147488281
```

A prime is the worst case: one evenness test plus the odd `d` from 3 to
46339, `(46339 − 3)/2 + 1 = 23169` of them. One query costs `O(√n)`, fast
for a 32-bit number and hopeless for a 600-digit RSA modulus, where
probabilistic tests such as Miller–Rabin take over.

#### The Sieve of Eratosthenes

Testing every `k ≤ n` separately costs `O(√k)` each, `O(n√n)` in total.
The sieve turns the problem around and lets each prime cross off its
multiples.

```c
for (long long i = 2; i <= n; i++) {
    if (composite[i]) continue;          /* i is prime */
    count++;
    for (long long j = i * i; j <= n; j += i)
        composite[j] = true;
}
```

Crossing off starts at `p²`, because a smaller multiple `kp` with `k < p`
has a prime factor smaller than `p` and was crossed off already. A prime
`p` crosses off about `n/p` numbers, so the total work is

    Σ_{p ≤ √n} n/p ≈ n (ln ln √n + M) = O(n log log n),

by Mertens' second theorem, `Σ_{p≤x} 1/p = ln ln x + M + o(1)`, with the
Meissel–Mertens constant `M ≈ 0.2615`. The factor `ln ln n` grows so slowly
(it is 2.6 at a million, 3.0 at a billion) that the sieve is nearly linear.

**Example 2.31** (The cost of testing a whole range). Counting divisions
for trial division over `2 … n` and crossings for the sieve:

```text
--- Example 2.31: The cost of testing a whole range
n =  10000: trial division    65955 divisions, sieve  16981 crossings (pi = 1229)
n = 100000: trial division  1445439 divisions, sieve 193078 crossings (pi = 9592)
```

The ratio grows from 3.9 to 7.5, as the `√n` of trial division pulls away
from the `ln ln n` of the sieve. The sieve pays in memory, one byte per
number here.

**Example 2.32** (pi(100000) two ways). The prime-counting function
`π(n)` by the sieve and by the course's `is_prime`:

```text
--- Example 2.32: pi(100000) two ways
pi(100000) = 9592 by sieve, 9592 by course is_prime
```

**Example 2.33** (Counting the sieve's work: Mertens' theorem). The exact
number of crossings is `Σ_{p≤√n} (⌊n/p⌋ − p + 1)`, which the program checks
against its counter, and the Mertens estimate approximates it:

```text
--- Example 2.33: Counting the sieve's work: Mertens' theorem
      n   crossings  n(lnln sqrt(n) + M)  crossings / (n lnln n)
  10000       16981                17887  0.765
 100000      193078               201182  0.790
1000000     2122048              2194142  0.808
```

The estimate is within 6%, its error mostly the neglected `−p + 1` terms.
The rule of thumb: trial division for one query, the sieve for a range.

#### Exercises

**Exercise 2.34.** What goes wrong if `is_prime`'s loop condition is
written `d * d <= n` with `int d`?

<details><summary>Answer</summary>

For a prime `n` above `46340² = 2147395600`, such as `INT_MAX`, the loop
reaches `d = 46341` and `d * d` overflows `int`: undefined behaviour.
In practice the product wraps negative, the test stays true and the loop
runs on, or the optimizer transforms it in some other way.

</details>

**Exercise 2.35.** How many primes lie below 1000, and what is their sum?

<details><summary>Answer</summary>

168 primes, with sum 76127.

</details>

**Exercise 2.36.** A sieve up to `n = 10⁹` stores one `bool` per number.
How much memory does it take, and how much with one bit per number, or
one bit per odd number?

<details><summary>Answer</summary>

About 1 GB with `bool`, 125 MB with one bit per number and 62.5 MB with
one bit per odd number. A *segmented* sieve processes the range in
cache-sized blocks and needs only `O(√n)` memory.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd ed.,
  Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages — C*,
  International Organization for Standardization, 2011.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- H. Abelson and G. J. Sussman, *Structure and Interpretation of Computer
  Programs*, 2nd ed., MIT Press, 1996.
- D. E. Knuth, *The Art of Computer Programming, Vol. 2: Seminumerical
  Algorithms*, 3rd ed., Addison-Wesley, 1997.
- M. Matz, J. Hubička, A. Jaeger and M. Mitchell, *System V Application
  Binary Interface: AMD64 Architecture Processor Supplement*, draft
  version 0.99.6, 2013.
- G. H. Hardy and E. M. Wright, *An Introduction to the Theory of Numbers*,
  6th ed., Oxford University Press, 2008.
- W. Diffie and M. E. Hellman, *New directions in cryptography*, IEEE
  Transactions on Information Theory, 1976.
- R. L. Rivest, A. Shamir and L. Adleman, *A method for obtaining digital
  signatures and public-key cryptosystems*, Communications of the ACM, 1978.
- D. Michie, *"Memo" functions and machine learning*, Nature, 1968.
