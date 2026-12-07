# C Programming Course — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains *what* every function in
`main.c` does. This companion explains *why C behaves the way it does*:
the abstract machine the standard actually specifies, the conversion and
overflow rules that compilers exploit, IEEE 754 arithmetic, object layout
and aliasing, what `malloc` does underneath, and why a linked list can be
76× slower than an array that holds the same data.

Each chapter below mirrors the course chapter of the same number and has:

- **Theory**: rules with their section numbers in the C11 standard
  (ISO/IEC 9899:2011), derivations, and how production systems behave.
- **Worked example(s)**: code from [`theory_examples.c`](theory_examples.c)
  and the *actual* output of running it.
- **Exercises**: with hints in collapsible blocks.
- **Test sketch**: how the chapter's key functions would be tested in CI.

```bash
make theory   # builds theory_examples.c with the course flags PLUS
              # -fsanitize=address,undefined and runs it; exits nonzero on failure
```

`theory_examples.c` does `#define main course_main` and then
`#include "main.c"`. This is the standard way to unit-test `static`
functions, so every check exercises the course's real code. AddressSanitizer
and UBSan run underneath, and LeakSanitizer fails the run on any leak, so
the examples are also checked for memory safety. The tail of a passing
run:

```text
  [ok] Verlet stays on a nearby energy surface
    RK4              final dE/E -1.956e-06, max |dE/E| 1.974e-06
  [ok] RK4 drifts monotonically (dissipative, not symplectic)

73 checks, 0 failed
ALL THEORY CHECKS PASSED
```

Platform for every number below: x86-64 Linux, GCC 13.3, glibc 2.39, LP64
(`int` 32 bits, `long` and pointers 64 bits). Timings are from one run and
vary between machines; every other number is deterministic.

## Table of Contents

1. [Chapter 1 — Fundamentals: the abstract machine, conversions, overflow, IEEE 754](#chapter-1--fundamentals)
2. [Chapter 2 — Functions & Recursion](#chapter-2--functions--recursion)
3. [Chapter 3 — Arrays & Strings: decay](#chapter-3--arrays--strings)
4. [Chapter 4 — Matrices](#chapter-4--matrices)
5. [Chapter 5 — Pointers: provenance](#chapter-5--pointers)
6. [Chapter 6 — Structs, Enums, Unions: layout and strict aliasing](#chapter-6--structs-enums-unions)
7. [Chapter 7 — Dynamic Memory: malloc internals, amortized doubling](#chapter-7--dynamic-memory)
8. [Chapter 8 — Data Structures: caches and circular buffers](#chapter-8--data-structures)
9. [Chapter 9 — Algorithms](#chapter-9--algorithms)
10. [Chapter 10 — File I/O](#chapter-10--file-io)
11. [Chapter 11 — Bit Manipulation](#chapter-11--bit-manipulation)
12. [Chapter 12 — Advanced: interfaces as structs of function pointers](#chapter-12--advanced-topics)
13. [Further reading](#further-reading)

Two bugs in `main.c` were found while writing this text, and both are now
fixed. Each is a textbook instance of a rule explained below (§1 and §12).

---

## Chapter 1 — Fundamentals

### Theory

**The abstract machine.** The C standard does not describe your CPU. It
describes an *abstract machine* (C11 §5.1.2.3) and requires only that a
program's **observable behaviour** match it: accesses to `volatile`
objects, data written to files, and interactive I/O. Everything else may
be rearranged, merged or deleted under the **as-if rule**. A loop whose
result is never used can vanish, and two stores to the same variable can
become one. This is why benchmarks need sinks, and why memory-mapped
registers need `volatile`.

**Sequencing.** C11 replaced "sequence points" with a *sequenced-before*
relation. The rules that bite:

- If a side effect on a scalar is *unsequenced* relative to another side
  effect or a value computation on the same scalar, the behaviour is
  **undefined** (§6.5p2). `i = i++ + 1`, `a[i] = i++` and
  `printf("%d %d", x++, x)` are all UB.
- Function arguments are evaluated in an **unspecified** order, and calls
  are *indeterminately* sequenced: they do not interleave, but nothing says
  which runs first. That is unspecified, not undefined, behaviour.
- `&&`, `||`, `?:` and the comma operator *do* sequence their left operand
  before the right. This is why `MAX(i++, j)` is well-defined, if
  surprising (§12).

The course's own demo hit the second rule.
`printf("%d, %d, %d", next_id(), next_id(), next_id())` printed
**`3, 2, 1`** under GCC, which evaluates these arguments right to left.
`main.c` now sequences the three calls into variables. While writing the
examples, GCC's `-Wsequence-point` (part of `-Wall`) caught the same class
of bug in a draft `CHECK(__builtin_add_overflow(..., &r) && ..., "%d", r)`,
where `r` is written in one argument and read in another.

**Integer promotions and the usual arithmetic conversions** (§6.3.1.1,
§6.3.1.8). Before arithmetic, any type of rank below `int` (`char`,
`short`, bit-fields, `_Bool`) is promoted to `int` if `int` can represent
all its values, otherwise to `unsigned int`. Then, for binary operators:

1. If either operand is floating, convert to the wider floating type.
2. Otherwise, if both are signed or both unsigned, convert to the higher rank.
3. Otherwise, if the unsigned operand's rank ≥ the signed one's, convert
   the signed operand to the unsigned type. *This is the `-1 < 0u` trap.*
4. Otherwise, if the signed type can represent every value of the unsigned
   type, convert to the signed type. That is why `-1L < 1u` is *true* on
   LP64 and *false* on LLP64 Windows.
5. Otherwise, convert both to the unsigned version of the signed type.

The most vicious consequence: `uint16_t a = 65535; a * a` promotes both
operands to **signed** `int`, and `4294836225 > INT_MAX`, so the
multiplication is **signed overflow, which is UB**, despite both operands
being unsigned. Widen one operand first (`(uint32_t)a * a`). GCC's
`-Wextra` includes `-Wsign-compare`, which flags the mixed comparisons:

```text
ub.c:3:44: warning: comparison of integer expressions of different signedness: 'int' and 'unsigned int' [-Wsign-compare]
```

**Overflow.** Unsigned arithmetic is arithmetic modulo 2ᴺ (§6.2.5p9), and
wrapping is defined. *Signed* overflow is undefined (§6.5p5), even though
C23 now mandates a two's-complement *representation*. Converting an
out-of-range value *to* a signed type is merely implementation-defined
(§6.3.1.3p3); GCC documents reduction modulo 2ᴺ. Compilers use the UB to
optimize: since `x + 1` "cannot" overflow, `x + 1 > x` is always true.
Here is what GCC 13 emits at `-O2` for
`int plus_one_greater(int x) { return x + 1 > x; }`:

```text
plus_one_greater:            ; default                 ; with -fwrapv
	mov	eax, 1                                      ; xor eax, eax
	ret                                                 ; cmp edi, 2147483647
	                                                    ; setne al
```

The overflow check `if (x + 1 < x)` is deleted by the same reasoning,
which is the classic security bug. Correct checks test *before* the
operation (`a > INT_MAX - b`), or use C23 `ckd_add` / GCC's
`__builtin_add_overflow`. Treat `-fwrapv` and `-ftrapv` as diagnostics,
not fixes.

**IEEE 754 binary64.** A `double` is 1 sign bit, 11 exponent bits (bias
1023) and 52 stored fraction bits, giving a 53-bit significand. The spacing
of doubles in `[2^e, 2^(e+1))` is `2^(e−52)`. Machine epsilon is
`DBL_EPSILON = 2⁻⁵²`, and the unit roundoff of round-to-nearest is
`u = 2⁻⁵³`. Each basic operation is **correctly rounded**:
`fl(a ∘ b) = (a ∘ b)(1 + δ)`, `|δ| ≤ u`. From that model:

- **Representation error**: 0.1 is stored as `0x1.999999999999ap-4`. The
  sum `0.1 + 0.2` rounds to the double just above 0.3: exactly 1 ulp off.
- **Ties to even**: `1 + ε/2` is a tie and rounds to the even significand,
  1.0.
- **Integers**: exact up to 2⁵³ in `double`, 2²⁴ in `float`.
- **Non-associativity**: `(1e16 + 1) − 1e16 = 0` but `(1e16 − 1e16) + 1 = 1`.
  This is why compilers may not reassociate without `-ffast-math`.
- **Special values**: NaN compares unequal to itself, and `−0.0 == 0.0`
  while `1/−0.0 = −∞`. Branch cuts in complex functions depend on the
  sign of zero.
- **Cancellation**: subtracting nearly equal numbers loses relative
  accuracy. `(1 − cos x)/x²` at `x = 10⁻⁸` computes `1 − 1 = 0`, because
  `cos(10⁻⁸) = 1 − 5·10⁻¹⁷` rounds to 1. The algebraically equal
  `2 sin²(x/2)/x²` has no subtraction and is accurate.
- **Summation**: naive summation of n terms has error up to about
  `(n−1)u Σ|xᵢ|`. Kahan's compensated summation carries the rounding error
  of each addition into the next one and has error `≈ 2u Σ|xᵢ|`,
  independent of n.

The physics version of the last point is the **simulation clock**. Every
time-stepping code that does `t += dt` accumulates rounding error. After
10⁷ steps of 0.001 s, a double clock is off by 1.6 μs and a float clock by
220 s. A float's spacing near t = 8192 s is 2⁻¹⁰ ≈ 0.000977 s, comparable
to dt itself, so each increment is mostly rounding. Compute `t = n·dt`
from an integer step counter, or use compensated summation.

`FLT_EVAL_METHOD = 0` on x86-64 SSE means every operation rounds to its
own type. On x87 (`FLT_EVAL_METHOD = 2`) intermediates are kept in 80-bit
long double, which is the source of "the result changes when I add a
printf".

### Worked example

`_Generic` (C11) prints the *type* of an expression, which makes the
conversion rules visible:

```c
#define TYPE_NAME(x) _Generic((x), char: "char", int: "int", unsigned: "unsigned", \
    long: "long", float: "float", double: "double", /* ... */ default: "other")
```

```text
== 1. fundamentals: abstract machine, promotions, overflow, IEEE 754 ==
  add3(log a, log b, log c): evaluation order observed = "cba"
  [ok] result is defined (6) even though the order is unspecified
  type of uc + uc        : int
  type of 'a'            : int   (character constants are int in C)
  type of us * us        : int   (65535*65535 overflows it: UB)
  type of 1u + 1L        : long
  type of 1u + 1LL       : long long
  type of 0.1f * 2       : float
  [ok] unsigned char + unsigned char computed in int: 300
  [ok] converting back to unsigned char wraps: 44
  [ok] safe: widen one operand first -> 4294836225
  [ok] -1 converts to UINT_MAX, so (-1 < 0u) is false
  [ok] LP64: long holds every unsigned, so -1L < 1u is true here
  [ok] -7/2 == -3, -7%2 == -1, (a/b)*b + a%b == a
  [ok] unsigned arithmetic is mod 2^32
  [ok] checked_add refuses INT_MAX + 1, accepts INT_MAX - 1
  [ok] __builtin_add_overflow reports it and yields the wrapped value -2147483648
  (int)3000000000u = -1294967296  (implementation-defined; GCC reduces mod 2^32)
  [ok] GCC's documented modulo conversion
  0.1 + 0.2 = 0.30000000000000004, 0.3 = 0.29999999999999999, ulp distance 1
  0.1 is stored as 0x1.999999999999ap-4 = 0.1000000000000000055511151
  [ok] 0.1 + 0.2 is exactly one ulp above 0.3
  [ok] round-half-to-even: 1 + eps/2 == 1, 1 + 0.75 eps rounds up
  [ok] float has 24-bit significand: 2^24+1 -> 2^24
  [ok] double has 53 bits: 2^53+1 -> 2^53
  [ok] NaN != NaN; -0.0 == 0.0 but 1/-0.0 == -inf
  [ok] addition is not associative
  FLT_EVAL_METHOD = 0 (0: each operation rounds to its own type)
  (1-cos x)/x^2 at x=1e-8: naive 0, stable 0.5 (exact -> 0.5)
  [ok] cancellation destroys the naive form
  t += 0.001, 10^7 steps: double err 1.579e-06, float err -2.198e+02, Kahan err 0.000e+00
  [ok] Kahan clock beats naive double; float clock is off by > 100 s
```

The ulp distance uses the fact that same-sign IEEE doubles are ordered like
their bit patterns read as integers. The bits are extracted with `memcpy`,
not a pointer cast (§6 explains why).

### Exercises

1. Which of these are UB, unspecified, or fine? `a[i] = i++;`
   `f(i++, i++);` `i = (i++, i + 1);` `x = x++ ? 1 : 2;`
2. Predict `TYPE_NAME((short)1 + (unsigned short)1)` and
   `TYPE_NAME(1u + 1L)` on LP64 and on LLP64.
3. Show that `fabs(a − b) <= DBL_EPSILON` is a meaningless equality test
   for `a ≈ 10⁶`, and write a relative-plus-absolute tolerance test.
4. Prove that Fast2Sum (`s = a + b; e = b − (s − a)`, with `|a| ≥ |b|`)
   recovers the rounding error *exactly*. Kahan summation is built on it.

<details><summary>Hints</summary>

1. UB (unsequenced read of `i` for the index); UB (two unsequenced
   modifications; the evaluation order of arguments is irrelevant);
   fine (the comma operator sequences); fine (`?:` sequences the
   condition).
2. `int` (both operands promote to `int`); `long` on LP64, but
   `unsigned long` on LLP64, because a 32-bit `long` cannot hold every
   `unsigned`.
3. The spacing of doubles near 10⁶ is 2⁻³³ ≈ 1.2·10⁻¹⁰, so the test is
   either exact equality or nothing. Use
   `|a−b| ≤ max(abs_tol, rel_tol·max(|a|,|b|))`.
4. Sterbenz' lemma: `s − a` is exact when `s` and `a` are within a factor
   of 2, so `e` is computed without rounding.

</details>

### Test sketch

```text
test promotions:    assert TYPE_NAME(uc + uc) == "int"; assert TYPE_NAME('a') == "int"
test checked_add:   assert !checked_add(INT_MAX, 1); assert !checked_add(INT_MIN, -1); assert checked_add(INT_MAX, -1) == INT_MAX-1
test fp_contract:   assert 0.1 + 0.2 != 0.3; assert ulp_distance(0.1 + 0.2, 0.3) == 1
CI matrix:          build with -fsanitize=undefined -fno-sanitize-recover and with -fwrapv;
                    any behaviour difference between the two is a latent signed-overflow bug
```

---

## Chapter 2 — Functions & Recursion

### Theory

**Calls in the System V AMD64 ABI.** The first six integer or pointer
arguments travel in `rdi, rsi, rdx, rcx, r8, r9`, floating-point arguments
in `xmm0–7`, and the result in `rax`/`xmm0`. The stack is 16-byte aligned
at each `call`. Leaf functions may use a 128-byte "red zone" below `rsp`
without adjusting it. A non-inlined call costs a few cycles; the real
costs of recursion are stack depth (8 MiB by default on Linux) and lost
optimization across the call. GCC at `-O2` rewrites the course's
non-tail-recursive `factorial_recursive` (`n * f(n−1)`) into a loop. It
introduces an accumulator because multiplication is associative, and the
generated code contains no `call` at all. C does not *guarantee* tail-call
elimination, so code that depends on it for correctness is
compiler-specific.

**Euclid's invariant and Lamé's theorem.** The loop invariant is
`gcd(a, b) = gcd(a₀, b₀)`: any common divisor of `a` and `b` divides
`a mod b = a − ⌊a/b⌋b`, and conversely. The variant `b` strictly
decreases. Lamé (1844) showed that the worst case is consecutive Fibonacci
numbers. Each step then maps `(F_{n+1}, F_n) → (F_n, F_{n−1})`, so it takes
n−1 steps, and since `F_n ≈ φⁿ/√5` the step count is `O(log_φ b)`, at most
5 × the number of decimal digits of the smaller argument.

**Where integers run out.** `F(92) = 7540113804746346429` is the largest
Fibonacci number that fits in a signed 64-bit integer, and `20!` the
largest factorial. Detect the edge with overflow builtins, never by
inspecting the wrapped result (§1).

**Exponentiation by squaring.** Write the exponent in binary. Then `xⁿ`
needs `⌊log₂ n⌋` squarings plus `popcount(n) − 1` multiplications: 10
operations for `2⁶²` against 62 for the course's `int_power`. The same
loop gives modular exponentiation (RSA, Diffie–Hellman), matrix powers
(Fibonacci in O(log n), and transfer matrices in statistical mechanics),
and the "doubling" trick of repeated squaring of `e^{AΔt}` in linear-system
simulation.

**Sieve vs trial division.** The course's `is_prime` costs `O(√n)` per
query, so `O(n√n)` to test everything up to n. The sieve of Eratosthenes
marks multiples of each prime p starting at p² and costs
`Σ_{p≤n} n/p = O(n log log n)` by Mertens' theorem. Use trial division for
one query and the sieve for a range.

### Worked example

```text
== 2. functions: Euclid/Lame, overflow limits, fast power, sieve ==
  gcd steps on Fibonacci pairs: gcd(F11,F10):9 gcd(F21,F20):19 gcd(F31,F30):29 gcd(F41,F40):39
  [ok] gcd(F(n+1), F(n)) takes n-1 steps; course gcd(48,36) == 12
  largest n with F(n) in long long: 92 (F = 7540113804746346429)
  largest n with n! in long long  : 20 (n! = 2432902008176640000)
  [ok] F(92) and 20! are the long long limits
  2^62: int_power uses 62 multiplications, squaring uses 10
  [ok] fast power agrees with int_power
  pi(100000) = 9592 by sieve, 9592 by course is_prime
  [ok] prime counting agrees: 9592
```

### Exercises

1. The course's `gcd` returns a negative result for `gcd(−48, 36)`. Why?
   Fix it, and state what `gcd(0, 0)` should be.
2. Rewrite `fibonacci` with 2×2 matrix exponentiation by squaring. Where
   does it overflow?
3. `int_power(2, 63)` is UB. Why? Make `int_power` detect overflow.

<details><summary>Hints</summary>

1. C's `%` truncates toward zero, so the remainder takes the sign of the
   dividend. Take absolute values first, using `unsigned` to survive
   `INT_MIN`. `gcd(0,0) = 0` by convention.
2. `[[1,1],[1,0]]ⁿ = [[F(n+1),F(n)],[F(n),F(n−1)]]`. The intermediate
   `F(n+1)` overflows one step earlier than `F(n)`.
3. `2⁶³ > LLONG_MAX`, so the last multiplication overflows a signed type.
   Use `__builtin_mul_overflow` or check `result > LLONG_MAX / base` first.

</details>

### Test sketch

```text
test gcd:      for (a,b) in random pairs: g = gcd(a,b); assert a % g == 0 and b % g == 0 and gcd(a/g, b/g) == 1
test lame:     assert gcd_steps(F(n+1), F(n)) == n - 1 for n in 2..45
test limits:   assert fibonacci(92) == 7540113804746346429; assert factorial(20) == 2432902008176640000
test primes:   assert count(is_prime(i) for i < 1e5) == 9592 == sieve_count(1e5)
```

---

## Chapter 3 — Arrays & Strings

### Theory

**Array decay** (§6.3.2.1p3). Except as the operand of `sizeof`, `_Alignof`
or unary `&`, or as a string literal initializing an array, an expression
of type "array of T" is converted to "pointer to T" pointing at element 0.
Two consequences:

- A parameter declared `int arr[10]` **is** `int *arr` (§6.7.6.3p7). The
  10 is ignored, and `sizeof arr` inside the function gives the pointer
  size. GCC flags `sizeof` on an array parameter with
  `-Wsizeof-array-argument`. `int arr[static 10]` (C99) adds a promise of
  at least 10 elements that compilers may check at call sites.
- `arr` and `&arr` have the same address but different types: `int *`
  versus `int (*)[10]`. Arithmetic scales by the pointed-to type, so
  `&arr + 1` is 40 bytes further on and `arr + 1` is 4.

`arr[i]` is defined as `*(arr + i)` (§6.5.2.1), which is why `i[arr]` also
compiles. Multi-dimensional arrays are arrays of arrays, and decay applies
once: `int m[3][3]` decays to `int (*)[3]`.

**Strings are a protocol, not a type.** A C string is a `char` array whose
length is discovered by scanning for `'\0'`. Every length query is O(n).
The classic failure is `for (i = 0; i < strlen(s); i++)`: the compiler can
hoist `strlen` only if it can prove the loop body does not modify `s`,
which it often cannot. Repeated `strcat` onto a growing buffer is the same
trap: each call rescans the destination, so appending k pieces is O(k²)
("Schlemiel the painter"). Length-prefixed strings, or tracking the end
pointer as `stpcpy` returns it, fix both.

**The `unsigned char` rule.** `<ctype.h>` functions take an `int` that must
be `EOF` or representable as `unsigned char` (§7.4p1). On platforms where
plain `char` is signed (x86 Linux), a byte like `0xE9` is −23, and passing
it unconverted is UB. The course casts correctly everywhere, and
`my_strcmp` compares as `unsigned char`, as `strcmp` must (§7.24.4p1).

### Worked example

```text
== 3. arrays & strings: decay, array pointers, Schlemiel ==
  sizeof arr in caller = 40; inside f(int arr[10]) arr has type int * (8 bytes)
  [ok] the parameter is a pointer: length lost
  [ok] &arr + 1 steps a whole array (40 bytes); arr + 1 steps one int
  [ok] same address, different types
  bytes scanned, strlen in condition: 4004001; hoisted: 2001
  [ok] n=2000: (n+1)^2 vs n+1
  [ok] my_strcpy + my_strcat
  [ok] my_strcmp compares as unsigned char, like strcmp
  [ok] palindrome and empty-string edges
  [ok] count_words state machine
```

The decay check uses `_Generic(arr, int *: true, default: false)` inside
the function. It proves the parameter's type without triggering the GCC
warning that `sizeof arr` would.

**Fixed while reviewing**: `array_reverse(arr, 0)` computed
`j = len − 1 = SIZE_MAX` and then read `arr[SIZE_MAX]`. `string_reverse`
guarded against this with `len > 0`, but `array_reverse` did not; it now
returns early for `len < 2`.

### Exercises

1. Write `my_strlcpy(dst, src, size)` with BSD semantics: always
   NUL-terminate, and return `strlen(src)` so the caller can detect
   truncation.
2. Why does `sizeof "abc"` equal 4, while `sizeof (char *)"abc"` equals 8?
3. Implement `count_words` for UTF-8 input, counting code points rather
   than bytes. Which byte patterns start a code point?

<details><summary>Hints</summary>

1. Copy `min(strlen(src), size − 1)` bytes, then write `'\0'` if
   `size > 0`.
2. A string literal is an array `char[4]`, and `sizeof` does not decay it.
3. Every byte that is not `10xxxxxx` starts a code point.

</details>

### Test sketch

```text
test reverse_edges: array_reverse(NULL, 0) is a no-op; array_reverse(a, 1) unchanged
test strcmp_sign:   sign(my_strcmp(x, y)) == sign(strcmp(x, y)) for random byte strings incl. 0x80..0xFF
test strlen_hoist:  instrumented strlen called once per loop  (performance regression test)
fuzz:               libFuzzer/AFL on count_words, is_palindrome with ASan enabled
```

---

## Chapter 4 — Matrices

### Theory

**Row-major layout.** `int m[R][C]` is `R` arrays of `C` ints, stored
contiguously, so `&m[r][c] == (char *)m + (r·C + c)·sizeof(int)`. One
subtlety: forming `&m[0][0] + r*C + c` and dereferencing it for `r > 0`
is formally UB, because pointer arithmetic is only defined within the
array the pointer points into, which is the *row* `m[0]`. Computing through
`(char *)m`, i.e. through the whole object, is fine. Real compilers rarely
punish this, but sanitizers and provenance-aware tools can.

**Variable-length array parameters** (C99, optional since C11, test
`__STDC_NO_VLA__`). The signature `void f(size_t n, double a[n][n])` makes
`a[r][c]` index a runtime-sized matrix. `double (*h)[n] = malloc(sizeof
double[n][n])` allocates one contiguous block with 2-D indexing, which
beats an array of row pointers on locality and needs a single `free`.
Avoid VLAs as *automatic* variables: they put an unbounded allocation on
the stack.

**The `const` quirk.** Before C23, `int (*)[N]` does not convert implicitly
to `const int (*)[N]`: the qualifier is on the element of the pointed-to
array, and the rules only allowed adding qualifiers at the first level.
That is why the course's matrix functions take non-`const` parameters.
C23 fixed it.

**Cache and blocking.** For `C = AB` with N×N doubles, the `ijk` loop
walks `B` column-wise, with stride `8N` bytes, and touches a new cache
line per multiply once N is large. Reordering to `ikj` makes the inner
loop stream along rows of both `B` and `C`. Blocking (tiling) into b×b
tiles that fit in cache cuts memory traffic from O(N³) to O(N³/b). The
arithmetic intensity, flops per byte moved, is what separates 1 GFLOP/s
from 100 GFLOP/s on the same machine. BLAS libraries also add register
blocking and SIMD.

**Physics.** `<complex.h>` (C99) gives `double complex` and `I`. The Pauli
matrices satisfy `σ_x σ_y = iσ_z`, `σ_i² = 1` and `[σ_x, σ_y] = 2iσ_z`, the
su(2) algebra of spin-½. With entries in {0, ±1, ±i} every product is exact
in floating point, so the test can demand *exact* equality. A well-chosen
test case has an exactly representable answer.

### Worked example

```text
== 4. matrices: row-major layout, VLA parameters, Pauli matrices ==
  [ok] &m[r][c] == (char *)m + (r*N + c)*sizeof(int)
  [ok] course multiply/transpose satisfy (AB)^T = B^T A^T
  [ok] double (*h)[n]: h[r][c] indexing on one heap block
  [ok] sx sy = i sz, sx^2 = 1, [sx, sy] = 2i sz (exact in complex double)
```

`(AB)ᵀ = BᵀAᵀ` is checked with the course's `matrix_multiply` and
`matrix_transpose` on a non-symmetric pair. An identity-matrix test, like
the course demo's `a * identity`, cannot catch a transposed index.

### Exercises

1. Make `matrix_multiply` generic in size with VLA parameters, and verify
   it against the fixed-size version.
2. Time `ijk` vs `ikj` for N = 1024 without sanitizers. Explain the ratio
   in cache lines touched per inner iteration.
3. Verify `exp(−iθσ_z/2)` rotates spin expectation values by θ about z:
   build it with `cexp` and check `U σ_x U† = cos θ σ_x + sin θ σ_y`.

<details><summary>Hints</summary>

1. `void mm(size_t n, int a[n][n], int b[n][n], int out[n][n])`.
2. `ijk`: one new line of B per iteration (stride 8 KiB). `ikj`: one new
   line every 8 iterations, for each of B and C.
3. U is diagonal with entries `e^{∓iθ/2}`. The check is exact up to the
   rounding in `cos` and `sin`.

</details>

### Test sketch

```text
property transpose_involution: transpose(transpose(A)) == A
property product_transpose:    transpose(A*B) == transpose(B)*transpose(A) for random int matrices
property identity:             A*I == I*A == A
test pauli_algebra:            exact equality, no tolerance
```

---

## Chapter 5 — Pointers

### Theory

**Pointer arithmetic is defined only inside an array** (§6.5.6p8). For a
pointer into an array of n elements, `p + k` is valid for results from the
start to one past the end. A one-past-the-end pointer may be formed and
compared but not dereferenced. Anything else is UB, even if never
dereferenced: `p − 1` at the start, or `p + 2` past the end. Subtraction
is defined only between pointers into the same array, and yields
`ptrdiff_t`.

**Provenance.** A pointer is not just an address. It carries the identity
of the object it was derived from. The standard says a one-past-the-end
pointer *may compare equal* to the address of an adjacent object
(§6.5.9p6). Even when it does, writing through it is UB, because it was
derived from the first object:

```c
struct { int x[4]; int y[4]; } pair;
int *past_x = pair.x + 4;     /* == pair.y on this machine — still not a pointer to y */
```

```text
  pair.x + 4 == pair.y ? yes (same bits, different provenance)
```

Optimizers rely on this. If `p` was derived from `x`, a store through `p`
cannot modify `y`, so cached values of `y` survive. Memarian, Sewell et
al. formalized the rules (the PNVI-ae-udi model). The C committee is
standardizing them as a technical specification. Integer round-trips
(`(int *)(uintptr_t)p`) are where the rules are subtle.

**`restrict`** (§6.7.3.1) is a promise: during the block, the object
reached through a `restrict` pointer is accessed only through that
pointer. It lets the compiler vectorize `void axpy(size_t n, double a,
const double *restrict x, double *restrict y)` without runtime overlap
checks. This is why `memcpy` (whose parameters are `restrict`) has
undefined behaviour on overlap and `memmove` does not.

**Function pointers** have their own address space conceptually. ISO C
does not allow converting them to `void *`, although POSIX `dlsym`
requires it to work. Calling through a pointer of the wrong function type
is UB, and is exactly what Control-Flow Integrity (`-fsanitize=cfi` in
Clang) checks.

### Worked example

```text
== 5. pointers: arithmetic scaling, provenance, dispatch ==
  p+1 advances: int 4, double 8, Student 48 bytes
  [ok] arithmetic scales by sizeof
  pair.x + 4 == pair.y ? yes (same bits, different provenance)
  [ok] one-past-the-end is a valid pointer value for arithmetic
  [ok] course find_max_ptr returns &arr[1]; apply_operation dispatches
```

### Exercises

1. Is `for (int *p = a + n - 1; p >= a; p--)` correct? Rewrite it so that
   it is.
2. Write `axpy` with and without `restrict` and compare `gcc -O3 -S`
   output. Find the runtime overlap check in the version without.
3. Explain why `memmove` can be implemented with a single comparison of
   the two pointers in practice, but not in strictly conforming C.

<details><summary>Hints</summary>

1. The final `p--` forms `a − 1`: UB. Use
   `for (int *p = a + n; p-- > a; )`.
2. Look for a comparison of `x + n` against `y` before the vector loop.
3. Relational comparison of pointers into *different* objects is UB
   (§6.5.8p5). Real implementations compare as integers, which the
   implementation itself is allowed to do.

</details>

### Test sketch

```text
test find_max_ptr:     returns &arr[argmax]; ties -> first occurrence; writing through it updates arr
test dispatch_table:   every entry's fn(9,4) matches the direct call
sanitizer job:         -fsanitize=address,pointer-compare,pointer-subtract catches cross-object comparisons
```

---

## Chapter 6 — Structs, Enums, Unions

### Theory

**Layout rules.** Members are laid out in declaration order (§6.7.2.1p15).
Each sits at an offset that is a multiple of its alignment, the first is
at offset 0, and the struct's alignment is the maximum of its members'.
Its size is rounded up to a multiple of that alignment, so that arrays of
the struct keep every element aligned. The compiler never reorders
members. Padding is therefore a design decision made by the programmer:

```text
struct { char a; double b; char c; }   a@0, pad 1..7, b@8, c@16, pad 17..23   -> 24 bytes
struct { double b; char a; char c; }   b@0, a@8, c@9, pad 10..15              -> 16 bytes
```

Sorting members by decreasing alignment minimizes padding. The course's
`Student` (`char[32]`, `int`, `double`) has 4 padding bytes after `id`.
`TaggedValue` is 16 bytes: a 4-byte enum tag, 4 bytes of padding, and an
8-byte union. Use `offsetof` and `_Alignof` instead of guessing, and pin
layouts that cross a boundary (files, the network, hardware registers)
with `_Static_assert`.

**Why alignment exists.** Aligned loads never straddle a cache line or a
page. x86 tolerates misalignment at a cost, but some ARM, SPARC and
atomic operations fault on it. `max_align_t` (16 on x86-64) is the
alignment `malloc` guarantees.

**Strict aliasing** (§6.5p7). An object may be accessed only through an
lvalue of its *effective type* (with qualifier and signedness variants),
an aggregate or union containing it, or a **character type**. The
optimizer reads this as: *an `int *` and a `float *` never point to the
same memory*. GCC 13 at `-O2`:

```c
int alias(int *i, float *f) { *i = 1; *f = 2.0f; return *i; }
```

```text
alias:                                   ; with -fno-strict-aliasing:
	mov	DWORD PTR [rdi], 1               ;   mov DWORD PTR [rdi], 1
	mov	eax, 1                           ;   mov DWORD PTR [rsi], 0x40000000
	mov	DWORD PTR [rsi], 0x40000000      ;   mov eax, DWORD PTR [rdi]   <- reload
	ret                                      ;   ret
```

With strict aliasing the function returns the constant 1 even if `i == f`.
The Linux kernel builds with `-fno-strict-aliasing` for exactly this
reason. The legal ways to reinterpret bytes are:

- `memcpy` into an object of the other type. Compilers turn a 4-byte
  `memcpy` into a register move, so it costs nothing.
- A **union** (C11 footnote 95 blesses reading a member other than the one
  last written). This is not allowed in C++, where `std::bit_cast` is the
  tool.
- Access through `unsigned char *`, which is always allowed.

The famous fast inverse square root (`i = 0x5f3759df − (i >> 1)`) was
originally written with `*(long *)&y`. That is UB, and it was also wrong
on LP64, where `long` is 64 bits. The example reimplements it with
`memcpy`.

**Unions as sum types.** A tagged union is a discriminated sum type, like
Rust's `enum` or C++'s `std::variant`, but the tag-member correspondence
is maintained by hand. Generate the `switch` over tags with `-Wswitch-enum`
so that adding a variant breaks the build in every place that must handle
it.

### Worked example

```text
== 6. structs: padding, alignment, unions, strict aliasing ==
  Student: size 48, align 8; offsets name 0, id 32, gpa 40
  {char, double, char} = 24 bytes; {double, char, char} = 16 bytes
  TaggedValue = 16 bytes (tag 4 + pad + union 8); max_align_t align 16
  [ok] every member aligned; size is a multiple of the alignment
  [ok] ordering members by decreasing alignment removes padding
  Student has 4 padding bytes between id and gpa
  bits of 1.0f: memcpy 0x3f800000, union 0x3f800000
  [ok] both legal punning routes agree
  fast inverse sqrt (memcpy pun + 1 Newton step): max rel error 0.00175
  [ok] within 0.2% everywhere
```

`0x3f800000` decodes as sign 0, biased exponent 127 (2⁰) and fraction 0:
exactly 1.0. The 0.175% maximum error of the magic-constant estimate after
one Newton step matches the published analysis of the constant.

### Exercises

1. Reorder `struct { char tag; double v; short s; char flag; int n; }` to
   minimize its size. What is the minimum, and is it unique?
2. Write `uint32_t load_le32(const unsigned char *p)` without UB, and show
   that `gcc -O2` compiles it to a single `mov`.
3. Explain why `char` may alias anything but `int8_t` is not guaranteed to
   (hint: `int8_t` is a typedef, but of what?).

<details><summary>Hints</summary>

1. `double, int, short, char, char`: 8 + 4 + 2 + 1 + 1 = 16. Any order
   with decreasing alignment ties.
2. Shift and OR four bytes. GCC recognizes the idiom.
3. It is almost always `signed char`, a character type. But the standard
   does not require `int8_t` to be a character type, so portable code
   should use `unsigned char`.

</details>

### Test sketch

```text
static_assert(sizeof(Student) == 48 && offsetof(Student, gpa) == 40, "on-disk layout changed")
test punning:  bits(1.0f) == 0x3f800000 via memcpy and via union
CI:            build twice, -O2 and -O2 -fno-strict-aliasing; identical test results required
```

---

## Chapter 7 — Dynamic Memory

### Theory

**What `malloc` does underneath (glibc's ptmalloc2).** The heap is a
sequence of **chunks**. Each in-use chunk is preceded by an 8-byte size
field whose low 3 bits are flags (`PREV_INUSE`, `IS_MMAPPED`,
`NON_MAIN_ARENA`). While the *previous* chunk is in use, the current
chunk's `prev_size` slot is part of that previous chunk's payload. Chunks
are 16-byte aligned with a minimum size of 32 bytes on 64-bit systems.
Measured with `malloc_usable_size` on this machine (glibc 2.39):

```text
malloc(1): usable 24, next block +32
malloc(24): usable 24, next block +32
malloc(25): usable 40, next block +48
malloc(100): usable 104, next block +112
malloc(1000): usable 1000, next block +1008
```

`malloc(100)` therefore consumes 112 bytes, and a 16-byte linked-list node
consumes 32. Freed chunks go into bins:

- **tcache**: per-thread singly linked caches of recently freed small
  chunks, by default up to 7 per size class (since glibc 2.26). No locking.
- **fastbins**: small chunks kept unmerged for quick reuse.
- **unsorted, small and large bins**: doubly linked lists. Neighbours are
  coalesced via the boundary tags, and large bins are sorted by size for
  best-fit.
- The **top chunk** is extended with `brk`. Requests at or above the
  **mmap threshold** (128 KiB initially, adjusted dynamically) get their
  own `mmap` and are returned to the OS on `free`.

Each thread contends for an **arena**. glibc creates more arenas under
contention, and allocators like jemalloc, tcmalloc and mimalloc use
per-thread or per-CPU caches more aggressively.

The example builds a **toy first-fit allocator** with the same skeleton:
16-byte headers, 16-byte rounding, splitting on allocation, and
coalescing on free. It shows *external fragmentation*: 3744 bytes are
free, but the largest hole is 3600, so a 3744-byte request fails. One
subtle point: the arena is obtained from `malloc`, not declared as a
`static unsigned char[4096]`. A declared `unsigned char` array has that
effective type for ever, and storing `BlockHeader`s into it would break
strict aliasing (§6). Memory from `malloc` has no declared type, so its
effective type is set by the first store.

**The amortized-doubling proof.** Let pushes cost 1 plus `size` element
copies when the vector grows. Use the potential function

```text
Φ = 2·size − capacity      (≥ 0 once the vector is at least half full)
```

- A push with no growth: actual cost 1, ΔΦ = +2, amortized cost 3.
- A push that grows: before it, `size = cap`, so Φ = cap. Actual cost is
  `cap` copies + 1. After it, `size = cap + 1` and capacity is `2cap`, so
  Φ = 2. ΔΦ = 2 − cap, and the amortized cost is `cap + 1 + 2 − cap = 3`.

So n pushes cost at most `3n + Φ₀`: **O(1) amortized**. More directly,
total copies are `4 + 8 + … + cap/2 < cap ≤ 2n`. For a general growth
factor g, the copies per push tend to `1/(g − 1)`: 1 for doubling and 2
for 1.5×. Additive growth (`cap += k`) copies `≈ n²/(2k)` elements, which
is quadratic. Why do many libraries (MSVC, folly) pick 1.5? With g < φ ≈
1.618, the sum of all previously freed buffers eventually exceeds the next
request, so a coalescing allocator can *reuse* that memory. With g = 2 it
never can, since `1 + 2 + … + 2^{k−1} < 2^k`.

**`n * size` overflow.** `malloc(n * sizeof(int))` with a huge `n` wraps
modulo 2⁶⁴ to a small number. The allocation succeeds and the subsequent
writes overflow the heap. `calloc` must check the product itself (glibc
does), and `reallocarray` (glibc 2.26, BSD) adds the check to `realloc`.

### Worked example

```text
== 7. dynamic memory: a toy allocator, amortized doubling ==
  alloc 100/200/100 -> offsets 16, 144, 368 (16-byte header + rounding to 16)
  [ok] payload offsets reflect headers and 16-byte rounding
  [ok] first fit reuses the freed 208-byte hole for a 150-byte request
  after free(a): 5 blocks, 3744 bytes free, largest hole 3600
  [ok] external fragmentation: total free bytes cannot be served as one block
  after freeing everything: 1 block, 4080 bytes free
  [ok] coalescing restores one block
  course vec_push x 10^6: 19 reallocations, final capacity 1048576
  [ok] capacities 4, 8, ..., 2^20: 19 reallocations
  growth x2   :       1048572 element copies (1.05 per push), final capacity 1048576
  [ok] doubling: copies <= 2n
  growth x1.5 :       2099747 element copies (2.10 per push), final capacity 1049869
  growth +16  :   31249500000 element copies (31249.50 per push), final capacity 1000000
  [ok] additive growth is quadratic
  (SIZE_MAX/2 + 2) * sizeof(int) wraps to 4 bytes
  [ok] guard with n > SIZE_MAX / size before malloc
```

The measured ratios (1.05 and 2.10 copies per push) are close to the
asymptotic `1/(g−1)` values of 1 and 2. They sit slightly above because
n = 10⁶ lands just below a capacity boundary. Additive growth does
31 billion copies for one million pushes.

### Exercises

1. Add `vec_pop` with shrinking. Show that shrinking at `size = cap/2`
   allows a push/pop sequence costing Θ(n) per operation, and that
   shrinking at `cap/4` restores O(1) amortized.
2. Extend the toy allocator with a footer (boundary tag) so that `free`
   coalesces with the *previous* block in O(1) instead of rescanning the
   arena.
3. Prove the golden-ratio claim: with growth factor g, freed blocks
   `1, g, …, g^{k−2}` can hold `g^k` for large k iff `g < φ`.

<details><summary>Hints</summary>

1. Alternate push/pop exactly at the boundary. With `cap/4`, use
   `Φ = |2·size − cap|`.
2. Store the size at the end of each block too; `free` reads the
   preceding word to find the previous header.
3. The freed blocks sum to `(g^{k−1} − 1)/(g − 1)`. Compare with `g^k` as
   k → ∞: the condition is `g² − g − 1 < 0`, i.e. `g < φ`. Strictly, the
   current block `g^{k−1}` is still live during `realloc`; refine the sum
   accordingly.

</details>

### Test sketch

```text
test vec_growth:  after n pushes: size == n, capacity == 4 * 2^ceil(log2(n/4)), all values intact
test vec_oom:     with a failing allocator hook, vec_push returns false and the old buffer is intact
test arena:       random alloc/free sequences; invariants: blocks tile the arena exactly,
                  no two adjacent free blocks after free(), every payload 16-aligned
CI:               run under ASan + LSan (leaks fail the build) — as `make theory` does
```

---

## Chapter 8 — Data Structures

### Theory

**Caches decide data-structure performance.** Memory moves in 64-byte
**cache lines**. An L1 hit costs about 4 cycles, and a DRAM miss about
80–120 ns, the time for several hundred instructions. Three effects
separate an array from a linked list holding the same values:

1. **Density.** An `int` array puts 16 values per line. A course
   `ListNode` (`int` + pointer, padded to 16 bytes) puts 4. Allocated
   singly with `malloc`, each node takes a 32-byte chunk (§7), so 2 per
   line.
2. **Prefetching.** Sequential addresses are detected by the hardware
   prefetcher, which keeps many loads in flight. A list laid out in order
   in memory still benefits.
3. **Dependency chains.** Traversing a list is a chain of loads, each
   address coming from the previous load. When the nodes are scattered,
   every step is a full-latency miss with nothing to overlap it, often
   with a TLB miss on top. The array loop's loads are independent, so
   memory-level parallelism hides the latency. By Little's law, throughput
   = loads in flight / latency.

The example sums 2²² values three ways (with ASan instrumentation on, which
inflates absolute numbers but not the shape):

```text
  sum of 2^22 ints: array 1.53 ns/elem, list in order 2.99, list shuffled 116.10
```

The shuffled list costs about 116 ns per element. That is a DRAM round
trip per node, 76× the array. Production code uses arrays (`std::vector`,
open-addressing hash tables, B-trees, structure-of-arrays) for exactly
this reason. A list is worth its cost only for O(1) splicing with stable
addresses, and intrusive lists in kernels get that without the extra
allocation.

**Circular-buffer index math.** The course's queue stores `head` and
`size` and computes `(head + size) % CAP`. Storing `head` and `size`
(rather than `head` and `tail`) avoids the full/empty ambiguity, since
`head == tail` would mean either. Production rings use two further
tricks:

- **Power-of-two capacity**: `i % CAP` becomes `i & (CAP − 1)`, a single
  AND instead of a division (tens of cycles for a 64-bit `div`).
- **Free-running counters**: keep `head` and `tail` as unbounded `uint32_t`
  counters and never reduce them. Then `size = tail − head` is correct
  *even after the counters wrap past 2³²*, because unsigned subtraction is
  exact modulo 2³² (§1), as long as `size < 2³²`. The slot `i & (CAP−1)`
  stays consistent across the wrap only because `CAP` divides 2³². For a
  non-power-of-two capacity, free-running counters are wrong. In a
  single-producer/single-consumer ring the producer alone writes `tail`
  and the consumer alone writes `head`. With C11 `<stdatomic.h>`
  release/acquire ordering that is a lock-free queue (the Linux `kfifo`
  design).

**Signal processing.** The ring buffer *is* the delay line of an FIR
filter. An N-tap moving average kept as a running sum (add the new
sample, subtract the one leaving the window) has transfer function

```text
H(z) = (1/N) · (1 − z^{−N}) / (1 − z^{−1}),
```

whose zeros at `f = k·f_s/N` null those frequencies *exactly*. The example
feeds an `f_s/8` cosine through an 8-tap average and gets 3.9·10⁻¹⁶, which
is pure rounding. In floating point the running sum accumulates rounding
error over time (1.8·10⁻¹⁵ here). The integer CIC filter (Hogenauer)
relies on wraparound arithmetic: the integrator overflows, but modular
arithmetic makes the final difference exact. This is the defined unsigned
wrap of §1 used deliberately.

**Hashing.** djb2 is `h = 33h + c`. Modulo 16, 33 ≡ 1, so
`h mod 16 = (5381 + Σ bytes) mod 16`. The bucket depends only on the
*byte sum*, every anagram collides, and so does every key with the same
byte sum. The same holds for 32 buckets (33 ≡ 1 mod 32). Use a prime
bucket count, or apply a final mixing step (an "avalanche" finalizer)
before reducing. Chaining's expected chain length is the load factor
α = n/m. Lookups cost `1 + α/2` probes on a hit and `α` on a miss, so
tables resize when α passes a threshold, giving the same amortized
argument as §7.

**BSTs.** Inserting sorted keys builds a path: height n, O(n) operations.
Random insertion order gives expected height `~4.311 ln n`. The example
measures 24 for 1023 keys, against 10 for a perfect tree.

**Fixed while reviewing**: the course's
`bst_height` returned `1 + MAX(bst_height(l), bst_height(r))`. The macro
evaluates the winning recursive call **twice**, so the running time obeys
`T(h) = 2T(h−1) + …`, which is **2ʰ** on a degenerate tree. The first
draft of the example (1023 sorted keys) never finished. The course demo's
balanced 7-node tree hid the bug. The fix stores both heights in variables
first. This is the `MAX(i++, j)` lesson of §12, but with a recursive call
as the argument.

### Worked example

```text
== 8. data structures: ring buffers, cache behaviour, hashing ==
  course Queue: 3815 items through an 8-slot ring, head now 7
  [ok] FIFO order survives thousands of wraparounds
  ring tail wrapped to 60; running-sum vs direct max err 1.78e-15
  8-tap moving average of a fs/8 cosine: max |y| = 3.89e-16 (a spectral zero)
  [ok] size = tail - head is exact across the 2^32 wrap
  [ok] moving average nulls f = fs/N
  sum of 2^22 ints: array 1.53 ns/elem, list in order 2.99, list shuffled 116.10
  bytes per element: array 4, list node 16 (+ malloc header if allocated singly)
  [ok] all three traversals compute the same sum
  [ok] shuffled list is >3x slower than the array (measured 76.0x)
  djb2 % 16 of listen/silent/enlist/tinsel/inlets: all 4
  [ok] anagrams collide in 16 and 32 buckets (33 = 1 mod 32)
  BST of 1023 keys: height 1023 sorted, 24 shuffled (perfect: 10)
  [ok] sorted input degenerates to a list
```

The free-running ring starts both counters at `UINT32_MAX − 3`, so the
wrap happens within the first four pushes. After 64 pushes `tail` reads
60. The course's own `Queue` demo never wraps (4 items in 8 slots); the
example pushes 3815 items through it in random bursts.

### Exercises

1. Convert the course `Queue` to free-running `uint32_t` counters with a
   power-of-two mask. What must change if `QUEUE_CAPACITY` becomes 10?
2. Make the SPSC ring lock-free with `<stdatomic.h>`. Which loads need
   `memory_order_acquire`, and which stores `memory_order_release`?
3. Replace djb2 with FNV-1a plus a finalizer and measure the
   chi-square statistic of bucket counts for 10⁵ real words, at 16
   buckets.
4. Predict the ns/element of the shuffled list on your machine from its
   DRAM latency. Then reduce it by prefetching `p->next->next`.

<details><summary>Hints</summary>

1. With 10 slots, 2³² mod 10 ≠ 0, so the index jumps at the wrap. Reduce
   the counters mod 10 (a branch or `%`) or keep `head`/`size`.
2. Producer: write the slot, then store `tail` with release. Consumer: load
   `tail` with acquire, read the slot, then store `head` with release. And
   symmetrically for the producer reading `head`.
3. Expect χ² ≈ 15 ± 5.5 (15 degrees of freedom) for a good hash.
4. Prefetching hides about one level of the dependency chain, at most a
   2× gain on a pure chase. Converting to an array is the real fix.

</details>

### Test sketch

```text
property queue_fifo:      random enqueue/dequeue bursts vs a reference model (array + two indices)
test ring_wrap:           start counters at UINT32_MAX - 3; 64 pushes; size and contents exact
test list_ops:            reverse(reverse(L)) == L; delete head/middle/tail/missing; free leaves head == NULL
test bst_height_perf:     1e4 sorted inserts; bst_height completes in < 10 ms   (regression test for the MAX bug)
test hash_dist:           chi2 of bucket counts below threshold for a word list
```

---

## Chapter 9 — Algorithms

### Theory

**The comparison lower bound.** A comparison sort is a binary decision
tree with at least `n!` leaves, so its worst case needs
`⌈log₂ n!⌉ ≈ n log₂ n − 1.443n` comparisons. For n = 8 that is 16. Top-down
merge sort uses at most `n⌈log₂ n⌉ − 2^{⌈log₂ n⌉} + 1 = 17` comparisons for
n = 8. The example confirms that 17 is attained by running all 40,320
permutations through an instrumented copy of the course algorithm,
cross-checked against the course's `merge_sort`. Merge-insertion
(Ford–Johnson) reaches 16 for n = 8, and no algorithm can do better.

**Inversions and insertion sort.** An inversion is a pair `i < j` with
`a[i] > a[j]`. Each shift in insertion sort swaps one adjacent inverted
pair, removing exactly one inversion. So the shift count *equals* the
inversion count I, and the running time is `Θ(n + I)`. That is why
insertion sort is the right choice for nearly sorted data, and why hybrid
sorts use it for small runs. A random permutation has `n(n−1)/4` expected
inversions.

**Bubble vs selection, by writes.** Selection sort does at most n−1 swaps,
which matters when writes are expensive (flash memory, or large records
moved by value). Bubble sort's swaps equal I.

**The comparator contract.** `qsort` requires a *strict weak ordering*:
consistent, antisymmetric, transitive. `return x − y` overflows for
`INT_MIN − 1`. That is UB, and in practice it wraps to `INT_MAX`, a
positive result that claims `INT_MIN > 1`. A comparator that violates
transitivity can make some `qsort` implementations read or write out of
bounds. Qualys reported exactly this memory corruption in glibc's `qsort`
in 2024. The course's
`(x > y) − (x < y)` is correct and compiles to branch-free code.

**Stability** is a property of the *algorithm*, not the data. The course's
merge uses `<=`, which takes from the left run on ties, so it is stable.
`qsort` gives no stability guarantee.

### Worked example

```text
== 9. algorithms: lower bound, inversions, comparator overflow ==
  merge sort over all 40320 permutations of 8: worst 17, mean 15.733 comparisons
  information bound ceil(log2 8!) = 16
  [ok] worst case 17 = n lg n - n + 1; lower bound 16; course merge_sort agrees
  random 100 ints: 2563 inversions, 2563 insertion-sort shifts
  [ok] each shift removes exactly one inversion
  INT_MIN - 1 = -2147483649; truncated to int = 2147483647 (positive!)
  [ok] x - y would rank INT_MIN above 1; course comparator is right
```

2563 inversions in 100 random values is close to the expected
`n(n−1)/4 = 2475`. The standard deviation for a random permutation is
`√(n(n−1)(2n+5)/72) ≈ 168`, so this is half a standard deviation high.
Values drawn from 0..999 contain a few ties, which remove a handful of
inversions.

### Exercises

1. Count inversions in O(n log n) by instrumenting merge: when taking from
   the right run, how many inversions does that one element resolve?
2. Make `merge_sort` bottom-up (no recursion). Is it still stable? Does
   its comparison count on all permutations of 8 change?
3. Write a test that detects a non-transitive comparator by checking
   random triples.

<details><summary>Hints</summary>

1. `mid − i`: every element still in the left run is larger.
2. Yes, it is still stable. For n = 8 the merges are identical, so the
   count is the same. For n not a power of two the runs differ.
3. For random x, y, z: `cmp(x,y) < 0 && cmp(y,z) < 0` implies
   `cmp(x,z) < 0`.

</details>

### Test sketch

```text
property sorts:          for each sort in {bubble, selection, insertion, merge}: out == reference sort, same multiset
property stability:      merge_sort on (key, original_index) pairs keeps indices increasing within equal keys
test exhaustive_small:   all permutations of n <= 8 for every algorithm
test comparator:         compare_ints_asc(&INT_MIN, &INT_MAX) < 0 and antisymmetry over extreme values
```

---

## Chapter 10 — File I/O

### Theory

**Streams and buffering.** A `FILE *` wraps a file descriptor with a
user-space buffer. It is fully buffered for files, line-buffered for
terminals, and unbuffered for `stderr`. `fwrite` usually only copies into
that buffer, and the `write(2)` system call happens on `fflush`,
`fclose`, or when the buffer fills. This is why a crash loses output, and
why *checking `fclose`'s return value* matters: a write error can surface
only at close. Even after `fclose` the data may sit in the OS page cache.
Durability needs `fsync`. `theory_examples.c` sets `stdout` to
line-buffered so that CI logs show progress if a test hangs (one did,
§8).

**Raw struct dumps are an ABI, not a format.** `fwrite(&student,
sizeof(Student), 1, f)` writes whatever bytes the struct holds: the
host's endianness, the host's padding, and the *contents of padding
bytes*, which for an automatic struct are indeterminate. That leaks stack
memory into files (CERT rule DCL39-C). Here `id = 1001 = 0x3e9` appears as
`e9 03 00 00` (little-endian), followed by 4 padding bytes. A portable
format defines every byte. The example's wire format is 44 bytes: the
name, `id` as `u32` little-endian, and `gpa` as the IEEE 754 bit pattern
in `u64` little-endian. It is encoded with shifts, so it is independent
of host endianness. Protocol buffers, CBOR and HDF5 are industrial
versions of the same idea. HDF5 and NetCDF also record the layout in a
self-describing header, which is why simulation output written decades
ago is still readable.

**Text vs binary mode** only matters on systems that translate newlines
(Windows). On POSIX `"rb"` and `"r"` are identical. Always use `"b"` for
binary data anyway, for portability.

### Worked example

```text
== 10. file I/O: raw struct bytes vs an explicit wire format ==
  fwrite(Student) wrote 48 bytes; id at offset 32: e9 03 00 00; bytes 36..39 = padding
  this machine is little-endian
  [ok] 1001 = 0x3e9 stored little-endian; raw dump includes padding
  [ok] explicit 44-byte little-endian encoding round-trips on any host
```

The example `memset`s the struct to zero before filling it, so the padding
written by `fwrite` is deterministic. Without that, the four bytes at
offsets 36–39 would be whatever was on the stack. It uses `tmpfile()`, so
it leaves nothing behind.

### Exercises

1. Make `save_students_binary` portable: write a 4-byte magic number, a
   version, a record count, then the 44-byte records. What must
   `load_students_binary` validate?
2. Why does `fread(out, sizeof *out, max, f)` returning fewer than `max`
   not by itself mean an error? Distinguish with `feof` and `ferror`.
3. Measure the cost of `fflush` after every line for 10⁵ lines vs once at
   the end. Explain the difference in system calls (`strace -c`).

<details><summary>Hints</summary>

1. Magic, version ≤ supported, count × 44 ≤ remaining file size, a
   NUL-terminated name within 32 bytes, and a finite `gpa`.
2. A short count at end-of-file is normal. `ferror` distinguishes a real
   I/O error.
3. One `write(2)` per line against about one per 4 KiB buffer.

</details>

### Test sketch

```text
test roundtrip:     encode -> decode == original (memcmp after memset-zeroed construction)
test golden_bytes:  encode(alice) == the 44 known bytes (fixed test vector, catches endianness regressions)
test truncated:     loading a file cut mid-record returns the complete records only
test fclose_error:  write to /dev/full; assert fclose (or fflush) reports ENOSPC
```

---

## Chapter 11 — Bit Manipulation

### Theory

**Rules.** Shifting by a negative amount or by ≥ the width of the promoted
type is UB (§6.5.7p3), so `1u << 32` is UB for a 32-bit `unsigned`.
Left-shifting a negative signed value is UB, and right-shifting one is
implementation-defined (arithmetic on every mainstream compiler). Hence
the course rule: bit work happens on unsigned types.

**Identities from two's complement.** For unsigned `x`, `−x = ~x + 1`
(mod 2ᴺ), which gives:

- `x & (x − 1)` clears the lowest set bit (Kernighan's popcount runs once
  per set bit).
- `x & −x` isolates the lowest set bit. Fenwick trees are built on it.
- `x ^ (x >> 1)` is the reflected Gray code: successive codes differ in
  one bit. Rotary encoders use it so a misread is off by one position, not
  arbitrarily.

**Popcount three ways.** Kernighan's loop costs O(set bits). The SWAR
(SIMD-within-a-register) version costs O(log w) operations: it adds
adjacent 1-, 2- and 4-bit fields in parallel, then sums bytes with a
multiply. Hardware `POPCNT` (behind `__builtin_popcount` with `-mpopcnt`,
or C23 `stdc_count_ones`) costs one instruction. All three are checked
equal on 65,536 words.

**Bit reversal and the FFT.** The radix-2 Cooley–Tukey FFT splits a DFT of
size N into even- and odd-indexed halves, recursively. Unrolled, the input
ends up permuted by **bit-reversal of the index**: element `i` goes to
position `rev(i)`, so for N = 16, index 1 = `0001` goes to `1000` = 8.
After that permutation, `log₂ N` passes of butterflies
`(u, v) → (u + wv, u − wv)` compute the transform in `O(N log N)` instead
of the DFT's `O(N²)`. The example checks it against the naive DFT and
verifies **Parseval's theorem**, `Σ|x_n|² = (1/N) Σ|X_k|²`. This is energy
conservation, and the statement that the DFT is (up to √N) a unitary
change of basis. A sine of amplitude 1 at bin 3 and a cosine of 0.5 at
bin 5 give `|X₃| = N/2 = 8` and `|X₅| = 0.5·N/2 = 4`.

### Worked example

```text
== 11. bits: popcount, lowest set bit, bit-reversal FFT ==
  [ok] Kernighan == SWAR == __builtin_popcount on 65536 words
  [ok] x & -x isolates the lowest set bit; x & (x-1) clears it
  [ok] Gray code: successive codes differ in exactly one bit
  bit_reverse(1, 4 bits) = 8; FFT vs naive DFT max error 2.66e-14
  |X[3]| = 8.000000, |X[5]| = 4.000000; Parseval: sum|x|^2 = 10.000000, sum|X|^2/N = 10.000000
  [ok] radix-2 FFT matches the DFT; energy is conserved (Parseval)
```

### Exercises

1. Implement a 64-bit bitset with `set`, `test`, `count` and
   `next_set(from)` using `x & −x` and count-trailing-zeros.
2. Replace the per-index `bit_reverse` with the incremental reversed
   counter used in production FFTs (an O(1) amortized update).
3. Show that `x & (x − 1) == 0` also accepts 0 and explain why
   `is_power_of_two` tests `x != 0` separately.

<details><summary>Hints</summary>

1. `next_set`: mask off the bits below `from`, then `__builtin_ctzll` on
   the first nonzero word.
2. Increment from the top bit: flip bits from the MSB down until one flips
   0 → 1.
3. `0 & (0 − 1) = 0 & UINT_MAX = 0`.

</details>

### Test sketch

```text
property popcount:   count_set_bits(x) == popcount_swar(x) == builtin for 1e6 random words + edge words (0, ~0u, 1<<31)
property gray:       popcount(gray(i) ^ gray(i+1)) == 1 for all i < 2^16
test fft:            impulse -> flat spectrum; DC -> single bin; max |fft - dft| < 1e-12; Parseval to 1e-12
UB guard:            UBSan job catches shift_exponent >= width in set_bit(v, 32)
```

---

## Chapter 12 — Advanced Topics

### Theory

**Variadic functions and default argument promotions** (§6.5.2.2p6–7).
Arguments matching `...` undergo the *default argument promotions*:
integer promotions, and `float → double`. Inside the function, therefore,
`va_arg(ap, float)`, `va_arg(ap, char)` and `va_arg(ap, short)` are UB.
Read `double` and `int`. `printf("%f", 1.0f)` works for the same reason.
Since nothing checks argument types at run time, GCC's
`__attribute__((format(printf, …)))` brings compile-time checking to your
own printf-like functions.

**Macros evaluate their arguments as many times as they appear.**
`MAX(i++, j)` expands to `((i++) > (j) ? (i++) : (j))`. The `?:` sequences
the condition, so this is *defined*, but `i` is incremented twice and the
result is 6, not 5. The course had the costly version of this bug:
`MAX(bst_height(l), bst_height(r))` doubled a recursive call and made
`bst_height` exponential (§8). C11's `_Generic` and `static inline`
functions remove most reasons to write function-like macros. GCC's
statement expressions with `__typeof__` give a single-evaluation `MAX`, at
the price of portability.

**Interfaces as structs of function pointers.** C has no classes, but it
has everything needed for *runtime polymorphism*. This is how the Linux
kernel (`struct file_operations`), SQLite (the VFS `sqlite3_io_methods`)
and CPython (type slots) build extensible systems:

```c
typedef struct System System;
typedef struct {                       /* the vtable: one per implementation */
    const char *name;
    double (*accel)(const System *self, double x);
    double (*energy)(const System *self, double x, double v);
} SystemVtbl;
struct System { const SystemVtbl *vt; };   /* the interface: a vtable pointer */

typedef struct { System base; double omega2; } Harmonic;   /* an implementation */

static double harmonic_accel(const System *self, double x)
{
    const Harmonic *h = (const Harmonic *)self;   /* downcast */
    return -h->omega2 * x;
}
static const SystemVtbl HARMONIC_VT = { "harmonic", harmonic_accel, harmonic_energy };
```

The downcast is legal because of §6.7.2.1p15: *a pointer to a structure,
suitably converted, points to its initial member, and vice versa*. Putting
`base` first is the C version of single inheritance. Linux's
`container_of` generalizes it to a member at any offset by subtracting
`offsetof`. Making vtables `static const` puts them in read-only memory,
so an attacker who overwrites a heap object can redirect its vtable pointer
but cannot rewrite the vtable itself.

The example defines **two interfaces**. `System` is a Hamiltonian system,
with implementations `Harmonic` and a nonlinear `Pendulum`. `Integrator`
is a time-stepping scheme, with explicit Euler, symplectic Euler, velocity
Verlet and RK4. A **decorator**, `CountingSystem`, implements `System` by
wrapping another `System` and counting force evaluations. The client
`simulate()` is written once against the interfaces and never names a
concrete type.

**The physics the interfaces expose.** For the harmonic oscillator
`H = (v² + ω²x²)/2` with ω = 1:

- **Explicit Euler** is the linear map `(x, v) → (x + hv, v − hx)`. Its
  matrix has determinant `1 + h²`, and it scales `x² + v²` by *exactly*
  `1 + h²` per step, so the energy grows like `(1 + h²)ⁿ`. With h = 0.1 and
  n = 1000 that is a factor of 20,959. The example matches the prediction
  to 10 significant digits.
- **Symplectic Euler** and **velocity Verlet** have determinant 1: they
  preserve phase-space area (Liouville's theorem, discretized). More
  strongly, a symplectic integrator exactly conserves a *shadow
  Hamiltonian* `H̃ = H + O(hᵖ)`, so the energy error oscillates but never
  drifts, for exponentially long times. The measured maxima are
  5.26·10⁻², about `(h/2)/(1 − h/2)` for the first-order scheme, and
  2.4999·10⁻³ ≈ `h²/4` for Verlet.
- **RK4** is fourth-order accurate but *not* symplectic. Its amplification
  factor for `ẏ = iy` satisfies `|R(ih)|² = 1 − h⁶/72 + h⁸/576`, so the
  energy decays by about `n·h⁶/72 = 1.389·10⁻⁵` over 1000 steps. The
  example measures `−1.387·10⁻⁵`. On the pendulum (amplitude 2.5 rad, a
  strongly nonlinear regime) RK4's error is smaller than Verlet's over
  this horizon, but it is *monotone*: it is dissipation, and it grows
  without bound. Verlet's is bounded. That is why molecular dynamics and
  celestial mechanics use symplectic integrators and accept lower order.
- The decorator shows the cost side: 1, 2 and 4 force evaluations per
  step. Verlet's second evaluation can be cached and reused as the first
  of the next step, giving 1 per step in production MD codes.

### Worked example

```text
== 12. advanced: variadic promotion, macros, interfaces via vtables ==
  [ok] float arguments arrive as double (default promotions)
  MAX(i++, j) with i=5, j=3 -> 6, and i is now 7
  [ok] the macro evaluates i++ twice (defined: ?: is a sequence point)
  _Generic: TYPE_NAME(MAX(1, 2.0)) = double
  harmonic oscillator, omega=1, h=0.1, 1000 steps:
    integrator           final dE/E     max |dE/E|  force calls
    explicit Euler     2.095816e+04   2.095816e+04         1000
    symplectic Euler   4.264217e-02   5.263133e-02         1000
    velocity Verlet   -5.521681e-04   2.499991e-03         2000
    RK4               -1.387143e-05   1.387143e-05         4000
    explicit Euler predicted (1+h^2)^n - 1 = 2.095816e+04
  [ok] Euler multiplies the energy by exactly (1 + h^2) per step
  [ok] symplectic schemes keep the energy error bounded (O(h), O(h^2))
  [ok] decorator counts force evaluations: 1, 2, 4 per step
  pendulum, amplitude 2.5 rad (nonlinear), h=0.05, 20000 steps:
    symplectic Euler final dE/E +1.419e-02, max |dE/E| 1.988e-02
    velocity Verlet  final dE/E +6.677e-05, max |dE/E| 4.375e-04
  [ok] Verlet stays on a nearby energy surface
    RK4              final dE/E -1.956e-06, max |dE/E| 1.974e-06
  [ok] RK4 drifts monotonically (dissipative, not symplectic)
```

`TYPE_NAME(MAX(1, 2.0))` is `double`. The conditional operator applies the
usual arithmetic conversions to its second and third operands, so `MAX`
of an `int` and a `double` is a `double` *even when the int wins*.

### Exercises

1. Add a `destroy` slot to `IntegratorVtbl`, and an RK4 implementation
   that owns heap scratch space. Who calls `destroy`, and how does the
   client stay type-agnostic?
2. Implement `container_of` and use it to embed `System` as the *second*
   member of `Pendulum`. Why is this still well-defined?
3. Add a Yoshida 4th-order symplectic integrator (three Verlet substeps
   with weights `w₁ = 1/(2 − 2^{1/3})`, `w₀ = 1 − 2w₁`) behind the same
   interface, and show bounded energy error that scales as h⁴.
4. Make `sum_doubles` type-safe with a `_Generic`-dispatched macro that
   rejects non-arithmetic arguments at compile time.

<details><summary>Hints</summary>

1. The owner of the object calls `obj->vt->destroy(obj)`. The client sees
   only `Integrator *`, and construction functions return the base
   pointer.
2. `container_of(ptr, T, m) ((T *)((char *)(ptr) − offsetof(T, m)))`.
   Character-pointer arithmetic within the enclosing object is defined.
3. Substeps `w₁h, w₀h, w₁h`. Halving h should cut the max energy error by
   about 16×.
4. Wrap each argument in `_Generic(x, double: x, float: (double)x, int:
   (double)x)` with no `default`, so anything else fails to compile.

</details>

### Test sketch

```text
test vtable_dispatch:  for each System impl: vt->accel(self, 0) == 0 and energy(self, 0, 0) == 0
test euler_exact:      energy ratio after n steps == (1 + h^2)^n to 1e-9
test symplectic:       max |dE/E| over 1e5 steps < C * h^order and NOT growing between 1e4 and 1e5 steps
test rk4_decay:        final dE/E within 1% of -n h^6 / 72
test decorator:        CountingSystem.calls == steps * evaluations_per_step(integrator)
test macro_side_effects: static analysis (clang-tidy bugprone-macro-repeated-side-effects) in CI
```

---

## Further reading

- ISO/IEC 9899:2011, *Programming Languages — C* (C11); the final public
  draft N1570 is the usual working reference. ISO/IEC 9899:2024 (C23)
  for two's complement, `ckd_add`, `<stdbit.h>`.
- B. W. Kernighan, D. M. Ritchie, *The C Programming Language*, 2nd ed.,
  1988.
- S. P. Harbison, G. L. Steele, *C: A Reference Manual*, 5th ed., 2002 —
  conversions and promotions in full detail.
- R. C. Seacord, *Effective C*, 2nd ed., 2024; and the *SEI CERT C Coding
  Standard* — integer overflow, aliasing, padding leaks (DCL39-C).
- J. Regehr, "A Guide to Undefined Behavior in C and C++", blog series,
  2010; C. Lattner, "What Every C Programmer Should Know About Undefined
  Behavior", 2011.
- X. Wang, H. Chen, A. Cheung, Z. Jia, N. Zeldovich, M. F. Kaashoek,
  "Undefined Behavior: What Happened to My Code?", APSys 2012.
- K. Memarian, V. B. F. Gomes, B. Davis, S. Kell, A. Richardson,
  R. N. M. Watson, P. Sewell, "Exploring C Semantics and Pointer
  Provenance", POPL 2019.
- D. Goldberg, "What Every Computer Scientist Should Know About
  Floating-Point Arithmetic", *ACM Computing Surveys*, 1991.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
  2002 — summation error bounds, compensated summation.
- IEEE 754-2019, *Standard for Floating-Point Arithmetic*.
- U. Drepper, "What Every Programmer Should Know About Memory", 2007 —
  caches, prefetching, TLBs.
- P. R. Wilson, M. S. Johnstone, M. Neely, D. Boles, "Dynamic Storage
  Allocation: A Survey and Critical Review", IWMM 1995; D. Lea, "A Memory
  Allocator", 1996 (the design ptmalloc derives from).
- R. E. Tarjan, "Amortized Computational Complexity", *SIAM J. Algebraic
  and Discrete Methods*, 1985 — the potential method.
- D. E. Knuth, *The Art of Computer Programming*, Vol. 3, *Sorting and
  Searching*, 2nd ed., 1998 — comparison lower bounds, merge insertion,
  hashing.
- H. S. Warren, *Hacker's Delight*, 2nd ed., 2012 — popcount, Gray code,
  bit reversal.
- J. W. Cooley, J. W. Tukey, "An Algorithm for the Machine Calculation of
  Complex Fourier Series", *Mathematics of Computation*, 1965.
- E. B. Hogenauer, "An Economical Class of Digital Filters for Decimation
  and Interpolation", *IEEE Trans. ASSP*, 1981 — CIC filters and modular
  arithmetic.
- E. Hairer, C. Lubich, G. Wanner, *Geometric Numerical Integration*, 2nd
  ed., 2006 — symplectic integrators and shadow Hamiltonians.
- H. Yoshida, "Construction of Higher Order Symplectic Integrators",
  *Physics Letters A*, 1990.
- E. Gamma, R. Helm, R. Johnson, J. Vlissides, *Design Patterns*, 1994 —
  the decorator and strategy patterns realized here with vtables.
