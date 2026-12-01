# Patterns & Anti-Patterns in C and C++ — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) teaches *judgment*: what each
anti-pattern looks like, why it emerges, and when it is acceptable. This
companion supplies the **mechanics underneath the judgment**: the formal
statements (exception-safety guarantees, the Liskov substitution principle,
the as-if rule), the cost models (what an exception or an `expected`
actually costs, and where), and the measurements that turn claims into
numbers.

Every worked example lives in [`theory_examples.cpp`](theory_examples.cpp),
which asserts its own results and exits nonzero on any failure. Chapter 6's
optimizer checks also compile [`theory_ub.cpp`](theory_ub.cpp) to assembly
and assert on the instructions. Run it with:

```bash
make theory   # -O2 build + ASan/UBSan build, both self-checking
```

All outputs below are pasted from a real `make theory` run (g++ 13.3,
x86-64 Linux, 4 cores). Timings vary from run to run and machine to
machine; counts, exponents and instruction sequences do not. The examples
file is C++23 (Chapter 2 measures `std::expected`) and compiles warning-free
under the course's `-Wall -Wextra -pedantic`.

## Table of Contents

1. [Ownership & Cleanup — RAII and the exception-safety guarantees](#1-ownership--cleanup)
2. [Error Handling — cost models](#2-error-handling)
3. [Magic Values — strong types as dimensional analysis](#3-magic-values)
4. [Global State — hidden inputs and magic statics](#4-global-state)
5. [Buffers & Strings — contracts and complexity](#5-buffers--strings)
6. [Undefined Behavior — the as-if rule, observed](#6-undefined-behavior)
7. [Function Shape — equivalence and decision tables](#7-function-shape)
8. [The Preprocessor — token substitution vs semantics](#8-the-preprocessor)
9. [Inheritance Abuse — Liskov substitution and slicing](#9-inheritance-abuse)
10. [Copies & Ownership — rule of 0/3/5 and value semantics](#10-copies--ownership)
11. [Concurrency — linearizability and lost updates](#11-concurrency)
12. [Design for Change — injected time and amortized growth](#12-design-for-change)
13. [Further reading](#further-reading)

---

## 1. Ownership & Cleanup

### Theory

**RAII is the stack discipline applied to resources.** C++ guarantees that
automatic objects are destroyed in exactly the reverse order of their
construction, on *every* exit from their scope: fall-through, `return`,
`break`, `goto` out of the block, or stack unwinding during an exception.
If acquisition happens in a constructor and release in the destructor, then
the set of live resources at any point equals the set of fully constructed
objects in scope, and the LIFO order of release is the reverse acquisition
order that `goto cleanup` writes by hand. The two C patterns of Chapter 1
are therefore the same algorithm; RAII just makes the compiler emit the
cleanup ladder at every exit edge of the control-flow graph, including the
exceptional edges that hand-written C cannot see.

A partially constructed object is handled correctly too: if the third
member's constructor throws, the first two members (already constructed)
are destroyed and the object's own destructor is *not* run. This is why a
class owning two raw resources is fragile and a class owning two RAII
members is not.

**Exception-safety guarantees** (Abrahams, 1998) classify what an operation
promises when something inside it throws:

| Guarantee | Promise if an exception escapes | Typical technique |
|---|---|---|
| **nothrow** | it never throws | only nothrow ops: swap, move of a pointer, destructors |
| **strong** | state is exactly as before (commit-or-rollback) | do throwing work on a copy, commit with nothrow ops (copy-and-swap) |
| **basic** | invariants hold, no leaks, but state may have changed | update caches step by step, RAII everywhere |
| none | invariants may be broken | (the bug) |

The guarantees form a total order, and an operation's guarantee is the
*minimum* over all its potential throw points: one bad point degrades the
whole operation. That observation turns a property into a test. Arm a fault
injector so the k-th potentially-throwing operation throws, run the
operation for k = 0, 1, 2, … until it completes, and classify the state
after each failure; the minimum is the guarantee. The number of distinct k
is the number of *injection points*, which is the size of the exceptional
part of the operation's control-flow graph.

The strong guarantee is a **transaction**: an isolated phase that may fail
and a commit phase that may not. Its price is that the isolated phase needs
a full copy, so 2× peak memory for a container assignment. The standard
library gives the strong guarantee where it is cheap (`push_back`) and only
the basic one where strong would require a copy of everything
(`vector::insert` in the middle). Destructors are implicitly `noexcept`
since C++11 because a destructor that throws during unwinding has nowhere
to send its exception: the runtime calls `std::terminate`.

### Worked example

Four implementations of "replace the ledger's contents" behind one
`AssignStrategy` interface; the `Ledger` invariant is `total == Σ items`.
`Item`'s copy operations call `FaultInjector::tick()`, which throws when its
countdown reaches zero.

```cpp
class CopyAndSwapAssign final : public AssignStrategy {
    void assign(Ledger& d, const std::vector<Item>& src) const override
    {
        std::vector<Item> tmp(src); // may throw; d untouched
        long t = 0;
        for (const auto& it : tmp) t += it.v;
        d.items.swap(tmp);          // nothrow
        d.total = t;                // nothrow
    }
};

Classification classify(const AssignStrategy& s);   // the harness: k = 0,1,2,...
```

```text
== Chapter 1: exception-safety guarantees by fault injection ==
    naive element-wise         injection points 4  -> NONE (invariant broken)
    element-wise, cache kept   injection points 4  -> basic
    copy-and-swap              injection points 4  -> strong
    move-in (caller donates)   injection points 0  -> nothrow
    RAII: throw at acquisition 0,1,2 -> leaked handles total = 0
```

The first three run the *same four copies*; the guarantee is decided purely
by *where the nothrow commit happens*. The naive version updates items
first and the cache last, so a throw strands new items with the old total.
Updating the cache after every successful element keeps the invariant
(basic). Copy-and-swap moves every throwing operation before the first
mutation (strong). Taking the source by value and swapping, when the caller
can donate an rvalue, removes the copies entirely (nothrow).

### Exercises

1. `std::vector::push_back` gives the strong guarantee. Sketch the
   reallocation path and identify the single line that would break it if
   `T`'s move constructor could throw (Chapter 10 measures the answer).
2. Prove that a sequence of operations each offering the strong guarantee
   does *not* in general compose to a strong composite operation.
3. A buffered file writer's destructor flushes. Where should a flush error
   go? Design the API.

<details><summary>Hints</summary>

1. Moving the old elements into the new block: if the k-th move throws, the
   first k−1 sources are already moved-from and cannot be restored. Hence
   `move_if_noexcept`.
2. `a(); b();` — if `b` throws, `a`'s effects are committed. Strong
   composition needs an undo log for `a`, or both done on copies with one
   final nothrow commit.
3. An explicit `close()` returning a status (or throwing); the destructor
   flushes only if `close()` was never called, and swallows/logs the error.

</details>

### Test sketch

```cpp
TEST(ExceptionSafety, CopyAndSwapIsStrong) {
    auto c = classify(CopyAndSwapAssign{});
    ASSERT_GT(c.injection_points, 0);        // the test actually injected
    ASSERT_EQ(c.g, Guarantee::Strong);
}
TEST(Raii, NoLeakAtAnyAcquisition) {
    for (k in 0..N) { arm(k); try { acquire_all(); } catch (...) {} ASSERT_EQ(g_open, 0); }
}
```

---

## 2. Error Handling

### Theory

Each error channel has a cost on the **happy path**, a cost on the **error
path**, and a cost in **code size**. The right choice depends on the error
probability `p` and on who must handle the error.

**Error codes / out-parameters.** Happy path: the callee writes the result
through memory (the out-parameter defeats return-in-register) and the
caller executes one compare-and-branch per call, which the branch
predictor learns almost perfectly when errors are rare. Error path: the
same branch, mispredicted. Every intermediate frame must propagate the code
manually, which is a linear code-size cost and the source of the "ignored
return" bug; `[[nodiscard]]` turns that into a warning.

**`std::expected<T, E>`** (C++23) stores `T` or `E` in a union plus a
discriminant. `std::expected<int, ParseErr>` is 8 bytes, trivially
copy- and move-constructible and trivially destructible (the properties the
Itanium C++ ABI checks; `static_assert`ed in the examples), so it is
*returned in a register*: g++ 13 packs the `int` into the low half of
`%rax` and the has-value flag into bit 32. The cost
model is that of an error code without the out-parameter, and the monadic
operations (`and_then`, `transform`, `or_else`) make propagation
composable. It cannot be ignored silently: reading the value requires a
check (or `*r`, which is UB on an error, so check first).

**Table-based ("zero-cost") exceptions**, the Itanium C++ ABI used by every
mainstream Unix toolchain:

- The happy path executes **no extra instructions**. There is no
  `setjmp`, no registration of handlers on entry to a `try` block.
- The cost moves into **tables**: `.eh_frame` holds call-frame information
  (how to restore registers and find the caller of any PC), and
  `.gcc_except_table` holds each function's LSDA (call-site ranges → landing
  pads, and the type filters for `catch` clauses). `.eh_frame_hdr` is a
  sorted index for binary search.
- **Throwing** allocates the exception object (`__cxa_allocate_exception`),
  then `_Unwind_RaiseException` runs a **two-phase** unwind: the *search
  phase* walks frames, calling the personality routine
  (`__gxx_personality_v0`) for each, which parses the LSDA and matches the
  dynamic type via RTTI; only once a handler is found does the *cleanup
  phase* walk again, running destructors at landing pads. The cost is
  O(frames × table lookup): of order a microsecond. Historically the FDE
  lookup also took a process-wide lock (`dl_iterate_phdr`), which made
  concurrent throwing scale badly; glibc's `_dl_find_object` (2022) and
  newer libgcc removed most of that, the problem Neumann's P2544
  documents.

The break-even error rate follows directly. If a status check costs
`c_b` per call and a throw costs `c_t`, exceptions are cheaper on average
when `p · c_t < c_b`, i.e. `p < c_b / c_t`. With the measured numbers
below (a check is a few ns at most, a throw ≈ 1.3 µs), the crossover is
around `p ~ 10⁻³`: exceptions for *exceptional* conditions, values for
*expected* failures like parsing untrusted input. Deterministic real-time
code also cares about the variance, not just the mean, which is why
`-fno-exceptions` dominates games, embedded and kernels.

### Worked example

One parse task, three error channels behind `ErrorStrategy`; all three are
asserted to agree on sums and error counts before timing.

```cpp
[[gnu::noinline]] std::expected<int, ParseErr> parse_expected(std::string_view s) noexcept
{
    ParseErr e{};
    int v = 0;
    if (!parse_core(s, v, e)) return std::unexpected(e);
    return v;
}
[[gnu::noinline]] int parse_throwing(std::string_view s)
{
    ParseErr e{};
    int v = 0;
    if (!parse_core(s, v, e)) throw ParseError(e);
    return v;
}
```

```text
== Chapter 2: error-handling cost models ==
    strategy                  happy ns/parse   error ns/parse
    error code + out-param           7.4              5.4
    std::expected                    7.1              5.9
    exceptions                       6.1           1278.9
    throw/catch error path costs 217x the std::expected error path
    this binary: .text 56699 B, .eh_frame 7232 B, .gcc_except_table 1707 B
```

The happy paths are indistinguishable (the try block is free); the error
path differs by two orders of magnitude. The section sizes are read from
`/proc/self/exe` by a 30-line ELF parser that uses `memcpy` to decode the
headers (Chapter 6's legal type punning): the unwind tables are about 16%
of `.text` in this binary. That is the "cost" in zero-cost.

### Exercises

1. Why is `std::expected<std::string, Err>` *not* returned in registers, and
   what does the caller pass instead?
2. A function is called 10⁸ times per second and fails with `p = 10⁻⁶`.
   Using the measured costs, estimate the CPU fraction spent on errors with
   each strategy.
3. Explain why the search phase must complete before any destructor runs.
   What would break if unwinding were single-phase?

<details><summary>Hints</summary>

1. `std::string` has a non-trivial copy constructor and destructor, so the
   ABI returns the object in caller-provided memory (a hidden pointer
   argument, into which RVO constructs the result directly).
2. Exceptions: 10⁸ × 10⁻⁶ × 1.28 µs ≈ 0.013% of a core. Errors are not
   the bottleneck at that rate; the happy-path check is what you pay
   10⁸ times.
3. If no handler exists, `std::terminate` is called and the standard lets
   the implementation skip unwinding: a debugger then sees the original
   throw site with the stack intact. Two phases also let a handler be
   chosen with all frames still alive.

</details>

### Test sketch

```cpp
TEST(ErrorStrategies, AgreeOnEveryInput) {
    for (s : {CodeStrategy, ExpectedStrategy, ExceptionStrategy})
        ASSERT_EQ(s.run(corpus), reference.run(corpus));
}
TEST(ErrorStrategies, ExpectedIsRegisterSized) {
    static_assert(sizeof(std::expected<int, ParseErr>) <= 16);
    static_assert(std::is_trivially_copy_constructible_v<std::expected<int, ParseErr>>);
    static_assert(std::is_trivially_destructible_v<std::expected<int, ParseErr>>);
}
```

---

## 3. Magic Values

### Theory

**A strong type is a grading.** Physical quantities live in a vector space
graded by dimension: every quantity carries an exponent vector
`d ∈ ℤⁿ` over the base dimensions (length, mass, time, …). Multiplication
adds exponent vectors, division subtracts them, and addition is defined
only *within* a grade. Encoding `d` as template parameters makes the
compiler check that algebra:

```text
Quantity<L,M,T> * Quantity<L',M',T'>  :  Quantity<L+L', M+M', T+T'>
Quantity<L,M,T> + Quantity<L,M,T>     :  Quantity<L,M,T>
Quantity<1,0,0> + Quantity<0,0,1>     :  ill-formed
```

This is Kennedy's dimension types (1994) as a C++ library, and it is the
same structure behind Buckingham's π theorem: dimensionless groups are the
kernel of the dimension matrix, and a type system that tracks dimensions
can tell you which expressions are dimensionless.

**Zero cost is checkable.** `Quantity` is an aggregate of one `double`:
same size, trivially copyable, and under the SysV x86-64 ABI a struct of
one `double` is classified SSE and passed in `xmm0` exactly like a bare
`double`. The type exists only at compile time.

**The boolean trap is an information problem.** A call
`f(true, false, true)` transmits 3 bits, and the reader must decode which
bit is which from the declaration: the call site carries zero bits of
*labelling*. An options struct puts the labels in the source; a scoped enum
per flag (`Fullscreen::yes`) makes a transposition a type error.

### Worked example

```cpp
template <int L, int M, int T> struct Quantity { double v; };
using Newtons = Quantity<1, 1, -2>;
using NewtonSeconds = Quantity<1, 1, -1>;

template <typename A, typename B>
concept Addable = requires(A a, B b) { a + b; };

static_assert(!Addable<Meters, Seconds>, "length + time must not compile");
static_assert(std::is_same_v<decltype(Kilograms{} * Meters{} / (Seconds{} * Seconds{})), Newtons>);
static_assert(sizeof(Newtons) == sizeof(double));
constexpr NewtonSeconds pound_force_seconds(double x) { return { x * kNewtonsPerPoundForce }; }
```

```text
== Chapter 3: dimensions as types ==
    22 N * 5 s = 110 N*s (type Quantity<1,1,-1>)
    10 lbf*s read as 10 N*s: impulse underestimated by factor 4.4482
    sizeof(Newtons) = 8 = sizeof(double); mixing L and T is a static_assert above
```

The Mars Climate Orbiter's trajectory software consumed impulse in
pound-force-seconds as if it were newton-seconds, so every small-forces
correction was too small by the factor 4.4482 (the pound-force is defined
as exactly 4.4482216152605 N). Note what the type system does and does not
catch: `Quantity<1,1,-1>` cannot tell lbf·s from N·s, since they have the
same *dimension* and differ in *unit*. The fix is to store one canonical
unit (SI) and make every other unit a conversion at the boundary, like
`pound_force_seconds()` above.

### Exercises

1. Extend `Quantity` with a rational exponent (for `√Hz` in noise spectral
   densities). What changes in the template parameters?
2. Write the type of the reduced Planck constant ħ and verify that
   `ħ · ω` has the type of energy.
3. Why is `Quantity<0,0,0>` not the same as `double`, and should it
   implicitly convert to one?

<details><summary>Hints</summary>

1. Use `std::ratio` exponents and `std::ratio_add`; the grading group
   becomes ℚⁿ.
2. ħ: `Quantity<2,1,-1>` (J·s); ω: `Quantity<0,0,-1>`; product
   `Quantity<2,1,-2>` = J.
3. A dimensionless *ratio* is safe to convert (that is the π theorem's
   output); allowing the implicit conversion makes `std::sin(theta)` work
   naturally, at the cost of radian/degree confusion, which is a unit
   problem again.

</details>

### Test sketch

```cpp
static_assert(!Addable<Meters, Seconds>);                  // compile-time tests
static_assert(std::is_same_v<decltype(N{} * s{}), Ns>);
TEST(Units, PoundForceConversion) {
    ASSERT_NEAR(pound_force_seconds(1).v, 4.4482216152605, 1e-12);
}
```

---

## 4. Global State

### Theory

**A global read is a hidden parameter.** A function `f(x)` that reads a
mutable global `g` is really `f(x, g)`; its signature lies about its domain.
Referential transparency (`f(x) == f(x)` for all `x`) is lost, and every
test must control `g` to be deterministic. In the language of dynamical
systems, the function's output is not a function of its stated state
variables: the system has an unmodelled input.

**Static initialization order.** Objects with static storage duration are
initialized in two steps: *static* initialization (zero-initialization, and
constant initialization when the initializer is a constant expression),
which happens before any code runs; then *dynamic* initialization, which
within one translation unit follows definition order and across
translation units is unsequenced. A dynamically initialized global that
reads another TU's global may therefore see it zero-initialized but not
yet constructed. Two fixes: `constinit` (C++20) forces constant
initialization, so no dynamic phase exists; and construct-on-first-use
moves initialization to a well-defined moment.

**Magic statics.** Since C++11, initialization of a block-scope static is
thread-safe: concurrent callers block until the first one finishes the
constructor. GCC implements it with a guard byte. The fast path is an
acquire load and a branch; the slow path calls `__cxa_guard_acquire`,
which locks and re-checks, then `__cxa_guard_release` publishes. This is
correct double-checked locking, written once in the runtime. If the
constructor throws, the guard is released without being set and the next
caller retries.

### Worked example

```cpp
Registry& registry()
{
    static Registry r; // C++11 "magic static": __cxa_guard_acquire/release
    return r;
}
// Registry's constructor sleeps 20 ms to widen the race window.
for (int t = 0; t < 8; ++t) pool.emplace_back([] { (void)registry(); });
```

```text
== Chapter 4: hidden inputs and thread-safe magic statics ==
    scaled(21) = 42 then 63: not a function of its argument
    8 threads raced to first use; constructions = 1
```

### Exercises

1. Write two TUs whose globals exhibit the initialization-order fiasco,
   then fix it twice: with `constinit` and with a function-local static.
2. The Meyers singleton's destructor runs at exit in reverse order of
   *construction completion*. Construct a case where one singleton's
   destructor uses another that is already destroyed.
3. Measure the fast-path cost of `registry()` versus a plain global access
   in a tight loop.

<details><summary>Hints</summary>

1. `int b = a + 1;` in one TU, `int a = compute();` in another. The link
   order decides the result.
2. Logger constructed *after* Database (first used inside Database's
   constructor) is destroyed *before* it; Database's destructor logging is
   then use-after-destruction. Leaky singletons (`static T& t = *new T;`)
   avoid it.
3. Expect a fraction of a nanosecond: one predicted branch on a cached
   guard byte.

</details>

### Test sketch

```cpp
TEST(Singleton, ConstructedOnceUnderContention) {
    spawn 8 threads calling registry(); join;
    ASSERT_EQ(g_constructions, 1);
}
TEST(Purity, ExplicitContextIsReferentiallyTransparent) {
    ASSERT_EQ(scaled_explicit(21, 2), scaled_explicit(21, 2));
}
```

---

## 5. Buffers & Strings

### Theory

**Write the contract down and the API designs itself.** For
`r = bounded_copy(dst, cap, src)` with `len = strlen(src)`:

- Postcondition 1: `r == len` (the caller learns the true size).
- Postcondition 2: if `cap > 0`, with `n = min(len, cap − 1)`:
  `dst[0..n)` equals `src[0..n)` and `dst[n] == '\0'`.
- Postcondition 3: bytes `dst[cap..)` are untouched.
- Corollary: truncation happened **iff** `r >= cap`.

`strncpy` violates postcondition 2 (no terminator when `len >= cap`) and
pads with zeros to `cap`, which is O(cap) even for a 1-byte source.
`strlcpy`-style APIs have their own cost: they must compute `strlen(src)`
to return it, so copying the first 8 bytes of a 1 GB string reads 1 GB,
and a source that is not terminated is UB even though only 8 bytes were
wanted. A `(pointer, length)` interface removes both problems because
length is data, not something rediscovered by scanning.

**Schlemiel the Painter.** `strcat` must find the end of the destination on
every call. Appending `n` pieces of `k` bytes rescans
`k · (0 + 1 + … + (n−1)) = k·n(n−1)/2` bytes: Θ(n²) for a task that is
Θ(n). Carrying the end pointer (or a length) makes each append O(k). The
same quadratic trap hides in `s = s + piece` for immutable strings and in
`realloc(+1)` growth; the remedy is the same in all three: keep the extra
state that lets each step be local.

### Worked example

```cpp
// Exhaustive property test over 5 sources x capacities 0..16
std::size_t r = bounded_copy(dst, cap, src);
bool ok = (r == len);
if (cap > 0) {
    const std::size_t n = std::min(len, cap - 1);
    ok = ok && dst[n] == '\0' && std::memcmp(dst, src, n) == 0;
    ok = ok && ((r >= cap) == (n < len)); // truncation detectable
}
ok = ok && std::all_of(dst + cap, dst + 17, [](char c) { return c == 'X'; });
```

```text
== Chapter 5: bounded copy contract, quadratic strcat ==
    bounded_copy: 85 (source, capacity) cases, 0 postcondition violations
    1000 appends of 8 bytes: strcat-style rescans 3996000 bytes (8*n(n-1)/2 = 3996000); tracked end rescans 0
```

The measured rescan count matches the closed form exactly, which is the
point of instrumenting `strlen` instead of timing: a count is a proof, a
timing is a sample.

### Exercises

1. Prove that the "untouched" postcondition holds for `bounded_copy` for
   every `cap`, including `cap == 0`.
2. `snprintf` returns the length it *would* have written. Show how a
   caller uses that to allocate exactly once on retry.
3. A string builder doubles its capacity when full. Bound the total bytes
   copied for a final length `L`.

<details><summary>Hints</summary>

1. The function writes at most `n + 1 ≤ cap` bytes starting at `dst`; for
   `cap == 0` it writes nothing.
2. `int need = snprintf(nullptr, 0, fmt, ...); buf = malloc(need + 1);
   snprintf(buf, need + 1, fmt, ...);`
3. Geometric series: less than `2L` (Chapter 12 does the amortized
   analysis).

</details>

### Test sketch

```cpp
PROPERTY(BoundedCopy, Postconditions, src: string, cap: 0..64) {
    char dst[65]; fill(dst, 'X');
    auto r = bounded_copy(dst, cap, src);
    ASSERT_EQ(r, strlen(src));
    if (cap) ASSERT_EQ(dst[min(r, cap-1)], '\0');
    ASSERT(all_of(dst+cap, dst+65, =='X'));
}
```

---

## 6. Undefined Behavior

### Theory

**The as-if rule** ([intro.abstract]) says an implementation may emit any
program whose *observable behavior* (volatile accesses, the data written
to files at termination, and the dynamics of interactive I/O) matches some
execution of the abstract machine. It does not have to preserve
intermediate values, the order of non-observable operations, or the
existence of any particular instruction.

**UB removes the constraint entirely.** If an execution of the abstract
machine contains UB, the standard places *no requirement* on that
execution, not even on the parts that happen before the UB. The optimizer
uses this as a source of facts: "this operation does not overflow", "this
pointer is not null", "these two pointers do not alias". Every such fact is
a `__builtin_unreachable()` the programmer did not write. Value-range
propagation then carries the fact forward (and backward) through the
function, which is how a single UB operation deletes code far from itself.

A physicist's way to say it: observable behavior is the gauge-invariant
content of a program; the optimizer is free to pick any gauge for
everything else. UB is a configuration outside the theory's domain, and the
optimizer is entitled to assume the program never enters it.

**Why the standard keeps signed overflow undefined.** With `int i` as a
loop index and 64-bit addressing, `a[i]` needs a sign extension of `i` on
every iteration unless the compiler may assume `i` never wraps; with that
assumption it widens `i` to 64 bits once. Unsigned indices have defined
wraparound and therefore block this. This is a real, measurable reason, not
an excuse.

The transformations below are each paired with a UB-free twin, so the
difference is attributable to the rule rather than to generic cleverness:

| Source | `-O2` | Licensed by |
|---|---|---|
| `int: x + 1 < x` | `xorl %eax,%eax` (false) | signed overflow is UB |
| `unsigned: x + 1 < x` | `cmpl $-1,%edi; sete` | (defined wraparound) |
| `int: (x*2)/2` | `movl %edi,%eax` (identity) | signed overflow is UB |
| `unsigned: (x*2)/2` | `andl $0x7fffffff` | (defined wraparound) |
| `v = *p; if (!p) return -1;` | check deleted | null dereference is UB |
| `*a = 1; *b = 2.0f; return *a;` | `return 1`, no reload | strict aliasing (int vs float) |
| `*a = 1; *b = 2; return *a;` (both int) | reload kept | (may alias) |
| `new int(42) … delete` | `movl $42,%eax` | as-if + allocation elision, no UB |

The dialect flags `-fwrapv`, `-fno-strict-aliasing` and
`-fno-delete-null-pointer-checks` each redefine one class of UB, and the
corresponding rewrite disappears. That is the honest way to rely on "it
wraps": as a documented flag in the build, never as an assumption.

### Worked example

`theory_ub.cpp` is compiled with `-O2 -S` twice (standard and dialect); the
examples binary extracts each function's body from the `.s` file and
checks a table of expectations (Chapter 7's table-driven style):

```cpp
const AsmExpectation kAsm[] = {
    { 0, "ub_signed_wrap_check", "xorl\t%eax, %eax", "cmp", "x+1<x folded to false" },
    { 0, "ub_null_after_deref", "", "test", "null check after *p deleted" },
    { 0, "ub_alias", "movl\t$1, %eax", "(%rdi), %eax", "int/float store: no reload" },
    { 1, "ub_signed_wrap_check", "cmp", "", "-fwrapv: compare kept" },
    ...
};
```

The actual assembly, from `theory_ub.s` (directives stripped):

```text
ub_signed_wrap_check:          ub_mul_div_unsigned:
	xorl	%eax, %eax            	movl	%edi, %eax
	ret                           	andl	$2147483647, %eax
ub_null_after_deref:          	ret
	movl	(%rdi), %eax       ub_alias:
	ret                           	movl	$1, (%rdi)
asif_heap:                    	movl	$1, %eax
	movl	$42, %eax             	movl	$0x40000000, (%rsi)
	ret                           	ret
```

and the run, which also checks the overflow pre-check exhaustively over
the whole `int8_t` domain against exact wide arithmetic:

```text
== Chapter 6: UB and the as-if rule ==
    safe_add<int8_t> over all 65536 pairs: 49152 accepted, 16384 refused, 0 wrong
    [ok] -O2     ub_signed_wrap_check    x+1<x folded to false
    [ok] -O2     ub_unsigned_wrap_check  unsigned: real compare kept
    [ok] -O2     ub_mul_div_signed       (2x)/2 -> x
    [ok] -O2     ub_mul_div_unsigned     unsigned: top bit masked
    [ok] -O2     ub_null_after_deref     null check after *p deleted
    [ok] -O2     ub_alias                int/float store: no reload
    [ok] -O2     ub_alias_same_type      int/int store: reload kept
    [ok] -O2     asif_heap               new/delete elided
    [ok] dialect ub_signed_wrap_check    -fwrapv: compare kept
    [ok] dialect ub_mul_div_signed       -fwrapv: shift kept
    [ok] dialect ub_null_after_deref     -fno-delete-null-pointer-checks
    [ok] dialect ub_alias                -fno-strict-aliasing: reload
```

The refused count is a closed form too: pairs with `a + b > 127` number
`Σ_{a=1}^{127} a = 8128`, pairs with `a + b < −128` number
`Σ_{k=1}^{128} k = 8256`, total 16384 = 2¹⁴.

The sanitized build matters here: UBSan instruments every signed
arithmetic operation and shift, ASan every load and store. `make theory`
runs the whole program under both and requires a clean exit
(`-fno-sanitize-recover=undefined` makes any UB report fatal).

### Exercises

1. The Linux kernel once had `tun->sk` dereferenced before a `!tun` check;
   GCC deleted the check. Write the minimal reproduction and show the
   flag the kernel adopted.
2. Why does `-fwrapv` make `(x*2)/2` compile to a shift pair instead of a
   mask?
3. Give a loop where signed-overflow UB lets the compiler compute the trip
   count, and the `unsigned` version cannot.

<details><summary>Hints</summary>

1. Exactly `ub_null_after_deref`; the kernel builds with
   `-fno-delete-null-pointer-checks`.
2. Wrapping `2x` then *arithmetic* right shift by 1 sign-extends bit 30 into
   bit 31; for unsigned it is a logical shift, i.e. clearing bit 31.
3. `for (int i = 0; i <= n; ++i)`: with UB, it runs exactly `n+1` times;
   with `unsigned` and `n == UINT_MAX` it never terminates, so the compiler
   must account for that case.

</details>

### Test sketch

```cpp
TEST(SafeAdd, ExhaustiveInt8) {
    for a, b in int8 x int8:
        ASSERT_EQ(safe_add(a, b, &r), in_range(int(a) + int(b)));
}
CI_STEP("sanitizers") { build -fsanitize=address,undefined -fno-sanitize-recover; run all tests; }
CI_STEP("codegen")    { compile theory_ub.cpp -O2 -S; assert_asm(table); }  // catches compiler upgrades
```

---

## 7. Function Shape

### Theory

**Shape is not complexity.** McCabe's cyclomatic complexity
`M = E − N + 2P` counts linearly independent paths; for both
`validate_order_arrow` and `validate_order_guards` it is 5 (four binary
decisions plus one). The guard version wins on *nesting depth* (1 vs 4),
which is what working memory pays for: the reader of the arrow version must
keep a stack of four pending `else` branches.

**A guard chain is a priority encoder.** Read the four booleans as input
lines; the first false input, in priority order, determines the output.
Over the 2⁴ input space the outcomes therefore have multiplicities
2³, 2², 2¹, 2⁰, 2⁰ (first check fails in half the inputs, and so on). The
exhaustive run below reproduces exactly that spectrum, and proves the two
shapes equivalent: with four booleans the input space is small enough that
*testing is verification*.

**Tables are data with invariants.** A decision table replaces control flow
by lookup, and the table's own invariant (sorted, unique keys) licenses an
O(log n) binary search. Proving the invariant with `static_assert` on a
`constexpr` function makes the table impossible to corrupt silently, which
a chain of `if`s cannot offer. Parnas's tabular specifications (1990s) push
the idea to complete, checkably disjoint case analyses.

### Worked example

```cpp
constexpr bool strictly_sorted(const std::array<Row, 5>& t)
{
    for (std::size_t i = 1; i < t.size(); ++i)
        if (!(t[i - 1].code < t[i].code)) return false;
    return true;
}
static_assert(strictly_sorted(kTable));
```

```text
== Chapter 7: arrow vs guards, proven equal by exhaustion ==
    16/16 inputs agree: yes; outcome multiplicities: accepted=1 bad address=1 empty order=8 out of stock=4 unpaid=2
    lookup(418) = "I'm a teapot", lookup(999) = "Unknown" (binary search, sortedness static_assert'ed)
```

### Exercises

1. Compute the cyclomatic complexity of `http_meaning` (linear scan) and
   of the binary-search `lookup`. What does the comparison tell you about
   the metric?
2. With `k` boolean inputs, how many test cases does exhaustive
   equivalence need, and at what `k` should you switch to property-based
   testing?
3. Turn the guard chain into a table of `(predicate, message)` rows. What
   do you gain and lose?

<details><summary>Hints</summary>

1. Both are small (2–3); the metric counts branches in the *code*, not in
   the data, so moving logic into a table hides it from the metric, which
   is the point.
2. `2^k`; up to `k ≈ 20` (10⁶ cases) exhaustion is cheap in CI.
3. Gain: rules become data, reorderable, testable row by row. Lose: the
   compiler no longer sees the logic, and predicates with different
   signatures need type erasure.

</details>

### Test sketch

```cpp
TEST(Validate, ShapesAreEquivalent) {
    for (mask in 0..15) ASSERT_STREQ(arrow(bits(mask)), guards(bits(mask)));
}
static_assert(strictly_sorted(kTable));   // the table's invariant, at build time
```

---

## 8. The Preprocessor

### Theory

**Macros operate on tokens, before the grammar exists.** The preprocessor
substitutes token sequences; operator precedence, types and scope are
applied *afterwards* to the result. Hence:

- `SQUARE_BAD(1 + 2)` → `1 + 2 * 1 + 2` = 5. Parenthesizing each parameter
  and the whole body repairs precedence.
- Nothing repairs *evaluation count*: `SQUARE_OK(f())` pastes `f()` twice.
  A function call is evaluated once by the language's own rules; a macro
  argument is evaluated as many times as it appears in the expansion.
- With `i++` as the argument the two modifications are unsequenced
  relative to each other: UB in every C and C++ version.

Macro hygiene, the property that expansion cannot capture or be captured by
names at the use site, is something the C preprocessor never had (Scheme's
`syntax-rules` does).

**`constexpr` and `consteval`** give compile-time evaluation *with*
semantics: a `constexpr` function may run at compile time when its
arguments are constants, a `consteval` function *must*, and core-language UB
during constant evaluation is a compile error (the evaluator is a
UB-checking interpreter, which makes `static_assert` over `constexpr` code a cheap
sanitizer).

**The X-macro is a higher-order macro.** `PACKET_KINDS(X)` is a list that
takes a function (`X`) and applies it to each element: a `map` over a
compile-time list, in the only language C had for it. One definition
yields the enum, the names table and the count, and a `static_assert`
binds them together.

### Worked example

```cpp
constexpr int kPacketCount = 0
#define AS_ONE(name) +1
    PACKET_KINDS(AS_ONE)
#undef AS_ONE
    ;
static_assert(static_cast<std::size_t>(kPacketCount) == std::size(kPacketNames));
static_assert(kPacketNames[static_cast<int>(PacketKind::Ack)] == "Ack");
static_assert(must_be_compile_time(7) == 50);   // consteval
```

```text
== Chapter 8: macro hygiene, constexpr, X-macros ==
    SQUARE_BAD(1 + 2) = 5 (expands to 1 + 2 * 1 + 2), SQUARE_OK = 9, square() = 9
    SQUARE_OK(next_value()) evaluated the argument 2 times, giving 2 (not a square!)
    X-macro: 4 kinds, names and enum in lockstep (static_assert)
```

The second line is defined behavior (two function calls are
*indeterminately* sequenced, never interleaved) and still wrong: the
"square" of `next_value()` came out as 1 × 2.

The examples file's own `EXPECT(cond)` is a macro on purpose: it needs the
source text of the condition (`#cond`) and `__LINE__`, which is exactly
the text-manipulation job the course says still belongs to the
preprocessor. C++20's `std::source_location` now covers the line number
but not the stringification.

### Exercises

1. Write `MAX(a, b)` with GNU statement expressions and `__typeof__` so it
   evaluates each argument once. Why is it still worse than
   `std::max`?
2. Use the X-macro to generate a `switch` that converts a string back to
   `PacketKind`, and a test that round-trips every kind.
3. Give a constant expression containing UB and show the compiler's error.

<details><summary>Hints</summary>

1. `({ __typeof__(a) _a = (a); __typeof__(b) _b = (b); _a > _b ? _a : _b; })`:
   non-standard, still unhygienic (`_a` can collide with a user name).
2. `#define FROM_STR(n) if (s == #n) return PacketKind::n;`
3. `constexpr int x = INT_MAX + 1;` → "overflow in constant expression".

</details>

### Test sketch

```cpp
static_assert(must_be_compile_time(7) == 50);
TEST(XMacro, RoundTrip) {
    for (k : all PacketKind) ASSERT_EQ(from_string(to_string(k)), k);
}
TEST(Macro, EvaluatesOnce) { calls = 0; square(next()); ASSERT_EQ(calls, 1); }
```

---

## 9. Inheritance Abuse

### Theory

**Liskov substitution, formally** (Liskov & Wing, 1994): *let φ(x) be a
property provable about objects x of type T; then φ(y) should be true for
objects y of type S, where S is a subtype of T.* For methods this becomes
four checkable rules relating a subtype method `m_S` to the supertype's
`m_T`:

1. **Preconditions may only weaken**: `Pre_T ⇒ Pre_S` (contravariance).
2. **Postconditions may only strengthen**: `Post_S ⇒ Post_T` (covariance).
3. **Invariants** of `T` are preserved by every method of `S`.
4. **History constraint**: every state change `S` permits must be one that
   `T` permits (no new mutators that break properties `T` guarantees over
   time, e.g. immutability).

Note "only strengthen" in rule 2 is *implication*, not "add anything": a
stronger postcondition must still entail the old one.

**The rectangle/square violation.** `MutableRect::set_width(w)` has
postcondition `width() == w ∧ height() == old height()` (the frame
condition). `MutableSquare` must maintain its invariant `w == h`, so its
`set_width` ensures `width() == w ∧ height() == w`, which does not imply
the frame condition. Rule 2 fails, and any client reasoning with the base
contract (`set_width(3)` after `set_height(5)` gives area 15) breaks.

**The fix is not a better override, it is a different contract.** As sets
of *values*, squares are a subset of rectangles, so for *immutable*
values the subtype relation is just set inclusion and LSP holds
automatically. Mutation is what breaks it: a mutable object is a state
machine, and subtyping of state machines requires a simulation relation
(every behavior of S is a behavior of T), which "set_width also changes
height" is not. So: make the shared interface read-only (`area()`,
`perimeter()`), and express "change the width" as returning a new value.
The circle/ellipse problem is the same theorem.

**Slicing, mechanically.** `Base b = derived;` calls `Base(const Base&)`
with a reference bound to the base subobject; the new object is a complete
`Base` whose vptr points at `Base`'s vtable. Nothing went "missing": a
`Base` was asked for and a `Base` was built. The nastier form is
**assignment slicing**: `Base& r = d1; r = d2;` runs the non-virtual
`Base::operator=`, overwriting `d1`'s base part with `d2`'s while leaving
`d1`'s derived part alone. The result is a chimera that violates any
invariant relating the two parts. Prevention: make polymorphic bases
non-copyable from outside (protected copy constructor, deleted
assignment), and provide `virtual clone()` for polymorphic copying.

### Worked example

```cpp
bool rect_contract_holds(MutableRect& r)        // client code, base contract
{
    r.set_width(2);
    r.set_height(5);
    r.set_width(3);
    return r.width() == 3 && r.height() == 5 && r.area() == 15;
}
/* For any rectangle, P^2 = 4(w+h)^2 >= 16wh = 16A (AM-GM). */
bool shape_contract_holds(const Shape& s);
static_assert(!std::is_copy_constructible_v<SafeBase>, "slicing copy must not compile");
```

```text
== Chapter 9: LSP as a checked contract; slicing anatomy ==
    MutableRect contract (w=3,h=5 => area 15): rect holds, square BROKEN (area 9)
    immutable Shape contract: 2/2 subtypes pass
    copy slice: who() = Base
    assign via Base&: d1 is now {base_id=2, extra=111} — a chimera of d2's base and d1's tail
    clone() through SafeBase&: who() = SafeDerived
```

`SafeBase` is deliberately concrete, not abstract, so the `static_assert`
tests the access rule and not merely the impossibility of instantiating an
abstract class.

### Exercises

1. A base method `void put(Key, Value)` accepts any key; a subclass
   rejects keys longer than 64 bytes. Which LSP rule is violated? Fix it
   without removing the restriction.
2. Is `std::vector<Derived*>` → `std::vector<Base*>` a valid substitution?
   What about `const` views?
3. Write a test that detects assignment slicing for any hierarchy with a
   generic `invariant()`.

<details><summary>Hints</summary>

1. Rule 1 (precondition strengthened). Put the restriction into the base
   contract (documented failure mode), or make it a different type with a
   different interface.
2. Mutable containers are invariant: through the base view you could
   insert a `Base*` that is not a `Derived*`. A read-only view is
   covariant and safe.
3. Assign through a `Base&`, then assert `derived.invariant()`; it fails
   whenever the invariant couples base and derived state.

</details>

### Test sketch

```cpp
template <class T> void base_contract_suite(T make) {   // run for EVERY subtype
    auto r = make(); r.set_height(5); r.set_width(3);
    ASSERT_EQ(r.height(), 5);                            // frame condition
}
INSTANTIATE(base_contract_suite, MutableRect, MutableSquare);  // Square fails: good
static_assert(!std::is_copy_constructible_v<SafeBase>);
```

---

## 10. Copies & Ownership

### Theory

**When the compiler writes the special members** (the table Howard
Hinnant popularized). The relevant rules:

| You declare… | copy ctor/assign | move ctor/assign |
|---|---|---|
| nothing | implicit (memberwise) | implicit (memberwise) |
| a destructor | implicit (**deprecated**) | **not declared** |
| a copy ctor or copy assign | (the one you wrote; the other implicit, deprecated) | **not declared** |
| a move ctor or move assign | **deleted** | (the one you wrote) |

"Not declared" is not "deleted": overload resolution for `T(std::move(x))`
then finds the copy constructor, which accepts an rvalue. So a harmless-
looking `~T() {}` turns every move into a copy, silently. The worked
example measures it.

The rules of thumb follow:

- **Rule of zero**: own resources only through members that manage
  themselves; declare none of the five; all are correct and the moves are
  `noexcept` whenever the members' are.
- **Rule of three/five**: if you must write one of destructor, copy ctor,
  copy assign (and in C++11, move ctor, move assign), you almost certainly
  need all of them, because the reason you wrote one (an owned raw
  resource) applies to all.

**Value semantics** (Stepanov & McJones, *Elements of Programming*): a
*regular* type satisfies `T b = a; ⇒ b == a`, and afterwards mutating `b`
does not change `a`. Regularity is what makes equational reasoning valid,
and it is the property a shallow-copying owner breaks (two "values" share
one block, so mutations leak across).

**Ownership as a linear resource.** `unique_ptr` is move-only: the
resource can be transferred but not duplicated, and the source is left
empty. This is a linear-logic discipline, the same structure as the
no-cloning theorem for quantum states: an unknown state can be moved
(teleported, destroying the original) but not copied. `shared_ptr` is the
opposite choice, explicit sharing with an atomic reference count, and it
costs an atomic RMW per copy (Chapter 11).

**`move_if_noexcept` and reallocation.** When `vector` grows it relocates
its elements. To keep `push_back`'s strong guarantee it must be able to
abandon the new block on failure, which is only possible if the old
elements are intact, i.e. if they were *copied*. Moving is allowed only
when it cannot throw. So a move constructor without `noexcept` makes
every reallocation a full copy.

**Amortized cost of geometric growth.** With growth factor 2, reallocation
happens at sizes 1, 2, 4, …, 2^⌊log₂(N−1)⌋, and the total number of
relocated elements is `2^(⌊log₂(N−1)⌋+1) − 1 < 2N`. For `N = 1000` that is
`1 + 2 + … + 512 = 1023`.

### Worked example

```cpp
struct RuleOfZero   { Probe<true> p; };
struct HasEmptyDtor { Probe<true> p; ~HasEmptyDtor() {} };   // suppresses moves
static_assert(std::is_move_constructible_v<HasEmptyDtor>);    // true — via the copy ctor!

template <bool NoexceptMove> struct Probe {
    Probe(const Probe&) { ++copies; }
    Probe(Probe&&) noexcept(NoexceptMove) { ++moves; }
    ...
};
```

```text
== Chapter 10: special members, value semantics, noexcept ==
    std::move(RuleOfZero):   0 copies, 1 moves
    std::move(HasEmptyDtor): 1 copies, 0 moves  (~T(){} suppressed the implicit move)
    1000 emplace_backs: 10 reallocations, 1023 elements relocated (bound 2N = 2000)
      noexcept move:  0 copies, 1023 moves
      throwing move:  1023 copies, 0 moves  (move_if_noexcept chose copy for the strong guarantee)
```

(The course's `main.cpp` demo uses `reserve(2)` before its single
`push_back`, so no reallocation occurs there; this example is the one that
actually exercises the `noexcept` path.)

### Exercises

1. Add `HasEmptyDtor(HasEmptyDtor&&) = default;` and predict the counts.
   What else must you now declare?
2. MSVC's `vector` grows by 1.5×. Recompute the relocation count bound and
   explain the "golden ratio" argument for factors below φ ≈ 1.618.
3. Write a type whose copy is deep but whose move is `noexcept`, and show
   that `std::vector<T>` of it is regular.

<details><summary>Hints</summary>

1. 0 copies, 1 move; but declaring a move constructor deletes the
   implicit copy operations, so default those too (rule of five).
2. Total relocations `< N/(g−1)` = 2N for g = 1.5. With g < φ, the sum of
   freed blocks eventually exceeds the next request, so an allocator can
   reuse the freed space.
3. Own a `std::unique_ptr<T[]>` plus size; copy allocates and copies,
   move steals the pointer; `==` compares elements.

</details>

### Test sketch

```cpp
static_assert(std::is_nothrow_move_constructible_v<MyType>);   // per owning type, in CI
TEST(Regular, CopyIsEqualAndIndependent) {
    T a = sample(); T b = a; ASSERT_EQ(a, b); mutate(b); ASSERT_NE(a, b);
}
TEST(Vector, RelocationUsesMoves) {
    Probe::reset(); grow(v, 1000); ASSERT_EQ(Probe::copies, 0);
}
```

---

## 11. Concurrency

### Theory

**Linearizability** (Herlihy & Wing, 1990) is the correctness condition for
a concurrent object: every operation appears to take effect atomically at
some instant between its invocation and its response, so the concurrent
history is equivalent to *some* sequential history consistent with real
time. A counter whose increments are linearizable conserves a quantity: the
final value equals the number of increments, exactly. `load(); store(v+1)`
is two linearizable operations, but the increment *as a whole* is not; the
interval between the load and the store is where another thread's update
is overwritten.

**Why lost updates are so frequent.** With four threads hammering one
cache line, the line migrates between cores (MESI: an exclusive owner per
write). A thread's load and store are far apart in time compared with the
line's residency, so a large fraction of increments overlap with another
thread's window. The run below lost about half of them.

**The three exact implementations:**

- `fetch_add` compiles to `lock xadd` on x86: one RMW that holds the cache
  line in exclusive state for its duration. It is *wait-free*: every thread
  finishes in a bounded number of steps.
- A **CAS loop** (`compare_exchange_weak`) is *lock-free* but not
  wait-free: the system as a whole always makes progress (some CAS
  succeeds), but an individual thread can retry indefinitely. The retry
  count is a direct measurement of contention. CAS is the universal
  primitive: any RMW (`max`, saturating add, push onto a stack) can be
  written as a CAS loop, which `fetch_add` cannot express.
- A **mutex** serializes a critical section of any size. Uncontended it is
  one atomic RMW to lock and one to unlock; contended it may park the
  thread in the kernel (futex).

**Memory ordering.** A pure event counter only needs atomicity, not
ordering with other memory, so `memory_order_relaxed` suffices; the final
`load()` after `join()` is ordered by the join itself. The moment the
counter *publishes* other data (a "ready" flag, an index into a buffer),
release/acquire is required. The default `seq_cst` is the safe choice
when in doubt.

### Worked example

Four strategies behind one `Counter` interface; `exact()` says whether the
implementation claims linearizable increments, and the test asserts
exactness only for those.

```cpp
class CasCounter final : public Counter {
    void increment() override
    {
        long seen = n_.load(std::memory_order_relaxed);
        while (!n_.compare_exchange_weak(seen, seen + 1, std::memory_order_relaxed)) {
            ++retries_; // `seen` was refreshed by the failed CAS
        }
    }
    ...
};
```

```text
== Chapter 11: lost updates and linearizable increments ==
    4 threads x 100000 increments (expected 400000)
    load + store (RMW hole)     196721  lost 203279  40.8 ns/inc
    fetch_add                   400000  lost      0  36.5 ns/inc
    CAS retry loop              400000  lost      0  78.7 ns/inc
    mutex + lock_guard          400000  lost      0  61.9 ns/inc
    CAS retries (contention made visible): 255339
```

The broken counter is not even faster: the cost is dominated by moving the
cache line, which every strategy pays. 255339 retries for 400000 successful
CASes means a CAS failed about 0.64 times per increment on average.
Contended shared counters are slow in *every* correct form; production code
shards them (one counter per thread or per cache line, summed on read).

### Exercises

1. Implement `atomic_max(std::atomic<long>&, long)` with a CAS loop and
   argue it is linearizable.
2. Sharded counter: give each thread its own `alignas(64)` slot. Predict the
   ns/increment and explain why `alignas(64)` matters.
3. Why must the racy demo use `std::atomic` loads and stores rather than a
   plain `long` to stay well-defined?

<details><summary>Hints</summary>

1. Loop: `while (v > cur && !a.compare_exchange_weak(cur, v)) {}`; the
   linearization point is the successful CAS (or the load that saw
   `cur >= v`).
2. A few ns, no sharing; without padding the slots share a cache line and
   false sharing restores the ping-pong.
3. Concurrent non-atomic conflicting accesses are a data race, which is UB;
   the optimizer could keep the plain counter in a register for the whole
   loop.

</details>

### Test sketch

```cpp
TYPED_TEST(CounterSuite, LinearizableIncrementsAreExact) {   // Fetch, CAS, Mutex
    hammer(counter, threads=4, per=1e5);
    ASSERT_EQ(counter.value(), 4e5);
}
CI_STEP("tsan") { build -fsanitize=thread; run CounterSuite; }   // separate from ASan
```

---

## 12. Design for Change

### Theory

**Time is an input.** A function that reads the clock internally is a
*non-autonomous* system whose time dependence is hidden: `f(x)` is really
`f(x, t)` with `t` sampled from outside the test's control. Injecting a
`Clock` makes `t` an explicit coordinate. Tests can then sit exactly on
boundaries (30:00.000 vs 30:00.001), which is where off-by-one bugs in
`>` vs `>=` live and where a real clock essentially never lands. The same
applies to randomness (inject a seeded generator) and I/O.

The course's `main.cpp` demo shows why this matters even for the "bad"
version's own output: `steady_clock`'s epoch is unspecified, on Linux it
is boot time, so `session_expired_bad(0)` depends on the machine's
*uptime*. It printed 0 on a freshly booted container.

**Amortized analysis of growth.** Use the potential function
`Φ = 2·size − capacity`. A non-reallocating `push_back` costs 1 and raises
Φ by 2; a reallocating one at `size = capacity = c` costs `c + 1` and drops
Φ from `c` to 2. Amortized cost per push is therefore ≤ 3, i.e. O(1), and
the number of allocations for N pushes is `⌈log₂ N⌉ + 1`. `reserve(N)`
makes it exactly one and removes the copying, which is why it is a habit
and not an optimization.

**Knuth's full sentence** (1974): "We should forget about small
efficiencies, say about 97% of the time: premature optimization is the
root of all evil. Yet we should not pass up our opportunities in that
critical 3%." The asymptotic mistakes (Θ(n²) `strcat`, a copy per
reallocation) are not small efficiencies.

### Worked example

```cpp
class Clock { public: virtual std::int64_t now_ms() const = 0; ... };
class SteadyClock final : public Clock { ... };
class FakeClock final : public Clock { ... void advance(std::int64_t dt); };

class SessionPolicy {
public:
    static constexpr std::int64_t kTimeoutMs = 30 * 60 * 1000;
    explicit SessionPolicy(const Clock& clock) : clock_(clock), started_(clock.now_ms()) {}
    bool expired() const { return clock_.now_ms() - started_ > kTimeoutMs; }
    ...
};
```

```text
== Chapter 12: injected clock; geometric growth ==
    fake clock: expired at exactly 30:00.000? 0   at 30:00.001? 1
    200000 push_backs: 19 allocations, final capacity 262144 = 2^18; reserve() makes it 1
```

19 = ⌈log₂ 200000⌉ + 1 = 18 + 1: allocations of capacity 2⁰ … 2¹⁸.

The whole program ends:

```text
66/66 checks passed
ALL THEORY EXAMPLES PASSED
sanitized theory run (ASan+UBSan): CLEAN
```

### Exercises

1. Make `Clock` a template parameter instead of a virtual interface. What
   do you gain (devirtualization) and lose (one compiled `SessionPolicy`
   per clock, header-only code)?
2. Inject randomness: write a `Rng` interface with a fixed-sequence fake
   and test a retry-with-jitter policy deterministically.
3. Show that `std::chrono::steady_clock` and `system_clock` can disagree by
   hours on the same machine, and say which one a timeout must use.

<details><summary>Hints</summary>

1. Static polymorphism inlines `now_ms()`; the cost is code bloat and
   longer compile times. The virtual call is ~1 ns and irrelevant for a
   session check.
2. The fake returns a scripted vector; assert on the exact sleep sequence.
3. `system_clock` follows wall time (NTP steps, manual changes);
   `steady_clock` is monotonic. Timeouts use `steady_clock`.

</details>

### Test sketch

```cpp
TEST(Session, BoundaryIsExclusive) {
    FakeClock c(0); SessionPolicy s(c);
    c.advance(kTimeoutMs);  ASSERT_FALSE(s.expired());
    c.advance(1);           ASSERT_TRUE(s.expired());
}
TEST(Growth, ReserveAllocatesOnce) {
    CountingAllocator a; std::vector<int, CountingAllocator> v(a);
    v.reserve(N); fill(v, N); ASSERT_EQ(a.allocations, 1);
}
```

---

## Further reading

- David Abrahams, *Exception-Safety in Generic Components* (1998; in
  Generic Programming, LNCS 1766, 2000) — the basic/strong/nothrow
  guarantees.
- Herb Sutter, *Exceptional C++* (1999) — exception-safe class design,
  copy-and-swap.
- Herb Sutter, *Zero-overhead deterministic exceptions: Throwing values*,
  WG21 P0709 (2019).
- Thomas Neumann, *C++ exceptions are becoming more and more problematic*,
  WG21 P2544 (2022) — unwinder scalability.
- *Itanium C++ ABI: Exception Handling* (CodeSourcery et al., 2001 onward)
  — two-phase unwinding, LSDA, personality routines.
- Bjarne Stroustrup, *The C++ Programming Language*, 4th ed. (2013).
- Scott Meyers, *Effective Modern C++* (2014) — special member generation,
  `noexcept` moves.
- Alexander Stepanov and Paul McJones, *Elements of Programming* (2009) —
  regular types and value semantics.
- Barbara Liskov, *Data Abstraction and Hierarchy*, OOPSLA keynote (1987).
- Barbara Liskov and Jeannette Wing, *A Behavioral Notion of Subtyping*,
  ACM TOPLAS (1994).
- Andrew Kennedy, *Dimension Types*, ESOP (1994).
- Mars Climate Orbiter Mishap Investigation Board, *Phase I Report* (1999).
- Chris Lattner, *What Every C Programmer Should Know About Undefined
  Behavior* (2011, three-part essay).
- Xi Wang, Nickolai Zeldovich, M. Frans Kaashoek, Armando Solar-Lezama,
  *Towards Optimization-Safe Systems: Analyzing the Impact of Undefined
  Behavior*, SOSP (2013).
- Todd Miller and Theo de Raadt, *strlcpy and strlcat — Consistent, Safe,
  String Copy and Concatenation*, USENIX (1999).
- Robert Seacord, *Secure Coding in C and C++*, 2nd ed. (2013).
- Thomas McCabe, *A Complexity Measure*, IEEE TSE (1976).
- Maurice Herlihy and Jeannette Wing, *Linearizability: A Correctness
  Condition for Concurrent Objects*, ACM TOPLAS (1990).
- Maurice Herlihy and Nir Shavit, *The Art of Multiprocessor Programming*
  (2008).
- Hans Boehm and Sarita Adve, *Foundations of the C++ Concurrency Memory
  Model*, PLDI (2008).
- Donald Knuth, *Structured Programming with go to Statements*, Computing
  Surveys (1974).
- Thomas Cormen, Charles Leiserson, Ronald Rivest, Clifford Stein,
  *Introduction to Algorithms*, 3rd ed. (2009) — amortized analysis.
