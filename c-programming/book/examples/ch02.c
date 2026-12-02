/* ============================================================================
 * ch02.c - worked examples for Chapter 2 of the book: Functions and Recursion.
 *
 * Every number the chapter states is printed here and checked against an
 * independent value. The course's own functions (add, factorial_recursive,
 * factorial_iterative, fibonacci, gcd, int_power, is_prime, next_id) are
 * reached with the usual trick: rename main.c's main and #include it.
 *
 * Built by `make -C c-programming book-check CH=2` with the course flags plus
 * ASan and UBSan; no undefined behaviour is executed and nothing leaks.
 * ========================================================================== */

#define main course_main
#include "../../main.c"
#undef main

#include <stdint.h>
#include "book_check.h"

/* ---------------------------------------------------------------------------
 * 2.1 Defining and calling functions
 * ------------------------------------------------------------------------- */

static int half(int x)
{
    return x / 2;               /* integer division truncates toward zero */
}

static int to_int(double x)
{
    return x;                   /* converted as if by assignment: truncation */
}

static void try_to_reset(int x)
{
    x = 0;                      /* changes the local copy only */
    (void)x;
}

static void reset_via_pointer(int *p)
{
    *p = 0;                     /* changes the caller's object */
}

/* Floor division: quotient rounded toward minus infinity, remainder with
 * the sign of the divisor. Results through output parameters. */
static void floor_divmod(int a, int b, int *q, int *r)
{
    int qq = a / b, rr = a % b;
    if (rr != 0 && ((rr < 0) != (b < 0))) {
        qq -= 1;
        rr += b;
    }
    *q = qq;
    *r = rr;
}

typedef struct {
    int min;
    int max;
} MinMax;

static MinMax min_max(const int *a, size_t n)
{
    MinMax m = { a[0], a[0] };
    for (size_t i = 1; i < n; i++) {
        if (a[i] < m.min) m.min = a[i];
        if (a[i] > m.max) m.max = a[i];
    }
    return m;
}

static int clamp(int x, int lo, int hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

/* ---------------------------------------------------------------------------
 * 2.2 Recursion
 * ------------------------------------------------------------------------- */

static long long fact_traced(int n, int depth)
{
    printf("%*sfact(%d)\n", 2 * depth, "", n);
    if (n <= 1) {
        printf("%*s= 1 (base case)\n", 2 * depth + 2, "");
        return 1;
    }
    long long r = (long long)n * fact_traced(n - 1, depth + 1);
    printf("%*s= %lld\n", 2 * depth, "", r);
    return r;
}

static int gcd_rec(int a, int b)
{
    if (b == 0) return a;
    return gcd_rec(b, a % b);
}

static int g_depth = 0, g_max_depth = 0;
static long long g_calls = 0;

static void enter(void)
{
    g_calls++;
    if (++g_depth > g_max_depth) g_max_depth = g_depth;
}

static void leave(void) { g_depth--; }

static void reset_counters(void)
{
    g_depth = 0;
    g_max_depth = 0;
    g_calls = 0;
}

static long long fact_counted(int n)
{
    enter();
    long long r = (n <= 1) ? 1 : (long long)n * fact_counted(n - 1);
    leave();
    return r;
}

static int gcd_counted(int a, int b)
{
    enter();
    int r = (b == 0) ? a : gcd_counted(b, a % b);
    leave();
    return r;
}

static long long fib_naive(int n)
{
    enter();
    long long r = (n < 2) ? n : fib_naive(n - 1) + fib_naive(n - 2);
    leave();
    return r;
}

static long long fib_memo_table[100];

static long long fib_memo(int n)
{
    enter();
    long long r;
    if (n < 2) {
        r = n;
    } else if (fib_memo_table[n] != 0) {
        r = fib_memo_table[n];
    } else {
        r = fib_memo(n - 1) + fib_memo(n - 2);
        fib_memo_table[n] = r;
    }
    leave();
    return r;
}

static long long binom_naive(int n, int k)
{
    g_calls++;
    if (k == 0 || k == n) return 1;
    return binom_naive(n - 1, k - 1) + binom_naive(n - 1, k);
}

static int digit_sum(unsigned n)
{
    return n < 10 ? (int)n : (int)(n % 10) + digit_sum(n / 10);
}

static int split_depth(size_t n)
{
    /* depth of a halving recursion on n elements, counting the leaf call */
    if (n <= 1) return 1;
    size_t left = n / 2;
    int a = split_depth(left), b = split_depth(n - left);
    return 1 + (a > b ? a : b);
}

/* ---------------------------------------------------------------------------
 * 2.3 Functions on the machine
 * ------------------------------------------------------------------------- */

static long sum8(long a, long b, long c, long d, long e, long f, long g, long h)
{
    return a + b + c + d + e + f + g + h;
}

typedef struct { double x, y; } Vec2;
typedef struct { long a, b, c; } Triple;

static Vec2 vec2_scale(Vec2 v, double s)
{
    Vec2 r = { v.x * s, v.y * s };
    return r;
}

static Triple triple_make(long a)
{
    Triple t = { a, 2 * a, 3 * a };
    return t;
}

/* Smallest s >= locals with (8 + 8*pushes + s) % 16 == 0: the rsp
 * adjustment that keeps the stack 16-byte aligned at the next call. */
static int frame_adjust(int pushes, int locals)
{
    int base = 8 + 8 * pushes;
    int s = locals;
    int rem = (base + s) % 16;
    if (rem != 0) s += 16 - rem;
    return s;
}

static int frame_adjust_search(int pushes, int locals)
{
    for (int s = locals;; s++) {
        if ((8 + 8 * pushes + s) % 16 == 0) return s;
    }
}

static long long fact_acc(int n, long long acc)
{
    if (n <= 1) return acc;
    return fact_acc(n - 1, acc * n);
}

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

/* ---------------------------------------------------------------------------
 * 2.4 Euclid, overflow and fast powers
 * ------------------------------------------------------------------------- */

static int gcd_steps(int a, int b)
{
    int steps = 0;
    while (b != 0) {
        int t = a % b;
        a = b;
        b = t;
        steps++;
    }
    return steps;
}

static int gcd_steps_u64(unsigned long long a, unsigned long long b)
{
    int steps = 0;
    while (b != 0) {
        unsigned long long t = a % b;
        a = b;
        b = t;
        steps++;
    }
    return steps;
}

static unsigned magnitude(int x)
{
    /* |x| as unsigned; correct for INT_MIN because the negation is done in
     * unsigned arithmetic, which wraps by definition. */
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

static long long lcm_ll(int a, int b)
{
    if (a == 0 || b == 0) return 0;
    return (long long)(magnitude(a) / gcd_u(a, b)) * magnitude(b);
}

/* Returns false on overflow, leaving *out unspecified. */
static bool int_power_checked(long long base, unsigned exp, long long *out)
{
    long long r = 1;
    for (unsigned i = 0; i < exp; i++) {
        if (__builtin_mul_overflow(r, base, &r)) return false;
    }
    *out = r;
    return true;
}

/* x^n by squaring, on unsigned values (wrapping is defined), counting the
 * squarings and the products into the result. The first factor is
 * assigned, not multiplied by 1, so no multiplication is trivial. */
static unsigned long long pow_sq(unsigned long long x, unsigned n,
                                 int *squarings, int *products)
{
    unsigned long long result = 0;
    bool have = false;
    *squarings = *products = 0;
    if (n == 0) return 1;
    while (n > 0) {
        if (n & 1u) {
            if (have) { result *= x; (*products)++; }
            else      { result = x; have = true; }
        }
        n >>= 1;
        if (n > 0) { x *= x; (*squarings)++; }
    }
    return result;
}

static int floor_log2(unsigned n)
{
    int k = -1;
    while (n) { n >>= 1; k++; }
    return k;
}

static int popcount_u(unsigned n)
{
    int c = 0;
    for (; n; n &= n - 1) c++;
    return c;
}

/* Recursive modular exponentiation, m < 2^32 so products fit in 64 bits. */
static uint64_t pow_mod(uint64_t b, uint64_t e, uint64_t m)
{
    if (e == 0) return 1 % m;
    uint64_t h = pow_mod(b, e / 2, m);
    uint64_t h2 = h * h % m;
    return (e % 2) ? h2 * (b % m) % m : h2;
}

static uint64_t pow_mod_naive(uint64_t b, uint64_t e, uint64_t m)
{
    uint64_t r = 1 % m;
    for (uint64_t i = 0; i < e; i++) r = r * (b % m) % m;
    return r;
}

typedef struct { unsigned long long a, b, c, d; } Mat2;  /* [[a b][c d]] */

static Mat2 mat2_mul(Mat2 x, Mat2 y)
{
    Mat2 r = { x.a * y.a + x.b * y.c, x.a * y.b + x.b * y.d,
               x.c * y.a + x.d * y.c, x.c * y.b + x.d * y.d };
    return r;
}

/* M^n for M = [[1 1][1 0]] by squaring; returns F(n), counts matrix products. */
static unsigned long long fib_matrix(unsigned n, unsigned long long *f_next, int *mat_mults)
{
    Mat2 result = { 1, 0, 0, 1 }, m = { 1, 1, 1, 0 };
    bool have = false;
    *mat_mults = 0;
    while (n > 0) {
        if (n & 1u) {
            if (have) { result = mat2_mul(result, m); (*mat_mults)++; }
            else      { result = m; have = true; }
        }
        n >>= 1;
        if (n > 0) { m = mat2_mul(m, m); (*mat_mults)++; }
    }
    *f_next = result.a;          /* F(n+1) */
    return result.b;             /* F(n)   */
}

/* ---------------------------------------------------------------------------
 * 2.5 Primes
 * ------------------------------------------------------------------------- */

static long long g_divisions = 0;

/* The course's is_prime, instrumented to count the trial divisions. */
static bool is_prime_counted(int n)
{
    if (n < 2) return false;
    if (n < 4) return true;
    g_divisions++;
    if (n % 2 == 0) return false;
    for (int d = 3; (long long)d * d <= n; d += 2) {
        g_divisions++;
        if (n % d == 0) return false;
    }
    return true;
}

/* Sieve of Eratosthenes up to n; returns pi(n), counts the crossings-off. */
static int sieve(int n, long long *crossings, long long *exact_formula)
{
    bool *composite = calloc((size_t)n + 1, sizeof *composite);
    int count = 0;
    *crossings = 0;
    *exact_formula = 0;
    if (!composite) return -1;
    for (long long i = 2; i <= n; i++) {
        if (composite[i]) continue;
        count++;
        if (i * i <= n) *exact_formula += n / i - i + 1;
        for (long long j = i * i; j <= n; j += i) {
            composite[j] = true;
            (*crossings)++;
        }
    }
    free(composite);
    return count;
}

/* ===========================================================================
 * main
 * ========================================================================= */

int main(void)
{
    /* ---------------- 2.1.1 ---------------- */
    example("2.1", "Calling add through its prototype");
    {
        double x = 3.9;
        int r1 = add(3, 4);
        int r2 = add(x, 4);
        printf("add(3, 4)   = %d\n", r1);
        printf("add(3.9, 4) = %d   (3.9 converted to int 3 before the call)\n", r2);
        CHECK(r1 == 7 && r2 == 7, "add(3,4) == add(3.9,4) == 7");
    }

    example("2.2", "Return values are converted to the return type");
    {
        printf("half(7)  = %d   half(-7) = %d\n", half(7), half(-7));
        printf("to_int(2.99) = %d   to_int(-2.99) = %d\n", to_int(2.99), to_int(-2.99));
        CHECK(half(7) == 3 && half(-7) == -3, "integer division truncates toward zero");
        CHECK(to_int(2.99) == 2 && to_int(-2.99) == -2, "double to int truncates toward zero");
    }

    example("2.3", "The course's demo_functions");
    {
        demo_functions();
        long long f10 = 1;
        for (int i = 2; i <= 10; i++) f10 *= i;
        long long a = 0, b = 1;            /* F(20) by a second loop */
        for (int i = 0; i < 20; i++) { long long t = a + b; a = b; b = t; }
        int primes = 0;
        for (int i = 2; i < 30; i++) primes += is_prime(i);
        CHECK(add(3, 4) == 7 && factorial_recursive(10) == f10 && f10 == 3628800,
              "10! = 3628800");
        CHECK(fibonacci(20) == a && a == 6765, "F(20) = 6765");
        CHECK(gcd(48, 36) == 12 && int_power(2, 16) == (1LL << 16), "gcd and 2^16");
        CHECK(primes == 10, "ten primes below 30");
    }

    /* ---------------- 2.1.2 ---------------- */
    example("2.4", "Arguments are copies");
    {
        int value = 42;
        printf("before:                   value = %d\n", value);
        try_to_reset(value);
        printf("after try_to_reset(value): value = %d\n", value);
        CHECK(value == 42, "pass by value leaves the caller's variable alone");
        reset_via_pointer(&value);
        printf("after reset_via_pointer(&value): value = %d\n", value);
        CHECK(value == 0, "a pointer argument lets the callee write the caller's object");
    }

    example("2.5", "Two results through output parameters");
    {
        int q, r;
        floor_divmod(-7, 2, &q, &r);
        printf("C operators : -7 / 2 = %d   -7 %% 2 = %d\n", -7 / 2, -7 % 2);
        printf("floor_divmod: q = %d   r = %d\n", q, r);
        CHECK(-7 / 2 == -3 && -7 % 2 == -1, "C truncates toward zero");
        CHECK(q == -4 && r == 1 && q * 2 + r == -7, "floor division: q*b + r == a");
        int bad = 0;
        for (int a = -50; a <= 50; a++)
            for (int bb = -7; bb <= 7; bb++) {
                if (bb == 0) continue;
                int qq, rr;
                floor_divmod(a, bb, &qq, &rr);
                double fq = floor((double)a / bb);
                if (qq != (int)fq || qq * bb + rr != a) bad++;
            }
        CHECK(bad == 0, "floor_divmod agrees with floor() on a grid");
    }

    example("2.6", "Returning a struct");
    {
        div_t d = div(-7, 2);
        int data[] = { 4, -2, 17, 9, 0 };
        MinMax m = min_max(data, ARRAY_LEN(data));
        printf("div(-7, 2) = { quot = %d, rem = %d }   sizeof(div_t) = %zu\n",
               d.quot, d.rem, sizeof(div_t));
        printf("min_max({4, -2, 17, 9, 0}) = { min = %d, max = %d }\n", m.min, m.max);
        CHECK(d.quot == -3 && d.rem == -1, "div() truncates like / and %%");
        CHECK(sizeof(div_t) == 2 * sizeof(int) && sizeof(div_t) == 8, "div_t is two ints");
        CHECK(m.min == -2 && m.max == 17, "min_max");
    }

    /* ---------------- 2.1.3 ---------------- */
    example("2.7", "Sequencing calls with side effects");
    {
        int id1 = next_id();
        int id2 = next_id();
        int id3 = next_id();
        printf("next_id() three times: %d, %d, %d\n", id1, id2, id3);
        CHECK(id1 == 1 && id2 == 2 && id3 == 3, "separate statements fix the order");
    }

    example("2.8", "Conversions at the call boundary");
    {
        unsigned e = (unsigned)-1;     /* what int_power(2, -1) would receive */
        printf("-1 passed as unsigned  = %u (UINT_MAX = %u)\n", e, UINT_MAX);
        printf("int_power(2, 10)       = %lld\n", int_power(2, 10));
        printf("sizeof 1.5f = %zu, sizeof (1.5f + 0.0) = %zu\n", sizeof 1.5f, sizeof(1.5f + 0.0));
        CHECK(e == UINT_MAX && e == 4294967295u, "-1 converts to UINT_MAX");
        CHECK(int_power(2, 10) == 1024, "2^10");
        CHECK(sizeof 1.5f == 4 && sizeof(1.5f + 0.0) == 8, "float is 4 bytes, double 8");
    }

    /* ---------------- 2.2.1 ---------------- */
    example("2.9", "Tracing factorial(4)");
    {
        long long r = fact_traced(4, 0);
        CHECK(r == 24 && r == factorial_recursive(4), "4! = 24");
    }

    example("2.10", "A recursive gcd and induction");
    {
        int agree = 0, pairs = 0;
        for (int a = 0; a <= 200; a++)
            for (int b = 0; b <= 200; b++) {
                pairs++;
                agree += gcd_rec(a, b) == gcd(a, b);
            }
        printf("gcd_rec(48, 36) = %d\n", gcd_rec(48, 36));
        printf("gcd_rec == gcd on %d of %d pairs 0 <= a, b <= 200\n", agree, pairs);
        CHECK(gcd_rec(48, 36) == 12, "gcd_rec(48,36)");
        CHECK(pairs == 201 * 201 && agree == pairs, "recursive and iterative gcd agree");
    }

    example("2.11", "Recursive and iterative factorial agree");
    {
        int same = 0;
        for (int n = 0; n <= 20; n++) same += factorial_recursive(n) == factorial_iterative(n);
        printf("  n   n!\n");
        for (int n = 0; n <= 20; n += 5)
            printf("%3d   %lld\n", n, factorial_iterative(n));
        printf("recursive == iterative for %d of 21 values n = 0..20\n", same);
        printf("both return %lld for n = -3\n", factorial_recursive(-3));
        CHECK(same == 21, "all 21 agree");
        CHECK(factorial_iterative(5) == 120 && factorial_iterative(15) == 1307674368000LL,
              "5! and 15!");
        CHECK(factorial_recursive(-3) == 1 && factorial_iterative(-3) == 1, "negative n gives 1");
    }

    /* ---------------- 2.2.2 ---------------- */
    example("2.12", "Measuring recursion depth");
    {
        reset_counters();
        long long f = fact_counted(10);
        int d_fact = g_max_depth;
        long long c_fact = g_calls;
        reset_counters();
        int f41 = (int)fibonacci(41), f40 = (int)fibonacci(40);
        int g = gcd_counted(f41, f40);
        int d_gcd = g_max_depth;
        printf("fact(10) = %lld: %lld calls, maximum depth %d\n", f, c_fact, d_fact);
        printf("gcd(F41, F40) = %d: maximum depth %d (Euclid steps: %d)\n",
               g, d_gcd, gcd_steps(f41, f40));
        CHECK(c_fact == 10 && d_fact == 10, "fact(n) nests n frames");
        CHECK(g == 1 && d_gcd == gcd_steps(f41, f40) + 1 && d_gcd == 40, "gcd depth = steps + 1");
        CHECK(g_depth == 0, "counters balanced");
    }

    example("2.13", "How deep an 8 MiB stack goes");
    {
        long stack = 8L * 1024 * 1024;
        int frames[] = { 32, 48, 1056 };
        printf("stack = %ld bytes\n", stack);
        for (size_t i = 0; i < ARRAY_LEN(frames); i++)
            printf("frame %4d bytes -> at most %6ld nested calls\n", frames[i], stack / frames[i]);
        CHECK(stack == 8388608, "8 MiB");
        CHECK(stack / 32 == 262144 && stack / 48 == 174762 && stack / 1056 == 7943,
              "depth = stack / frame");
        CHECK(fabs(8388608.0 / 48 - 174762.67) < 0.01, "48-byte frames, independent division");
    }

    /* ---------------- 2.2.3 ---------------- */
    example("2.14", "The exponential call tree of naive Fibonacci");
    {
        int ns[] = { 10, 20, 30 };
        for (size_t i = 0; i < ARRAY_LEN(ns); i++) {
            reset_counters();
            long long v = fib_naive(ns[i]);
            long long formula = 2 * fibonacci(ns[i] + 1) - 1;
            printf("fib(%d) = %lld: %lld calls, 2F(%d) - 1 = %lld\n",
                   ns[i], v, g_calls, ns[i] + 1, formula);
            CHECK(v == fibonacci(ns[i]) && g_calls == formula, "calls = 2F(n+1) - 1");
        }
        CHECK(2 * fibonacci(31) - 1 == 2692537, "fib(30) makes 2692537 calls");
    }

    example("2.15", "Memoized Fibonacci");
    {
        int ns[] = { 10, 50, 90 };
        for (size_t i = 0; i < ARRAY_LEN(ns); i++) {
            memset(fib_memo_table, 0, sizeof fib_memo_table);
            reset_counters();
            long long v = fib_memo(ns[i]);
            printf("fib_memo(%d) = %lld: %lld calls\n", ns[i], v, g_calls);
            CHECK(v == fibonacci(ns[i]) && g_calls == 2LL * ns[i] - 1, "calls = 2n - 1");
        }
        CHECK(fibonacci(90) == 2880067194370816120LL, "F(90)");
    }

    /* ---------------- 2.3.1 ---------------- */
    example("2.16", "Eight arguments, six registers");
    {
        long s = sum8(1, 2, 3, 4, 5, 6, 7, 8);
        printf("sum8(1, 2, 3, 4, 5, 6, 7, 8) = %ld\n", s);
        CHECK(s == 36 && s == 8 * 9 / 2, "1 + ... + 8 = 36");
    }

    example("2.17", "Struct sizes decide how they travel");
    {
        Vec2 v = vec2_scale((Vec2){ 1.5, -2.0 }, 2.0);
        Triple t = triple_make(7);
        printf("sizeof(div_t)  = %2zu  -> returned in rax\n", sizeof(div_t));
        printf("sizeof(Vec2)   = %2zu  -> returned in xmm0 and xmm1\n", sizeof(Vec2));
        printf("sizeof(Triple) = %2zu  -> returned in memory via a hidden pointer\n", sizeof(Triple));
        printf("vec2_scale({1.5, -2.0}, 2.0) = {%.1f, %.1f}   triple_make(7) = {%ld, %ld, %ld}\n",
               v.x, v.y, t.a, t.b, t.c);
        CHECK(sizeof(div_t) == 8 && sizeof(Vec2) == 16 && sizeof(Triple) == 24, "struct sizes");
        CHECK(v.x == 3.0 && v.y == -4.0 && t.a == 7 && t.b == 14 && t.c == 21, "values");
    }

    example("2.18", "Keeping the stack 16-byte aligned");
    {
        int cases[][2] = { { 0, 20 }, { 1, 20 }, { 2, 0 }, { 0, 32 }, { 0, 48 } };
        printf("pushes  locals  sub rsp\n");
        for (size_t i = 0; i < ARRAY_LEN(cases); i++) {
            int s = frame_adjust(cases[i][0], cases[i][1]);
            printf("%6d  %6d  %7d\n", cases[i][0], cases[i][1], s);
            CHECK(s == frame_adjust_search(cases[i][0], cases[i][1]), "formula = search");
            CHECK((8 + 8 * cases[i][0] + s) % 16 == 0, "aligned at the next call");
        }
        CHECK(frame_adjust(0, 32) == 40 && frame_adjust(0, 48) == 56, "GCC's 40 and 56");
    }

    /* ---------------- 2.3.2 ---------------- */
    example("2.19", "An accumulator makes factorial tail-recursive");
    {
        long long a = fact_acc(20, 1);
        printf("fact_acc(20, 1)         = %lld\n", a);
        printf("factorial_recursive(20) = %lld\n", factorial_recursive(20));
        int same = 0;
        for (int n = 0; n <= 20; n++) same += fact_acc(n, 1) == factorial_iterative(n);
        CHECK(a == 2432902008176640000LL && a == factorial_recursive(20), "20!");
        CHECK(same == 21, "accumulator version agrees for n = 0..20");
    }

    example("2.20", "Reassociation changes floating-point sums");
    {
        double r = harmonic_rec(6), a = harmonic_acc(6, 0.0);
        int differ = 0;
        for (int n = 1; n <= 30; n++) differ += harmonic_rec(n) != harmonic_acc(n, 0.0);
        printf("H(6) recursive   1/6 + (1/5 + (... + (1/2 + 1))) = %.17g\n", r);
        printf("H(6) accumulator ((1/6 + 1/5) + ...) + 1         = %.17g\n", a);
        printf("exact 49/20 = 2.45; the two orders differ for %d of n = 1..30\n", differ);
        CHECK(r != a && a == 2.45 && r == nextafter(2.45, 0.0), "accumulator is the double nearest 2.45, recursion one ulp below");
        CHECK(fabs(a - 49.0 / 20.0) == 0.0, "49.0/20.0 rounds to the same double");
        CHECK(differ == 12, "12 of 30 differ");
    }

    example("2.21", "Euclid's worst case bounds the recursion depth");
    {
        int f46 = (int)fibonacci(46), f45 = (int)fibonacci(45);
        reset_counters();
        int g = gcd_counted(f46, f45);
        printf("F(46) = %d <= INT_MAX = %d < F(47) = %lld\n", f46, INT_MAX, fibonacci(47));
        printf("gcd(F46, F45) = %d: %d steps, depth %d\n", g, gcd_steps(f46, f45), g_max_depth);
        CHECK(f46 == 1836311903 && fibonacci(47) > INT_MAX, "F(46) is the largest int Fibonacci");
        CHECK(g == 1 && gcd_steps(f46, f45) == 44 && g_max_depth == 45, "44 steps, depth 45");
    }

    /* ---------------- 2.4.1 ---------------- */
    example("2.22", "Euclid on 1071 and 462");
    {
        int a = 1071, b = 462, steps = 0;
        while (b != 0) {
            printf("%4d = %d * %3d + %3d\n", a, a / b, b, a % b);
            int t = a % b;
            a = b;
            b = t;
            steps++;
        }
        printf("gcd = %d after %d steps\n", a, steps);
        CHECK(a == 21 && gcd(1071, 462) == 21 && steps == 3, "gcd(1071,462) = 21 in 3 steps");
        CHECK(1071 % 21 == 0 && 462 % 21 == 0 && gcd(1071 / 21, 462 / 21) == 1, "21 divides both, cofactors coprime");
    }

    example("2.23", "Lame's worst case: consecutive Fibonacci numbers");
    {
        for (int n = 10; n <= 40; n += 10) {
            int s = gcd_steps((int)fibonacci(n + 1), (int)fibonacci(n));
            printf("gcd(F%d, F%d) = gcd(%lld, %lld): %d steps\n",
                   n + 1, n, fibonacci(n + 1), fibonacci(n), s);
            CHECK(s == n - 1, "n - 1 steps");
        }
        int best = 0, ba = 0, bb = 0;
        for (int a = 1; a <= 1000; a++)
            for (int b = 1; b <= a; b++) {
                int s = gcd_steps(a, b);
                if (s > best) { best = s; ba = a; bb = b; }
            }
        printf("most steps for 1 <= b <= a <= 1000: %d, first at (%d, %d)\n", best, ba, bb);
        CHECK(best == 14 && ba == 987 && bb == 610, "worst pair is (F16, F15)");
        CHECK(ba == fibonacci(16) && bb == fibonacci(15) && best <= 5 * 3, "Lame bound 5 x 3 digits");
        double phi = (1.0 + sqrt(5.0)) / 2.0;
        CHECK_CLOSE(log(10.0) / log(phi), 4.785, 1e-4, "log_phi 10 = 4.785");
        CHECK_CLOSE(pow(phi, 40) / sqrt(5.0), (double)fibonacci(40), 1e-12, "F(n) ~ phi^n / sqrt 5");
        CHECK_CLOSE(phi, 1.618, 1e-3, "phi = 1.618");
    }

    example("2.24", "Negative arguments and a fixed gcd");
    {
        printf("course gcd(-48, 36) = %d   gcd(48, -36) = %d   gcd(-48, -36) = %d\n",
               gcd(-48, 36), gcd(48, -36), gcd(-48, -36));
        printf("gcd_u  (-48, 36) = %u   gcd_u(INT_MIN, 0) = %u   gcd_u(0, 0) = %u\n",
               gcd_u(-48, 36), gcd_u(INT_MIN, 0), gcd_u(0, 0));
        CHECK(gcd(-48, 36) == -12 && gcd(48, -36) == 12 && gcd(-48, -36) == -12, "course signs");
        CHECK(gcd_u(-48, 36) == 12 && gcd_u(INT_MIN, 0) == 2147483648u && gcd_u(0, 0) == 0, "fixed");
        CHECK(gcd_u(INT_MIN, 6) == 2 && gcd_u(INT_MIN, INT_MIN) == 2147483648u, "INT_MIN cases");
    }

    /* ---------------- 2.4.2 ---------------- */
    example("2.25", "Where long long runs out");
    {
        int last_fib = 0;
        long long fprev = 0, fcur = 1, fnext;
        for (int n = 2; n < 200; n++) {
            if (__builtin_add_overflow(fprev, fcur, &fnext)) { last_fib = n - 1; break; }
            fprev = fcur;
            fcur = fnext;
        }
        int last_fact = 0;
        long long fact = 1;
        for (int n = 2; n < 100; n++) {
            if (__builtin_mul_overflow(fact, (long long)n, &fact)) { last_fact = n - 1; break; }
        }
        int last_fact_int = 0, fi = 1;
        for (int n = 2; n < 100; n++) {
            if (__builtin_mul_overflow(fi, n, &fi)) { last_fact_int = n - 1; break; }
        }
        printf("LLONG_MAX = %lld\n", LLONG_MAX);
        printf("largest n with F(n) in long long: %d (F = %lld)\n", last_fib, fibonacci(last_fib));
        printf("largest n with n! in long long  : %d (n! = %lld)\n", last_fact, factorial_iterative(last_fact));
        printf("largest n with n! in int        : %d (n! = %lld; 13! = %lld)\n",
               last_fact_int, factorial_iterative(last_fact_int), factorial_iterative(13));
        CHECK(last_fib == 92 && fibonacci(92) == 7540113804746346429LL, "F(92)");
        CHECK(last_fact == 20 && factorial_iterative(20) == 2432902008176640000LL, "20!");
        CHECK(last_fact_int == 12 && factorial_iterative(13) == 6227020800LL &&
              factorial_iterative(13) > INT_MAX && factorial_iterative(12) <= INT_MAX, "12! fits int, 13! does not");
        CHECK((double)LLONG_MAX / 21.0 < 2432902008176640000.0, "21! > LLONG_MAX");
        double f21 = 21.0 * 2432902008176640000.0;
        CHECK(fabs(f21 / 5.1e19 - 1) < 0.01 && f21 > 5 * (double)LLONG_MAX, "21! = 5.1e19, more than five times LLONG_MAX");
        CHECK(fabs((double)LLONG_MAX / 9.22e18 - 1) < 0.001, "LLONG_MAX = 9.22e18");
        CHECK(fabs(((double)fibonacci(92) + (double)fibonacci(91)) / 1.22e19 - 1) < 0.001, "F(93) = 1.22e19");
        CHECK(fabs((double)ULLONG_MAX / 1.84e19 - 1) < 0.003 && (double)ULLONG_MAX < f21, "ULLONG_MAX = 1.84e19 < 21!");
    }

    example("2.26", "A power function that detects overflow");
    {
        struct { long long b; unsigned e; } tests[] = { { 2, 62 }, { 2, 63 }, { 3, 39 }, { 3, 40 }, { -2, 63 } };
        for (size_t i = 0; i < ARRAY_LEN(tests); i++) {
            long long r;
            if (int_power_checked(tests[i].b, tests[i].e, &r))
                printf("%2lld^%u = %lld\n", tests[i].b, tests[i].e, r);
            else
                printf("%2lld^%u overflows long long\n", tests[i].b, tests[i].e);
        }
        long long r;
        unsigned long long u3 = 1;
        for (int i = 0; i < 39; i++) u3 *= 3u;                 /* exact: 3^39 < 2^64 */
        CHECK(int_power_checked(2, 62, &r) && r == (1LL << 62) && r == int_power(2, 62), "2^62");
        CHECK(!int_power_checked(2, 63, &r) && !int_power_checked(3, 40, &r), "2^63 and 3^40 overflow");
        CHECK(int_power_checked(3, 39, &r) && (unsigned long long)r == u3 && r == 4052555153018976267LL, "3^39");
        CHECK(int_power_checked(-2, 63, &r) && r == LLONG_MIN, "(-2)^63 = LLONG_MIN");
    }

    /* ---------------- 2.4.3 ---------------- */
    example("2.27", "Counting the multiplications of exponentiation by squaring");
    {
        unsigned ns[] = { 15, 16, 62, 63, 1000 };
        printf("   n  squarings  products  total  floor(log2 n) + popcount(n) - 1\n");
        for (size_t i = 0; i < ARRAY_LEN(ns); i++) {
            int sq, pr;
            unsigned long long v = pow_sq(2, ns[i], &sq, &pr);
            int formula = floor_log2(ns[i]) + popcount_u(ns[i]) - 1;
            printf("%4u  %9d  %8d  %5d  %d\n", ns[i], sq, pr, sq + pr, formula);
            CHECK(sq + pr == formula, "count matches formula");
            if (ns[i] <= 62) CHECK((long long)v == int_power(2, ns[i]), "value matches int_power");
        }
        int sq, pr;
        unsigned long long v3 = pow_sq(3, 39, &sq, &pr);
        CHECK(v3 == 4052555153018976267ULL && (long long)v3 == int_power(3, 39), "3^39 by squaring");
        pow_sq(2, 62, &sq, &pr);
        CHECK(sq == 5 && pr == 4, "2^62: 5 squarings + 4 products = 9");
        unsigned long long v13 = pow_sq(2, 13, &sq, &pr);
        CHECK(sq == 3 && pr == 2 && v13 == 8192, "x^13: 3 squarings, 2 products");
    }

    example("2.28", "Modular exponentiation: Fermat and Diffie-Hellman");
    {
        uint64_t p1 = 1000003, p2 = 2147483647;
        uint64_t f1 = pow_mod(2, p1 - 1, p1), f2 = pow_mod(7, p2 - 1, p2);
        uint64_t n1 = pow_mod(3, 200, 1000), n2 = pow_mod_naive(3, 200, 1000);
        uint64_t A = pow_mod(7, 123456, p2), B = pow_mod(7, 654321, p2);
        uint64_t sA = pow_mod(B, 123456, p2), sB = pow_mod(A, 654321, p2);
        printf("is_prime(1000003) = %d   2^1000002 mod 1000003 = %llu\n",
               is_prime((int)p1), (unsigned long long)f1);
        printf("is_prime(2147483647) = %d   7^2147483646 mod 2147483647 = %llu\n",
               is_prime((int)p2), (unsigned long long)f2);
        printf("3^200 mod 1000 = %llu (squaring) = %llu (200 multiplications)\n",
               (unsigned long long)n1, (unsigned long long)n2);
        printf("Diffie-Hellman mod 2^31-1, g = 7: A^b = %llu, B^a = %llu\n",
               (unsigned long long)sB, (unsigned long long)sA);
        CHECK(is_prime((int)p1) && is_prime((int)p2) && f1 == 1 && f2 == 1, "Fermat's little theorem");
        CHECK(n1 == n2 && n1 == 1, "3^200 mod 1000 by two methods");
        CHECK(sA == sB, "both parties share the same secret");
        CHECK(floor_log2(2147483646u) + popcount_u(2147483646u) - 1 == 59 && floor_log2(2147483646u) + 1 == 31,
              "exponent has 31 bits; 59 nontrivial multiplications");
    }

    example("2.29", "Fibonacci by matrix powers");
    {
        unsigned long long next;
        int mults;
        unsigned long long f92 = fib_matrix(92, &next, &mults);
        printf("M^92: F(92) = %llu, F(93) = %llu, %d matrix products\n", f92, next, mults);
        printf("F(93) > LLONG_MAX: %s (ULLONG_MAX = %llu)\n", next > (unsigned long long)LLONG_MAX ? "yes" : "no", ULLONG_MAX);
        CHECK(f92 == (unsigned long long)fibonacci(92), "matrix F(92) = loop F(92)");
        CHECK(next == (unsigned long long)fibonacci(92) + (unsigned long long)fibonacci(91) &&
              next == 12200160415121876738ULL, "F(93)");
        CHECK(mults == floor_log2(92) + popcount_u(92) - 1 && mults == 9, "9 matrix products");
        CHECK(floor_log2(92) == 6 && popcount_u(92) == 4, "92 = 1011100 in binary");
        int adds = 0;
        for (int i = 2; i <= 92; i++) adds++;                  /* fibonacci's loop */
        CHECK(adds == 91, "the loop does 91 additions");
        int bad = 0;
        for (unsigned n = 1; n <= 92; n++) {
            unsigned long long nx;
            int mm;
            if (fib_matrix(n, &nx, &mm) != (unsigned long long)fibonacci((int)n)) bad++;
        }
        CHECK(bad == 0, "matrix method agrees for n = 1..92");
    }

    /* ---------------- 2.5.1 ---------------- */
    example("2.30", "Trial division up to the square root");
    {
        printf("primes below 30: ");
        int count = 0;
        for (int i = 2; i < 30; i++)
            if (is_prime(i)) { printf("%d ", i); count++; }
        printf("\n");
        g_divisions = 0;
        bool p = is_prime_counted(INT_MAX);
        printf("is_prime(2147483647) = %d after %lld trial divisions\n", p, g_divisions);
        printf("46340^2 = %lld <= INT_MAX < 46341^2 = %lld\n", 46340LL * 46340, 46341LL * 46341);
        CHECK(count == 10, "10 primes below 30");
        CHECK(p && is_prime(INT_MAX), "2^31 - 1 is prime");
        CHECK(g_divisions == 1 + (46339 - 3) / 2 + 1 && g_divisions == 23170, "1 even test + 23169 odd divisors");
        CHECK((long long)sqrt((double)INT_MAX) == 46340, "floor(sqrt(INT_MAX)) = 46340");
    }

    example("2.31", "The cost of testing a whole range");
    {
        int ns[] = { 10000, 100000 };
        for (size_t i = 0; i < ARRAY_LEN(ns); i++) {
            g_divisions = 0;
            int pi = 0, agree = 1;
            for (int k = 2; k <= ns[i]; k++) {
                bool a = is_prime_counted(k);
                pi += a;
                if (a != is_prime(k)) agree = 0;
            }
            long long cross, exact;
            int ps = sieve(ns[i], &cross, &exact);
            printf("n = %6d: trial division %8lld divisions, sieve %6lld crossings (pi = %d)\n",
                   ns[i], g_divisions, cross, pi);
            CHECK(agree && ps == pi, "instrumented copy agrees with is_prime and with the sieve");
            CHECK(g_divisions > 3 * cross, "trial division does several times more work");
            double ratio = (double)g_divisions / cross;
            CHECK(fabs(ratio - (ns[i] == 10000 ? 3.9 : 7.5)) < 0.05, "ratio 3.9 then 7.5");
        }
    }

    /* ---------------- 2.5.2 ---------------- */
    example("2.32", "pi(100000) two ways");
    {
        long long cross, exact;
        int ps = sieve(100000, &cross, &exact);
        int trial = 0;
        for (int i = 2; i <= 100000; i++) trial += is_prime(i);
        printf("pi(100000) = %d by sieve, %d by course is_prime\n", ps, trial);
        CHECK(ps == 9592 && trial == 9592, "pi(1e5) = 9592");
        CHECK(sieve(30, &cross, &exact) == 10, "pi(30) = 10");
    }

    example("2.33", "Counting the sieve's work: Mertens' theorem");
    {
        const double M = 0.2614972128;                   /* Meissel-Mertens constant */
        int ns[] = { 10000, 100000, 1000000 };
        printf("      n   crossings  n(lnln sqrt(n) + M)  crossings / (n lnln n)\n");
        for (size_t i = 0; i < ARRAY_LEN(ns); i++) {
            long long cross, exact;
            int n = ns[i];
            sieve(n, &cross, &exact);
            double approx = n * (log(log(sqrt((double)n))) + M);
            double ratio = cross / (n * log(log((double)n)));
            printf("%7d  %10lld  %19.0f  %.3f\n", n, cross, approx, ratio);
            CHECK(cross == exact, "crossings = sum over p <= sqrt(n) of floor(n/p) - p + 1");
            CHECK(fabs(cross - approx) / approx < 0.06, "Mertens estimate within 6%%");
        }
        CHECK(fabs(log(log(1e6)) - 2.6) < 0.05 && fabs(log(log(1e9)) - 3.0) < 0.05, "lnln n: 2.6 and 3.0");
    }

    /* ======================================================================= */
    printf("\n--- Exercise answers\n");
    {
        /* Exercise 2.3: clamp */
        printf("clamp: %d %d %d\n", clamp(-5, 0, 10), clamp(5, 0, 10), clamp(15, 0, 10));
        CHECK(clamp(-5, 0, 10) == 0 && clamp(5, 0, 10) == 5 && clamp(15, 0, 10) == 10, "clamp");

        /* Exercise 2.5: div(7, -2) */
        div_t d = div(7, -2);
        printf("div(7, -2) = {%d, %d}\n", d.quot, d.rem);
        CHECK(d.quot == -3 && d.rem == 1, "div(7,-2)");

        /* Exercise 2.7: (unsigned)-3 */
        printf("(unsigned)-3 = %u\n", (unsigned)-3);
        CHECK((unsigned)-3 == 4294967293u, "(unsigned)-3");

        /* Exercise 2.10: digit_sum */
        printf("digit_sum(2026) = %d, digit_sum(4294967295) = %d\n", digit_sum(2026), digit_sum(4294967295u));
        CHECK(digit_sum(2026) == 10 && digit_sum(4294967295u) == 4 + 2 + 9 + 4 + 9 + 6 + 7 + 2 + 9 + 5, "digit sums");

        /* Exercise 2.13: 1 MiB / 64 */
        printf("1 MiB / 64 = %d\n", 1024 * 1024 / 64);
        CHECK(1024 * 1024 / 64 == 16384, "1 MiB / 64");

        /* Exercise 2.14: halving depth on 1e6 elements */
        int sd = split_depth(1000000);
        printf("halving depth for 1e6 elements: %d (= ceil(log2 1e6) + 1)\n", sd);
        CHECK(sd == 21 && (1 << 19) < 1000000 && 1000000 <= (1 << 20), "depth 21 = 20 + 1");
        CHECK(1000000L * 48 == 48000000L && fabs(48000000.0 / 8388608.0 - 6) < 0.5, "48 MB is about six times 8 MiB");

        /* Exercise 2.16: naive fib(40) calls */
        long long c40 = 2 * fibonacci(41) - 1;
        printf("naive fib(40) calls = %lld\n", c40);
        CHECK(c40 == 331160281LL && fibonacci(41) == 165580141LL, "2F(41)-1");

        /* Exercise 2.17: binomial calls */
        g_calls = 0;
        long long c = binom_naive(20, 10);
        printf("binom(20,10) = %lld with %lld calls\n", c, g_calls);
        CHECK(c == 184756 && g_calls == 2 * c - 1, "calls = 2C - 1");

        /* Exercise 2.23: u64 gcd depth */
        unsigned long long a = 0, b = 1;
        for (int i = 0; i < 92; i++) { unsigned long long t = a + b; a = b; b = t; }
        /* now a = F(92), b = F(93) */
        int s93 = gcd_steps_u64(b, a);
        printf("gcd steps (F93, F92) in unsigned long long: %d\n", s93);
        CHECK(b == 12200160415121876738ULL && s93 == 91, "91 steps");
        int s93swap = gcd_steps_u64(a, b);
        printf("gcd steps (F92, F93), arguments swapped: %d\n", s93swap);
        CHECK(s93swap == 92, "swapped arguments: one extra step, 92 steps and 93 calls");

        /* Exercise 2.26 / Example 2.21: with a < b the first step only swaps */
        {
            int f46 = (int)fibonacci(46), f45 = (int)fibonacci(45);
            reset_counters();
            int g = gcd_counted(f45, f46);
            printf("gcd(F45, F46) = %d: %d steps, depth %d\n", g, gcd_steps(f45, f46), g_max_depth);
            CHECK(g == 1 && gcd_steps(f45, f46) == 45 && g_max_depth == 46, "a < b: 45 steps, depth 46");
        }
        CHECK(b + a < b, "F(94) does not fit in 64 bits (it wraps)");

        /* Exercise 2.27: lcm */
        printf("lcm(4, 6) = %lld   lcm(65536, 65537) = %lld\n", lcm_ll(4, 6), lcm_ll(65536, 65537));
        CHECK(lcm_ll(4, 6) == 12 && lcm_ll(65536, 65537) == 65536LL * 65537 &&
              65536LL * 65537 == 4295032832LL && 4295032832LL > INT_MAX, "lcm");

        /* Exercise 2.28: largest Fibonacci in int */
        printf("F(46) = %lld, F(47) = %lld\n", fibonacci(46), fibonacci(47));
        CHECK(fibonacci(46) <= INT_MAX && fibonacci(47) > INT_MAX, "F(46) largest int");

        /* Exercise 2.29: largest n! in unsigned long long */
        unsigned long long uf = 1;
        int last = 0;
        for (int n = 2; n < 40; n++) {
            if (__builtin_mul_overflow(uf, (unsigned long long)n, &uf)) { last = n - 1; break; }
        }
        printf("largest n with n! in unsigned long long: %d\n", last);
        CHECK(last == 20, "20 again");

        /* Exercise 2.31: x^15 */
        int sq, pr;
        pow_sq(2, 15, &sq, &pr);
        printf("x^15 by binary method: %d multiplications\n", sq + pr);
        CHECK(sq + pr == 6, "6 for the binary method; an addition chain does it in 5");

        /* Exercise 2.33: (2^32 - 1)^2 */
        printf("(2^32 - 1)^2 = %llu\n", 4294967295ULL * 4294967295ULL);
        CHECK(4294967295ULL * 4294967295ULL == 18446744065119617025ULL &&
              4294967295ULL * 4294967295ULL <= ULLONG_MAX, "(2^32-1)^2 fits in 64 bits");

        /* Exercise 2.35: sum of primes below 1000 */
        long sum = 0;
        int cnt = 0;
        for (int i = 2; i < 1000; i++) if (is_prime(i)) { sum += i; cnt++; }
        printf("primes below 1000: %d, sum %ld\n", cnt, sum);
        CHECK(cnt == 168 && sum == 76127, "168 primes, sum 76127");

        /* pi(1e6) */
        long long cross, exact;
        int p6 = sieve(1000000, &cross, &exact);
        printf("pi(1000000) = %d\n", p6);
        CHECK(p6 == 78498, "pi(1e6)");

        /* Exercise 2.36: memory for n = 1e9 */
        long long n9 = 1000000000LL;
        printf("bytes for n = 1e9: bool %lld, bits %lld, odd bits %lld\n", n9 + 1, (n9 + 8) / 8, (n9 / 2 + 8) / 8);
        CHECK((n9 + 8) / 8 == 125000001LL && (n9 / 2 + 8) / 8 == 62500001LL, "memory sizes");
    }

    return book_finish(2);
}
