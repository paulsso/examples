/*
 * ============================================================================
 *  theory_examples.c — worked examples for THEORY.md (C programming course)
 * ============================================================================
 *
 *  Every number quoted in THEORY.md is printed by this program. Each example
 *  checks its own results with CHECK(); the program exits nonzero if any
 *  check fails. `make theory` builds it with the course's flags PLUS
 *  -fsanitize=address,undefined, so the examples are also proven free of
 *  memory errors, leaks, and the undefined behaviour UBSan can detect.
 *
 *  Testing static functions: main.c's functions are `static`, so they are
 *  reachable only from inside main.c's translation unit. The standard trick
 *  is to #include the .c file, renaming its main() so ours can take over.
 *  Everything below therefore exercises the course's REAL code.
 *
 *  Interfaces: Chapter 12 builds two abstract interfaces as structs of
 *  function pointers (vtables) — System (a Hamiltonian system) and
 *  Integrator (a time-stepping scheme) — with several implementations each,
 *  plus a decorator that counts force evaluations.
 * ============================================================================
 */

#define main course_main
#include "main.c"
#undef main

#include <complex.h>
#include <float.h>
#include <stdint.h>
#include <time.h>

/* ---------------------------------------------------------------------------
 * Self-checking harness
 * ------------------------------------------------------------------------- */

static int g_checks = 0;
static int g_failures = 0;

static void check_impl(int line, bool ok, const char *fmt, ...)
{
    va_list ap;
    g_checks++;
    if (!ok) g_failures++;
    printf("  [%s] ", ok ? "ok" : "FAIL");
    va_start(ap, fmt);
    vprintf(fmt, ap);
    va_end(ap);
    if (!ok) printf("   (theory_examples.c:%d)", line);
    printf("\n");
}

#define CHECK(...) check_impl(__LINE__, __VA_ARGS__)

static void section(const char *title)
{
    printf("\n== %s ==\n", title);
}

/* C11 _Generic: the type of an expression, as a string. The best tool there
 * is for SEEING the integer promotions and usual arithmetic conversions. */
#define TYPE_NAME(x) _Generic((x),                                    \
    char: "char", signed char: "signed char",                          \
    unsigned char: "unsigned char", short: "short",                    \
    unsigned short: "unsigned short", int: "int", unsigned: "unsigned",\
    long: "long", unsigned long: "unsigned long",                      \
    long long: "long long", unsigned long long: "unsigned long long",  \
    float: "float", double: "double", long double: "long double",     \
    default: "other")

/* Strict -std=c11 does not define PI (it is POSIX). */
static const double PI = 3.14159265358979323846;

/* Deterministic PRNG (xorshift64*) so every run prints the same numbers. */
static uint64_t g_rng = 0x9E3779B97F4A7C15ull;
static uint64_t rng_next(void)
{
    g_rng ^= g_rng >> 12;
    g_rng ^= g_rng << 25;
    g_rng ^= g_rng >> 27;
    return g_rng * 2685821657736338717ull;
}

static double now_seconds(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* ===========================================================================
 * 1. Fundamentals — abstract machine, promotions, overflow, IEEE 754
 * ===========================================================================
 */

static char g_order[8];
static int g_order_len;

static int logged(char tag, int value)
{
    g_order[g_order_len++] = tag;
    return value;
}

static int add3(int a, int b, int c) { return a + b + c; }

/* Portable overflow-checked addition (what C23's ckd_add standardizes). */
static bool checked_add(int a, int b, int *out)
{
    if ((b > 0 && a > INT_MAX - b) || (b < 0 && a < INT_MIN - b)) return false;
    *out = a + b;
    return true;
}

static uint64_t double_bits(double d)
{
    uint64_t u;
    memcpy(&u, &d, sizeof u);      /* the strict-aliasing-safe way to pun */
    return u;
}

/* Distance in units-in-the-last-place between two finite doubles of the
 * same sign: IEEE 754 orders same-sign doubles like their bit patterns. */
static uint64_t ulp_distance(double a, double b)
{
    uint64_t ua = double_bits(a), ub = double_bits(b);
    return ua > ub ? ua - ub : ub - ua;
}

static void chapter_1(void)
{
    section("1. fundamentals: abstract machine, promotions, overflow, IEEE 754");

    /* --- sequence points: argument evaluation order is UNSPECIFIED --- */
    g_order_len = 0;
    int s = add3(logged('a', 1), logged('b', 2), logged('c', 3));
    g_order[g_order_len] = '\0';
    printf("  add3(log a, log b, log c): evaluation order observed = \"%s\"\n", g_order);
    CHECK(s == 6 && g_order_len == 3,
          "result is defined (6) even though the order is unspecified");

    /* --- integer promotions, made visible with _Generic --- */
    unsigned char uc1 = 200, uc2 = 100;
    unsigned short us = 65535;
    printf("  type of uc + uc        : %s\n", TYPE_NAME(uc1 + uc2));
    printf("  type of 'a'            : %s   (character constants are int in C)\n", TYPE_NAME('a'));
    printf("  type of us * us        : %s   (65535*65535 overflows it: UB)\n", TYPE_NAME(us * us));
    printf("  type of 1u + 1L        : %s\n", TYPE_NAME(1u + 1L));
    printf("  type of 1u + 1LL       : %s\n", TYPE_NAME(1u + 1LL));
    printf("  type of 0.1f * 2       : %s\n", TYPE_NAME(0.1f * 2));
    CHECK(uc1 + uc2 == 300, "unsigned char + unsigned char computed in int: 300");
    CHECK((unsigned char)(uc1 + uc2) == 44, "converting back to unsigned char wraps: 44");
    CHECK((uint32_t)us * us == 4294836225u, "safe: widen one operand first -> 4294836225");

    /* usual arithmetic conversions: int meets unsigned -> unsigned */
    int neg = -1;
    CHECK((unsigned)neg == UINT_MAX, "-1 converts to UINT_MAX, so (-1 < 0u) is false");
    CHECK(LONG_MAX >= (long)UINT_MAX, "LP64: long holds every unsigned, so -1L < 1u is true here");

    /* truncation toward zero, and the division identity */
    CHECK(-7 / 2 == -3 && -7 % 2 == -1 && (-7 / 2) * 2 + (-7 % 2) == -7,
          "-7/2 == -3, -7%%2 == -1, (a/b)*b + a%%b == a");

    /* --- overflow: unsigned wraps (defined), signed overflow is UB --- */
    CHECK(UINT_MAX + 1u == 0u && 0u - 1u == UINT_MAX, "unsigned arithmetic is mod 2^32");
    int r = 0;
    CHECK(!checked_add(INT_MAX, 1, &r) && checked_add(INT_MAX, -1, &r) && r == INT_MAX - 1,
          "checked_add refuses INT_MAX + 1, accepts INT_MAX - 1");
#if defined(__GNUC__)
    bool overflowed = __builtin_add_overflow(INT_MAX, 1, &r);   /* sequence it first! */
    CHECK(overflowed && r == INT_MIN,
          "__builtin_add_overflow reports it and yields the wrapped value %d", r);
    unsigned big = 3000000000u;
    long long converted = (int)big;
    printf("  (int)3000000000u = %lld  (implementation-defined; GCC reduces mod 2^32)\n", converted);
    CHECK(converted == 3000000000LL - 4294967296LL, "GCC's documented modulo conversion");
#endif

    /* --- IEEE 754 binary64 --- */
    double a = 0.1, b = 0.2, sum = a + b;
    printf("  0.1 + 0.2 = %.17g, 0.3 = %.17g, ulp distance %llu\n",
           sum, 0.3, (unsigned long long)ulp_distance(sum, 0.3));
    printf("  0.1 is stored as %a = %.25f\n", 0.1, 0.1);
    CHECK(sum != 0.3 && ulp_distance(sum, 0.3) == 1, "0.1 + 0.2 is exactly one ulp above 0.3");
    CHECK(1.0 + DBL_EPSILON / 2 == 1.0 && 1.0 + DBL_EPSILON * 0.75 > 1.0,
          "round-half-to-even: 1 + eps/2 == 1, 1 + 0.75 eps rounds up");
    CHECK((float)16777217 == 16777216.0f, "float has 24-bit significand: 2^24+1 -> 2^24");
    CHECK((double)9007199254740993LL == 9007199254740992.0, "double has 53 bits: 2^53+1 -> 2^53");
    double nan = NAN, nz = -0.0;
    CHECK(nan != nan && nz == 0.0 && signbit(nz) && 1.0 / nz == -INFINITY,
          "NaN != NaN; -0.0 == 0.0 but 1/-0.0 == -inf");
    CHECK((1e16 + 1.0) - 1e16 == 0.0 && (1e16 - 1e16) + 1.0 == 1.0,
          "addition is not associative");
    printf("  FLT_EVAL_METHOD = %d (0: each operation rounds to its own type)\n", (int)FLT_EVAL_METHOD);

    /* catastrophic cancellation */
    double x = 1e-8;
    double naive = (1.0 - cos(x)) / (x * x);
    double stable = 2.0 * sin(x / 2) * sin(x / 2) / (x * x);
    printf("  (1-cos x)/x^2 at x=1e-8: naive %.17g, stable %.17g (exact -> 0.5)\n", naive, stable);
    CHECK(naive == 0.0 && fabs(stable - 0.5) < 1e-15, "cancellation destroys the naive form");

    /* a simulation clock: t += dt drifts; Kahan summation does not */
    const long steps = 10000000;
    const double dt = 0.001;
    double t = 0.0, kt = 0.0, comp = 0.0;
    float tf = 0.0f;
    for (long i = 0; i < steps; i++) {
        t += dt;
        tf += (float)dt;
        double y = dt - comp;               /* Kahan: carry the lost low bits */
        double tmp = kt + y;
        comp = (tmp - kt) - y;
        kt = tmp;
    }
    double exact = (double)steps * dt;      /* 10000, exactly representable */
    printf("  t += 0.001, 10^7 steps: double err %.3e, float err %.3e, Kahan err %.3e\n",
           t - exact, (double)tf - exact, kt - exact);
    CHECK(fabs(kt - exact) < fabs(t - exact) && fabs(t - exact) < 1e-5 &&
          fabs((double)tf - exact) > 100.0,
          "Kahan clock beats naive double; float clock is off by > 100 s");
}

/* ===========================================================================
 * 2. Functions & recursion — invariants, limits, complexity
 * ===========================================================================
 */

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

static long long power_by_squaring(long long base, unsigned exp, int *mults)
{
    long long result = 1;
    *mults = 0;
    while (exp > 0) {
        if (exp & 1u) { result *= base; (*mults)++; }
        exp >>= 1;
        if (exp > 0) { base *= base; (*mults)++; }
    }
    return result;
}

static void chapter_2(void)
{
    section("2. functions: Euclid/Lame, overflow limits, fast power, sieve");

    /* Lame: consecutive Fibonacci numbers are Euclid's worst case. */
    printf("  gcd steps on Fibonacci pairs:");
    for (int n = 10; n <= 40; n += 10) {
        int f1 = (int)fibonacci(n + 1), f0 = (int)fibonacci(n);
        printf(" gcd(F%d,F%d):%d", n + 1, n, gcd_steps(f1, f0));
        if (gcd(f1, f0) != 1) printf("!");
    }
    printf("\n");
    CHECK(gcd_steps((int)fibonacci(41), (int)fibonacci(40)) == 39 && gcd(48, 36) == 12,
          "gcd(F(n+1), F(n)) takes n-1 steps; course gcd(48,36) == 12");

    /* Where long long runs out. */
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
    printf("  largest n with F(n) in long long: %d (F = %lld)\n", last_fib, fibonacci(last_fib));
    printf("  largest n with n! in long long  : %d (n! = %lld)\n", last_fact, factorial_iterative(last_fact));
    CHECK(last_fib == 92 && last_fact == 20 && factorial_recursive(20) == factorial_iterative(20),
          "F(92) and 20! are the long long limits");

    int mults = 0;
    long long p = power_by_squaring(2, 62, &mults);
    printf("  2^62: int_power uses 62 multiplications, squaring uses %d\n", mults);
    CHECK(p == int_power(2, 62) && p == (1LL << 62), "fast power agrees with int_power");

    /* Sieve vs trial division. */
    enum { LIMIT = 100000 };
    static bool composite[LIMIT + 1];
    int sieve_count = 0, trial_count = 0;
    for (int i = 2; i <= LIMIT; i++) {
        if (!composite[i]) {
            sieve_count++;
            for (long long j = (long long)i * i; j <= LIMIT; j += i) composite[j] = true;
        }
        if (is_prime(i)) trial_count++;
    }
    printf("  pi(100000) = %d by sieve, %d by course is_prime\n", sieve_count, trial_count);
    CHECK(sieve_count == 9592 && trial_count == 9592, "prime counting agrees: 9592");
}

/* ===========================================================================
 * 3. Arrays & strings — decay, and the quadratic-strlen trap
 * ===========================================================================
 */

/* The [10] is decorative: the parameter's type IS int *. (`sizeof arr` here
 * would return sizeof(int *); GCC flags exactly that with
 * -Wsizeof-array-argument, so we ask _Generic for the type instead.) */
static bool param_is_pointer(int arr[10])
{
    return _Generic(arr, int *: true, default: false);
}

static size_t g_scanned;
static size_t counting_strlen(const char *s)
{
    size_t n = 0;
    while (s[n] != '\0') n++;
    g_scanned += n + 1;
    return n;
}

static void chapter_3(void)
{
    section("3. arrays & strings: decay, array pointers, Schlemiel");
    int arr[10] = { 0 };
    int (*whole)[10] = &arr;
    printf("  sizeof arr in caller = %zu; inside f(int arr[10]) arr has type int * (%zu bytes)\n",
           sizeof arr, sizeof(int *));
    CHECK(sizeof arr == 10 * sizeof(int) && param_is_pointer(arr),
          "the parameter is a pointer: length lost");
    CHECK((char *)(whole + 1) - (char *)whole == (ptrdiff_t)sizeof arr &&
          (char *)(arr + 1) - (char *)arr == (ptrdiff_t)sizeof(int),
          "&arr + 1 steps a whole array (40 bytes); arr + 1 steps one int");
    CHECK((void *)whole == (void *)arr, "same address, different types");

    /* strlen in the loop condition: O(n^2). */
    char text[2001];
    memset(text, 'x', 2000);
    text[2000] = '\0';
    g_scanned = 0;
    size_t upper = 0;
    for (size_t i = 0; i < counting_strlen(text); i++) upper++;
    size_t quadratic = g_scanned;
    g_scanned = 0;
    size_t len = counting_strlen(text);
    for (size_t i = 0; i < len; i++) upper++;
    printf("  bytes scanned, strlen in condition: %zu; hoisted: %zu\n", quadratic, g_scanned);
    CHECK(quadratic == 2001u * 2001u && g_scanned == 2001 && upper == 4000, "n=2000: (n+1)^2 vs n+1");

    /* The course's string functions, edge cases included. */
    char buf[32];
    my_strcpy(buf, "abc");
    my_strcat(buf, "def");
    CHECK(strcmp(buf, "abcdef") == 0 && my_strlen(buf) == 6, "my_strcpy + my_strcat");
    CHECK(my_strcmp("\xff", "a") > 0 && strcmp("\xff", "a") > 0,
          "my_strcmp compares as unsigned char, like strcmp");
    char empty[1] = "";
    string_reverse(empty);
    CHECK(is_palindrome("") && is_palindrome("A man, a plan, a canal: Panama") &&
          !is_palindrome("ab") && empty[0] == '\0', "palindrome and empty-string edges");
    CHECK(count_words("  two   words ") == 2 && count_words("") == 0, "count_words state machine");
}

/* ===========================================================================
 * 4. Matrices — row-major addressing, VLAs, Pauli algebra
 * ===========================================================================
 */

static void cmatmul(size_t n, double complex a[n][n], double complex b[n][n],
                    double complex out[n][n])
{
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++) {
            double complex acc = 0;
            for (size_t k = 0; k < n; k++) acc += a[r][k] * b[k][c];
            out[r][c] = acc;
        }
}

static double cmat_dist(size_t n, double complex a[n][n], double complex b[n][n])
{
    double d = 0;
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++) d += cabs(a[r][c] - b[r][c]);
    return d;
}

static void chapter_4(void)
{
    section("4. matrices: row-major layout, VLA parameters, Pauli matrices");
    int m[MAT_N][MAT_N] = { {1, 2, 3}, {4, 5, 6}, {7, 8, 9} };
    bool rowmajor = true;
    for (int r = 0; r < MAT_N; r++)
        for (int c = 0; c < MAT_N; c++)
            rowmajor &= (char *)&m[r][c] == (char *)m + (size_t)(r * MAT_N + c) * sizeof(int);
    CHECK(rowmajor, "&m[r][c] == (char *)m + (r*N + c)*sizeof(int)");

    /* (AB)^T == B^T A^T, using the course's multiply and transpose */
    int b[MAT_N][MAT_N] = { {2, 0, 1}, {1, 3, 0}, {0, 1, 4} };
    int ab[MAT_N][MAT_N], abt[MAT_N][MAT_N], at[MAT_N][MAT_N], bt[MAT_N][MAT_N], btat[MAT_N][MAT_N];
    matrix_multiply(m, b, ab);
    matrix_transpose(ab, abt);
    matrix_transpose(m, at);
    matrix_transpose(b, bt);
    matrix_multiply(bt, at, btat);
    CHECK(memcmp(abt, btat, sizeof abt) == 0, "course multiply/transpose satisfy (AB)^T = B^T A^T");

    /* Runtime-sized matrices: a pointer to a VLA row, one malloc. */
    size_t n = 5;
    double (*h)[n] = malloc(sizeof(double[n][n]));
    if (h == NULL) { CHECK(false, "malloc"); return; }
    for (size_t r = 0; r < n; r++)
        for (size_t c = 0; c < n; c++) h[r][c] = 1.0 / (double)(r + c + 1);   /* Hilbert */
    CHECK(h[3][4] == 1.0 / 8 && (char *)&h[4][0] - (char *)h == (ptrdiff_t)(4 * n * sizeof(double)),
          "double (*h)[n]: h[r][c] indexing on one heap block");
    free(h);

    /* Pauli matrices: sigma_x sigma_y = i sigma_z, sigma^2 = 1. */
    double complex sx[2][2] = { {0, 1}, {1, 0} };
    double complex sy[2][2] = { {0, -I}, {I, 0} };
    double complex sz[2][2] = { {1, 0}, {0, -1} };
    double complex id[2][2] = { {1, 0}, {0, 1} };
    double complex xy[2][2], yx[2][2], isz[2][2], xx[2][2], comm[2][2], two_isz[2][2];
    cmatmul(2, sx, sy, xy);
    cmatmul(2, sy, sx, yx);
    cmatmul(2, sx, sx, xx);
    for (int r = 0; r < 2; r++)
        for (int c = 0; c < 2; c++) {
            isz[r][c] = I * sz[r][c];
            comm[r][c] = xy[r][c] - yx[r][c];
            two_isz[r][c] = 2 * I * sz[r][c];
        }
    CHECK(cmat_dist(2, xy, isz) == 0 && cmat_dist(2, xx, id) == 0 && cmat_dist(2, comm, two_isz) == 0,
          "sx sy = i sz, sx^2 = 1, [sx, sy] = 2i sz (exact in complex double)");
}

/* ===========================================================================
 * 5. Pointers — scaling, provenance, dispatch
 * ===========================================================================
 */

static void chapter_5(void)
{
    section("5. pointers: arithmetic scaling, provenance, dispatch");
    int ia[2];
    double da[2];
    Student sa[2];
    printf("  p+1 advances: int %td, double %td, Student %td bytes\n",
           (char *)(ia + 1) - (char *)ia, (char *)(da + 1) - (char *)da,
           (char *)(sa + 1) - (char *)sa);
    CHECK((char *)(sa + 1) - (char *)sa == (ptrdiff_t)sizeof(Student), "arithmetic scales by sizeof");

    /* Provenance: a one-past-the-end pointer may compare EQUAL to another
     * object's address — and is still not a pointer to that object. */
    struct { int x[4]; int y[4]; } pair;
    int *past_x = pair.x + 4;           /* legal to form, illegal to deref */
    printf("  pair.x + 4 == pair.y ? %s (same bits, different provenance)\n",
           (void *)past_x == (void *)pair.y ? "yes" : "no");
    CHECK(past_x - pair.x == 4, "one-past-the-end is a valid pointer value for arithmetic");

    int arr[] = { 3, 9, 4 };
    int *mx = find_max_ptr(arr, ARRAY_LEN(arr));
    CHECK(mx - arr == 1 && apply_operation(6, 7, op_mul) == 42,
          "course find_max_ptr returns &arr[1]; apply_operation dispatches");
}

/* ===========================================================================
 * 6. Structs — layout, padding, alignment; unions and strict aliasing
 * ===========================================================================
 */

struct Padded    { char a; double b; char c; };
struct Reordered { double b; char a; char c; };

static float q_rsqrt(float number)
{
    uint32_t i;
    float y = number;
    memcpy(&i, &y, sizeof i);                 /* NOT *(long *)&y — that is UB */
    i = 0x5f3759dfu - (i >> 1);
    memcpy(&y, &i, sizeof y);
    return y * (1.5f - 0.5f * number * y * y); /* one Newton step */
}

static void chapter_6(void)
{
    section("6. structs: padding, alignment, unions, strict aliasing");
    printf("  Student: size %zu, align %zu; offsets name %zu, id %zu, gpa %zu\n",
           sizeof(Student), _Alignof(Student), offsetof(Student, name),
           offsetof(Student, id), offsetof(Student, gpa));
    printf("  {char, double, char} = %zu bytes; {double, char, char} = %zu bytes\n",
           sizeof(struct Padded), sizeof(struct Reordered));
    printf("  TaggedValue = %zu bytes (tag %zu + pad + union %zu); max_align_t align %zu\n",
           sizeof(TaggedValue), sizeof(ValueTag), sizeof(((TaggedValue *)0)->as),
           _Alignof(max_align_t));
    size_t pad = offsetof(Student, gpa) - (offsetof(Student, id) + sizeof(int));
    CHECK(offsetof(Student, gpa) % _Alignof(double) == 0 && sizeof(Student) % _Alignof(Student) == 0,
          "every member aligned; size is a multiple of the alignment");
    CHECK(sizeof(struct Reordered) < sizeof(struct Padded),
          "ordering members by decreasing alignment removes padding");
    printf("  Student has %zu padding bytes between id and gpa\n", pad);

    /* Type punning: memcpy and union are defined; pointer casts are not. */
    float one = 1.0f;
    uint32_t via_memcpy;
    memcpy(&via_memcpy, &one, sizeof via_memcpy);
    union { float f; uint32_t u; } pun = { .f = 1.0f };
    printf("  bits of 1.0f: memcpy 0x%08x, union 0x%08x\n", (unsigned)via_memcpy, (unsigned)pun.u);
    CHECK(via_memcpy == 0x3f800000u && pun.u == via_memcpy, "both legal punning routes agree");

    float worst = 0;
    for (float v = 0.01f; v < 1000.0f; v *= 1.01f) {
        float rel = fabsf(q_rsqrt(v) * sqrtf(v) - 1.0f);
        if (rel > worst) worst = rel;
    }
    printf("  fast inverse sqrt (memcpy pun + 1 Newton step): max rel error %.5f\n", (double)worst);
    CHECK(worst < 0.002f, "within 0.2%% everywhere");
}

/* ===========================================================================
 * 7. Dynamic memory — a toy malloc, and the amortized doubling proof
 * ===========================================================================
 */

/* A first-fit allocator with 16-byte headers, splitting and coalescing,
 * over one arena. The arena itself comes from malloc: memory with no
 * declared type, so storing BlockHeaders into it is legal (a static
 * unsigned char array would have a declared type, and accessing it as
 * BlockHeader would break strict aliasing). */
typedef struct {
    size_t size;      /* payload bytes after this header */
    size_t free;      /* 1 = free; size_t keeps the header 16 bytes */
} BlockHeader;

enum { ARENA_SIZE = 4096, ARENA_ALIGN = 16 };
static unsigned char *g_arena;

static BlockHeader *blk_next(BlockHeader *b)
{
    unsigned char *n = (unsigned char *)b + sizeof *b + b->size;
    return n < g_arena + ARENA_SIZE ? (BlockHeader *)n : NULL;
}

static void arena_init(void)
{
    BlockHeader *b = (BlockHeader *)g_arena;
    b->size = ARENA_SIZE - sizeof *b;
    b->free = 1;
}

static void *arena_alloc(size_t n)
{
    n = (n + ARENA_ALIGN - 1) & ~(size_t)(ARENA_ALIGN - 1);
    for (BlockHeader *b = (BlockHeader *)g_arena; b; b = blk_next(b)) {
        if (!b->free || b->size < n) continue;
        if (b->size >= n + sizeof *b + ARENA_ALIGN) {           /* split */
            BlockHeader *rest = (BlockHeader *)((unsigned char *)b + sizeof *b + n);
            rest->size = b->size - n - sizeof *b;
            rest->free = 1;
            b->size = n;
        }
        b->free = 0;
        return b + 1;
    }
    return NULL;
}

static void arena_free(void *p)
{
    ((BlockHeader *)p - 1)->free = 1;
    for (BlockHeader *b = (BlockHeader *)g_arena; b; b = blk_next(b)) {
        BlockHeader *n;
        while (b->free && (n = blk_next(b)) != NULL && n->free) {
            b->size += sizeof *n + n->size;                     /* coalesce */
        }
    }
}

static void arena_stats(int *blocks, size_t *free_total, size_t *largest)
{
    *blocks = 0; *free_total = 0; *largest = 0;
    for (BlockHeader *b = (BlockHeader *)g_arena; b; b = blk_next(b)) {
        (*blocks)++;
        if (b->free) {
            *free_total += b->size;
            if (b->size > *largest) *largest = b->size;
        }
    }
}

typedef size_t (*GrowthPolicy)(size_t cap);
static size_t grow_double(size_t cap) { return cap ? cap * 2 : 4; }
static size_t grow_half(size_t cap)   { return cap ? cap + cap / 2 : 4; }
static size_t grow_add16(size_t cap)  { return cap + 16; }

/* Elements copied while pushing n items, assuming every growth copies. */
static unsigned long long copies_for(GrowthPolicy grow, size_t n, size_t *final_cap)
{
    unsigned long long copies = 0;
    size_t cap = 0;
    while (cap < n) {
        copies += cap;              /* realloc moves `size == cap` elements */
        cap = grow(cap);
    }
    *final_cap = cap;
    return copies;
}

static void chapter_7(void)
{
    section("7. dynamic memory: a toy allocator, amortized doubling");
    g_arena = malloc(ARENA_SIZE);
    if (g_arena == NULL) { CHECK(false, "malloc arena"); return; }
    arena_init();
    unsigned char *a = arena_alloc(100), *b = arena_alloc(200), *c = arena_alloc(100);
    printf("  alloc 100/200/100 -> offsets %td, %td, %td (16-byte header + rounding to 16)\n",
           a - g_arena, b - g_arena, c - g_arena);
    CHECK(a - g_arena == 16 && b - a == 16 + 112 && c - b == 16 + 208,
          "payload offsets reflect headers and 16-byte rounding");
    arena_free(b);
    unsigned char *d = arena_alloc(150);
    CHECK(d == b, "first fit reuses the freed 208-byte hole for a 150-byte request");
    arena_free(a);
    int blocks; size_t free_total, largest;
    arena_stats(&blocks, &free_total, &largest);
    printf("  after free(a): %d blocks, %zu bytes free, largest hole %zu\n", blocks, free_total, largest);
    CHECK(arena_alloc(free_total) == NULL,
          "external fragmentation: total free bytes cannot be served as one block");
    arena_free(c);
    arena_free(d);
    arena_stats(&blocks, &free_total, &largest);
    printf("  after freeing everything: %d block, %zu bytes free\n", blocks, free_total);
    CHECK(blocks == 1 && free_total == ARENA_SIZE - sizeof(BlockHeader), "coalescing restores one block");
    free(g_arena);

    /* The course's IntVector: count reallocations while pushing 10^6. */
    IntVector v;
    vec_init(&v);
    size_t n = 1000000, last_cap = 0;
    int reallocs = 0;
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        ok &= vec_push(&v, (int)i);
        if (v.capacity != last_cap) { reallocs++; last_cap = v.capacity; }
    }
    printf("  course vec_push x 10^6: %d reallocations, final capacity %zu\n", reallocs, v.capacity);
    CHECK(ok && v.size == n && vec_get(&v, 999999) == 999999 && reallocs == 19 && v.capacity == 1048576,
          "capacities 4, 8, ..., 2^20: 19 reallocations");
    vec_free(&v);

    struct { const char *name; GrowthPolicy grow; } policies[] = {
        { "x2   ", grow_double }, { "x1.5 ", grow_half }, { "+16  ", grow_add16 },
    };
    for (size_t i = 0; i < ARRAY_LEN(policies); i++) {
        size_t cap;
        unsigned long long cp = copies_for(policies[i].grow, n, &cap);
        printf("  growth %s: %13llu element copies (%.2f per push), final capacity %zu\n",
               policies[i].name, cp, (double)cp / (double)n, cap);
        if (policies[i].grow == grow_double) CHECK(cp <= 2 * n, "doubling: copies <= 2n");
        if (policies[i].grow == grow_add16)  CHECK(cp > 1000ull * n, "additive growth is quadratic");
    }

    /* calloc-style overflow check: n * size can wrap. */
    size_t huge = SIZE_MAX / 2 + 2;
    size_t wrapped = huge * sizeof(int);
    printf("  (SIZE_MAX/2 + 2) * sizeof(int) wraps to %zu bytes\n", wrapped);
    CHECK(wrapped == 4 && huge > SIZE_MAX / sizeof(int), "guard with n > SIZE_MAX / size before malloc");
}

/* ===========================================================================
 * 8. Data structures — circular buffers, cache behaviour, hashing
 * ===========================================================================
 */

/* Power-of-two ring with FREE-RUNNING unsigned counters: size = tail - head
 * is correct across wraparound because unsigned subtraction is mod 2^32. */
enum { RING_CAP = 8 };
typedef struct {
    double buf[RING_CAP];
    uint32_t head, tail;
} Ring;

static void ring_push(Ring *r, double x) { r->buf[r->tail++ & (RING_CAP - 1)] = x; }
static double ring_at(const Ring *r, uint32_t age) /* 0 = newest */
{
    return r->buf[(r->tail - 1 - age) & (RING_CAP - 1)];
}

static double time_sum_array(const int *a, size_t n, long *out)
{
    double best = 1e9;
    for (int rep = 0; rep < 3; rep++) {
        double t0 = now_seconds();
        long s = 0;
        for (size_t i = 0; i < n; i++) s += a[i];
        double dt = now_seconds() - t0;
        if (dt < best) best = dt;
        *out = s;
    }
    return best;
}

static double time_sum_list(const ListNode *head, long *out)
{
    double best = 1e9;
    for (int rep = 0; rep < 3; rep++) {
        double t0 = now_seconds();
        long s = 0;
        for (const ListNode *p = head; p != NULL; p = p->next) s += p->value;
        double dt = now_seconds() - t0;
        if (dt < best) best = dt;
        *out = s;
    }
    return best;
}

static void chapter_8(void)
{
    section("8. data structures: ring buffers, cache behaviour, hashing");

    /* The course queue, driven far past its capacity so indices wrap. */
    Queue q;
    queue_init(&q);
    int next_in = 0, next_out = 0;
    bool fifo = true;
    for (int round = 0; round < 1000; round++) {
        int burst = 1 + (int)(rng_next() % QUEUE_CAPACITY);
        for (int i = 0; i < burst && queue_enqueue(&q, next_in); i++) next_in++;
        int drain = 1 + (int)(rng_next() % QUEUE_CAPACITY);
        int v;
        for (int i = 0; i < drain && queue_dequeue(&q, &v); i++) fifo &= (v == next_out++);
    }
    printf("  course Queue: %d items through an 8-slot ring, head now %zu\n", next_out, q.head);
    CHECK(fifo && next_out > 1000, "FIFO order survives thousands of wraparounds");

    /* Free-running counters starting just below UINT32_MAX. */
    Ring r = { .head = UINT32_MAX - 3, .tail = UINT32_MAX - 3 };
    double window = 0, max_err = 0, tone_resid = 0;
    for (int i = 0; i < 64; i++) {
        double x = (i < 32) ? (double)(i % 5) : cos(2 * PI * i / RING_CAP); /* then fs/8 tone */
        if ((uint32_t)(r.tail - r.head) == RING_CAP) {
            window -= r.buf[r.head++ & (RING_CAP - 1)];
        }
        ring_push(&r, x);
        window += x;
        if (r.tail - r.head == RING_CAP) {
            double direct = 0;
            for (uint32_t k = 0; k < RING_CAP; k++) direct += ring_at(&r, k);
            max_err = fmax(max_err, fabs(window - direct));
            if (i >= 32 + RING_CAP - 1) tone_resid = fmax(tone_resid, fabs(window / RING_CAP));
        }
    }
    printf("  ring tail wrapped to %u; running-sum vs direct max err %.2e\n", (unsigned)r.tail, max_err);
    printf("  8-tap moving average of a fs/8 cosine: max |y| = %.2e (a spectral zero)\n", tone_resid);
    CHECK(r.tail < 100 && max_err < 1e-12, "size = tail - head is exact across the 2^32 wrap");
    CHECK(tone_resid < 1e-12, "moving average nulls f = fs/N");

    /* Cache behaviour: array vs linked list (in order) vs linked list (shuffled). */
    enum { N = 1 << 22 };
    int *arr = malloc(N * sizeof *arr);
    ListNode *pool = malloc(N * sizeof *pool);
    uint32_t *perm = malloc(N * sizeof *perm);
    if (!arr || !pool || !perm) { CHECK(false, "malloc benchmark"); free(arr); free(pool); free(perm); return; }
    for (uint32_t i = 0; i < N; i++) { arr[i] = (int)(i & 1023); pool[i].value = arr[i]; perm[i] = i; }
    for (uint32_t i = 0; i + 1 < N; i++) pool[i].next = &pool[i + 1];
    pool[N - 1].next = NULL;
    long s_arr, s_seq, s_rnd;
    double t_arr = time_sum_array(arr, N, &s_arr);
    double t_seq = time_sum_list(pool, &s_seq);
    for (uint32_t i = N - 1; i > 0; i--) {                 /* Fisher-Yates */
        uint32_t j = (uint32_t)(rng_next() % (i + 1));
        uint32_t t = perm[i]; perm[i] = perm[j]; perm[j] = t;
    }
    for (uint32_t i = 0; i + 1 < N; i++) pool[perm[i]].next = &pool[perm[i + 1]];
    pool[perm[N - 1]].next = NULL;
    double t_rnd = time_sum_list(&pool[perm[0]], &s_rnd);
    printf("  sum of 2^22 ints: array %.2f ns/elem, list in order %.2f, list shuffled %.2f\n",
           t_arr / N * 1e9, t_seq / N * 1e9, t_rnd / N * 1e9);
    printf("  bytes per element: array %zu, list node %zu (+ malloc header if allocated singly)\n",
           sizeof(int), sizeof(ListNode));
    CHECK(s_arr == s_seq && s_seq == s_rnd, "all three traversals compute the same sum");
    CHECK(t_rnd > 3 * t_arr, "shuffled list is >3x slower than the array (measured %.1fx)", t_rnd / t_arr);
    free(arr); free(pool); free(perm);

    /* djb2 modulo 16: since 33 == 1 (mod 16), h mod 16 depends only on the
     * SUM of the bytes — every anagram collides. */
    const char *anagrams[] = { "listen", "silent", "enlist", "tinsel", "inlets" };
    bool same16 = true, same32 = true;
    unsigned long h0 = hash_string(anagrams[0]);
    for (size_t i = 1; i < ARRAY_LEN(anagrams); i++) {
        unsigned long h = hash_string(anagrams[i]);
        same16 &= (h % 16 == h0 % 16);
        same32 &= (h % 32 == h0 % 32);
    }
    printf("  djb2 %% 16 of listen/silent/enlist/tinsel/inlets: all %lu\n", h0 % 16);
    CHECK(same16 && same32, "anagrams collide in 16 and 32 buckets (33 = 1 mod 32)");

    /* BST height: sorted vs shuffled insertion, course bst_insert. */
    TreeNode *sorted = NULL, *shuffled = NULL;
    int keys[1023];
    for (int i = 0; i < 1023; i++) keys[i] = i;
    for (int i = 0; i < 1023; i++) sorted = bst_insert(sorted, keys[i]);
    for (int i = 1022; i > 0; i--) { int j = (int)(rng_next() % (unsigned)(i + 1)); int t = keys[i]; keys[i] = keys[j]; keys[j] = t; }
    for (int i = 0; i < 1023; i++) shuffled = bst_insert(shuffled, keys[i]);
    printf("  BST of 1023 keys: height %d sorted, %d shuffled (perfect: 10)\n",
           bst_height(sorted), bst_height(shuffled));
    CHECK(bst_height(sorted) == 1023 && bst_height(shuffled) < 40, "sorted input degenerates to a list");
    bst_free(sorted);
    bst_free(shuffled);
}

/* ===========================================================================
 * 9. Algorithms — comparison lower bound, inversions, comparator overflow
 * ===========================================================================
 */

static long g_cmp;

static void merge_counted(int *arr, int *tmp, size_t lo, size_t mid, size_t hi)
{
    size_t i = lo, j = mid, k = lo;
    while (i < mid && j < hi) { g_cmp++; tmp[k++] = (arr[i] <= arr[j]) ? arr[i++] : arr[j++]; }
    while (i < mid) tmp[k++] = arr[i++];
    while (j < hi)  tmp[k++] = arr[j++];
    memcpy(arr + lo, tmp + lo, (hi - lo) * sizeof *arr);
}

static void msort_counted(int *arr, int *tmp, size_t lo, size_t hi)
{
    if (hi - lo < 2) return;
    size_t mid = lo + (hi - lo) / 2;
    msort_counted(arr, tmp, lo, mid);
    msort_counted(arr, tmp, mid, hi);
    merge_counted(arr, tmp, lo, mid, hi);
}

static bool next_permutation(int *a, int n)
{
    int i = n - 2;
    while (i >= 0 && a[i] >= a[i + 1]) i--;
    if (i < 0) return false;
    int j = n - 1;
    while (a[j] <= a[i]) j--;
    int t = a[i]; a[i] = a[j]; a[j] = t;
    for (int l = i + 1, r = n - 1; l < r; l++, r--) { t = a[l]; a[l] = a[r]; a[r] = t; }
    return true;
}

static void chapter_9(void)
{
    section("9. algorithms: lower bound, inversions, comparator overflow");
    int perm[8] = { 0, 1, 2, 3, 4, 5, 6, 7 }, work[8], tmp[8];
    long worst = 0, total = 0, count = 0;
    bool sorted_ok = true;
    do {
        memcpy(work, perm, sizeof work);
        g_cmp = 0;
        msort_counted(work, tmp, 0, 8);
        worst = g_cmp > worst ? g_cmp : worst;
        total += g_cmp;
        count++;
        int course[8];
        memcpy(course, perm, sizeof course);
        merge_sort(course, 8);
        sorted_ok &= memcmp(course, work, sizeof work) == 0;
    } while (next_permutation(perm, 8));
    printf("  merge sort over all %ld permutations of 8: worst %ld, mean %.3f comparisons\n",
           count, worst, (double)total / (double)count);
    printf("  information bound ceil(log2 8!) = %d\n", (int)ceil(log2(40320.0)));
    CHECK(count == 40320 && worst == 17 && sorted_ok,
          "worst case 17 = n lg n - n + 1; lower bound 16; course merge_sort agrees");

    /* insertion sort shifts == inversions */
    int a[100], b[100];
    for (int i = 0; i < 100; i++) a[i] = (int)(rng_next() % 1000);
    long inv = 0;
    for (int i = 0; i < 100; i++) for (int j = i + 1; j < 100; j++) inv += a[i] > a[j];
    memcpy(b, a, sizeof b);
    long shifts = 0;
    for (int i = 1; i < 100; i++) {
        int key = b[i], j = i;
        while (j > 0 && b[j - 1] > key) { b[j] = b[j - 1]; j--; shifts++; }
        b[j] = key;
    }
    insertion_sort(a, 100);
    printf("  random 100 ints: %ld inversions, %ld insertion-sort shifts\n", inv, shifts);
    CHECK(inv == shifts && memcmp(a, b, sizeof a) == 0, "each shift removes exactly one inversion");

    /* why compare_ints_asc avoids x - y */
    long long diff = (long long)INT_MIN - 1;      /* computed without overflow */
    int as_int = (int)diff;                        /* implementation-defined: wraps */
    int x = INT_MIN, y = 1;
    printf("  INT_MIN - 1 = %lld; truncated to int = %d (positive!)\n", diff, as_int);
    CHECK(as_int > 0 && compare_ints_asc(&x, &y) < 0, "x - y would rank INT_MIN above 1; course comparator is right");
}

/* ===========================================================================
 * 10. File I/O — what a struct dump really contains
 * ===========================================================================
 */

static void put_u32_le(unsigned char *p, uint32_t v)
{
    for (int i = 0; i < 4; i++) p[i] = (unsigned char)(v >> (8 * i));
}
static uint32_t get_u32_le(const unsigned char *p)
{
    uint32_t v = 0;
    for (int i = 0; i < 4; i++) v |= (uint32_t)p[i] << (8 * i);
    return v;
}
static void put_u64_le(unsigned char *p, uint64_t v)
{
    for (int i = 0; i < 8; i++) p[i] = (unsigned char)(v >> (8 * i));
}
static uint64_t get_u64_le(const unsigned char *p)
{
    uint64_t v = 0;
    for (int i = 0; i < 8; i++) v |= (uint64_t)p[i] << (8 * i);
    return v;
}

enum { WIRE_STUDENT = 32 + 4 + 8 };

static void student_encode(const Student *s, unsigned char out[WIRE_STUDENT])
{
    memcpy(out, s->name, 32);
    put_u32_le(out + 32, (uint32_t)s->id);
    uint64_t bits;
    memcpy(&bits, &s->gpa, sizeof bits);
    put_u64_le(out + 36, bits);
}

static void student_decode(const unsigned char in[WIRE_STUDENT], Student *s)
{
    memset(s, 0, sizeof *s);
    memcpy(s->name, in, 32);
    s->id = (int)get_u32_le(in + 32);
    uint64_t bits = get_u64_le(in + 36);
    memcpy(&s->gpa, &bits, sizeof bits);
}

static void chapter_10(void)
{
    section("10. file I/O: raw struct bytes vs an explicit wire format");
    Student alice;
    memset(&alice, 0, sizeof alice);            /* make padding deterministic */
    strcpy(alice.name, "Alice");
    alice.id = 1001;
    alice.gpa = 3.85;

    FILE *f = tmpfile();
    if (f == NULL) { CHECK(false, "tmpfile"); return; }
    fwrite(&alice, sizeof alice, 1, f);
    long size = ftell(f);
    rewind(f);
    unsigned char raw[sizeof(Student)];
    size_t got = fread(raw, 1, sizeof raw, f);
    fclose(f);
    printf("  fwrite(Student) wrote %ld bytes; id at offset 32: %02x %02x %02x %02x; bytes 36..39 = padding\n",
           size, raw[32], raw[33], raw[34], raw[35]);
    uint16_t probe = 1;
    unsigned char first;
    memcpy(&first, &probe, 1);
    printf("  this machine is %s-endian\n", first ? "little" : "big");
    CHECK(got == sizeof(Student) && size == 48 && raw[32] == 0xe9 && raw[33] == 0x03,
          "1001 = 0x3e9 stored little-endian; raw dump includes padding");

    unsigned char wire[WIRE_STUDENT];
    Student back;
    student_encode(&alice, wire);
    student_decode(wire, &back);
    CHECK(memcmp(&back, &alice, sizeof alice) == 0,
          "explicit 44-byte little-endian encoding round-trips on any host");
}

/* ===========================================================================
 * 11. Bits — popcount three ways, x & -x, bit reversal and the FFT
 * ===========================================================================
 */

static unsigned popcount_swar(uint32_t x)
{
    x = x - ((x >> 1) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    x = (x + (x >> 4)) & 0x0f0f0f0fu;
    return (x * 0x01010101u) >> 24;
}

static unsigned bit_reverse(unsigned x, unsigned bits)
{
    unsigned r = 0;
    for (unsigned i = 0; i < bits; i++) r |= ((x >> i) & 1u) << (bits - 1 - i);
    return r;
}

static void fft(double complex *x, unsigned n)   /* n = 2^k, in place */
{
    unsigned bits = 0;
    while ((1u << bits) < n) bits++;
    for (unsigned i = 0; i < n; i++) {
        unsigned j = bit_reverse(i, bits);
        if (j > i) { double complex t = x[i]; x[i] = x[j]; x[j] = t; }
    }
    for (unsigned len = 2; len <= n; len <<= 1) {
        double complex w = cexp(-2 * PI * I / len);
        for (unsigned s = 0; s < n; s += len) {
            double complex wk = 1;
            for (unsigned k = 0; k < len / 2; k++) {
                double complex u = x[s + k], t = wk * x[s + k + len / 2];
                x[s + k] = u + t;
                x[s + k + len / 2] = u - t;
                wk *= w;
            }
        }
    }
}

static void chapter_11(void)
{
    section("11. bits: popcount, lowest set bit, bit-reversal FFT");
    bool pc = true;
    for (uint32_t v = 0; v < 65536; v++) {
        uint32_t w = v * 0x9E3779B1u;
        pc &= count_set_bits(w) == popcount_swar(w);
#if defined(__GNUC__)
        pc &= popcount_swar(w) == (unsigned)__builtin_popcount(w);
#endif
    }
    CHECK(pc, "Kernighan == SWAR == __builtin_popcount on 65536 words");

    unsigned v = 0x58u;            /* 0101 1000 */
    CHECK((v & (0u - v)) == 0x08u && (v & (v - 1)) == 0x50u,
          "x & -x isolates the lowest set bit; x & (x-1) clears it");
    bool gray = true;
    for (unsigned i = 0; i < 255; i++) gray &= count_set_bits((i ^ (i >> 1)) ^ ((i + 1) ^ ((i + 1) >> 1))) == 1;
    CHECK(gray, "Gray code: successive codes differ in exactly one bit");

    enum { NF = 16 };
    double complex x[NF], X[NF];
    for (int i = 0; i < NF; i++) x[i] = X[i] = sin(2 * PI * 3 * i / NF) + 0.5 * cos(2 * PI * 5 * i / NF);
    fft(X, NF);
    double max_err = 0, e_time = 0, e_freq = 0;
    for (int k = 0; k < NF; k++) {
        double complex acc = 0;
        for (int n = 0; n < NF; n++) acc += x[n] * cexp(-2 * PI * I * k * n / NF);
        max_err = fmax(max_err, cabs(acc - X[k]));
        e_freq += creal(X[k] * conj(X[k]));
        e_time += creal(x[k] * conj(x[k]));
    }
    printf("  bit_reverse(1, 4 bits) = %u; FFT vs naive DFT max error %.2e\n", bit_reverse(1, 4), max_err);
    printf("  |X[3]| = %.6f, |X[5]| = %.6f; Parseval: sum|x|^2 = %.6f, sum|X|^2/N = %.6f\n",
           cabs(X[3]), cabs(X[5]), e_time, e_freq / NF);
    CHECK(max_err < 1e-12 && fabs(e_time - e_freq / NF) < 1e-12,
          "radix-2 FFT matches the DFT; energy is conserved (Parseval)");
}

/* ===========================================================================
 * 12. Advanced — promotions in variadics, macros, and INTERFACES
 * ===========================================================================
 */

static double sum_doubles(int count, ...)
{
    va_list ap;
    double total = 0;
    va_start(ap, count);
    for (int i = 0; i < count; i++) total += va_arg(ap, double); /* never va_arg(ap, float) */
    va_end(ap);
    return total;
}

/* ---- Interface 1: a mechanical System (vtable = struct of fn pointers) -- */
typedef struct System System;
typedef struct {
    const char *name;
    double (*accel)(const System *self, double x);
    double (*energy)(const System *self, double x, double v);
} SystemVtbl;
struct System { const SystemVtbl *vt; };

typedef struct { System base; double omega2; } Harmonic;          /* "derives" from System */
typedef struct { System base; double g_over_l; } Pendulum;
typedef struct { System base; const System *inner; long calls; } CountingSystem; /* decorator */

static double harmonic_accel(const System *self, double x)
{
    const Harmonic *h = (const Harmonic *)self;   /* legal: base is the first member */
    return -h->omega2 * x;
}
static double harmonic_energy(const System *self, double x, double v)
{
    const Harmonic *h = (const Harmonic *)self;
    return 0.5 * v * v + 0.5 * h->omega2 * x * x;
}
static double pendulum_accel(const System *self, double x)
{
    return -((const Pendulum *)self)->g_over_l * sin(x);
}
static double pendulum_energy(const System *self, double x, double v)
{
    return 0.5 * v * v + ((const Pendulum *)self)->g_over_l * (1 - cos(x));
}
static double counting_accel(const System *self, double x)
{
    /* The counter object itself is not const (simulate() owns it), so
     * casting the qualifier away to update it is well-defined. */
    CountingSystem *c = (CountingSystem *)self;
    c->calls++;
    return c->inner->vt->accel(c->inner, x);
}
static double counting_energy(const System *self, double x, double v)
{
    const CountingSystem *c = (const CountingSystem *)self;
    return c->inner->vt->energy(c->inner, x, v);
}

static const SystemVtbl HARMONIC_VT = { "harmonic", harmonic_accel, harmonic_energy };
static const SystemVtbl PENDULUM_VT = { "pendulum", pendulum_accel, pendulum_energy };
static const SystemVtbl COUNTING_VT = { "counting", counting_accel, counting_energy };

/* ---- Interface 2: an Integrator ------------------------------------------ */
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
static void rk4_step(const Integrator *self, const System *sys, double *x, double *v, double h)
{
    (void)self;
    double k1x = *v,                k1v = ACC(sys, *x);
    double k2x = *v + h / 2 * k1v,  k2v = ACC(sys, *x + h / 2 * k1x);
    double k3x = *v + h / 2 * k2v,  k3v = ACC(sys, *x + h / 2 * k2x);
    double k4x = *v + h * k3v,      k4v = ACC(sys, *x + h * k3x);
    *x += h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x);
    *v += h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v);
}

static const IntegratorVtbl EULER_VT   = { "explicit Euler  ", false, euler_step };
static const IntegratorVtbl SYMEUL_VT  = { "symplectic Euler", true,  symplectic_euler_step };
static const IntegratorVtbl VERLET_VT  = { "velocity Verlet ", true,  verlet_step };
static const IntegratorVtbl RK4_VT     = { "RK4             ", false, rk4_step };

typedef struct { double final_rel; double max_rel; long force_calls; } SimResult;

/* The client: written ONCE against both interfaces. */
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

static void chapter_12(void)
{
    section("12. advanced: variadic promotion, macros, interfaces via vtables");
    float f1 = 1.25f, f2 = 2.5f;
    CHECK(sum_doubles(3, f1, f2, 4.0) == 7.75, "float arguments arrive as double (default promotions)");
    int i = 5, j = 3;
    int m = MAX(i++, j);
    printf("  MAX(i++, j) with i=5, j=3 -> %d, and i is now %d\n", m, i);
    CHECK(m == 6 && i == 7, "the macro evaluates i++ twice (defined: ?: is a sequence point)");
    printf("  _Generic: TYPE_NAME(MAX(1, 2.0)) = %s\n", TYPE_NAME(MAX(1, 2.0)));

    Harmonic sho = { { &HARMONIC_VT }, 1.0 };
    Pendulum pend = { { &PENDULUM_VT }, 1.0 };
    Integrator schemes[] = { { &EULER_VT }, { &SYMEUL_VT }, { &VERLET_VT }, { &RK4_VT } };
    const double h = 0.1;
    const long steps = 1000;            /* t = 100, about 16 periods */

    printf("  harmonic oscillator, omega=1, h=%.1f, %ld steps:\n", h, steps);
    printf("    %-16s %14s %14s %12s\n", "integrator", "final dE/E", "max |dE/E|", "force calls");
    SimResult res[4];
    for (int k = 0; k < 4; k++) {
        res[k] = simulate(&schemes[k], &sho.base, 1.0, 0.0, h, steps);
        printf("    %s %14.6e %14.6e %12ld\n", schemes[k].vt->name,
               res[k].final_rel, res[k].max_rel, res[k].force_calls);
    }
    double euler_exact = pow(1 + h * h, (double)steps) - 1;
    printf("    explicit Euler predicted (1+h^2)^n - 1 = %.6e\n", euler_exact);
    CHECK(fabs(res[0].final_rel / euler_exact - 1) < 1e-9,
          "Euler multiplies the energy by exactly (1 + h^2) per step");
    CHECK(res[1].max_rel < 0.06 && res[2].max_rel < 0.003,
          "symplectic schemes keep the energy error bounded (O(h), O(h^2))");
    CHECK(res[0].force_calls == steps && res[2].force_calls == 2 * steps && res[3].force_calls == 4 * steps,
          "decorator counts force evaluations: 1, 2, 4 per step");

    printf("  pendulum, amplitude 2.5 rad (nonlinear), h=0.05, 20000 steps:\n");
    for (int k = 1; k < 4; k++) {
        SimResult rp = simulate(&schemes[k], &pend.base, 2.5, 0.0, 0.05, 20000);
        printf("    %s final dE/E %+.3e, max |dE/E| %.3e\n", schemes[k].vt->name, rp.final_rel, rp.max_rel);
        if (k == 2) CHECK(rp.max_rel < 1e-3, "Verlet stays on a nearby energy surface");
        if (k == 3) CHECK(rp.final_rel < 0, "RK4 drifts monotonically (dissipative, not symplectic)");
    }
}

/* ===========================================================================
 */

int main(void)
{
    setvbuf(stdout, NULL, _IOLBF, 0);   /* line-buffered: CI logs show progress */
    printf("theory examples: C programming course\n");
    chapter_1();
    chapter_2();
    chapter_3();
    chapter_4();
    chapter_5();
    chapter_6();
    chapter_7();
    chapter_8();
    chapter_9();
    chapter_10();
    chapter_11();
    chapter_12();
    printf("\n%d checks, %d failed\n", g_checks, g_failures);
    if (g_failures == 0) printf("ALL THEORY CHECKS PASSED\n");
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
