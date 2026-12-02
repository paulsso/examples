/* ============================================================================
 * ch12.c - worked examples for Chapter 12 of the book:
 *          Advanced Topics: Variadics, Macros, Generic Code and Interfaces.
 *
 * Every number the chapter states is printed here and asserted with CHECK or
 * CHECK_CLOSE. The course's code is included directly (main renamed), so the
 * examples call the real sum_variadic, next_id, safe_divide, generic_swap,
 * for_each_int, bst_insert, ... functions.
 *
 * Platform of the quoted output: x86-64 Linux, GCC, glibc, LP64.
 * Nothing here executes undefined behaviour: the build runs ASan and UBSan.
 * ========================================================================== */

#define main course_main
#include "../../main.c"
#undef main

#include <stdint.h>
#include "book_check.h"

/* C11 _Generic: the type of an expression, as a string (as in theory_examples.c). */
#define TYPE_NAME(x) _Generic((x),                                     \
    char: "char", signed char: "signed char",                           \
    unsigned char: "unsigned char", short: "short",                     \
    unsigned short: "unsigned short", int: "int", unsigned: "unsigned", \
    long: "long", unsigned long: "unsigned long",                       \
    long long: "long long", unsigned long long: "unsigned long long",   \
    float: "float", double: "double", long double: "long double",      \
    default: "other")

/* ===========================================================================
 * 12.1 Variadic functions
 * ======================================================================== */

/* Sentinel-terminated: joins words until a (const char *)NULL argument. */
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

/* From theory_examples.c: floats arrive as double, so read double. */
static double sum_doubles(int count, ...)
{
    va_list ap;
    double total = 0;
    va_start(ap, count);
    for (int i = 0; i < count; i++) total += va_arg(ap, double);   /* never va_arg(ap, float) */
    va_end(ap);
    return total;
}

/* A printf-like function the compiler can check. */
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

/* ===========================================================================
 * 12.2 Macros
 * ======================================================================== */

#define SQ_BAD(x) x * x
#define SQ(x) ((x) * (x))
#define DOUBLE_BAD(x) (x) + (x)
#define DOUBLE(x) ((x) + (x))

static long g_height_calls;

static int height_macro(const TreeNode *t)
{
    g_height_calls++;
    if (t == NULL) return 0;
    return 1 + MAX(height_macro(t->left), height_macro(t->right));   /* the bug */
}

static int height_vars(const TreeNode *t)
{
    g_height_calls++;
    if (t == NULL) return 0;
    int l = height_vars(t->left);
    int r = height_vars(t->right);
    return 1 + MAX(l, r);
}

static inline int max_int(int a, int b) { return a > b ? a : b; }
static inline double max_double(double a, double b) { return a > b ? a : b; }
static inline long max_long(long a, long b) { return a > b ? a : b; }

#define GMAX(a, b) _Generic((a) + (b),        \
    int: max_int, long: max_long, double: max_double)((a), (b))

/* GCC statement expression; __extension__ silences -pedantic for it. */
#define SMAX(a, b) __extension__ ({            \
    __typeof__(a) a_ = (a);                    \
    __typeof__(b) b_ = (b);                    \
    a_ > b_ ? a_ : b_; })

/* ===========================================================================
 * 12.3 State and errors
 * ======================================================================== */

static const char *fmt_celsius(double c)
{
    static char buf[32];          /* one buffer, shared by every call */
    snprintf(buf, sizeof buf, "%.1f C", c);
    return buf;
}

typedef enum { PIPE_OK, PIPE_NOMEM, PIPE_IO, PIPE_PARSE } PipeStatus;
static const char *const PIPE_STATUS_NAME[] = { "ok", "out of memory", "I/O error", "parse error" };

static int g_live;   /* resources acquired and not yet released */

/* Acquire three resources; fail_at = 1, 2, 3, 4 simulates a failure at
 * that step. One exit path releases whatever was acquired. */
static PipeStatus run_pipeline(int fail_at, long *out)
{
    PipeStatus st = PIPE_OK;
    int *nums = NULL;
    FILE *f = NULL;
    char *line = NULL;

    nums = (fail_at == 1) ? NULL : malloc(5 * sizeof *nums);
    if (nums == NULL) { st = PIPE_NOMEM; goto done; }
    g_live++;
    for (int i = 0; i < 5; i++) nums[i] = (i + 1) * 11;

    f = (fail_at == 2) ? NULL : tmpfile();
    if (f == NULL) { st = PIPE_IO; goto done; }
    g_live++;
    for (int i = 0; i < 5; i++) fprintf(f, "%d\n", nums[i]);
    rewind(f);

    line = (fail_at == 3) ? NULL : malloc(32);
    if (line == NULL) { st = PIPE_NOMEM; goto done; }
    g_live++;

    long sum = 0;
    while (fgets(line, 32, f) != NULL) {
        char *end;
        long v = strtol(line, &end, 10);
        if (end == line || fail_at == 4) { st = PIPE_PARSE; goto done; }
        sum += v;
    }
    *out = sum;

done:
    if (line) { free(line); g_live--; }
    if (f)    { fclose(f);  g_live--; }
    if (nums) { free(nums); g_live--; }
    return st;
}

/* ===========================================================================
 * 12.4 Generic code
 * ======================================================================== */

static void isort_generic(void *base, size_t n, size_t size,
                          int (*cmp)(const void *, const void *))
{
    unsigned char *b = base;
    for (size_t i = 1; i < n; i++)
        for (size_t j = i; j > 0 && cmp(b + (j - 1) * size, b + j * size) > 0; j--)
            generic_swap(b + (j - 1) * size, b + j * size, size);
}

static int compare_students_gpa_desc(const void *a, const void *b)
{
    double x = ((const Student *)a)->gpa, y = ((const Student *)b)->gpa;
    return (x < y) - (x > y);
}

static long g_cmp_calls;
static int counting_compare_ints(const void *a, const void *b)
{
    g_cmp_calls++;
    return compare_ints_asc(a, b);
}

typedef struct { int threshold; size_t count; long sum; } AboveCtx;

static void tally_above(int *element, void *context)
{
    AboveCtx *c = context;
    if (*element > c->threshold) {
        c->count++;
        c->sum += *element;
    }
}

/* A generic reduce: one callback, any element type. */
static void reduce_generic(const void *base, size_t n, size_t size,
                           void (*fn)(const void *elem, void *acc), void *acc)
{
    const unsigned char *b = base;
    for (size_t i = 0; i < n; i++) fn(b + i * size, acc);
}
static void add_gpa(const void *elem, void *acc) { *(double *)acc += ((const Student *)elem)->gpa; }
static void max_id(const void *elem, void *acc)
{
    int id = ((const Student *)elem)->id;
    if (id > *(int *)acc) *(int *)acc = id;
}

/* ===========================================================================
 * 12.5 Interfaces: System and Integrator (as in theory_examples.c)
 * ======================================================================== */

typedef struct System System;
typedef struct {
    const char *name;
    double (*accel)(const System *self, double x);
    double (*energy)(const System *self, double x, double v);
} SystemVtbl;
struct System { const SystemVtbl *vt; };

typedef struct { System base; double omega2; } Harmonic;
typedef struct { System base; double g_over_l; } Pendulum;
typedef struct { System base; const System *inner; long calls; } CountingSystem;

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
    CountingSystem *c = (CountingSystem *)self;   /* the object itself is not const */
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

/* container_of: the System is NOT the first member here. */
#define const_container_of(ptr, type, member) \
    ((const type *)(const void *)((const char *)(ptr) - offsetof(type, member)))

typedef struct { double g_over_l; System base; } Pendulum2;
static double pendulum2_accel(const System *self, double x)
{
    const Pendulum2 *p = const_container_of(self, Pendulum2, base);
    return -p->g_over_l * sin(x);
}
static double pendulum2_energy(const System *self, double x, double v)
{
    const Pendulum2 *p = const_container_of(self, Pendulum2, base);
    return 0.5 * v * v + p->g_over_l * (1 - cos(x));
}
static const SystemVtbl PENDULUM2_VT = { "pendulum2", pendulum2_accel, pendulum2_energy };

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

/* An integrator WITH state: Verlet that reuses the end-of-step force. */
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
static const IntegratorVtbl CACHED_VERLET_VT = { "cached Verlet   ", true, cached_verlet_step };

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

/* The one-step map of a linear system is a matrix: its columns are the
 * images of (1,0) and (0,1). Return its determinant. */
static double step_determinant(const Integrator *in, const System *sys, double h)
{
    double x1 = 1, v1 = 0, x2 = 0, v2 = 1;
    in->vt->step(in, sys, &x1, &v1, h);
    in->vt->step(in, sys, &x2, &v2, h);
    return x1 * v2 - x2 * v1;
}

/* Yoshida 4th order: three Verlet substeps (Exercise 12.x). */
static void yoshida_step(const Integrator *self, const System *sys, double *x, double *v, double h)
{
    const double w1 = 1.0 / (2.0 - cbrt(2.0)), w0 = 1.0 - 2.0 * w1;
    verlet_step(self, sys, x, v, w1 * h);
    verlet_step(self, sys, x, v, w0 * h);
    verlet_step(self, sys, x, v, w1 * h);
}
static const IntegratorVtbl YOSHIDA_VT = { "Yoshida 4       ", true, yoshida_step };

/* ===========================================================================
 * main: one block per worked example
 * ======================================================================== */

int main(void)
{
    /* ---------------- 12.1 ---------------- */
    example("12.1", "sum_variadic walks its argument list");
    long s3 = sum_variadic(3, 1, 2, 3);
    long s5 = sum_variadic(5, 10, 20, 30, 40, 50);
    long s0 = sum_variadic(0);
    printf("sum_variadic(3, 1, 2, 3)            = %ld\n", s3);
    printf("sum_variadic(5, 10, 20, 30, 40, 50) = %ld\n", s5);
    printf("sum_variadic(0)                     = %ld\n", s0);
    CHECK(s3 == 1 + 2 + 3, "sum of 1..3");
    CHECK(s5 == 150, "sum of 10..50 step 10");
    CHECK(s0 == 0, "empty sum");

    example("12.2", "a sentinel ends the list");
    {
        char buf[64];
        size_t n = join_words(buf, sizeof buf, ", ", "red", "green", "blue", (const char *)NULL);
        printf("join_words -> \"%s\" (%zu words)\n", buf, n);
        CHECK(n == 3 && strcmp(buf, "red, green, blue") == 0, "join_words");
        size_t n1 = join_words(buf, sizeof buf, "+", "solo", (const char *)NULL);
        printf("join_words -> \"%s\" (%zu word)\n", buf, n1);
        CHECK(n1 == 1 && strcmp(buf, "solo") == 0, "single word");
    }

    example("12.3", "default argument promotions");
    {
        float f1 = 1.25f, f2 = 2.5f;
        char c = 'A';
        short sh = 1;
        double sd = sum_doubles(3, f1, f2, 4.0);
        long si = sum_variadic(2, c, sh);
        printf("sum_doubles(3, 1.25f, 2.5f, 4.0) = %.2f\n", sd);
        printf("sum_variadic(2, (char)'A', (short)1) = %ld\n", si);
        printf("TYPE_NAME(c) = %s, TYPE_NAME(+c) = %s, TYPE_NAME(+sh) = %s\n",
               TYPE_NAME(c), TYPE_NAME(+c), TYPE_NAME(+sh));
        printf("TYPE_NAME(f1) = %s, TYPE_NAME(f1 * 2) = %s, TYPE_NAME(f1 * 2.0) = %s\n",
               TYPE_NAME(f1), TYPE_NAME(f1 * 2), TYPE_NAME(f1 * 2.0));
        CHECK(sd == 7.75, "float arguments arrive as double");
        CHECK(si == 66, "'A' + 1 = 66");
        CHECK(strcmp(TYPE_NAME(+c), "int") == 0 && strcmp(TYPE_NAME(+sh), "int") == 0, "integer promotions");
        CHECK(strcmp(TYPE_NAME(f1 * 2), "float") == 0, "float stays float in ordinary arithmetic");
    }

    example("12.4", "printf's conversions see promoted types");
    {
        char out[64];
        float f = 1.0f;
        char c = 'A';
        short s = -2;
        snprintf(out, sizeof out, "%f|%c|%hd|%5.2f|%d", f, c, s, 2.5f, c);
        printf("\"%%f|%%c|%%hd|%%5.2f|%%d\" -> \"%s\"\n", out);
        printf("sizeof(float) = %zu, sizeof(double) = %zu\n", sizeof(float), sizeof(double));
        CHECK(strcmp(out, "1.000000|A|-2| 2.50|65") == 0, "printf output");
        CHECK(sizeof(float) == 4 && sizeof(double) == 8, "IEEE single and double");
    }

    example("12.5", "a printf-like function the compiler checks");
    {
        int n = log_msg("ch12", "integrated %d steps, energy error %.2e", 1000, 2.5e-3);
        printf("log_msg wrote %d characters\n", n);
        int want = (int)strlen("[ch12] integrated 1000 steps, energy error 2.50e-03\n");
        CHECK(n == want, "log_msg returns the character count (%d)", want);
        CHECK(n == 52, "52 characters");
    }

    /* ---------------- 12.2 ---------------- */
    example("12.6", "parentheses in macro bodies");
    {
        int arr[] = { 1, 2, 3, 4, 5, 6, 7 };
        int a = SQ_BAD(1 + 2), b = SQ(1 + 2);
        int c = 3 * DOUBLE_BAD(2), d = 3 * DOUBLE(2);
        printf("SQ_BAD(1 + 2) = %d   SQ(1 + 2) = %d\n", a, b);
        printf("3 * DOUBLE_BAD(2) = %d   3 * DOUBLE(2) = %d\n", c, d);
        printf("ARRAY_LEN(arr) = %zu\n", ARRAY_LEN(arr));
        CHECK(a == 1 + 2 * 1 + 2 && a == 5, "1 + 2 * 1 + 2 = 5");
        CHECK(b == 9, "(1+2)*(1+2) = 9");
        CHECK(c == 3 * 2 + 2 && c == 8 && d == 12, "3*(2)+(2) = 8, 3*((2)+(2)) = 12");
        CHECK(ARRAY_LEN(arr) == 7, "seven elements");
    }

    example("12.7", "MAX evaluates an argument twice");
    {
        int i = 5, j = 3;
        int m = MAX(i++, j);
        printf("MAX(i++, j) with i=5, j=3 -> %d, and i is now %d\n", m, i);
        CHECK(m == 6 && i == 7, "i++ evaluated twice");
        int p = 2, q = 3;
        int m2 = MAX(p++, q);
        printf("MAX(p++, q) with p=2, q=3 -> %d, and p is now %d\n", m2, p);
        CHECK(m2 == 3 && p == 3, "when the other argument wins, p++ runs once");
    }

    example("12.8", "the doubled recursive call in a tree height");
    {
        TreeNode *chain = NULL;
        printf("%6s %12s %12s %10s\n", "nodes", "MAX(h(l),h(r))", "variables", "3*2^n - 2");
        for (int n = 1; n <= 20; n++) {
            chain = bst_insert(chain, n);   /* ascending: a degenerate chain */
            if (n != 5 && n != 10 && n != 20) continue;
            g_height_calls = 0;
            int hm = height_macro(chain);
            long cm = g_height_calls;
            g_height_calls = 0;
            int hv = height_vars(chain);
            long cv = g_height_calls;
            long predicted = 3L * (1L << n) - 2;
            printf("%6d %14ld %12ld %10ld\n", n, cm, cv, predicted);
            CHECK(hm == n && hv == n && bst_height(chain) == n, "height %d", n);
            CHECK(cm == predicted, "macro calls 3*2^n - 2");
            CHECK(cv == 2L * n + 1, "variable calls 2n + 1");
        }
        bst_free(chain);
    }

    example("12.9", "a static inline function evaluates once");
    {
        int i = 5, j = 3;
        int m = max_int(i++, j);
        printf("max_int(i++, j) with i=5, j=3 -> %d, and i is now %d\n", m, i);
        CHECK(m == 5 && i == 6, "one evaluation");
    }

    example("12.10", "_Generic and the type of MAX");
    {
        double md = MAX(3, 2.0);
        printf("TYPE_NAME(MAX(1, 2.0)) = %s, MAX(3, 2.0) = %.1f\n", TYPE_NAME(MAX(1, 2.0)), md);
        printf("TYPE_NAME(GMAX(2, 7)) = %s, GMAX(2, 7) = %d\n", TYPE_NAME(GMAX(2, 7)), GMAX(2, 7));
        printf("TYPE_NAME(GMAX(2.5, 1)) = %s, GMAX(2.5, 1) = %.1f\n", TYPE_NAME(GMAX(2.5, 1)), GMAX(2.5, 1));
        printf("TYPE_NAME(GMAX(4L, 9)) = %s, GMAX(4L, 9) = %ld\n", TYPE_NAME(GMAX(4L, 9)), GMAX(4L, 9));
        CHECK(strcmp(TYPE_NAME(MAX(1, 2.0)), "double") == 0 && md == 3.0, "?: converts to double");
        CHECK(strcmp(TYPE_NAME(GMAX(2, 7)), "int") == 0 && GMAX(2, 7) == 7, "int version");
        CHECK(strcmp(TYPE_NAME(GMAX(2.5, 1)), "double") == 0 && GMAX(2.5, 1) == 2.5, "double version");
        CHECK(strcmp(TYPE_NAME(GMAX(4L, 9)), "long") == 0 && GMAX(4L, 9) == 9, "long version");
    }

    example("12.11", "a GCC statement-expression MAX");
    {
        int i = 5, j = 3;
        int m = SMAX(i++, j);
        printf("SMAX(i++, j) with i=5, j=3 -> %d, and i is now %d\n", m, i);
        printf("TYPE_NAME(SMAX(1, 2.0)) = %s\n", TYPE_NAME(SMAX(1, 2.0)));
        CHECK(m == 5 && i == 6, "one evaluation");
        CHECK(strcmp(TYPE_NAME(SMAX(1, 2.0)), "double") == 0, "still converts");
    }

    /* ---------------- 12.3 ---------------- */
    example("12.12", "a static local keeps its value");
    int id1 = next_id();
    int id2 = next_id();
    int id3 = next_id();
    printf("next_id() three times: %d, %d, %d\n", id1, id2, id3);
    CHECK(id1 == 1 && id2 == 2 && id3 == 3, "1, 2, 3");

    example("12.13", "one static buffer, two callers");
    {
        const char *morning = fmt_celsius(12.5);
        const char *noon = fmt_celsius(21.0);
        printf("morning = \"%s\", noon = \"%s\", same buffer: %s\n",
               morning, noon, morning == noon ? "yes" : "no");
        CHECK(morning == noon && strcmp(morning, "21.0 C") == 0, "the second call overwrote the first");
    }

    example("12.14", "status code plus out-parameter");
    {
        int r = 0;
        struct { int n, d; } cases[] = { { 10, 3 }, { -7, 2 }, { 10, 0 }, { INT_MIN, -1 }, { INT_MIN, 1 } };
        int want_ok[] = { 1, 1, 0, 0, 1 };
        int want_r[] = { 3, -3, 0, 0, INT_MIN };
        for (size_t k = 0; k < ARRAY_LEN(cases); k++) {
            r = 0;
            bool ok = safe_divide(cases[k].n, cases[k].d, &r);
            if (ok) printf("safe_divide(%d, %d) -> ok, %d\n", cases[k].n, cases[k].d, r);
            else    printf("safe_divide(%d, %d) -> refused\n", cases[k].n, cases[k].d);
            CHECK(ok == want_ok[k] && (!ok || r == want_r[k]), "case %zu", k);
        }
        CHECK(-7 % 2 == -1 && (-7 / 2) * 2 + (-7 % 2) == -7, "truncation toward zero, (a/b)*b + a%%b == a");
    }

    example("12.15", "errno says why");
    {
        errno = 0;
        FILE *f = fopen("/no/such/path/at-all.txt", "r");
        int e1 = errno;
        printf("fopen: %s, errno = %d (%s)\n", f ? "opened" : "NULL", e1, strerror(e1));
        if (f) fclose(f);
        CHECK(f == NULL && e1 == ENOENT, "ENOENT");
        errno = 0;
        char *end;
        long big = strtol("99999999999999999999", &end, 10);
        int e2 = errno;
        printf("strtol(\"99999999999999999999\") = %ld, errno = %d (%s)\n", big, e2, strerror(e2));
        CHECK(big == LONG_MAX && e2 == ERANGE && *end == '\0', "ERANGE, clamped to LONG_MAX");
        errno = 0;
        long ok = strtol("12345", &end, 10);
        printf("strtol(\"12345\") = %ld, errno = %d\n", ok, errno);
        CHECK(ok == 12345 && errno == 0, "no error");
        CHECK(ENOENT == 2 && ERANGE == 34, "Linux values");
    }

    example("12.16", "one exit path releases everything");
    {
        for (int fail_at = 0; fail_at <= 4; fail_at++) {
            long sum = -1;
            g_live = 0;
            PipeStatus st = run_pipeline(fail_at, &sum);
            printf("fail_at=%d: %-13s sum=%-3ld live resources after return: %d\n",
                   fail_at, PIPE_STATUS_NAME[st], sum, g_live);
            CHECK(g_live == 0, "nothing leaked");
            if (fail_at == 0) CHECK(st == PIPE_OK && sum == 11 + 22 + 33 + 44 + 55, "sum 165");
            else CHECK(st != PIPE_OK && sum == -1, "error leaves out untouched");
        }
    }

    /* ---------------- 12.4 ---------------- */
    example("12.17", "generic_swap on three types");
    {
        int a = 1, b = 2;
        double da = 1.5, db = 2.5;
        Student s1 = { "Ada", 1, 3.9 }, s2 = { "Brian", 2, 3.1 };
        generic_swap(&a, &b, sizeof a);
        generic_swap(&da, &db, sizeof da);
        generic_swap(&s1, &s2, sizeof s1);
        printf("ints    : a=%d b=%d\n", a, b);
        printf("doubles : da=%.1f db=%.1f\n", da, db);
        printf("Students: s1=%s s2=%s (sizeof(Student) = %zu)\n", s1.name, s2.name, sizeof(Student));
        CHECK(a == 2 && b == 1 && da == 2.5 && db == 1.5, "swapped");
        CHECK(strcmp(s1.name, "Brian") == 0 && s1.id == 2 && strcmp(s2.name, "Ada") == 0, "structs swapped");
        CHECK(sizeof(Student) == 32 + 4 + 4 + 8, "32 + 4 + 4 padding + 8 = 48");
        CHECK(offsetof(Student, gpa) == 40, "gpa at offset 40");
    }

    example("12.18", "a generic insertion sort");
    {
        int v[] = { 42, -7, 19, 0, 3, 19, -100, 8 };
        int w[ARRAY_LEN(v)];
        memcpy(w, v, sizeof v);
        g_cmp_calls = 0;
        isort_generic(v, ARRAY_LEN(v), sizeof v[0], counting_compare_ints);
        qsort(w, ARRAY_LEN(w), sizeof w[0], compare_ints_asc);
        printf("isort_generic: ");
        print_int_array(v, ARRAY_LEN(v));
        printf("  (%ld comparisons)\n", g_cmp_calls);
        CHECK(memcmp(v, w, sizeof v) == 0, "matches qsort");
        Student cls[] = { { "Ada", 1, 3.9 }, { "Brian", 2, 3.1 }, { "Chen", 3, 3.7 }, { "Dana", 4, 3.95 } };
        isort_generic(cls, ARRAY_LEN(cls), sizeof cls[0], compare_students_gpa_desc);
        printf("by GPA, best first:");
        for (size_t k = 0; k < ARRAY_LEN(cls); k++) printf(" %s(%.2f)", cls[k].name, cls[k].gpa);
        printf("\n");
        CHECK(cls[0].id == 4 && cls[1].id == 1 && cls[2].id == 3 && cls[3].id == 2, "Dana Ada Chen Brian");
        /* comparisons = inversions + (n - 1) minus the early stops; count inversions independently */
        long inv = 0;
        int orig[] = { 42, -7, 19, 0, 3, 19, -100, 8 };
        for (size_t p = 0; p < ARRAY_LEN(orig); p++)
            for (size_t q = p + 1; q < ARRAY_LEN(orig); q++) inv += orig[p] > orig[q];
        printf("inversions in the input: %ld\n", inv);
        CHECK(inv == 16, "16 inversions");
        CHECK(g_cmp_calls == 21, "21 comparisons");
        CHECK(g_cmp_calls == inv + (long)(ARRAY_LEN(orig) - 1) - 2, "inversions + (n - 1) - 2 front arrivals");
    }

    example("12.19", "the wrong size compiles and runs");
    {
        double a = 3.14159, b = 2.71828;
        uint64_t ba, bb;
        memcpy(&ba, &a, 8);
        memcpy(&bb, &b, 8);
        generic_swap(&a, &b, sizeof(int));    /* bug: should be sizeof a */
        uint64_t ea = (ba & 0xFFFFFFFF00000000u) | (bb & 0xFFFFFFFFu);
        uint64_t eb = (bb & 0xFFFFFFFF00000000u) | (ba & 0xFFFFFFFFu);
        double xa, xb;
        memcpy(&xa, &ea, 8);
        memcpy(&xb, &eb, 8);
        printf("after generic_swap(&a, &b, sizeof(int)): a = %.17g, b = %.17g\n", a, b);
        printf("bits: a was 0x%016llX, now 0x%016llX\n", (unsigned long long)ba, (unsigned long long)ea);
        CHECK(a == xa && b == xb, "only the low 4 bytes moved (little-endian)");
        CHECK(fabs(a - 3.14159) < 1e-6 && fabs(a - 3.14159) > 6e-7, "a is wrong in the 7th digit");
        char ga[32], gb[32];
        snprintf(ga, sizeof ga, "%g", a);
        snprintf(gb, sizeof gb, "%g", b);
        CHECK(strcmp(ga, "3.14159") == 0 && strcmp(gb, "2.71828") == 0, "%%g hides the damage");
        CHECK(fabs(a / 3.14159 - 1) < 3e-7 && fabs(b / 2.71828 - 1) < 3e-7
              && fabs(a / 3.14159 - 1) > 1e-7 && fabs(b / 2.71828 - 1) > 1e-7, "relative errors about 2e-7");
    }

    example("12.20", "for_each_int with a context pointer");
    {
        int data[] = { 1, 2, 3, 4 };
        int factor = 10;
        for_each_int(data, ARRAY_LEN(data), scale_element, &factor);
        long total = 0;
        for_each_int(data, ARRAY_LEN(data), accumulate_element, &total);
        printf("scale x10  : ");
        print_int_array(data, ARRAY_LEN(data));
        printf("\naccumulate : total = %ld\n", total);
        CHECK(data[0] == 10 && data[3] == 40 && total == 100, "x10 then sum");
        AboveCtx ctx = { 15, 0, 0 };
        for_each_int(data, ARRAY_LEN(data), tally_above, &ctx);
        printf("tally_above(threshold 15): count = %zu, sum = %ld\n", ctx.count, ctx.sum);
        CHECK(ctx.count == 3 && ctx.sum == 90, "20 + 30 + 40");
    }

    example("12.21", "a generic reduce over structs");
    {
        Student cls[] = { { "Ada", 1, 3.9 }, { "Brian", 2, 3.1 }, { "Chen", 7, 3.7 }, { "Dana", 4, 3.95 } };
        double gpa_sum = 0;
        int best_id = INT_MIN;
        reduce_generic(cls, ARRAY_LEN(cls), sizeof cls[0], add_gpa, &gpa_sum);
        reduce_generic(cls, ARRAY_LEN(cls), sizeof cls[0], max_id, &best_id);
        printf("mean GPA = %.4f, largest id = %d\n", gpa_sum / ARRAY_LEN(cls), best_id);
        CHECK_CLOSE(gpa_sum / 4, (3.9 + 3.1 + 3.7 + 3.95) / 4, 1e-15, "mean GPA");
        CHECK_CLOSE(gpa_sum / 4, 3.6625, 1e-12, "3.6625");
        CHECK(best_id == 7, "largest id");
    }

    /* ---------------- 12.5 ---------------- */
    Harmonic sho = { { &HARMONIC_VT }, 1.0 };
    Pendulum pend = { { &PENDULUM_VT }, 1.0 };

    example("12.22", "dispatch through the vtable");
    {
        const System *systems[] = { &sho.base, &pend.base };
        for (size_t k = 0; k < 2; k++) {
            const System *s = systems[k];
            printf("%-8s accel(0) = %+.6f  accel(1) = %+.6f  energy(1, 0) = %.6f  energy(0, 0) = %.1f\n",
                   s->vt->name, s->vt->accel(s, 0), s->vt->accel(s, 1),
                   s->vt->energy(s, 1, 0), s->vt->energy(s, 0, 0));
            CHECK(s->vt->accel(s, 0) == 0 && s->vt->energy(s, 0, 0) == 0, "equilibrium at the origin");
        }
        CHECK(sho.base.vt->accel(&sho.base, 1) == -1 && sho.base.vt->energy(&sho.base, 1, 0) == 0.5, "harmonic");
        CHECK_CLOSE(pend.base.vt->accel(&pend.base, 1), -sin(1.0), 1e-15, "pendulum accel -sin 1");
        CHECK_CLOSE(pend.base.vt->energy(&pend.base, 1, 0), 1 - cos(1.0), 1e-15, "pendulum energy 1 - cos 1");
        CHECK_CLOSE(-sin(1.0), -0.841471, 1e-6, "-sin 1");
        CHECK_CLOSE(1 - cos(1.0), 0.459698, 1e-6, "1 - cos 1");
    }

    example("12.23", "first member, and container_of");
    {
        Pendulum2 p2 = { 1.0, { &PENDULUM2_VT } };
        const System *s = &p2.base;
        printf("(void *)&sho == (void *)&sho.base: %s\n", (void *)&sho == (void *)&sho.base ? "yes" : "no");
        printf("offsetof(Pendulum2, base) = %zu, container_of recovers &p2: %s\n",
               offsetof(Pendulum2, base), const_container_of(s, Pendulum2, base) == &p2 ? "yes" : "no");
        printf("pendulum2 accel(1) = %+.6f, same as pendulum: %s\n", s->vt->accel(s, 1),
               s->vt->accel(s, 1) == pend.base.vt->accel(&pend.base, 1) ? "yes" : "no");
        CHECK((void *)&sho == (void *)&sho.base, "6.7.2.1p15");
        CHECK(offsetof(Pendulum2, base) == sizeof(double), "base after one double");
        CHECK(const_container_of(s, Pendulum2, base) == &p2, "container_of");
        SimResult r1 = simulate(&(Integrator){ &VERLET_VT }, &pend.base, 2.5, 0.0, 0.05, 2000);
        SimResult r2 = simulate(&(Integrator){ &VERLET_VT }, s, 2.5, 0.0, 0.05, 2000);
        CHECK(r1.final_rel == r2.final_rel && r1.max_rel == r2.max_rel, "identical runs");
    }

    example("12.24", "what an object and a vtable cost");
    {
        size_t fat = sizeof(const char *) + 2 * sizeof(double (*)(void)) + sizeof(double);
        printf("sizeof(System) = %zu, sizeof(Harmonic) = %zu, sizeof(SystemVtbl) = %zu\n",
               sizeof(System), sizeof(Harmonic), sizeof(SystemVtbl));
        printf("1000 Harmonic objects: %zu bytes + one %zu-byte vtable = %zu bytes\n",
               1000 * sizeof(Harmonic), sizeof(SystemVtbl), 1000 * sizeof(Harmonic) + sizeof(SystemVtbl));
        printf("pointers copied into each object instead: %zu bytes each, %zu in all\n", fat, 1000 * fat);
        CHECK(sizeof(System) == sizeof(void *) && sizeof(Harmonic) == 16 && sizeof(SystemVtbl) == 24, "LP64 sizes");
        CHECK(fat == 32, "32 bytes");
    }

    const double h = 0.1;
    const long steps = 1000;
    Integrator schemes[] = { { &EULER_VT }, { &SYMEUL_VT }, { &VERLET_VT }, { &RK4_VT } };
    SimResult res[4];

    example("12.25", "one client, four integrators");
    {
        printf("harmonic oscillator, omega=1, h=%.1f, %ld steps:\n", h, steps);
        printf("  %-16s %14s %14s %12s\n", "integrator", "final dE/E", "max |dE/E|", "force calls");
        for (int k = 0; k < 4; k++) {
            res[k] = simulate(&schemes[k], &sho.base, 1.0, 0.0, h, steps);
            printf("  %s %14.6e %14.6e %12ld\n", schemes[k].vt->name,
                   res[k].final_rel, res[k].max_rel, res[k].force_calls);
        }
        CHECK(res[0].force_calls == steps && res[1].force_calls == steps
              && res[2].force_calls == 2 * steps && res[3].force_calls == 4 * steps,
              "decorator counts 1, 1, 2, 4 per step");
    }

    example("12.26", "explicit Euler's exact energy growth");
    {
        double x = 1.0, v = 0.0;
        double e0 = 0.5 * (x * x + v * v);
        euler_step(&schemes[0], &sho.base, &x, &v, h);
        double ratio1 = 0.5 * (x * x + v * v) / e0;
        double predicted = pow(1 + h * h, (double)steps) - 1;
        printf("one step: energy ratio %.15f (1 + h^2 = %.2f)\n", ratio1, 1 + h * h);
        printf("predicted (1+h^2)^n - 1 = %.6e, measured %.6e, rel. diff %.1e\n",
               predicted, res[0].final_rel, fabs(res[0].final_rel / predicted - 1));
        CHECK_CLOSE(ratio1, 1.01, 1e-15, "one-step ratio");
        CHECK(fabs(res[0].final_rel / predicted - 1) < 1e-9, "10 significant digits");
        CHECK_CLOSE(predicted, 2.095816e4, 1e-6, "20958");
    }

    example("12.27", "determinants of the one-step maps");
    {
        double det[4];
        for (int k = 0; k < 4; k++) {
            det[k] = step_determinant(&schemes[k], &sho.base, h);
            printf("  %s det = %.13f\n", schemes[k].vt->name, det[k]);
        }
        double h2 = h * h, h6 = h2 * h2 * h2, h8 = h6 * h2;
        CHECK_CLOSE(det[0], 1 + h2, 1e-15, "Euler det 1 + h^2");
        CHECK_CLOSE(det[1], 1.0, 1e-15, "symplectic Euler det 1");
        CHECK_CLOSE(det[2], 1.0, 1e-15, "Verlet det 1");
        CHECK_CLOSE(det[3], 1 - h6 / 72 + h8 / 576, 1e-15, "RK4 det = |R(ih)|^2");
        printf("  symplectic Euler max |dE/E| %.6e vs (h/2)/(1-h/2) = %.6e\n",
               res[1].max_rel, (h / 2) / (1 - h / 2));
        printf("  velocity Verlet  max |dE/E| %.6e vs h^2/4         = %.6e\n", res[2].max_rel, h2 / 4);
        CHECK(res[1].max_rel <= (h / 2) / (1 - h / 2) + 1e-12 && res[1].max_rel > 0.99999 * (h / 2) / (1 - h / 2),
              "symplectic Euler bound");
        CHECK(res[2].max_rel <= h2 / 4 + 1e-12 && res[2].max_rel > 0.99999 * h2 / 4, "Verlet bound h^2/4");
        CHECK_CLOSE(res[1].max_rel, 5.263133e-2, 1e-7, "5.263133e-2");
        CHECK_CLOSE(res[2].max_rel, 2.499991e-3, 1e-9, "2.499991e-3");
    }

    example("12.28", "RK4's slow energy decay");
    {
        double h2 = h * h, h6 = h2 * h2 * h2, h8 = h6 * h2;
        double r2 = 1 - h6 / 72 + h8 / 576;
        double exact = pow(r2, (double)steps) - 1;
        double linear = -steps * h6 / 72;
        printf("|R(ih)|^2 = 1 - h^6/72 + h^8/576 = %.15f\n", r2);
        printf("predicted |R|^(2n) - 1 = %.6e, first-order n*h^6/72 = %.6e\n", exact, -linear);
        printf("measured final dE/E   = %.6e\n", res[3].final_rel);
        CHECK(fabs(res[3].final_rel / exact - 1) < 1e-6, "RK4 matches |R|^(2n) - 1");
        CHECK_CLOSE(-linear, 1.388889e-5, 1e-11, "n h^6 / 72");
        CHECK_CLOSE(res[3].final_rel, -1.387143e-5, 1e-11, "-1.387143e-5");
        CHECK(res[3].max_rel == -res[3].final_rel, "monotone: the largest error is the last one");
    }

    example("12.29", "the pendulum at amplitude 2.5 rad");
    SimResult pres[4];
    {
        printf("pendulum, amplitude 2.5 rad, h=0.05, 20000 steps:\n");
        for (int k = 1; k < 4; k++) {
            pres[k] = simulate(&schemes[k], &pend.base, 2.5, 0.0, 0.05, 20000);
            printf("  %s final dE/E %+.3e, max |dE/E| %.3e\n", schemes[k].vt->name,
                   pres[k].final_rel, pres[k].max_rel);
        }
        CHECK(pres[2].max_rel < 1e-3, "Verlet bounded");
        CHECK(pres[3].final_rel < 0 && pres[3].max_rel < pres[2].max_rel, "RK4 smaller but negative");
        CHECK_CLOSE(pres[1].max_rel, 1.988e-2, 1e-5, "1.988e-2");
        CHECK_CLOSE(pres[2].max_rel, 4.375e-4, 1e-6, "4.375e-4");
        CHECK_CLOSE(pres[3].final_rel, -1.956e-6, 1e-9, "-1.956e-6");
    }

    example("12.30", "bounded against monotone");
    {
        printf("%8s %18s %18s\n", "steps", "RK4 final dE/E", "Verlet max |dE/E|");
        double prev_rk = 0, first_rk = 0, first_vv = 0, last_rk = 0, last_vv = 0;
        for (long n = 20000; n <= 320000; n *= 2) {
            SimResult rk = simulate(&schemes[3], &pend.base, 2.5, 0.0, 0.05, n);
            SimResult vv = simulate(&schemes[2], &pend.base, 2.5, 0.0, 0.05, n);
            printf("%8ld %+18.3e %18.3e\n", n, rk.final_rel, vv.max_rel);
            CHECK(rk.final_rel < prev_rk, "RK4 keeps losing energy");
            CHECK(rk.max_rel < 1.02 * -rk.final_rel, "the drift dominates: final error within 2%% of the max");
            if (n == 20000) { first_rk = rk.final_rel; first_vv = vv.max_rel; }
            prev_rk = rk.final_rel;
            last_rk = rk.final_rel;
            last_vv = vv.max_rel;
        }
        printf("growth over 16x the steps: RK4 %.2fx, Verlet %.2fx\n", last_rk / first_rk, last_vv / first_vv);
        CHECK(last_rk / first_rk > 15.5 && last_rk / first_rk < 16.5, "RK4 linear in time");
        CHECK(last_vv / first_vv < 1.01, "Verlet does not grow");
        double crossover = 20000.0 * first_vv / -first_rk;
        printf("RK4 reaches Verlet's bound after about %.1e steps\n", crossover);
        CHECK(crossover > 4e6 && crossover < 5e6, "about 4.5 million steps");
    }

    example("12.31", "counting force evaluations, and caching one");
    {
        CachedVerlet cv = { { &CACHED_VERLET_VT }, 0, 0, false };
        SimResult plain = simulate(&schemes[2], &sho.base, 1.0, 0.0, h, steps);
        SimResult cached = simulate(&cv.base, &sho.base, 1.0, 0.0, h, steps);
        printf("velocity Verlet : %ld force calls, final dE/E %.6e\n", plain.force_calls, plain.final_rel);
        printf("cached Verlet   : %ld force calls, final dE/E %.6e\n", cached.force_calls, cached.final_rel);
        printf("per step: %.3f against %.3f\n", (double)cached.force_calls / steps, (double)plain.force_calls / steps);
        CHECK(plain.force_calls == 2000 && cached.force_calls == 1001, "2000 vs 1001");
        CHECK(plain.final_rel == cached.final_rel && plain.max_rel == cached.max_rel, "bit-identical trajectory");
    }

    /* ---------------- exercise answers (not quoted) ---------------- */
    printf("\n--- Exercise answers\n");
    printf("sizeof(va_list) = %zu\n", sizeof(va_list));
#if defined(__x86_64__) && defined(__linux__)
    CHECK(sizeof(va_list) == 24, "va_list is 24 bytes on x86-64 System V");
#endif
    {
        /* balanced tree of height k: macro calls (3^(k+1) - 1)/2, variables 2^(k+1) - 1 */
        TreeNode *bal = NULL;
        const int k = 10, n = (1 << k) - 1;
        for (int level = 0; level < k; level++) {        /* insert level by level */
            int stepw = 1 << (k - level);
            for (int v = stepw / 2; v <= n; v += stepw) bal = bst_insert(bal, v);
        }
        g_height_calls = 0;
        int hm = height_macro(bal);
        long cm = g_height_calls;
        g_height_calls = 0;
        height_vars(bal);
        long cvv = g_height_calls;
        printf("balanced, %d nodes, height %d: macro %ld calls, variables %ld calls\n", n, hm, cm, cvv);
        CHECK(hm == k && cm == (177147 - 1) / 2 && cm == 88573 && cvv == 2047, "(3^(k+1) - 1)/2 = 88573, 2^(k+1) - 1 = 2047");
        bst_free(bal);
    }
    {
        /* MAX(a, b) evaluation counts: MAX(x++, y++) with x=1, y=2 */
        int x = 1, y = 2;
        int m = MAX(x++, y++);
        printf("MAX(x++, y++) with x=1, y=2 -> %d, x=%d, y=%d\n", m, x, y);
        CHECK(m == 3 && x == 2 && y == 4, "y++ twice");
        /* SQ(i++) style: SQ_BAD(2 + 3) = 2 + 3*2 + 3 = 11 ; 100 / SQ(5) = 4 */
        CHECK(SQ_BAD(2 + 3) == 11, "11");
        int cube_bad = 100 / SQ_BAD(5);   /* 100 / 5 * 5 = 100 */
        CHECK(cube_bad == 100 && 100 / SQ(5) == 4, "100/5*5 = 100");
        printf("SQ_BAD(2 + 3) = %d, 100 / SQ_BAD(5) = %d, 100 / SQ(5) = %d\n", SQ_BAD(2 + 3), cube_bad, 100 / SQ(5));
    }
    {
        /* promotions: unsigned char 200 passed variadically arrives as int 200 */
        unsigned char uc = 200;
        long s = sum_variadic(2, uc, (signed char)-56);
        printf("sum_variadic(2, (unsigned char)200, (signed char)-56) = %ld\n", s);
        CHECK(s == 144, "200 - 56");
        printf("TYPE_NAME(+uc) = %s, TYPE_NAME(uc + 1u) = %s\n", TYPE_NAME(+uc), TYPE_NAME(uc + 1u));
        CHECK(strcmp(TYPE_NAME(+uc), "int") == 0, "unsigned char promotes to int");
    }
    {
        /* join_words with a buffer too small for the second word */
        char buf[10];
        size_t n = join_words(buf, sizeof buf, ", ", "red", "green", "blue", (const char *)NULL);
        printf("join_words into 10 bytes -> \"%s\" (%zu words)\n", buf, n);
        CHECK(n == 1 && strcmp(buf, "red") == 0, "the partial second word is removed");
    }
    {
        /* safe_divide: INT_MIN % -1 also overflows; 7 / -2 = -3, 7 % -2 = 1 */
        CHECK(7 / -2 == -3 && 7 % -2 == 1, "C truncates toward zero");
        printf("7 / -2 = %d, 7 %% -2 = %d, -7 / 2 = %d, -7 %% 2 = %d\n", 7 / -2, 7 % -2, -7 / 2, -7 % 2);
    }
    {
        /* Yoshida 4: bounded error scaling as h^4 */
        Integrator y4 = { &YOSHIDA_VT };
        SimResult a = simulate(&y4, &sho.base, 1.0, 0.0, 0.1, 10000);
        SimResult b = simulate(&y4, &sho.base, 1.0, 0.0, 0.05, 20000);
        printf("Yoshida 4: max |dE/E| %.3e at h=0.1, %.3e at h=0.05, ratio %.2f, force calls %ld\n",
               a.max_rel, b.max_rel, a.max_rel / b.max_rel, a.force_calls);
        CHECK(a.max_rel / b.max_rel > 14 && a.max_rel / b.max_rel < 18, "about 16x");
        CHECK(a.force_calls == 6 * 10000, "6 evaluations per step");
        double det = step_determinant(&y4, &sho.base, 0.1);
        CHECK_CLOSE(det, 1.0, 1e-14, "Yoshida det 1");
    }
    {
        /* Verlet from rest never raises the energy on the oscillator */
        double x = 1.0, v = 0.0, e0 = 0.5, emax = -1;
        for (int k = 0; k < 1000; k++) {
            verlet_step(&schemes[2], &sho.base, &x, &v, h);
            emax = fmax(emax, (0.5 * (x * x + v * v)) / e0 - 1);
        }
        printf("Verlet, 1000 steps: largest signed dE/E = %.3e\n", emax);
        CHECK(emax <= 1e-14, "never above the initial energy");
        CHECK_CLOSE((1 - h * h / 4) * x * x + v * v, 1 - h * h / 4, 1e-13, "Verlet invariant conserved");
        double xs = 1.0, vs = 0.0;
        for (int k = 0; k < 1000; k++) symplectic_euler_step(&schemes[1], &sho.base, &xs, &vs, h);
        CHECK_CLOSE(xs * xs + vs * vs - h * xs * vs, 1.0, 1e-13, "symplectic Euler invariant conserved");
        CHECK(res[1].final_rel > 1 / (1 + h / 2) - 1 && res[1].final_rel < 1 / (1 - h / 2) - 1, "final inside the band");
        /* Yoshida weights */
        double w1 = 1.0 / (2.0 - cbrt(2.0)), w0 = 1.0 - 2.0 * w1;
        CHECK_CLOSE(w0, -1.702414, 1e-6, "w0");
        /* pendulum facts */
        CHECK_CLOSE(1 - cos(2.5), 1.801144, 1e-6, "pendulum energy at 2.5 rad");
        CHECK_CLOSE(2.5 * 180 / 3.14159265358979323846, 143.24, 1e-3, "143 degrees");
        CHECK(pres[2].max_rel / -pres[3].final_rel > 200, "RK4 more than 200x smaller at 20000 steps");
        CHECK(pres[3].max_rel / -pres[3].final_rel < 1.01, "max about 1%% above final");
        /* symplectic Euler: final dE/E and the min of the band */
        printf("symplectic Euler band: [%.6e, %.6e]\n", (1 / (1 + h / 2)) - 1, (1 / (1 - h / 2)) - 1);
        CHECK_CLOSE(1 / (1 - h / 2) - 1, 0.0526316, 1e-6, "upper");
        CHECK_CLOSE(1 / (1 + h / 2) - 1, -0.0476190, 1e-6, "lower");
    }
    {
        /* Exercise 12.32: halve h in the pendulum run of Example 12.30 (t = 1000) */
        SimResult rk1 = simulate(&schemes[3], &pend.base, 2.5, 0.0, 0.05, 20000);
        SimResult rk2 = simulate(&schemes[3], &pend.base, 2.5, 0.0, 0.025, 40000);
        SimResult vv1 = simulate(&schemes[2], &pend.base, 2.5, 0.0, 0.05, 20000);
        SimResult vv2 = simulate(&schemes[2], &pend.base, 2.5, 0.0, 0.025, 40000);
        double rk_ratio = rk1.final_rel / rk2.final_rel;      /* loss per unit time, h -> h/2 */
        double vv_ratio = vv1.max_rel / vv2.max_rel;          /* Verlet's bound, h -> h/2 */
        double t1 = 1000.0 * vv1.max_rel / -rk1.final_rel;    /* crossover time at h = 0.05 */
        double t2 = 1000.0 * vv2.max_rel / -rk2.final_rel;    /* crossover time at h = 0.025 */
        double steps_ratio = (t2 / 0.025) / (t1 / 0.05);
        printf("halving h on the pendulum: RK4 loss ratio %.1f, Verlet bound ratio %.2f, "
               "crossover time x%.1f, steps x%.1f\n", rk_ratio, vv_ratio, t2 / t1, steps_ratio);
        CHECK(rk_ratio > 30.5 && rk_ratio < 33.0, "RK4 loss per unit time falls about 32x (31.7): O(h^5)");
        CHECK(vv_ratio > 3.95 && vv_ratio < 4.05, "Verlet bound falls 4.00x: O(h^2)");
        CHECK(t2 / t1 > 7.5 && t2 / t1 < 8.5, "crossover time about 8x (7.9)");
        CHECK(steps_ratio > 15.0 && steps_ratio < 17.0, "crossover step count about 16x");
    }
    {
        /* Euler halving h: (1+h^2)^(n) with t fixed: h=0.05, n=2000 */
        double e = pow(1 + 0.05 * 0.05, 2000.0) - 1;
        printf("Euler, h=0.05, 2000 steps: predicted dE/E = %.4e (exp(h t) - 1 = %.4e)\n", e, exp(0.05 * 100) - 1);
        Integrator eu = { &EULER_VT };
        SimResult r = simulate(&eu, &sho.base, 1.0, 0.0, 0.05, 2000);
        CHECK(fabs(r.final_rel / e - 1) < 1e-9, "Euler at h=0.05");
        CHECK_CLOSE(e, 146.49, 1e-4, "about 146.5");
        CHECK_CLOSE(exp(5.0) - 1, 147.41, 1e-4, "e^5 - 1");
    }
    {
        /* Ex: insertion sort of a reversed 8-array: 28 swaps, 28 comparisons */
        int r[8] = { 8, 7, 6, 5, 4, 3, 2, 1 };
        g_cmp_calls = 0;
        isort_generic(r, 8, sizeof r[0], counting_compare_ints);
        printf("reversed 8 elements: %ld comparisons\n", g_cmp_calls);
        CHECK(g_cmp_calls == 28 && r[0] == 1 && r[7] == 8, "n(n-1)/2 = 28");
        int sorted8[8] = { 1, 2, 3, 4, 5, 6, 7, 8 };
        g_cmp_calls = 0;
        isort_generic(sorted8, 8, sizeof sorted8[0], counting_compare_ints);
        CHECK(g_cmp_calls == 7, "sorted input: n - 1 = 7");
    }

    return book_finish(12);
}
