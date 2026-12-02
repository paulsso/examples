/* ============================================================================
 * ch01.c - worked examples of Chapter 1, "Floating Point and Finite
 * Differences". Every number the chapter quotes is printed here and checked
 * against an independent value: an exact integer identity, an analytic
 * formula, a second algorithm, or an error-free transformation.
 *
 * Build and check:  make book-check CH=1   (from computational-physics/)
 *
 * The course program is included so that its functions (machine_epsilon,
 * the seeded rng_uniform) are the ones the chapter discusses.
 * ========================================================================== */
#define main course_main
#include "../../main.c"
#undef main

#include <float.h>
#include "book_check.h"

static const double U = DBL_EPSILON / 2;   /* unit roundoff u = 2^-53 */

/* ---------------------------------------------------------------------------
 * Error-free transformations: the exact rounding error of one operation.
 * ------------------------------------------------------------------------- */
/* Knuth's TwoSum: s = fl(a + b) and a + b = s + e exactly. */
static double two_sum(double a, double b, double *e)
{
    double s = a + b;
    double bb = s - a;
    *e = (a - (s - bb)) + (b - bb);
    return s;
}

/* p = fl(a * b) and a * b = p + e exactly (the fused multiply-add is exact). */
static double two_prod(double a, double b, double *e)
{
    double p = a * b;
    *e = fma(a, b, -p);
    return p;
}

/* ---------------------------------------------------------------------------
 * Finite-difference rules share one interface: rule(f, x, h) ~ f'(x).
 * ------------------------------------------------------------------------- */
typedef double (*real_fn)(double);
typedef double (*diff_rule)(real_fn, double, double);

static double d_forward(real_fn f, double x, double h) { return (f(x + h) - f(x)) / h; }
static double d_central(real_fn f, double x, double h) { return (f(x + h) - f(x - h)) / (2 * h); }
static double d_richardson(real_fn f, double x, double h)
{
    return (4.0 * d_central(f, x, h / 2) - d_central(f, x, h)) / 3.0;
}
static double d_second(real_fn f, double x, double h)
{
    return (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h);
}

/* Mean |error| of a rule for d/dx sin over 64 points x in [0.5, 1.5), for
 * h = 10^(-j/8), j = 8..120. Returns the step with the smallest mean error. */
static void scan_h(diff_rule rule, double *h_best, double *e_best)
{
    *e_best = INFINITY;
    *h_best = 0;
    for (int j = 8; j <= 120; j++) {
        double h = pow(10.0, -j / 8.0), e = 0;
        for (int i = 0; i < 64; i++) {
            double x = 0.5 + i / 64.0;
            e += fabs(rule(sin, x, h) - cos(x));
        }
        e /= 64;
        if (e < *e_best) { *e_best = e; *h_best = h; }
    }
}

/* Minimize a one-dimensional error model E(h) over h = 10^s by golden-section
 * search in s; an independent check of the closed-form optimal step. */
typedef double (*model_fn)(double h, const double *par);
static double minimize_model(model_fn E, const double *par, double s_lo, double s_hi)
{
    const double g = 0.5 * (sqrt(5.0) - 1.0);
    double a = s_lo, b = s_hi;
    double c = b - g * (b - a), d = a + g * (b - a);
    for (int i = 0; i < 200; i++) {
        if (E(pow(10.0, c), par) < E(pow(10.0, d), par)) b = d; else a = c;
        c = b - g * (b - a);
        d = a + g * (b - a);
    }
    return pow(10.0, 0.5 * (a + b));
}
/* par = {C, p, r}: E(h) = C h^p + r/h */
static double power_model(double h, const double *par) { return par[0] * pow(h, par[1]) + par[2] / h; }

/* ---------------------------------------------------------------------------
 * Derivatives without subtraction: complex step and forward-mode AD.
 * Test function of Squire and Trapp (1998): f(x) = e^x / sqrt(sin^3 x + cos^3 x).
 * ------------------------------------------------------------------------- */
static double st_f(double x)
{
    double s = sin(x), c = cos(x);
    return exp(x) / sqrt(s * s * s + c * c * c);
}
static double st_df_exact(double x)
{
    double s = sin(x), c = cos(x);
    return st_f(x) * (1.0 - 1.5 * s * c * (s - c) / (s * s * s + c * c * c));
}
static double complex st_fc(double complex z)
{
    double complex s = csin(z), c = ccos(z);
    return cexp(z) / csqrt(s * s * s + c * c * c);
}
static double complex_step(double complex (*fc)(double complex), double x, double h)
{
    return cimag(fc(CMPLX(x, h))) / h;
}

/* Dual numbers a + b e with e^2 = 0: the derivative rides along. */
typedef struct { double v, d; } Dual;
static Dual dvar(double x) { Dual r = { x, 1.0 }; return r; }
static Dual dadd(Dual a, Dual b) { Dual r = { a.v + b.v, a.d + b.d }; return r; }
static Dual dmul(Dual a, Dual b) { Dual r = { a.v * b.v, a.d * b.v + a.v * b.d }; return r; }
static Dual ddiv(Dual a, Dual b) { Dual r = { a.v / b.v, (a.d * b.v - a.v * b.d) / (b.v * b.v) }; return r; }
static Dual dsin(Dual a) { Dual r = { sin(a.v), cos(a.v) * a.d }; return r; }
static Dual dcos(Dual a) { Dual r = { cos(a.v), -sin(a.v) * a.d }; return r; }
static Dual dexp(Dual a) { Dual r = { exp(a.v), exp(a.v) * a.d }; return r; }
static Dual dsqrt(Dual a) { Dual r = { sqrt(a.v), 0.5 * a.d / sqrt(a.v) }; return r; }
static Dual st_fd(Dual x)
{
    Dual s = dsin(x), c = dcos(x);
    return ddiv(dexp(x), dsqrt(dadd(dmul(dmul(s, s), s), dmul(dmul(c, c), c))));
}

/* ---------------------------------------------------------------------------
 * Summation algorithms over a term function t(i), i = 0..n-1.
 * ------------------------------------------------------------------------- */
typedef double (*term_fn)(long i);
static double term_tenth(long i) { (void)i; return 0.1; }
static double term_inv_sq(long i) { return 1.0 / ((double)(i + 1) * (double)(i + 1)); }

static double sum_naive(term_fn t, long n)
{
    double s = 0.0;
    for (long i = 0; i < n; i++) s += t(i);
    return s;
}
static double sum_kahan(term_fn t, long n)
{
    double s = 0.0, c = 0.0;
    for (long i = 0; i < n; i++) {
        double y = t(i) - c;
        double s_new = s + y;
        c = (s_new - s) - y;     /* what was lost when y was added to s */
        s = s_new;
    }
    return s;
}
static double sum_pairwise_range(term_fn t, long lo, long hi)
{
    if (hi - lo <= 8) {
        double s = 0.0;
        for (long i = lo; i < hi; i++) s += t(i);
        return s;
    }
    long mid = lo + (hi - lo) / 2;
    return sum_pairwise_range(t, lo, mid) + sum_pairwise_range(t, mid, hi);
}
static double sum_pairwise(term_fn t, long n) { return sum_pairwise_range(t, 0, n); }

/* Kahan sum of the exact real number n * fl(0.1), rounded: the reference for
 * the 0.1 sums is round(n * 0.1000000000000000055511...) = 1e6 for n = 1e7. */

/* ---------------------------------------------------------------------------
 * Variance: one-pass textbook formula, Welford, and two-pass.
 * ------------------------------------------------------------------------- */
static double var_naive(const double *x, int n)
{
    double sx = 0, sxx = 0;
    for (int i = 0; i < n; i++) { sx += x[i]; sxx += x[i] * x[i]; }
    return sxx / n - (sx / n) * (sx / n);
}
static double var_welford(const double *x, int n)
{
    double mean = 0, m2 = 0;
    for (int k = 0; k < n; k++) {
        double d = x[k] - mean;
        mean += d / (k + 1);
        m2 += d * (x[k] - mean);
    }
    return m2 / n;
}
static double var_two_pass(const double *x, int n)
{
    double mean = 0, m2 = 0;
    for (int i = 0; i < n; i++) mean += x[i];
    mean /= n;
    for (int i = 0; i < n; i++) m2 += (x[i] - mean) * (x[i] - mean);
    return m2 / n;
}

static double ulp_of(double x) { return nextafter(x, INFINITY) - x; }

/* ======================================================================== */
int main(void)
{
    /* ------------------------------------------------------------------ */
    example("1.1", "anatomy of a double");
    {
        int e2;
        double m = frexp(0.1, &e2);
        double sig = ldexp(0.1, 56);                 /* 53-bit integer significand */
        printf("0.1 is stored as %.25f\n", 0.1);
        printf("frexp: 0.1 = %.17g x 2^%d\n", m, e2);
        printf("integer significand: 0.1 = %.0f x 2^-56\n", sig);
        uint64_t M = (uint64_t)sig, two56 = (uint64_t)1 << 56;
        double abs_err = ldexp(1.0, -55) / 5.0;      /* M/2^56 - 1/10 = 4/(10 2^56) */
        printf("stored - 1/10 = %.4e, relative %.4e = %.4f u\n",
               abs_err, abs_err / 0.1, abs_err / 0.1 / U);
        CHECK(e2 == -3 && m == ldexp(0.1, 3) && m >= 0.5 && m < 1.0, "frexp: 0.1 = m 2^-3 with m in [1/2, 1)");
        CHECK(sig == floor(sig), "2^56 * fl(0.1) is an integer");
        CHECK(M == 7205759403792794ULL, "significand of 0.1 is 7205759403792794");
        CHECK(M >= ((uint64_t)1 << 52) && M < ((uint64_t)1 << 53), "significand has 53 bits");
        CHECK(10 * M - two56 == 4, "10 M - 2^56 = 4, so fl(0.1) - 1/10 = 4/(10 2^56)");
        CHECK(abs_err / 0.1 == ldexp(1.0, -54), "relative representation error of 0.1 is 2^-54");
        CHECK_CLOSE(abs_err / 0.1 / U, 0.5, 1e-12, "relative representation error of 0.1 is u/2");
    }

    /* ------------------------------------------------------------------ */
    example("1.2", "ulps across the scales");
    {
        const double xs[5] = { 1.0, 1e6, 1e9, 1e16, 1e18 };
        printf("     x        ulp(x)       ulp(x)/x\n");
        for (int i = 0; i < 5; i++) {
            double ul = ulp_of(xs[i]);
            printf("  %7.0e   %.4e   %.4e\n", xs[i], ul, ul / xs[i]);
            CHECK(ul == ldexp(1.0, ilogb(xs[i]) - 52), "ulp(x) = 2^(e-52) for x = %g", xs[i]);
            CHECK(ul / xs[i] <= DBL_EPSILON && ul / xs[i] > DBL_EPSILON / 2,
                  "eps/2 < ulp(x)/x <= eps");
        }
        CHECK(ulp_of(1e16) == 2.0, "ulp(1e16) = 2");
        CHECK(ulp_of(1e18) == 128.0, "ulp(1e18) = 128");
        CHECK(1e16 + 1.0 == 1e16, "1e16 + 1 rounds back to 1e16");
    }

    /* ------------------------------------------------------------------ */
    example("1.3", "machine epsilon by halving");
    {
        double eps = machine_epsilon();              /* main.c's loop */
        int halvings = 0;
        for (double e = 1.0; e > eps; e /= 2) halvings++;
        printf("machine_epsilon() = %.6e = 2^-%d\n", eps, halvings);
        printf("1 + eps   > 1: %s\n", (1.0 + eps > 1.0) ? "yes" : "no");
        printf("1 + eps/2 > 1: %s (a tie, rounded to the even neighbour 1)\n",
               (1.0 + eps / 2 > 1.0) ? "yes" : "no");
        printf("decimal digits: 53 log10(2) = %.2f\n", 53 * log10(2.0));
        CHECK(eps == DBL_EPSILON, "machine_epsilon() equals DBL_EPSILON");
        CHECK(eps == ldexp(1.0, -52), "eps = 2^-52");
        CHECK(halvings == 52, "52 halvings");
        CHECK(1.0 + eps / 2 == 1.0 && 1.0 + 0.75 * eps == 1.0 + eps, "tie to even, above-half rounds up");
        CHECK_CLOSE(53 * log10(2.0), 15.95, 0.005, "53 bits are 15.95 decimal digits");
    }

    /* ------------------------------------------------------------------ */
    example("1.4", "measuring the rounding error delta");
    {
        double max_add = 0, max_mul = 0;
        long exact_add = 0, exact_add2 = 0;
        const long n = 1000000;
        for (long i = 0; i < n; i++) {
            double a = ldexp(1.0 + rng_uniform(), (int)(rng_u64() % 41) - 20);
            double b = ldexp(1.0 + rng_uniform(), (int)(rng_u64() % 41) - 20);
            if (rng_u64() & 1) b = -b;
            double e, s = two_sum(a, b, &e);
            if ((s - a) == b && (s - b) == a) exact_add2++;   /* a second test */
            if (e == 0) exact_add++;
            else if (fabs(e / s) > max_add) max_add = fabs(e / s);
            double p = two_prod(a, b, &e);
            if (fabs(e / p) > max_mul) max_mul = fabs(e / p);
        }
        printf("random pairs: %ld, exact sums: %ld\n", n, exact_add);
        printf("max |delta|/u: addition %.6f, multiplication %.6f\n", max_add / U, max_mul / U);
        CHECK(max_add <= U && max_mul <= U, "|delta| <= u for every operation");
        CHECK(max_add > 0.999 * U && max_mul > 0.999 * U, "the bound u is nearly attained");
        CHECK(exact_add > 0 && exact_add < n / 10, "some sums are exact, most are not");
        CHECK(exact_add > 0.085 * n && exact_add < 0.095 * n, "about 9%% of sums are exact");
        CHECK(exact_add == exact_add2, "TwoSum and the back-subtraction test agree on exactness");
        double e;
        two_sum(1.0, ldexp(1.0, -53), &e);
        CHECK(e == ldexp(1.0, -53), "TwoSum recovers the lost 2^-53 in 1 + 2^-53");
    }

    /* ------------------------------------------------------------------ */
    example("1.5", "0.1 + 0.2 versus 0.3");
    {
        double s = 0.1 + 0.2;
        printf("0.1 + 0.2       = %.20f\n", s);
        printf("0.3             = %.20f\n", 0.3);
        printf("difference      = %.4e = 2^%d = ulp(0.3)\n", s - 0.3, ilogb(s - 0.3));
        CHECK(s != 0.3, "0.1 + 0.2 != 0.3 in binary64");
        CHECK(s - 0.3 == ldexp(1.0, -54), "difference is exactly 2^-54");
        CHECK(ulp_of(0.3) == ldexp(1.0, -54), "ulp(0.3) = 2^-54");
        CHECK(fabs(s - 0.3) <= 4 * U * 0.3, "within a few u of 0.3");
    }

    /* ------------------------------------------------------------------ */
    /* ------------------------------------------------------------------ */
    example("1.6", "(1 + 1e-15) - 1");
    {
        double x = 1e-15;
        double a = 1.0 + x;
        double naive = a - 1.0;
        printf("fl(1 + 1e-15) - 1 = %.6e = %.0f eps\n", naive, naive / DBL_EPSILON);
        printf("1e-15 / eps        = %.4f  (rounds to the nearest integer)\n", x / DBL_EPSILON);
        printf("relative error     = %.2f%%\n", 100.0 * fabs(naive - x) / x);
        CHECK(naive == 5 * DBL_EPSILON, "fl(1 + 1e-15) = 1 + 5 eps");
        CHECK_CLOSE(x / DBL_EPSILON, 4.5036, 1e-4, "1e-15 is 4.5036 eps");
        CHECK_CLOSE(100.0 * fabs(naive - x) / x, 11.02, 0.005, "error 11.02%");
    }

    /* ------------------------------------------------------------------ */
    example("1.7", "the Sterbenz lemma");
    {
        const long n = 1000000;
        long exact_in = 0, exact_out = 0, exact_out2 = 0;
        for (long i = 0; i < n; i++) {
            double y = 1.0 + rng_uniform();
            double x_in = y * (0.5 + 1.5 * rng_uniform());   /* y/2 <= x < 2y */
            double x_out = y * (4.0 + 4.0 * rng_uniform());  /* 4y <= x < 8y  */
            double e;
            two_sum(x_in, -y, &e);
            if (e == 0) exact_in++;
            double d = two_sum(x_out, -y, &e);
            if (e == 0) exact_out++;
            if (d + y == x_out && x_out - d == y) exact_out2++;
        }
        printf("x - y exact for y/2 <= x <= 2y: %ld of %ld\n", exact_in, n);
        printf("x - y exact for 4y  <= x <  8y: %ld of %ld\n", exact_out, n);
        CHECK(exact_in == n, "Sterbenz: every subtraction in [y/2, 2y] is exact");
        CHECK(exact_out < n / 2, "outside the range most subtractions round");
        CHECK(exact_out > 0.28 * n && exact_out < 0.4 * n, "about two thirds are rounded");
        CHECK(exact_out == exact_out2, "a second exactness test agrees");
    }

    /* ------------------------------------------------------------------ */
    example("1.8", "the condition number of a subtraction");
    {
        double a = 1.0 + 1e-15, b = 1.0, x = 1e-15;
        double kappa = (2.0 + x) / x;                /* exact inputs 1 + x and 1 */
        double bound_general = kappa * U;
        double bound_a_only = (1.0 + x) * U / x;     /* only 1 + x is rounded */
        double observed = fabs((a - b) - x) / x;
        printf("kappa = (|a| + |b|)/|a - b| = %.4e\n", kappa);
        printf("bound kappa u               = %.4f\n", bound_general);
        printf("bound with b exact          = %.4f\n", bound_a_only);
        printf("observed relative error     = %.4f\n", observed);
        CHECK_CLOSE(kappa, 2e15, 1e-12, "kappa = 2e15");
        CHECK(observed <= bound_a_only && bound_a_only <= bound_general, "observed <= bounds");
        CHECK_CLOSE(observed / bound_a_only, 0.9928, 1e-3, "the refined bound is nearly attained");
    }

    /* ------------------------------------------------------------------ */
    example("1.9", "1 - cos x for small x");
    {
        double x = 1e-8;
        double naive = 1.0 - cos(x);
        double stable = 2.0 * sin(x / 2) * sin(x / 2);
        double series = x * x / 2 - x * x * x * x / 24;
        double kappa = x * sin(x) / stable;
        printf("x = 1e-8: naive 1 - cos x = %.6e, 2 sin^2(x/2) = %.6e\n", naive, stable);
        printf("series x^2/2 - x^4/24     = %.6e\n", series);
        printf("problem condition number x sin x / (1 - cos x) = %.6f\n", kappa);
        CHECK(naive == 0.0, "naive 1 - cos(1e-8) is exactly 0");
        CHECK_CLOSE(stable / series, 1.0, 4 * DBL_EPSILON, "2 sin^2(x/2) matches the series");
        CHECK_CLOSE(kappa, 2.0, 1e-12, "the problem itself is well conditioned (kappa = 2)");
    }

    /* ------------------------------------------------------------------ */
    /* ------------------------------------------------------------------ */
    const double x0 = 1.0, exact = cos(1.0);
    example("1.10", "forward difference, first order");
    {
        double h1 = 1e-3, h2 = 5e-4;
        double e1 = fabs(d_forward(sin, x0, h1) - exact);
        double e2 = fabs(d_forward(sin, x0, h2) - exact);
        printf("h = 1e-03: error %.4e   (h/2) sin 1 = %.4e\n", e1, h1 / 2 * sin(1.0));
        printf("h = 5e-04: error %.4e   (h/2) sin 1 = %.4e\n", e2, h2 / 2 * sin(1.0));
        printf("ratio %.2f (theory 2)\n", e1 / e2);
        CHECK_CLOSE(e1 / e2, 2.0, 0.005, "forward ratio 2.00");
        CHECK_CLOSE(e1 / (h1 / 2 * sin(1.0)), 1.0, 1e-3, "forward error = (h/2) f''");
        CHECK_CLOSE(e2 / (h2 / 2 * sin(1.0)), 1.0, 1e-3, "forward error = (h/2) f''");
    }

    example("1.11", "central difference, second order");
    {
        double h1 = 1e-3, h2 = 5e-4;
        double e1 = fabs(d_central(sin, x0, h1) - exact);
        double e2 = fabs(d_central(sin, x0, h2) - exact);
        printf("h = 1e-03: error %.4e   (h^2/6) cos 1 = %.4e\n", e1, h1 * h1 / 6 * cos(1.0));
        printf("h = 5e-04: error %.4e   (h^2/6) cos 1 = %.4e\n", e2, h2 * h2 / 6 * cos(1.0));
        printf("ratio %.2f (theory 4)\n", e1 / e2);
        CHECK_CLOSE(e1 / e2, 4.0, 0.005, "central ratio 4.00");
        CHECK_CLOSE(e1 / (h1 * h1 / 6 * cos(1.0)), 1.0, 1e-4, "central error = (h^2/6) f'''");
        CHECK_CLOSE(e2 / (h2 * h2 / 6 * cos(1.0)), 1.0, 1e-4, "central error = (h^2/6) f'''");
    }

    example("1.12", "measuring the order");
    {
        diff_rule rules[3] = { d_forward, d_central, d_richardson };
        const double p_theory[3] = { 1, 2, 4 };
        printf("    h       p(forward)  p(central)  p(Richardson)\n");
        for (int m = 0; m < 5; m++) {
            double h = 0.2 / pow(2.0, m);
            printf("  %.4f", h);
            for (int r = 0; r < 3; r++) {
                double ea = fabs(rules[r](sin, x0, h) - exact);
                double eb = fabs(rules[r](sin, x0, h / 2) - exact);
                double p = log2(ea / eb);
                printf("  %10.4f", p);
                CHECK(fabs(p - p_theory[r]) < 0.1, "observed order near %g", p_theory[r]);
                if (m == 4) CHECK(fabs(p - p_theory[r]) < 0.01, "observed order within 0.01");
                if (m == 4 && r == 2) CHECK(eb > 1e-12 && eb < 3e-12, "Richardson error ~1e-12 at the last step");
            }
            printf("\n");
        }
    }

    /* ------------------------------------------------------------------ */
    example("1.13", "Richardson extrapolation");
    {
        double h = 0.1;
        double ec = fabs(d_central(sin, x0, h) - exact);
        double er = d_richardson(sin, x0, h) - exact;
        double pred = -pow(h, 4) * cos(1.0) / 480;
        printf("h = 0.1: central error %.4e, Richardson error %.4e\n", ec, er);
        printf("predicted -h^4 f^(5)/480 = %.4e\n", pred);
        CHECK_CLOSE(er / pred, 1.0, 2e-3, "Richardson error = -h^4 f^(5)/480");
        CHECK(fabs(er) < ec / 1000, "Richardson gains > 3 digits at h = 0.1");
        CHECK_CLOSE(ec / fabs(er), 8000, 0.01, "8000 times smaller than central");
    }

    /* ------------------------------------------------------------------ */
    example("1.14", "the modified wavenumber");
    {
        const double khs[6] = { 0.1, 0.5, 1.0, M_PI / 2, 2.5, M_PI };
        const double h = 0.05, x = 0.3;
        printf("   kh      D0 e^ikx / (ik e^ikx)   sin(kh)/kh\n");
        for (int i = 0; i < 6; i++) {
            double k = khs[i] / h;
            double complex f_p = cexp(I * k * (x + h)), f_m = cexp(I * k * (x - h));
            double complex ratio = ((f_p - f_m) / (2 * h)) / (I * k * cexp(I * k * x));
            double theory = sin(khs[i]) / khs[i];
            printf("  %.4f   %+.6f %+.1ei       %.6f\n", khs[i], creal(ratio), cimag(ratio), theory);
            CHECK_CLOSE(creal(ratio), theory, 1e-12, "D0 multiplies e^{ikx} by i sin(kh)/h");
            CHECK(fabs(cimag(ratio)) < 1e-12, "the symbol is purely imaginary");
        }
        /* resolution for 1% phase-speed error: sin(t)/t = 0.99 */
        double lo = 0.01, hi = 1.0;
        for (int i = 0; i < 100; i++) {
            double t = 0.5 * (lo + hi);
            if (sin(t) / t > 0.99) lo = t; else hi = t;
        }
        double t = 0.5 * (lo + hi);
        printf("1%% error at kh = %.4f: %.1f points per wavelength\n", t, 2 * M_PI / t);
        CHECK_CLOSE(sin(t) / t, 0.99, 1e-12, "bisection solved sin(t)/t = 0.99");
        CHECK_CLOSE(t, sqrt(0.06), 0.01, "kh ~ sqrt(6 * 0.01) to leading order");
        CHECK_CLOSE(2 * M_PI / t, 25.6, 0.002, "about 25.6 points per wavelength");
    }

    example("1.15", "the second difference and the lattice");
    {
        const double h = 0.1, x = 0.7;
        printf("   kh     D2 cos(kx)/cos(kx)   -(4/h^2) sin^2(kh/2)   -k^2\n");
        const double khs[4] = { 0.1, 1.0, 2.0, M_PI };
        for (int i = 0; i < 4; i++) {
            double k = khs[i] / h;
            double c = cos(k * x);
            double meas = (cos(k * (x + h)) - 2 * c + cos(k * (x - h))) / (h * h) / c;
            double sym = -4.0 / (h * h) * sin(khs[i] / 2) * sin(khs[i] / 2);
            printf("  %.4f   %14.4f   %16.4f   %10.4f\n", khs[i], meas, sym, -k * k);
            CHECK_CLOSE(meas, sym, 1e-9, "second-difference symbol");
        }
        /* the sawtooth (-1)^j: D0 annihilates it, D2 gives the extreme -4/h^2 */
        double d0 = 0, d2 = 0;
        int j = 7;
        double vp = (j + 1) % 2 ? -1 : 1, v0 = j % 2 ? -1 : 1, vm = (j - 1) % 2 ? -1 : 1;
        d0 = (vp - vm) / (2 * h);
        d2 = (vp - 2 * v0 + vm) / (h * h) / v0;
        printf("sawtooth (-1)^j: D0 gives %.1f, D2/f gives %.1f = -4/h^2\n", d0, d2);
        CHECK(d0 == 0.0, "central difference sees nothing of the Nyquist mode");
        CHECK_CLOSE(d2, -4.0 / (h * h), 1e-12, "second difference of the sawtooth is -4/h^2");
        CHECK_CLOSE(d_second(sin, 1.0, 1e-3), -sin(1.0), 1e-6, "D2 sin = -sin to O(h^2)");
    }

    /* ------------------------------------------------------------------ */
    example("1.16", "the optimal forward step");
    {
        double f = fabs(sin(1.0)), f2 = fabs(sin(1.0));
        double h_star = 2.0 * sqrt(U * f / f2);
        double e_star = 2.0 * sqrt(U * f * f2);
        double par[3] = { f2 / 2, 1, 2 * U * f };
        double h_num = minimize_model(power_model, par, -12, -4);
        printf("model E(h) = (h/2)|f''| + 2u|f|/h at x = 1\n");
        printf("closed form: h* = %.4e, E* = %.4e\n", h_star, e_star);
        printf("numerical minimum of the model: h = %.4e, E = %.4e\n",
               h_num, power_model(h_num, par));
        CHECK_CLOSE(h_num / h_star, 1.0, 1e-6, "golden-section h* = 2 sqrt(u|f/f''|)");
        CHECK_CLOSE(power_model(h_star, par) / e_star, 1.0, 1e-12, "E* = 2 sqrt(u|f f''|)");
        CHECK_CLOSE(h_star, 2 * sqrt(U), 1e-15, "h* = 2 sqrt(u) when |f| = |f''|");
    }

    example("1.17", "the optimal central step");
    {
        double f = fabs(sin(1.0)), f3 = fabs(cos(1.0));
        double h_star = cbrt(3.0 * U * f / f3);
        double e_star = h_star * h_star * f3 / 2;
        double par[3] = { f3 / 6, 2, U * f };
        double h_num = minimize_model(power_model, par, -10, -2);
        printf("model E(h) = (h^2/6)|f'''| + u|f|/h at x = 1\n");
        printf("closed form: h* = %.4e, E* = h*^2 |f'''|/2 = %.4e\n", h_star, e_star);
        printf("numerical minimum of the model: h = %.4e, E = %.4e\n",
               h_num, power_model(h_num, par));
        CHECK_CLOSE(h_num / h_star, 1.0, 1e-6, "golden-section h* = (3u|f/f'''|)^(1/3)");
        CHECK_CLOSE(power_model(h_star, par) / e_star, 1.0, 1e-12, "E* = h*^2|f'''|/2");
        {
            double hf = 2 * sqrt(U), ef = 2 * sin(1.0) * sqrt(U);
            CHECK(h_star / hf > 370 && h_star / hf < 400, "central h* nearly 400x the forward h*");
            CHECK(ef / e_star > 950 && ef / e_star < 1100, "central E* a thousand times smaller");
            CHECK_CLOSE(h_star, 8.03e-6, 1e-3, "h* ~ 8e-6");
        }
    }

    example("1.18", "the general law h* ~ u^(1/(p+1))");
    {
        printf("  p   h* = (u/p)^(1/(p+1))   E*          u^(p/(p+1))\n");
        const int ps[4] = { 1, 2, 4, 6 };
        for (int i = 0; i < 4; i++) {
            double p = ps[i];
            double par[3] = { 1.0, p, U };
            double h_cf = pow(U / p, 1.0 / (p + 1));
            double h_num = minimize_model(power_model, par, -16, 0);
            double e_min = power_model(h_cf, par);
            printf("  %d   %.3e              %.3e   %.3e\n", ps[i], h_cf, e_min, pow(U, p / (p + 1)));
            CHECK_CLOSE(h_num / h_cf, 1.0, 1e-6, "numerical minimum matches (u/p)^(1/(p+1))");
            CHECK_CLOSE(e_min / pow(U, p / (p + 1)), (p + 1) / pow(p, p / (p + 1)), 1e-12,
                        "E* = (p+1) p^(-p/(p+1)) u^(p/(p+1))");
        }
    }

    /* ------------------------------------------------------------------ */
    example("1.19", "the V-shaped error curve at x = 1");
    {
        printf("     h        forward     central     Richardson\n");
        double row_f[7], row_c[7], row_r[7];
        for (int e = 1, r = 0; e <= 13; e += 2, r++) {
            double h = pow(10.0, -e);
            row_f[r] = fabs(d_forward(sin, 1.0, h) - cos(1.0));
            row_c[r] = fabs(d_central(sin, 1.0, h) - cos(1.0));
            row_r[r] = fabs(d_richardson(sin, 1.0, h) - cos(1.0));
            printf("  1e-%02d   %.3e   %.3e   %.3e\n", e, row_f[r], row_c[r], row_r[r]);
        }
        CHECK_CLOSE(row_f[0], 4.294e-2, 1e-3, "forward at h=0.1");
        CHECK_CLOSE(row_c[1] / (1e-6 / 6 * cos(1.0)), 1.0, 1e-3, "central at 1e-3 is truncation");
        CHECK_CLOSE(row_r[0] / (1e-4 / 480 * cos(1.0)), 1.0, 2e-3, "Richardson at 0.1 is truncation");
        CHECK(row_f[5] == row_c[5] && row_c[5] == row_r[5], "at h = 1e-11 all three agree");
        CHECK(row_c[6] > 1e3 * row_c[1], "at h = 1e-13 rounding dominates");
        {
            double lo = fmin(row_f[6], fmin(row_c[6], row_r[6])) / cos(1.0);
            double hi = fmax(row_f[6], fmax(row_c[6], row_r[6])) / cos(1.0);
            CHECK(lo > 3e-4 && lo < 4e-4 && hi > 1.5e-3 && hi < 2e-3, "relative errors 3e-4 to 2e-3 at 1e-13");
        }
    }

    example("1.20", "error averaged over x: measured optimum versus model");
    {
        const double eps = DBL_EPSILON;
        const double f = cos(0.5) - cos(1.5), f2 = f, f3 = sin(1.5) - sin(0.5);
        double hf_pred = 2.0 * sqrt(eps * f / f2);
        double ef_pred = hf_pred * f2 / 2 + 2 * eps * f / hf_pred;
        double hc_pred = cbrt(3.0 * eps * f / f3);
        double ec_pred = hc_pred * hc_pred * f3 / 6 + eps * f / hc_pred;
        double hf, ef, hc, ec, hr, er;
        scan_h(d_forward, &hf, &ef);
        scan_h(d_central, &hc, &ec);
        scan_h(d_richardson, &hr, &er);
        printf("mean |error| over x in [0.5, 1.5):\n");
        printf("forward : best h = %.2e (model %.2e), best error = %.2e (model %.2e)\n",
               hf, hf_pred, ef, ef_pred);
        printf("central : best h = %.2e (model %.2e), best error = %.2e (model %.2e)\n",
               hc, hc_pred, ec, ec_pred);
        printf("Richardson: best h = %.2e (~eps^(1/5) = %.2e), best error = %.2e\n",
               hr, pow(eps, 0.2), er);
        CHECK(hf > hf_pred / 10 && hf < hf_pred * 10, "forward h* within 10x of model");
        CHECK(ef > ef_pred / 10 && ef < ef_pred * 10, "forward E* within 10x of model");
        CHECK(hc > hc_pred / 10 && hc < hc_pred * 10, "central h* within 10x of model");
        CHECK(ec > ec_pred / 10 && ec < ec_pred * 10, "central E* within 10x of model");
        CHECK(er < ec / 100, "Richardson beats central by > 100x");
        CHECK(hf_pred / hf < 3 && hc_pred / hc < 3 && hf_pred / hf > 1 && hc_pred / hc > 1,
              "measured h* within a factor 3 below the model");
        CHECK(ef_pred / ef > 5 && ef_pred / ef < 6 && ec_pred / ec > 8 && ec_pred / ec < 9,
              "minimum errors 5x and 8x below the model");
        CHECK(hr > 1e-3 && hr < 3e-3, "Richardson optimum near 1e-3");
        CHECK(ef <= ef_pred && ec <= ec_pred, "the model is an upper bound on average");
        CHECK_CLOSE(f, 0.8068, 1e-4, "mean |sin| over [0.5,1.5)");
        CHECK_CLOSE(f3, 0.5181, 1e-4, "mean |cos| over [0.5,1.5)");
    }

    /* ------------------------------------------------------------------ */
    example("1.21", "the complex-step derivative");
    {
        const double x = 1.5, ex = st_df_exact(1.5);
        printf("f(x) = e^x / sqrt(sin^3 x + cos^3 x),  f'(1.5) = %.15f\n", ex);
        const double hs[4] = { 1e-4, 1e-8, 1e-30, 1e-200 };
        printf("    h        central rel. error   complex-step rel. error\n");
        double worst_cs = 0;
        for (int i = 0; i < 4; i++) {
            double ec = fabs(d_central(st_f, x, hs[i]) - ex) / ex;
            double es = fabs(complex_step(st_fc, x, hs[i]) - ex) / ex;
            if (i > 0 && es > worst_cs) worst_cs = es;
            printf("  %.0e    %.3e            %.3e\n", hs[i], ec, es);
        }
        double s1 = complex_step(csin, 1.0, 1e-30);
        printf("sin at x = 1, h = 1e-30: complex step - cos 1 = %.1e = -1 ulp(cos 1)\n", s1 - cos(1.0));
        CHECK(worst_cs <= 2 * DBL_EPSILON, "complex step reaches full precision for h <= 1e-8");
        CHECK(fabs(complex_step(st_fc, x, 1e-200) - ex) <= ulp_of(ex), "within one ulp at h = 1e-200");
        CHECK(fabs(s1 - cos(1.0)) == ulp_of(cos(1.0)), "Im sin(1 + ih)/h = cos 1 to one ulp");
        CHECK(sinh(1e-30) / 1e-30 == 1.0, "sinh(h)/h rounds to 1");
        CHECK(fabs(d_central(st_f, x, 1e-30) - ex) / ex > 0.5, "central difference fails at 1e-30");
    }

    example("1.22", "forward-mode automatic differentiation");
    {
        const double x = 1.5, ex = st_df_exact(1.5);
        Dual y = st_fd(dvar(x));
        printf("dual numbers: f(1.5) = %.15f, f'(1.5) = %.15f\n", y.v, y.d);
        printf("relative error of f' = %.1e\n", fabs(y.d - ex) / ex);
        CHECK_CLOSE(y.v, st_f(x), 1e-15, "value part is f");
        CHECK(fabs(y.d - ex) / ex <= 4 * DBL_EPSILON, "AD derivative to rounding");
        CHECK_CLOSE(y.d, complex_step(st_fc, x, 1e-100), 1e-14, "AD agrees with complex step");
    }

    /* ------------------------------------------------------------------ */
    const long n = 10000000;
    example("1.23", "recursive summation of 1e7 copies of 0.1");
    {
        double s = sum_naive(term_tenth, n);
        double bound = (n - 1) * U * (n * 0.1);
        printf("naive sum = %.10f, error %.2e\n", s, fabs(s - 1e6));
        printf("bound (n-1) u sum|x| = %.2e\n", bound);
        printf("error in units of ulp(1e6) = %.0f\n", fabs(s - 1e6) / ulp_of(1e6));
        CHECK(fabs(s - 1e6) > 1e-5, "naive summation error > 1e-5");
        CHECK(fabs(s - 1e6) < bound, "error is below the a priori bound");
        CHECK_CLOSE(s, 999999.9998389754, 1e-15, "the naive value");
    }

    example("1.24", "Kahan compensated summation");
    {
        double k = sum_kahan(term_tenth, n);
        printf("Kahan sum = %.10f, error %.2e\n", k, fabs(k - 1e6));
        /* the exact sum n * fl(0.1) = 1e6 + 1e7 * 5.55e-18 = 1e6 + 5.55e-11 rounds to 1e6 */
        double tail = (double)n * (ldexp(1.0, -55) / 5.0);
        printf("exact sum of the stored terms = 1e6 + %.3e, which rounds to 1e6\n", tail);
        CHECK(k == 1e6, "Kahan result is the correctly rounded sum");
        CHECK(tail < ulp_of(1e6) / 2, "the exact sum rounds to 1e6");
    }

    example("1.25", "pairwise summation");
    {
        double p = sum_pairwise(term_tenth, n);
        double bound = ceil(log2((double)n)) * U * (n * 0.1);
        printf("pairwise sum = %.10f, error %.2e\n", p, fabs(p - 1e6));
        printf("bound ceil(log2 n) u sum|x| = %.2e\n", bound);
        CHECK(fabs(p - 1e6) <= bound, "pairwise error below log n bound");
        CHECK(fabs(p - 1e6) < fabs(sum_naive(term_tenth, n) - 1e6) / 1000, "1000x better than naive");
    }

    /* ------------------------------------------------------------------ */
    const double data[4] = { 4, 7, 13, 16 };
    double shifted[4];
    for (int i = 0; i < 4; i++) shifted[i] = 1e9 + data[i];
    example("1.26", "the one-pass variance goes negative");
    {
        double vn = var_naive(shifted, 4);
        double mean = 1e9 + 10;
        double kappa = 2 * mean * mean / 22.5;
        printf("variance of 1e9 + {4,7,13,16} (exact 22.5): naive %.3f\n", vn);
        printf("<x^2> ~ %.3e, ulp(<x^2>) = %.0f\n", mean * mean, ulp_of(mean * mean));
        printf("condition of the final subtraction 2<x>^2/var = %.2e, 1/u = %.2e\n", kappa, 1 / U);
        CHECK(vn == -128.0, "naive variance is -128");
        CHECK(ulp_of(mean * mean) == 128.0, "ulp at 1e18 is 128");
        CHECK(kappa > 1 / U, "condition number exceeds 1/u: no correct digits");
        CHECK_CLOSE(var_naive(data, 4), 22.5, 1e-12, "unshifted data are fine");
    }

    example("1.27", "Welford's update");
    {
        double vw = var_welford(shifted, 4), v2 = var_two_pass(shifted, 4);
        printf("Welford %.6f, two-pass %.6f\n", vw, v2);
        double mean = 0, m2 = 0;
        printf("  k   x_k - 1e9   mean - 1e9   M2\n");
        for (int k = 0; k < 4; k++) {
            double d = shifted[k] - mean;
            mean += d / (k + 1);
            m2 += d * (shifted[k] - mean);
            printf("  %d   %9.0f   %10.4f   %6.3f\n", k + 1, shifted[k] - 1e9, mean - 1e9, m2);
        }
        CHECK_CLOSE(vw, 22.5, 1e-6, "Welford variance");
        CHECK_CLOSE(v2, 22.5, 1e-6, "two-pass variance");
        CHECK_CLOSE(m2, 90.0, 1e-6, "M2 = sum of squared deviations = 90");
    }

    /* ------------------------------------------------------------------ */
    printf("\n--- Exercise answers\n");
    {
        /* 2^53 is the first integer whose successor is not representable */
        double t53 = ldexp(1.0, 53);
        printf("2^53 = %.0f, 2^53 + 1 == 2^53: %s\n", t53, (t53 + 1.0 == t53) ? "yes" : "no");
        CHECK(t53 + 1.0 == t53 && t53 - 1.0 != t53, "2^53 + 1 rounds to 2^53");

        /* numbers quoted in the discussion of Section 1.1.2: four-digit decimal
           arithmetic, 1/3 + 1/3 versus 2/3 (values in units of 1e-4) */
        {
            long third = lround(1e4 / 3.0), two_thirds = lround(2e4 / 3.0);
            printf("4-digit decimal: fl(1/3) = 0.%04ld, fl(1/3) + fl(1/3) = 0.%04ld, fl(2/3) = 0.%04ld\n",
                   third, 2 * third, two_thirds);
            CHECK(third == 3333 && 2 * third == 6666 && two_thirds == 6667,
                  "4-digit decimal: 0.3333 + 0.3333 = 0.6666 differs from fl(2/3) = 0.6667");
        }

        /* single-precision epsilon by halving */
        volatile float fe = 1.0f, one_plus;
        for (;;) { one_plus = 1.0f + fe / 2.0f; if (!(one_plus > 1.0f)) break; fe /= 2.0f; }
        printf("float epsilon = %.6e (2^-23), %.2f digits\n", (double)fe, 24 * log10(2.0));
        CHECK((double)fe == ldexp(1.0, -23) && fe == FLT_EPSILON, "float eps = 2^-23");
        {
            volatile double e2 = DBL_EPSILON / 2;
            CHECK((1.0 + e2) + e2 == 1.0 && 1.0 + (e2 + e2) == 1.0 + DBL_EPSILON,
                  "addition is not associative: (1 + eps/2) + eps/2 = 1, 1 + (eps/2 + eps/2) = 1 + eps");
        }

        /* (1 + 1e-16) - 1: the input rounds all the way back to 1 */
        double z16 = (1.0 + 1e-16) - 1.0;
        printf("(1 + 1e-16) - 1 = %g (1e-16 = %.3f eps rounds down)\n", z16, 1e-16 / DBL_EPSILON);
        CHECK(z16 == 0.0, "(1 + 1e-16) - 1 = 0: 100%% error");
        CHECK_CLOSE(1e-16 / DBL_EPSILON, 0.450, 5e-4, "1e-16 is 0.45 eps");

        /* log(1 + x) versus log1p at x = 1e-10 */
        {
            double x = 1e-10;
            double series = x - x * x / 2 + x * x * x / 3;
            double naive = log(1.0 + x), good = log1p(x);
            double rn = fabs(naive - series) / series, rg = fabs(good - series) / series;
            printf("x = 1e-10: log(1 + x) relative error %.3e, log1p(x) relative error %.3e\n", rn, rg);
            double xr = (1.0 + x) - 1.0;                 /* the x that log(1+x) really sees */
            printf("(1 + x) - 1 = %.16e (the argument log actually sees)\n", xr);
            CHECK(rn > 1e-8 && rn < 1e-6, "naive log(1+x) loses about 9 digits");
            printf("digits lost: log10(error/u) = %.2f\n", log10(rn / (DBL_EPSILON / 2)));
            CHECK(log10(rn / (DBL_EPSILON / 2)) > 8.5 && log10(rn / (DBL_EPSILON / 2)) < 9.5, "about nine digits lost");
            CHECK_CLOSE(rn / (DBL_EPSILON / 2), 7.45e8, 1e-2, "error is about 1e9 u");
            CHECK_CLOSE(1.0 / log1p(x), 1e10, 1e-9, "condition of log at 1 + 1e-10 is ~1e10");
            CHECK(rg <= DBL_EPSILON, "log1p is accurate to rounding");
            CHECK_CLOSE(rn, fabs(xr - x) / x, 1e-6, "naive error is the error of 1 + x, divided by x");
        }

        /* quadratic x^2 - 1e8 x + 1 = 0 */
        double b = -1e8, c = 1.0;
        double sq = sqrt(b * b - 4 * c);
        double naive_small = (-b - sq) / 2;
        double big = (-b + sq) / 2;
        double stable_small = c / big;
        printf("quadratic: naive small root %.10e, stable c/x1 %.10e\n", naive_small, stable_small);
        CHECK(fabs(naive_small - 1e-8) / 1e-8 > 0.2, "naive small root > 20% wrong");
        CHECK_CLOSE(stable_small, 1e-8, 1e-22, "stable small root 1e-8");
        CHECK_CLOSE(naive_small, 7.450580596923828e-09, 1e-22, "naive gives 7.45e-9");

        /* forward-difference floor ~1e-8 and the volatile step trick */
        double floor_fd = 2 * sqrt(U);
        printf("forward-difference floor 2 sqrt(u) = %.2e\n", floor_fd);
        CHECK_CLOSE(floor_fd, 2.107e-8, 1e-3, "forward floor 2.1e-8");
        volatile double t = 1.0 + 1e-3;
        double h_eff = t - 1.0;
        printf("(1 + 1e-3) - 1 = %.17e, relative step error %.2e\n", h_eff, fabs(h_eff - 1e-3) / 1e-3);
        CHECK(h_eff != 1e-3 && fabs(h_eff - 1e-3) / 1e-3 < 2e-13, "step error ~1e-13 relative");

        /* the program's model uses eps; with u the forward h* is smaller by sqrt 2 */
        double hf_eps = 2 * sqrt(DBL_EPSILON), hc_ratio = cbrt(2.0);
        printf("model h* with eps / with u: forward %.4f, central %.4f\n",
               hf_eps / (2 * sqrt(U)), hc_ratio);
        CHECK_CLOSE(hf_eps / (2 * sqrt(U)), sqrt(2.0), 1e-15, "sqrt 2 shift in forward h*");
        CHECK_CLOSE(cbrt(3 * DBL_EPSILON) / cbrt(3 * U), cbrt(2.0), 1e-15, "2^(1/3) shift in central h*");

        /* at h = 1e-11 the two half-differences are the same number of ulps */
        {
            double h = 1e-11;
            double up = sin(1.0 + h) - sin(1.0), dn = sin(1.0) - sin(1.0 - h);
            printf("h = 1e-11: [sin(1+h) - sin 1]/ulp = %.0f, [sin 1 - sin(1-h)]/ulp = %.0f\n",
                   up / ulp_of(sin(1.0)), dn / ulp_of(sin(1.0)));
            CHECK(up == dn, "equal half-differences make forward and central identical");
            double h7 = 7e-12;
            double ef7 = fabs(d_forward(sin, 1.0, h7) - cos(1.0));
            double er7 = fabs(d_richardson(sin, 1.0, h7) - cos(1.0));
            printf("h = 7e-12: forward error %.3e, Richardson error %.3e\n", ef7, er7);
            CHECK(ef7 != er7, "the coincidence does not hold at every h");
        }

        /* order-4 central stencil: symbol (8 sin kh - sin 2kh)/(6 kh), 1% resolution */
        double lo = 0.01, hi = 2.0;
        for (int i = 0; i < 100; i++) {
            double m = 0.5 * (lo + hi);
            if ((8 * sin(m) - sin(2 * m)) / (6 * m) > 0.99) lo = m; else hi = m;
        }
        double t4 = 0.5 * (lo + hi);
        printf("4th-order stencil: 1%% error at kh = %.4f, %.2f points per wavelength\n",
               t4, 2 * M_PI / t4);
        CHECK_CLOSE(pow(t4, 4) / 30, 0.01, 0.003, "leading error (kh)^4/30");
        CHECK_CLOSE(2 * M_PI / t4, 8.35, 0.002, "about 8.35 points per wavelength");
        CHECK_CLOSE(2 * M_PI / t4 / (2 * M_PI / sqrt(0.06)), 0.33, 0.02, "3x fewer points");

        /* Richardson applied to the forward difference: 2 D+(h/2) - D+(h) is 2nd order */
        double r1 = fabs(2 * d_forward(sin, 1, 1e-2) - d_forward(sin, 1, 2e-2) - cos(1.0));
        double r2 = fabs(2 * d_forward(sin, 1, 5e-3) - d_forward(sin, 1, 1e-2) - cos(1.0));
        printf("forward-difference Richardson: error ratio %.2f when h halves\n", r1 / r2);
        CHECK_CLOSE(r1 / r2, 4.0, 0.02, "extrapolated forward difference is second order");

        /* summing 1/k^2 forward and backward, against pi^2/6 minus the tail */
        long nk = 1000000;
        double fwd = sum_naive(term_inv_sq, nk);
        double bwd = 0;
        for (long i = nk - 1; i >= 0; i--) bwd += term_inv_sq(i);
        double nn = (double)nk;
        double ref = M_PI * M_PI / 6 - (1 / nn - 1 / (2 * nn * nn) + 1 / (6 * nn * nn * nn));
        printf("sum 1/k^2, n = 1e6: forward error %.1e, backward error %.1e\n",
               fabs(fwd - ref), fabs(bwd - ref));
        CHECK(fabs(bwd - ref) < fabs(fwd - ref) / 10, "backward order is more accurate");
        CHECK(fabs(bwd - ref) <= 4 * DBL_EPSILON, "backward sum to a few ulps");

        /* digits left in the one-pass variance */
        double kappa = 2 * (1e9 + 10) * (1e9 + 10) / 22.5;
        printf("kappa u for the shifted variance = %.1f\n", kappa * U);
        CHECK(kappa * U > 1, "kappa u > 1");
        /* problem condition sqrt(1 + mean^2/var) for relative data perturbations */
        double kp = sqrt(1 + (1e9 + 10) * (1e9 + 10) / 22.5);
        printf("condition of the variance itself sqrt(1 + mean^2/var) = %.2e\n", kp);
        CHECK_CLOSE(kp, 2.108e8, 1e-3, "data condition ~2e8");
    }

    return book_finish(1);
}
