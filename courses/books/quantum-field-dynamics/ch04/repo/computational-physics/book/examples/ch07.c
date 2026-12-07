/* ============================================================================
 * ch07.c - worked examples for Chapter 7, "The Logistic Map: Feigenbaum and
 * Lyapunov". Every number the chapter quotes is printed here and asserted
 * against an independent value: a closed form, a second method, or a
 * published constant.
 *
 *   make book-check CH=7
 *
 * The course's own routines (logistic_iterate, superstable_g,
 * bisect_superstable, lyapunov_logistic) are reused by including main.c.
 *
 * The central abstraction is a one-hump map: a family f_r(x) with a single
 * quadratic (or higher-order) maximum at x_c, together with its partial
 * derivatives in x and r. Newton's method for superstable parameters, the
 * Feigenbaum table, and the Lyapunov exponent are written once against it
 * and applied to the logistic, sine and quartic maps.
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.c"
#undef main

#include <float.h>

/* --------------------------------------------------------------------------
 * One-hump maps
 * ------------------------------------------------------------------------ */
typedef struct {
    const char *name;
    double (*f)(double r, double x);    /* f_r(x)          */
    double (*fx)(double r, double x);   /* d f_r / d x     */
    double (*fr)(double r, double x);   /* d f_r / d r     */
    double xc;                          /* critical point  */
} HumpMap;

static double log_f(double r, double x)  { return r * x * (1 - x); }
static double log_fx(double r, double x) { return r * (1 - 2 * x); }
static double log_fr(double r, double x) { (void)r; return x * (1 - x); }

static double sin_f(double r, double x)  { return r * sin(M_PI * x); }
static double sin_fx(double r, double x) { return r * M_PI * cos(M_PI * x); }
static double sin_fr(double r, double x) { (void)r; return sin(M_PI * x); }

/* Quartic maximum: f_r(x) = r (1 - (2x - 1)^4). */
static double qrt_f(double r, double x)  { double u = 2 * x - 1; u *= u; return r * (1 - u * u); }
static double qrt_fx(double r, double x) { double u = 2 * x - 1; return -8 * r * u * u * u; }
static double qrt_fr(double r, double x) { (void)r; double u = 2 * x - 1; u *= u; return 1 - u * u; }

static const HumpMap LOGISTIC = {"logistic", log_f, log_fx, log_fr, 0.5};
static const HumpMap SINEMAP  = {"sine",     sin_f, sin_fx, sin_fr, 0.5};
static const HumpMap QUARTIC  = {"quartic",  qrt_f, qrt_fx, qrt_fr, 0.5};

/* g(r) = f_r^m(x_c) - x_c and dg/dr, by forward-mode differentiation. */
static double orbit_g(const HumpMap *M, double r, long m, double *dgdr)
{
    double x = M->xc, dx = 0.0;
    for (long i = 0; i < m; i++) {
        dx = M->fr(r, x) + M->fx(r, x) * dx;   /* uses x_i, before the update */
        x = M->f(r, x);
    }
    if (dgdr) *dgdr = dx;
    return x - M->xc;
}

/* Newton's method on g(r) = 0. Records the steps if steps != NULL. */
static double superstable_newton_map(const HumpMap *M, double r, long m,
                                     double *steps, int *nsteps)
{
    int it;
    for (it = 0; it < 80; it++) {
        double dg, g = orbit_g(M, r, m, &dg);
        double step = g / dg;
        r -= step;
        if (steps) steps[it] = step;
        if (fabs(step) < 1e-15) { it++; break; }
    }
    if (nsteps) *nsteps = it;
    return r;
}

/* The Feigenbaum table: R[0..N-1], delta[2..N-1], d[1..N-1], alpha[1..N-2]. */
typedef struct {
    int N;
    double R[24], delta[24], d[24], alpha[24];
} FeigTable;

static void feigenbaum_table(const HumpMap *M, double R0, double R1guess,
                             double delta_guess, int N, FeigTable *T)
{
    T->N = N;
    T->R[0] = R0;
    T->R[1] = superstable_newton_map(M, R1guess, 2, NULL, NULL);
    double dg = delta_guess;
    for (int n = 2; n < N; n++) {
        double guess = T->R[n - 1] + (T->R[n - 1] - T->R[n - 2]) / dg;
        T->R[n] = superstable_newton_map(M, guess, 1L << n, NULL, NULL);
        T->delta[n] = (T->R[n - 1] - T->R[n - 2]) / (T->R[n] - T->R[n - 1]);
        dg = T->delta[n];
    }
    for (int n = 1; n < N; n++) {
        double x = M->xc;
        for (long i = 0; i < (1L << (n - 1)); i++) x = M->f(T->R[n], x);
        T->d[n] = x - M->xc;
    }
    for (int n = 1; n < N - 1; n++) T->alpha[n] = T->d[n] / T->d[n + 1];
}

/* Long-double Newton for the logistic map (precision reference). */
static long double superstable_newton_ld(long double r, long m)
{
    for (int it = 0; it < 80; it++) {
        long double x = 0.5L, dx = 0.0L;
        for (long i = 0; i < m; i++) {
            dx = x * (1 - x) + r * (1 - 2 * x) * dx;
            x = r * x * (1 - x);
        }
        long double step = (x - 0.5L) / dx;
        r -= step;
        if (fabsl(step) < 1e-19L) break;
    }
    return r;
}

/* Lyapunov exponent: 1000 transient steps, then the mean of ln|f'(x)|. */
static double lyap_map(const HumpMap *M, double r, double x, long n)
{
    for (int i = 0; i < 1000; i++) x = M->f(r, x);
    double s = 0.0;
    for (long i = 0; i < n; i++) {
        s += log(fabs(M->fx(r, x)) + 1e-300);
        x = M->f(r, x);
    }
    return s / (double)n;
}

/* Smallest period p <= pmax of the attractor at r (0 if none is found). */
static int attractor_period(double r, int pmax, double *xout)
{
    double x = 0.31415926;
    for (long i = 0; i < 200000; i++) x = r * x * (1 - x);
    double x0 = x;
    for (int p = 1; p <= pmax; p++) {
        x = r * x * (1 - x);
        if (fabs(x - x0) < 1e-9) { if (xout) *xout = x0; return p; }
    }
    if (xout) *xout = x0;
    return 0;
}

/* Multiplier of the p-cycle through x: prod f'(x_i). */
static double cycle_multiplier(double r, double x, int p)
{
    double m = 1.0;
    for (int i = 0; i < p; i++) { m *= r * (1 - 2 * x); x = r * x * (1 - x); }
    return m;
}

static double tent(double y) { return 1.0 - 2.0 * fabs(y - 0.5); }
static double conj_h(double y) { double s = sin(M_PI * y / 2); return s * s; }

/* ========================================================================== */
int main(void)
{
    const double LN2 = log(2.0);
    const double DELTA = 4.669201609102990;   /* Feigenbaum (1978) */
    const double ALPHA = -2.502907875095893;
    const double RINF = 3.5699456718709449;   /* accumulation point */

    /* ------------------------------------------------------------------ */
    example("7.1", "three kinds of orbit");
    {
        const double rs[3] = {2.8, 3.2, 3.9};
        double x[3] = {0.2, 0.2, 0.2};
        double keep[3][2];
        int bounded = 1;
        printf("   n     r = 2.8     r = 3.2     r = 3.9\n");
        for (int n = 0; n <= 101; n++) {
            if (n <= 5 || n >= 100)
                printf("  %3d    %.6f    %.6f    %.6f\n", n, x[0], x[1], x[2]);
            if (n >= 100) for (int k = 0; k < 3; k++) keep[k][n - 100] = x[k];
            for (int k = 0; k < 3; k++) {
                x[k] = rs[k] * x[k] * (1 - x[k]);
                if (x[k] < 0 || x[k] > 1) bounded = 0;
            }
        }
        double xs = 1 - 1 / 2.8;
        double r = 3.2, s = sqrt((r - 3) * (r + 1));
        double xp = (r + 1 + s) / (2 * r), xm = (r + 1 - s) / (2 * r);
        printf("fixed point 1 - 1/r at r = 2.8: %.6f\n", xs);
        CHECK_CLOSE(keep[0][0], xs, 1e-8, "r = 2.8 orbit converges to 1 - 1/r");
        CHECK_CLOSE(keep[0][1], xs, 1e-8, "r = 2.8 orbit stays at 1 - 1/r");
        CHECK(fabs(keep[1][0] - xp) < 1e-8 && fabs(keep[1][1] - xm) < 1e-8,
              "r = 3.2 orbit alternates between the 2-cycle points");
        CHECK(bounded, "orbits stay in [0, 1]");
        CHECK(attractor_period(3.9, 64, NULL) == 0, "r = 3.9 has no period <= 64");
    }

    /* ------------------------------------------------------------------ */
    example("7.2", "linear and quadratic convergence to the fixed point");
    {
        double r = 2.8, xs = 1 - 1 / r, x = 0.2, e_prev = x - xs;
        printf("r = 2.8, multiplier f'(x*) = 2 - r = %.1f\n", 2 - r);
        double ratio = 0;
        for (int n = 1; n <= 40; n++) {
            x = r * x * (1 - x);
            double e = x - xs;
            ratio = e / e_prev;
            if (n == 5 || n == 10 || n == 20 || n == 40)
                printf("  n = %2d  e_n = %+.3e  e_n/e_(n-1) = %+.6f\n", n, e, ratio);
            e_prev = e;
        }
        CHECK_CLOSE(ratio, 2 - r, 1e-4, "error ratio tends to f'(x*) = 2 - r");
        r = 2.0; xs = 0.5; x = 0.2;
        printf("r = 2.0, superstable: e_(n+1) = -2 e_n^2\n");
        double e = x - xs;
        int ok = 1;
        for (int n = 0; n <= 6; n++) {
            printf("  n = %d  e_n = %+.3e\n", n, e);
            double xn = r * x * (1 - x), en = xn - xs;
            if (n < 5 && fabs(en / (e * e) + 2.0) > 1e-6) ok = 0;
            x = xn; e = en;
        }
        CHECK(ok, "e_(n+1) / e_n^2 = -2 at r = 2");
        CHECK(fabs(e) < 1e-16, "seven steps reach machine precision at r = 2");
    }

    /* ------------------------------------------------------------------ */
    example("7.3", "the 2-cycle at r = 3.2");
    {
        double r = 3.2, s = sqrt((r - 3) * (r + 1));
        double xp = (r + 1 + s) / (2 * r), xm = (r + 1 - s) / (2 * r);
        double mult = r * (1 - 2 * xp) * r * (1 - 2 * xm);
        printf("x+ = %.6f  x- = %.6f\n", xp, xm);
        printf("f(x+) = %.6f  f(x-) = %.6f\n", log_f(r, xp), log_f(r, xm));
        printf("multiplier f'(x+) f'(x-) = %.6f  (4 + 2r - r^2 = %.6f)\n",
               mult, 4 + 2 * r - r * r);
        CHECK_CLOSE(xp, 0.799455, 1e-6, "x+");
        CHECK_CLOSE(xm, 0.513045, 1e-6, "x-");
        CHECK_CLOSE(log_f(r, xp), xm, 1e-14, "f(x+) = x-");
        CHECK_CLOSE(log_f(r, xm), xp, 1e-14, "f(x-) = x+");
        CHECK_CLOSE(mult, 4 + 2 * r - r * r, 1e-14, "multiplier = 4 + 2r - r^2");
        CHECK_CLOSE(mult, 0.16, 1e-14, "multiplier = 0.16");
    }

    /* ------------------------------------------------------------------ */
    example("7.4", "R_1 = 1 + sqrt(5)");
    {
        double R1 = 1 + sqrt(5.0), Rneg = 1 - sqrt(5.0);
        double cubic = R1 * R1 * R1 - 4 * R1 * R1 + 8;
        double f1 = R1 / 4, f2 = log_f(R1, f1);
        double phi = (1 + sqrt(5.0)) / 2;
        printf("roots of r^3 - 4r^2 + 8: 2, %.10f, %.10f\n", R1, Rneg);
        printf("R_1 = %.10f = 2 phi (golden ratio phi = %.10f)\n", R1, phi);
        printf("orbit of 1/2 at R_1: 0.5 -> %.10f -> %.10f\n", f1, f2);
        CHECK_CLOSE(cubic, 0.0, 1e-13, "R_1 solves the cubic");
        CHECK_CLOSE(2 * 2 * 2 - 4 * 2 * 2 + 8.0, 0.0, 0.0, "r = 2 solves the cubic");
        CHECK_CLOSE(Rneg * Rneg * Rneg - 4 * Rneg * Rneg + 8, 0.0, 1e-13, "1 - sqrt5 solves the cubic");
        CHECK_CLOSE(f2, 0.5, 1e-15, "f^2(1/2) = 1/2 at R_1");
        CHECK_CLOSE(R1, 2 * phi, 1e-15, "R_1 = 2 phi");
        double Rn = superstable_newton_map(&LOGISTIC, 3.2, 2, NULL, NULL);
        CHECK_CLOSE(Rn, R1, 1e-15, "Newton gives the same R_1");
    }

    /* ------------------------------------------------------------------ */
    example("7.5", "where the 2-cycle loses stability");
    {
        double r2 = 1 + sqrt(6.0);
        printf("r_2 = 1 + sqrt(6) = %.6f, multiplier there %.6f\n", r2, 4 + 2 * r2 - r2 * r2);
        const double rs[2] = {3.44, 3.46};
        for (int k = 0; k < 2; k++) {
            double r = rs[k];
            printf("  r = %.2f  4 + 2r - r^2 = %+.4f  attractor period %d\n",
                   r, 4 + 2 * r - r * r, attractor_period(r, 64, NULL));
        }
        printf("ordering: r_1 = 3 < R_1 = %.4f < r_2 = %.4f < R_2 = %.4f\n",
               1 + sqrt(5.0), r2, 3.498561699327702);
        CHECK_CLOSE(4 + 2 * r2 - r2 * r2, -1.0, 1e-14, "multiplier -1 at r_2");
        CHECK_CLOSE(4 + 2 * 3.44 - 3.44 * 3.44, -0.9536, 1e-12, "multiplier at 3.44");
        CHECK_CLOSE(4 + 2 * 3.46 - 3.46 * 3.46, -1.0516, 1e-12, "multiplier at 3.46");
        CHECK(attractor_period(3.44, 64, NULL) == 2, "period 2 below r_2");
        CHECK(attractor_period(3.46, 64, NULL) == 4, "period 4 above r_2");
        CHECK(3 < 1 + sqrt(5.0) && 1 + sqrt(5.0) < r2 && r2 < 3.498561699327702, "interlacing");
    }

    /* ------------------------------------------------------------------ */
    example("7.6", "periods across the bifurcation diagram");
    {
        const double rs[10] = {2.8, 3.2, 3.5, 3.56, 3.567, 3.6, 3.7, 3.835, 3.9, 4.0};
        const int want[10] = {1, 2, 4, 8, 16, 0, 0, 3, 0, 0};
        int ok = 1;
        printf("     r     period   lambda\n");
        for (int k = 0; k < 10; k++) {
            int p = attractor_period(rs[k], 64, NULL);
            double lam = lyap_map(&LOGISTIC, rs[k], 0.31415926, 200000);
            if (p) printf("  %.3f    %4d   %+.4f\n", rs[k], p, lam);
            else   printf("  %.3f    none   %+.4f\n", rs[k], lam);
            if (p != want[k]) ok = 0;
            if ((p == 0) != (lam > 0)) ok = 0;
        }
        CHECK(ok, "periods 1,2,4,8,16,-,-,3,-,- and lambda > 0 exactly where no period is found");
    }

    /* ------------------------------------------------------------------ */
    example("7.7", "the period-3 window");
    {
        double rc = 1 + sqrt(8.0), r = 3.835, x;
        int p = attractor_period(r, 64, &x);
        printf("window opens at r = 1 + sqrt(8) = %.6f\n", rc);
        printf("r = 3.835: period %d, cycle", p);
        double y = x, mn = 1, md = 0, mx = 0;
        double c[3];
        for (int i = 0; i < 3; i++) { c[i] = y; y = log_f(r, y); }
        /* sort for printing */
        mn = fmin(c[0], fmin(c[1], c[2])); mx = fmax(c[0], fmax(c[1], c[2]));
        md = c[0] + c[1] + c[2] - mn - mx;
        printf(" %.6f %.6f %.6f\n", mn, md, mx);
        double mult = cycle_multiplier(r, x, 3);
        printf("multiplier of the 3-cycle: %.6f\n", mult);
        printf("r = 3.820 (just below the window): period %s\n",
               attractor_period(3.82, 64, NULL) ? "found" : "none");
        CHECK(p == 3, "period 3 at r = 3.835");
        CHECK_CLOSE(y, x, 1e-9, "f^3 returns to the start");
        CHECK(fabs(mult) < 1, "3-cycle is stable");
        CHECK(attractor_period(3.82, 64, NULL) == 0, "no period below the window");
        CHECK(attractor_period(rc + 1e-3, 64, NULL) == 3, "period 3 just above 1 + sqrt8");
        CHECK_CLOSE(mn, 0.152074, 1e-6, "cycle point 1");
        CHECK_CLOSE(mult, -0.394972, 1e-6, "3-cycle multiplier");
    }

    /* ------------------------------------------------------------------ */
    example("7.8", "the course's bisection");
    {
        double R1 = bisect_superstable(3.10, 3.30, 1);
        double R2 = bisect_superstable(3.45, 3.52, 2);
        double R3 = bisect_superstable(3.55, 3.56, 3);
        double delta = (R2 - R1) / (R3 - R2);
        printf("R1 = %.6f, R2 = %.6f, R3 = %.6f\n", R1, R2, R3);
        printf("delta_3 = (R2 - R1)/(R3 - R2) = %.4f  (limit %.4f)\n", delta, DELTA);
        printf("g_3 at the bracket ends: %+.4f, %+.4f\n",
               superstable_g(3.55, 3), superstable_g(3.56, 3));
        CHECK_CLOSE(R1, 1 + sqrt(5.0), 1e-14, "bisection R1 = 1 + sqrt5");
        CHECK_CLOSE(R2, superstable_newton_map(&LOGISTIC, 3.5, 4, NULL, NULL), 1e-14, "bisection R2 = Newton R2");
        CHECK_CLOSE(R3, superstable_newton_map(&LOGISTIC, 3.555, 8, NULL, NULL), 1e-14, "bisection R3 = Newton R3");
        CHECK_CLOSE(delta, 4.6808, 1e-4, "delta_3 = 4.681");
        CHECK(superstable_g(3.55, 3) * superstable_g(3.56, 3) < 0, "bracket changes sign");
    }

    /* ------------------------------------------------------------------ */
    example("7.9", "forward-mode dg/dr against a finite difference");
    {
        const double r = 3.5, h = 1e-6;
        int ok = 1;
        double maxrel = 0;
        printf("  n   g_n(3.5)        dg/dr forward    dg/dr central    rel. diff\n");
        for (int n = 1; n <= 4; n++) {
            long m = 1L << n;
            double dg, g = orbit_g(&LOGISTIC, r, m, &dg);
            double cd = (orbit_g(&LOGISTIC, r + h, m, NULL) - orbit_g(&LOGISTIC, r - h, m, NULL)) / (2 * h);
            double rel = fabs(dg - cd) / fabs(dg);
            printf("  %d  %+.8f   %+.8f     %+.8f     %.1e\n", n, g, dg, cd, rel);
            if (rel > 1e-7) ok = 0;
            if (rel > maxrel) maxrel = rel;
        }
        double dg1;
        orbit_g(&LOGISTIC, r, 2, &dg1);
        /* closed form for n = 1: g = f(r/4) - 1/2, dg/dr = (r/4)(1 - r/4) + r (1 - r/2)/4 */
        double exact = (r / 4) * (1 - r / 4) + r * (1 - r / 2) / 4;
        CHECK(ok, "forward mode agrees with central differences to 1e-7");
        CHECK(maxrel < 1e-9, "agreement ~1e-10");
        CHECK_CLOSE(dg1, exact, 1e-15, "forward mode = closed form for n = 1");
    }

    /* ------------------------------------------------------------------ */
    example("7.10", "Newton's method: good and bad starting guesses");
    {
        const double R2 = 3.498561699327702, R3 = 3.554640862768825, R4 = 3.566667379856268;
        double steps[80];
        int ns;
        double guess = R3 + (R3 - R2) / 4.68;
        double r = superstable_newton_map(&LOGISTIC, guess, 16, steps, &ns);
        printf("n = 4, extrapolated guess %.9f:\n", guess);
        for (int i = 0; i < ns; i++) printf("  step %d: %+.3e\n", i + 1, steps[i]);
        printf("  -> %.12f\n", r);
        double q1 = steps[1] / (steps[0] * steps[0]), q2 = steps[2] / (steps[1] * steps[1]);
        printf("  |s_(k+1)| / s_k^2: %.1f, %.1f\n", fabs(q1), fabs(q2));
        CHECK(fabs(fabs(q1) / fabs(q2) - 1) < 0.01, "constant ratio s_(k+1)/s_k^2: quadratic convergence");
        CHECK_CLOSE(r, R4, 1e-14, "lands on R_4");
        CHECK(ns <= 4, "within four Newton steps");
        CHECK(fabs(steps[1]) < 1e-5 && fabs(steps[2]) < 1e-10, "quadratic convergence");
        double rb = superstable_newton_map(&LOGISTIC, 3.56, 16, NULL, &ns);
        printf("n = 4, guess 3.56 -> %.12f (that is R_3)\n", rb);
        double rc = superstable_newton_map(&LOGISTIC, 3.50, 16, NULL, &ns);
        printf("n = 4, guess 3.50 -> %.12f (that is R_2)\n", rc);
        CHECK_CLOSE(rb, R3, 1e-14, "guess 3.56 converges to R_3");
        CHECK_CLOSE(rc, R2, 1e-14, "guess 3.50 converges to R_2");
        CHECK_CLOSE(orbit_g(&LOGISTIC, R3, 16, NULL), 0.0, 1e-12, "R_3 is a root of g_4");
    }

    /* ------------------------------------------------------------------ */
    FeigTable LT;
    feigenbaum_table(&LOGISTIC, 2.0, 1 + sqrt(5.0), 4.7, 13, &LT);
    example("7.11", "the Feigenbaum table");
    {
        printf("  n   R_n (superstable)     delta_n     alpha_n\n");
        for (int n = 0; n < LT.N; n++) {
            printf("  %2d  %.12f", n, LT.R[n]);
            if (n >= 2) printf("   %.6f", LT.delta[n]); else printf("           ");
            if (n >= 1 && n < LT.N - 1) printf("   %.5f", LT.alpha[n]);
            printf("\n");
        }
        CHECK_CLOSE(LT.R[1], 1 + sqrt(5.0), 1e-15, "R_1");
        CHECK_CLOSE(LT.delta[3], 4.680771, 1e-6, "delta_3");
        CHECK_CLOSE(LT.delta[12], DELTA, 1e-6, "delta_12 = Feigenbaum delta to 6 digits");
        CHECK_CLOSE(LT.alpha[11], ALPHA, 1e-5, "alpha_11 = Feigenbaum alpha");
        int mono = 1;
        for (int n = 1; n < LT.N; n++) if (!(LT.R[n] > LT.R[n - 1])) mono = 0;
        CHECK(mono, "R_n increase monotonically");
    }

    /* ------------------------------------------------------------------ */
    example("7.12", "extrapolating to the accumulation point");
    {
        const double *R = LT.R;
        double geo = R[12] + (R[12] - R[11]) / (DELTA - 1);
        double ait = R[12] - (R[12] - R[11]) * (R[12] - R[11]) / (R[12] - 2 * R[11] + R[10]);
        printf("R_12                     = %.10f   error %.1e\n", R[12], RINF - R[12]);
        printf("geometric, known delta   = %.10f   error %.1e\n", geo, fabs(RINF - geo));
        printf("Aitken from R_10..R_12   = %.10f   error %.1e\n", ait, fabs(RINF - ait));
        printf("literature r_inf         = %.10f\n", RINF);
        CHECK_CLOSE(RINF - R[12], 1.45e-8, 0.01e-8, "R_12 is 1.45e-8 below r_inf");
        CHECK_CLOSE(geo, RINF, 1e-10, "geometric extrapolation to 1e-10");
        CHECK_CLOSE(ait, RINF, 1e-10, "Aitken extrapolation to 1e-10");
        CHECK(fabs(geo - RINF) < 3e-14 && fabs(ait - RINF) < 3e-14, "both errors ~2e-14");
    }

    /* ------------------------------------------------------------------ */
    example("7.13", "the precision wall");
    {
        FeigTable B;
        feigenbaum_table(&LOGISTIC, 2.0, 1 + sqrt(5.0), 4.7, 18, &B);
        long double RL[18];
        RL[0] = 2.0L; RL[1] = 1.0L + sqrtl(5.0L);
        long double dg = 4.7L;
        for (int n = 2; n < 18; n++) {
            RL[n] = superstable_newton_ld(RL[n - 1] + (RL[n - 1] - RL[n - 2]) / dg, 1L << n);
            dg = (RL[n - 1] - RL[n - 2]) / (RL[n] - RL[n - 1]);
        }
        printf("  n   delta_n (double)   delta_n (long double)   |R_n(double) - R_n(long)|\n");
        double errmax = 0, dbl_dev = 0, ld_dev = 0;
        for (int n = 11; n < 18; n++) {
            long double dl = (RL[n - 1] - RL[n - 2]) / (RL[n] - RL[n - 1]);
            double err = fabs((double)((long double)B.R[n] - RL[n]));
            printf("  %2d  %.6f           %.6Lf                %.1e\n", n, B.delta[n], dl, err);
            if (err > errmax) errmax = err;
            if (n >= 13 && fabs(B.delta[n] - DELTA) > dbl_dev) dbl_dev = fabs(B.delta[n] - DELTA);
            if ((double)fabsl(dl - (long double)DELTA) > ld_dev) ld_dev = (double)fabsl(dl - (long double)DELTA);
        }
        printf("spacing R_14 - R_13 = %.1e\n", B.R[14] - B.R[13]);
        CHECK(LDBL_MANT_DIG >= 64, "long double has at least 64 mantissa bits");
        CHECK(errmax < 1e-13, "every double R_n accurate to 1e-13");
        CHECK(dbl_dev > 1e-3, "double delta_n for n >= 13 wanders by more than 1e-3");
        CHECK(ld_dev < 2e-5, "long double delta_n within 2e-5 through n = 17");
        CHECK(fabs(B.delta[13] - DELTA) > 1e-5 && fabs(B.delta[13] - DELTA) < 2e-5, "delta_13 off by ~1e-5");
        CHECK(fabs(B.delta[14] - DELTA) > 1e-5 && fabs(B.delta[14] - DELTA) < 1e-4, "delta_14 off in the 5th decimal");
        CHECK(fabs(B.delta[16] - DELTA) > 1e-3, "delta_16 wrong in the 3rd decimal");
        CHECK_CLOSE(B.R[14] - B.R[13], 2.4e-9, 0.05e-9, "spacing at n = 14");
    }

    /* ------------------------------------------------------------------ */
    example("7.14", "the orbit scaling alpha");
    {
        printf("  n   d_n = f^(2^(n-1))(1/2) - 1/2 at R_n     d_n / d_(n+1)\n");
        int alt = 1;
        for (int n = 1; n <= 8; n++) {
            printf("  %d   %+.6e                          %+.5f\n", n, LT.d[n], LT.alpha[n]);
            if (LT.d[n] * LT.d[n + 1] >= 0) alt = 0;
        }
        CHECK_CLOSE(LT.d[1], (1 + sqrt(5.0)) / 4 - 0.5, 1e-15, "d_1 = R_1/4 - 1/2");
        CHECK(alt, "d_n alternate in sign");
        CHECK_CLOSE(LT.alpha[8], ALPHA, 1e-5, "alpha_8 to 5 digits");
        CHECK_CLOSE(LT.alpha[1], -2.65474, 1e-5, "alpha_1");
    }

    /* ------------------------------------------------------------------ */
    FeigTable ST;
    feigenbaum_table(&SINEMAP, 0.5, 0.78, 4.7, 13, &ST);
    example("7.15", "universality: the sine map");
    {
        printf("  n   R_n (sine map)      delta_n     alpha_n\n");
        for (int n = 0; n < ST.N; n++) {
            if (n > 2 && n % 2 == 1) continue;
            printf("  %2d  %.12f", n, ST.R[n]);
            if (n >= 2) printf("   %.6f", ST.delta[n]); else printf("           ");
            if (n >= 1 && n < ST.N - 1) printf("   %.5f", ST.alpha[n]);
            printf("\n");
        }
        CHECK_CLOSE(ST.R[1] * sin(M_PI * ST.R[1]), 0.5, 1e-14, "R_1 solves r sin(pi r) = 1/2");
        CHECK_CLOSE(ST.delta[12], DELTA, 3e-6, "sine map delta_12 = Feigenbaum delta");
        CHECK_CLOSE(ST.alpha[11], ALPHA, 1e-5, "sine map alpha_11 = Feigenbaum alpha");
        CHECK_CLOSE(ST.delta[2], 4.045742, 1e-6, "sine map delta_2");
    }

    /* ------------------------------------------------------------------ */
    FeigTable QT;
    feigenbaum_table(&QUARTIC, 0.5, 0.85, 7.0, 12, &QT);
    example("7.16", "a quartic maximum: a different class");
    {
        printf("  n   R_n (quartic map)   delta_n     alpha_n\n");
        for (int n = 0; n < QT.N; n++) {
            if (n > 2 && n % 2 == 1 && n != QT.N - 1) continue;
            printf("  %2d  %.12f", n, QT.R[n]);
            if (n >= 2) printf("   %.6f", QT.delta[n]); else printf("           ");
            if (n >= 1 && n < QT.N - 1) printf("   %.5f", QT.alpha[n]);
            printf("\n");
        }
        printf("literature (z = 4): delta = 7.284686, alpha = -1.690303\n");
        CHECK_CLOSE(QT.delta[11], 7.284686, 2e-5, "quartic delta_11 -> 7.2847");
        CHECK_CLOSE(QT.alpha[10], -1.690303, 1e-6, "quartic alpha_10 -> -1.6903");
        CHECK(fabs(QT.delta[11] - DELTA) > 2, "quartic delta is not 4.669");
    }

    /* ------------------------------------------------------------------ */
    example("7.17", "iterate twice, rescale: the fixed-point function");
    {
        printf("  n   c_n = f^(2^n)(1/2) - 1/2   c_n/c_(n+1)   G_n(1)      G_n(0.5)   curvature\n");
        double G1 = 0, Gh = 0, cv = 0, ratio = 0, c4fit = 0;
        for (int n = 0; n <= 8; n++) {
            long m = 1L << n;
            double c = logistic_iterate(RINF, 0.5, m) - 0.5;
            double cn = logistic_iterate(RINF, 0.5, 2 * m) - 0.5;
            G1 = (logistic_iterate(RINF, 0.5 + c, m) - 0.5) / c;
            Gh = (logistic_iterate(RINF, 0.5 + 0.5 * c, m) - 0.5) / c;
            /* curvature: G(y) = 1 + c2 y^2 + c4 y^4 + ..., Richardson in y^2 */
            double h = 0.05;
            double A1 = ((logistic_iterate(RINF, 0.5 + h * c, m) - 0.5) / c - 1) / (h * h);
            double A2 = ((logistic_iterate(RINF, 0.5 + 2 * h * c, m) - 0.5) / c - 1) / (4 * h * h);
            cv = (4 * A1 - A2) / 3;
            if (n == 8) {
                /* quartic coefficient: fit A(h) = c2 + c4 h^2 + c6 h^4 at h = 0.1, 0.2, 0.3 */
                double H[3] = {0.1, 0.2, 0.3}, A[3];
                for (int j = 0; j < 3; j++)
                    A[j] = ((logistic_iterate(RINF, 0.5 + H[j] * c, m) - 0.5) / c - 1) / (H[j] * H[j]);
                /* divided differences in u = h^2 */
                double u0 = 0.01, u1 = 0.04, u2 = 0.09;
                double d01 = (A[1] - A[0]) / (u1 - u0), d12 = (A[2] - A[1]) / (u2 - u1);
                double c6 = (d12 - d01) / (u2 - u0);
                c4fit = d01 - c6 * (u0 + u1);
            }
            ratio = c / cn;
            if (n % 2 == 0)
                printf("  %d   %+.6e              %+.5f      %+.6f   %.6f   %+.4f\n",
                       n, c, ratio, G1, Gh, cv);
        }
        printf("1/alpha = %.6f; quartic coefficient of G_8: %.4f\n", 1 / ALPHA, c4fit);
        CHECK_CLOSE(G1, 1 / ALPHA, 1e-6, "G(1) = 1/alpha");
        CHECK_CLOSE(ratio, ALPHA, 1e-4, "c_n / c_(n+1) -> alpha");
        CHECK_CLOSE(cv, -1.5276330, 2e-4, "g*''(0)/2 = -1.52763 (Feigenbaum 1979)");
        CHECK_CLOSE(Gh, 0.625046, 1e-6, "G(1/2) converged");
        CHECK_CLOSE(c4fit, 0.1048152, 2e-4, "g* quartic coefficient 0.1048 (Feigenbaum 1979)");
    }

    /* ------------------------------------------------------------------ */
    example("7.18", "the scaling amplitude (R_inf - R_n) delta^n");
    {
        double SINF = ST.R[12] + (ST.R[12] - ST.R[11]) / (DELTA - 1);
        printf("  n   logistic    sine map\n");
        double aL = 0, aS = 0, aL6 = 0;
        for (int n = 4; n <= 11; n++) {
            aL = (RINF - LT.R[n]) * pow(DELTA, n);
            aS = (SINF - ST.R[n]) * pow(DELTA, n);
            if (n == 6) aL6 = aL;
            printf("  %2d  %.5f     %.5f\n", n, aL, aS);
        }
        CHECK_CLOSE(aL, 1.55827, 1e-5, "logistic amplitude ~ 1.558");
        CHECK_CLOSE(aL6, aL, 1e-3, "amplitude constant from n = 6 on");
        CHECK(fabs(aL - aS) > 1.0, "amplitudes differ between maps (non-universal)");
        CHECK_CLOSE(aS, 0.42079, 1e-5, "sine-map amplitude ~ 0.421");
    }

    /* ------------------------------------------------------------------ */
    example("7.19", "the course's Lyapunov exponents and the separation of twin orbits");
    {
        double l32 = lyapunov_logistic(3.2), l39 = lyapunov_logistic(3.9), l40 = lyapunov_logistic(4.0);
        printf("lyapunov_logistic: lambda(3.2) = %.4f, lambda(3.9) = %.4f, lambda(4.0) = %.6f\n",
               l32, l39, l40);
        double r = 3.9, x = 0.31415926, y = x + 1e-10;
        for (int i = 0; i < 1000; i++) { x = log_f(r, x); y = x + 1e-10; }
        double sep10 = 0, sep30 = 0;
        printf("r = 3.9, |x_n - y_n| from 1e-10:");
        for (int n = 0; n <= 50; n++) {
            if (n % 10 == 0) printf(" %.1e", fabs(x - y));
            if (n == 10) sep10 = fabs(x - y);
            if (n == 30) sep30 = fabs(x - y);
            x = log_f(r, x); y = log_f(r, y);
        }
        double slope = log(sep30 / sep10) / 20;
        printf("\ngrowth rate between n = 10 and 30: %.3f per step\n", slope);
        CHECK_CLOSE(l32, -0.9163, 1e-4, "lambda(3.2)");
        CHECK_CLOSE(l39, 0.4958, 1e-4, "lambda(3.9)");
        CHECK_CLOSE(l40, LN2, 2e-6, "lambda(4) = ln 2");
        CHECK(slope > 0.2 && slope < 0.9, "separation grows at a rate of order lambda");
    }

    /* ------------------------------------------------------------------ */
    example("7.20", "exact exponents on cycles");
    {
        double l32 = lyap_map(&LOGISTIC, 3.2, 0.31415926, 200000);
        double l32th = 0.5 * log(fabs(4 + 2 * 3.2 - 3.2 * 3.2));
        double x3;
        attractor_period(3.835, 3, &x3);
        double m3 = cycle_multiplier(3.835, x3, 3);
        double l3 = lyap_map(&LOGISTIC, 3.835, 0.31415926, 200000);
        double l25 = lyap_map(&LOGISTIC, 2.5, 0.31415926, 200000);
        printf("r = 2.5:   time average %.6f, ln|2 - r| = %.6f\n", l25, log(0.5));
        printf("r = 3.2:   time average %.6f, (1/2) ln|4 + 2r - r^2| = %.6f\n", l32, l32th);
        double l3b = lyap_map(&LOGISTIC, 3.835, 0.31415926, 200001);
        printf("r = 3.835: (1/3) ln|multiplier| = %.6f (multiplier %.6f)\n", log(fabs(m3)) / 3, m3);
        printf("           time average over 200000 steps %.6f, over 200001 steps %.6f\n", l3, l3b);
        CHECK_CLOSE(l25, log(0.5), 1e-9, "fixed-point exponent ln 0.5");
        CHECK_CLOSE(l32, l32th, 1e-6, "2-cycle exponent");
        CHECK_CLOSE(l32th, -0.916291, 1e-6, "(1/2) ln 0.16");
        CHECK_CLOSE(l3b, log(fabs(m3)) / 3, 1e-12, "3-cycle exponent, whole number of periods");
        CHECK_CLOSE(l3, log(fabs(m3)) / 3, 1e-5, "3-cycle exponent, 200000 steps: O(1/N) bias");
        CHECK(fabs(l3 - log(fabs(m3)) / 3) > 5e-6, "the bias is visible at 6 digits");
        CHECK_CLOSE(l3, -0.309655, 1e-6, "lambda(3.835), 200000 steps");
    }

    /* ------------------------------------------------------------------ */
    example("7.21", "a superstable parameter: lambda = -infinity, almost");
    {
        double R3 = LT.R[3];
        double lam = lyap_map(&LOGISTIC, R3, 0.31415926, 200000);
        double x = 0.31415926, dmin = 1, other = 0, lnf[8];
        int imin = 0;
        for (int i = 0; i < 1000; i++) x = log_f(R3, x);
        for (int i = 0; i < 8; i++) {
            lnf[i] = log(fabs(log_fx(R3, x)));
            if (fabs(x - 0.5) < dmin) { dmin = fabs(x - 0.5); imin = i; }
            x = log_f(R3, x);
        }
        for (int i = 0; i < 8; i++) if (i != imin) other += lnf[i];
        printf("lambda(R_3) = %.2f\n", lam);
        printf("closest approach to 1/2 on the computed cycle: %.1e\n", dmin);
        printf("sum of ln|f'| over the other seven cycle points: %.3f\n", other);
        printf("predicted lambda = (%.3f + ln(2 R_3 * %.1e)) / 8 = %.2f\n",
               other, dmin, (other + log(2 * R3 * dmin)) / 8);
        CHECK_CLOSE(lam, -3.95, 0.006, "lambda(R_3) = -3.95");
        CHECK(dmin < 1e-15, "computed cycle misses 1/2 by less than 1e-15");
        CHECK_CLOSE((other + log(2 * R3 * dmin)) / 8, lam, 0.1, "accounting for the near-zero factor");
    }

    /* ------------------------------------------------------------------ */
    example("7.22", "r = 4 is conjugate to the tent map");
    {
        double err = 0;
        for (int k = 0; k <= 1000; k++) {
            double y = k / 1000.0;
            double e = fabs(log_f(4.0, conj_h(y)) - conj_h(tent(y)));
            if (e > err) err = e;
        }
        double l4 = lyap_map(&LOGISTIC, 4.0, 0.31415926, 2000000);
        printf("max |f(h(y)) - h(T(y))| on 1001 points: %.1e\n", err);
        printf("lambda(4) = %.6f (ln 2 = %.6f), from 2e6 iterations\n", l4, LN2);
        CHECK(err < 1e-15, "conjugacy holds to rounding");
        CHECK_CLOSE(l4, LN2, 2e-3, "lambda(4) = ln 2");
        CHECK_CLOSE(l4, 0.693147, 1e-6, "lambda(4) printed digits");
    }

    /* ------------------------------------------------------------------ */
    example("7.23", "the invariant density at r = 4");
    {
        enum { NB = 10 };
        long hist[NB] = {0};
        const long N = 1000000;
        double x = 0.31415926;
        for (int i = 0; i < 1000; i++) x = log_f(4.0, x);
        for (long i = 0; i < N; i++) {
            int b = (int)(x * NB);
            if (b >= NB) b = NB - 1;
            hist[b]++;
            x = log_f(4.0, x);
        }
        printf("  bin          orbit     exact\n");
        double maxdev = 0;
        for (int b = 0; b < NB; b++) {
            double a = (double)b / NB, c = (double)(b + 1) / NB;
            double ex = (2 / M_PI) * (asin(sqrt(c)) - asin(sqrt(a)));
            double ob = (double)hist[b] / N;
            if (b < 3 || b >= NB - 1) printf("  [%.1f,%.1f)   %.5f   %.5f\n", a, c, ob, ex);
            if (b == 3) printf("  ...\n");
            if (fabs(ob - ex) > maxdev) maxdev = fabs(ob - ex);
        }
        printf("largest deviation over all bins: %.1e\n", maxdev);
        /* integral of rho(x) ln|4(1 - 2x)| dx, substituting x = sin^2(pi y / 2) */
        const long M = 1000000;
        double s = 0;
        for (long k = 0; k < M; k++) {
            double y = (k + 0.5) / M;
            s += log(fabs(4 * cos(M_PI * y)));
        }
        s /= M;
        printf("integral of rho ln|f'| (midpoint, 1e6 points) = %.6f\n", s);
        CHECK(maxdev < 2e-3, "histogram matches rho to 2e-3");
        CHECK_CLOSE(s, LN2, 1e-6, "integral = ln 2");
        CHECK_CLOSE((2 / M_PI) * asin(sqrt(0.1)), 0.204833, 1e-6, "first bin exact mass");
    }

    /* ------------------------------------------------------------------ */
    example("7.24", "how much of the chaotic range is chaotic");
    {
        int pos = 0, tot = 0;
        double lmax = -10, rmax = 0;
        for (int k = 0; k <= 430; k++) {
            double r = 3.57 + 0.001 * k;
            double lam = lyap_map(&LOGISTIC, r, 0.31415926, 20000);
            tot++;
            if (lam > 0) pos++;
            if (lam > lmax) { lmax = lam; rmax = r; }
        }
        printf("r in [3.570, 4.000], step 0.001: %d of %d values have lambda > 0\n", pos, tot);
        printf("largest lambda on the grid: %.4f at r = %.3f\n", lmax, rmax);
        CHECK(pos > 0.75 * tot && pos < tot, "most, but not all, grid points are chaotic");
        CHECK_CLOSE((double)pos / tot, 0.90, 0.01, "about 90 percent");
        CHECK_CLOSE(rmax, 4.0, 1e-12, "maximum at r = 4");
        CHECK(lmax <= LN2 + 0.01, "no exponent exceeds ln 2 (+ sampling error)");
    }

    /* ------------------------------------------------------------------ */
    example("7.25", "the tent map dies in floating point");
    {
        double x = 0.31415926;
        int k;
        double mant = frexp(x, &k);    /* x = mant * 2^k, 0.5 <= mant < 1 */
        (void)mant;
        /* find the position of the lowest set bit: x * 2^K is an odd integer */
        int K = 0;
        double t = x;
        while (t != floor(t)) { t *= 2; K++; }
        int steps = 0;
        while (x != 0.0 && steps < 1000) { x = tent(x); steps++; }
        printf("x0 = 0.31415926 = (odd integer) / 2^%d\n", K);
        printf("tent map orbit reaches 0 after %d steps (prediction K + 1 = %d)\n", steps, K + 1);
        CHECK(steps == 55, "55 steps");
        CHECK(steps == K + 1, "steps = K + 1");
        CHECK(fmod(t, 2.0) == 1.0, "x0 * 2^K is odd");
    }

    /* ------------------------------------------------------------------ */
    example("7.26", "twin orbits at r = 4: wrong trajectories, right statistics");
    {
        double x = 0.31415926, y = x + 1e-12;
        printf("  n    |x_n - y_n|\n");
        int n_big = -1;
        for (int n = 0; n <= 60; n++) {
            if (n % 10 == 0) printf("  %2d   %.2e\n", n, fabs(x - y));
            if (n_big < 0 && fabs(x - y) > 0.1) n_big = n;
            x = log_f(4.0, x); y = log_f(4.0, y);
        }
        double lx = lyap_map(&LOGISTIC, 4.0, 0.31415926, 1000000);
        double ly = lyap_map(&LOGISTIC, 4.0, 0.31415926 + 1e-12, 1000000);
        printf("separation first exceeds 0.1 at n = %d (log2(0.1/1e-12) = %.1f)\n",
               n_big, log2(0.1 / 1e-12));
        printf("lambda from x: %.6f   from y: %.6f   ln 2: %.6f\n", lx, ly, LN2);
        CHECK(n_big >= 30 && n_big <= 40, "decorrelation after ~37 steps");
        CHECK_CLOSE(lx, LN2, 2e-3, "lambda(x) = ln 2");
        CHECK_CLOSE(ly, LN2, 2e-3, "lambda(y) = ln 2");
        CHECK(fabs(lx - LN2) < 2e-6 && fabs(ly - LN2) < 3e-6, "both within ~2e-6 of ln 2");
    }

    /* ------------------------------------------------------------------ */
    printf("\n--- Exercise answers\n");
    {
        /* Exercise 7.2: iterations to reduce the error by 1e6 at r = 2.9 */
        double r = 2.9, xs = 1 - 1 / r, x = xs + 1e-3;
        int n = 0;
        while (fabs(x - xs) > 1e-9) { x = log_f(r, x); n++; }
        printf("r = 2.9: %d iterations to go from 1e-3 to 1e-9 (ln 1e-6 / ln 0.9 = %.1f)\n",
               n, log(1e-6) / log(0.9));
        CHECK(abs(n - 131) <= 2, "about 131 iterations");
        /* the linear model alone already needs 132 whole steps, and starting
           below x* (error -1e-3) also takes 132: the quadratic term changes nothing */
        int nlin = 0, nneg = 0;
        for (double e = 1e-3; e > 1e-9; e *= 0.9) nlin++;
        x = xs - 1e-3;
        while (fabs(x - xs) > 1e-9) { x = log_f(r, x); nneg++; }
        printf("r = 2.9: linear model %d steps, start below x* %d steps\n", nlin, nneg);
        CHECK(n == 132 && nlin == 132 && nneg == 132, "132 steps: linear model, from above and from below");
        /* Exercise 7.3: r_2 = 1 + sqrt6 from multiplier -1 */
        double r2 = 1 + sqrt(6.0);
        CHECK_CLOSE(r2 * r2 - 2 * r2 - 5, 0.0, 1e-14, "r_2 solves r^2 - 2r - 5 = 0");
        printf("r_2 = %.6f\n", r2);
        /* Section 7.1.2: the 2-cycle is born at r = 3, discriminant (r - 3)(r + 1) */
        CHECK((3.0 - 3) * (3.0 + 1) == 0.0, "2-cycle born at r = 3");
        /* Section 7.1.2 text: the 2-cycle is born with multiplier +1 = (-1)^2 */
        {
            double rb = 3.0, xb = (rb + 1) / (2 * rb);   /* x+ = x- = 2/3 at birth */
            double mub = (rb * (1 - 2 * xb)) * (rb * (1 - 2 * xb));
            printf("2-cycle multiplier at birth (r = 3): %.6f (4 + 2r - r^2 = %.6f)\n", mub, 4 + 2 * rb - rb * rb);
            CHECK_CLOSE(mub, 1.0, 1e-14, "2-cycle born with multiplier +1");
            CHECK_CLOSE(4 + 2 * rb - rb * rb, 1.0, 1e-14, "4 + 2r - r^2 = 1 at r = 3");
        }
        /* Exercise 7.4: superstable 3-cycle parameter */
        double R3c = superstable_newton_map(&LOGISTIC, 3.83, 3, NULL, NULL);
        printf("superstable 3-cycle: r = %.10f\n", R3c);
        CHECK_CLOSE(R3c, 3.8318740552, 1e-9, "superstable period-3 parameter");
        /* Exercise 7.18: tent map with slope 1.999 survives, lambda = ln 1.999 */
        double s = 1.999, y = 0.31415926, lam = 0;
        long N = 1000000;
        for (long i = 0; i < N; i++) {
            lam += log(s);
            y = s * fmin(y, 1 - y);
        }
        lam /= N;
        printf("slope-1.999 tent map: orbit alive after 1e6 steps (y = %.6f), lambda = %.6f\n", y, lam);
        CHECK(y > 0, "slope-1.999 tent orbit survives");
        CHECK_CLOSE(lam, log(1.999), 1e-9, "lambda = ln 1.999");
        /* Section 7.3.1: sine map R_1; Exercise 7.19: steps for 1e-16 to grow to 1 */
        printf("sine map R_1 = %.6f\n", ST.R[1]);
        CHECK_CLOSE(ST.R[1], 0.777734, 1e-6, "sine map R_1");
        printf("steps for 1e-16 to grow to 1 at lambda = ln 2: %.1f\n", log(1e16) / LN2);
        CHECK_CLOSE(log(1e16) / LN2, 53.15, 0.01, "53 steps");
        /* Exercise 7.6: g_n has roots at R_0..R_n */
        int cnt = 0;
        for (int k = 0; k <= 3; k++)
            if (fabs(orbit_g(&LOGISTIC, LT.R[k], 8, NULL)) < 1e-12) cnt++;
        CHECK(cnt == 4, "R_0..R_3 are all roots of g_3");
        /* Exercise 7.17: entropy-rate bridge, lambda(4)/ln2 = 1 bit */
        CHECK_CLOSE(lyap_map(&LOGISTIC, 4.0, 0.2, 1000000) / LN2, 1.0, 3e-3, "1 bit per step");
        /* Section 7.3.2: corrections delta_n - delta decay (irrelevant directions) */
        printf("delta_n - delta: n=6 %.1e, n=8 %.1e, n=10 %.1e\n",
               LT.delta[6] - DELTA, LT.delta[8] - DELTA, LT.delta[10] - DELTA);
        CHECK(fabs(LT.delta[10] - DELTA) < fabs(LT.delta[8] - DELTA), "delta_n converges");
        double q68 = (LT.delta[6] - DELTA) / (LT.delta[8] - DELTA), q810 = (LT.delta[8] - DELTA) / (LT.delta[10] - DELTA);
        printf("ratios per two doublings: %.1f, %.1f\n", q68, q810);
        CHECK(q68 > 15 && q68 < 30 && q810 > 15 && q810 < 30, "delta_n - delta shrinks ~20-25x per two doublings");
        printf("doublings gained by 11 more bits: ln 2048 / ln delta = %.2f\n", log(2048.0) / log(DELTA));
        CHECK_CLOSE(log(2048.0) / log(DELTA), 4.94, 0.01, "about five doublings");
        double a1 = -1 - sqrt(3.0), b1 = a1 / 2;
        printf("quadratic ansatz: alpha = -1 - sqrt3 = %.6f, b = alpha/2 = %.6f\n", a1, b1);
        CHECK_CLOSE(a1 * a1 + 2 * a1 - 2, 0.0, 1e-14, "alpha^2 + 2 alpha - 2 = 0");
        CHECK_CLOSE(a1 * (1 + b1), 1.0, 1e-14, "alpha (1 + b) = 1");
        printf("d_1 = (sqrt5 - 1)/4 = %.6f\n", (sqrt(5.0) - 1) / 4);
        CHECK_CLOSE(LT.d[1], (sqrt(5.0) - 1) / 4, 1e-15, "d_1 closed form");
    }

    {
        /* Exercise 7.1: escaping interval at r = 4.1 */
        double w = 0.5 * sqrt(1 - 4 / 4.1);
        printf("r = 4.1 escape interval: (%.4f, %.4f)\n", 0.5 - w, 0.5 + w);
        CHECK_CLOSE(log_f(4.1, 0.5 - w), 1.0, 1e-14, "escape interval endpoint maps to 1");
        CHECK_CLOSE(0.5 - w, 0.4219, 1e-4, "left end 0.4219");
        /* Section 7.1.2: factorization of f^2(x) - x */
        double r = 3.3, x = 0.37;
        double lhs = log_f(r, log_f(r, x)) - x;
        double rhs = -x * (r * x - r + 1) * (r * r * x * x - r * (r + 1) * x + r + 1);
        CHECK_CLOSE(lhs, rhs, 1e-14, "f^2(x) - x factorization");
        /* Example 7.8 text: delta_3 within 0.25% */
        printf("delta_3 relative error: %.2f%%\n", 100 * (LT.delta[3] - DELTA) / DELTA);
        CHECK_CLOSE(100 * (LT.delta[3] - DELTA) / DELTA, 0.25, 0.01, "0.25 percent");
        /* Example 7.10 text: first step relative to spacing */
        printf("first Newton step / (R_4 - R_3) = %.2f%%\n", 100 * 4.403e-5 / (LT.R[4] - LT.R[3]));
        CHECK_CLOSE(100 * 4.403e-5 / (LT.R[4] - LT.R[3]), 0.37, 0.01, "0.4 percent of the spacing");
        CHECK(LT.R[4] - LT.R[3] > 0.0115 && LT.R[4] - LT.R[3] < 0.0125, "spacing 0.012");
        /* Example 7.14: alpha_1 is within 6 percent of alpha */
        CHECK_CLOSE(LT.alpha[1] / ALPHA, 1.061, 1e-3, "alpha_1 within 6 percent");
        /* Exercise 7.10: delta_2 differs by about 15 percent between maps */
        CHECK_CLOSE((LT.delta[2] - ST.delta[2]) / LT.delta[2], 0.14, 0.01, "delta_2 differs by ~15 percent");
        /* Exercise 7.13: the two-term ansatz is 9 percent off */
        CHECK_CLOSE((-1 - sqrt(3.0)) / ALPHA, 1.0916, 1e-3, "two-term ansatz 9 percent off");
        /* Example 7.23 text: interior bins 6-9 percent */
        double pmin = (2 / M_PI) * (asin(sqrt(0.5)) - asin(sqrt(0.4)));
        printf("smallest bin probability: %.4f\n", pmin);
        CHECK_CLOSE(pmin, 0.0641, 1e-4, "middle bins 6.4 percent");
        /* Example 7.21 text */
        CHECK_CLOSE(log(2 * LT.R[3] * 2.220446e-16), -34.1, 0.05, "log of the near-zero factor");
        /* Examples 7.11-7.13 text */
        CHECK(LT.delta[4] < DELTA, "delta_4 lies below the limit");
        CHECK(fabs(LT.delta[12] - DELTA) < 2e-6, "delta_12 good to the 6th decimal");
        /* Exercise 7.15: bias of the 3-cycle average */
        printf("3-cycle bias over 200000 steps: %.1e\n",
               lyap_map(&LOGISTIC, 3.835, 0.31415926, 200000) - lyap_map(&LOGISTIC, 3.835, 0.31415926, 200001));
        CHECK_CLOSE(lyap_map(&LOGISTIC, 3.835, 0.31415926, 200000) - lyap_map(&LOGISTIC, 3.835, 0.31415926, 200001),
                    -8e-6, 1e-6, "bias -8e-6");
    }

    return book_finish(7);
}
