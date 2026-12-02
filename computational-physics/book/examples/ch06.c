/* ============================================================================
 * ch06.c - worked examples for Chapter 6, "Coupled Nonlinear Systems".
 *
 * Every number quoted in book/06-coupled-systems.md is printed here and
 * checked against an independent value: an analytic result, a second
 * method, a conservation law or a known constant.
 *
 * The examples share two small interfaces (as in theory_examples.c):
 *   System     - a vector field y' = f(y), optionally separable H = T(p) + U(q)
 *   Integrator - one step of size h of some method for a System
 * The course's own Chapter 6 demo (demo_coupled_nonlinear in main.c) is
 * included and run in Example 6.20.
 * ========================================================================== */
#define main course_main
#include "../../main.c"
#undef main

#include "book_check.h"

#define MAXDIM 8

/* ---------------------------------------------------------------------------
 * Interfaces
 * ------------------------------------------------------------------------- */
typedef struct System System;
struct System {
    const char *name;
    int dim;                                                   /* length of y */
    void (*rhs)(const System *, const double *y, double *dy);
    void (*dTdp)(const System *, const double *p, double *out); /* NULL unless separable */
    void (*dUdq)(const System *, const double *q, double *out);
    double (*invariant)(const System *, const double *y);      /* NULL if none */
    double mu;                                                 /* parameter */
};

typedef struct Integrator Integrator;
struct Integrator {
    const char *name;
    void (*step)(const Integrator *, const System *, double *y, double h);
};

/* Hamiltonian vector field of a separable H = T(p) + U(q), y = (q, p). */
static void separable_rhs(const System *s, const double *y, double *dy)
{
    int n = s->dim / 2;
    s->dTdp(s, y + n, dy);
    s->dUdq(s, y, dy + n);
    for (int i = 0; i < n; i++) dy[n + i] = -dy[n + i];
}

static void euler_step(const Integrator *self, const System *s, double *y, double h)
{
    (void)self;
    double k[MAXDIM];
    s->rhs(s, y, k);
    for (int i = 0; i < s->dim; i++) y[i] += h * k[i];
}

static void rk4_step(const Integrator *self, const System *s, double *y, double h)
{
    (void)self;
    double k1[MAXDIM], k2[MAXDIM], k3[MAXDIM], k4[MAXDIM], t[MAXDIM];
    int n = s->dim;
    s->rhs(s, y, k1);
    for (int i = 0; i < n; i++) t[i] = y[i] + h / 2 * k1[i];
    s->rhs(s, t, k2);
    for (int i = 0; i < n; i++) t[i] = y[i] + h / 2 * k2[i];
    s->rhs(s, t, k3);
    for (int i = 0; i < n; i++) t[i] = y[i] + h * k3[i];
    s->rhs(s, t, k4);
    for (int i = 0; i < n; i++) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
}

/* Leapfrog (velocity Verlet): kick h/2 with U, drift h with T, kick h/2. */
static void leapfrog_step(const Integrator *self, const System *s, double *y, double h)
{
    (void)self;
    int n = s->dim / 2;
    double f[MAXDIM];
    s->dUdq(s, y, f);
    for (int i = 0; i < n; i++) y[n + i] -= h / 2 * f[i];
    s->dTdp(s, y + n, f);
    for (int i = 0; i < n; i++) y[i] += h * f[i];
    s->dUdq(s, y, f);
    for (int i = 0; i < n; i++) y[n + i] -= h / 2 * f[i];
}

static const Integrator EULER    = { "explicit Euler", euler_step };
static const Integrator RK4      = { "RK4", rk4_step };
static const Integrator LEAPFROG = { "leapfrog", leapfrog_step };

static void integrate(const Integrator *m, const System *s, double *y, double h, long n)
{
    for (long i = 0; i < n; i++) m->step(m, s, y, h);
}

/* ---------------------------------------------------------------------------
 * Systems
 * ------------------------------------------------------------------------- */
/* Lotka-Volterra in the original variables y = (x, y): x' = x - xy, y' = xy - y. */
static void lvxy_rhs(const System *s, const double *y, double *dy)
{
    (void)s;
    dy[0] = y[0] - y[0] * y[1];
    dy[1] = y[0] * y[1] - y[1];
}
static double lvxy_V(const System *s, const double *y)
{
    (void)s;
    return y[0] - log(y[0]) + y[1] - log(y[1]);
}
static const System LV_XY = { "Lotka-Volterra (x, y)", 2, lvxy_rhs, NULL, NULL, lvxy_V, 0 };

/* Lotka-Volterra in canonical variables q = ln y, p = ln x:
 * H = T(p) + U(q),  T = e^p - p,  U = e^q - q. */
static void lv_dT(const System *s, const double *p, double *o) { (void)s; o[0] = exp(p[0]) - 1; }
static void lv_dU(const System *s, const double *q, double *o) { (void)s; o[0] = exp(q[0]) - 1; }
static double lv_H(const System *s, const double *y)
{
    (void)s;
    return exp(y[0]) - y[0] + exp(y[1]) - y[1];
}
static const System LV_QP = { "Lotka-Volterra (q, p)", 2, separable_rhs, lv_dT, lv_dU, lv_H, 0 };

/* LV in (x, y) plus two tangent vectors: y = (x, y, a1, b1, a2, b2). */
static void lvxy_var_rhs(const System *s, const double *y, double *dy)
{
    lvxy_rhs(s, y, dy);
    for (int j = 0; j < 2; j++) {
        const double *v = y + 2 + 2 * j;
        double *dv = dy + 2 + 2 * j;
        dv[0] = (1 - y[1]) * v[0] - y[0] * v[1];
        dv[1] = y[1] * v[0] + (y[0] - 1) * v[1];
    }
}
static const System LV_XY_VAR = { "LV (x, y) + tangent", 6, lvxy_var_rhs, NULL, NULL, NULL, 0 };

/* LV in (q, p) plus two tangent vectors. Jacobian [[0, e^p], [-e^q, 0]]. */
static void lvqp_var_rhs(const System *s, const double *y, double *dy)
{
    separable_rhs(&LV_QP, y, dy);
    (void)s;
    for (int j = 0; j < 2; j++) {
        const double *v = y + 2 + 2 * j;
        double *dv = dy + 2 + 2 * j;
        dv[0] = exp(y[1]) * v[1];
        dv[1] = -exp(y[0]) * v[0];
    }
}
static const System LV_QP_VAR = { "LV (q, p) + tangent", 6, lvqp_var_rhs, NULL, NULL, NULL, 0 };

/* Van der Pol x'' = mu (1 - x^2) x' - x, y = (x, v). */
static void vdp_rhs(const System *s, const double *y, double *dy)
{
    dy[0] = y[1];
    dy[1] = s->mu * (1 - y[0] * y[0]) * y[1] - y[0];
}

/* Van der Pol plus two tangent vectors and the running integral of the
 * divergence mu (1 - x^2): y = (x, v, a1, b1, a2, b2, D). */
static void vdp_var_rhs(const System *s, const double *y, double *dy)
{
    double mu = s->mu, x = y[0], v = y[1];
    vdp_rhs(s, y, dy);
    for (int j = 0; j < 2; j++) {
        const double *w = y + 2 + 2 * j;
        double *dw = dy + 2 + 2 * j;
        dw[0] = w[1];
        dw[1] = (-2 * mu * x * v - 1) * w[0] + mu * (1 - x * x) * w[1];
    }
    dy[6] = mu * (1 - x * x);
}

/* Rayleigh's oscillator x'' + x = mu (x' - x'^3 / 3) (Exercise answer). */
static void rayleigh_rhs(const System *s, const double *y, double *dy)
{
    dy[0] = y[1];
    dy[1] = s->mu * (y[1] - y[1] * y[1] * y[1] / 3) - y[0];
}

/* Harmonic oscillator x'' = -x, y = (x, v). */
static void ho_rhs(const System *s, const double *y, double *dy)
{
    (void)s;
    dy[0] = y[1];
    dy[1] = -y[0];
}
static const System HO = { "harmonic oscillator", 2, ho_rhs, NULL, NULL, NULL, 0 };

/* ---------------------------------------------------------------------------
 * Tools
 * ------------------------------------------------------------------------- */
/* Average time between upward crossings of y[idx] through `level`, after a
 * transient t_skip; the crossing times are found by linear interpolation
 * between steps. Also returns max |y[idx] - level| seen while measuring. */
static double measure_period(const Integrator *m, const System *s, double *y, double h,
                             double t_skip, int ncyc, int idx, double level, double *amp)
{
    integrate(m, s, y, h, lround(t_skip / h));
    double t = 0, t_first = -1, t_last = 0, prev = y[idx] - level;
    int crossings = 0;
    *amp = 0;
    while (crossings <= ncyc) {
        m->step(m, s, y, h);
        t += h;
        double cur = y[idx] - level;
        if (crossings > 0) *amp = fmax(*amp, fabs(cur));
        if (prev < 0 && cur >= 0) {
            double tc = t - h * cur / (cur - prev);
            if (crossings == 0) t_first = tc;
            t_last = tc;
            crossings++;
        }
        prev = cur;
    }
    return (t_last - t_first) / ncyc;
}

/* Eigenvalues of a real 2x2 matrix from trace and determinant. */
typedef struct { double re1, im1, re2, im2; } Eig2;
static Eig2 eig2(double a, double b, double c, double d)
{
    double tr = a + d, det = a * d - b * c, disc = tr * tr / 4 - det;
    Eig2 e;
    if (disc >= 0) {
        e.re1 = tr / 2 + sqrt(disc); e.re2 = tr / 2 - sqrt(disc);
        e.im1 = e.im2 = 0;
    } else {
        e.re1 = e.re2 = tr / 2;
        e.im1 = sqrt(-disc); e.im2 = -sqrt(-disc);
    }
    return e;
}

/* Jacobian of a 2D system by central differences. */
static void jacobian_fd(const System *s, const double *y, double J[2][2])
{
    const double eps = 1e-6;
    for (int j = 0; j < 2; j++) {
        double yp[2] = { y[0], y[1] }, ym[2] = { y[0], y[1] }, fp[2], fm[2];
        yp[j] += eps; ym[j] -= eps;
        s->rhs(s, yp, fp); s->rhs(s, ym, fm);
        for (int i = 0; i < 2; i++) J[i][j] = (fp[i] - fm[i]) / (2 * eps);
    }
}

/* Newton for x - ln x = c on the branch containing the guess. */
static double solve_xlnx(double c, double x)
{
    for (int i = 0; i < 60; i++) x -= (x - log(x) - c) / (1 - 1 / x);
    return x;
}

/* Airy function Ai(z) by its Maclaurin series (fine for |z| < 5). */
static double airy_ai(double z)
{
    const double c1 = 0.355028053887817239, c2 = 0.258819403792806798;
    double f = 1, g = z, tf = 1, tg = z;
    for (int k = 1; k < 60; k++) {
        tf *= z * z * z / ((3.0 * k - 1) * (3.0 * k));
        tg *= z * z * z / ((3.0 * k) * (3.0 * k + 1));
        f += tf; g += tg;
    }
    return c1 * f - c2 * g;
}

/* LV energy E = H - 2 of the orbit through (x, y) = (x0, 1). */
static double lv_energy_x0(double x0) { return x0 - log(x0) - 1; }

/* LV period of the orbit through (x0, 1), RK4 h = 1e-3, 5 cycles. */
static double lv_period(double x0)
{
    double amp, y[2] = { 0.0, log(x0) };
    return measure_period(&RK4, &LV_QP, y, 0.001, 0, 5, 1, 0.0, &amp);
}

/* Leapfrog shadow Hamiltonian for separable H (kick-drift-kick):
 * H~ = H - h^2/24 U'^2 T'' + h^2/12 T'^2 U'' + O(h^4). */
static double lv_shadow(const double *y, double h)
{
    double q = y[0], p = y[1];
    double Uq = exp(q) - 1, Uqq = exp(q), Tp = exp(p) - 1, Tpp = exp(p);
    return lv_H(&LV_QP, y) - h * h / 24 * Uq * Uq * Tpp + h * h / 12 * Tp * Tp * Uqq;
}

/* Max |invariant error| of leapfrog or RK4 on LV over t in [0, 200]
 * and [1800, 2000], starting from (x, y) = (2, 1). With shadow != 0
 * the leapfrog error is measured on H~ instead of H. */
static void lv_long_run(const Integrator *m, double h, int shadow, double *early, double *late)
{
    double y[2] = { 0.0, log(2.0) };
    double H0 = shadow ? lv_shadow(y, h) : lv_H(&LV_QP, y);
    long n = lround(2000 / h);
    *early = *late = 0;
    for (long i = 0; i < n; i++) {
        m->step(m, &LV_QP, y, h);
        double d = fabs((shadow ? lv_shadow(y, h) : lv_H(&LV_QP, y)) - H0);
        if (i < n / 10) *early = fmax(*early, d);
        if (i >= n - n / 10) *late = fmax(*late, d);
    }
}

/* Van der Pol limit cycle: state on the cycle at an upward zero crossing of
 * x (refined by a fractional RK4 step), and the period. */
static double vdp_cycle_point(double mu, double h, double t_skip, double *y0)
{
    System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
    double y[2] = { 0.5, 0.0 }, amp;
    integrate(&RK4, &s, y, h, lround(t_skip / h));
    double yt[2] = { y[0], y[1] };
    double T = measure_period(&RK4, &s, yt, h, 0, 4, 0, 0.0, &amp);
    /* step to just before an upward crossing, then land on x = 0 by Newton
     * on the step length (x' = v > 0 there). */
    for (;;) {
        double prev[2] = { y[0], y[1] };
        RK4.step(&RK4, &s, y, h);
        if (prev[0] < 0 && y[0] >= 0) {
            double tau = 0;
            for (int it = 0; it < 30; it++) {
                double z[2] = { prev[0], prev[1] };
                if (tau > 0) RK4.step(&RK4, &s, z, tau);
                tau -= z[0] / z[1];
            }
            y[0] = prev[0]; y[1] = prev[1];
            RK4.step(&RK4, &s, y, tau);
            break;
        }
    }
    y0[0] = y[0]; y0[1] = y[1];
    return T;
}

/* Integrate VdP + tangent vectors for one period T from y0; returns the
 * monodromy matrix M (column j = image of e_j) and the divergence integral. */
static void vdp_monodromy(double mu, const double *y0, double T, double M[2][2],
                          double *divint, double *ret)
{
    System s = { "VdP + tangent", 7, vdp_var_rhs, NULL, NULL, NULL, mu };
    long n = 200000;
    double h = T / n;
    double y[7] = { y0[0], y0[1], 1, 0, 0, 1, 0 };
    integrate(&RK4, &s, y, h, n);
    M[0][0] = y[2]; M[1][0] = y[3]; M[0][1] = y[4]; M[1][1] = y[5];
    *divint = y[6];
    *ret = hypot(y[0] - y0[0], y[1] - y0[1]);
}

/* ===========================================================================
 * Sub chapter 6.1 - phase-plane analysis
 * ========================================================================= */
static void examples_6_1(void)
{
    /* ---- Example 6.1 ---- */
    example("6.1", "Fixed points of Lotka-Volterra");
    {
        const double pts[2][2] = { { 1, 1 }, { 0, 0 } };
        for (int k = 0; k < 2; k++) {
            double J[2][2];
            jacobian_fd(&LV_XY, pts[k], J);
            double tr = J[0][0] + J[1][1], det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
            Eig2 e = eig2(J[0][0], J[0][1], J[1][0], J[1][1]);
            printf("(x, y) = (%.0f, %.0f): J = [[%g, %g], [%g, %g]], trace %.1f, det %.1f, ",
                   pts[k][0], pts[k][1], round(J[0][0]) + 0.0, round(J[0][1]) + 0.0,
                   round(J[1][0]) + 0.0, round(J[1][1]) + 0.0, fabs(tr), det);
            if (e.im1 != 0) printf("eigenvalues +-%.4f i\n", e.im1);
            else printf("eigenvalues %+.4f, %+.4f\n", e.re1, e.re2);
            for (int i = 0; i < 2; i++)
                for (int j = 0; j < 2; j++)
                    CHECK_CLOSE(J[i][j], round(J[i][j]), 1e-9, "Jacobian entries are integers");
            if (k == 0) {
                CHECK_CLOSE(J[0][0], 0, 1e-9, "J11 at (1,1)");
                CHECK_CLOSE(J[0][1], -1, 1e-9, "J12 at (1,1) = -x");
                CHECK_CLOSE(J[1][0], 1, 1e-9, "J21 at (1,1) = y");
                CHECK_CLOSE(J[1][1], 0, 1e-9, "J22 at (1,1)");
                CHECK_CLOSE(e.im1, 1, 1e-9, "eigenvalues +-i at (1,1)");
                CHECK_CLOSE(e.re1, 0, 1e-9, "center: real part 0");
            } else {
                CHECK_CLOSE(det, -1, 1e-9, "saddle at origin: det -1");
                CHECK_CLOSE(e.re1, 1, 1e-9, "unstable eigenvalue +1");
                CHECK_CLOSE(e.re2, -1, 1e-9, "stable eigenvalue -1");
            }
        }
        printf("linear period at (1, 1): 2 pi / 1 = %.6f\n", 2 * M_PI);
        CHECK_CLOSE(2 * M_PI, 6.283185, 1e-6, "2 pi");
    }

    /* ---- Example 6.2 ---- */
    example("6.2", "The Van der Pol origin is a repeller");
    {
        double mu = 0.1;
        Eig2 e = eig2(0, 1, -1, mu);
        printf("mu = 0.1: eigenvalues %.6f +- %.6fi  (mu/2 = 0.05, sqrt(1 - mu^2/4) = %.6f)\n",
               e.re1, e.im1, sqrt(1 - mu * mu / 4));
        CHECK_CLOSE(e.re1, mu / 2, 1e-12, "real part mu/2");
        CHECK_CLOSE(e.im1, sqrt(1 - mu * mu / 4), 1e-12, "imaginary part");
        /* growth rate from successive maxima of x, starting at x = 0.01 */
        System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
        double y[2] = { 0.01, 0.0 }, h = 1e-3, t = 0, prevv = 0;
        double tmax[8], xmax[8];
        int nm = 0;
        while (nm < 6) {
            double x0 = y[0];
            RK4.step(&RK4, &s, y, h);
            t += h;
            if (prevv > 0 && y[1] <= 0) { tmax[nm] = t; xmax[nm] = fmax(x0, y[0]); nm++; }
            prevv = y[1];
        }
        double rate = log(xmax[5] / xmax[0]) / (tmax[5] - tmax[0]);
        double Td = (tmax[5] - tmax[0]) / 5;
        printf("RK4 from x = 0.01: maxima grow at rate %.4f per unit time, spacing %.3f\n",
               rate, Td);
        printf("linear theory: rate %.4f, damped period 2 pi / %.6f = %.3f\n",
               mu / 2, e.im1, 2 * M_PI / e.im1);
        CHECK_CLOSE(rate, mu / 2, 2e-3, "growth rate of small oscillations is mu/2");
        CHECK_CLOSE(Td, 2 * M_PI / e.im1, 2e-3, "spacing of maxima is 2 pi / Im(lambda)");
        Eig2 e3 = eig2(0, 1, -1, 3.0);
        printf("mu = 3:   eigenvalues %.6f and %.6f (unstable node)\n", e3.re1, e3.re2);
        CHECK_CLOSE(e3.re1, (3 + sqrt(5.0)) / 2, 1e-12, "node eigenvalue (3+sqrt5)/2");
        CHECK_CLOSE(e3.re2, (3 - sqrt(5.0)) / 2, 1e-12, "node eigenvalue (3-sqrt5)/2");
    }

    /* ---- Example 6.3 ---- */
    example("6.3", "The Lotka-Volterra invariant");
    {
        uint64_t save = g_rng;
        g_rng = 2024;
        double worst = 0;
        for (int i = 0; i < 1000; i++) {
            double z[2] = { 0.05 + 5 * rng_uniform(), 0.05 + 5 * rng_uniform() }, f[2];
            lvxy_rhs(&LV_XY, z, f);
            double dV = (1 - 1 / z[0]) * f[0] + (1 - 1 / z[1]) * f[1];
            worst = fmax(worst, fabs(dV) / (fabs(f[0]) + fabs(f[1]) + 1e-300));
        }
        g_rng = save;
        printf("grad V . f at 1000 random points: max relative size %.1e\n", worst);
        CHECK(worst < 1e-14, "V is a first integral: grad V . f = 0");
        double V0 = 3 - log(2.0);
        double xlo = solve_xlnx(V0 - 1, 0.3), xhi = solve_xlnx(V0 - 1, 2.5);
        printf("orbit through (2, 1): V0 = 3 - ln 2 = %.6f\n", V0);
        printf("turning points from x - ln x = V0 - 1: x = %.6f and x = %.6f\n", xlo, xhi);
        double y[2] = { 2.0, 1.0 }, xmin = 2, xmax = 2, ymin = 1, ymax = 1;
        for (long i = 0; i < 40000; i++) {
            RK4.step(&RK4, &LV_XY, y, 1e-3);
            xmin = fmin(xmin, y[0]); xmax = fmax(xmax, y[0]);
            ymin = fmin(ymin, y[1]); ymax = fmax(ymax, y[1]);
        }
        printf("RK4, h = 1e-3, t = 40: x in [%.6f, %.6f], y in [%.6f, %.6f]\n",
               xmin, xmax, ymin, ymax);
        CHECK_CLOSE(xlo, 0.406375, 1e-6, "lower turning point");
        CHECK_CLOSE(xhi, 2.0, 1e-12, "upper turning point is the start");
        CHECK_CLOSE(xmin, xlo, 2e-6, "simulated x_min matches the level set");
        CHECK_CLOSE(xmax, 2.0, 1e-9, "simulated x_max");
        CHECK_CLOSE(ymin, xlo, 2e-6, "y has the same range (symmetry of V)");
        CHECK_CLOSE(ymax, xhi, 2e-6, "y_max");
    }

    /* ---- Example 6.4 ---- */
    example("6.4", "Phase-space area in two coordinate systems");
    {
        double y[6] = { 2.0, 1.0, 1, 0, 0, 1 }, h = 1e-3, t = 3.0;
        integrate(&RK4, &LV_XY_VAR, y, h, lround(t / h));
        double detxy = y[2] * y[5] - y[4] * y[3];
        double pred = y[0] * y[1] / (2.0 * 1.0);
        double z[6] = { 0.0, log(2.0), 1, 0, 0, 1 };
        integrate(&RK4, &LV_QP_VAR, z, h, lround(t / h));
        double detqp = z[2] * z[5] - z[4] * z[3];
        printf("flow map over t = 3 from (x, y) = (2, 1); now at (%.6f, %.6f)\n", y[0], y[1]);
        printf("det D Phi in (x, y): %.10f   x(t) y(t) / (x0 y0) = %.10f\n", detxy, pred);
        printf("det D Phi in (q, p): %.10f\n", detqp);
        CHECK_CLOSE(detxy, pred, 1e-10, "(x,y) area changes by the factor xy/(x0 y0)");
        CHECK_CLOSE(detqp, 1.0, 1e-10, "(q,p) flow is area preserving");
        CHECK_CLOSE(detxy, 0.18, 0.005, "area shrinks to 18%%");
    }
}

/* ===========================================================================
 * Sub chapter 6.2 - Lotka-Volterra as a Hamiltonian system
 * ========================================================================= */
static void examples_6_2(void)
{
    /* ---- Example 6.5 ---- */
    example("6.5", "The same flow in two sets of variables");
    {
        double X = 2.0, Y = 0.5, fxy[2], fqp[2];
        double xy[2] = { X, Y }, qp[2] = { log(Y), log(X) };
        lvxy_rhs(&LV_XY, xy, fxy);
        separable_rhs(&LV_QP, qp, fqp);
        printf("at (x, y) = (2, 0.5): x'/x = %.6f, y'/y = %.6f\n", fxy[0] / X, fxy[1] / Y);
        printf("at (q, p) = (ln 0.5, ln 2): p' = %.6f, q' = %.6f\n", fqp[1], fqp[0]);
        printf("V(x, y) = %.12f   H(q, p) = %.12f\n", lvxy_V(&LV_XY, xy), lv_H(&LV_QP, qp));
        CHECK_CLOSE(fqp[1], fxy[0] / X, 1e-15, "p' = x'/x");
        CHECK_CLOSE(fqp[0], fxy[1] / Y, 1e-15, "q' = y'/y");
        CHECK_CLOSE(fqp[1], 0.5, 1e-15, "p' = 1 - y");
        CHECK_CLOSE(fqp[0], 1.0, 1e-15, "q' = x - 1");
        CHECK_CLOSE(lv_H(&LV_QP, qp), lvxy_V(&LV_XY, xy), 1e-14, "H = V");
    }

    /* ---- Example 6.6 ---- */
    example("6.6", "Explicit Euler loses positivity, leapfrog cannot");
    {
        double h = 0.1, y[2] = { 2.0, 1.0 };
        double V0 = lvxy_V(&LV_XY, y);
        long n = 0;
        double ymax_seen = 1;
        while (y[0] > 0 && y[1] > 0 && n < 100000) {
            if (y[1] > 1 + 1 / h) break;
            EULER.step(&EULER, &LV_XY, y, h);
            ymax_seen = fmax(ymax_seen, y[1]);
            n++;
        }
        double ybad = y[1];
        double Vbad = lvxy_V(&LV_XY, y);
        EULER.step(&EULER, &LV_XY, y, h);
        n++;
        printf("explicit Euler, h = 0.1, from (2, 1): after %ld steps V has grown\n", n - 1);
        printf("  from %.4f to %.2f and y = %.3f > 1 + 1/h = 11; step %ld gives x = %.4f\n",
               V0, Vbad, ybad, n, y[0]);
        CHECK(ybad > 11 && y[0] < 0, "Euler step with y > 1 + 1/h makes x negative");
        CHECK(n - 1 == 560, "first y > 11 after step %ld", n - 1);
        CHECK(Vbad > 10 * V0, "Euler pumps the invariant up");
        double z[2] = { 0.0, log(2.0) }, minx = 2, H0 = lv_H(&LV_QP, z), dH = 0;
        for (long i = 0; i < 1000000; i++) {
            LEAPFROG.step(&LEAPFROG, &LV_QP, z, h);
            minx = fmin(minx, exp(z[1]));
            dH = fmax(dH, fabs(lv_H(&LV_QP, z) - H0));
        }
        printf("leapfrog in (q, p), h = 0.1, 10^6 steps: min x = %.6f, max |H - H0| = %.2e\n",
               minx, dH);
        CHECK_CLOSE(minx, 0.406376, 1e-3 * 0.406376 / 1.0, "leapfrog min x within 0.1%% of 0.406376");
        CHECK(dH < 1.3e-3, "leapfrog invariant error bounded");
    }

    /* ---- Example 6.7 ---- */
    example("6.7", "Small cycles have period 2 pi");
    {
        double T = lv_period(1.001), E = lv_energy_x0(1.001);
        printf("x0 = 1.001: E = H - 2 = %.4e, measured T = %.8f\n", E, T);
        printf("2 pi = %.8f, T - 2 pi = %.2e, 2 pi E / 6 = %.2e\n",
               2 * M_PI, T - 2 * M_PI, 2 * M_PI * E / 6);
        CHECK_CLOSE(T, 2 * M_PI, 1e-6, "small-amplitude LV period is 2 pi");
        CHECK_CLOSE(T - 2 * M_PI, 2 * M_PI * E / 6, 2e-9, "offset is the amplitude correction");
        CHECK_CLOSE(T, 6.28318583, 1e-8, "matches THEORY.md's 6.28318583");
    }

    /* ---- Example 6.8 ---- */
    example("6.8", "The period grows with the energy");
    {
        const double x0s[5] = { 1.1, 1.25, 1.5, 2.0, 3.0 };
        printf("   x0      E = H - 2    T (RK4)     2 pi (1 + E/6)   (T/2pi - 1)/E\n");
        double ratio0 = 0, T2 = 0;
        for (int i = 0; i < 5; i++) {
            double E = lv_energy_x0(x0s[i]), T = lv_period(x0s[i]);
            double ratio = (T / (2 * M_PI) - 1) / E;
            printf("  %4.2f   %.6f   %.6f   %.6f         %.4f\n",
                   x0s[i], E, T, 2 * M_PI * (1 + E / 6), ratio);
            if (i == 0) ratio0 = ratio;
            if (i == 3) T2 = T;
        }
        CHECK_CLOSE(ratio0, 1.0 / 6, 1.5e-3, "(T/2pi - 1)/E -> 1/6 as E -> 0");
        CHECK_CLOSE(T2, 6.608483, 1e-6, "x0 = 2 period matches THEORY.md");
        /* second method: T = dA/dE, area by the shoelace formula */
        double A[2], Es[2], xs[2] = { 1.995, 2.005 };
        for (int k = 0; k < 2; k++) {
            double y[2] = { 0.0, log(xs[k]) }, a = 0;
            double Tk = lv_period(xs[k]);
            long n = 20000;
            double hh = Tk / n;
            for (long i = 0; i < n; i++) {
                double q0 = y[0], p0 = y[1];
                RK4.step(&RK4, &LV_QP, y, hh);
                a += 0.5 * (q0 * y[1] - y[0] * p0);
            }
            A[k] = fabs(a);
            Es[k] = lv_energy_x0(xs[k]);
        }
        double dAdE = (A[1] - A[0]) / (Es[1] - Es[0]);
        printf("x0 = 2: dA/dE from enclosed areas = %.6f\n", dAdE);
        CHECK_CLOSE(dAdE, T2, 5e-6, "T = dA/dE");
        CHECK_CLOSE(T2 / (2 * M_PI), 1.05, 0.005, "x0 = 2 period about 5% above 2 pi");
    }

    /* ---- Example 6.9 ---- */
    example("6.9", "Invariant error over a long run, equal work");
    {
        double fV, lV, fR, lR;
        lv_long_run(&LEAPFROG, 0.05, 0, &fV, &lV);
        lv_long_run(&RK4, 0.2, 0, &fR, &lR);
        printf("max |H - H0|, t = 0-200 vs 1800-2000, from (x, y) = (2, 1):\n");
        printf("  leapfrog h = 0.05: %.2e -> %.2e   (late/early %.2f)\n", fV, lV, lV / fV);
        printf("  RK4      h = 0.2:  %.2e -> %.2e   (late/early %.2f)\n", fR, lR, lR / fR);
        CHECK(lV / fV < 1.5, "leapfrog error bounded");
        CHECK(lR / fR > 5, "RK4 error grows secularly");
        CHECK_CLOSE(fV, 3.17e-4, 0.005e-4, "leapfrog early error 3.17e-4");
        CHECK_CLOSE(fR, 6.46e-4, 0.005e-4, "RK4 early error 6.46e-4");
        CHECK_CLOSE(lR, 6.20e-3, 0.005e-3, "RK4 late error 6.20e-3");
    }

    /* ---- Example 6.10 ---- */
    example("6.10", "Leapfrog's shadow Hamiltonian");
    {
        double e1, l1, e2, l2, s1, sl1, s2, sl2;
        lv_long_run(&LEAPFROG, 0.05, 0, &e1, &l1);
        lv_long_run(&LEAPFROG, 0.1, 0, &e2, &l2);
        lv_long_run(&LEAPFROG, 0.05, 1, &s1, &sl1);
        lv_long_run(&LEAPFROG, 0.1, 1, &s2, &sl2);
        double m1 = fmax(e1, l1), m2 = fmax(e2, l2), n1 = fmax(s1, sl1), n2 = fmax(s2, sl2);
        printf("leapfrog, t = 0-2000     max |H - H0|   max |H~ - H~0|\n");
        printf("  h = 0.1                %.3e      %.3e\n", m2, n2);
        printf("  h = 0.05               %.3e      %.3e\n", m1, n1);
        printf("  ratio                  %.2f          %.2f\n", m2 / m1, n2 / n1);
        CHECK_CLOSE(m2 / m1, 4, 0.1, "H error is O(h^2)");
        CHECK_CLOSE(n2 / n1, 16, 1.5, "shadow error is O(h^4)");
        CHECK(n1 < m1 / 1000, "shadow H conserved a thousand times better than H");
        /* RK4 drift grows linearly in t */
        double y[2] = { 0.0, log(2.0) }, H0 = lv_H(&LV_QP, y), d[3];
        const double tt[3] = { 500, 1000, 2000 };
        double t = 0;
        for (int k = 0; k < 3; k++) {
            while (t < tt[k] - 1e-9) { RK4.step(&RK4, &LV_QP, y, 0.2); t += 0.2; }
            d[k] = lv_H(&LV_QP, y) - H0;
        }
        printf("RK4 h = 0.2: H - H0 = %.3e, %.3e, %.3e at t = 500, 1000, 2000\n",
               d[0], d[1], d[2]);
        CHECK(d[0] < 0 && d[1] < 0 && d[2] < 0, "RK4 drift has one sign (dissipative)");
        CHECK_CLOSE(d[2] / d[1], 2, 0.1, "drift doubles when t doubles");
        CHECK_CLOSE(d[1] / d[0], 2, 0.1, "drift linear in t");
    }
}

/* ===========================================================================
 * Sub chapter 6.3 - Van der Pol
 * ========================================================================= */
static double vdp_amplitude(double mu, double x0, double h, double tend, double tmeas)
{
    System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
    double y[2] = { x0, 0.0 }, amp = 0;
    long n = lround(tend / h), m = lround((tend - tmeas) / h);
    for (long i = 0; i < n; i++) {
        RK4.step(&RK4, &s, y, h);
        if (i > m) amp = fmax(amp, fabs(y[0]));
    }
    return amp;
}

static void examples_6_3(void)
{
    /* ---- Example 6.11 ---- */
    example("6.11", "One cycle attracts everything");
    {
        const double x0s[4] = { 0.01, 0.5, 3.0, 6.0 };
        double a[4], ref = vdp_amplitude(2.0, 0.5, 5e-4, 100, 20);
        printf("mu = 2, RK4 h = 1e-3, max |x| over t = 80-100:\n");
        for (int i = 0; i < 4; i++) {
            a[i] = vdp_amplitude(2.0, x0s[i], 1e-3, 100, 20);
            printf("  x0 = %4.2f -> amplitude %.6f\n", x0s[i], a[i]);
        }
        printf("  (h = 5e-4 check: %.6f)\n", ref);
        for (int i = 0; i < 4; i++) CHECK_CLOSE(a[i], ref, 2e-6, "same limit cycle from every start");
        CHECK_CLOSE(ref, 2.0199, 5e-5, "amplitude at mu = 2 (literature 2.0199)");
    }

    /* ---- Example 6.12 ---- */
    example("6.12", "Energy pumped in and drained out over one cycle");
    {
        const double mus[2] = { 0.1, 2.0 };
        for (int k = 0; k < 2; k++) {
            double mu = mus[k], y0[2];
            double T = vdp_cycle_point(mu, 1e-3, 400, y0);
            System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
            long n = 200000;
            double h = T / n, y[2] = { y0[0], y0[1] }, pump = 0, drain = 0;
            for (long i = 0; i < n; i++) {
                /* trapezoid in time of mu (1 - x^2) v^2, split by sign */
                double g0 = mu * (1 - y[0] * y[0]) * y[1] * y[1];
                RK4.step(&RK4, &s, y, h);
                double g1 = mu * (1 - y[0] * y[0]) * y[1] * y[1];
                double g = 0.5 * (g0 + g1) * h;
                if (g > 0) pump += g; else drain += g;
            }
            printf("mu = %.1f: T = %.6f  pumped %+.6f  drained %+.6f  net %+.1e\n",
                   mu, T, pump, drain, pump + drain);
            CHECK(fabs(pump + drain) < 1e-6 * pump, "energy balance over one cycle");
            if (k == 0) {
                printf("  small-mu prediction: +-3 sqrt(3) mu = +-%.6f\n", 3 * sqrt(3.0) * mu);
                CHECK_CLOSE(pump, 3 * sqrt(3.0) * mu, 0.02, "pump ~ 3 sqrt3 mu for small mu");
            }
        }
    }

    /* ---- Example 6.13 ---- */
    example("6.13", "The averaged amplitude equation");
    {
        double mu = 0.1, r0 = 0.5, h = 1e-3;
        System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
        double y[2] = { r0, 0.0 }, t = 0, worst = 0;
        printf("mu = 0.1, x0 = 0.5:   t     r = sqrt(x^2 + x'^2)   averaged r(t)\n");
        for (int k = 1; k <= 6; k++) {
            double tk = 10.0 * k;
            while (t < tk - 1e-9) { RK4.step(&RK4, &s, y, h); t += h; }
            double r = hypot(y[0], y[1]);
            double ra = 2 / sqrt(1 + (4 / (r0 * r0) - 1) * exp(-mu * tk));
            printf("                      %4.0f   %.4f                %.4f\n", tk, r, ra);
            worst = fmax(worst, fabs(r - ra));
        }
        printf("max difference %.4f (averaging error is O(mu))\n", worst);
        CHECK(worst < mu / 2, "averaged amplitude within mu/2 of the true envelope");
        CHECK(worst > 0.001, "difference is visible at this mu");
    }

    /* ---- Example 6.14 ---- */
    example("6.14", "Weakly nonlinear period and amplitude");
    {
        System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, 0.1 };
        double amp, y[2] = { 0.5, 0.0 };
        double T = measure_period(&RK4, &s, y, 0.001, 300, 10, 0, 0.0, &amp);
        double Tth = 2 * M_PI * (1 + 0.01 / 16);
        printf("mu = 0.1: period %.6f (2 pi (1 + mu^2/16) = %.6f), amplitude %.6f\n",
               T, Tth, amp);
        CHECK_CLOSE(T, Tth, 1e-5, "period 2 pi (1 + mu^2/16)");
        CHECK_CLOSE(amp, 2.0, 2e-4, "amplitude 2");
        CHECK_CLOSE(T, 6.287111, 1e-6, "THEORY.md period");
        CHECK_CLOSE(amp, 2.000104, 1e-6, "THEORY.md amplitude");
        const double mus[3] = { 0.05, 0.1, 0.2 };
        printf("   mu     (T/2pi - 1)/mu^2   (amp - 2)/mu^2\n");
        double c[3], d[3];
        for (int k = 0; k < 3; k++) {
            s.mu = mus[k];
            double z[2] = { 0.5, 0.0 };
            double Tk = measure_period(&RK4, &s, z, 0.001, 30 / mus[k] * 10, 10, 0, 0.0, &amp);
            c[k] = (Tk / (2 * M_PI) - 1) / (mus[k] * mus[k]);
            d[k] = (amp - 2) / (mus[k] * mus[k]);
            printf("  %.2f   %.5f            %.4f\n", mus[k], c[k], d[k]);
        }
        for (int k = 0; k < 3; k++) CHECK_CLOSE(c[k], 1.0 / 16, 2e-3, "frequency correction mu^2/16");
        CHECK(fabs(d[0] - d[2]) < 0.1 * d[1], "amplitude correction is O(mu^2)");
        CHECK_CLOSE(d[1], 1.0 / 96, 3e-4, "amplitude correction close to mu^2/96");
    }

    /* ---- Example 6.15 ---- */
    example("6.15", "Time spent on the slow manifold");
    {
        /* Simpson's rule for int_1^2 (x - 1/x) dx */
        int n = 1000;
        double hS = 1.0 / n, sum = 0;
        for (int i = 0; i <= n; i++) {
            double x = 1 + i * hS, f = x - 1 / x;
            sum += f * ((i == 0 || i == n) ? 1 : (i % 2 ? 4 : 2));
        }
        sum *= hS / 3;
        printf("int_1^2 (x - 1/x) dx: Simpson %.10f, exact 3/2 - ln 2 = %.10f\n",
               sum, 1.5 - log(2.0));
        printf("leading period (3 - 2 ln 2) mu = %.6f mu\n", 3 - 2 * log(2.0));
        CHECK_CLOSE(sum, 1.5 - log(2.0), 1e-12, "slow-branch integral");
        CHECK_CLOSE(3 - 2 * log(2.0), 1.613706, 1e-6, "3 - 2 ln 2");
        /* fraction of one period spent within 0.1 of the slow manifold
         * y = F(x) = x^3/3 - x in Lienard variables, y - F = x'/mu */
        double mu = 40, h = 5e-4, y0[2];
        System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
        double y[2] = { 2.0, 0.0 }, amp;
        integrate(&RK4, &s, y, h, lround(3 * mu / h));
        y0[0] = y[0]; y0[1] = y[1];
        double T = measure_period(&RK4, &s, y, h, 0, 1, 0, 0.0, &amp);
        double z[2] = { y0[0], y0[1] }, near = 0;
        long N = lround(T / h);
        for (long i = 0; i < N; i++) {
            RK4.step(&RK4, &s, z, h);
            if (fabs(z[1]) / mu < 0.1) near += h;
        }
        printf("mu = 40: fraction of the period with |y - F(x)| < 0.1: %.4f\n", near / T);
        CHECK(near / T > 0.996, "relaxation orbit hugs the slow manifold");
    }

    /* ---- Example 6.16 ---- */
    example("6.16", "Relaxation period and the Airy correction");
    {
        double lo = 2.0, hi = 2.5;
        for (int i = 0; i < 100; i++) {
            double mid = 0.5 * (lo + hi);
            if (airy_ai(-lo) * airy_ai(-mid) <= 0) hi = mid; else lo = mid;
        }
        double a1 = 0.5 * (lo + hi);
        printf("first zero of Ai(-x) by series + bisection: a1 = %.8f\n", a1);
        CHECK_CLOSE(a1, 2.33810741, 1e-8, "a1 (Abramowitz & Stegun 10.4.94)");
        printf("Van der Pol relaxation regime (T vs (3 - 2 ln 2) mu + 3 a1 mu^(-1/3)):\n");
        double res[3], rel = 0;
        for (int j = 0; j < 3; j++) {
            double mu = 10.0 * (1 << j), amp;
            System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
            double y[2] = { 2.0, 0.0 };
            double T = measure_period(&RK4, &s, y, 0.0005, 3 * mu, 3, 0, 0.0, &amp);
            double T1 = (3 - 2 * log(2.0)) * mu, T2 = T1 + 3 * a1 * pow(mu, -1.0 / 3.0);
            res[j] = T - T2;
            rel = fabs(T - T2) / T;
            printf("  mu = %4.0f: T = %.4f   leading %.4f   two-term %.4f   (rel. err %.2e)\n",
                   mu, T, T1, T2, rel);
            if (j == 0) CHECK_CLOSE(T, 19.0784, 1e-4, "THEORY.md T(10)");
            if (j == 0) CHECK_CLOSE(1 - T1 / T, 0.15, 0.01, "leading term 15%% low at mu = 10");
            if (j == 2) CHECK_CLOSE(T, 66.5014, 1e-4, "THEORY.md T(40)");
        }
        CHECK(rel < 0.0015, "two-term asymptotics to 0.15%% at mu = 40");
        printf("remainder T - two-term: %.4f, %.4f, %.4f (ratios %.2f, %.2f)\n",
               res[0], res[1], res[2], res[1] / res[0], res[2] / res[1]);
        CHECK(res[1] / res[0] > 0.5 && res[1] / res[0] < 0.65, "remainder falls about as 1/mu");
        CHECK(res[2] / res[1] > 0.5 && res[2] / res[1] < 0.65, "remainder falls about as 1/mu");
    }
}

/* ===========================================================================
 * Sub chapter 6.4 - stability of periodic orbits; the toolkit
 * ========================================================================= */
static void examples_6_4(void)
{
    /* ---- Example 6.17 ---- */
    example("6.17", "Floquet multipliers of the Van der Pol cycle");
    {
        const double mus[2] = { 0.1, 1.0 };
        for (int k = 0; k < 2; k++) {
            double mu = mus[k], y0[2], M[2][2], D, ret;
            double T = vdp_cycle_point(mu, 1e-3, 400, y0);
            vdp_monodromy(mu, y0, T, M, &D, &ret);
            Eig2 e = eig2(M[0][0], M[0][1], M[1][0], M[1][1]);
            double det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
            printf("mu = %.1f: T = %.6f, multipliers %.6f and %.6f\n", mu, T, e.re1, e.re2);
            printf("   det M = %.6e, exp(int div dt) = %.6e\n", det, exp(D));
            CHECK(e.im1 == 0, "real multipliers");
            CHECK_CLOSE(e.re1, 1.0, 1e-6, "one multiplier is 1 (tangent direction)");
            CHECK_CLOSE(det, exp(D), 1e-8, "det M = exp(integral of divergence)");
            CHECK(ret < 1e-6, "orbit closes after one period (ret %.2e)", ret);
            if (k == 0) {
                printf("   averaging: exp(-2 pi mu) = %.6f\n", exp(-2 * M_PI * mu));
                CHECK_CLOSE(e.re2, exp(-2 * M_PI * mu), 0.01, "multiplier ~ exp(-2 pi mu)");
                CHECK(fabs(e.re2 / exp(-2 * M_PI * mu) - 1) < 0.0008, "averaging within 0.08%%");
            } else {
                CHECK(e.re2 < 1e-3, "strongly attracting at mu = 1 (factor > 1000)");
            }
        }
    }

    /* ---- Example 6.18 ---- */
    example("6.18", "The monodromy matrix of a center is a shear");
    {
        double T = lv_period(2.0);
        long n = 200000;
        double h = T / n;
        double y[6] = { 0.0, log(2.0), 1, 0, 0, 1 };
        integrate(&RK4, &LV_QP_VAR, y, h, n);
        double M[2][2] = { { y[2], y[4] }, { y[3], y[5] } };
        double det = M[0][0] * M[1][1] - M[0][1] * M[1][0], tr = M[0][0] + M[1][1];
        double Tp = lv_period(2.01), Tm = lv_period(1.99);
        double dTdE = (Tp - Tm) / (lv_energy_x0(2.01) - lv_energy_x0(1.99));
        /* predicted M - I = -(dT/dE) f grad H^T at (q, p) = (0, ln 2) */
        double f[2], gH[2] = { exp(0.0) - 1, exp(log(2.0)) - 1 };   /* (dH/dq, dH/dp) */
        double y0[2] = { 0.0, log(2.0) };
        separable_rhs(&LV_QP, y0, f);
        double P[2][2];
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++) P[i][j] = -dTdE * f[i] * gH[j] + 0.0;  /* no -0 */
        printf("x0 = 2 (T = %.6f): M = [[%.6f, %.6f], [%.6f, %.6f]]\n",
               T, M[0][0], M[0][1], M[1][0], M[1][1]);
        printf("   det M = %.10f, trace M = %.10f\n", det, tr);
        printf("   dT/dE = %.6f; predicted M - I = [[%.6f, %.6f], [%.6f, %.6f]]\n",
               dTdE, P[0][0], P[0][1], P[1][0], P[1][1]);
        CHECK_CLOSE(det, 1.0, 1e-9, "area preserving: det M = 1");
        CHECK_CLOSE(tr, 2.0, 1e-6, "both multipliers equal 1");
        CHECK_CLOSE(M[0][1], P[0][1], 1e-4, "shear equals -(dT/dE) f grad H");
        CHECK_CLOSE(M[0][0] - 1, P[0][0], 1e-6, "M11 - 1");
        CHECK_CLOSE(M[1][0], P[1][0], 1e-6, "M21");
        CHECK_CLOSE(M[1][1] - 1, P[1][1], 1e-6, "M22 - 1");
    }

    /* ---- Example 6.19 ---- */
    example("6.19", "Two error sources in a measured period");
    {
        double h = 0.1;
        double complex R = 1 + I * h - h * h / 2 - I * h * h * h / 6 + h * h * h * h / 24;
        double Tnum = 2 * M_PI * h / carg(R);
        printf("harmonic oscillator, RK4 h = 0.1, crossings of x = 0.5:\n");
        printf("   exact RK4 period 2 pi h / arg R(ih) = %.9f (2 pi (1 + h^4/120) = %.9f)\n",
               Tnum, 2 * M_PI * (1 + h * h * h * h / 120));
        CHECK_CLOSE(Tnum, 2 * M_PI * (1 + pow(h, 4) / 120), 1e-8, "RK4 phase error h^4/120");
        const int ncs[3] = { 1, 10, 100 };
        double err[3];
        for (int k = 0; k < 3; k++) {
            double y[2] = { 1.0, 0.0 }, amp;
            double T = measure_period(&RK4, &HO, y, h, 0, ncs[k], 0, 0.5, &amp);
            err[k] = T - Tnum;
            printf("   %3d cycles: T = %.9f, T - T_RK4 = %+.2e, T - 2 pi = %+.2e\n",
                   ncs[k], T, err[k], T - 2 * M_PI);
        }
        CHECK(fabs(err[0]) > 1e-5, "single-cycle interpolation error is visible");
        CHECK(fabs(err[0]) / fabs(err[2]) > 400, "100 cycles cut it by a factor of 400");
        CHECK(fabs(err[2]) < 2e-6, "100-cycle estimate within 2e-6 of the RK4 period");
    }

    /* ---- Example 6.20 ---- */
    example("6.20", "The course's Chapter 6 run");
    {
        int passed0 = g_checks_passed, total0 = g_checks_total;
        demo_coupled_nonlinear();
        CHECK(g_checks_passed - passed0 == 3 && g_checks_total - total0 == 3,
              "course checks all pass");
        /* independent values for the printed numbers */
        double xlo = solve_xlnx(2 - log(2.0), 0.3);
        CHECK_CLOSE(xlo, 0.406, 5e-4, "x_min = 0.406 from the level set");
        CHECK_CLOSE(vdp_amplitude(2.0, 0.01, 5e-4, 100, 20), 2.0199, 5e-5, "amplitude 2.0199");
        printf("RK4 invariant drift at t = 40 vs step (relative):\n");
        const double hs[3] = { 0.05, 0.025, 0.0125 };
        double dr[3];
        for (int k = 0; k < 3; k++) {
            double y[2] = { 2.0, 1.0 }, V0 = lvxy_V(&LV_XY, y);
            integrate(&RK4, &LV_XY, y, hs[k], lround(40 / hs[k]));
            dr[k] = fabs(lvxy_V(&LV_XY, y) - V0) / V0;
            printf("  h = %.4f: %.3e%s", hs[k], dr[k], k == 0 ? "\n" : "");
            if (k > 0) printf("   (ratio %.1f)\n", dr[k - 1] / dr[k]);
        }
        CHECK(dr[0] / dr[1] > dr[1] / dr[2] && dr[1] / dr[2] > 16, "ratio falls toward 16");
        CHECK_CLOSE(dr[1] / dr[2], 16, 0.15, "drift is O(h^4)");
    }
}

/* ===========================================================================
 * Exercise answers (numbers stated in the chapter's answers)
 * ========================================================================= */
static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");
    /* general LV: x' = ax - bxy, y' = dxy - cy; period 2 pi / sqrt(ac) */
    {
        double a = 2.0, c = 0.5;
        printf("LV a = 2, c = 0.5: linear period 2 pi / sqrt(ac) = %.6f\n", 2 * M_PI / sqrt(a * c));
        CHECK_CLOSE(2 * M_PI / sqrt(a * c), 2 * M_PI, 1e-12, "period 2pi/sqrt(ac)");
    }
    /* Euler threshold: x_{n+1} < 0 iff y_n > 1 + 1/h */
    {
        double h = 0.1, x = 1.0, yv = 11.0 + 1e-9;
        double xn = x + h * (x - x * yv);
        printf("Euler: y = 11 + 1e-9, h = 0.1 -> x_next = %.3e\n", xn);
        CHECK(xn < 0, "threshold 1 + 1/h");
    }
    /* Exercise 6.9: RK4's secular drift scales as t h^5 (ratio ~32 per halving) */
    {
        double dr[2];
        const double hs[2] = { 0.2, 0.1 };
        for (int k = 0; k < 2; k++) {
            double y[2] = { 0.0, log(2.0) }, H0 = lv_H(&LV_QP, y);
            long n = lround(2000 / hs[k]);
            for (long i = 0; i < n; i++) RK4.step(&RK4, &LV_QP, y, hs[k]);
            dr[k] = lv_H(&LV_QP, y) - H0;
        }
        printf("RK4 drift at t = 2000: h = 0.2 %.3e, h = 0.1 %.3e, ratio %.1f (2^5 = 32)\n",
               dr[0], dr[1], dr[0] / dr[1]);
        CHECK(dr[0] / dr[1] > 28 && dr[0] / dr[1] < 36, "RK4 drift O(t h^5): ratio about 32");
    }
    /* next coefficient of T(E)/2pi = 1 + E/6 + c2 E^2 */
    {
        double E1 = lv_energy_x0(1.05), E2 = lv_energy_x0(1.1);
        double c1 = (lv_period(1.05) / (2 * M_PI) - 1 - E1 / 6) / (E1 * E1);
        double c2 = (lv_period(1.1) / (2 * M_PI) - 1 - E2 / 6) / (E2 * E2);
        printf("(T/2pi - 1 - E/6)/E^2 at E = %.5f, %.5f: %.4f, %.4f\n", E1, E2, c1, c2);
        CHECK_CLOSE(c1, 1.0 / 144, 2e-4, "E^2 coefficient is 1/144");
        CHECK_CLOSE(c2, 1.0 / 144, 2e-4, "E^2 coefficient is 1/144");
    }
    /* Rayleigh oscillator: averaging predicts velocity amplitude 2 */
    {
        System s = { "Rayleigh", 2, rayleigh_rhs, NULL, NULL, NULL, 0.1 };
        double y[2] = { 0.5, 0.0 }, amp;
        measure_period(&RK4, &s, y, 0.001, 300, 10, 1, 0.0, &amp);
        printf("Rayleigh mu = 0.1: max |x'| on the cycle %.4f\n", amp);
        CHECK_CLOSE(amp, 2.0, 2e-3, "Rayleigh velocity amplitude 2");
    }
    /* averaged amplitude: time from r0 = 0.01 to r = 1.9 at mu = 0.1 */
    {
        double mu = 0.1, u0 = 1 / (0.01 * 0.01), u = 1 / (1.9 * 1.9);
        double t = -log((u - 0.25) / (u0 - 0.25)) / mu;
        printf("averaged growth 0.01 -> 1.9 at mu = 0.1: e^(-mu t) = %.2e, t = %.1f\n",
               (u - 0.25) / (u0 - 0.25), t);
        CHECK_CLOSE((u - 0.25) / (u0 - 0.25), 2.7e-6, 0.05e-6, "e^(-mu t) = 2.7e-6");
        CHECK_CLOSE(t, 128, 0.5 / 128, "t ~ 128");
        /* cross-check with the averaged ODE integrated by RK4 */
        double r = 0.01, tt = 0, hh = 1e-3;
        while (r < 1.9) {
            double k1 = mu * r / 2 * (1 - r * r / 4);
            double r2 = r + hh / 2 * k1, k2 = mu * r2 / 2 * (1 - r2 * r2 / 4);
            double r3 = r + hh / 2 * k2, k3 = mu * r3 / 2 * (1 - r3 * r3 / 4);
            double r4 = r + hh * k3, k4 = mu * r4 / 2 * (1 - r4 * r4 / 4);
            r += hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
            tt += hh;
        }
        CHECK_CLOSE(tt, t, 2e-3 / t, "ODE agrees with closed form");
    }
    /* VdP mu = 100: two-term prediction */
    {
        double mu = 100, amp;
        double T2 = (3 - 2 * log(2.0)) * mu + 3 * 2.33810741 * pow(mu, -1.0 / 3.0);
        System s = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, mu };
        double y[2] = { 2.0, 0.0 };
        double T = measure_period(&RK4, &s, y, 0.0005, 3 * mu, 2, 0, 0.0, &amp);
        printf("VdP mu = 100: two-term %.2f, simulated %.2f\n", T2, T);
        CHECK_CLOSE(T2, 162.88, 0.005 / 162.88, "two-term at mu = 100");
        CHECK(fabs(T - T2) / T < 0.0003, "two-term within 0.03%% at mu = 100");
        CHECK_CLOSE(T, 162.84, 0.005 / 162.84, "simulated 162.84");
    }
    /* small-mu pump integral 3 sqrt 3 mu */
    {
        int n = 200000;
        double s = 0;
        for (int i = 0; i < n; i++) {
            double t = 2 * M_PI * (i + 0.5) / n, x = 2 * cos(t), v = -2 * sin(t);
            double g = (1 - x * x) * v * v;
            if (g > 0) s += g * 2 * M_PI / n;
        }
        printf("pump integral for x = 2 cos t: %.6f (3 sqrt 3 = %.6f)\n", s, 3 * sqrt(3.0));
        CHECK_CLOSE(s, 3 * sqrt(3.0), 1e-6, "pump 3 sqrt3");
    }
    /* VdP origin: focus for mu < 2 */
    {
        Eig2 e = eig2(0, 1, -1, 1.99), f = eig2(0, 1, -1, 2.01);
        printf("VdP origin: mu = 1.99 Im = %.4f; mu = 2.01 Im = %.4f\n", e.im1, f.im1);
        CHECK(e.im1 > 0 && f.im1 == 0, "focus below mu = 2, node above");
    }
    /* averaging: Floquet exponent -mu */
    {
        printf("linearized averaged equation at r = 2: d/dr[(mu r/2)(1 - r^2/4)] = %.3f mu\n",
               0.5 * (1 - 3 * 4.0 / 4));
        CHECK_CLOSE(0.5 * (1 - 3 * 4.0 / 4), -1.0, 1e-15, "Floquet exponent -mu");
    }
}

int main(void)
{
    examples_6_1();
    examples_6_2();
    examples_6_3();
    examples_6_4();
    exercise_answers();
    return book_finish(6);
}
