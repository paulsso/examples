/* ============================================================================
 * ch03.c - worked examples for Chapter 3 of the book:
 *          ODE Integrators: Order, Symplecticity, Shadow Hamiltonians.
 *
 * Every number quoted in book/03-ode-integrators.md is printed and checked
 * here. The integrators sit behind one small interface (a struct of function
 * pointers), so the same experiment can be asked of all five methods.
 *
 * Build and check (from computational-physics/):  make book-check CH=3
 * ========================================================================== */
#include "book_check.h"

/* Reuse the course's own Chapter 3 experiment (demo_integrators). */
#define main course_main
#include "../../main.c"
#undef main

/* ---------------------------------------------------------------------------
 * Systems: separable Hamiltonians H = T(p) + U(q), state y = (q, p).
 * ------------------------------------------------------------------------- */
#define MAXDIM 4

typedef struct System System;
struct System {
    const char *name;
    int dim;                                            /* q and p have dim/2 each */
    void (*dTdp)(int n, const double *p, double *out);  /* velocity  dT/dp */
    void (*dUdq)(int n, const double *q, double *out);  /* minus force dU/dq */
    double (*energy)(const double *y);
};

static void id_p(int n, const double *p, double *o) { for (int i = 0; i < n; i++) o[i] = p[i]; }

static void ho_dU(int n, const double *q, double *o) { (void)n; o[0] = q[0]; }
static double ho_E(const double *y) { return 0.5 * (y[0] * y[0] + y[1] * y[1]); }
static const System HO = { "oscillator", 2, id_p, ho_dU, ho_E };

static void pend_dU(int n, const double *q, double *o) { (void)n; o[0] = sin(q[0]); }
static double pend_E(const double *y) { return 0.5 * y[1] * y[1] + 1 - cos(y[0]); }
static const System PENDULUM = { "pendulum", 2, id_p, pend_dU, pend_E };

static void kep_dU(int n, const double *q, double *o)
{
    (void)n;
    double r2 = q[0] * q[0] + q[1] * q[1], r3 = r2 * sqrt(r2);
    o[0] = q[0] / r3;
    o[1] = q[1] / r3;
}
static double kep_E(const double *y)
{
    return 0.5 * (y[2] * y[2] + y[3] * y[3]) - 1.0 / sqrt(y[0] * y[0] + y[1] * y[1]);
}
static const System KEPLER = { "Kepler", 4, id_p, kep_dU, kep_E };

/* The Hamiltonian vector field: q' = dT/dp, p' = -dU/dq. */
static void hamilton_rhs(const System *s, const double *y, double *dy)
{
    int n = s->dim / 2;
    s->dTdp(n, y + n, dy);
    s->dUdq(n, y, dy + n);
    for (int i = 0; i < n; i++) dy[n + i] = -dy[n + i];
}

/* ---------------------------------------------------------------------------
 * Integrators: one step y <- Phi_h(y).
 * ------------------------------------------------------------------------- */
typedef struct Integrator Integrator;
struct Integrator {
    const char *name;
    int order;        /* global order p: local error O(h^(p+1)) */
    int symplectic;
    void (*step)(const System *s, double *y, double h);
};

static void euler_step(const System *s, double *y, double h)
{
    double k[MAXDIM];
    hamilton_rhs(s, y, k);
    for (int i = 0; i < s->dim; i++) y[i] += h * k[i];
}

static void rk4_step(const System *s, double *y, double h)
{
    double k1[MAXDIM], k2[MAXDIM], k3[MAXDIM], k4[MAXDIM], t[MAXDIM];
    int n = s->dim;
    hamilton_rhs(s, y, k1);
    for (int i = 0; i < n; i++) t[i] = y[i] + h / 2 * k1[i];
    hamilton_rhs(s, t, k2);
    for (int i = 0; i < n; i++) t[i] = y[i] + h / 2 * k2[i];
    hamilton_rhs(s, t, k3);
    for (int i = 0; i < n; i++) t[i] = y[i] + h * k3[i];
    hamilton_rhs(s, t, k4);
    for (int i = 0; i < n; i++) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
}

static void kick(const System *s, double *y, double h)    /* p -= h dU/dq: exact flow of U */
{
    int n = s->dim / 2;
    double f[MAXDIM];
    s->dUdq(n, y, f);
    for (int i = 0; i < n; i++) y[n + i] -= h * f[i];
}

static void drift(const System *s, double *y, double h)   /* q += h dT/dp: exact flow of T */
{
    int n = s->dim / 2;
    double v[MAXDIM];
    s->dTdp(n, y + n, v);
    for (int i = 0; i < n; i++) y[i] += h * v[i];
}

static void sympeuler_step(const System *s, double *y, double h)
{
    kick(s, y, h);
    drift(s, y, h);
}

static void verlet_step(const System *s, double *y, double h)
{
    kick(s, y, h / 2);
    drift(s, y, h);
    kick(s, y, h / 2);
}

static double yoshida_w1(void) { return 1.0 / (2.0 - cbrt(2.0)); }
static double yoshida_w0(void) { return -cbrt(2.0) / (2.0 - cbrt(2.0)); }

static void yoshida4_step(const System *s, double *y, double h)
{
    const double w1 = yoshida_w1(), w0 = yoshida_w0();
    verlet_step(s, y, w1 * h);
    verlet_step(s, y, w0 * h);
    verlet_step(s, y, w1 * h);
}

static const Integrator EULER     = { "explicit Euler",   1, 0, euler_step };
static const Integrator SYMPEULER = { "symplectic Euler", 1, 1, sympeuler_step };
static const Integrator VERLET    = { "velocity Verlet",  2, 1, verlet_step };
static const Integrator RK4       = { "RK4",              4, 0, rk4_step };
static const Integrator YOSHIDA4  = { "Yoshida-4",        4, 1, yoshida4_step };
static const Integrator *const ALL[] = { &EULER, &SYMPEULER, &VERLET, &RK4, &YOSHIDA4 };
enum { N_ALL = sizeof ALL / sizeof ALL[0] };

static void integrate(const Integrator *m, const System *s, double *y, double h, long n)
{
    for (long i = 0; i < n; i++) m->step(s, y, h);
}

/* Reference solution: RK4 with a very small step. */
static void reference(const System *s, double *y, double t, long nsub)
{
    integrate(&RK4, s, y, t / nsub, nsub);
}

/* Local (one-step) error of method m from y0 with step h. */
static double local_error(const Integrator *m, const System *s, const double *y0, double h)
{
    double y[2] = { y0[0], y0[1] }, r[2] = { y0[0], y0[1] };
    m->step(s, y, h);
    reference(s, r, h, 2000);
    return hypot(y[0] - r[0], y[1] - r[1]);
}

/* Stability polynomials R(z) of explicit Euler and RK4. */
static double complex R_euler(double complex z) { return 1 + z; }
static double complex R_rk4(double complex z) { return 1 + z + z * z / 2 + z * z * z / 6 + z * z * z * z / 24; }

/* Largest t in (0, tmax) with |R(t * dir)| <= 1 on (0, t], by bisection. */
static double stability_boundary(double complex (*R)(double complex), double complex dir, double tmax)
{
    double lo = 1e-6, hi = tmax;
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi);
        if (cabs(R(mid * dir)) <= 1.0) lo = mid; else hi = mid;
    }
    return lo;
}

/* Shoelace area of a closed polygon given as interleaved (q, p) pairs. */
static double polygon_area(const double *pts, int n)
{
    double a = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        a += pts[2 * i] * pts[2 * j + 1] - pts[2 * j] * pts[2 * i + 1];
    }
    return 0.5 * fabs(a);
}

/* Determinant of the one-step Jacobian by Richardson-extrapolated central differences. */
static double step_jacobian_det(const Integrator *m, const System *s, const double *y0, double h)
{
    double J[2][2];
    for (int c = 0; c < 2; c++) {
        double D[2][2];
        for (int lev = 0; lev < 2; lev++) {
            double d = lev ? 5e-4 : 1e-3;
            double a[2] = { y0[0], y0[1] }, b[2] = { y0[0], y0[1] };
            a[c] += d;
            b[c] -= d;
            m->step(s, a, h);
            m->step(s, b, h);
            D[lev][0] = (a[0] - b[0]) / (2 * d);
            D[lev][1] = (a[1] - b[1]) / (2 * d);
        }
        for (int r = 0; r < 2; r++) J[r][c] = (4 * D[1][r] - D[0][r]) / 3;
    }
    return J[0][0] * J[1][1] - J[0][1] * J[1][0];
}

/* BCH shadow Hamiltonian of Verlet for the pendulum, truncated at h^2. */
static double pend_shadow(const double *y, double h)
{
    return pend_E(y) + h * h * (y[1] * y[1] * cos(y[0]) / 12 - sin(y[0]) * sin(y[0]) / 24);
}

/* Kepler helpers: angular momentum and the perihelion angle (Runge-Lenz vector). */
static double kep_L(const double *y) { return y[0] * y[3] - y[1] * y[2]; }
static double kep_perihelion_angle(const double *y)
{
    double r = hypot(y[0], y[1]), L = kep_L(y);
    double Ax = y[3] * L - y[0] / r, Ay = -y[2] * L - y[1] / r;
    return atan2(Ay, Ax);
}

/* One RK4 step of the pendulum together with its variational equation
 * J' = Df(y) J: returns det of the exact Jacobian of the RK4 map. */
static void pend_tangent_rhs(const double *y, double *d)
{
    double c = cos(y[0]);
    d[0] = y[1];
    d[1] = -sin(y[0]);
    for (int k = 0; k < 2; k++) {
        d[2 + k] = y[4 + k];
        d[4 + k] = -c * y[2 + k];
    }
}
static double rk4_pendulum_det(double q, double p, double h)
{
    double y[6] = { q, p, 1, 0, 0, 1 }, k1[6], k2[6], k3[6], k4[6], t[6];
    pend_tangent_rhs(y, k1);
    for (int i = 0; i < 6; i++) t[i] = y[i] + h / 2 * k1[i];
    pend_tangent_rhs(t, k2);
    for (int i = 0; i < 6; i++) t[i] = y[i] + h / 2 * k2[i];
    pend_tangent_rhs(t, k3);
    for (int i = 0; i < 6; i++) t[i] = y[i] + h * k3[i];
    pend_tangent_rhs(t, k4);
    for (int i = 0; i < 6; i++) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    return y[2] * y[5] - y[3] * y[4];
}

/* ---------------------------------------------------------------------------
 * The examples.
 * ------------------------------------------------------------------------- */
static void ex_euler_local(void)
{
    example("3.1", "Euler's local error on y' = y");
    const double hs[3] = { 1e-1, 1e-2, 1e-3 };
    for (int j = 0; j < 3; j++) {
        double h = hs[j];
        double err = exp(h) - (1 + h);            /* exact minus one Euler step from y = 1 */
        double ratio = err / (h * h / 2);
        printf("h = %.0e  local error %.4e  ratio to h^2/2: %.4f  (1 + h/3 = %.4f)\n",
               h, err, ratio, 1 + h / 3);
        CHECK_CLOSE(ratio, 1 + h / 3, h * h, "local error / (h^2/2) = 1 + h/3 + O(h^2)");
    }
}

static void ex_local_order(void)
{
    example("3.2", "Local error order on the pendulum");
    const double y0[2] = { 1.0, 0.5 };
    printf("local (one-step) error order from (1, 0.5), h = 0.1 and 0.05:\n");
    for (int m = 0; m < N_ALL; m++) {
        double p = log2(local_error(ALL[m], &PENDULUM, y0, 0.1) / local_error(ALL[m], &PENDULUM, y0, 0.05));
        printf("  %-17s local order %.2f (theory %d)\n", ALL[m]->name, p, ALL[m]->order + 1);
        CHECK(fabs(p - (ALL[m]->order + 1)) < 0.2, "%s local order %.2f", ALL[m]->name, p);
    }
    const double z0[2] = { 1.0, 0.0 };
    double pz = log2(local_error(&YOSHIDA4, &PENDULUM, z0, 0.1) / local_error(&YOSHIDA4, &PENDULUM, z0, 0.05));
    printf("  Yoshida-4 from the special point (1, 0): local order %.2f\n", pz);
    CHECK(pz > 5.4, "Yoshida-4 from (1,0) shows a spuriously high order (%.2f)", pz);
}

static void ex_euler_global(void)
{
    example("3.3", "Euler's global error on y' = y at T = 1");
    const double e = exp(1.0);
    for (int j = 0; j < 3; j++) {
        double h = pow(10.0, -(j + 1));
        long n = lround(1.0 / h);
        double y = 1.0;
        for (long i = 0; i < n; i++) y += h * y;
        double err = e - y, bound = (e - 1) * (e / 2) * h;
        printf("h = %.0e  global error %.4e  ratio to e*h/2: %.4f  bound (e-1)(e/2)h = %.4e\n",
               h, err, err / (e * h / 2), bound);
        CHECK_CLOSE(err / (e * h / 2), 1 - 11 * h / 12, h * h, "global error / (e h/2) = 1 - 11h/12 + O(h^2)");
        CHECK(err < bound, "global error below the Lipschitz bound");
        CHECK_CLOSE(err / (e * h / 2), 1 - 11 * h / 12 + 7 * h * h / 8, h * h * h, "next term 7h^2/8");
    }
}

static void ex_global_order(void)
{
    example("3.4", "Global order on the pendulum");
    printf("global error at t = 10 (pendulum, theta0 = 1), h = 0.1, 0.05, 0.025:\n");
    double yref[2] = { 1.0, 0.0 };
    reference(&PENDULUM, yref, 10.0, 200000);
    for (int m = 0; m < N_ALL; m++) {
        double e[3];
        for (int j = 0; j < 3; j++) {
            double h = 0.1 / (1 << j), y[2] = { 1.0, 0.0 };
            integrate(ALL[m], &PENDULUM, y, h, lround(10.0 / h));
            e[j] = hypot(y[0] - yref[0], y[1] - yref[1]);
        }
        double p = log2(e[1] / e[2]);
        printf("  %-17s errors %.2e %.2e %.2e   measured order %.2f (nominal %d)\n",
               ALL[m]->name, e[0], e[1], e[2], p, ALL[m]->order);
        CHECK(fabs(p - ALL[m]->order) < 0.15, "%s global order %.2f", ALL[m]->name, p);
    }
}

static void ex_stability(void)
{
    example("3.5", "Stability boundaries of Euler and RK4");
    double eu_re = stability_boundary(R_euler, -1.0, 10.0);
    double rk_re = stability_boundary(R_rk4, -1.0, 10.0);
    double rk_im = stability_boundary(R_rk4, I, 10.0);
    /* Independent value: the real root of 1 + x/2 + x^2/6 + x^3/24 = 0 by Newton. */
    double x = -2.8;
    for (int it = 0; it < 50; it++)
        x -= (1 + x / 2 + x * x / 6 + x * x * x / 24) / (0.5 + x / 3 + x * x / 8);
    printf("explicit Euler, real axis:   stable for h|lambda| <= %.6f\n", eu_re);
    printf("RK4, real axis:              stable for h|lambda| <= %.6f  (cubic root %.6f)\n", rk_re, -x);
    printf("RK4, imaginary axis:         stable for h|omega|  <= %.6f  (2 sqrt 2 = %.6f)\n",
           rk_im, 2 * sqrt(2.0));
    printf("explicit Euler, imaginary axis: |R(ih)| = sqrt(1 + h^2) > 1 for every h > 0\n");
    CHECK_CLOSE(eu_re, 2.0, 1e-9, "Euler real stability boundary is 2");
    CHECK_CLOSE(rk_re, -x, 1e-9, "RK4 real boundary is the root of the cubic");
    CHECK_CLOSE(rk_im, 2 * sqrt(2.0), 1e-9, "RK4 imaginary boundary is 2 sqrt 2");
    CHECK(cabs(R_euler(I * 1e-3)) > 1.0, "Euler unstable on the imaginary axis");
}

static void ex_rk4_amplification(void)
{
    example("3.6", "RK4's amplification factor on the imaginary axis");
    const double hs[2] = { 0.02, 0.5 };
    for (int j = 0; j < 2; j++) {
        double h = hs[j];
        double complex R = R_rk4(I * h);
        double re = 1 - h * h / 2 + pow(h, 4) / 24, im = h - pow(h, 3) / 6;
        double direct = creal(R) * creal(R) + cimag(R) * cimag(R);
        double formula = 1 - pow(h, 6) / 72 + pow(h, 8) / 576;
        printf("h = %.2f  Re R = %.10f  Im R = %.10f  |R|^2 - 1 = %+.6e  (-h^6/72 + h^8/576 = %+.6e)\n",
               h, creal(R), cimag(R), direct - 1, formula - 1);
        CHECK_CLOSE(creal(R), re, 1e-15, "Re R(ih) = 1 - h^2/2 + h^4/24");
        CHECK_CLOSE(cimag(R), im, 1e-15, "Im R(ih) = h - h^3/6");
        CHECK_CLOSE(direct, formula, 1e-15, "|R(ih)|^2 = 1 - h^6/72 + h^8/576");
    }
}

static void ex_course_energy(void)
{
    example("3.7", "The course's experiment and its prediction");
    printf("main.c, demo_integrators():\n");
    demo_integrators();
    const double h = 0.02;
    const long steps = (long)(100.0 * 2.0 * M_PI / h);
    double ye[2] = { 1.0, 0.0 }, yr[2] = { 1.0, 0.0 };
    integrate(&EULER, &HO, ye, h, steps);
    integrate(&RK4, &HO, yr, h, steps);
    double eE = (ho_E(ye) - 0.5) / 0.5, eR = (ho_E(yr) - 0.5) / 0.5;
    double pE = pow(1 + h * h, (double)steps) - 1;
    double pR = pow(1 - pow(h, 6) / 72 + pow(h, 8) / 576, (double)steps) - 1;
    printf("n = %ld steps of h = %.2f:\n", steps, h);
    printf("  Euler: dE/E = %.6e, predicted (1+h^2)^n - 1          = %.6e\n", eE, pE);
    printf("  RK4  : dE/E = %.6e, predicted (1-h^6/72+h^8/576)^n - 1 = %.6e\n", eR, pR);
    CHECK(steps == 31415, "31415 steps");
    CHECK(fabs(eE / pE - 1) < 1e-6, "Euler energy growth matches (1+h^2)^n");
    CHECK(fabs(eR / pR - 1) < 1e-2, "RK4 energy decay matches |R(ih)|^2n");
    CHECK(g_checks_passed == g_checks_total, "the course's own checks pass");
}

static void ex_verlet_matrix(void)
{
    example("3.8", "Verlet's matrix is a rotation in disguise");
    const double h = 0.02;
    double M[2][2] = { { 1 - h * h / 2, h }, { -h * (1 - h * h / 4), 1 - h * h / 2 } };
    double tr = M[0][0] + M[1][1], det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
    double theta = acos(tr / 2);                 /* eigenvalues exp(+-i theta), |lambda| = 1 */
    long steps = 31415;
    printf("h = %.2f: trace %.10f, det %.15f, eigenvalues exp(+-i theta), theta = %.10f\n",
           h, tr, det, theta);
    printf("  frequency error theta/h - 1 = %.6e   (h^2/24 = %.6e)\n", theta / h - 1, h * h / 24);
    printf("  phase gained over %ld steps: n(theta - h) = %.6f rad\n", steps, steps * (theta - h));
    /* Numerically: one Verlet step of HO from (1, 0) equals the first column of M. */
    double y[2] = { 1.0, 0.0 };
    verlet_step(&HO, y, h);
    CHECK_CLOSE(y[0], M[0][0], 1e-15, "Verlet step reproduces M (q row)");
    CHECK_CLOSE(y[1], M[1][0], 1e-15, "Verlet step reproduces M (p row)");
    CHECK_CLOSE(det, 1.0, 1e-15, "det M = 1");
    CHECK_CLOSE((theta / h - 1) / (h * h / 24), 1.0, 1e-3, "theta/h - 1 = h^2/24 + O(h^4)");
    CHECK_CLOSE(steps * (theta - h), steps * pow(h, 3) / 24, 1e-5, "phase error n h^3/24");
    /* Stability: |tr| < 2 iff h < 2. */
    double hb = 2.01, trb = 2 - hb * hb;
    double lam = (fabs(trb) + sqrt(trb * trb - 4)) / 2;
    printf("  at h = 2.01: trace %.4f, |lambda|max = %.4f (unstable); stable iff h < 2\n", trb, lam);
    CHECK(lam > 1.0, "Verlet unstable for h > 2");
}

static void ex_area(void)
{
    example("3.9", "Area of a disc of initial conditions");
    const int npts = 400;
    const double h = 0.1;
    const long n = 100;
    const Integrator *ms[3] = { &EULER, &RK4, &VERLET };
    double pts[2 * 400], a0 = 0;
    printf("oscillator, polygon of %d points on the circle |y - (1,0)| = 0.1, %ld steps of h = %.1f:\n",
           npts, n, h);
    for (int m = 0; m < 3; m++) {
        for (int i = 0; i < npts; i++) {
            double t = 2 * M_PI * i / npts;
            pts[2 * i] = 1 + 0.1 * cos(t);
            pts[2 * i + 1] = 0.1 * sin(t);
        }
        a0 = polygon_area(pts, npts);
        for (int i = 0; i < npts; i++) integrate(ms[m], &HO, pts + 2 * i, h, n);
        double ratio = polygon_area(pts, npts) / a0;
        double want = m == 0 ? pow(1 + h * h, (double)n)
                    : m == 1 ? pow(1 - pow(h, 6) / 72 + pow(h, 8) / 576, (double)n) : 1.0;
        printf("  %-17s area ratio %.10f   (det^n = %.10f)\n", ms[m]->name, ratio, want);
        CHECK_CLOSE(ratio, want, 1e-12, "area ratio = (det M)^n for a linear map");
    }
}

static void ex_det_table(void)
{
    example("3.10", "Determinant of the one-step Jacobian on the pendulum");
    printf("det of the one-step Jacobian at (q,p) = (2, 0.3), h = 0.1:\n");
    const double y0[2] = { 2.0, 0.3 };
    for (int m = 0; m < N_ALL; m++) {
        double det = step_jacobian_det(ALL[m], &PENDULUM, y0, 0.1);
        printf("  %-17s det - 1 = %+.2e%s\n", ALL[m]->name, det - 1, ALL[m]->symplectic ? "   (symplectic)" : "");
        if (ALL[m]->symplectic) CHECK(fabs(det - 1) < 1e-11, "%s symplectic", ALL[m]->name);
        else CHECK(fabs(det - 1) > 1e-10, "%s not symplectic", ALL[m]->name);
        if (m == 0) CHECK_CLOSE(det - 1, 0.01 * cos(2.0), 1e-9, "Euler det = 1 + h^2 cos q");
    }
    printf("  (explicit Euler theory: h^2 cos q = %+.2e)\n", 0.01 * cos(2.0));
}

static void ex_reversibility(void)
{
    example("3.11", "Time reversibility of Verlet");
    const Integrator *ms[3] = { &EULER, &VERLET, &RK4 };
    printf("pendulum from (2, 0): 1000 steps of h = 0.05, flip p, 1000 more steps, flip p:\n");
    for (int m = 0; m < 3; m++) {
        double y[2] = { 2.0, 0.0 };
        integrate(ms[m], &PENDULUM, y, 0.05, 1000);
        y[1] = -y[1];
        integrate(ms[m], &PENDULUM, y, 0.05, 1000);
        y[1] = -y[1];
        double d = hypot(y[0] - 2.0, y[1]);
        if (d < 1e-10) printf("  %-17s distance from the start < 1e-10 (roundoff)\n", ms[m]->name);
        else printf("  %-17s distance from the start %.3e\n", ms[m]->name, d);
        if (m == 1) CHECK(d < 1e-10, "Verlet retraces its path");
        else CHECK(d > 1e-6, "%s does not", ms[m]->name);
    }
}

static double max_energy_error(const Integrator *m, const System *s, const double *y0, double h, long n)
{
    double y[MAXDIM], E0 = s->energy(y0), worst = 0;
    for (int i = 0; i < s->dim; i++) y[i] = y0[i];
    for (long i = 0; i < n; i++) {
        m->step(s, y, h);
        worst = fmax(worst, fabs(s->energy(y) - E0));
    }
    return worst;
}

static void ex_yoshida(void)
{
    example("3.12", "Yoshida's triple jump");
    double w1 = yoshida_w1(), w0 = yoshida_w0();
    printf("w1 = %.16f   w0 = %.16f\n", w1, w0);
    printf("2 w1 + w0 = %.15f   2 w1^3 + w0^3 = %.1e\n", 2 * w1 + w0, 2 * w1 * w1 * w1 + w0 * w0 * w0);
    CHECK_CLOSE(2 * w1 + w0, 1.0, 1e-15, "consistency 2w1 + w0 = 1");
    CHECK(fabs(2 * w1 * w1 * w1 + w0 * w0 * w0) < 1e-14, "third-order cancellation 2w1^3 + w0^3 = 0");
    const double y0[2] = { 2.0, 0.0 };
    printf("pendulum from (2, 0), max |dH| over t = 100:\n");
    const Integrator *ms[2] = { &VERLET, &YOSHIDA4 };
    for (int m = 0; m < 2; m++) {
        double e1 = max_energy_error(ms[m], &PENDULUM, y0, 0.1, 1000);
        double e2 = max_energy_error(ms[m], &PENDULUM, y0, 0.05, 2000);
        printf("  %-17s h = 0.1: %.3e   h = 0.05: %.3e   ratio %.2f (2^%d = %d)\n",
               ms[m]->name, e1, e2, e1 / e2, ms[m]->order, 1 << ms[m]->order);
        CHECK(fabs(log2(e1 / e2) - ms[m]->order) < 0.15, "energy error scales as h^%d", ms[m]->order);
    }
}

static void ex_one_step_shadow(void)
{
    example("3.13", "One-step change of H and of the shadow H~");
    const double y0[2] = { 0.5, 1.0 };
    double dH[3], dS[3];
    printf("one Verlet step of the pendulum from (q, p) = (0.5, 1):\n");
    for (int j = 0; j < 3; j++) {
        double h = 0.1 / (1 << j), y[2] = { y0[0], y0[1] };
        verlet_step(&PENDULUM, y, h);
        dH[j] = fabs(pend_E(y) - pend_E(y0));
        dS[j] = fabs(pend_shadow(y, h) - pend_shadow(y0, h));
        printf("h = %.3f  |dH| = %.3e   |dH~| = %.3e\n", h, dH[j], dS[j]);
    }
    double pH = log2(dH[1] / dH[2]), pS = log2(dS[1] / dS[2]);
    CHECK(fabs(log2(dH[0] / dH[1]) - 3) < 0.1 && fabs(log2(dS[0] / dS[1]) - 5) < 0.1, "first pair too");
    printf("orders from the last two steps: H %.2f (theory 3), H~ %.2f (theory 5)\n", pH, pS);
    CHECK(fabs(pH - 3) < 0.1, "one-step change of H is O(h^3)");
    CHECK(fabs(pS - 5) < 0.15, "one-step change of H~ is O(h^5)");
}

static void ex_verlet_shadow(void)
{
    example("3.14", "Verlet's exact shadow energy on the oscillator");
    const double h = 0.02;
    const long steps = (long)(100.0 * 2.0 * M_PI / h);
    double y[2] = { 1.0, 0.0 };
    double Hs0 = 0.5 * (y[1] * y[1] + (1 - h * h / 4) * y[0] * y[0]);
    double worstE = 0, worstHs = 0;
    for (long i = 0; i < steps; i++) {
        verlet_step(&HO, y, h);
        worstE = fmax(worstE, fabs(ho_E(y) - 0.5) / 0.5);
        double Hs = 0.5 * (y[1] * y[1] + (1 - h * h / 4) * y[0] * y[0]);
        worstHs = fmax(worstHs, fabs(Hs - Hs0) / Hs0);
    }
    printf("Verlet, oscillator, h = 0.02, %ld steps:\n", steps);
    printf("  max relative error of H          = %.6e   (theory h^2/4 = %.6e)\n", worstE, h * h / 4);
    printf("  max relative drift of H~ = (p^2 + (1-h^2/4) q^2)/2 = %.2e\n", worstHs);
    CHECK_CLOSE(worstE, h * h / 4, 1e-9, "Verlet energy error is h^2/4");
    CHECK(worstHs < 1e-12, "H~ conserved to roundoff");
    /* BCH truncation versus the exact invariant: ratio 1 + h^2/6 + O(h^4). */
    const double hb = 0.1, q = 0.3, p = 0.8;
    double bch = 0.5 * (p * p + q * q) + hb * hb * (p * p / 12 - q * q / 24);
    double ex = 0.5 * (p * p + (1 - hb * hb / 4) * q * q);
    printf("  h = 0.1, (q,p) = (0.3, 0.8): H~_BCH / H~ = %.6f   (1 + h^2/6 = %.6f)\n",
           bch / ex, 1 + hb * hb / 6);
    CHECK_CLOSE(bch / ex, 1 + hb * hb / 6, 1e-4, "BCH and exact invariant agree up to normalization");
}

static void ex_pendulum_shadow(void)
{
    example("3.15", "The pendulum's shadow energy");
    const double hp = 0.05;
    double z[2] = { 2.0, 0.0 };
    double H0 = pend_E(z), Ht0 = pend_shadow(z, hp);
    double eH = 0, eHt = 0;
    for (long i = 0; i < 100000; i++) {
        verlet_step(&PENDULUM, z, hp);
        eH = fmax(eH, fabs(pend_E(z) - H0));
        eHt = fmax(eHt, fabs(pend_shadow(z, hp) - Ht0));
    }
    printf("Verlet, pendulum theta0 = 2, h = 0.05, 1e5 steps: max|dH| = %.2e, "
           "max|dH~| (h^2-corrected) = %.2e\n", eH, eHt);
    printf("  ratio max|dH| / max|dH~| = %.0f\n", eH / eHt);
    CHECK(eHt * 50 < eH, "shadow Hamiltonian conserved far better than H");
    CHECK(eH < hp * hp, "|dH| = O(h^2)");
    CHECK(eHt < hp * hp * hp * hp, "|dH~| = O(h^4)");
}

static void ex_kepler(void)
{
    example("3.16", "Kepler orbit over 500 periods");
    const double ecc = 0.6;
    const double y0[4] = { 1 - ecc, 0, 0, sqrt((1 + ecc) / (1 - ecc)) };
    const double E0 = -0.5, L0 = kep_L(y0);
    const Integrator *ms[3] = { &VERLET, &RK4, &YOSHIDA4 };
    const double hk[3] = { 2 * M_PI / 2000, 2 * M_PI / 500, 2 * M_PI / 667 };
    printf("Kepler orbit e = 0.6, 500 periods, ~2000 force evaluations per orbit:\n");
    double ratio[3], dLmax[3], first[3];
    for (int m = 0; m < 3; m++) {
        double y[4];
        memcpy(y, y0, sizeof y);
        long per = lround(2 * M_PI / hk[m]);
        double last = 0;
        first[m] = 0;
        dLmax[m] = 0;
        for (int orbit = 0; orbit < 500; orbit++) {
            for (long i = 0; i < per; i++) {
                ms[m]->step(&KEPLER, y, hk[m]);
                double dE = fabs(kep_E(y) - E0), dL = fabs(kep_L(y) - L0);
                if (orbit < 50) first[m] = fmax(first[m], dE);
                if (orbit >= 450) last = fmax(last, dE);
                dLmax[m] = fmax(dLmax[m], dL);
            }
        }
        ratio[m] = last / first[m];
        printf("  %-17s max|dE| orbits 0-49: %.2e, 450-499: %.2e (ratio %.2f); max|dL| %.1e\n",
               ms[m]->name, first[m], last, ratio[m], dLmax[m]);
    }
    printf("  RK4 starts %.0fx better than Verlet\n", first[0] / first[1]);
    CHECK(ratio[0] < 1.5 && ratio[2] < 1.5, "symplectic energy errors do not grow");
    CHECK(ratio[1] > 5, "RK4 energy error grows secularly");
    CHECK(dLmax[0] < 1e-11 && dLmax[2] < 1e-11, "splittings conserve L to roundoff");
    CHECK(dLmax[1] > 1e-7, "RK4 does not conserve L");
    CHECK(fabs(first[0] / first[1] - 20.7) < 0.5, "RK4 initially ~20x better");
}

static double verlet_precession(double h, int orbits)
{
    const double ecc = 0.6;
    double y[4] = { 1 - ecc, 0, 0, sqrt((1 + ecc) / (1 - ecc)) };
    long n = lround(orbits * 2 * M_PI / h);
    integrate(&VERLET, &KEPLER, y, h, n);
    return kep_perihelion_angle(y);
}

static void ex_precession(void)
{
    example("3.17", "Verlet's orbits precess");
    double a1 = verlet_precession(2 * M_PI / 2000, 100), a2 = verlet_precession(2 * M_PI / 4000, 100);
    printf("perihelion angle after 100 orbits (e = 0.6): h = 2pi/2000: %+.4e rad, h = 2pi/4000: %+.4e rad\n",
           a1, a2);
    printf("  ratio %.3f (h^2 scaling predicts 4)\n", a1 / a2);
    CHECK(fabs(a1 / a2 - 4) < 0.05, "precession rate is O(h^2)");
}

static void ex_angular_momentum(void)
{
    example("3.18", "Angular momentum through kick and drift");
    const double y0[4] = { 0.7, -0.4, 0.3, 1.1 };
    const double h = 0.3;
    double L0 = kep_L(y0), y[4];
    memcpy(y, y0, sizeof y);
    kick(&KEPLER, y, h);
    double dk = kep_L(y) - L0;
    memcpy(y, y0, sizeof y);
    drift(&KEPLER, y, h);
    double dd = kep_L(y) - L0;
    memcpy(y, y0, sizeof y);
    rk4_step(&KEPLER, y, h);
    double dr = kep_L(y) - L0;
    printf("one sub-step of h = 0.3 from (q, p) = (0.7, -0.4, 0.3, 1.1), L = %.4f:\n", L0);
    printf("  kick : |dL| %s\n", fabs(dk) < 1e-15 ? "< 1e-15" : "large");
    printf("  drift: |dL| %s\n", fabs(dd) < 1e-15 ? "< 1e-15" : "large");
    printf("  RK4  : dL = %+.3e\n", dr);
    CHECK(fabs(dk) < 1e-15 && fabs(dd) < 1e-15, "kick and drift conserve L");
    CHECK(fabs(dr) > 1e-6, "RK4 changes L");
    CHECK_CLOSE(L0, 0.7 * 1.1 - (-0.4) * 0.3, 1e-15, "L = x p_y - y p_x");
}

static void ex_variable_step(void)
{
    example("3.19", "Variable step sizes break the shadow");
    const double ecc = 0.6;
    const double y0[4] = { 1 - ecc, 0, 0, sqrt((1 + ecc) / (1 - ecc)) };
    const double T = 2 * M_PI, eta = 2 * M_PI / 300;
    double ratio[2];
    printf("Kepler e = 0.6, 500 orbits, velocity Verlet:\n");
    for (int variable = 1; variable >= 0; variable--) {
        double first = 0, last = 0, y[4], t = 0, hfix = 2 * M_PI / 326;
        long nsteps = 0;
        memcpy(y, y0, sizeof y);
        while (t < 500 * T - 1e-9) {
            double r = hypot(y[0], y[1]);
            double h = variable ? eta * r * sqrt(r) : hfix;   /* h_n = eta r_n^(3/2) */
            verlet_step(&KEPLER, y, h);
            t += h;
            nsteps++;
            double dE = fabs(kep_E(y) + 0.5);
            if (t < 50 * T) first = fmax(first, dE);
            if (t >= 450 * T) last = fmax(last, dE);
        }
        ratio[variable] = last / first;
        printf("  %s (%.0f steps per orbit): max|dE| orbits 0-49: %.2e, 450-499: %.2e (ratio %.2f)\n",
               variable ? "h_n = eta r^(3/2), eta = 2pi/300" : "fixed h = 2pi/326              ",
               nsteps / 500.0, first, last, ratio[variable]);
    }
    CHECK(ratio[1] > 5, "variable-step Verlet drifts");
    CHECK(ratio[0] < 1.5, "fixed-step Verlet does not");
}

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");
    /* Discussion after Example 3.3: ratio column vs 1 - 11h/12 + 7h^2/8. */
    {
        for (int j = 0; j < 2; j++) {
            double h = j ? 0.01 : 0.1, e = exp(1.0);
            double ratio = (e - pow(1 + h, 1 / h)) / (e * h / 2), series = 1 - 11 * h / 12 + 7 * h * h / 8;
            printf("Euler global ratio at h = %.2f: measured %.7f, 1 - 11h/12 + 7h^2/8 = %.7f\n", h, ratio, series);
            if (j == 0) {
                CHECK_CLOSE(series, 0.9171, 1e-4, "two-term series 0.9171 at h = 0.1");
                CHECK_CLOSE(ratio, 0.9163, 1e-4, "measured ratio 0.9163 at h = 0.1");
            } else {
                CHECK(fabs(ratio - series) < 1e-6, "series agrees to six digits at h = 0.01");
            }
        }
    }
    /* Symplectic Euler invariant on the oscillator. */
    {
        const double h = 0.1;
        double y[2] = { 1.0, 0.0 }, I0 = 0.5, worstI = 0, worstH = 0;
        for (long i = 0; i < 10000; i++) {
            sympeuler_step(&HO, y, h);
            double Ii = 0.5 * (y[0] * y[0] + y[1] * y[1]) - h / 2 * y[0] * y[1];
            worstI = fmax(worstI, fabs(Ii - I0));
            worstH = fmax(worstH, fabs(ho_E(y) - 0.5));
        }
        printf("symplectic Euler, h = 0.1: max|dI| = %.1e, max|dH|/H = %.5f ((h/2)/(1 - h/2) = %.5f)\n",
               worstI, worstH / 0.5, (h / 2) / (1 - h / 2));
        CHECK(worstI < 1e-12, "symplectic Euler invariant conserved");
        CHECK_CLOSE(worstH / 0.5, (h / 2) / (1 - h / 2), 1e-5, "symplectic Euler energy error (h/2)/(1-h/2)");
    }
    /* Euler local error on y' = y at h = 0.1: exact 5.1709e-3. */
    CHECK_CLOSE(exp(0.1) - 1.1, 5.170918075647624e-3, 1e-15, "e^0.1 - 1.1");
    /* Verlet stability limit h = 2 for the oscillator; for omega: h omega < 2. */
    {
        double y[2] = { 1.0, 0.0 };
        integrate(&VERLET, &HO, y, 1.99, 10000);
        CHECK(hypot(y[0], y[1]) < 100, "Verlet bounded at h = 1.99");
        double z[2] = { 1.0, 0.0 };
        integrate(&VERLET, &HO, z, 2.01, 200);
        CHECK(hypot(z[0], z[1]) > 1e10, "Verlet blows up at h = 2.01");
    }
    /* Euler: number of steps to double the energy at h = 0.02: ln2 / ln(1+h^2). */
    {
        double n2 = log(2.0) / log(1 + 0.0004);
        printf("Euler energy doubles after %.0f steps (%.1f periods) at h = 0.02\n", n2, n2 * 0.02 / (2 * M_PI));
        CHECK_CLOSE(n2, 1733.2, 0.5 / 1733.2, "doubling steps");
        CHECK_CLOSE(n2 * 0.02 / (2 * M_PI), 5.5, 0.05, "5.5 periods");
        CHECK_CLOSE(log2(2.859248e5), 18.1, 0.05, "about 18 doublings in 100 periods");
    }
    /* Section 3.2.2 discussion: Euler's energy factor (1+h^2)^n ~ e^(n h^2), n h^2 ~ 4 pi. */
    {
        double nh2 = 31415 * 0.0004;
        printf("Euler, 100 periods at h = 0.02: n h^2 = %.5f (4 pi = %.5f), e^(4 pi) = %.4e\n",
               nh2, 4 * M_PI, exp(4 * M_PI));
        CHECK(fabs(nh2 - 4 * M_PI) < 1e-3, "n h^2 is very nearly 4 pi");
        CHECK_CLOSE(exp(4 * M_PI) / 2.87e5, 1.0, 2e-3, "e^(4 pi) = 2.87e5");
        CHECK(pow(1 + 0.0004, 31415) < exp(nh2), "ln(1 + h^2) < h^2 makes the exact factor smaller");
    }
    /* RK4 at h = 0.1: steps to lose 1% of the energy. */
    {
        double n1 = log(0.99) / log(1 - pow(0.1, 6) / 72 + pow(0.1, 8) / 576);
        printf("RK4 at h = 0.1 loses 1%% of the energy after %.3e steps\n", n1);
        CHECK_CLOSE(n1 / 7.24e5, 1.0, 2e-3, "RK4 1% loss steps");
        printf("  = %.0f periods\n", n1 * 0.1 / (2 * M_PI));
        CHECK(fabs(n1 * 0.1 / (2 * M_PI) - 11500) < 100, "about 11,500 periods");
    }
    /* Total time swept by Yoshida's substeps, in units of h. */
    {
        double w1 = yoshida_w1(), w0 = yoshida_w0();
        printf("Yoshida: sum |w| = %.4f (cost relative to forward time), w0 < 0: backward substep\n",
               2 * fabs(w1) + fabs(w0));
        CHECK_CLOSE(2 * fabs(w1) + fabs(w0), 4.4048, 1e-4, "sum of |weights|");
    }
    /* Lorenz-like growth: e^(0.9 * 30). */
    printf("e^(0.9*30) = %.2e, times 1e-16: %.1e; e^(0.9*45) * 1e-16 = %.0f\n",
           exp(27.0), exp(27.0) * 1e-16, exp(0.9 * 45) * 1e-16);
    CHECK(exp(0.9 * 45) * 1e-16 > 20 && exp(0.9 * 40) * 1e-16 < 1, "attractor-size error near t = 45");
    CHECK_CLOSE(exp(27.0) * 1e-16 / 5e-5, 1.0, 0.1, "about 5e-5 at t = 30");
    CHECK_CLOSE(exp(27.0) / 5.3e11, 1.0, 0.01, "e^27 = 5.3e11");
    /* Implicit Euler on the oscillator: energy factor (1+h^2)^(-n) at h = 0.02, n = 31415. */
    {
        double f = pow(1 + 0.0004, -31415.0);
        printf("implicit Euler energy factor after 31415 steps: %.3e\n", f);
        CHECK_CLOSE(f / 3.497e-6, 1.0, 1e-3, "implicit Euler energy factor");
    }
    /* Verlet at h = 2.01: 200 steps amplify by |lambda|^200 ~ 1e17. */
    {
        double tr = 2 - 2.01 * 2.01, lam = (fabs(tr) + sqrt(tr * tr - 4)) / 2;
        printf("Verlet h = 2.01: |lambda|^200 = %.2e\n", pow(lam, 200));
        CHECK(pow(lam, 200) > 1e17 && pow(lam, 200) < 1e18, "about 1e17 amplification");
    }
    /* RK4 area defect on the pendulum at (2, 0.3): O(h^6). */
    {
        double d[3];
        for (int j = 0; j < 3; j++) d[j] = rk4_pendulum_det(2.0, 0.3, 0.1 / (1 << j)) - 1;
        printf("RK4 det - 1 at (2, 0.3): %.2e %.2e %.2e  orders %.2f %.2f\n",
               d[0], d[1], d[2], log2(d[0] / d[1]), log2(d[1] / d[2]));
        CHECK_CLOSE(d[0], -6.22e-10, 0.01e-10, "RK4 det - 1 at h = 0.1");
        CHECK_CLOSE(d[1], -1.08e-11, 0.01e-11, "RK4 det - 1 at h = 0.05");
        CHECK_CLOSE(d[2], -1.78e-13, 0.01e-13, "RK4 det - 1 at h = 0.025");
        CHECK(fabs(log2(d[0] / d[1]) - 5.84) < 0.01 && fabs(log2(d[1] / d[2]) - 5.93) < 0.01, "orders 5.84, 5.93");
        CHECK(d[0] < 0 && d[1] < 0 && d[2] < 0, "RK4 contracts area");
        /* RK4 on the oscillator: |R(ih)|^2 - 1 = -h^6/72 + ... also O(h^6). */
        CHECK_CLOSE(1 - 0.9999986128, 1.4e-6, 0.05e-6, "Example 3.9: RK4 shrinks the disc by 1.4e-6");
    }
    /* Example 3.4 commentary: error ratios quoted in the text. */
    CHECK(fabs(1.41e-1 / 5.43e-4 - 250) < 15 && fabs(2.98e-1 / 1.16e-3 - 250) < 15, "symplectic Euler ~250x");
    CHECK(fabs(1.30e-7 / 1.85e-8 - 7) < 0.1, "RK4 7x better than Yoshida-4 at h = 0.025");
    CHECK(pow(0.025 / 5e-5, -4) * 1.85e-8 < 1e-18, "reference truncation error < 1e-18");
    CHECK(fabs(1.38e-3 / 1.57e-4 - 9) < 0.5, "adaptive run starts ~9x more accurate");
    CHECK(fabs(2.3354e-3 / 1.3579e-3 - 1.72) < 0.01, "bound pessimistic by < 2");
    CHECK(fabs(pow(1.01, 100) - 2.7048) < 1e-4, "1.01^100 = 2.70");
    CHECK_CLOSE((1 + 0.6) / (1 - 0.6), 4.0, 1e-12, "Kepler e = 0.6: perihelion/aphelion speed ratio 4");
    /* RK4 stable step for omega = 10: 2 sqrt 2 / 10. */
    CHECK_CLOSE(2 * sqrt(2.0) / 10, 0.2828, 1e-4, "RK4 h_max for omega = 10");
    /* Kepler crossover estimate: RK4's error grows linearly from ~0 to 1.71e-5 at ~500 orbits. */
    {
        double N = 500 * 3.66e-5 / 1.71e-5;
        printf("RK4 reaches Verlet's Kepler energy error after about %.0f orbits\n", N);
        CHECK(N > 1000 && N < 1100, "crossover ~ 10^3 orbits");
    }
    /* Yoshida from a turning point: q-component of the h^5 term vanishes. */
    {
        double dq[2], dp[2];
        for (int j = 0; j < 2; j++) {
            double h = 0.025 / (1 << j), y[2] = { 1.0, 0.0 }, r[2] = { 1.0, 0.0 };
            yoshida4_step(&PENDULUM, y, h);
            reference(&PENDULUM, r, h, 2000);
            dq[j] = fabs(y[0] - r[0]);
            dp[j] = fabs(y[1] - r[1]);
        }
        printf("Yoshida-4 local error at (1, 0): q-component order %.2f, p-component order %.2f\n",
               log2(dq[0] / dq[1]), log2(dp[0] / dp[1]));
        CHECK(fabs(log2(dq[0] / dq[1]) - 6) < 0.2, "q error O(h^6) at turning point");
        CHECK(fabs(log2(dp[0] / dp[1]) - 5) < 0.2, "p error O(h^5) at turning point");
    }
    /* Verlet phase error per period at h = 0.1: 2 pi h^2 / 24. */
    {
        double h = 0.1, th = acos(1 - h * h / 2);
        double perr = 2 * M_PI * (th / h - 1);
        printf("Verlet phase error per period at h = 0.1: %.5f rad (2 pi h^2/24 = %.5f)\n", perr, 2 * M_PI * h * h / 24);
        CHECK_CLOSE(perr, 2 * M_PI * h * h / 24, 2e-5, "phase error per period");
    }
}

int main(void)
{
    ex_euler_local();
    ex_local_order();
    ex_euler_global();
    ex_global_order();
    ex_stability();
    ex_rk4_amplification();
    ex_course_energy();
    ex_verlet_matrix();
    ex_area();
    ex_det_table();
    ex_reversibility();
    ex_yoshida();
    ex_one_step_shadow();
    ex_verlet_shadow();
    ex_pendulum_shadow();
    ex_kepler();
    ex_precession();
    ex_angular_momentum();
    ex_variable_step();
    exercise_answers();
    return book_finish(3);
}
