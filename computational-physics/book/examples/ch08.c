/* ============================================================================
 * ch08.c - worked examples of Chapter 8, "The Lorenz System and the Lyapunov
 * Spectrum". Every number the chapter quotes is printed here and checked
 * against an independent value: an exact identity of the Lorenz flow (the
 * constant divergence, the time-average identities, the zero exponent), a
 * closed form (fixed points, eigenvalues, the Hopf point), or a second method
 * (finite differences, Floquet multipliers, the course's own Benettin code).
 *
 * Build and run from computational-physics/:   make book-check CH=8
 * ========================================================================== */

/* Reuse the course's code: lorenz_rk4() is the integrator of main.c's
 * Chapter 8, so the butterfly-effect and Benettin numbers are the course's. */
#define main course_main
#include "../../main.c"
#undef main

#include <float.h>

#include "book_check.h"

/* ---------------------------------------------------------------------------
 * A three-dimensional flow with its Jacobian, and RK4 for the flow together
 * with k tangent vectors: y = (x[3], v1[3], ..., vk[3]).
 * ------------------------------------------------------------------------- */
typedef struct Flow Flow;
struct Flow {
    const char *name;
    void (*f)(const Flow *, const double *x, double *dx);        /* x' = f(x)   */
    void (*tangent)(const Flow *, const double *x, const double *v, double *dv);
    double sigma, rho, beta;                                      /* parameters  */
    double A[3][3];                                               /* linear flow */
};

static void lorenz_field(const Flow *fl, const double *x, double *f)
{
    f[0] = fl->sigma * (x[1] - x[0]);
    f[1] = x[0] * (fl->rho - x[2]) - x[1];
    f[2] = x[0] * x[1] - fl->beta * x[2];
}

/* v' = Df(x) v for the Lorenz flow. */
static void lorenz_tangent(const Flow *fl, const double *x, const double *v, double *dv)
{
    dv[0] = fl->sigma * (v[1] - v[0]);
    dv[1] = (fl->rho - x[2]) * v[0] - v[1] - x[0] * v[2];
    dv[2] = x[1] * v[0] + x[0] * v[1] - fl->beta * v[2];
}

/* A constant-coefficient linear flow x' = A x (its own tangent flow). */
static void linear_field(const Flow *fl, const double *x, double *f)
{
    for (int i = 0; i < 3; i++)
        f[i] = fl->A[i][0] * x[0] + fl->A[i][1] * x[1] + fl->A[i][2] * x[2];
}
static void linear_tangent(const Flow *fl, const double *x, const double *v, double *dv)
{
    (void)x;
    linear_field(fl, v, dv);
}

static Flow lorenz(double rho)
{
    Flow fl = { "Lorenz", lorenz_field, lorenz_tangent, 10.0, rho, 8.0 / 3.0, { { 0 } } };
    return fl;
}

#define MAXY (3 + 3 * 3)

static void flow_rhs(const Flow *fl, int k, const double *y, double *dy)
{
    fl->f(fl, y, dy);
    for (int j = 0; j < k; j++) fl->tangent(fl, y, y + 3 + 3 * j, dy + 3 + 3 * j);
}

/* One classical Runge-Kutta step for the state and k tangent vectors. */
static void rk4_flow(const Flow *fl, int k, double *y, double h)
{
    double k1[MAXY], k2[MAXY], k3[MAXY], k4[MAXY], t[MAXY];
    int n = 3 + 3 * k;
    flow_rhs(fl, k, y, k1);
    for (int i = 0; i < n; i++) t[i] = y[i] + h / 2 * k1[i];
    flow_rhs(fl, k, t, k2);
    for (int i = 0; i < n; i++) t[i] = y[i] + h / 2 * k2[i];
    flow_rhs(fl, k, t, k3);
    for (int i = 0; i < n; i++) t[i] = y[i] + h * k3[i];
    flow_rhs(fl, k, t, k4);
    for (int i = 0; i < n; i++) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
}

static void run(const Flow *fl, int k, double *y, double h, long steps)
{
    for (long n = 0; n < steps; n++) rk4_flow(fl, k, y, h);
}

static double dot3(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static double norm3(const double *a) { return sqrt(dot3(a, a)); }
static double dist3(const double *a, const double *b)
{
    double d[3] = { a[0] - b[0], a[1] - b[1], a[2] - b[2] };
    return norm3(d);
}

/* Modified Gram-Schmidt on the k tangent vectors stored in y; adds
 * log |r_jj| to logr[j]. This is the QR step of the Benettin method. */
static void gram_schmidt(double *y, int k, double *logr)
{
    for (int j = 0; j < k; j++) {
        double *v = y + 3 + 3 * j;
        for (int m = 0; m < j; m++) {
            double *u = y + 3 + 3 * m;
            double pr = dot3(v, u);
            for (int i = 0; i < 3; i++) v[i] -= pr * u[i];
        }
        double nv = norm3(v);
        logr[j] += log(nv);
        for (int i = 0; i < 3; i++) v[i] /= nv;
    }
}

static void set_identity_tangents(double *y)
{
    for (int j = 0; j < 3; j++)
        for (int i = 0; i < 3; i++) y[3 + 3 * j + i] = (i == j);
}

/* The Lyapunov spectrum: 'steps' RK4 steps of size h, re-orthonormalizing
 * every 'every' steps. y holds the state and three tangent vectors. */
static void lyapunov_spectrum(const Flow *fl, double *y, double h, long steps, long every,
                              double lam[3])
{
    double logr[3] = { 0, 0, 0 };
    for (long n = 1; n <= steps; n++) {
        rk4_flow(fl, 3, y, h);
        if (n % every == 0 || n == steps) gram_schmidt(y, 3, logr);
    }
    for (int j = 0; j < 3; j++) lam[j] = logr[j] / (steps * h);
}

/* ---------------------------------------------------------------------------
 * Fixed points and their linearization.
 * p(l) = l^3 + a l^2 + b l + c is the characteristic polynomial at C+-.
 * ------------------------------------------------------------------------- */
typedef struct { double real, re, im; } CubicRoots;   /* one real root, pair re +- i im */

static CubicRoots cubic_roots(double a, double b, double c)
{
    double lo = -1000, hi = 0;                       /* p(lo) < 0 < p(0) = c */
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi);
        double p = ((mid + a) * mid + b) * mid + c;
        if (p > 0) hi = mid; else lo = mid;
    }
    double r = 0.5 * (lo + hi);
    double B = a + r, C = b + r * (a + r);           /* l^2 + B l + C = 0 */
    CubicRoots cr = { r, -B / 2, sqrt(fmax(C - B * B / 4, 0.0)) };
    return cr;
}

static CubicRoots cplus_roots(const Flow *fl)
{
    double s = fl->sigma, r = fl->rho, be = fl->beta;
    return cubic_roots(s + be + 1, be * (s + r), 2 * s * be * (r - 1));
}

static double det3(double M[3][3])
{
    return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
         - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
         + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
}

/* Tangent matrix M(t): columns are the evolved tangent vectors. */
static void tangent_matrix(const double *y, double M[3][3])
{
    for (int j = 0; j < 3; j++)
        for (int i = 0; i < 3; i++) M[i][j] = y[3 + 3 * j + i];
}

/* ---------------------------------------------------------------------------
 * Benettin's two-trajectory method with the course's integrator.
 * Renormalizes every 'every' steps to distance d0; returns lambda_1.
 * ------------------------------------------------------------------------- */
static double benettin(const double *start, double d0, long steps, long every, double dt)
{
    double r[3] = { start[0], start[1], start[2] };
    double p[3] = { r[0] + d0, r[1], r[2] };
    double sum_log = 0.0;
    for (long i = 1; i <= steps; i++) {
        lorenz_rk4(r, dt);
        lorenz_rk4(p, dt);
        if (i % every == 0) {
            double d = dist3(r, p);
            sum_log += log(d / d0);
            for (int j = 0; j < 3; j++) p[j] = r[j] + (p[j] - r[j]) * (d0 / d);
        }
    }
    return sum_log / (steps * dt);
}

/* A point on the attractor: the course's start (1,1,1) after 2000 steps. */
static void attractor_point(double *s)
{
    s[0] = s[1] = s[2] = 1.0;
    for (int i = 0; i < 2000; i++) lorenz_rk4(s, 0.005);
}

/* Spectrum state shared by Examples 8.16-8.20 (the THEORY.md run). */
static double g_lam[3];
/* Values reused by the exercise answers at the end. */
static double g_le50, g_rho1, g_std500, g_mu2, g_mu3, g_Tp, g_err5, g_bias[3];

static double mean_of(const double *a, int n)
{
    double m = 0;
    for (int i = 0; i < n; i++) m += a[i];
    return m / n;
}
static double std_of(const double *a, int n)
{
    double m = mean_of(a, n), s = 0;
    for (int i = 0; i < n; i++) s += (a[i] - m) * (a[i] - m);
    return sqrt(s / (n - 1));
}

/* Exact time of the next crossing of z = zc (upward) after state y, found by
 * shrinking the last RK4 step (bisection on the step size). */
static double crossing_step(const Flow *fl, const double *y, double h, double zc, double *out)
{
    double lo = 0, hi = h;
    for (int it = 0; it < 60; it++) {
        double mid = 0.5 * (lo + hi), t[3] = { y[0], y[1], y[2] };
        rk4_flow(fl, 0, t, mid);
        if (t[2] < zc) lo = mid; else hi = mid;
    }
    for (int i = 0; i < 3; i++) out[i] = y[i];
    rk4_flow(fl, 0, out, 0.5 * (lo + hi));
    return 0.5 * (lo + hi);
}

/* ========================================================================= */
int main(void)
{
    const double TRACE = -(10.0 + 1.0 + 8.0 / 3.0);   /* div f = -41/3 */
    Flow L28 = lorenz(28.0);

    /* ------------------------------------------------------------------ */
    example("8.1", "the three fixed points");
    {
        double c = sqrt(L28.beta * (L28.rho - 1));
        double Cp[3] = { c, c, L28.rho - 1 }, Cm[3] = { -c, -c, L28.rho - 1 }, O[3] = { 0, 0, 0 };
        double fp[3], fm[3], fo[3];
        L28.f(&L28, Cp, fp);
        L28.f(&L28, Cm, fm);
        L28.f(&L28, O, fo);
        printf("C+ = (%.6f, %.6f, %.1f)   C- = (%.6f, %.6f, %.1f)\n", Cp[0], Cp[1], Cp[2], Cm[0], Cm[1], Cm[2]);
        printf("|f(C+)| = %.1e   |f(C-)| = %.1e   |f(0)| = %.1e\n", norm3(fp), norm3(fm), norm3(fo));
        CHECK_CLOSE(c, sqrt(72.0), 1e-15, "sqrt(beta(rho-1)) = sqrt(72)");
        CHECK_CLOSE(c, 8.485281, 5e-7, "printed value of C+");
        CHECK(norm3(fp) < 1e-13 && norm3(fm) < 1e-13 && norm3(fo) == 0.0, "fixed points are zeros of f");
    }

    /* ------------------------------------------------------------------ */
    example("8.2", "the divergence is the same everywhere");
    {
        const double pts[3][3] = { { 1, 2, 3 }, { -5, 7, 20 }, { 12.3, -4.5, 40.1 } };
        double maxdev = 0;
        for (int p = 0; p < 3; p++) {
            double div = 0, e = 1e-4;
            for (int i = 0; i < 3; i++) {
                double xp[3], xm[3], fp[3], fm[3];
                for (int m = 0; m < 3; m++) xp[m] = xm[m] = pts[p][m];
                xp[i] += e;
                xm[i] -= e;
                L28.f(&L28, xp, fp);
                L28.f(&L28, xm, fm);
                div += (fp[i] - fm[i]) / (2 * e);
            }
            printf("x = (%5.1f, %5.1f, %5.1f)   div f = %.10f\n", pts[p][0], pts[p][1], pts[p][2], div);
            maxdev = fmax(maxdev, fabs(div - TRACE));
        }
        printf("-(sigma + 1 + beta) = -41/3 = %.10f\n", TRACE);
        printf("volume factor per unit time exp(-41/3) = %.3e\n", exp(TRACE));
        CHECK(maxdev < 1e-9, "finite-difference divergence equals -41/3 (dev %.1e)", maxdev);
        CHECK_CLOSE(exp(TRACE), 1.160e-6, 1e-9, "exp(-41/3)");
    }

    /* ------------------------------------------------------------------ */
    example("8.3", "the origin is a saddle");
    {
        double s = L28.sigma, r = L28.rho, be = L28.beta;
        double disc = (s + 1) * (s + 1) + 4 * s * (r - 1);
        double lp = (-(s + 1) + sqrt(disc)) / 2, lm = (-(s + 1) - sqrt(disc)) / 2;
        printf("discriminant (sigma+1)^2 + 4 sigma (rho-1) = %.0f\n", disc);
        printf("eigenvalues at 0: %.4f  %.4f  %.4f\n", lp, -be, lm);
        /* Independent: the growth rate of a tiny displacement from the origin. */
        double x[3] = { 1e-12, 0, 0 };
        run(&L28, 0, x, 0.001, 1000);                 /* align, t = 1 */
        double n1 = norm3(x);
        run(&L28, 0, x, 0.001, 1000);                 /* t = 2 */
        double rate = log(norm3(x) / n1);
        printf("measured growth rate of a 1e-12 displacement, t = 1..2: %.4f\n", rate);
        CHECK_CLOSE(disc, 1201.0, 1e-12, "discriminant 1201");
        CHECK_CLOSE(lp, 11.8277, 5e-5, "lambda_+ printed");
        CHECK_CLOSE(lm, -22.8277, 5e-5, "lambda_- printed");
        CHECK_CLOSE(lp + lm, -(s + 1), 1e-12, "trace of the x-y block");
        CHECK_CLOSE(lp * lm, -s * (r - 1), 1e-10, "determinant of the x-y block");
        CHECK_CLOSE(rate, lp, 1e-4, "measured growth rate = lambda_+");
    }

    /* ------------------------------------------------------------------ */
    example("8.4", "stability of C+ and the Hopf point");
    {
        CubicRoots cr = cplus_roots(&L28);
        printf("rho = 28: l^3 + %.4f l^2 + %.4f l + %.1f = 0\n", 41.0 / 3, 8.0 / 3 * 38, 2 * 10 * 8.0 / 3 * 27);
        printf("roots: %.4f   %.4f +- %.4f i\n", cr.real, cr.re, cr.im);
        double rhoH = 10.0 * (10.0 + 8.0 / 3 + 3) / (10.0 - 8.0 / 3 - 1);
        Flow LH = lorenz(rhoH);
        CubicRoots ch = cplus_roots(&LH);
        printf("rho_H = sigma(sigma+beta+3)/(sigma-beta-1) = 470/19 = %.4f\n", rhoH);
        printf("at rho_H: roots %.4f   %.1e +- %.4f i   (omega^2 = beta(sigma+rho_H) = %.4f)\n",
               ch.real, fabs(ch.re), ch.im, 8.0 / 3 * (10 + rhoH));
        CHECK_CLOSE(cr.real + 2 * cr.re, TRACE, 1e-10, "sum of roots = -(sigma+beta+1)");
        CHECK_CLOSE(cr.real * (cr.re * cr.re + cr.im * cr.im), -2 * 10 * 8.0 / 3 * 27, 1e-10,
                    "product of roots = -2 sigma beta (rho-1)");
        CHECK_CLOSE(cr.real, -13.8546, 5e-5, "real root printed");
        CHECK_CLOSE(cr.re, 0.0940, 5e-5, "real part printed");
        CHECK_CLOSE(cr.im, 10.1945, 5e-5, "imaginary part printed");
        CHECK_CLOSE(rhoH, 470.0 / 19.0, 1e-13, "rho_H = 470/19");
        CHECK(fabs(ch.re) < 1e-9, "complex pair is on the imaginary axis at rho_H");
        CHECK_CLOSE(ch.real, TRACE, 1e-9, "at rho_H the real root is -(sigma+beta+1)");
        CHECK_CLOSE(ch.im * ch.im, 8.0 / 3 * (10 + rhoH), 1e-9, "omega^2 = beta(sigma + rho_H)");
    }

    /* ------------------------------------------------------------------ */
    example("8.5", "RK4 is fourth order on the Lorenz flow");
    {
        double x0[3];
        attractor_point(x0);
        double ref[3] = { x0[0], x0[1], x0[2] };
        run(&L28, 0, ref, 0.5 / 16000, 16000);         /* t = 0.5 */
        double hs[4] = { 0.04, 0.02, 0.01, 0.005 }, err[4];
        for (int m = 0; m < 4; m++) {
            double y[3] = { x0[0], x0[1], x0[2] };
            long n = (long)(0.5 / hs[m] + 0.5);
            run(&L28, 0, y, hs[m], n);
            err[m] = dist3(y, ref);
            printf("h = %.3f   |x(0.5) - x_ref(0.5)| = %.3e%s", hs[m], err[m], m ? "" : "\n");
            if (m) printf("   ratio %6.2f  order %.2f\n", err[m - 1] / err[m], log2(err[m - 1] / err[m]));
        }
        CHECK(log2(err[0] / err[1]) > 8, "h = 0.04 is outside the asymptotic regime");
        CHECK_CLOSE(log2(err[1] / err[2]), 4.0, 0.02, "observed order 4 (h = 0.02 -> 0.01)");
        CHECK_CLOSE(log2(err[2] / err[3]), 4.0, 0.02, "observed order 4 (h = 0.01 -> 0.005)");
        g_err5 = err[3];
    }

    /* ------------------------------------------------------------------ */
    example("8.6", "exact time averages on the attractor");
    {
        double y[3];
        attractor_point(y);
        const double h = 0.005;
        const long N = 200000;                          /* T = 1000 */
        double sx = 0, sy = 0, sz = 0, sxx = 0, sxy = 0, syy = 0, szz = 0, xmax = 0, zmin = 1e9, zmax = 0;
        for (long n = 0; n < N; n++) {
            lorenz_rk4(y, h);
            sx += y[0]; sy += y[1]; sz += y[2];
            sxx += y[0] * y[0]; sxy += y[0] * y[1]; syy += y[1] * y[1]; szz += y[2] * y[2];
            xmax = fmax(xmax, fabs(y[0])); zmin = fmin(zmin, y[2]); zmax = fmax(zmax, y[2]);
        }
        sx /= N; sy /= N; sz /= N; sxx /= N; sxy /= N; syy /= N; szz /= N;
        const double be = 8.0 / 3;
        printf("T = 1000:  <x> = %.3f  <y> = %.3f  <z> = %.3f\n", sx, sy, sz);
        printf("<x^2> = %.3f   <xy> = %.3f   beta<z> = %.3f\n", sxx, sxy, be * sz);
        printf("<y^2> = %.3f   rho<xy> - beta<z^2> = %.3f\n", syy, 28 * sxy - be * szz);
        printf("sigma<x^2> + <y^2> + beta<z^2> = %.2f   beta(rho+sigma)<z> = %.2f\n",
               10 * sxx + syy + be * szz, be * 38 * sz);
        printf("range: |x| <= %.2f,  %.2f <= z <= %.2f\n", xmax, zmin, zmax);
        CHECK(fabs(sxx / (be * sz) - 1) < 2e-3 && fabs(sxy / (be * sz) - 1) < 2e-3,
              "<x^2> = <xy> = beta<z> to 0.2%%");
        CHECK(fabs(syy / (28 * sxy - be * szz) - 1) < 1e-2, "<y^2> = rho<xy> - beta<z^2> to O(1/T)");
        CHECK(fabs((10 * sxx + syy + be * szz) / (be * 38 * sz) - 1) < 2e-3, "energy-like identity");
        CHECK(fabs(sx - sy) < 0.01, "<x> = <y>");
        CHECK(fabs(sx) < 1.0, "<x> small by the x -> -x symmetry");
    }

    /* ------------------------------------------------------------------ */
    double lam_ref = 0.9055;                            /* THEORY.md spectrum, checked in 8.16 */
    example("8.7", "twin trajectories 1e-8 apart");
    {
        const double dt = 0.005;
        double a[3] = { 1.0, 1.0, 1.0 }, b[3] = { 1.0 + 1e-8, 1.0, 1.0 };
        double t_order1 = -1;
        for (int i = 0; i < 20000; i++) {
            lorenz_rk4(a, dt);
            lorenz_rk4(b, dt);
            double d = dist3(a, b);
            if ((i + 1) % 1000 == 0 && (i + 1) <= 5000)
                printf("t = %4.1f   |a - b| = %.3e\n", (i + 1) * dt, d);
            if (d > 1.0 && t_order1 < 0) { t_order1 = i * dt; break; }
        }
        printf("first |a - b| > 1 at t = %.1f  (ln(1e8)/lambda_1 = %.1f)\n", t_order1, log(1e8) / lam_ref);
        CHECK_CLOSE(t_order1, 27.7, 0.05, "the course's butterfly time 27.7");
        CHECK(t_order1 > log(1e8) / lam_ref, "butterfly time exceeds the linear horizon");
    }

    /* ------------------------------------------------------------------ */
    example("8.8", "ensemble growth of the log separation");
    {
        /* 64 reference points spread along the attractor, each with a twin
         * displaced by 1e-10 along x; average ln d over the ensemble. */
        enum { NP = 64 };
        double A[NP][3], B[NP][3];
        double s[3];
        attractor_point(s);
        for (int p = 0; p < NP; p++) {
            for (int i = 0; i < 400; i++) lorenz_rk4(s, 0.005);   /* 2 time units apart */
            for (int m = 0; m < 3; m++) A[p][m] = B[p][m] = s[m];
            B[p][0] += 1e-10;
        }
        const double dt = 0.005;
        double tfit[64], lfit[64];
        int nf = 0;
        printf("   t   <ln d>    <ln d>/ln 10\n");
        for (int i = 1; i <= 6000; i++) {
            double avg = 0;
            for (int p = 0; p < NP; p++) {
                lorenz_rk4(A[p], dt);
                lorenz_rk4(B[p], dt);
                avg += log(dist3(A[p], B[p]));
            }
            avg /= NP;
            if (i % 200 == 0 && i * dt >= 2 && i * dt <= 16) { tfit[nf] = i * dt; lfit[nf] = avg; nf++; }
            if (i % 1000 == 0) printf("%4.0f   %7.3f   %6.2f\n", i * dt, avg, avg / log(10.0));
        }
        double mt = mean_of(tfit, nf), ml = mean_of(lfit, nf), sxy = 0, sxx = 0;
        for (int k = 0; k < nf; k++) { sxy += (tfit[k] - mt) * (lfit[k] - ml); sxx += (tfit[k] - mt) * (tfit[k] - mt); }
        double slope = sxy / sxx;
        printf("least-squares slope of <ln d> for 2 <= t <= 16: %.3f\n", slope);
        CHECK(fabs(slope - lam_ref) < 0.05, "ensemble slope = lambda_1 to 0.05 (got %.3f)", slope);
    }

    /* ------------------------------------------------------------------ */
    double lam_course;
    example("8.9", "Benettin renormalization, the course's run");
    {
        double r0[3];
        attractor_point(r0);
        lam_course = benettin(r0, 1e-8, 100000, 1, 0.005);
        printf("d0 = 1e-8, renormalize every step, T = 500:  lambda_1 = %.3f\n", lam_course);
        CHECK_CLOSE(lam_course, 0.898, 5e-4, "the course's 0.898");
        CHECK_CLOSE(lam_course, 0.906, 0.05, "literature value 0.906");
    }

    /* ------------------------------------------------------------------ */
    example("8.10", "choosing d0 and the renormalization interval");
    {
        double r0[3];
        attractor_point(r0);
        double d0s[4] = { 1e-12, 1e-8, 1e-4, 3.0 }, ld[4];
        for (int m = 0; m < 4; m++) {
            ld[m] = benettin(r0, d0s[m], 100000, 1, 0.005);
            printf("d0 = %.0e  every step     lambda_1 = %.4f\n", d0s[m], ld[m]);
        }
        long ev[4] = { 200, 2000, 5000, 10000 };
        double le[4];
        for (int m = 0; m < 4; m++) {
            le[m] = benettin(r0, 1e-8, 100000, ev[m], 0.005);
            printf("d0 = 1e-08  every %2.0f time units  lambda_1 = %.4f\n", ev[m] * 0.005, le[m]);
        }
        CHECK(fabs(ld[0] - ld[1]) < 2e-3 && fabs(ld[2] - ld[1]) < 2e-3, "d0 from 1e-12 to 1e-4 agree to 2e-3");
        CHECK(ld[3] < ld[1] - 0.02, "d0 = 3 is in the nonlinear regime and underestimates");
        CHECK(fabs(le[0] - ld[1]) < 0.01, "renormalizing every time unit is as good as every step");
        CHECK(le[2] < ld[1] - 0.03, "renormalizing every 25 time units saturates");
        CHECK(le[3] < 0.6 * ld[1], "renormalizing every 50 time units saturates badly");
        g_le50 = le[3];
    }

    /* ------------------------------------------------------------------ */
    example("8.11", "the prediction horizon");
    {
        double tH = log(1.0 / 1e-8) / lam_course, tH2 = log(1.0 / 1e-8) / lam_ref;
        printf("delta0 = 1e-8, Delta = 1:  t_pred = ln(1e8)/lambda_1 = %.1f (lambda_1 = %.3f), %.1f (lambda_1 = %.4f)\n",
               tH, lam_course, tH2, lam_ref);
        printf("10x better data buys ln(10)/lambda_1 = %.2f time units\n", log(10.0) / lam_course);
        printf("1e-16 initial error (machine epsilon) gives t_pred = %.1f\n", log(1e16) / lam_course);
        CHECK_CLOSE(tH, 8 * log(10.0) / 0.898, 0.02, "ln(1e8)/0.898");
        CHECK_CLOSE(tH, 20.5, 0.05, "printed 20.5");
        CHECK_CLOSE(log(10.0) / lam_course, 2.56, 0.005, "printed 2.56");
        CHECK_CLOSE(log(1e16) / lam_course, 41.0, 0.05, "printed 41.0");
    }

    /* ------------------------------------------------------------------ */
    example("8.12", "finite-time exponents fluctuate");
    {
        double r[3], v[3] = { 1, 0, 0 };
        attractor_point(r);
        /* One tangent vector, normalized every step; 500 windows of 1 time unit,
         * then four 500-unit blocks of the same run continued. */
        Flow fl = L28;
        double y[6];
        for (int i = 0; i < 3; i++) { y[i] = r[i]; y[3 + i] = v[i]; }
        static double win[2000];
        int nw = 0, nneg = 0;
        double total = 0;
        for (int w = 0; w < 2000; w++) {
            double s = 0;
            for (int i = 0; i < 200; i++) {
                rk4_flow(&fl, 1, y, 0.005);
                double nv = norm3(y + 3);
                s += log(nv);
                for (int m = 0; m < 3; m++) y[3 + m] /= nv;
            }
            win[nw++] = s;
            total += s;
            if (s < 0) nneg++;
        }
        double mn = win[0], mx = win[0];
        for (int w = 0; w < nw; w++) { mn = fmin(mn, win[w]); mx = fmax(mx, win[w]); }
        double blocks[4];
        for (int b = 0; b < 4; b++) blocks[b] = mean_of(win + 500 * b, 500);
        printf("2000 windows of tau = 1: mean %.4f  std %.3f  min %.3f  max %.3f  negative %.1f%%\n",
               mean_of(win, nw), std_of(win, nw), mn, mx, 100.0 * nneg / nw);
        printf("four blocks of 500: %.4f %.4f %.4f %.4f   spread (std/mean) %.1f%%\n",
               blocks[0], blocks[1], blocks[2], blocks[3], 100 * std_of(blocks, 4) / mean_of(blocks, 4));
        double m0 = mean_of(win, nw), c0 = 0, c1 = 0;
        for (int w = 0; w < nw; w++) c0 += (win[w] - m0) * (win[w] - m0);
        for (int w = 0; w + 1 < nw; w++) c1 += (win[w] - m0) * (win[w + 1] - m0);
        printf("lag-1 correlation of consecutive windows: %.2f\n", c1 / c0);
        g_rho1 = c1 / c0;
        g_std500 = std_of(win, nw) / sqrt(500.0);
        printf("std of a 500-unit mean if windows were independent: %.4f\n", std_of(win, nw) / sqrt(500.0));
        CHECK_CLOSE(mean_of(win, nw), total / 2000, 1e-12, "mean of windows = long-time exponent");
        CHECK(fabs(mean_of(win, nw) - lam_ref) < 0.01, "2000-unit mean agrees with 0.9055");
        CHECK(std_of(win, nw) > 0.5 && nneg > 0, "finite-time exponents fluctuate strongly");
        CHECK(std_of(blocks, 4) / mean_of(blocks, 4) < 0.03, "500-unit blocks agree to a few percent");
        CHECK(c1 / c0 < -0.2, "consecutive windows are anticorrelated");
    }

    /* ------------------------------------------------------------------ */
    example("8.13", "the variational equation against finite differences");
    {
        double x0[3];
        attractor_point(x0);
        double y[12];
        for (int i = 0; i < 3; i++) y[i] = x0[i];
        set_identity_tangents(y);
        run(&L28, 3, y, 0.001, 1000);                    /* t = 1 */
        double M[3][3], maxrel = 0, eps = 1e-6;
        tangent_matrix(y, M);
        for (int j = 0; j < 3; j++) {
            double xp[3] = { x0[0], x0[1], x0[2] }, xm[3] = { x0[0], x0[1], x0[2] };
            xp[j] += eps;
            xm[j] -= eps;
            run(&L28, 0, xp, 0.001, 1000);
            run(&L28, 0, xm, 0.001, 1000);
            double col[3], cn = 0, dn = 0;
            for (int i = 0; i < 3; i++) {
                col[i] = (xp[i] - xm[i]) / (2 * eps);
                cn += col[i] * col[i];
                dn += (col[i] - M[i][j]) * (col[i] - M[i][j]);
            }
            maxrel = fmax(maxrel, sqrt(dn / cn));
        }
        printf("tangent propagator M(1), first row: %.5f %.5f %.5f\n", M[0][0], M[0][1], M[0][2]);
        printf("max column error vs central differences (eps = 1e-6): %.1e\n", maxrel);
        CHECK(maxrel < 1e-6, "tangent propagator equals the derivative of the flow map");
    }

    /* ------------------------------------------------------------------ */
    example("8.14", "Liouville's formula and its numerical limit");
    {
        double x0[3];
        attractor_point(x0);
        double ts[4] = { 0.5, 1, 2, 3 };
        double okdet = 1;
        for (int m = 0; m < 4; m++) {
            double y[12];
            for (int i = 0; i < 3; i++) y[i] = x0[i];
            set_identity_tangents(y);
            run(&L28, 3, y, 0.001, (long)(ts[m] * 1000 + 0.5));
            double M[3][3];
            tangent_matrix(y, M);
            double d = det3(M), ex = exp(TRACE * ts[m]);
            printf("t = %.1f   det M = %+.4e   exp(-41t/3) = %.4e   ratio %.6f\n", ts[m], d, ex, d / ex);
            if (m < 2) okdet = okdet && fabs(d / ex - 1) < 1e-6;
            if (m == 3) CHECK(fabs(d / ex - 1) > 0.1, "at t = 3 cofactor expansion of det M has lost all accuracy");
        }
        CHECK(okdet, "det M(t) = exp(-41 t/3) to 1e-6 for t <= 1");
    }

    /* ------------------------------------------------------------------ */
    example("8.15", "collapse onto the dominant direction");
    {
        double x0[3];
        attractor_point(x0);
        double ts[6] = { 0.5, 1, 1.5, 2, 2.5, 3 };
        printf("  t    angle(v1,v2)  ln r33/t: one QR at end   QR every step\n");
        int okA = 1, okB = 1;
        for (int m = 0; m < 6; m++) {
            long n = (long)(ts[m] / 0.001 + 0.5);
            double y[12], z[12], la[3] = { 0, 0, 0 }, lb[3] = { 0, 0, 0 };
            for (int i = 0; i < 3; i++) y[i] = z[i] = x0[i];
            set_identity_tangents(y);
            set_identity_tangents(z);
            for (long k = 0; k < n; k++) {
                rk4_flow(&L28, 3, y, 0.001);
                rk4_flow(&L28, 3, z, 0.001);
                gram_schmidt(z, 3, lb);
            }
            double c = dot3(y + 3, y + 6) / (norm3(y + 3) * norm3(y + 6));
            double ang = acos(fmin(1.0, fabs(c)));
            gram_schmidt(y, 3, la);
            printf("%4.1f   %10.2e   %12.5f          %10.5f\n", ts[m], ang, la[2] / ts[m], lb[2] / ts[m]);
            if (ts[m] <= 1.5) okA = okA && fabs(la[2] - lb[2]) < 1e-3;
            if (ts[m] >= 3.0) okB = okB && fabs(la[2] - lb[2]) > 1.0;
        }
        CHECK(okA, "one final QR recovers lambda_3 for t <= 1.5");
        CHECK(okB, "by t = 3 the third direction is lost to round-off");
        CHECK_CLOSE(log(1e16) / 15.476, 2.38, 0.005, "estimate ln(1e16)/(l1 - l3)");
    }

    /* ------------------------------------------------------------------ */
    example("8.16", "the full Lyapunov spectrum at t = 1000");
    double lam2_at[4];
    {
        double y[12] = { 1, 1, 1 };
        run(&L28, 3, y, 0.01, 1000);                     /* transient; tangents still zero */
        set_identity_tangents(y);
        const double h = 0.005;
        const long steps = 200000;
        double logr[3] = { 0, 0, 0 };
        long marks[4] = { 20000, 50000, 100000, 200000 };
        int mk = 0;
        for (long n = 1; n <= steps; n++) {
            rk4_flow(&L28, 3, y, h);
            gram_schmidt(y, 3, logr);
            if (mk < 4 && n == marks[mk]) lam2_at[mk++] = logr[1] / (n * h);
        }
        for (int j = 0; j < 3; j++) g_lam[j] = logr[j] / (steps * h);
        double sum = g_lam[0] + g_lam[1] + g_lam[2];
        printf("Lyapunov spectrum (t = 1000): %.4f  %.4f  %.4f   sum = %.6f (trace = %.6f)\n",
               g_lam[0], g_lam[1], g_lam[2], sum, TRACE);
        CHECK_CLOSE(g_lam[0], 0.9055, 5e-5, "THEORY.md lambda_1 = 0.9055");
        CHECK_CLOSE(g_lam[1], -0.0014, 5e-5, "THEORY.md lambda_2 = -0.0014");
        CHECK_CLOSE(g_lam[2], -14.5707, 5e-5, "THEORY.md lambda_3 = -14.5707");
        CHECK_CLOSE(g_lam[0], 0.906, 0.02, "literature lambda_1");
        CHECK_CLOSE(g_lam[0], lam_course, 0.02, "agrees with the course's Benettin value");
        CHECK_CLOSE(sum, TRACE, 2e-5, "sum = divergence");
    }

    /* ------------------------------------------------------------------ */
    example("8.17", "calibration on a linear flow");
    {
        Flow lin = { "linear", linear_field, linear_tangent, 0, 0, 0,
                     { { -10, 10, 0 }, { 28, -1, 0 }, { 0, 0, -8.0 / 3 } } };
        double lp = (-11 + sqrt(1201.0)) / 2, lm = (-11 - sqrt(1201.0)) / 2;
        double y[12] = { 0, 0, 0 }, lam[3], g[3];
        set_identity_tangents(y);                        /* e_x, e_y, e_z */
        lyapunov_spectrum(&lin, y, 0.001, 100000, 1, lam);
        printf("v' = Df(0) v, T = 100, start e_x e_y e_z:   %.6f  %.6f  %.6f\n", lam[0], lam[1], lam[2]);
        CHECK_CLOSE(lam[1], lm, 1e-4, "coordinate start: span(e_x, e_y) is invariant, lambda_2 = lambda_-");
        CHECK_CLOSE(lam[2], -8.0 / 3, 1e-4, "coordinate start: e_z gives -beta");
        const double V[3][3] = { { 1, 0.3, 0.2 }, { -0.4, 1, 0.5 }, { 0.6, -0.7, 1 } };   /* generic */
        for (int j = 0; j < 3; j++)
            for (int i = 0; i < 3; i++) y[3 + 3 * j + i] = V[j][i];
        g[0] = g[1] = g[2] = 0;
        gram_schmidt(y, 3, g);
        lyapunov_spectrum(&lin, y, 0.001, 100000, 1, lam);
        printf("v' = Df(0) v, T = 100, generic start:      %.6f  %.6f  %.6f\n", lam[0], lam[1], lam[2]);
        printf("eigenvalues of Df(0):                      %.6f  %.6f  %.6f\n", lp, -8.0 / 3, lm);
        CHECK_CLOSE(lam[0], lp, 1e-3, "lambda_1 = (-11 + sqrt 1201)/2");
        CHECK_CLOSE(lam[1], -8.0 / 3, 0.02, "lambda_2 = -beta up to the O(1/T) start-up bias");
        CHECK_CLOSE(lam[2], lm, 0.02, "lambda_3 = (-11 - sqrt 1201)/2 up to the O(1/T) bias");
        CHECK_CLOSE(lam[0] + lam[1] + lam[2], -41.0 / 3, 1e-7, "sum = trace exactly, start-up bias cancels");
    }

    /* ------------------------------------------------------------------ */
    example("8.18", "the zero exponent is the flow direction");
    {
        double x0[3];
        attractor_point(x0);
        double y[6], f0[3], f1[3];
        L28.f(&L28, x0, f0);
        for (int i = 0; i < 3; i++) { y[i] = x0[i]; y[3 + i] = f0[i]; }
        run(&L28, 1, y, 0.001, 1000);
        L28.f(&L28, y, f1);
        double dv[3] = { y[3] - f1[0], y[4] - f1[1], y[5] - f1[2] };
        printf("v(0) = f(x0): |v(1) - f(x(1))| / |f(x(1))| = %.1e\n", norm3(dv) / norm3(f1));
        printf("lambda_2 estimate at T = 100, 250, 500, 1000: %.4f  %.4f  %.4f  %.4f\n",
               lam2_at[0], lam2_at[1], lam2_at[2], lam2_at[3]);
        CHECK(norm3(dv) / norm3(f1) < 1e-8, "the tangent vector f(x0) is carried to f(x(t))");
        CHECK(fabs(lam2_at[3]) < 0.01, "|lambda_2| < 0.01 at T = 1000");
        CHECK(fabs(lam2_at[3]) < fabs(lam2_at[0]), "lambda_2 estimate shrinks with T");
    }

    /* ------------------------------------------------------------------ */
    example("8.19", "the sum rule measures the integrator");
    {
        double hs[3] = { 0.01, 0.005, 0.0025 }, bias[3];
        for (int m = 0; m < 3; m++) {
            double y[12], lam[3];
            attractor_point(y);
            set_identity_tangents(y);
            lyapunov_spectrum(&L28, y, hs[m], (long)(100 / hs[m] + 0.5), 1, lam);
            bias[m] = lam[0] + lam[1] + lam[2] - TRACE;
            g_bias[m] = bias[m];
            printf("h = %.4f  T = 100:  sum + 41/3 = %+.3e%s", hs[m], bias[m], m ? "" : "\n");
            if (m) printf("   ratio %.2f\n", bias[m - 1] / bias[m]);
        }
        CHECK(fabs(bias[0] / bias[1] - 16) < 1.5 && fabs(bias[1] / bias[2] - 16) < 1.5,
              "sum-rule bias falls as h^4");
        CHECK(fabs(bias[1]) < 2e-5, "h = 0.005 bias below 2e-5");
    }

    /* ------------------------------------------------------------------ */
    example("8.20", "the Kaplan-Yorke dimension");
    {
        double dky = 2.0 + (g_lam[0] + g_lam[1]) / fabs(g_lam[2]);
        double dky2 = 2.0 + g_lam[0] / (g_lam[0] - TRACE);
        printf("Kaplan-Yorke dimension 2 + (l1 + l2)/|l3| = %.4f\n", dky);
        printf("with l2 = 0 and l3 = -41/3 - l1 exactly:  2 + l1/(l1 + 41/3) = %.4f\n", dky2);
        printf("from the course's lambda_1 = %.3f:          %.4f\n", lam_course, 2 + lam_course / (lam_course - TRACE));
        CHECK_CLOSE(dky, 2.0620, 5e-5, "THEORY.md D_KY = 2.0620");
        CHECK_CLOSE(dky2, dky, 2e-4, "D_KY from the exact constraints");
        CHECK_CLOSE(2 + lam_course / (lam_course - TRACE), 2.06, 0.005, "D_KY from 0.898");
    }

    /* ------------------------------------------------------------------ */
    Flow L20 = lorenz(20.0);
    example("8.21", "rho = 20: transient chaos, then a fixed point");
    {
        double c = sqrt(L20.beta * 19), Cp[3] = { c, c, 19 }, Cm[3] = { -c, -c, 19 };
        CubicRoots cr = cplus_roots(&L20);
        const double ics[3][3] = { { 1, 1, 1 }, { 10, 10, 10 }, { 1, 1, 30 } };
        printf("C+- = (+-%.4f, +-%.4f, 19)\n", c, c);
        CHECK_CLOSE(c, 7.1181, 5e-5, "C+- at rho = 20");
        int maxsw = 0;
        double rate = 0;
        for (int q = 0; q < 3; q++) {
            double y[3] = { ics[q][0], ics[q][1], ics[q][2] };
            double t_settle = -1, d100 = 0, d200 = 0;
            int switches = 0, side = y[0] > 0 ? 1 : -1;
            for (long n = 1; n <= 400000; n++) {
                rk4_flow(&L20, 0, y, 0.005);
                int sd = y[0] > 0 ? 1 : -1;
                double d = fmin(dist3(y, Cp), dist3(y, Cm));
                if (t_settle < 0 && sd != side) { switches++; side = sd; }
                if (t_settle < 0 && d < 1.0) t_settle = n * 0.005;
                if (n == 20000) d100 = d;
                if (n == 40000) d200 = d;
            }
            double dfin = fmin(dist3(y, Cp), dist3(y, Cm));
            if (q == 0) rate = log(d200 / d100) / 100;
            maxsw = switches > maxsw ? switches : maxsw;
            printf("from (%2.0f,%2.0f,%2.0f): %d lobe switches, within 1 of %s at t = %4.1f, distance at t = 2000: %.0e\n",
                   ics[q][0], ics[q][1], ics[q][2], switches, y[0] > 0 ? "C+" : "C-", t_settle, dfin);
            CHECK(dfin < 1e-10, "trajectory ends on C+-");
        }
        printf("decay rate of the distance, t = 100..200: %.4f   (Re of complex eigenvalue %.4f)\n", rate, cr.re);
        CHECK(maxsw >= 5, "several lobe switches before settling");
        CHECK_CLOSE(rate, cr.re, 2e-3, "spiral-in rate = Re of the complex pair");
    }

    /* ------------------------------------------------------------------ */
    example("8.22", "rho = 20: exponents are eigenvalue real parts");
    {
        CubicRoots cr = cplus_roots(&L20);
        double y[12] = { 1, 1, 1 }, lam[3];
        run(&L20, 0, y, 0.005, 400000);                  /* settle on C+- */
        set_identity_tangents(y);
        lyapunov_spectrum(&L20, y, 0.005, 200000, 1, lam);
        printf("eigenvalues at C+-: %.4f +- %.4f i,  %.4f\n", cr.re, cr.im, cr.real);
        printf("Lyapunov spectrum (T = 1000): %.4f  %.4f  %.4f   sum = %.6f\n",
               lam[0], lam[1], lam[2], lam[0] + lam[1] + lam[2]);
        CHECK(fabs(lam[0] - cr.re) < 2e-3 && fabs(lam[1] - cr.re) < 2e-3, "lambda_1 = lambda_2 = Re");
        CHECK_CLOSE(lam[2], cr.real, 2e-3, "lambda_3 = real eigenvalue");
        CHECK_CLOSE(lam[0] + lam[1] + lam[2], TRACE, 1e-5, "sum rule holds at rho = 20 too");
    }

    /* ------------------------------------------------------------------ */
    Flow L160 = lorenz(160.0);
    double lam160[3];
    example("8.23", "rho = 160: a stable limit cycle");
    {
        double y[12] = { 1, 1, 1 };
        run(&L160, 0, y, 0.0005, 1000000);               /* t = 500 transient */
        set_identity_tangents(y);
        lyapunov_spectrum(&L160, y, 0.0005, 200000, 1, lam160);    /* align: discard 100 */
        lyapunov_spectrum(&L160, y, 0.0005, 2000000, 1, lam160);   /* T = 1000 */
        double sum = lam160[0] + lam160[1] + lam160[2];
        printf("Lyapunov spectrum (T = 1000): %.4f  %.4f  %.4f   sum = %.6f\n", lam160[0], lam160[1], lam160[2], sum);
        CHECK(fabs(lam160[0]) < 3e-3, "lambda_1 = 0 on a limit cycle");
        CHECK(lam160[1] < -0.1, "lambda_2 < 0: the cycle attracts");
        CHECK_CLOSE(sum, TRACE, 1e-5, "sum rule at rho = 160");
    }

    /* ------------------------------------------------------------------ */
    example("8.24", "Floquet multipliers of the rho = 160 cycle");
    {
        /* Upward crossings of z = rho - 1; the period is the first return of
         * the crossing point to itself. */
        double y[3] = { 1, 1, 1 }, zc = 159.0, h = 0.0005;
        run(&L160, 0, y, h, 1000000);
        double X[64][3], tX[64], t = 0;
        int nx = 0;
        while (nx < 64) {
            double prev[3] = { y[0], y[1], y[2] };
            rk4_flow(&L160, 0, y, h);
            if (prev[2] < zc && y[2] >= zc) {
                double s = crossing_step(&L160, prev, h, zc, X[nx]);
                tX[nx++] = t + s;
            }
            t += h;
        }
        int m = 1;
        while (m < 63 && dist3(X[m], X[0]) > 1e-6) m++;
        double T = tX[m] - tX[0];
        /* Monodromy matrix over one period from X[0]. */
        long N = (long)ceil(T / 0.0005);
        double z[12];
        for (int i = 0; i < 3; i++) z[i] = X[0][i];
        set_identity_tangents(z);
        run(&L160, 3, z, T / N, N);
        double M[3][3];
        tangent_matrix(z, M);
        double tr = M[0][0] + M[1][1] + M[2][2];
        double c2 = M[0][0] * M[1][1] - M[0][1] * M[1][0] + M[0][0] * M[2][2] - M[0][2] * M[2][0]
                  + M[1][1] * M[2][2] - M[1][2] * M[2][1];
        double det = exp(TRACE * T);                      /* Liouville */
        double p = tr - 1, disc = p * p - 4 * det;      /* mu^2 - p mu + det = 0 */
        double mu2 = (p + (p > 0 ? 1 : -1) * sqrt(disc)) / 2, mu3 = det / mu2;
        printf("period T = %.6f  (%d section crossings per period, return error %.1e)\n", T, m, dist3(X[m], X[0]));
        printf("|x(T) - x(0)| over one period from the crossing point: %.1e\n", dist3(z, X[0]));
        printf("characteristic polynomial at mu = 1: 1 - tr + c2 - det = %.1e\n", 1 - tr + c2 - det);
        printf("multipliers: 1, %.6f, %.3e\n", mu2, mu3);
        printf("ln|mu2|/T = %.4f   ln|mu3|/T = %.4f   (QR spectrum: %.4f  %.4f)\n",
               log(fabs(mu2)) / T, log(fabs(mu3)) / T, lam160[1], lam160[2]);
        CHECK(disc > 0, "real multipliers");
        g_mu2 = mu2; g_mu3 = mu3; g_Tp = T;
        CHECK(dist3(z, X[0]) < 1e-5, "orbit closes after one period");
        CHECK(fabs(1 - tr + c2 - det) < 1e-4 * fabs(c2), "mu = 1 is a multiplier (the flow direction)");
        CHECK_CLOSE(log(fabs(mu2)) / T, lam160[1], 2e-3, "Floquet exponent = lambda_2");
        CHECK_CLOSE(log(fabs(mu3)) / T, lam160[2], 2e-3, "Floquet exponent = lambda_3");
    }

    /* ================================================================== */
    printf("\n--- Exercise answers\n");
    {
        double vball = 4.0 * M_PI / 3 * exp(TRACE);
        printf("unit ball after t = 1: volume %.3e\n", vball);
        CHECK_CLOSE(vball, 4.861e-6, 1e-9, "(4 pi/3) exp(-41/3)");

        double a1 = (-11 + sqrt(101.0)) / 2, a2 = (-11 - sqrt(101.0)) / 2;
        printf("rho = 0.5 origin eigenvalues: %.3f %.3f\n", a1, a2);
        CHECK_CLOSE(a1, -0.475, 5e-4, "rho = 0.5 slow eigenvalue");
        CHECK_CLOSE(a2, -10.525, 5e-4, "rho = 0.5 fast eigenvalue");

        double rhoH = 470.0 / 19, om = sqrt(8.0 / 3 * (10 + rhoH));
        printf("Hopf frequency %.4f, period %.4f\n", om, 2 * M_PI / om);
        CHECK_CLOSE(om, 9.6245, 5e-5, "omega at rho_H");
        CHECK_CLOSE(2 * M_PI / om, 0.6528, 5e-5, "period at rho_H");

        /* Apparent order from (1,1,1) at t = 1. */
        double ref[3] = { 1, 1, 1 }, hs[3] = { 0.02, 0.01, 0.005 }, e[3];
        run(&L28, 0, ref, 1.0 / 16000, 16000);
        for (int m = 0; m < 3; m++) {
            double y[3] = { 1, 1, 1 };
            run(&L28, 0, y, hs[m], (long)(1 / hs[m] + 0.5));
            e[m] = dist3(y, ref);
        }
        printf("apparent orders from (1,1,1), t = 1: %.2f %.2f\n", log2(e[0] / e[1]), log2(e[1] / e[2]));
        CHECK_CLOSE(log2(e[0] / e[1]), 5.28, 0.005, "apparent order 5.28");
        CHECK_CLOSE(log2(e[1] / e[2]), 5.22, 0.005, "apparent order 5.22");
        double h6 = 0.005 * pow(1e-6 / g_err5, 0.25);
        printf("h for error 1e-6 at t = 0.5: %.4f\n", h6);
        CHECK_CLOSE(h6, 0.0037, 5e-5, "step for 1e-6");

        double bound = log(50 / 1e-8) / 50;
        printf("tau = 50 bound ln(50/1e-8)/50 = %.4f, measured %.4f\n", bound, g_le50);
        CHECK_CLOSE(bound, 0.4467, 5e-5, "saturation bound");
        CHECK(g_le50 < bound, "measured estimate below the bound");

        printf("10x better data with a 2-day doubling time: %.2f days\n", 2 * log(10.0) / log(2.0));
        CHECK_CLOSE(2 * log(10.0) / log(2.0), 6.64, 0.005, "6.64 days");

        double sc = g_std500 * sqrt(1 + 2 * g_rho1);
        printf("anticorrelation-corrected std of a 500-unit mean: %.3f\n", sc);
        CHECK_CLOSE(sc, 0.027, 5e-4, "corrected std");

        printf("optimal central-difference eps ~ u^(1/3) = %.2e (u = 2^-53)\n", cbrt(DBL_EPSILON / 2));
        CHECK_CLOSE(cbrt(DBL_EPSILON / 2), 4.8e-6, 0.05e-6, "cube root of the unit roundoff");

        printf("sum-rule bias ratio h = 0.01 -> 0.0025: %.1f (h^4 predicts 256)\n", g_bias[0] / g_bias[2]);
        CHECK_CLOSE(g_bias[0] / g_bias[2], 259.5, 0.05, "bias ratio");

        CubicRoots c20 = cplus_roots(&L20);
        printf("rho = 20: 2 Re + real root = %.4f; oscillation period 2 pi/Im = %.4f\n",
               2 * c20.re + c20.real, 2 * M_PI / c20.im);
        CHECK_CLOSE(2 * c20.re + c20.real, TRACE, 1e-10, "Vieta at rho = 20");
        CHECK_CLOSE(2 * M_PI / c20.im, 0.7215, 5e-5, "period near C+- at rho = 20");

        printf("rho = 160: mu2 mu3 = %.3e, exp(-41 T/3) = %.3e\n", g_mu2 * g_mu3, exp(TRACE * g_Tp));
        printf("shrink by 1e6: %.2f time units = %.2f periods\n", log(1e6) / -log(g_mu2) * g_Tp, log(1e6) / -log(g_mu2));
        CHECK_CLOSE(g_mu2 * g_mu3, 1.435e-7, 5e-10, "product of multipliers");
        CHECK_CLOSE(log(1e6) / -log(g_mu2) * g_Tp, 11.45, 0.005, "time to shrink by 1e6");
        CHECK_CLOSE(log(1e6) / -log(g_mu2), 9.93, 0.005, "periods to shrink by 1e6");
        CHECK_CLOSE(log(1e8) / 0.9, 20.5, 0.05, "ln(1e8)/0.9");
        printf("finite-T bounds: 19^2/(2 sigma T) = %.3f, 44/T = %.3f\n", 361.0 / 20000, 44.0 / 1000);
        CHECK_CLOSE(361.0 / 20000, 0.018, 5e-4, "x^2 bound");
        CHECK(19 * 19 > 18.80 * 18.80 && 44 > 46.28 - 3.41, "bounds cover the ranges of Example 8.6");
        double te = 1 / -c20.re;
        printf("rho = 20: e-folding time %.2f = %.2f turns\n", te, te / (2 * M_PI / c20.im));
        CHECK_CLOSE(te, 6.46, 0.005, "e-folding time");
        CHECK_CLOSE(te / (2 * M_PI / c20.im), 9.0, 0.1, "about 9 turns");
        printf("ln(1e6) = %.2f, |ln mu2| = %.3f\n", log(1e6), -log(g_mu2));
        CHECK_CLOSE(-log(g_mu2), 1.391, 5e-4, "|ln mu2|");
        CHECK_CLOSE(1.892e-3 / 1.758e-8, 1.076e5, 1e-3, "growth 10 -> 25");
        CHECK_CLOSE(log(1.892e-3 / 1.758e-8) / 15, 0.77, 0.005, "average rate t = 10..25");
        CHECK_CLOSE(1e-8 * exp(0.9 * 25), 59, 1.0, "separation after 25 units");

        /* Numbers quoted in the discussion (not in examples). */
        double sg = 10.0, rh = 28.0;
        CHECK_CLOSE((sg - 1) * (sg - 1) + 4 * sg * rh, 1201.0, 1e-15,
                    "discriminant (sigma-1)^2 + 4 sigma rho = 1201");
        double lo = -3.0, hi = -2.0;                   /* RK4 real-axis bound: R(x) = -1 */
        for (int it = 0; it < 200; it++) {
            double mid = 0.5 * (lo + hi);
            double R = 1 + mid + mid * mid / 2 + mid * mid * mid / 6 + mid * mid * mid * mid / 24;
            if (fabs(R) > 1) lo = mid; else hi = mid;
        }
        double xb = -hi, lfast = -(11.0 + sqrt(1201.0)) / 2;
        printf("RK4 real-axis bound h|lambda| <= %.3f; with |lambda| = %.2f: h <= %.3f (%.2f x 0.04)\n",
               xb, -lfast, xb / -lfast, xb / -lfast / 0.04);
        CHECK_CLOSE(xb, 2.785, 5e-4, "RK4 real-axis stability bound");
        CHECK_CLOSE(-lfast, 22.83, 5e-3 / 22.83, "fastest rate at the origin");
        CHECK_CLOSE(xb / -lfast, 0.122, 5e-4, "largest stable RK4 step");
        CHECK_CLOSE(xb / -lfast / 0.04, 3.0, 0.1, "h = 0.04 is three times inside the bound");
        CubicRoots c28 = cplus_roots(&L28);
        double tl = 1 / g_lam[0], tc = 2 * M_PI / c28.im;
        printf("Lyapunov time 1/lambda_1 = %.3f; spiral period at C+- 2 pi/%.4f = %.3f; ratio %.2f\n",
               tl, c28.im, tc, tl / tc);
        CHECK_CLOSE(tl, 1.104, 5e-4, "Lyapunov time");
        CHECK_CLOSE(tc, 0.616, 5e-4, "spiral period at C+- for rho = 28");
        CHECK(tl / tc > 1 && tl / tc < 2, "fewer than two turns per Lyapunov time");
        CHECK_CLOSE(1.5 * 0.5, 0.75, 1e-15, "+50% then -50% leaves three quarters");
    }

    return book_finish(8);
}
