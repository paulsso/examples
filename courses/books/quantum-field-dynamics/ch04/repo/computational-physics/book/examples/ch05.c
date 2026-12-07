/* ============================================================================
 * ch05.c - worked examples for Chapter 5, "The Nonlinear Pendulum".
 *
 * Every number quoted in book/05-pendulum.md is printed here and checked
 * against an independent value: a closed form, a second method, or a
 * conservation law. The course's own elliptic_K() and pendulum_period()
 * are reused by including main.c with its main() renamed.
 *
 * Build and check:  make book-check CH=5
 * ========================================================================== */
#include "book_check.h"

#define main course_main
#include "../../main.c"
#undef main

/* ---------------------------------------------------------------------------
 * A small integrator interface: a vector field and a one-step method.
 * ------------------------------------------------------------------------- */
typedef void (*Field)(const double y[2], double dy[2]);
typedef void (*Stepper)(Field f, double y[2], double h);

static void pendulum_field(const double y[2], double dy[2])
{
    dy[0] = y[1];
    dy[1] = -sin(y[0]);
}

/* theta'' = -(g/L) sin theta in seconds: the same field scaled by omega0^2. */
static double g_omega2 = 1.0;
static void dimensional_field(const double y[2], double dy[2])
{
    dy[0] = y[1];
    dy[1] = -g_omega2 * sin(y[0]);
}

static void rk4(Field f, double y[2], double h)
{
    double k1[2], k2[2], k3[2], k4[2], t[2];
    f(y, k1);
    for (int i = 0; i < 2; i++) t[i] = y[i] + 0.5 * h * k1[i];
    f(t, k2);
    for (int i = 0; i < 2; i++) t[i] = y[i] + 0.5 * h * k2[i];
    f(t, k3);
    for (int i = 0; i < 2; i++) t[i] = y[i] + h * k3[i];
    f(t, k4);
    for (int i = 0; i < 2; i++) y[i] += h / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
}

/* Velocity Verlet for a field of the form (p, a(q)). */
static void verlet(Field f, double y[2], double h)
{
    double d[2];
    f(y, d);
    y[1] += 0.5 * h * d[1];
    y[0] += h * y[1];
    f(y, d);
    y[1] += 0.5 * h * d[1];
}

static void run(Stepper step, Field f, double y[2], double h, long n)
{
    for (long i = 0; i < n; i++) step(f, y, h);
}

static double energy(const double y[2]) { return 0.5 * y[1] * y[1] - cos(y[0]); }

/* ---------------------------------------------------------------------------
 * Elliptic integrals and functions.
 * ------------------------------------------------------------------------- */

/* AGM of (a, b); records |a_n - b_n| before each step. */
static double agm(double a, double b, int *iters, double *gap, int ngap)
{
    int i = 0;
    while (fabs(a - b) > 1e-15 * a && i < 60) {
        if (gap && i < ngap) gap[i] = fabs(a - b);
        double an = 0.5 * (a + b);
        b = sqrt(a * b);
        a = an;
        i++;
    }
    if (iters) *iters = i;
    return a;
}

static double K_agm(double k) { return M_PI / (2.0 * agm(1.0, sqrt(1.0 - k * k), NULL, NULL, 0)); }

/* T(theta0) = 4 K(sin(theta0/2)), in units where omega0 = 1. */
static double period(double theta0) { return 4.0 * K_agm(sin(theta0 / 2.0)); }

/* N-point rectangle rule for K over one period [0, pi) of the integrand. */
static double K_rect(double k, int N)
{
    double s = 0.0;
    for (int j = 0; j < N; j++) {
        double sp = sin(M_PI * j / N);
        s += 1.0 / sqrt(1.0 - k * k * sp * sp);
    }
    return 0.5 * M_PI / N * s;
}

/* N-point Gauss-Legendre rule for K = ((pi/2)/c) * integral over [0, c] of
 * 1/sqrt(1 - k^2 sin^2 phi), with c = pi/2 (a quarter period of the
 * integrand's symmetry) or c = pi (a full period). Nodes by Newton's method. */
static double K_gauss(double k, int N, double c)
{
    double s = 0.0;
    for (int i = 1; i <= N; i++) {
        double x = cos(M_PI * (i - 0.25) / (N + 0.5)), dp = 1.0;
        for (int it = 0; it < 100; it++) {
            double p0 = 1.0, p1 = x;
            for (int n = 2; n <= N; n++) {
                double p2 = ((2 * n - 1) * x * p1 - (n - 1) * p0) / n;
                p0 = p1; p1 = p2;
            }
            dp = N * (x * p1 - p0) / (x * x - 1.0);
            double dx = p1 / dp;
            x -= dx;
            if (fabs(dx) < 1e-16) break;
        }
        double w = 2.0 / ((1.0 - x * x) * dp * dp);
        double phi = 0.5 * c * (x + 1.0), sp = sin(phi);
        s += w / sqrt(1.0 - k * k * sp * sp);
    }
    return 0.5 * c * s * (M_PI / 2.0) / c;
}

/* Jacobi sn(u, k) by the AGM / descending Landen scheme (A&S 16.4). */
static double jacobi_sn(double u, double k)
{
    double a[40], c[40], b = sqrt(1.0 - k * k);
    int n = 0;
    a[0] = 1.0; c[0] = k;
    while (fabs(c[n]) > 1e-16 && n < 38) {
        a[n + 1] = 0.5 * (a[n] + b);
        c[n + 1] = 0.5 * (a[n] - b);
        b = sqrt(a[n] * b);
        n++;
    }
    double phi = ldexp(a[n] * u, n);
    for (int j = n; j > 0; j--) phi = 0.5 * (phi + asin(c[j] / a[j] * sin(phi)));
    return sin(phi);
}

/* Time for an RK4 pendulum released from rest at theta0 to reach theta = 0,
 * returned as 4 x that time. The crossing inside the last step is located by
 * linear interpolation of theta (as main.c does), or, with hermite != 0, by
 * the root of the cubic Hermite interpolant built from theta and omega.
 * With counted != 0 the elapsed time is n * dt rather than a running sum. */
static long g_steps;   /* steps taken by the last call */

static double period_rk4(double theta0, double dt, int hermite, int counted)
{
    double y[2] = { theta0, 0.0 }, t = 0.0;
    for (g_steps = 0;; g_steps++) {
        double th = y[0], w = y[1];
        rk4(pendulum_field, y, dt);
        if (y[0] > 0.0) { t += dt; continue; }
        if (counted) t = g_steps * dt;              /* no accumulated rounding */
        double s = th / (th - y[0]);                /* linear estimate */
        for (int i = 0; hermite && i < 50; i++) {    /* Newton on the cubic */
            double s2 = s * s, s3 = s2 * s;
            double p = (2 * s3 - 3 * s2 + 1) * th + (s3 - 2 * s2 + s) * dt * w
                     + (-2 * s3 + 3 * s2) * y[0] + (s3 - s2) * dt * y[1];
            double dp = (6 * s2 - 6 * s) * th + (3 * s2 - 4 * s + 1) * dt * w
                      + (-6 * s2 + 6 * s) * y[0] + (3 * s2 - 2 * s) * dt * y[1];
            s -= p / dp;
        }
        return 4.0 * (t + s * dt);
    }
}

/* Released from rest at theta = pi - eps0: time for RK4 (step h) to reach
 * theta = pi - eps1. Integrated in eps = pi - theta, where eps'' = sin(eps),
 * so that tiny eps are not absorbed into the rounding of theta ~ 3.14. */
static void top_field(const double y[2], double dy[2])
{
    dy[0] = y[1];
    dy[1] = sin(y[0]);
}

static double escape_time(double eps0, double eps1, double h)
{
    double y[2] = { eps0, 0.0 }, t = 0.0;
    for (;;) {
        double e_old = y[0];
        rk4(top_field, y, h);
        if (y[0] >= eps1) return t + h * (eps1 - e_old) / (y[0] - e_old);
        t += h;
    }
}

/* The same escape, naively integrated in theta itself (for an exercise). */
static double escape_time_theta(double eps0, double eps1, double h)
{
    double y[2] = { M_PI - eps0, 0.0 }, t = 0.0;
    for (;;) {
        double e_old = M_PI - y[0];
        rk4(pendulum_field, y, h);
        double e_new = M_PI - y[0];
        if (e_new >= eps1) return t + h * (eps1 - e_old) / (e_new - e_old);
        t += h;
    }
}

static double series6(double th)
{
    return 1 + th * th / 16 + 11 * pow(th, 4) / 3072 + 173 * pow(th, 6) / 737280;
}

/* ===========================================================================
 * The examples
 * ========================================================================= */

int main(void)
{
    const double T0 = 2.0 * M_PI;

    /* ---------------------------------------------------------------- 5.1 */
    example("5.1", "dimensionless time");
    {
        double g = 9.81, L = 1.0, w0 = sqrt(g / L), Tphys0 = 2 * M_PI / w0;
        double Tdim = period(2.0);
        /* integrate the dimensional equation theta'' = -(g/L) sin theta */
        double y[2] = { 2.0, 0.0 }, t = 0.0, h = 1e-4;
        g_omega2 = w0 * w0;
        for (;;) {
            double th = y[0];
            rk4(dimensional_field, y, h);
            if (y[0] <= 0.0) { t += h * th / (th - y[0]); break; }
            t += h;
        }
        printf("L = 1 m, g = 9.81 m/s^2: omega0 = %.4f 1/s, T0 = %.4f s\n", w0, Tphys0);
        printf("theta0 = 2: dimensionless T = %.4f, times 1/omega0 = %.4f s\n", Tdim, Tdim / w0);
        printf("dimensional RK4 (h = 1e-4 s) measures T = %.4f s\n", 4 * t);
        CHECK_CLOSE(Tphys0, 2.00607, 1e-5, "T0 = 2 pi sqrt(L/g)");
        CHECK_CLOSE(4 * t, Tdim / w0, 1e-7, "dimensional period = dimensionless period / omega0");
    }

    /* ---------------------------------------------------------------- 5.2 */
    example("5.2", "energy along RK4 and Verlet orbits");
    {
        double h = 0.1, E0 = -cos(2.0);
        double yr[2] = { 2.0, 0.0 }, yv[2] = { 2.0, 0.0 };
        double maxv = 0.0, dr[3] = { 0 };
        int idx = 0;
        printf("theta0 = 2, h = 0.1\n        t      RK4: E - E0    Verlet: max|E - E0| so far\n");
        for (long n = 1; n <= 100000; n++) {
            rk4(pendulum_field, yr, h);
            verlet(pendulum_field, yv, h);
            double ev = fabs(energy(yv) - E0);
            if (ev > maxv) maxv = ev;
            if (n == 1000 || n == 10000 || n == 100000) {
                dr[idx++] = energy(yr) - E0;
                printf("  %7.0f      %+.3e      %.3e\n", n * h, energy(yr) - E0, maxv);
            }
        }
        double vmax_ref = maxv;
        CHECK(dr[0] < 0 && dr[1] < 0 && dr[2] < 0, "RK4 loses energy");
        CHECK_CLOSE(dr[2] / dr[1], 10.0, 0.05, "RK4 energy error grows linearly in t");
        CHECK(vmax_ref < 5e-3, "Verlet energy error stays bounded");
    }

    /* ---------------------------------------------------------------- 5.3 */
    example("5.3", "linearization at the two equilibria");
    {
        double eq[2] = { 0.0, M_PI };
        double lam[2];
        for (int e = 0; e < 2; e++) {
            double J[2][2], d = 1e-6;
            for (int j = 0; j < 2; j++) {
                double yp[2] = { eq[e], 0.0 }, ym[2] = { eq[e], 0.0 }, fp[2], fm[2];
                yp[j] += d; ym[j] -= d;
                pendulum_field(yp, fp);
                pendulum_field(ym, fm);
                for (int i = 0; i < 2; i++) J[i][j] = (fp[i] - fm[i]) / (2 * d);
            }
            double tr = J[0][0] + J[1][1], det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
            double disc = tr * tr / 4 - det;
            lam[e] = disc;
            printf("theta* = %-3s J = [%+.3f %+.3f; %+.3f %+.3f]  det %+.6f  ",
                   e ? "pi" : "0", J[0][0], J[0][1], J[1][0], J[1][1], det);
            if (disc < 0) printf("lambda = +-%.6f i\n", sqrt(-disc));
            else printf("lambda = +-%.6f\n", sqrt(disc));
        }
        CHECK_CLOSE(sqrt(-lam[0]), 1.0, 1e-9, "bottom: lambda = +-i");
        CHECK_CLOSE(sqrt(lam[1]), 1.0, 1e-9, "top: lambda = +-1");
    }

    /* ---------------------------------------------------------------- 5.4 */
    example("5.4", "riding the separatrix");
    {
        double y[2] = { 0.0, 2.0 }, h = 1e-3;
        printf("start (0, 2), E = %.1f; RK4 h = 1e-3 vs theta = 4 arctan(e^t) - pi:\n", energy(y));
        double errmax[4] = { 0 };
        int j = 0;
        for (int j5 = 1; j5 <= 4; j5++) {
            run(rk4, pendulum_field, y, h, 5000);
            double t = 5.0 * j5, ex = 4 * atan(exp(t)) - M_PI;
            errmax[j++] = fabs(y[0] - ex);
            printf("  t = %4.1f  theta = %.10f  exact %.10f  pi - theta = %.3e  error %+.1e\n",
                   t, y[0], ex, M_PI - ex, y[0] - ex);
        }
        CHECK(errmax[0] < 1e-10, "separatrix matched at t = 5");
        CHECK(errmax[3] > errmax[1] * 1e3, "error amplified by e^t near the saddle");
        CHECK_CLOSE(M_PI - (4 * atan(exp(10.0)) - M_PI), 4 * exp(-10.0), 1e-12,
                    "pi - theta ~ 4 e^{-t}");
    }

    /* ---------------------------------------------------------------- 5.5 */
    example("5.5", "quadrature against the turning-point singularity");
    {
        double th0 = 1.0, Texact = period(th0), prev = 0;
        printf("theta0 = 1, midpoint rule in theta on the quarter-period integral:\n");
        printf("       N    T estimate      error     error ratio\n");
        double ratio = 0;
        for (int N = 10; N <= 100000; N *= 10) {
            double s = 0, hh = th0 / N;
            for (int j = 0; j < N; j++) {
                double th = (j + 0.5) * hh;
                s += hh / sqrt(2 * (cos(th) - cos(th0)));
            }
            double err = Texact - 4 * s;
            if (prev != 0) ratio = prev / err;
            printf("  %6d    %.8f   %.3e   %s", N, 4 * s, err, prev != 0 ? "" : "\n");
            if (prev != 0) printf("%.3f\n", ratio);
            prev = err;
        }
        printf("  exact 4K(sin 0.5) = %.8f; sqrt(10) = %.3f\n", Texact, sqrt(10.0));
        CHECK_CLOSE(ratio, sqrt(10.0), 0.01, "midpoint error ~ N^{-1/2}");
    }

    /* ---------------------------------------------------------------- 5.6 */
    example("5.6", "period against amplitude");
    {
        double amps[] = { 0.1, 1.0, M_PI / 2, 2.0, 3.0 };
        printf("  theta0      k = sin(theta0/2)   T = 4K(k)     T/T0\n");
        for (int i = 0; i < 5; i++) {
            double k = sin(amps[i] / 2), T = period(amps[i]);
            printf("  %.4f      %.6f            %9.6f    %.6f\n", amps[i], k, T, T / T0);
            CHECK_CLOSE(T, 4 * K_rect(k, 2048), 1e-13, "AGM and spectral rectangle rule agree");
        }
        CHECK_CLOSE(period(3.0), 16.1555, 1e-5, "T(3) = 16.1555");
        CHECK_CLOSE(period(0.1) / T0, 1.000625, 1e-6, "T/T0 at 0.1");
        CHECK_CLOSE(period(M_PI / 2) / T0, 1.180341, 1e-6, "T/T0 at pi/2");
        CHECK_CLOSE(period(2.0) / T0, 1.329, 1e-3, "T/T0 at 2");
        CHECK_CLOSE(period(3.0) / T0, 2.571, 1e-3, "T/T0 at 3");
    }

    /* ---------------------------------------------------------------- 5.7 */
    example("5.7", "the course's simulated periods");
    {
        double amps[] = { 0.1, 1.0, 2.0, 3.0 };
        printf("  theta0   pendulum_period()   4*elliptic_K()    rel. difference   with t = n*dt\n");
        for (int i = 0; i < 4; i++) {
            double Ts = pendulum_period(amps[i]), Te = 4 * elliptic_K(sin(amps[i] / 2));
            double Tn = period_rk4(amps[i], 1e-4, 0, 1);
            printf("  %.1f      %.10f       %.10f      %+.2e         %+.2e\n",
                   amps[i], Ts, Te, Ts / Te - 1, Tn / Te - 1);
            CHECK(fabs(Tn / Te - 1) < 5e-14, "counting steps removes the rounding drift");
            CHECK(fabs(Ts / Te - 1) < 1e-4, "course tolerance 0.01%%");
            CHECK(fabs(Ts / Te - 1) < 1e-11, "actually agrees to 1e-11");
            CHECK_CLOSE(Te, period(amps[i]), 1e-14, "course K equals this K");
        }
    }

    /* ---------------------------------------------------------------- 5.8 */
    example("5.8", "error budget of the timing method");
    {
        double Te = period(1.0), el[8], eh[8], dts[8];
        int n = 0;
        printf("theta0 = 1, error of the measured period:\n");
        printf("    dt        linear crossing   cubic Hermite crossing   Hermite ratio\n");
        for (double dt = 0.1; dt > 0.005; dt /= 2, n++) {
            dts[n] = dt;
            el[n] = period_rk4(1.0, dt, 0, 0) - Te;
            eh[n] = period_rk4(1.0, dt, 1, 0) - Te;
            printf("  %.5f    %+.3e        %+.3e", dt, el[n], eh[n]);
            if (n > 0) printf("               %.2f", eh[n - 1] / eh[n]);
            printf("\n");
        }
        for (int i = 0; i < n; i++) CHECK(fabs(el[i]) < dts[i] * dts[i] * dts[i], "linear: |error| < dt^3");
        for (int i = 2; i < n; i++) CHECK_CLOSE(eh[i - 1] / eh[i], 16.0, 0.1, "Hermite: fourth order");
        CHECK_CLOSE(period_rk4(1.0, 1e-4, 0, 0), pendulum_period(1.0), 1e-14, "same algorithm as main.c");
        period_rk4(3.0, 1e-4, 0, 0);
        printf("theta0 = 3 at dt = 1e-4: %ld RK4 steps for a quarter period\n", g_steps + 1);
        CHECK(g_steps + 1 == (long)ceil(K_agm(sin(1.5)) / 1e-4), "steps = K/dt");
    }

    /* ---------------------------------------------------------------- 5.9 */
    example("5.9", "Gauss's identity checked");
    {
        double K0 = K_agm(0.0), Kh = K_agm(1 / sqrt(2.0));
        double Kh_exact = tgamma(0.25) * tgamma(0.25) / (4 * sqrt(M_PI));
        printf("K(0)       = %.15f   pi/2 = %.15f\n", K0, M_PI / 2);
        printf("K(1/sqrt2) = %.15f   Gamma(1/4)^2/(4 sqrt(pi)) = %.15f\n", Kh, Kh_exact);
        /* invariance of I(a,b) under one AGM step, by the rectangle rule */
        double a = 1.0, b = 0.25, I1 = 0, I2 = 0;
        int N = 256;
        for (int j = 0; j < N; j++) {
            double p = 2 * M_PI * j / N, c = cos(p), s = sin(p);
            double a2 = 0.5 * (a + b), b2 = sqrt(a * b);
            I1 += 1 / sqrt(a * a * c * c + b * b * s * s);
            I2 += 1 / sqrt(a2 * a2 * c * c + b2 * b2 * s * s);
        }
        I1 *= 2 * M_PI / N / 4; I2 *= 2 * M_PI / N / 4;
        printf("I(1, 0.25) = %.15f   I(0.625, 0.5) = %.15f   pi/(2 AGM) = %.15f\n",
               I1, I2, M_PI / (2 * agm(1.0, 0.25, NULL, NULL, 0)));
        CHECK_CLOSE(K0, M_PI / 2, 1e-15, "K(0) = pi/2");
        CHECK_CLOSE(Kh, Kh_exact, 2e-15, "K(1/sqrt 2) = Gamma(1/4)^2/(4 sqrt pi)");
        CHECK_CLOSE(I1, I2, 1e-14, "I(a,b) invariant under an AGM step");
        CHECK_CLOSE(I1, M_PI / (2 * agm(1.0, 0.25, NULL, NULL, 0)), 1e-14, "I = pi/(2M)");
    }

    /* --------------------------------------------------------------- 5.10 */
    example("5.10", "quadratic convergence of the AGM");
    {
        double k = sin(1.5), a = 1.0, b = sqrt(1 - k * k);
        int it;
        double gap[10];
        agm(a, b, &it, gap, 10);
        printf("k = sin(1.5), k' = %.6f: |a_n - b_n| =", b);
        for (int i = 0; i < it; i++) printf(" %.1e", gap[i]);
        printf("   (%d iterations)\n", it);
        printf("  n   a_n - b_n          (a-b)^2/(2(sqrt a + sqrt b)^2) from step n-1\n");
        for (int i = 0; i < it; i++) {
            double an = 0.5 * (a + b), bn = sqrt(a * b);
            double pred = (a - b) * (a - b) / (2 * pow(sqrt(a) + sqrt(b), 2));
            printf("  %d   %.6e       %.6e\n", i + 1, an - bn, pred);
            if (i < 3) CHECK_CLOSE((an - bn) / pred, 1.0, 1e-9, "gap identity");
            a = an; b = bn;
        }
        CHECK(it == 5, "five iterations at theta0 = 3");
        CHECK_CLOSE(gap[3], 1.75e-4, 0.01e-4, "fourth gap 1.7e-4");
    }

    /* --------------------------------------------------------------- 5.11 */
    example("5.11", "Brent-Salamin: pi from the AGM");
    {
        double a = 1.0, b = 1 / sqrt(2.0), t = 0.25, p = 1.0, err[4];
        printf("  n   pi_n                  pi_n - pi\n");
        for (int n = 1; n <= 4; n++) {
            double an = 0.5 * (a + b);
            b = sqrt(a * b);
            t -= p * (a - an) * (a - an);
            a = an;
            p *= 2;
            double pin = (a + b) * (a + b) / (4 * t);
            err[n - 1] = pin - M_PI;
            printf("  %d   %.16f    %+.2e\n", n, pin, pin - M_PI);
        }
        CHECK_CLOSE(err[0], 3.14057925052216825 - M_PI, 1e-15, "first iterate");
        CHECK(fabs(err[1]) < 1e-8 && fabs(err[1]) > 1e-9, "second iterate: 8 digits");
        CHECK(fabs(err[2]) < 1e-15, "third iterate: full double precision");
    }

    /* --------------------------------------------------------------- 5.12 */
    double k1 = sin(0.5), k3 = sin(1.5), K1 = K_agm(k1), K3 = K_agm(k3);
    double d1 = acosh(1 / k1), d3 = acosh(1 / k3);
    example("5.12", "the rectangle rule for K");
    {
        double e[2][8];
        int i = 0;
        printf("   N    theta0=1      theta0=3\n");
        for (int N = 4; N <= 256; N *= 2, i++) {
            e[0][i] = fabs(K_rect(k1, N) - K1);
            e[1][i] = fabs(K_rect(k3, N) - K3);
            printf("  %3d   %.2e      %.2e\n", N, e[0][i], e[1][i]);
        }
        CHECK(e[0][2] < 1e-14, "theta0 = 1: N = 16 at machine precision");
        CHECK(e[1][6] < 1e-14, "theta0 = 3: N = 256 at machine precision");
        CHECK(e[1][4] / e[1][3] < 1e-2, "doubling N squares the error (theta0=3, 32->64)");
    }

    /* --------------------------------------------------------------- 5.13 */
    example("5.13", "the singularity distance sets the rate");
    {
        printf("singularity distance d = arccosh(1/k): %.4f (theta0=1), %.4f (theta0=3)\n", d1, d3);
        printf("  N    theta0=3 error   exp(-2dN)    ratio   ratio*sqrt(N)\n");
        double r64 = 0, rs[4];
        int i = 0;
        for (int N = 16; N <= 128; N *= 2, i++) {
            double e = fabs(K_rect(k3, N) - K3), p = exp(-2 * d3 * N);
            rs[i] = e / p * sqrt(N);
            printf("  %3d  %.2e         %.2e     %.2f    %.2f\n", N, e, p, e / p, rs[i]);
            if (N == 64) r64 = e / p;
        }
        for (int j = 1; j < 4; j++) CHECK_CLOSE(rs[j] / rs[1], 1.0, 0.02, "branch point: error ~ N^-1/2 exp(-2dN)");
        CHECK_CLOSE(d3, 0.0709, 1e-4, "d at theta0 = 3");
        CHECK_CLOSE(d1, 1.3652, 1e-4, "d at theta0 = 1");
        CHECK(r64 > 0.1 && r64 < 10, "measured within 10x of exp(-2dN)");
    }

    /* --------------------------------------------------------------- 5.14 */
    example("5.14", "Gauss-Legendre against the rectangle rule");
    {
        /* Bernstein ellipse through the nearest singularity phi = pi/2 + i d */
        double complex zf = I * (2 * d1 / M_PI);              /* [0, pi]   -> [-1, 1] */
        double complex zh = 1 + I * (4 * d1 / M_PI);          /* [0, pi/2] -> [-1, 1] */
        double rf = cabs(zf + csqrt(zf - 1) * csqrt(zf + 1));
        double rh = cabs(zh + csqrt(zh - 1) * csqrt(zh + 1));
        printf("theta0 = 1, error in K with N nodes:\n");
        printf("   N    rectangle [0,pi)   Gauss-Legendre [0,pi]   Gauss-Legendre [0,pi/2]\n");
        double er[3], ef[3], eq[3];
        int i = 0;
        for (int N = 4; N <= 16; N *= 2, i++) {
            er[i] = fabs(K_rect(k1, N) - K1);
            ef[i] = fabs(K_gauss(k1, N, M_PI) - K1);
            eq[i] = fabs(K_gauss(k1, N, M_PI / 2) - K1);
            printf("  %3d   %.2e           %.2e                %.2e\n", N, er[i], ef[i], eq[i]);
        }
        printf("rate per node:  %.4f            %.4f (rho %.3f)       %.4f (rho %.3f)\n",
               exp(-2 * d1), 1 / (rf * rf), rf, 1 / (rh * rh), rh);
        printf("per evaluation: %.4f\n", exp(-4 * d1));
        CHECK(ef[0] > er[0] && ef[1] > er[1] && ef[2] > 1e-12, "GL on a full period is worse");
        CHECK(eq[0] < er[0] && eq[1] < er[1], "GL on the quarter period is better per node");
        CHECK_CLOSE(log(ef[1] / ef[2]) / 8, -log(1 / (rf * rf)), 0.1, "GL [0,pi] rate ~ rho^-2N");
        CHECK_CLOSE(K_gauss(0.0, 8, M_PI), M_PI / 2, 1e-14, "Gauss-Legendre integrates a constant");
    }

    /* --------------------------------------------------------------- 5.15 */
    example("5.15", "the small-amplitude series");
    {
        double th = 0.5, ratio = period(th) / T0, s = series6(th);
        double next = 22931 * pow(th, 8) / 1321205760;
        printf("theta0 = 0.5: T/T0 = %.12f, series to theta^6 = %.12f (diff %.1e, next term %.1e)\n",
               ratio, s, ratio - s, next);
        printf("  term by term: 1  %.6e  %.6e  %.6e\n", th * th / 16, 11 * pow(th, 4) / 3072,
               173 * pow(th, 6) / 737280);
        CHECK(fabs(ratio - s) < 1e-7, "series agrees to 1e-7");
        CHECK_CLOSE((ratio - s) / next, 1.0, 0.03, "residual equals the next term");
    }

    /* --------------------------------------------------------------- 5.16 */
    example("5.16", "Lindstedt-Poincare frequency");
    {
        printf("  theta0   omega = 2pi/T     1 - theta0^2/16   residual*3072/theta0^4\n");
        double last = 0;
        for (double th = 0.8; th > 0.04; th /= 2) {
            double w = T0 / period(th), lp = 1 - th * th / 16;
            last = (w - lp) * 3072 / pow(th, 4);
            printf("  %.3f    %.12f    %.12f   %.4f\n", th, w, lp, last);
        }
        CHECK_CLOSE(last, 1.0, 1e-3, "omega = 1 - th^2/16 + th^4/3072 + ...");
    }

    /* --------------------------------------------------------------- 5.17 */
    example("5.17", "the logarithmic divergence");
    {
        printf("  delta = pi - theta0     T = 4K          4 ln(8/delta)     T/(4 ln(8/delta)) - 1\n");
        double rel[3];
        double ds[3] = { 1e-1, 1e-2, 1e-4 };
        for (int i = 0; i < 3; i++) {
            double T = period(M_PI - ds[i]), L = 4 * log(8 / ds[i]);
            rel[i] = T / L - 1;
            printf("  %.0e               %.8f     %.8f       %+.2e\n", ds[i], T, L, rel[i]);
        }
        CHECK(fabs(rel[2]) < 1e-6, "T -> 4 ln(8/delta)");
        CHECK_CLOSE(rel[1] / rel[0], 0.01 * (log(800.0) - 1) / log(800.0) * log(80.0) / (log(80.0) - 1),
                    0.05, "correction ~ delta^2");
    }

    /* --------------------------------------------------------------- 5.18 */
    example("5.18", "exponential escape from the top");
    {
        double eps1 = 0.01, h = 1e-3, prev = 0, diff = 0;
        printf("released from rest at pi - eps0, time to reach pi - 0.01 (RK4, h = 1e-3):\n");
        printf("  eps0     escape time    arccosh(0.01/eps0)   increase\n");
        for (double e0 = 1e-3; e0 > 1e-13; e0 *= 1e-3) {
            double te = escape_time(e0, eps1, h), lin = acosh(eps1 / e0);
            printf("  %.0e    %.6f       %.6f", e0, te, lin);
            if (prev != 0) { diff = te - prev; printf("            %.6f", diff); }
            printf("\n");
            CHECK(fabs(te - lin) < 2e-5, "linear prediction holds up to O(eps1^2)");
            prev = te;
        }
        printf("  ln 1000 = %.6f\n", log(1000.0));
        CHECK_CLOSE(diff, log(1000.0), 1e-5, "each factor 1000 adds ln 1000");
    }

    /* --------------------------------------------------------------- 5.19 */
    example("5.19", "the exact solution through Jacobi sn");
    {
        double th0 = 2.0, k = sin(th0 / 2), K = K_agm(k);
        double y[2] = { th0, 0.0 }, h = 1e-3, emax = 0;
        printf("theta0 = 2: theta(t) = 2 arcsin(k sn(K - t, k)), K = %.10f\n", K);
        for (long n = 1; n <= 20000; n++) {
            rk4(pendulum_field, y, h);
            double t = n * h, ex = 2 * asin(k * jacobi_sn(K - t, k));
            double e = fabs(y[0] - ex);
            if (e > emax) emax = e;
            if (n % 5000 == 0)
                printf("  t = %4.1f   RK4 %+.10f   sn formula %+.10f\n", t, y[0], ex);
        }
        printf("  max |difference| over 0 < t <= 20: %.1e\n", emax);
        CHECK(emax < 1e-10, "RK4 matches the sn solution");
        CHECK_CLOSE(jacobi_sn(K, k), 1.0, 1e-14, "sn(K) = 1");
        CHECK_CLOSE(jacobi_sn(0.7, 0.0), sin(0.7), 1e-15, "sn(u, 0) = sin u");
        CHECK_CLOSE(jacobi_sn(0.7, 1.0 - 1e-16), tanh(0.7), 1e-7, "sn(u, 1) = tanh u");
    }

    /* --------------------------------------------------------------- 5.20 */
    example("5.20", "the Fourier spectrum of theta(t)");
    {
        double th0 = 2.0, k = sin(th0 / 2), K = K_agm(k), Kp = K_agm(sqrt(1 - k * k));
        double q = exp(-M_PI * Kp / K);
        int M = 256;
        double c[12];
        for (int m = 0; m < 12; m++) {          /* cosine coefficients of theta(t) */
            double s = 0;
            for (int j = 0; j < M; j++) {
                double t = 4 * K * j / M;
                s += 2 * asin(k * jacobi_sn(K - t, k)) * cos(2 * M_PI * m * j / M);
            }
            c[m] = 2 * s / M;
        }
        printf("theta0 = 2: K = %.6f, K' = %.6f, nome q = exp(-pi K'/K) = %.6f\n", K, Kp, q);
        printf("  n    b_n (DFT)        +-8 q^(n/2)/(n(1+q^n))   b_n/b_(n-2)\n");
        double maxdev = 0, lastratio = 0;
        for (int n = 1; n <= 11; n += 2) {
            double an = ((n / 2) % 2 ? -8 : 8) * pow(q, n / 2.0) / (n * (1 + pow(q, n)));
            printf("  %2d   %+.6e    %+.6e", n, c[n], an);
            if (n > 1) { lastratio = c[n] / c[n - 2]; printf("          %.4f", lastratio); }
            printf("\n");
            if (fabs(c[n] - an) > maxdev) maxdev = fabs(c[n] - an);
            CHECK(fabs(c[n - 1]) < 1e-12, "even harmonics vanish");
        }
        CHECK(maxdev < 1e-12, "DFT coefficients match the closed form");
        CHECK_CLOSE(lastratio, -q * 9.0 / 11.0 * (1 + pow(q, 9)) / (1 + pow(q, 11)), 1e-9,
                    "ratio of successive odd harmonics");
        double sk = sqrt(sqrt(1 - k * k)), lam = 0.5 * (1 - sk) / (1 + sk);
        printf("nome from k' alone: lambda + 2 lambda^5 + 15 lambda^9 = %.6f\n",
               lam + 2 * pow(lam, 5) + 15 * pow(lam, 9));
        CHECK_CLOSE(q, lam + 2 * pow(lam, 5) + 15 * pow(lam, 9), 1e-9, "nome series");
    }

    /* ======================================================= exercises */
    printf("\n--- Exercise answers\n");
    {
        /* 5.x: 1 m pendulum released from 90 degrees */
        double T = period(M_PI / 2) / sqrt(9.81);
        printf("1 m pendulum at 90 degrees: T = %.4f s (T/T0 = %.5f)\n", T, period(M_PI / 2) / T0);
        CHECK_CLOSE(T, 2.3678, 1e-4, "90-degree period");

        CHECK_CLOSE(period(M_PI / 2) / T0, tgamma(0.25) * tgamma(0.25) / (2 * pow(M_PI, 1.5)), 1e-14,
                    "T/T0 at pi/2 = Gamma(1/4)^2/(2 pi^1.5)");

        /* Exercise: halve the step in Example 5.2 */
        {
            double E0 = -cos(2.0), drift[2], vmax[2], hs[2] = { 0.1, 0.05 };
            for (int m = 0; m < 2; m++) {
                double yr[2] = { 2.0, 0.0 }, yv[2] = { 2.0, 0.0 };
                long n = lround(1000.0 / hs[m]);
                vmax[m] = 0;
                for (long i = 0; i < n; i++) {
                    rk4(pendulum_field, yr, hs[m]);
                    verlet(pendulum_field, yv, hs[m]);
                    if (fabs(energy(yv) - E0) > vmax[m]) vmax[m] = fabs(energy(yv) - E0);
                }
                drift[m] = energy(yr) - E0;
            }
            printf("h 0.1 -> 0.05 over t = 1000: RK4 drift ratio %.2f, Verlet amplitude ratio %.2f\n",
                   drift[0] / drift[1], vmax[0] / vmax[1]);
            CHECK(drift[0] / drift[1] > 30 && drift[0] / drift[1] < 34, "RK4 drift ~ h^5 here");
            CHECK(vmax[0] / vmax[1] > 3.6 && vmax[0] / vmax[1] < 4.4, "Verlet ~ h^2");
            printf("RK4 drift rate %.3e per unit time reaches the Verlet level %.3e at t = %.2e\n",
                   -drift[0] / 1000, vmax[0], vmax[0] / (-drift[0] / 1000));
            CHECK(vmax[0] / (-drift[0] / 1000) > 2.5e4 && vmax[0] / (-drift[0] / 1000) < 2.8e4, "crossover t");
        }

        /* Exercise: period_rk4 near the separatrix */
        {
            double e1 = period_rk4(1.0, 1e-2, 0, 1) - period(1.0);
            double e31 = period_rk4(3.1, 1e-2, 0, 1) - period(3.1);
            long st = (period_rk4(3.1, 1e-2, 0, 1), g_steps + 1);
            printf("dt = 1e-2: theta0 = 3.1 takes %ld steps, T = %.4f, error %.1e (theta0 = 1: %.1e)\n",
                   st, period(3.1), e31, e1);
            CHECK(fabs(e31) > 10 * fabs(e1), "larger error near the separatrix");
        }

        /* Exercise: AGM steps at theta0 = pi - 1e-8 */
        {
            int it;
            agm(1.0, sin(0.5e-8), &it, NULL, 0);
            printf("AGM(1, k') at theta0 = pi - 1e-8 (k' = %.1e): %d iterations\n", sin(0.5e-8), it);
            CHECK(it >= 8 && it <= 9, "eight or nine AGM steps");
        }

        /* Exercise: harmonics needed at theta0 = 3 */
        {
            double kq = sin(1.5), qq = exp(-M_PI * K_agm(cos(1.5)) / K_agm(kq));
            printf("theta0 = 3: q = %.3f, odd harmonics for 1e-12: ln(1e12)/ln(1/q) = %.1f\n",
                   qq, log(1e12) / log(1 / qq));
            CHECK_CLOSE(qq, 0.294, 1e-3, "nome at theta0 = 3");
        }

        /* text of 5.4.1: at 10 degrees the period is 0.19% long */
        double th10 = 10 * M_PI / 180;
        printf("10 degrees: theta0 = %.3f, T/T0 - 1 = %.4f%%, theta0^2/16 = %.4f%%\n",
               th10, 100 * (period(th10) / T0 - 1), 100 * th10 * th10 / 16);
        CHECK_CLOSE(100 * (period(th10) / T0 - 1), 0.19, 0.005, "0.19% at 10 degrees");

        /* rotating orbit with E = 2: kappa^2 = 3/2, T = 2K(1/kappa)/kappa */
        double E = 2.0, kap = sqrt((E + 1) / 2), Trot = 2 * K_agm(1 / kap) / kap;
        double y[2] = { -M_PI, sqrt(2 * (E + cos(-M_PI))) }, h = 1e-4, t = 0;
        for (;;) {
            double th = y[0];
            rk4(pendulum_field, y, h);
            if (y[0] >= M_PI) { t += h * (M_PI - th) / (y[0] - th); break; }
            t += h;
        }
        printf("rotation, E = 2: 2K(1/kappa)/kappa = %.10f, RK4 = %.10f\n", Trot, t);
        CHECK_CLOSE(t, Trot, 1e-10, "revolution time");

        /* series of K in k^2 */
        double kk = 0.1, Ks = M_PI / 2 * (1 + kk * kk / 4 + 9 * pow(kk, 4) / 64 + 25 * pow(kk, 6) / 256);
        printf("K(0.1) = %.12f, series to k^6 = %.12f\n", K_agm(kk), Ks);
        double next8 = M_PI / 2 * 1225.0 / 16384 * pow(kk, 8);
        printf("  difference %.3e, next term (pi/2)(1225/16384)k^8 = %.3e\n", K_agm(kk) - Ks, next8);
        CHECK_CLOSE((K_agm(kk) - Ks) / next8, 1.0, 0.02, "K series remainder = next term");

        /* separatrix traversal: 2 ln cot(delta/4) vs half period */
        double dl = 1e-3, trav = 2 * log(1 / tan(dl / 4)), half = period(M_PI - dl) / 2;
        printf("delta = 1e-3: separatrix crossing 2 ln cot(delta/4) = %.6f, half period = %.6f, diff = %.6f, 2 ln 2 = %.6f\n",
               trav, half, half - trav, 2 * log(2.0));
        CHECK_CLOSE(half - trav, 2 * log(2.0), 1e-5, "difference 2 ln 2");

        /* small theta0: q ~ k^2/16, b3/b1 ~ theta0^2/64 */
        double th0 = 0.2, k = sin(th0 / 2), q = exp(-M_PI * K_agm(sqrt(1 - k * k)) / K_agm(k));
        printf("theta0 = 0.2: q = %.6e, k^2/16 = %.6e\n", q, k * k / 16);
        CHECK_CLOSE(q / (k * k / 16), 1.0, 0.01, "q ~ k^2/16");

        /* b3/b1 ~ -theta0^2/192 for small amplitude */
        double b31 = -q * (1 + q) / (3 * (1 + q * q * q));
        printf("theta0 = 0.2: b3/b1 = %.4e, -theta0^2/192 = %.4e\n", b31, -th0 * th0 / 192);
        CHECK_CLOSE(b31 / (-th0 * th0 / 192), 1.0, 0.01, "third harmonic");

        /* points needed at theta0 = 3.14 */
        double kk3 = sin(1.57), dd = acosh(1 / kk3), Nest = log(1e15) / (2 * dd);
        double Kref = K_agm(kk3), e15 = fabs(K_rect(kk3, 32768) - Kref);
        printf("theta0 = 3.14: d = %.3e, N ~ ln(1e15)/(2d) = %.0f; error at N = 32768: %.1e\n",
               dd, Nest, e15);
        CHECK(Nest > 20000 && Nest < 23000, "N estimate");
        CHECK(e15 < 1e-11, "rectangle converged at N = 32768 (rounding floor)");

        /* next term at the separatrix: K = L + (L - 1) k'^2/4, L = ln(4/k') */
        double dl2 = 0.1, kp = sin(dl2 / 2), Lg = log(4 / kp);
        double Kn = K_agm(cos(dl2 / 2)), K2 = Lg + (Lg - 1) * kp * kp / 4;
        printf("delta = 0.1: K = %.9f, ln(4/k') = %.9f, with (L-1)k'^2/4: %.9f\n", Kn, Lg, K2);
        CHECK(fabs(Kn - K2) < pow(kp, 4) * Lg, "next term at the separatrix");

        /* escape from eps0 = 1e-12 integrated in theta: absorption */
        double te_eps = escape_time(1e-12, 0.01, 1e-3), te_th = escape_time_theta(1e-12, 0.01, 1e-3);
        printf("escape from 1e-12: in eps %.6f, in theta %.6f (error %.1e)\n",
               te_eps, te_th, te_th - te_eps);
        CHECK(fabs(te_th - te_eps) > 1e-3 && fabs(te_th - te_eps) < 2e-2, "absorption error ~ 1e-2");

        /* Gauss-Legendre nodes check: N = 32 converges anyway */
        printf("theta0 = 1, N = 32: rectangle %.1e, Gauss-Legendre %.1e\n",
               fabs(K_rect(k1, 32) - K1), fabs(K_gauss(k1, 32, M_PI) - K1));
        CHECK(fabs(K_gauss(k1, 32, M_PI) - K1) < 1e-13, "GL converges eventually");

        /* order of the linear-interpolation error alone: theta''(crossing) = 0 */
        double th3 = 3.0;
        printf("theta0 = 3, course dt = 1e-4: relative error %.1e\n",
               pendulum_period(th3) / period(th3) - 1);
    }

    return book_finish(5);
}
