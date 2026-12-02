/* ============================================================================
 * ch04.c - worked examples for Chapter 4, "Normal Modes and the Dispersion
 * Relation". Every number the chapter quotes is printed here and checked
 * against an independent value: a closed form, a second method, or a
 * conservation law.
 *
 * Build and check:  make book-check CH=4   (from computational-physics/)
 *
 * The course's own routines are reused: jacobi_eigenvalues (Chapter 2),
 * gauss_solve (Chapter 2) and demo_normal_modes (Chapter 4) come from
 * main.c. A Jacobi variant that also returns eigenvectors, and a generic
 * velocity-Verlet stepper for M q'' = -K q, are defined below.
 * ========================================================================== */
#include "book_check.h"
#include <float.h>

#define main course_main
#include "../../main.c"
#undef main

/* ---------------------------------------------------------------------------
 * Small linear-algebra toolkit
 * ------------------------------------------------------------------------- */

/* Rotations performed by jacobi_vec since the counter was last reset. */
static long g_rotations = 0;

/* Cyclic Jacobi, as in main.c, but also accumulating the eigenvectors as
 * the columns of V (if V != NULL). Stops when the off-diagonal Frobenius
 * norm is below 1e-15 times the largest matrix entry. Eigenpairs are
 * returned sorted ascending. Returns the number of sweeps. A is destroyed. */
static int jacobi_vec(double *A, int n, double *eig, double *V)
{
    if (V)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) V[i * n + j] = (i == j);
    double scale = 0;
    for (int i = 0; i < n * n; i++) scale = fmax(scale, fabs(A[i]));
    int sweep;
    for (sweep = 0; sweep < 100; sweep++) {
        double off = 0;
        for (int p = 0; p < n; p++)
            for (int q = p + 1; q < n; q++) off += 2 * A[p * n + q] * A[p * n + q];
        if (sqrt(off) <= 1e-15 * scale) break;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = A[p * n + q];
                if (fabs(apq) < 1e-300) continue;
                g_rotations++;
                double theta = (A[q * n + q] - A[p * n + p]) / (2 * apq);
                double t = (theta >= 0 ? 1.0 : -1.0) /
                           (fabs(theta) + sqrt(theta * theta + 1.0));
                double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < n; k++) {
                    double akp = A[k * n + p], akq = A[k * n + q];
                    A[k * n + p] = c * akp - s * akq;
                    A[k * n + q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; k++) {
                    double apk = A[p * n + k], aqk = A[q * n + k];
                    A[p * n + k] = c * apk - s * aqk;
                    A[q * n + k] = s * apk + c * aqk;
                }
                if (V)
                    for (int k = 0; k < n; k++) {
                        double vkp = V[k * n + p], vkq = V[k * n + q];
                        V[k * n + p] = c * vkp - s * vkq;
                        V[k * n + q] = s * vkp + c * vkq;
                    }
            }
        }
    }
    for (int i = 0; i < n; i++) eig[i] = A[i * n + i];
    for (int i = 0; i < n; i++) {            /* selection sort with vectors */
        int m = i;
        for (int j = i + 1; j < n; j++) if (eig[j] < eig[m]) m = j;
        if (m == i) continue;
        double t = eig[i]; eig[i] = eig[m]; eig[m] = t;
        if (V)
            for (int k = 0; k < n; k++) {
                double u = V[k * n + i]; V[k * n + i] = V[k * n + m]; V[k * n + m] = u;
            }
    }
    return sweep;
}

/* Stiffness matrix of a chain of n masses joined by springs. spring[i] is
 * the spring between mass i-1 and mass i (i = 0..n); spring[0] and spring[n]
 * attach the ends to walls. periodic != 0 joins mass n-1 to mass 0 through
 * spring[0] instead (spring[n] unused). spring == NULL means unit springs. */
static void chain_stiffness(double *K, int n, const double *spring, int periodic)
{
    for (int i = 0; i < n * n; i++) K[i] = 0;
    for (int i = 0; i <= n; i++) {
        if (periodic && i == n) break;
        double k = spring ? spring[i] : 1.0;
        int a = i - 1, b = i;                  /* spring joins a and b */
        if (periodic && i == 0) a = n - 1;
        if (a >= 0) K[a * n + a] += k;
        if (b < n) K[b * n + b] += k;
        if (a >= 0 && b < n) { K[a * n + b] -= k; K[b * n + a] -= k; }
    }
}

/* D = M^{-1/2} K M^{-1/2} for diagonal masses m. */
static void mass_weight(const double *K, const double *m, int n, double *D)
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) D[i * n + j] = K[i * n + j] / sqrt(m[i] * m[j]);
}

/* Eigenvalues (and optionally mass-weighted eigenvectors) of M q'' = -K q. */
static int normal_modes(const double *K, const double *m, int n, double *w2, double *U)
{
    double *D = malloc((size_t)n * n * sizeof *D);
    if (m) mass_weight(K, m, n, D);
    else memcpy(D, K, (size_t)n * n * sizeof *D);
    int sweeps = jacobi_vec(D, n, w2, U);
    free(D);
    return sweeps;
}

static double max_abs_diff(const double *a, const double *b, int n)
{
    double d = 0;
    for (int i = 0; i < n; i++) d = fmax(d, fabs(a[i] - b[i]));
    return d;
}

static int cmp_dbl(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* ---------------------------------------------------------------------------
 * Time stepping for M q'' = -K q through a function-pointer force interface
 * ------------------------------------------------------------------------- */
typedef struct {
    int n;
    const double *K;      /* n x n stiffness */
    const double *m;      /* masses, NULL = unit */
} LinearChain;

typedef void (*AccelFn)(const void *sys, const double *q, double *a);

static void linear_accel(const void *sys, const double *q, double *a)
{
    const LinearChain *c = sys;
    for (int i = 0; i < c->n; i++) {
        double f = 0;
        for (int j = 0; j < c->n; j++) f -= c->K[i * c->n + j] * q[j];
        a[i] = c->m ? f / c->m[i] : f;
    }
}

/* One velocity-Verlet step; acc holds a(q) on entry and on exit. */
static void verlet_step(AccelFn accel, const void *sys, int n, double h,
                        double *q, double *v, double *acc)
{
    for (int i = 0; i < n; i++) { v[i] += 0.5 * h * acc[i]; q[i] += h * v[i]; }
    accel(sys, q, acc);
    for (int i = 0; i < n; i++) v[i] += 0.5 * h * acc[i];
}

/* Modal coordinates a = U^T q (unit masses). */
static void to_modes(const double *U, int n, const double *q, double *a)
{
    for (int k = 0; k < n; k++) {
        a[k] = 0;
        for (int j = 0; j < n; j++) a[k] += U[j * n + k] * q[j];
    }
}

/* ---------------------------------------------------------------------------
 * Examples
 * ------------------------------------------------------------------------- */

static void ex_two_masses(void)
{
    example("4.1", "two masses between walls");
    double K[4], w2[2], U[4];
    chain_stiffness(K, 2, NULL, 0);
    normal_modes(K, NULL, 2, w2, U);
    printf("K = [[%g, %g], [%g, %g]]\n", K[0], K[1], K[2], K[3]);
    printf("omega^2 = %.6f %.6f   omega = %.6f %.6f\n", w2[0], w2[1], sqrt(w2[0]), sqrt(w2[1]));
    double s1 = U[0] < 0 ? -1 : 1, s2 = U[1] < 0 ? -1 : 1;   /* first entry > 0 */
    printf("mode 1 shape (%.6f, %.6f)   mode 2 shape (%.6f, %.6f)\n",
           s1 * U[0], s1 * U[2], s2 * U[1], s2 * U[3]);
    CHECK_CLOSE(w2[0], 1.0, 1e-14, "in-phase mode omega^2 = 1");
    CHECK_CLOSE(w2[1], 3.0, 1e-14, "antiphase mode omega^2 = 3");
    CHECK_CLOSE(fabs(U[0]), 1 / sqrt(2.0), 1e-14, "in-phase shape (1,1)/sqrt2");
    CHECK(U[0] * U[2] > 0 && U[1] * U[3] < 0, "mode 1 in phase, mode 2 antiphase");
}

static void ex_unequal_masses(void)
{
    example("4.2", "unequal masses: symmetric D versus M^-1 K");
    double K[4], m[2] = { 1, 2 }, w2[2], U[4];
    chain_stiffness(K, 2, NULL, 0);
    double MK12 = K[1] / m[0], MK21 = K[2] / m[1];
    normal_modes(K, m, 2, w2, U);
    printf("M^-1 K off-diagonals: %.2f and %.2f (not symmetric)\n", MK12, MK21);
    printf("D off-diagonals: %.6f and %.6f\n", K[1] / sqrt(2.0), K[2] / sqrt(2.0));
    printf("omega^2 = %.6f %.6f   roots of 2w^4 - 6w^2 + 3: %.6f %.6f\n",
           w2[0], w2[1], (3 - sqrt(3.0)) / 2, (3 + sqrt(3.0)) / 2);
    /* displacement shapes q = M^{-1/2} u */
    double q1[2], q2[2];
    for (int i = 0; i < 2; i++) { q1[i] = U[i * 2 + 0] / sqrt(m[i]); q2[i] = U[i * 2 + 1] / sqrt(m[i]); }
    double plain = q1[0] * q2[0] + q1[1] * q2[1];
    double mdot = m[0] * q1[0] * q2[0] + m[1] * q1[1] * q2[1];
    printf("q1 . q2 = %.6f   q1^T M q2 = %.1e\n", plain, fabs(mdot));
    CHECK_CLOSE(MK12, -1.0, 0, "(M^-1 K)_12 = -1");
    CHECK_CLOSE(MK21, -0.5, 0, "(M^-1 K)_21 = -1/2");
    CHECK_CLOSE(w2[0], (3 - sqrt(3.0)) / 2, 1e-14, "omega_1^2 = (3 - sqrt3)/2");
    CHECK_CLOSE(w2[1], (3 + sqrt(3.0)) / 2, 1e-14, "omega_2^2 = (3 + sqrt3)/2");
    CHECK(fabs(mdot) < 1e-15, "shapes are M-orthogonal");
    CHECK(fabs(plain) > 0.1, "but not orthogonal in the plain dot product");
}

static void ex_center_pluck(void)
{
    example("4.3", "modal decomposition of a center pluck");
    enum { N = 5 };
    double K[N * N], w2[N], U[N * N], q[N] = { 0, 0, 1, 0, 0 }, a[N];
    chain_stiffness(K, N, NULL, 0);
    normal_modes(K, NULL, N, w2, U);
    to_modes(U, N, q, a);
    double sa2 = 0, se = 0;
    printf(" k   omega_k    a_k        E_k\n");
    for (int k = 0; k < N; k++) {
        double E = 0.5 * w2[k] * a[k] * a[k];
        sa2 += a[k] * a[k];
        se += E;
        printf(" %d  %.6f  %+.6f  %.6f\n", k + 1, sqrt(w2[k]), fabs(a[k]) < 1e-12 ? 0.0 : a[k], E);
    }
    printf("sum a_k^2 = %.15f   sum E_k = %.15f   (1/2) q^T K q = %.1f\n", sa2, se, 0.5 * K[2 * N + 2]);
    CHECK_CLOSE(sa2, 1.0, 1e-14, "Parseval: sum a_k^2 = |q|^2");
    CHECK_CLOSE(se, 1.0, 1e-14, "mode energies add to the potential energy");
    CHECK(fabs(a[1]) < 1e-14 && fabs(a[3]) < 1e-14, "even modes are not excited");
    for (int k = 0; k < N; k += 2) {
        double exact = sqrt(2.0 / 6) * sin((k + 1) * 3 * M_PI / 6);
        CHECK_CLOSE(fabs(a[k]), fabs(exact), 1e-14, "a_k = sqrt(2/(N+1)) sin(3k pi/6)");
    }
}

/* Verlet run on the 5-mass chain from a pluck at mass 1; returns max error
 * against the exact modal solution over 0 <= t <= T, and the largest
 * relative excursion of the total energy. */
static double verlet_vs_exact(double h, double T, double *de_max)
{
    enum { N = 5 };
    double K[N * N], w2[N], U[N * N], q0[N] = { 1, 0, 0, 0, 0 }, a0[N];
    chain_stiffness(K, N, NULL, 0);
    double Kc[N * N];
    memcpy(Kc, K, sizeof K);
    normal_modes(Kc, NULL, N, w2, U);
    to_modes(U, N, q0, a0);
    LinearChain sys = { N, K, NULL };
    double q[N], v[N] = { 0 }, acc[N];
    memcpy(q, q0, sizeof q);
    linear_accel(&sys, q, acc);
    long steps = lround(T / h);
    double err = 0, E0 = 1.0;
    *de_max = 0;
    for (long s = 1; s <= steps; s++) {
        verlet_step(linear_accel, &sys, N, h, q, v, acc);
        double t = s * h, E = 0;
        for (int j = 0; j < N; j++) {
            double exact = 0;
            for (int k = 0; k < N; k++) exact += U[j * N + k] * a0[k] * cos(sqrt(w2[k]) * t);
            err = fmax(err, fabs(q[j] - exact));
            E += 0.5 * v[j] * v[j];
            for (int i = 0; i < N; i++) E += 0.5 * q[j] * K[j * N + i] * q[i];
        }
        *de_max = fmax(*de_max, fabs(E - E0) / E0);
    }
    return err;
}

static void ex_verlet_modes(void)
{
    example("4.4", "exact modal evolution versus velocity Verlet");
    double wmax = 2 * sin(5 * M_PI / 12), de1, de2;
    double e1 = verlet_vs_exact(0.02, 20.0, &de1);
    double e2 = verlet_vs_exact(0.01, 20.0, &de2);
    printf("h = 0.02: max |q - q_exact| = %.3e   max |dE/E| = %.3e\n", e1, de1);
    printf("h = 0.01: max |q - q_exact| = %.3e   max |dE/E| = %.3e\n", e2, de2);
    printf("error ratio %.3f (second order: 4)   bound h^2 w_max^2/4 at h = 0.01: %.3e\n",
           e1 / e2, 0.01 * 0.01 * wmax * wmax / 4);
    CHECK_CLOSE(e1 / e2, 4.0, 0.02, "Verlet is second order");
    CHECK(de2 <= 0.01 * 0.01 * wmax * wmax / 4, "energy excursion within shadow bound");
    CHECK(de1 <= 0.02 * 0.02 * wmax * wmax / 4, "energy excursion within shadow bound");
}

/* Max |q| after `steps` Verlet steps of the 5-chain plucked at mass 1. */
static double verlet_max_q(double h, int steps, double *rate)
{
    enum { N = 5 };
    double K[N * N];
    chain_stiffness(K, N, NULL, 0);
    LinearChain sys = { N, K, NULL };
    double q[N] = { 1, 0, 0, 0, 0 }, v[N] = { 0 }, acc[N], mx = 0, prev = 0;
    linear_accel(&sys, q, acc);
    *rate = 0;
    for (int s = 1; s <= steps; s++) {
        verlet_step(linear_accel, &sys, N, h, q, v, acc);
        double m = 0;
        for (int j = 0; j < N; j++) m = fmax(m, fabs(q[j]));
        /* top-mode amplitude: shape sin(5 j pi/6), project */
        double top = 0;
        for (int j = 0; j < N; j++) top += sin((j + 1) * 5 * M_PI / 6) * q[j];
        if (s == steps - 1) prev = fabs(top);
        if (s == steps) *rate = fabs(top) / prev;
        mx = fmax(mx, m);
    }
    return mx;
}

static void ex_stability(void)
{
    example("4.5", "the stiffest mode sets Verlet's time step");
    double wmax = 2 * sin(5 * M_PI / 12), hc = 2 / wmax, r1, r2;
    double m1 = verlet_max_q(1.00, 200, &r1);
    double m2 = verlet_max_q(1.07, 200, &r2);
    double b = 2 - 1.07 * 1.07 * wmax * wmax;
    double lam = fabs((b - sqrt(b * b - 4)) / 2);
    printf("omega_max = %.6f   h_crit = 2/omega_max = %.6f\n", wmax, hc);
    printf("h = 1.00: max |q| over 200 steps = %.3f\n", m1);
    printf("h = 1.07: max |q| over 200 steps = %.1e   growth per step %.4f (theory %.4f)\n",
           m2, r2, lam);
    CHECK_CLOSE(hc, 1.035276, 1e-6, "h_crit");
    CHECK(m1 < 2.0, "h below h_crit stays bounded");
    CHECK(m2 > 1e30, "h above h_crit explodes");
    CHECK_CLOSE(r2, lam, 1e-6, "growth factor is the unstable root of the Verlet map");
    /* Exercise 4.3 (checked at the end): h = 1.03 stable, 1.04 unstable */
}

static void ex_course_chain(void)
{
    example("4.6", "the course's five-mass chain");
    demo_normal_modes();       /* main.c: Jacobi on tridiag(-1,2,-1), N = 5 */
    enum { N = 5 };
    double K[N * N], eig[N], md = 0;
    chain_stiffness(K, N, NULL, 0);
    jacobi_eigenvalues(K, N, eig);
    for (int k = 1; k <= N; k++)
        md = fmax(md, fabs(sqrt(eig[k - 1]) - 2 * sin(k * M_PI / (2.0 * (N + 1)))));
    printf("max |omega - 2 sin(k pi/12)| = %.1e\n", md);
    CHECK(md < 1e-13, "course Jacobi matches the standing-wave formula");
}

static void ex_continuum(void)
{
    example("4.7", "the continuum limit and its O(1/N^2) error");
    printf("   N   omega_1 (N+1)/pi   rel. error    error*(N+1)^2\n");
    int Ns[] = { 10, 20, 40, 80 };
    for (int i = 0; i < 4; i++) {
        int N = Ns[i];
        double *K = malloc((size_t)N * N * sizeof *K), *w2 = malloc((size_t)N * sizeof *w2);
        chain_stiffness(K, N, NULL, 0);
        normal_modes(K, NULL, N, w2, NULL);
        double r = sqrt(w2[0]) * (N + 1) / M_PI, e = 1 - r;
        printf("  %2d   %.10f    %.4e    %.6f\n", N, r, e, e * (N + 1) * (N + 1));
        double x = M_PI / (2.0 * (N + 1));
        CHECK_CLOSE(r, sin(x) / x, 1e-12, "omega_1 (N+1)/pi = sinc");
        CHECK_CLOSE(e * (N + 1) * (N + 1), M_PI * M_PI / 24, 0.2 / ((N + 1) * (N + 1)) + 1e-3,
                    "error ~ pi^2/(24 (N+1)^2)");
        free(K); free(w2);
    }
    printf("limit pi^2/24 = %.6f\n", M_PI * M_PI / 24);
}

static void ex_dst_shapes(void)
{
    example("4.8", "Jacobi eigenvectors are the DST-I basis");
    enum { N = 5 };
    double K[N * N], w2[N], U[N * N], worst = 0;
    chain_stiffness(K, N, NULL, 0);
    normal_modes(K, NULL, N, w2, U);
    for (int k = 1; k <= N; k++) {
        double ov = 0, nn = 0;
        for (int j = 1; j <= N; j++) {
            double s = sin(j * k * M_PI / (N + 1));
            ov += s * U[(j - 1) * N + (k - 1)];
            nn += s * s;
        }
        worst = fmax(worst, fabs(fabs(ov) / sqrt(nn) - 1));
    }
    printf("fixed chain of 5: max |1 - overlap| with sin(jk pi/(N+1)) = %.1e\n", worst);
    CHECK(worst < 1e-14, "eigenvectors equal the sine vectors");
}

/* DST-I with orthonormal scaling: a_k = sqrt(2/(N+1)) sum_j sin(jk pi/(N+1)) q_j */
static void dst1(const double *q, double *a, int n)
{
    double c = sqrt(2.0 / (n + 1));
    for (int k = 1; k <= n; k++) {
        a[k - 1] = 0;
        for (int j = 1; j <= n; j++) a[k - 1] += c * sin(j * k * M_PI / (n + 1)) * q[j - 1];
    }
}

static void ex_dst_pluck(void)
{
    example("4.9", "the sine transform of an end pluck");
    enum { N = 5 };
    double q[N] = { 1, 0, 0, 0, 0 }, a[N], back[N], K[N * N], w2[N], U[N * N], aj[N];
    dst1(q, a, N);
    dst1(a, back, N);
    chain_stiffness(K, N, NULL, 0);
    normal_modes(K, NULL, N, w2, U);
    to_modes(U, N, q, aj);
    double md = 0, E = 0;
    for (int k = 0; k < N; k++) md = fmax(md, fabs(fabs(a[k]) - fabs(aj[k])));
    printf(" k    a_k (DST)   E_k = w_k^2 a_k^2 / 2\n");
    for (int k = 0; k < N; k++) {
        double w2k = 4 * pow(sin((k + 1) * M_PI / 12), 2), Ek = 0.5 * w2k * a[k] * a[k];
        E += Ek;
        printf(" %d    %.6f    %.6f\n", k + 1, a[k], Ek);
    }
    printf("sum E_k = %.15f   |DST(DST(q)) - q| = %.1e   |a_DST - a_Jacobi| = %.1e\n",
           E, max_abs_diff(back, q, N), md);
    CHECK_CLOSE(E, 1.0, 1e-14, "energy of an end pluck is 1");
    CHECK(max_abs_diff(back, q, N) < 1e-14, "DST-I is its own inverse");
    CHECK(md < 1e-14, "DST coefficients equal the Jacobi projections");
    CHECK_CLOSE(a[1], 0.5, 1e-15, "a_2 = sqrt(1/3) sin(pi/3) = 1/2");
    CHECK_CLOSE(a[0], 1 / sqrt(12.0), 1e-15, "a_1 = sqrt(1/3)/2");
    CHECK_CLOSE(a[2], 1 / sqrt(3.0), 1e-15, "a_3 = sqrt(1/3)");
}

static void ex_ring8(void)
{
    example("4.10", "the ring of eight");
    enum { N = 8 };
    double K[N * N], w2[N], U[N * N], ex[N];
    chain_stiffness(K, N, NULL, 1);
    normal_modes(K, NULL, N, w2, U);
    for (int m = 0; m < N; m++) ex[m] = 4 * pow(sin(M_PI * m / N), 2);
    qsort(ex, N, sizeof ex[0], cmp_dbl);
    printf("ring of 8: omega^2 =");
    for (int m = 0; m < N; m++) printf(" %.4f", fabs(w2[m]) < 5e-5 ? 0.0 : w2[m]);
    printf("\n");
    double spread = 0;
    for (int j = 0; j < N; j++) spread = fmax(spread, fabs(fabs(U[j * N]) - 1 / sqrt(8.0)));
    printf("zero mode |omega^2| = %.1e, its shape deviates from uniform 1/sqrt(8) by %.1e\n",
           fabs(w2[0]), spread);
    printf("max |omega^2 - 4 sin^2(pi m/8)| = %.1e\n", max_abs_diff(w2, ex, N));
    CHECK(max_abs_diff(w2, ex, N) < 1e-14, "ring spectrum = 4 sin^2(pi m/N)");
    CHECK(fabs(w2[0]) < 1e-14, "zero mode");
    CHECK(spread < 1e-14, "zero mode is a rigid translation");
    CHECK(fabs(w2[1] - w2[2]) < 1e-14 && fabs(w2[5] - w2[6]) < 1e-14, "+-k degeneracy");
}

static void ex_circulant(void)
{
    example("4.11", "circulant eigenvalues from one row");
    enum { N = 8 };
    double K[N * N];
    chain_stiffness(K, N, NULL, 1);
    double worst_res = 0, worst_lam = 0;
    printf(" m   lambda_m = DFT of row 0   2 - 2 cos(2 pi m/8)\n");
    for (int m = 0; m < N; m++) {
        double complex lam = 0;
        for (int j = 0; j < N; j++) lam += K[j] * cexp(-2 * M_PI * I * j * m / N);
        double want = 2 - 2 * cos(2 * M_PI * m / N);
        if (m <= N / 2) printf(" %d   %+.12f        %.12f\n", m, creal(lam), want);
        worst_lam = fmax(worst_lam, cabs(lam - want));
        /* residual |K v - lambda v| for v_j = exp(2 pi i j m / N) */
        for (int i = 0; i < N; i++) {
            double complex kv = 0;
            for (int j = 0; j < N; j++) kv += K[i * N + j] * cexp(2 * M_PI * I * j * m / N);
            worst_res = fmax(worst_res, cabs(kv - lam * cexp(2 * M_PI * I * i * m / N)));
        }
    }
    printf("max |K v - lambda v| over all plane waves = %.1e\n", worst_res);
    CHECK(worst_lam < 1e-14, "DFT of the first row gives the eigenvalues");
    CHECK(worst_res < 1e-14, "plane waves are eigenvectors");
}

static void ex_aliasing(void)
{
    example("4.12", "wavenumbers alias like sampled frequencies");
    enum { N = 8 };
    double k1 = 2 * M_PI * 7 / N, k2 = k1 - 2 * M_PI, d = 0;
    for (int j = 0; j < N; j++) d = fmax(d, fabs(cos(k1 * j) - cos(k2 * j)));
    printf("k = 7pi/4 and k - 2pi = -pi/4: max |cos(k j) - cos((k-2pi) j)| = %.1e\n", d);
    printf("omega(7pi/4) = %.6f   omega(-pi/4) = %.6f\n",
           2 * fabs(sin(k1 / 2)), 2 * fabs(sin(k2 / 2)));
    CHECK(d < 1e-14, "identical displacement patterns");
    CHECK_CLOSE(2 * fabs(sin(k1 / 2)), 2 * fabs(sin(k2 / 2)), 1e-15, "same frequency");
    CHECK_CLOSE(2 * fabs(sin(k1 / 2)), 0.765367, 1e-6, "omega(pi/4) = 2 sin(pi/8)");
}

/* Right-moving Gaussian packet on a ring of n sites, evaluated exactly from
 * its plane-wave components; returns the energy centroid at time t. */
static double packet_centroid(int n, double k0, double sigma, double x0, double t)
{
    double *q = calloc((size_t)n, sizeof *q), *v = calloc((size_t)n, sizeof *v);
    for (int m = 1; m < n / 2; m++) {
        double k = 2 * M_PI * m / n, dk = k - k0;
        if (fabs(dk) * sigma > 12) continue;
        double amp = exp(-0.5 * dk * dk * sigma * sigma), w = 2 * sin(k / 2);
        for (int j = 0; j < n; j++) {
            double ph = k * (j - x0) - w * t;
            q[j] += amp * cos(ph);
            v[j] += amp * w * sin(ph);
        }
    }
    double num = 0, den = 0;
    for (int j = 0; j < n; j++) {
        double dl = q[j] - q[(j + n - 1) % n], dr = q[(j + 1) % n] - q[j];
        double e = 0.5 * v[j] * v[j] + 0.25 * (dl * dl + dr * dr);
        num += j * e;
        den += e;
    }
    free(q); free(v);
    return num / den;
}

static void ex_group_velocity(void)
{
    example("4.13", "a wave packet travels at the group velocity");
    const int n = 1024;
    const double sigma = 30, x0 = 200, T = 400;
    double ks[] = { M_PI / 2, 2.8 };
    printf("  k0      v_g = cos(k0/2)   measured    phase velocity omega/k\n");
    for (int i = 0; i < 2; i++) {
        double k0 = ks[i];
        double v = (packet_centroid(n, k0, sigma, x0, T) - packet_centroid(n, k0, sigma, x0, 0)) / T;
        printf("  %.4f  %.6f          %.6f    %.6f\n", k0, cos(k0 / 2), v, 2 * sin(k0 / 2) / k0);
        CHECK_CLOSE(v, cos(k0 / 2), 1e-3, "centroid speed = group velocity");
    }
}

static void ex_evanescent(void)
{
    example("4.14", "driving above the band edge");
    enum { N = 40 };
    double omegas[] = { 2.5, 1.0 };
    for (int c = 0; c < 2; c++) {
        double w = omegas[c], A[N * N], b[N] = { 1 }, q[N];
        chain_stiffness(A, N, NULL, 0);
        for (int i = 0; i < N; i++) A[i * N + i] -= w * w;
        gauss_solve(A, b, q, N);       /* main.c, Chapter 2 */
        if (c == 0) {
            printf("omega = 2.5: q_{j+1}/q_j for j = 1..5:");
            for (int j = 0; j < 5; j++) printf(" %.6f", q[j + 1] / q[j]);
            printf("\n  q_20/q_1 = %.4e   (-1/4)^19 = %.4e\n", q[19] / q[0], pow(-0.25, 19));
            double kap = 2 * acosh(w / 2);
            printf("  kappa = 2 arccosh(omega/2) = %.6f = 2 ln 2: %.6f\n", kap, 2 * log(2.0));
            for (int j = 0; j < 5; j++) CHECK_CLOSE(q[j + 1] / q[j], -0.25, 1e-12, "ratio -1/4");
            CHECK_CLOSE(q[19] / q[0] / pow(-0.25, 19), 1.0, 1e-9, "decay over 19 sites");
            CHECK_CLOSE(kap, 2 * log(2.0), 1e-14, "kappa = 2 ln 2");
        } else {
            double a = 0, z = 0;
            for (int j = 0; j < 10; j++) a = fmax(a, fabs(q[j]));
            for (int j = 30; j < 40; j++) z = fmax(z, fabs(q[j]));
            printf("omega = 1.0: max |q| on sites 1-10 = %.4f, on sites 31-40 = %.4f\n", a, z);
            CHECK(z > 0.5 * a, "below the band edge the response does not decay");
        }
    }
}

static void ex_dos(void)
{
    example("4.15", "counting modes: the density of states");
    const int n = 3000;
    double ws[] = { 1.0, sqrt(2.0), 1.9, 1.98 };
    printf(" omega    fraction below (ring of 3000)   G = (2/pi) arcsin(omega/2)\n");
    for (int i = 0; i < 4; i++) {
        int cnt = 0;
        for (int m = 0; m < n; m++) if (2 * fabs(sin(M_PI * m / n)) < ws[i]) cnt++;
        double f = (double)cnt / n, G = 2 / M_PI * asin(ws[i] / 2);
        printf(" %.4f   %.6f                        %.6f\n", ws[i], f, G);
        CHECK(fabs(f - G) <= 2.0 / n, "mode count follows G(omega)");
    }
    double top = 1 - 2 / M_PI * asin(0.99);
    printf("modes in the top 1%% of the band [1.98, 2]: %.4f of all modes\n", top);
    CHECK_CLOSE(top, 0.0901, 1e-4, "van Hove pile-up");
    CHECK_CLOSE(2 / M_PI * asin(0.5), 1.0 / 3, 1e-15, "G(1) = 1/3");
    CHECK_CLOSE(2 / M_PI * asin(sqrt(0.5)), 0.5, 1e-15, "G(sqrt2) = 1/2");
}

/* Diatomic ring: masses m1, m2 alternating, nc cells, unit springs. */
static void diatomic_ring(int nc, double m1, double m2, double *w2)
{
    int n = 2 * nc;
    double *K = malloc((size_t)n * n * sizeof *K), *m = malloc((size_t)n * sizeof *m);
    chain_stiffness(K, n, NULL, 1);
    for (int i = 0; i < n; i++) m[i] = (i % 2) ? m2 : m1;
    normal_modes(K, m, n, w2, NULL);
    free(K); free(m);
}

/* Closed-form diatomic branches for k = 2 pi c/nc, sorted. */
static void diatomic_theory(int nc, double m1, double m2, double *th)
{
    double s = 1 / m1 + 1 / m2;
    for (int c = 0; c < nc; c++) {
        double k = 2 * M_PI * c / nc, root = sqrt(s * s - 4 * pow(sin(k / 2), 2) / (m1 * m2));
        th[2 * c] = s - root;
        th[2 * c + 1] = s + root;
    }
    qsort(th, 2 * (size_t)nc, sizeof th[0], cmp_dbl);
}

static void ex_diatomic(void)
{
    example("4.16", "the diatomic ring: acoustic and optical branches");
    enum { NC = 16, ND = 2 * NC };
    double w2[ND], th[ND];
    diatomic_ring(NC, 1, 2, w2);
    diatomic_theory(NC, 1, 2, th);
    double md = max_abs_diff(w2, th, ND);
    double ac_top = sqrt(w2[NC - 1]), op_bot = sqrt(w2[NC]), op_top = sqrt(w2[ND - 1]);
    printf("diatomic ring (m = 1, 2; 16 cells): acoustic top %.6f, optical bottom %.6f, optical top %.6f\n",
           ac_top, op_bot, op_top);
    printf("  gap (%.4f, %.4f) = (sqrt(2/m2), sqrt(2/m1)); max |omega^2 - theory| = %.1e\n",
           sqrt(2 / 2.0), sqrt(2 / 1.0), md);
    int inside = 0;
    for (int i = 0; i < ND; i++) if (w2[i] > 1 + 1e-9 && w2[i] < 2 - 1e-9) inside++;
    printf("  eigenvalues strictly inside the gap: %d of %d\n", inside, ND);
    CHECK(md < 1e-13, "all 32 eigenvalues on the two branches");
    CHECK_CLOSE(ac_top, 1.0, 1e-13, "acoustic top sqrt(2/m2)");
    CHECK_CLOSE(op_bot, sqrt(2.0), 1e-13, "optical bottom sqrt(2/m1)");
    CHECK_CLOSE(op_top, sqrt(3.0), 1e-13, "optical top sqrt(2 s)");
    CHECK(inside == 0, "nothing in the gap");
}

/* Fixed diatomic chain driven at site 1 inside the gap; prints the
 * cell-to-cell displacement ratios on the m1 sites. */
static void ex_stop_band(void)
{
    example("4.17", "a stop band: driving inside the gap");
    enum { NC = 40, N = 2 * NC };
    double A[N * N], b[N] = { 1 }, q[N], w2 = 1.5;
    chain_stiffness(A, N, NULL, 0);
    for (int i = 0; i < N; i++) A[i * N + i] -= w2 * ((i % 2) ? 2.0 : 1.0);
    gauss_solve(A, b, q, N);
    printf("omega^2 = 1.5 (omega = %.6f, inside the gap (1, %.6f))\n", sqrt(w2), sqrt(2.0));
    printf("cell-to-cell ratio q_{n+1}/q_n on the light sites:");
    for (int c = 0; c < 5; c++) printf(" %.6f", q[2 * c + 2] / q[2 * c]);
    double cosk = ((2 - w2) * (2 - 2 * w2) - 2) / 2;
    printf("\ncos k = %.4f, so k = pi + i kappa with cosh kappa = %.4f, e^-kappa = %.6f\n",
           cosk, -cosk, exp(-acosh(-cosk)));
    CHECK_CLOSE(cosk, -1.25, 1e-15, "cos k = -5/4");
    CHECK_CLOSE(exp(-acosh(-cosk)), 0.5, 1e-15, "e^-kappa = 1/2");
    for (int c = 0; c < 5; c++) CHECK_CLOSE(q[2 * c + 2] / q[2 * c], -0.5, 1e-12, "ratio -1/2 per cell");
}

/* Fixed chain of n unit masses with mass mi at the center; returns the top
 * eigenvalue, neighbor ratio of the top mode and its inverse participation
 * ratio sum u^4 (u = mass-weighted, normalized). */
static double impurity_top(int n, double mi, double *ratio, double *ipr)
{
    double *K = malloc((size_t)n * n * sizeof *K), *m = malloc((size_t)n * sizeof *m),
           *w2 = malloc((size_t)n * sizeof *w2), *U = malloc((size_t)n * n * sizeof *U);
    chain_stiffness(K, n, NULL, 0);
    for (int i = 0; i < n; i++) m[i] = 1;
    int c = n / 2;
    m[c] = mi;
    normal_modes(K, m, n, w2, U);
    double top = w2[n - 1];
    double qc = U[c * n + n - 1] / sqrt(m[c]), qn = U[(c + 1) * n + n - 1] / sqrt(m[c + 1]);
    *ratio = qn / qc;
    *ipr = 0;
    for (int j = 0; j < n; j++) *ipr += pow(U[j * n + n - 1], 4);
    free(K); free(m); free(w2); free(U);
    return top;
}

static void ex_light_impurity(void)
{
    example("4.18", "a light impurity binds a mode above the band");
    double r, ipr, top = impurity_top(101, 0.5, &r, &ipr);
    printf("N = 101, center mass 0.5: omega_top^2 = %.10f (theory 16/3 = %.10f)\n", top, 16.0 / 3);
    printf("  omega_top = %.6f > 2;  q_{c+1}/q_c = %.10f (theory -1/3)\n", sqrt(top), r);
    printf("  inverse participation ratio = %.6f (theory 0.275/0.75^2 = %.6f)\n", ipr, 0.275 / 0.5625);
    CHECK_CLOSE(top, 16.0 / 3, 1e-12, "omega^2 = 4/(1 - eps^2)");
    CHECK_CLOSE(r, -1.0 / 3, 1e-12, "neighbor ratio -m'/(2-m')");
    CHECK_CLOSE(ipr, 0.275 / 0.5625, 1e-12, "IPR of the localized mode");
}

static void ex_heavy_impurity(void)
{
    example("4.19", "a heavy impurity stays inside the band");
    double r, ipr, top = impurity_top(101, 2.0, &r, &ipr);
    double r0, ipr0, top0 = impurity_top(101, 1.0, &r0, &ipr0);
    printf("N = 101, center mass 2: omega_top = %.6f < 2,  IPR = %.6f\n", sqrt(top), ipr);
    printf("pure chain:             omega_top = %.6f,      IPR = %.6f (sine mode: 3/(2(N+1)) = %.6f)\n",
           sqrt(top0), ipr0, 3.0 / 204);
    CHECK(sqrt(top) < 2.0, "no mode above the band");
    CHECK(ipr < 0.03, "top mode stays extended");
    CHECK_CLOSE(sqrt(top0), 2 * sin(101 * M_PI / 204), 1e-12, "pure chain top");
    CHECK_CLOSE(ipr0, 3.0 / 204, 1e-12, "IPR of a sine mode");
}

static void ex_jacobi_cost(void)
{
    example("4.20", "counting Jacobi's work");
    printf("   N   sweeps   rotations    flops = 12 N x rotations   6 N^3 x sweeps\n");
    int Ns[] = { 10, 20, 40, 80 };
    for (int i = 0; i < 4; i++) {
        int N = Ns[i];
        double *K = malloc((size_t)N * N * sizeof *K), *w2 = malloc((size_t)N * sizeof *w2);
        chain_stiffness(K, N, NULL, 0);
        g_rotations = 0;
        int sw = normal_modes(K, NULL, N, w2, NULL);
        double fl = 12.0 * N * g_rotations, est = 6.0 * N * N * N * sw, md = 0;
        for (int k = 1; k <= N; k++)
            md = fmax(md, fabs(w2[k - 1] - 4 * pow(sin(k * M_PI / (2.0 * (N + 1))), 2)));
        printf("  %2d   %d        %6ld       %.3e                  %.3e\n", N, sw, g_rotations, fl, est);
        CHECK(md < 1e-13, "eigenvalues correct");
        CHECK(g_rotations <= (long)sw * N * (N - 1) / 2, "at most N(N-1)/2 rotations per sweep");
        CHECK(fl / est > 0.85 && fl / est <= 1.0, "flop count ~ 6 N^3 per sweep");
        CHECK(sw >= 5 && sw <= 10, "sweeps grow slowly");
        CHECK(g_rotations == (long)sw * N * (N - 1) / 2, "no rotation is skipped");
        CHECK_CLOSE(fl / est, (N - 1.0) / N, 1e-12, "shortfall is exactly (N-1)/N");
        free(K); free(w2);
    }
    printf("N = 1000, 10 sweeps: %.0e flops;  N log2 N = %.0f\n", 6e10, 1000 * log2(1000.0));
    CHECK_CLOSE(1000 * log2(1000.0), 9965.784, 1e-6, "N log2 N");
}

static void ex_blocks(void)
{
    example("4.21", "block-diagonalizing the diatomic ring by symmetry");
    enum { NC = 16, ND = 2 * NC };
    const double m1 = 1, m2 = 2;
    double w2[ND], blk[ND];
    g_rotations = 0;
    diatomic_ring(NC, m1, m2, w2);
    long rot = g_rotations;
    for (int c = 0; c < NC; c++) {
        double k = 2 * M_PI * c / NC;
        /* D(k) = [[2/m1, -(1+e^{-ik})/sqrt(m1 m2)], [c.c., 2/m2]]: 2x2 Hermitian */
        double complex off = -(1 + cexp(-I * k)) / sqrt(m1 * m2);
        double a = 2 / m1, d = 2 / m2, mid = (a + d) / 2;
        double rad = sqrt((a - d) * (a - d) / 4 + creal(off * conj(off)));
        blk[2 * c] = mid - rad;
        blk[2 * c + 1] = mid + rad;
    }
    qsort(blk, ND, sizeof blk[0], cmp_dbl);
    printf("32x32 Jacobi: %ld rotations;  16 blocks of 2x2: 16 closed-form solves\n", rot);
    printf("max |omega^2(Jacobi) - omega^2(blocks)| = %.1e\n", max_abs_diff(w2, blk, ND));
    CHECK(max_abs_diff(w2, blk, ND) < 1e-13, "blocks reproduce the full spectrum");
}

/* ---------------------------------------------------------------------------
 * Exercise answers
 * ------------------------------------------------------------------------- */
static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");
    /* 4.1: three masses */
    {
        double K[9], w2[3];
        chain_stiffness(K, 3, NULL, 0);
        normal_modes(K, NULL, 3, w2, NULL);
        printf("4.1  omega^2 = %.6f %.6f %.6f\n", w2[0], w2[1], w2[2]);
        CHECK_CLOSE(w2[0], 2 - sqrt(2.0), 1e-14, "Ex 4.1");
        CHECK_CLOSE(w2[1], 2, 1e-14, "Ex 4.1");
        CHECK_CLOSE(w2[2], 2 + sqrt(2.0), 1e-14, "Ex 4.1");
    }
    /* 4.2: weakly coupled pair, kappa = 1, eps = 0.05 */
    {
        double sp[3] = { 1, 0.05, 1 }, K[4], w2[2];
        chain_stiffness(K, 2, sp, 0);
        normal_modes(K, NULL, 2, w2, NULL);
        double Tb = 2 * M_PI / (sqrt(w2[1]) - sqrt(w2[0]));
        printf("4.2  omega = %.6f %.6f  beat period %.2f\n", sqrt(w2[0]), sqrt(w2[1]), Tb);
        CHECK_CLOSE(sqrt(w2[1]), sqrt(1.1), 1e-14, "Ex 4.2");
        CHECK_CLOSE(Tb, 128.73, 5e-5, "Ex 4.2 beat period");
    }
    /* 4.3: h = 1.03 stable, h = 1.04 unstable */
    {
        double r, a = verlet_max_q(1.03, 2000, &r), b = verlet_max_q(1.04, 2000, &r);
        printf("4.3  max |q|: h = 1.03 -> %.3f, h = 1.04 -> %.1e\n", a, b);
        CHECK(a < 10, "Ex 4.3 stable");
        CHECK(b > 1e10, "Ex 4.3 unstable");
        double w = 2 * sin(5 * M_PI / 12), hc = 2 / w, h = 1.04, t = 2 - h * h * w * w;
        double lam = (fabs(t) + sqrt(t * t - 4)) / 2;
        printf("4.3  h = 1.04 is %.2f%% above h_crit; growth factor per step %.4f\n", 100 * (h / hc - 1), lam);
        CHECK(h / hc - 1 < 0.005, "Ex 4.3: h exceeds h_crit by less than 0.5%");
        CHECK_CLOSE(lam, 1.210, 5e-4, "Ex 4.3: growth factor 1.210");
        CHECK(fabs(2000 * log10(lam) - 165.9) < 0.1, "Ex 4.3: 1.21^2000 ~ 1e166");
    }
    /* discussion of Example 4.14: (1/4)^19 is more than eleven orders */
    {
        double orders = 19 * log10(4.0);
        printf("Example 4.14 discussion: (1/4)^19 = 10^-%.2f\n", orders);
        CHECK(orders > 11 && orders < 12, "more than eleven orders of magnitude");
    }
    /* 4.4: Verlet's numerical frequency */
    {
        double w = 2 * sin(5 * M_PI / 12), h = 0.1, W = acos(1 - h * h * w * w / 2) / h;
        printf("4.4  Omega/omega - 1 = %.6f   h^2 w^2/24 = %.6f\n", W / w - 1, h * h * w * w / 24);
        CHECK_CLOSE(W / w - 1, 0.001562, 1e-6, "Ex 4.4");
        CHECK_CLOSE(W / w - 1, h * h * w * w / 24, 1e-5, "Ex 4.4 leading term");
    }
    /* 4.5: masses needed for 0.1% on omega_1 */
    {
        int N = 1;
        while (1 - sin(M_PI / (2.0 * (N + 1))) / (M_PI / (2.0 * (N + 1))) >= 1e-3) N++;
        printf("4.5  smallest N with rel. error < 1e-3: %d\n", N);
        CHECK(N == 20, "Ex 4.5");
    }
    /* 4.8: energy fractions of an end pluck */
    {
        double E5 = 2 * pow(sin(5 * M_PI / 12), 2) * pow(sin(5 * M_PI / 6), 2) / 3;
        double E1 = 2 * pow(sin(M_PI / 12), 2) * pow(sin(M_PI / 6), 2) / 3;
        printf("4.8  E_5 = %.5f  E_1 = %.6f\n", E5, E1);
        CHECK_CLOSE(E5, 0.15550, 1e-5, "Ex 4.8");
        CHECK_CLOSE(E1, 0.011165, 1e-6, "Ex 4.8");
    }
    /* 4.9: ring of 6 */
    {
        double K[36], w2[6], want[6] = { 0, 1, 1, 3, 3, 4 };
        chain_stiffness(K, 6, NULL, 1);
        normal_modes(K, NULL, 6, w2, NULL);
        printf("4.9  ring of 6: %.4f %.4f %.4f %.4f %.4f %.4f\n",
               fabs(w2[0]), w2[1], w2[2], w2[3], w2[4], w2[5]);
        CHECK(max_abs_diff(w2, want, 6) < 1e-14, "Ex 4.9");
    }
    /* 4.11, 4.12 */
    {
        printf("4.11 phase velocity at k = pi: %.4f\n", 2 / M_PI);
        printf("4.12 v_g(3pi/2) = %.4f\n", cos(3 * M_PI / 4));
        CHECK_CLOSE(2 / M_PI, 0.6366, 1e-4, "Ex 4.11");
        CHECK_CLOSE(cos(3 * M_PI / 4), -0.7071, 1e-4, "Ex 4.12");
    }
    /* 4.13: DOS normalization and fraction above 1.9 */
    {
        /* integral of (2/pi)/sqrt(4 - w^2) with w = 2 sin(theta): (2/pi) * pi/2 */
        int n = 100000;
        double s = 0;
        for (int i = 0; i < n; i++) {
            double th = (i + 0.5) * (M_PI / 2) / n, w = 2 * sin(th);
            s += 2 / M_PI / sqrt(4 - w * w) * 2 * cos(th) * (M_PI / 2) / n;
        }
        double above = 1 - 2 / M_PI * asin(0.95);
        printf("4.13 integral of g = %.12f   fraction above 1.9 = %.5f\n", s, above);
        CHECK_CLOSE(s, 1.0, 1e-10, "Ex 4.13 normalization");
        CHECK_CLOSE(above, 0.20217, 1e-5, "Ex 4.13");
    }
    /* 4.14: LC ladder cutoff */
    {
        double wc = 2 / sqrt(1e-3 * 1e-6);
        printf("4.14 omega_c = %.0f rad/s  f_c = %.0f Hz\n", wc, wc / (2 * M_PI));
        CHECK_CLOSE(wc, 63246, 1e-5, "Ex 4.14");
        CHECK_CLOSE(wc / (2 * M_PI), 10066, 1e-4, "Ex 4.14");
    }
    /* 4.15: SSH springs 1, 0.5, ring of 16 cells */
    {
        enum { NC = 16, N = 2 * NC };
        double sp[N + 1], K[N * N], w2[N];
        for (int i = 0; i <= N; i++) sp[i] = (i % 2) ? 1.0 : 0.5;
        chain_stiffness(K, N, sp, 1);
        normal_modes(K, NULL, N, w2, NULL);
        printf("4.15 SSH gap: (%.6f, %.6f)\n", sqrt(w2[NC - 1]), sqrt(w2[NC]));
        CHECK_CLOSE(sqrt(w2[NC - 1]), 1.0, 1e-13, "Ex 4.15 lower edge");
        CHECK_CLOSE(sqrt(w2[NC]), sqrt(2.0), 1e-13, "Ex 4.15 upper edge");
        for (int i = 0; i <= N; i++) sp[i] = 0.75;
        chain_stiffness(K, N, sp, 1);
        normal_modes(K, NULL, N, w2, NULL);
        printf("     equal springs 0.75: gap %.1e\n", w2[NC] - w2[NC - 1]);
        CHECK(fabs(w2[NC] - w2[NC - 1]) < 1e-13, "Ex 4.15 gap closes");
    }
    /* 4.16: diatomic sound speed per cell */
    {
        double k = 1e-4, s = 1.5, w = sqrt(s - sqrt(s * s - 4 * pow(sin(k / 2), 2) / 2));
        printf("4.16 v_cell = %.6f  1/sqrt(6) = %.6f\n", w / k, 1 / sqrt(6.0));
        CHECK_CLOSE(w / k, 1 / sqrt(6.0), 1e-7, "Ex 4.16");
    }
    /* 4.17: light impurity m' = 0.25 */
    {
        double r, ipr, top = impurity_top(101, 0.25, &r, &ipr);
        printf("4.17 omega^2 = %.6f omega = %.6f ratio = %.6f\n", top, sqrt(top), r);
        CHECK_CLOSE(top, 4 / (1 - 0.5625), 1e-12, "Ex 4.17");
        CHECK_CLOSE(sqrt(top), 3.023716, 1e-6, "Ex 4.17");
        CHECK_CLOSE(r, -1.0 / 7, 1e-12, "Ex 4.17");
    }
    /* 4.19: cost */
    {
        printf("4.19 Jacobi ~ %.0e flops, FFT ~ %.0f, ratio ~ %.0e\n",
               10 * 6e9, 1000 * log2(1000.0), 6e10 / (1000 * log2(1000.0)));
        CHECK_CLOSE(6e10 / (1000 * log2(1000.0)), 6.0e6, 0.01, "Ex 4.19");
        double N = 1000, mult = 8 * N * N * (N - 1) / 2;   /* 8N multiplications per rotation */
        printf("4.19 multiplications only: 10 sweeps x 8N x N(N-1)/2 = %.1e\n", 10 * mult);
        CHECK_CLOSE(10 * mult, 4e10, 0.01, "Ex 4.19: multiplications only give ~4e10");
    }
    /* 4.20: size of the computed zero mode */
    {
        enum { N = 8 };
        double K[N * N], w2[N];
        chain_stiffness(K, N, NULL, 1);
        normal_modes(K, NULL, N, w2, NULL);
        printf("4.20 |zero mode| = %.1e  eps*||K|| = %.1e\n", fabs(w2[0]), 4 * DBL_EPSILON);
        CHECK(fabs(w2[0]) < 10 * 4 * DBL_EPSILON, "Ex 4.20");
    }
}

int main(void)
{
    ex_two_masses();
    ex_unequal_masses();
    ex_center_pluck();
    ex_verlet_modes();
    ex_stability();
    ex_course_chain();
    ex_continuum();
    ex_dst_shapes();
    ex_dst_pluck();
    ex_ring8();
    ex_circulant();
    ex_aliasing();
    ex_group_velocity();
    ex_evanescent();
    ex_dos();
    ex_diatomic();
    ex_stop_band();
    ex_light_impurity();
    ex_heavy_impurity();
    ex_jacobi_cost();
    ex_blocks();
    exercise_answers();
    return book_finish(4);
}
