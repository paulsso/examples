/* ============================================================================
 * ch02.c - worked examples of Chapter 2, "Linear Algebra: Ax = b and
 * Eigenvalues". Every number the chapter quotes is printed here and checked
 * against an independent value: an exact solution, a closed-form eigenvalue,
 * an exact inverse, an invariant of the algorithm, or a second method.
 *
 * The course's own routines gauss_solve and jacobi_eigenvalues (main.c) are
 * reused directly; the rest (LU with a permutation record, condition
 * numbers, power/inverse/Rayleigh-quotient iteration, Jacobi with history
 * and eigenvectors, Sturm counts) are small functions defined below.
 *
 * Build: make book-check CH=2   (C11 + libm, deterministic, < 1 s)
 * ========================================================================== */
#define main course_main
#include "../../main.c"
#undef main

#include <float.h>

#include "book_check.h"

#define EPS DBL_EPSILON /* 2^-52, the spacing of doubles at 1 */

/* ---------------------------------------------------------------------------
 * Small dense-matrix helpers (row-major n x n).
 * ------------------------------------------------------------------------- */
static void *xcalloc(size_t n, size_t size)
{
    void *p = calloc(n, size);
    if (!p) { perror("calloc"); exit(2); }
    return p;
}

static void matvec(const double *A, int n, const double *x, double *y)
{
    for (int i = 0; i < n; i++) {
        double s = 0;
        for (int j = 0; j < n; j++) s += A[i * n + j] * x[j];
        y[i] = s;
    }
}

static double dotn(const double *a, const double *b, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

static void normalize(double *v, int n)
{
    double s = sqrt(dotn(v, v, n));
    for (int i = 0; i < n; i++) v[i] /= s;
}

static double norm1(const double *A, int n)      /* max column sum */
{
    double m = 0;
    for (int c = 0; c < n; c++) {
        double s = 0;
        for (int r = 0; r < n; r++) s += fabs(A[r * n + c]);
        m = fmax(m, s);
    }
    return m;
}

static double norm_inf(const double *A, int n)   /* max row sum */
{
    double m = 0;
    for (int r = 0; r < n; r++) {
        double s = 0;
        for (int c = 0; c < n; c++) s += fabs(A[r * n + c]);
        m = fmax(m, s);
    }
    return m;
}

static double norm_frob(const double *A, int n)
{
    double s = 0;
    for (int i = 0; i < n * n; i++) s += A[i] * A[i];
    return sqrt(s);
}

static double vmax_abs(const double *x, int n)
{
    double m = 0;
    for (int i = 0; i < n; i++) m = fmax(m, fabs(x[i]));
    return m;
}

static void tridiag_laplacian(double *A, int n)  /* tridiag(-1, 2, -1) */
{
    memset(A, 0, (size_t)n * n * sizeof *A);
    for (int i = 0; i < n; i++) {
        A[i * n + i] = 2;
        if (i) A[i * n + i - 1] = A[(i - 1) * n + i] = -1;
    }
}

static double laplacian_eig(int k, int n)        /* lambda_k = 4 sin^2(k pi / 2(n+1)) */
{
    double s = sin(k * M_PI / (2.0 * (n + 1)));
    return 4 * s * s;
}

/* ---------------------------------------------------------------------------
 * LU factorization with partial pivoting, PA = LU, stored in place.
 * Optional instrumentation: a flop counter and the growth factor
 * (largest |entry| ever produced, over largest |entry| of A).
 * ------------------------------------------------------------------------- */
static long g_flops;
static double g_growth;

static int lu_factor(double *A, int n, int *perm)
{
    double amax = 0, gmax = 0;
    for (int i = 0; i < n * n; i++) amax = fmax(amax, fabs(A[i]));
    gmax = amax;
    for (int i = 0; i < n; i++) perm[i] = i;
    for (int k = 0; k < n; k++) {
        int p = k;
        for (int r = k + 1; r < n; r++)
            if (fabs(A[r * n + k]) > fabs(A[p * n + k])) p = r;
        if (A[p * n + k] == 0.0) return 0;
        if (p != k) {
            for (int c = 0; c < n; c++) {
                double t = A[k * n + c]; A[k * n + c] = A[p * n + c]; A[p * n + c] = t;
            }
            int t = perm[k]; perm[k] = perm[p]; perm[p] = t;
        }
        for (int r = k + 1; r < n; r++) {
            double l = (A[r * n + k] /= A[k * n + k]);
            g_flops++;
            for (int c = k + 1; c < n; c++) {
                A[r * n + c] -= l * A[k * n + c];
                g_flops += 2;
                gmax = fmax(gmax, fabs(A[r * n + c]));
            }
        }
    }
    g_growth = gmax / amax;
    return 1;
}

static void lu_solve(const double *LU, int n, const int *perm, const double *b, double *x)
{
    for (int i = 0; i < n; i++) {               /* L y = P b */
        double s = b[perm[i]];
        for (int j = 0; j < i; j++) s -= LU[i * n + j] * x[j];
        x[i] = s;
    }
    for (int i = n - 1; i >= 0; i--) {          /* U x = y */
        double s = x[i];
        for (int j = i + 1; j < n; j++) s -= LU[i * n + j] * x[j];
        x[i] = s / LU[i * n + i];
    }
}

/* Inverse by n solves against the columns of I. */
static void lu_inverse(const double *A, int n, double *Ai)
{
    double *LU = xcalloc((size_t)n * n, sizeof *LU);
    double *e = xcalloc((size_t)n, sizeof *e), *col = xcalloc((size_t)n, sizeof *col);
    int *perm = xcalloc((size_t)n, sizeof *perm);
    memcpy(LU, A, (size_t)n * n * sizeof *LU);
    lu_factor(LU, n, perm);
    for (int j = 0; j < n; j++) {
        memset(e, 0, (size_t)n * sizeof *e);
        e[j] = 1;
        lu_solve(LU, n, perm, e, col);
        for (int i = 0; i < n; i++) Ai[i * n + j] = col[i];
    }
    free(LU); free(e); free(col); free(perm);
}

static double cond1(const double *A, int n)      /* kappa_1 = |A|_1 |A^-1|_1 */
{
    double *Ai = xcalloc((size_t)n * n, sizeof *Ai);
    lu_inverse(A, n, Ai);
    double k = norm1(A, n) * norm1(Ai, n);
    free(Ai);
    return k;
}

/* Gaussian elimination WITHOUT pivoting, 2 x 2, to show what goes wrong. */
static void solve2_nopivot(const double A[4], const double b[2], double x[2])
{
    double l = A[2] / A[0];
    double u22 = A[3] - l * A[1];
    double y2 = b[1] - l * b[0];
    x[1] = y2 / u22;
    x[0] = (b[0] - A[1] * x[1]) / A[0];
}

/* Exact inverse of the Hilbert matrix (1-based closed form), in doubles. */
static double binom(int n, int k)
{
    double r = 1;
    for (int i = 1; i <= k; i++) r = r * (n - k + i) / i;
    return r;
}

static void hilbert_inverse_exact(int n, double *Hi)
{
    for (int i = 1; i <= n; i++)
        for (int j = 1; j <= n; j++) {
            double c = binom(i + j - 2, i - 1);
            Hi[(i - 1) * n + (j - 1)] = (((i + j) % 2) ? -1.0 : 1.0) * (i + j - 1) *
                                        binom(n + i - 1, n - j) * binom(n + j - 1, n - i) * c * c;
        }
}

/* ---------------------------------------------------------------------------
 * Jacobi eigenvalue method with eigenvectors (columns of V) and an optional
 * history of off(A) = sqrt(sum_{i != j} a_ij^2) before each sweep.
 * ------------------------------------------------------------------------- */
static double offnorm(const double *A, int n)
{
    double off = 0;
    for (int p = 0; p < n; p++)
        for (int q = 0; q < n; q++)
            if (p != q) off += A[p * n + q] * A[p * n + q];
    return sqrt(off);
}

static long g_rotations;

static void jacobi_rotate(double *A, int n, int p, int q, double *V)
{
    double apq = A[p * n + q];
    double theta = (A[q * n + q] - A[p * n + p]) / (2 * apq);
    double t = (theta >= 0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
    double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
    for (int k = 0; k < n; k++) {               /* columns p, q: A J */
        double akp = A[k * n + p], akq = A[k * n + q];
        A[k * n + p] = c * akp - s * akq;
        A[k * n + q] = s * akp + c * akq;
    }
    for (int k = 0; k < n; k++) {               /* rows p, q: J^T (A J) */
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
    g_rotations++;
}

static int jacobi_eig(double *A, int n, double *eig, double *V, double *hist, int nhist)
{
    if (V)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) V[i * n + j] = (i == j);
    double scale = 0;
    for (int i = 0; i < n * n; i++) scale = fmax(scale, fabs(A[i]));
    int sweep;
    for (sweep = 0; sweep < 100; sweep++) {
        double off = offnorm(A, n);
        if (hist && sweep < nhist) hist[sweep] = off;
        if (off <= 1e-15 * scale) break;
        for (int p = 0; p < n; p++)
            for (int q = p + 1; q < n; q++)
                if (fabs(A[p * n + q]) >= 1e-300) jacobi_rotate(A, n, p, q, V);
    }
    for (int i = 0; i < n; i++) eig[i] = A[i * n + i];
    for (int i = 0; i < n; i++) {               /* selection sort, columns follow */
        int m = i;
        for (int j = i + 1; j < n; j++) if (eig[j] < eig[m]) m = j;
        if (m != i) {
            double t = eig[i]; eig[i] = eig[m]; eig[m] = t;
            if (V)
                for (int k = 0; k < n; k++) {
                    double u = V[k * n + i]; V[k * n + i] = V[k * n + m]; V[k * n + m] = u;
                }
        }
    }
    return sweep;
}

/* ---------------------------------------------------------------------------
 * Sturm sequences for a symmetric tridiagonal matrix (diag d, off-diag e).
 * ------------------------------------------------------------------------- */
static int sturm_count(const double *d, const double *e, int n, double x)
{
    int cnt = 0;
    double q = d[0] - x;
    if (q < 0) cnt++;
    for (int i = 1; i < n; i++) {
        if (q == 0) q = 1e-300;
        q = d[i] - x - e[i - 1] * e[i - 1] / q;
        if (q < 0) cnt++;
    }
    return cnt;
}

static int g_bisect_steps;

static double sturm_eig(const double *d, const double *e, int n, int k, double lo, double hi)
{
    int it;
    for (it = 0; it < 200 && hi - lo > 1e-15 * fmax(1.0, fabs(hi)); it++) {
        double mid = 0.5 * (lo + hi);
        if (sturm_count(d, e, n, mid) > k) hi = mid; else lo = mid;
    }
    g_bisect_steps = it;
    return 0.5 * (lo + hi);
}

/* Shooting: run the three-term recurrence (T - x I) psi = 0 from psi_0 = 0,
 * psi_1 = 1 and count sign changes of psi_1..psi_{n+1}. */
static int recurrence_nodes(const double *d, const double *e, int n, double x)
{
    double prev = 0, cur = 1;
    int nodes = 0;
    for (int i = 0; i < n; i++) {
        double eprev = i ? e[i - 1] : 0;
        double next = -((d[i] - x) * cur + eprev * prev) / e[i];   /* e[n-1] := e[n-2] */
        if ((cur > 0 && next <= 0) || (cur < 0 && next >= 0)) nodes++;
        prev = cur;
        cur = next;
    }
    return nodes;
}

/* ===========================================================================
 * The examples
 * ======================================================================== */
static const double A4[16] = {   /* main.c's demo matrix */
    4, -1, 0, 1,
    -1, 5, 2, 0,
    0, 2, 6, -1,
    1, 0, -1, 3,
};

static void sub1_elimination(void)
{
    example("2.1", "gauss_solve on a 4x4 system");
    {
        double A[16], b[4], x[4], r[4];
        const double x_true[4] = { 1.0, -2.0, 0.5, 3.0 };
        matvec(A4, 4, x_true, b);
        memcpy(A, A4, sizeof A);
        double bb[4];
        memcpy(bb, b, sizeof bb);
        gauss_solve(A, bb, x, 4);
        double err = 0;
        for (int i = 0; i < 4; i++) err = fmax(err, fabs(x[i] - x_true[i]));
        matvec(A4, 4, x, r);
        double res = 0;
        for (int i = 0; i < 4; i++) res = fmax(res, fabs(r[i] - b[i]));
        printf("b = A x_true = (%g, %g, %g, %g)\n", b[0], b[1], b[2], b[3]);
        printf("x = (%.17g, %.17g, %.17g, %.17g)\n", x[0], x[1], x[2], x[3]);
        printf("max |x - x_true| = %.2e   max |b - A x| = %.2e\n", err, res);
        CHECK(b[0] == 9 && b[1] == -10 && b[2] == -4 && b[3] == 9.5, "b by hand");
        CHECK_CLOSE(err, 1.11e-16, 0.01e-16, "forward error is one ulp of 0.5");
        CHECK(err <= 2 * EPS, "solution correct to roundoff");
        CHECK(res <= 4 * EPS * 10, "residual at roundoff level");
    }

    example("2.2", "a tiny pivot with and without pivoting");
    {
        const double A[4] = { 1e-20, 1, 1, 1 };
        const double b[2] = { 1, 2 };
        double xn[2], xp[2];
        solve2_nopivot(A, b, xn);
        double Ap[4] = { 1e-20, 1, 1, 1 }, bp[2] = { 1, 2 };
        gauss_solve(Ap, bp, xp, 2);
        double x0 = 1.0 / (1.0 - 1e-20), x1 = (1.0 - 2e-20) / (1.0 - 1e-20);
        printf("exact (to 20 digits):  x = (%.15f, %.15f)\n", x0, x1);
        printf("no pivoting:           x = (%.15f, %.15f)\n", xn[0], xn[1]);
        printf("partial pivoting:      x = (%.15f, %.15f)\n", xp[0], xp[1]);
        CHECK(xn[0] == 0.0 && xn[1] == 1.0, "no pivoting loses x1 entirely");
        CHECK_CLOSE(xp[0], 1.0, 1e-15, "pivoting recovers x1 = 1");
        CHECK_CLOSE(xp[1], 1.0, 1e-15, "pivoting recovers x2 = 1");
    }

    example("2.3", "counting the flops of LU");
    {
        printf("    n     flops counted   2n^3/3 - n^2/2 - n/6   ratio to 2n^3/3\n");
        int ns[3] = { 10, 100, 400 };
        for (int t = 0; t < 3; t++) {
            int n = ns[t];
            double *A = xcalloc((size_t)n * n, sizeof *A);
            int *perm = xcalloc((size_t)n, sizeof *perm);
            g_rng = 3;
            for (int i = 0; i < n * n; i++) A[i] = rng_uniform() - 0.5;
            g_flops = 0;
            lu_factor(A, n, perm);
            long formula = (4L * n * n * n - 3L * n * n - n) / 6;
            double ratio = g_flops / (2.0 * n * n * n / 3.0);
            printf("  %4d   %12ld   %12ld            %.4f\n", n, g_flops, formula, ratio);
            CHECK(g_flops == formula, "flop count n=%d equals the closed form", n);
            CHECK_CLOSE(ratio, 1.0 - 3.0 / (4.0 * n) - 1.0 / (4.0 * n * n), 1e-12, "ratio");
            free(A); free(perm);
        }
    }
}

static void sub1_stability(void)
{
    example("2.4", "Wilkinson's matrix: growth factor 2^(n-1)");
    {
        printf("    n   growth factor   2^(n-1)\n");
        int ns[4] = { 5, 10, 20, 40 };
        for (int t = 0; t < 4; t++) {
            int n = ns[t];
            double *W = xcalloc((size_t)n * n, sizeof *W);
            int *perm = xcalloc((size_t)n, sizeof *perm);
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < i; j++) W[i * n + j] = -1;
                W[i * n + i] = 1;
                W[i * n + n - 1] = 1;
            }
            lu_factor(W, n, perm);
            int swaps = 0;
            for (int i = 0; i < n; i++) swaps += perm[i] != i;
            printf("  %3d   %.6e   %.6e\n", n, g_growth, ldexp(1.0, n - 1));
            CHECK(g_growth == ldexp(1.0, n - 1), "growth 2^(n-1), n=%d", n);
            CHECK(swaps == 0, "no row swaps");
            free(W); free(perm);
        }
    }

    example("2.5", "backward error of a random 200x200 solve");
    {
        int n = 200;
        double *A = xcalloc((size_t)n * n, sizeof *A), *LU = xcalloc((size_t)n * n, sizeof *LU);
        double *xt = xcalloc((size_t)n, sizeof *xt), *b = xcalloc((size_t)n, sizeof *b);
        double *x = xcalloc((size_t)n, sizeof *x), *r = xcalloc((size_t)n, sizeof *r);
        int *perm = xcalloc((size_t)n, sizeof *perm);
        g_rng = 5;
        for (int i = 0; i < n * n; i++) A[i] = 2 * rng_uniform() - 1;
        for (int i = 0; i < n; i++) xt[i] = 2 * rng_uniform() - 1;
        matvec(A, n, xt, b);
        memcpy(LU, A, (size_t)n * n * sizeof *LU);
        lu_factor(LU, n, perm);
        double rho = g_growth;
        lu_solve(LU, n, perm, b, x);
        matvec(A, n, x, r);
        for (int i = 0; i < n; i++) r[i] = b[i] - r[i];
        double eta = vmax_abs(r, n) / (norm_inf(A, n) * vmax_abs(x, n));
        double fe = 0;
        for (int i = 0; i < n; i++) fe = fmax(fe, fabs(x[i] - xt[i]));
        fe /= vmax_abs(xt, n);
        double kap = cond1(A, n);
        printf("growth factor rho = %.2f   (bound 2^199 = %.1e)\n", rho, ldexp(1.0, 199));
        printf("backward error eta = |r|/(|A| |x|) = %.2e = %.2f eps\n", eta, eta / EPS);
        printf("kappa_1(A) = %.2e   forward error = %.2e   (kappa*eps = %.2e)\n",
               kap, fe, kap * EPS);
        CHECK(rho < pow(n, 2.0 / 3.0), "growth factor below n^(2/3)");
        CHECK_CLOSE(rho, 20.20, 0.005 / 20.2, "quoted rho");
        CHECK(eta < 10 * EPS, "backward error a few units of roundoff");
        CHECK_CLOSE(eta / EPS, 2.44, 0.005 / 2.44, "quoted eta/u");
        CHECK(fe < kap * EPS, "forward error below kappa*u");
        CHECK(fe > eta, "forward error exceeds backward error");
        free(A); free(LU); free(xt); free(b); free(x); free(r); free(perm);
    }
}

static void sub2_norms(void)
{
    example("2.6", "four norms of the 4x4 matrix");
    {
        double A[16], eig[4];
        memcpy(A, A4, sizeof A);
        double n1 = norm1(A4, 4), ni = norm_inf(A4, 4), nf = norm_frob(A4, 4);
        jacobi_eigenvalues(A, 4, eig);
        double n2 = eig[3];
        printf("|A|_1 = %g   |A|_inf = %g   |A|_F = %g   |A|_2 = lambda_max = %.6f\n",
               n1, ni, nf, n2);
        printf("eigenvalues: %.6f %.6f %.6f %.6f\n", eig[0], eig[1], eig[2], eig[3]);
        printf("kappa_2 = lambda_max/lambda_min = %.4f   kappa_1 = %.4f\n",
               eig[3] / eig[0], cond1(A4, 4));
        CHECK(n1 == 9 && ni == 9 && nf == 10, "hand values 9, 9, 10");
        CHECK(n2 <= nf && n2 <= sqrt(n1 * ni), "|A|_2 <= |A|_F and <= sqrt(|A|_1 |A|_inf)");
        CHECK_CLOSE(eig[0] + eig[1] + eig[2] + eig[3], 18.0, 1e-13, "sum of eigenvalues = trace");
        CHECK_CLOSE(eig[0] * eig[0] + eig[1] * eig[1] + eig[2] * eig[2] + eig[3] * eig[3],
                    100.0, 1e-13, "sum of squares = |A|_F^2");
        CHECK(eig[0] > 0, "A is positive definite");
    }

    example("2.7", "a nearly singular 2x2 system amplifies kappa");
    {
        double d = 1e-4, pert = 1e-8;
        double A[4] = { 1, 1, 1, 1 + d }, b[2] = { 2, 2 + d }, x[2];
        double Ap[4] = { 1, 1, 1, 1 + d }, bp[2] = { 2 + pert, 2 + d - pert }, xp[2];
        double b0[2] = { 2, 2 + d };
        gauss_solve(A, b, x, 2);
        gauss_solve(Ap, bp, xp, 2);
        double kinf = (2 + d) * (2 + d) / d;
        double relx = fmax(fabs(xp[0] - x[0]), fabs(xp[1] - x[1])) / fmax(fabs(x[0]), fabs(x[1]));
        double relb = pert / fmax(fabs(b0[0]), fabs(b0[1]));
        printf("x = (%.12f, %.12f)   perturbed x = (%.8f, %.8f)\n", x[0], x[1], xp[0], xp[1]);
        printf("relative change in b %.3e, in x %.3e, amplification %.1f\n",
               relb, relx, relx / relb);
        printf("kappa_inf = (2 + delta)^2/delta = %.1f\n", kinf);
        CHECK_CLOSE(x[0], 1.0, 1e-11, "x0 = 1");
        CHECK_CLOSE(x[1], 1.0, 1e-11, "x1 = 1");
        CHECK_CLOSE(relx / relb / kinf, 1.0, 1e-5, "bound attained: amplification = kappa");
    }

    example("2.8", "condition number of tridiag(-1, 2, -1)");
    {
        printf("    n   kappa_2 (Jacobi)   cot^2(pi/2(n+1))   4(n+1)^2/pi^2   kappa_1   n(n+2)/2\n");
        int ns[2] = { 10, 100 };
        for (int t = 0; t < 2; t++) {
            int n = ns[t];
            double *A = xcalloc((size_t)n * n, sizeof *A), *eig = xcalloc((size_t)n, sizeof *eig);
            tridiag_laplacian(A, n);
            double k1 = cond1(A, n);
            jacobi_eigenvalues(A, n, eig);
            double k2 = eig[n - 1] / eig[0];
            double ct = 1.0 / tan(M_PI / (2.0 * (n + 1)));
            double asym = 4.0 * (n + 1) * (n + 1) / (M_PI * M_PI);
            printf("  %3d   %14.4f   %14.4f   %13.4f   %7.1f   %8d\n",
                   n, k2, ct * ct, asym, k1, n * (n + 2) / 2);
            CHECK_CLOSE(k2, ct * ct, 1e-9, "kappa_2 = cot^2");
            CHECK_CLOSE(k1, n * (n + 2) / 2.0, 1e-10, "kappa_1 = n(n+2)/2 for even n");
            double x = M_PI / (2.0 * (n + 1));
            CHECK_CLOSE((asym / (ct * ct) - 1) / (2.0 / 3.0 * x * x), 1.0, 0.02, "relative gap (2/3)x^2");
            free(A); free(eig);
        }
    }
}

static double g_hilbert_kappa[13], g_hilbert_err[13];

static void sub2_hilbert(void)
{
    example("2.9", "Hilbert systems: forward and backward error");
    {
        printf("   n    kappa_1(H)   forward err   err/(kappa*eps)   backward err\n");
        for (int n = 4; n <= 12; n += 2) {
            double *H = xcalloc((size_t)n * n, sizeof *H), *LU = xcalloc((size_t)n * n, sizeof *LU);
            double *Hi = xcalloc((size_t)n * n, sizeof *Hi);
            double b[12], x[12], r[12], one[12];
            int perm[12];
            for (int i = 0; i < n; i++) {
                one[i] = 1.0;
                for (int j = 0; j < n; j++) H[i * n + j] = 1.0 / (i + j + 1);
            }
            matvec(H, n, one, b);
            memcpy(LU, H, (size_t)n * n * sizeof *LU);
            lu_factor(LU, n, perm);
            lu_solve(LU, n, perm, b, x);
            double fe = 0, xm = 0, rm = 0, hm = 0;
            matvec(H, n, x, r);
            for (int i = 0; i < n; i++) {
                fe = fmax(fe, fabs(x[i] - 1.0));
                xm = fmax(xm, fabs(x[i]));
                rm = fmax(rm, fabs(r[i] - b[i]));
            }
            hm = norm_inf(H, n);
            double kap = cond1(H, n), be = rm / (hm * xm);
            printf("  %2d   %.3e    %.3e      %.3e         %.2e\n",
                   n, kap, fe, fe / (kap * EPS), be);
            hilbert_inverse_exact(n, Hi);
            double kex = norm1(H, n) * norm1(Hi, n);
            if (n <= 10)
                CHECK_CLOSE(kap / kex, 1.0, 1e-3, "kappa_1 from LU agrees with exact inverse");
            else
                CHECK(kap / kex > 0.5 && kap / kex < 2, "kappa_1(H_12) right to a factor 2");
            CHECK(fe <= kap * EPS * n, "forward error <= n kappa eps (n=%d)", n);
            CHECK(fe / (kap * EPS) > 0.03 && fe / (kap * EPS) < 0.1, "ratio about 0.05");
            CHECK(be < 10 * EPS, "backward error at roundoff (n=%d)", n);
            g_hilbert_kappa[n] = kex;
            g_hilbert_err[n] = fe;
            free(H); free(LU); free(Hi);
        }
        CHECK(g_hilbert_err[12] > 0.3 && g_hilbert_err[12] < 0.4, "n = 12 answer 36%% wrong");
    }

    example("2.10", "digits lost and the growth rate of kappa");
    {
        printf("   n   log10(kappa)   correct digits   16 - log10(kappa)\n");
        for (int n = 4; n <= 12; n += 2) {
            double lk = log10(g_hilbert_kappa[n]);
            double dig = -log10(g_hilbert_err[n]);
            printf("  %2d      %5.2f          %5.2f            %5.2f\n", n, lk, dig, 16 - lk);
            CHECK(fabs(dig - (16 - lk)) < 1.5, "digits = 16 - log10 kappa within 1.5 (n=%d)", n);
        }
        double slope = log(g_hilbert_kappa[12] / g_hilbert_kappa[4]) / 8.0;
        double theory = 4.0 * log(1.0 + sqrt(2.0));
        printf("d ln(kappa)/dn from n = 4 to 12: %.3f   asymptotic 4 ln(1 + sqrt 2) = %.4f\n",
               slope, theory);
        CHECK_CLOSE(slope, 3.49, 0.01, "measured slope");
        CHECK_CLOSE(theory, 3.5255, 1e-4, "4 ln(1+sqrt2)");
        CHECK(fabs(slope - theory) < 0.1, "slope near asymptotic rate");
    }
}

/* Shared state of the iteration examples (theory_examples.c's sequence). */
enum { N = 10 };
static double TA[N * N], lam[N];

static void sub3_model(void)
{
    tridiag_laplacian(TA, N);
    for (int k = 1; k <= N; k++) lam[k - 1] = laplacian_eig(k, N);

    example("2.11", "exact eigenpairs of tridiag(-1, 2, -1)");
    {
        double M[9] = { 2, -1, 0, -1, 2, -1, 0, -1, 2 }, e3[3];
        jacobi_eigenvalues(M, 3, e3);
        printf("n = 3, jacobi_eigenvalues: %.6f %.6f %.6f\n", e3[0], e3[1], e3[2]);
        printf("        2 - sqrt 2, 2, 2 + sqrt 2: %.6f %.6f %.6f\n",
               2 - sqrt(2.0), 2.0, 2 + sqrt(2.0));
        CHECK_CLOSE(e3[0], 2 - sqrt(2.0), 1e-12, "2 - sqrt 2");
        CHECK_CLOSE(e3[1], 2.0, 1e-12, "2");
        CHECK_CLOSE(e3[2], 2 + sqrt(2.0), 1e-12, "2 + sqrt 2");
        double worst = 0, orth = 0;
        for (int k = 1; k <= N; k++) {
            double v[N], w[N];
            for (int j = 1; j <= N; j++) v[j - 1] = sin(j * k * M_PI / (N + 1));
            matvec(TA, N, v, w);
            for (int j = 0; j < N; j++) worst = fmax(worst, fabs(w[j] - lam[k - 1] * v[j]));
            for (int l = k + 1; l <= N; l++) {
                double u[N];
                for (int j = 1; j <= N; j++) u[j - 1] = sin(j * l * M_PI / (N + 1));
                orth = fmax(orth, fabs(dotn(u, v, N)));
            }
        }
        printf("n = 10, max |A v_k - lambda_k v_k| over all k: %.1e\n", worst);
        printf("        max |v_k . v_l|, k != l:              %.1e\n", orth);
        CHECK(worst < 1e-14, "sine vectors are eigenvectors");
        CHECK(orth < 1e-14, "and mutually orthogonal");
    }

    example("2.12", "the shape of the spectrum, n = 10");
    {
        printf("   k   lambda_k    (k pi/11)^2   gap to next\n");
        for (int k = 1; k <= N; k++) {
            double c = pow(k * M_PI / (N + 1), 2);
            if (k < N)
                printf("  %2d   %.6f   %9.6f     %.6f\n", k, lam[k - 1], c, lam[k] - lam[k - 1]);
            else
                printf("  %2d   %.6f   %9.6f\n", k, lam[k - 1], c);
        }
        printf("lambda_1/lambda_2 = %.6f   lambda_9/lambda_10 = %.6f\n",
               lam[0] / lam[1], lam[8] / lam[9]);
        CHECK_CLOSE(lam[0] / lam[1], 0.255168, 1e-6, "lambda1/lambda2");
        CHECK_CLOSE(lam[8] / lam[9], 0.939658, 1e-6, "lambda9/lambda10");
        CHECK_CLOSE(lam[0], 0.081014, 1e-6, "lambda_1");
        CHECK_CLOSE(lam[9], 3.918986, 1e-6, "lambda_10");
        CHECK_CLOSE(lam[0] + lam[9], 4.0, 1e-14, "spectrum symmetric about 2");
        CHECK(lam[5] - lam[4] > lam[9] - lam[8] && lam[5] - lam[4] > lam[1] - lam[0],
              "gaps largest mid-spectrum");
    }
}

static void sub3_power_inverse(void)
{
    double v[N], w[N], err[200], sinphi[200];
    double v10[N];
    for (int j = 1; j <= N; j++) v10[j - 1] = sin(j * N * M_PI / (N + 1));
    normalize(v10, N);

    g_rng = 7;
    for (int i = 0; i < N; i++) v[i] = rng_uniform() - 0.5;
    normalize(v, N);
    for (int it = 0; it < 200; it++) {
        matvec(TA, N, v, w);
        err[it] = fabs(dotn(v, w, N) - lam[N - 1]);
        double c = dotn(v, v10, N);
        sinphi[it] = sqrt(fmax(0.0, 1 - c * c));
        memcpy(v, w, sizeof v);
        normalize(v, N);
    }

    example("2.13", "power iteration on tridiag(-1, 2, -1), n = 10");
    {
        double pr_meas = err[61] / err[60], pr_theory = pow(lam[N - 2] / lam[N - 1], 2);
        printf("eigenvalue error at steps 0, 20, 40, 60: %.2e %.2e %.2e %.2e\n",
               err[0], err[20], err[40], err[60]);
        printf("power iteration: error ratio per step %.6f, theory (lam9/lam10)^2 = %.6f\n",
               pr_meas, pr_theory);
        CHECK_CLOSE(pr_meas, pr_theory, 1e-3, "rate = (lambda9/lambda10)^2");
        CHECK_CLOSE(pr_meas, 0.883304, 1e-6, "quoted measured rate");
        CHECK_CLOSE(pr_theory, 0.882957, 1e-6, "quoted theory rate");
    }

    example("2.14", "the eigenvalue error is the square of the vector error");
    {
        double vr = sinphi[61] / sinphi[60];
        double q = err[60] / (sinphi[60] * sinphi[60]);
        printf("step 60: sin(angle to v_10) = %.3e   eigenvalue error = %.3e\n",
               sinphi[60], err[60]);
        printf("vector error ratio per step %.6f, theory lam9/lam10 = %.6f\n",
               vr, lam[8] / lam[9]);
        printf("eigenvalue error / sin^2(angle) = %.5f, theory lam10 - lam9 = %.5f\n",
               q, lam[9] - lam[8]);
        CHECK_CLOSE(vr, lam[8] / lam[9], 1e-3, "vector rate = lambda9/lambda10");
        CHECK_CLOSE(q, lam[9] - lam[8], 2e-3, "error = (lam10 - lam9) sin^2");
    }

    example("2.15", "inverse iteration for the smallest eigenvalue");
    {
        double LU[N * N];
        int perm[N];
        memcpy(LU, TA, sizeof LU);
        lu_factor(LU, N, perm);
        for (int i = 0; i < N; i++) v[i] = rng_uniform() - 0.5;
        normalize(v, N);
        for (int it = 0; it < 12; it++) {
            matvec(TA, N, v, w);
            err[it] = fabs(dotn(v, w, N) - lam[0]);
            lu_solve(LU, N, perm, v, w);
            memcpy(v, w, sizeof v);
            normalize(v, N);
        }
        double ir_meas = err[9] / err[8], ir_theory = pow(lam[0] / lam[1], 2);
        printf("eigenvalue error at steps 0..4: %.1e %.1e %.1e %.1e %.1e\n",
               err[0], err[1], err[2], err[3], err[4]);
        printf("inverse iteration: error ratio per step %.5f, theory (lam1/lam2)^2 = %.5f\n",
               ir_meas, ir_theory);
        CHECK_CLOSE(ir_meas, ir_theory, 2e-3, "rate = (lambda1/lambda2)^2");
        CHECK_CLOSE(ir_meas, 0.06506, 1e-5, "quoted measured rate");
        CHECK_CLOSE(ir_theory, 0.06511, 1e-5, "quoted theory rate");
    }
}

static void sub3_rqi(void)
{
    double v[N], w[N], LU[N * N], res[10], sig[10];
    int perm[N], its = 0;
    for (int i = 0; i < N; i++) v[i] = 1.0 + 0.3 * sin(3.0 * i);
    normalize(v, N);
    double v0[N];
    memcpy(v0, v, sizeof v0);
    for (int it = 0; it < 8; it++) {
        matvec(TA, N, v, w);
        double sigma = dotn(v, w, N), r = 0;
        for (int i = 0; i < N; i++) r += (w[i] - sigma * v[i]) * (w[i] - sigma * v[i]);
        res[it] = sqrt(r);
        sig[it] = sigma;
        its = it + 1;
        if (res[it] <= 1e-14) break;
        memcpy(LU, TA, sizeof LU);
        for (int i = 0; i < N; i++) LU[i * N + i] -= sigma;
        lu_factor(LU, N, perm);
        lu_solve(LU, N, perm, v, w);
        memcpy(v, w, sizeof v);
        normalize(v, N);
    }

    example("2.16", "Rayleigh-quotient iteration");
    {
        printf("Rayleigh-quotient iteration residuals |Av - sigma v|:");
        for (int i = 0; i < its; i++) printf(" %.1e", res[i]);
        printf("\n");
        printf("shifts sigma_k:");
        for (int i = 0; i < its; i++) printf(" %.10f", sig[i]);
        printf("\n");
        int k = 0;
        for (int j = 1; j < N; j++) if (fabs(lam[j] - sig[its - 1]) < fabs(lam[k] - sig[its - 1])) k = j;
        printf("converged to lambda_%d = 4 sin^2(%d pi/22) = %.10f\n", k + 1, k + 1, lam[k]);
        CHECK(its == 5 && res[its - 1] <= 1e-14, "5 Rayleigh quotients, 4 solves");
        CHECK(k == 0, "converges to lambda_1");
        CHECK_CLOSE(sig[its - 1], lam[0], 1e-14, "final shift = lambda_1");
        CHECK_CLOSE(res[0], 0.82, 0.01, "r0"); CHECK_CLOSE(res[1], 0.19, 0.01, "r1");
        CHECK_CLOSE(res[2] / 1.6e-2, 1, 0.04, "r2"); CHECK_CLOSE(res[3] / 1.2e-5, 1, 0.05, "r3");
        double c1 = 0;
        for (int i = 0; i < N; i++) c1 += v0[i] * sin((i + 1) * M_PI / (N + 1));
        c1 /= sqrt((N + 1) / 2.0);
        printf("start vector: overlap with v_1 = %.4f\n", c1);
        CHECK(fabs(c1) > 0.7, "start vector mostly v_1");
    }

    example("2.17", "measuring the order of convergence");
    {
        printf("  k   r_k        r_{k+1}/r_k^3   log r_{k+1} / log r_k\n");
        for (int i = 0; i + 1 < its; i++) {
            double c = res[i + 1] / pow(res[i], 3);
            printf("  %d   %.2e   %8.3f        %6.3f\n", i, res[i], c, log(res[i + 1]) / log(res[i]));
            if (i >= 1 && i + 2 < its) CHECK(c > 0.5 && c < 5, "r_{k+1}/r_k^3 bounded (k=%d)", i);
        }
        CHECK_CLOSE(log(res[3]) / log(res[2]), 2.75, 0.1, "exponent ratio near 3 at k=2");
        CHECK(res[4] < 1e-14 && res[4] > 1e-16, "last step floored by roundoff");
    }
}

enum { M = 8 };
static double S0[M * M];

static void sub4_jacobi(void)
{
    g_rng = 11;
    for (int i = 0; i < M; i++)
        for (int j = 0; j <= i; j++) S0[i * M + j] = S0[j * M + i] = 2 * rng_uniform() - 1;

    example("2.18", "one Jacobi rotation");
    {
        double S[M * M];
        memcpy(S, S0, sizeof S);
        int p = 0, q = 1;
        for (int i = 0; i < M; i++)
            for (int j = i + 1; j < M; j++)
                if (fabs(S[i * M + j]) > fabs(S[p * M + q])) { p = i; q = j; }
        double apq = S[p * M + q], off0 = offnorm(S, M), fr0 = norm_frob(S, M);
        jacobi_rotate(S, M, p, q, NULL);
        double off1 = offnorm(S, M), fr1 = norm_frob(S, M);
        printf("largest off-diagonal entry a_%d%d = %.6f\n", p + 1, q + 1, apq);
        printf("off(A)^2 before %.6f, after %.6f, drop %.6f = 2 a_pq^2 = %.6f\n",
               off0 * off0, off1 * off1, off0 * off0 - off1 * off1, 2 * apq * apq);
        printf("Frobenius norm before %.15f, after %.15f\n", fr0, fr1);
        printf("new a_pq = %.1e\n", S[p * M + q]);
        CHECK_CLOSE(off0 * off0 - off1 * off1, 2 * apq * apq, 1e-14, "drop = 2 a_pq^2");
        CHECK_CLOSE(fr1, fr0, 1e-14, "Frobenius norm invariant");
        CHECK(fabs(S[p * M + q]) < 1e-15, "a_pq zeroed");
    }

    example("2.19", "cyclic Jacobi converges quadratically");
    {
        double S[M * M], eig[M], hist[20];
        memcpy(S, S0, sizeof S);
        g_rotations = 0;
        int sweeps = jacobi_eig(S, M, eig, NULL, hist, 20);
        printf("Jacobi on a random 8x8 symmetric matrix, off(A) per sweep:\n ");
        for (int s = 0; s <= sweeps && s < 20; s++) printf(" %.1e", hist[s]);
        printf("\n");
        printf("sweeps %d, rotations %ld (= sweeps x n(n-1)/2 = %d)\n",
               sweeps, g_rotations, sweeps * M * (M - 1) / 2);
        printf("ratios off_{k+1}/off_k^2:");
        for (int s = 2; s < sweeps && hist[s] > 1e-8; s++) printf(" %.2f", hist[s + 1] / (hist[s] * hist[s]));
        printf("\n");
        CHECK(sweeps == 6, "six sweeps");
        CHECK(g_rotations == sweeps * M * (M - 1) / 2, "every pair rotated each sweep");
        for (int s = 2; s < sweeps; s++)
            if (hist[s] > 1e-8) CHECK(hist[s + 1] <= 5 * hist[s] * hist[s], "quadratic at sweep %d", s);
        CHECK_CLOSE(hist[0], 4.7, 0.05, "initial off");
        CHECK(hist[sweeps] < 1e-15 * 8, "converged to roundoff");
    }

    example("2.20", "eigenvectors and invariants");
    {
        double S[M * M], V[M * M], eig[M];
        memcpy(S, S0, sizeof S);
        jacobi_eig(S, M, eig, V, NULL, 0);
        double orth = 0, resid = 0, tr = 0, fr2 = 0, se = 0, se2 = 0;
        for (int i = 0; i < M; i++)
            for (int j = 0; j < M; j++) {
                double s = 0, av = 0;
                for (int k = 0; k < M; k++) {
                    s += V[k * M + i] * V[k * M + j];
                    av += S0[i * M + k] * V[k * M + j];
                }
                orth = fmax(orth, fabs(s - (i == j)));
                resid = fmax(resid, fabs(av - eig[j] * V[i * M + j]));
                fr2 += S0[i * M + j] * S0[i * M + j];
            }
        for (int i = 0; i < M; i++) { tr += S0[i * M + i]; se += eig[i]; se2 += eig[i] * eig[i]; }
        printf("eigenvalues:");
        for (int i = 0; i < M; i++) printf(" %.4f", eig[i]);
        printf("\n");
        printf("max |V^T V - I| = %.1e   max |A V - V Lambda| = %.1e\n", orth, resid);
        printf("trace %.12f   sum of eigenvalues %.12f\n", tr, se);
        printf("|A|_F^2 %.12f   sum of squares %.12f\n", fr2, se2);
        CHECK(orth < 1e-14, "V orthogonal");
        CHECK(resid < 1e-14, "A V = V Lambda");
        CHECK_CLOSE(se, tr, 1e-13, "trace invariant");
        CHECK_CLOSE(se2, fr2, 1e-13, "Frobenius invariant");
    }
}

static void sub4_sturm(void)
{
    example("2.21", "a Sturm count by hand, n = 3");
    {
        double d[3] = { 2, 2, 2 }, e[2] = { -1, -1 };
        double xs[2] = { 1.5, 2.5 };
        int want[2] = { 1, 2 };
        for (int t = 0; t < 2; t++) {
            double x = xs[t], q1 = 2 - x, q2 = 2 - x - 1 / q1, q3 = 2 - x - 1 / q2;
            int c = sturm_count(d, e, 3, x);
            printf("x = %.1f: pivots %.4f %.4f %.4f  -> %d negative\n", x, q1, q2, q3, c);
            CHECK(c == want[t], "count at %.1f", x);
            CHECK(c == (q1 < 0) + (q2 < 0) + (q3 < 0), "count = negative pivots");
        }
    }

    example("2.22", "bisection for all ten eigenvalues");
    {
        double d[N], e[N - 1];
        for (int i = 0; i < N; i++) d[i] = 2;
        for (int i = 0; i < N - 1; i++) e[i] = -1;
        double maxd = 0;
        int steps = 0;
        for (int k = 0; k < N; k++) {
            maxd = fmax(maxd, fabs(sturm_eig(d, e, N, k, 0, 4) - lam[k]));
            steps = g_bisect_steps > steps ? g_bisect_steps : steps;
        }
        printf("Sturm bisection, all 10 eigenvalues: max error %.1e\n", maxd);
        printf("bisection steps per eigenvalue: %d   log2(4/1e-15) = %.1f\n",
               steps, log2(4.0 / 1e-15));
        CHECK(maxd < 1e-14, "spectrum to 1e-14");
        CHECK(steps == 52, "52 halvings");
    }

    example("2.23", "Sturm count = number of nodes");
    {
        int n = 100;
        double h = 1.0 / (n + 1);
        double *d = xcalloc((size_t)n, sizeof *d), *e = xcalloc((size_t)n, sizeof *e);
        for (int i = 0; i < n; i++) { d[i] = 1 / (h * h); e[i] = -0.5 / (h * h); }
        printf("particle in a box, n = 100 grid points:\n");
        printf("     E    negative pivots   nodes of psi_E   levels n^2 pi^2/2 below E\n");
        double Es[4] = { 3, 30, 60, 150 };
        for (int t = 0; t < 4; t++) {
            int c = sturm_count(d, e, n, Es[t]), nodes = recurrence_nodes(d, e, n, Es[t]);
            int cont = 0;
            while ((cont + 1) * (cont + 1) * M_PI * M_PI / 2 < Es[t]) cont++;
            printf("  %5.0f        %2d                %2d                %2d\n", Es[t], c, nodes, cont);
            CHECK(c == nodes, "count = nodes at E = %g", Es[t]);
            CHECK(c == cont, "count = continuum levels at E = %g", Es[t]);
        }
        free(d); free(e);
    }
}

/* ---------------------------------------------------------------------------
 * Numbers stated in exercise answers.
 * ------------------------------------------------------------------------- */
static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 2.2: determinant of A4 as product of pivots */
    {
        double LU[16];
        int perm[4];
        memcpy(LU, A4, sizeof LU);
        lu_factor(LU, 4, perm);
        double det = 1;
        for (int i = 0; i < 4; i++) det *= LU[i * 4 + i];
        int sw = 0;   /* parity of the permutation */
        int p[4];
        memcpy(p, perm, sizeof p);
        for (int i = 0; i < 4; i++)
            while (p[i] != i) { int t = p[p[i]]; p[p[i]] = p[i]; p[i] = t; sw++; }
        if (sw % 2) det = -det;
        printf("Ex 2.2: det A = %.12f\n", det);
        double ev[4], Ac[16];
        memcpy(Ac, A4, sizeof Ac);
        jacobi_eigenvalues(Ac, 4, ev);
        CHECK_CLOSE(det, ev[0] * ev[1] * ev[2] * ev[3], 1e-12, "det = product of eigenvalues");
        CHECK_CLOSE(det, 245.0, 1e-12, "det = 245");
    }

    /* 2.5: Wilkinson n = 60 solve */
    {
        int n = 60;
        double *W = xcalloc((size_t)n * n, sizeof *W), *LU = xcalloc((size_t)n * n, sizeof *LU);
        double *xt = xcalloc((size_t)n, sizeof *xt), *b = xcalloc((size_t)n, sizeof *b);
        double *x = xcalloc((size_t)n, sizeof *x);
        int *perm = xcalloc((size_t)n, sizeof *perm);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < i; j++) W[i * n + j] = -1;
            W[i * n + i] = 1;
            W[i * n + n - 1] = 1;
        }
        g_rng = 9;
        for (int i = 0; i < n; i++) xt[i] = 2 * rng_uniform() - 1;
        matvec(W, n, xt, b);
        memcpy(LU, W, (size_t)n * n * sizeof *LU);
        lu_factor(LU, n, perm);
        lu_solve(LU, n, perm, b, x);
        double fe = 0;
        for (int i = 0; i < n; i++) fe = fmax(fe, fabs(x[i] - xt[i]));
        double kap = cond1(W, n);
        printf("Ex 2.5: Wilkinson n=60: kappa_1 = %.1f, forward error = %.2f\n", kap, fe);
        CHECK(kap < 100, "Wilkinson kappa modest");
        CHECK(fe > 0.1, "but GEPP solution is garbage");
        free(W); free(LU); free(xt); free(b); free(x); free(perm);
    }

    /* 2.8: kappa_2 of tridiag for n = 100 */
    {
        double ct = 1.0 / tan(M_PI / 202.0);
        printf("Ex 2.8: kappa_2(n=100) = %.1f\n", ct * ct);
        CHECK_CLOSE(ct * ct, 4133.6, 0.05 / 4133.6, "cot^2(pi/202)");
    }

    /* 2.10: Hilbert H_4 */
    {
        double H[16], Hi[16];
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) H[i * 4 + j] = 1.0 / (i + j + 1);
        hilbert_inverse_exact(4, Hi);
        double prod = 0;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                double s = 0;
                for (int k = 0; k < 4; k++) s += H[i * 4 + k] * Hi[k * 4 + j];
                prod = fmax(prod, fabs(s - (i == j)));
            }
        printf("Ex 2.10: |H4|_1 = %.6f, |H4^-1|_1 = %.0f, kappa_1 = %.0f, max|H H^-1 - I| = %.1e\n",
               norm1(H, 4), norm1(Hi, 4), norm1(H, 4) * norm1(Hi, 4), prod);
        CHECK_CLOSE(norm1(H, 4), 25.0 / 12.0, 1e-15, "25/12");
        CHECK(norm1(Hi, 4) == 13620, "13620");
        CHECK_CLOSE(norm1(H, 4) * norm1(Hi, 4), 28375, 1e-14, "28375");
        CHECK(prod < 1e-12, "exact inverse");
        CHECK(Hi[0] == 16 && Hi[3] == -140 && Hi[15] == 2800, "entries 16, -140, 2800");
    }

    /* 2.11: kappa_1(H_11) vs 1/eps */
    {
        int n = 11;
        double *H = xcalloc((size_t)n * n, sizeof *H), *Hi = xcalloc((size_t)n * n, sizeof *Hi);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) H[i * n + j] = 1.0 / (i + j + 1);
        hilbert_inverse_exact(n, Hi);
        double k11 = norm1(H, n) * norm1(Hi, n);
        printf("Ex 2.11: kappa_1(H_11) = %.2e, kappa_1(H_12) = %.2e, 1/eps = %.2e\n",
               k11, g_hilbert_kappa[12], 1 / EPS);
        CHECK(k11 < 1 / EPS && g_hilbert_kappa[12] > 1 / EPS, "1/eps crossed between 11 and 12");
        free(H); free(Hi);
    }

    /* 2.12: periodic chain eigenvalues */
    {
        int n = 6;
        double *C = xcalloc((size_t)n * n, sizeof *C), eig[6];
        for (int i = 0; i < n; i++) {
            C[i * n + i] = 2;
            C[i * n + (i + 1) % n] = C[i * n + (i + n - 1) % n] = -1;
        }
        jacobi_eigenvalues(C, n, eig);
        printf("Ex 2.12: periodic n=6:");
        for (int i = 0; i < n; i++) printf(" %.6f", fabs(eig[i]) < 1e-12 ? 0.0 : eig[i]);
        printf("\n");
        double want[6] = { 0, 1, 1, 3, 3, 4 };
        for (int i = 0; i < n; i++) CHECK_CLOSE(eig[i], want[i], 1e-12, "4 sin^2(pi k/6)");
        free(C);
    }

    /* 2.14: power iteration for n = 100 */
    {
        double r = pow(laplacian_eig(99, 100) / laplacian_eig(100, 100), 2);
        double steps = log(1e-10) / log(r);
        printf("Ex 2.14: n=100 rate (lam99/lam100)^2 = %.6f, steps for 1e-10: %.0f\n", r, steps);
        CHECK_CLOSE(r, 0.998549, 1e-6, "rate n=100");
        CHECK_CLOSE(steps, 15863, 1e-4, "about 16,000 steps");
        CHECK_CLOSE(r, 1 - 3 * M_PI * M_PI / (2.0 * 101 * 101), 1e-6, "leading-order rate");
    }

    /* 2.15: shifted inverse iteration, sigma = 1.8 */
    {
        double r = fabs(lam[4] - 1.8) / fabs(lam[5] - 1.8);
        printf("Ex 2.15: lambda_5 = %.4f, lambda_6 = %.4f, eigenvalue rate (%.4f)^2 = %.4f\n",
               lam[4], lam[5], r, r * r);
        CHECK_CLOSE(lam[4], 1.7154, 1e-4, "lambda_5");
        CHECK_CLOSE(lam[5], 2.2846, 1e-4, "lambda_6");
        CHECK_CLOSE(r * r, 0.0305, 1e-4, "rate");
        CHECK_CLOSE(fabs(lam[4] - 1.8) / fabs(lam[3] - 1.8), 0.134, 1e-3, "v4 factor");
        CHECK_CLOSE(fabs(lam[4] - 1.8), 0.0846, 1e-4, "distance 5");
        CHECK_CLOSE(fabs(lam[5] - 1.8), 0.4846, 1e-4, "distance 6");
    }

    /* 2.18: cubic with C = 1 from 0.1 */
    {
        double e = 0.1;
        int k = 0;
        while (e > 1e-15) { e = e * e * e; k++; }
        double q = 0.1;
        int kq = 0;
        while (q > 1e-15) { q = q * q; kq++; }
        printf("Ex 2.18: cubic from 0.1 reaches 1e-15 in %d steps (quadratic: %d)\n", k, kq);
        CHECK(k == 3, "three cubic steps");
        CHECK(kq == 4, "four quadratic steps");
    }

    /* 2.19: classical Jacobi rate for n = 8 */
    {
        double r = sqrt(1 - 2.0 / (M * (M - 1)));
        printf("Ex 2.19: n=8 bound per rotation %.5f, per n(n-1)/2 rotations %.4f\n",
               r, pow(r, M * (M - 1) / 2));
        CHECK_CLOSE(r, sqrt(27.0 / 28.0), 1e-15, "sqrt(27/28)");
        CHECK_CLOSE(pow(r, M * (M - 1) / 2), 0.6010, 1e-4, "per sweep-equivalent");
    }

    /* 2.22: box Hamiltonian count below E = 100 */
    {
        int n = 100;
        double h = 1.0 / (n + 1);
        double d[100], e[100];
        for (int i = 0; i < n; i++) { d[i] = 1 / (h * h); e[i] = -0.5 / (h * h); }
        int c = sturm_count(d, e, n, 100.0);
        double E4 = 2 / (h * h) * pow(sin(4 * M_PI * h / 2), 2);
        double E5 = 2 / (h * h) * pow(sin(5 * M_PI * h / 2), 2);
        printf("Ex 2.22: count below 100 = %d; lattice E_4 = %.3f, E_5 = %.3f\n", c, E4, E5);
        CHECK(c == 4, "four levels below 100");
        CHECK(E4 < 100 && E5 > 100, "E4 < 100 < E5");
        CHECK_CLOSE(E5, 123.12, 0.005 / 123.12, "E5 about 123.12");
        CHECK_CLOSE(E4, 78.855, 0.0005 / 78.855, "E4");
        CHECK_CLOSE(8 * M_PI * M_PI, 78.96, 0.005 / 78.96, "continuum E4");
        CHECK_CLOSE(12.5 * M_PI * M_PI, 123.37, 0.005 / 123.37, "continuum E5");
    }

    /* 2.23: bisection steps from [0, 4] to 1e-15 */
    {
        int k = (int)ceil(log2(4.0 / 1e-15));
        printf("Ex 2.23: halvings of [0,4] to width 1e-15: %d\n", k);
        CHECK(k == 52, "52 halvings");
        CHECK_CLOSE(nextafter(2.0, 4.0) - 2.0, 4.4e-16, 0.05e-16, "spacing of doubles near 2");
    }

    printf("\n--- Numbers quoted in the discussion\n");

    /* Example 2.1 discussion: x3 = 0.5 - 2^-53 is one ulp of 0.5's binade
     * below 0.5, i.e. two of the finer ticks of [1/4, 1/2). */
    {
        double A[16], b[4], x[4];
        const double x_true[4] = { 1.0, -2.0, 0.5, 3.0 };
        matvec(A4, 4, x_true, b);
        memcpy(A, A4, sizeof A);
        gauss_solve(A, b, x, 4);
        double up = nextafter(0.5, 1.0) - 0.5, down = 0.5 - nextafter(0.5, 0.0);
        printf("Ex 2.1: 0.5 - x3 = %.3e; spacing above 0.5 %.3e, below %.3e\n",
               0.5 - x[2], up, down);
        CHECK(up == ldexp(1.0, -53) && down == ldexp(1.0, -54), "spacings 2^-53 above, 2^-54 below 0.5");
        CHECK(0.5 - x[2] == up && 0.5 - x[2] == 2 * down, "x3 is one coarse tick, two fine ticks below 0.5");
    }

    /* Example 2.7 discussion: the perturbation changes b2 - b1 by 2e-8,
     * relatively 2e-4, the same relative change as in x. */
    {
        double d = 1e-4, pert = 1e-8;
        double diff0 = (2 + d) - 2, diff1 = (2 + d - pert) - (2 + pert);
        double chg = fabs(diff1 - diff0);
        printf("Ex 2.7: b2 - b1 changes by %.3e, relatively %.3e\n", chg, chg / diff0);
        CHECK_CLOSE(chg, 2e-8, 1e-6, "b2 - b1 changes by 2e-8");
        CHECK_CLOSE(chg / diff0, 2e-4, 1e-6, "relative change 2e-4");
    }

    /* Example 2.12 discussion: lambda_2 is roughly four times lambda_1. */
    {
        double r = laplacian_eig(2, 10) / laplacian_eig(1, 10);
        printf("Ex 2.12: lambda_2/lambda_1 = %.4f\n", r);
        CHECK(r > 3.8 && r < 4.0, "lambda_2 roughly 4 lambda_1");
    }

    /* Section 2.2.2 discussion: the Hilbert solve's growth factor is of order 1. */
    {
        int n = 12;
        double *LU = xcalloc((size_t)n * n, sizeof *LU);
        int perm[12];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) LU[i * n + j] = 1.0 / (i + j + 1);
        lu_factor(LU, n, perm);
        printf("Hilbert n = 12: growth factor rho = %.4f\n", g_growth);
        CHECK(g_growth <= 2.0, "Hilbert growth factor of order 1");
        free(LU);
    }
}

int main(void)
{
    sub1_elimination();
    sub1_stability();
    sub2_norms();
    sub2_hilbert();
    sub3_model();
    sub3_power_inverse();
    sub3_rqi();
    sub4_jacobi();
    sub4_sturm();
    exercise_answers();
    return book_finish(2);
}
