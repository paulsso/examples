/*
 * ============================================================================
 *  theory_examples.c — the worked examples of THEORY.md, self-checking
 * ============================================================================
 *
 *  Every number quoted in THEORY.md is printed by this program, and every
 *  example asserts its own result. Same harness as main.c: PASS/FAIL lines,
 *  a scorecard, and a nonzero exit status on any failure.
 *
 *  Three small interfaces carry most of the code, each a struct of function
 *  pointers (a C "vtable") with several implementations behind it:
 *
 *    Integrator  — one step of y' = f(y):        Euler, symplectic Euler,
 *                  velocity Verlet, RK4, Yoshida-4
 *    System      — what an integrator advances:  oscillator, pendulum,
 *                  Kepler, Lotka-Volterra (canonical), Van der Pol, Lorenz,
 *                  Lorenz + tangent space
 *    Sampler     — one Monte Carlo sweep:        Metropolis, Wolff cluster
 *    Propagator  — one step of i psi_t = H psi:  Crank-Nicolson, split-operator
 *
 *  Build & run:  make theory      (C11 + libm only, seeded RNG, ~2 s)
 * ============================================================================
 */

#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------------------------------------------------------------------
 * Harness
 * ------------------------------------------------------------------------- */
static int g_pass = 0, g_total = 0;

static void check(const char *label, int ok)
{
    g_total++;
    if (ok) g_pass++;
    printf("  [%s] %s\n", ok ? "PASS" : "FAIL", label);
}

static void check_close(const char *label, double got, double want, double tol)
{
    char buf[200];
    snprintf(buf, sizeof buf, "%s: got %.8g, expected %.8g (tol %.2g)",
             label, got, want, tol);
    check(buf, fabs(got - want) <= tol);
}

static void section(const char *title)
{
    printf("\n=============================================\n"
           " %s\n"
           "=============================================\n", title);
}

static uint64_t g_rng = 42;
static void rng_seed(uint64_t s) { g_rng = s ? s : 1; }
static uint64_t rng_u64(void)
{
    g_rng ^= g_rng >> 12;
    g_rng ^= g_rng << 25;
    g_rng ^= g_rng >> 27;
    return g_rng * 2685821657736338717ULL;
}
static double rng_uniform(void) { return (double)(rng_u64() >> 11) / 9007199254740992.0; }

static void *xcalloc(size_t n, size_t size)
{
    void *p = calloc(n, size);
    if (!p) { perror("calloc"); exit(2); }
    return p;
}

/* ===========================================================================
 * §1  FLOATING POINT: the optimal finite-difference step
 * ===========================================================================
 */
typedef double (*real_fn)(double);
typedef double (*diff_rule)(real_fn, double, double);

static double d_forward(real_fn f, double x, double h) { return (f(x + h) - f(x)) / h; }
static double d_central(real_fn f, double x, double h) { return (f(x + h) - f(x - h)) / (2 * h); }
static double d_richardson(real_fn f, double x, double h)
{
    return (4.0 * d_central(f, x, h / 2) - d_central(f, x, h)) / 3.0;
}

/* Mean |error| over 64 points x in [0.5, 1.5) for each h: averaging over x
 * smooths the rounding noise, so the measured curve can be compared with the
 * deterministic model (which uses the same averages of |f| and |f^(n)|). */
static void scan_h(diff_rule rule, double *h_best, double *e_best)
{
    *e_best = INFINITY;
    *h_best = 0;
    for (int j = 8; j <= 120; j++) {             /* h = 10^(-j/8): 8 per decade */
        double h = pow(10.0, -j / 8.0), e = 0;
        for (int i = 0; i < 64; i++) {
            double x = 0.5 + i / 64.0;
            e += fabs(rule(sin, x, h) - cos(x));
        }
        e /= 64;
        if (e < *e_best) { *e_best = e; *h_best = h; }
    }
}

static void ex1_floating_point(void)
{
    const double eps = DBL_EPSILON;
    /* averages over x in [0.5, 1.5) of |f| = |f''| = sin x and |f'''| = cos x */
    const double f = cos(0.5) - cos(1.5), f2 = f, f3 = sin(1.5) - sin(0.5);

    printf("error of d/dx sin at x=1 vs step h:\n");
    printf("     h        forward     central     Richardson\n");
    for (int e = 1; e <= 13; e += 2) {
        double h = pow(10.0, -e);
        printf("  1e-%02d   %.3e   %.3e   %.3e\n", e,
               fabs(d_forward(sin, 1.0, h) - cos(1.0)),
               fabs(d_central(sin, 1.0, h) - cos(1.0)),
               fabs(d_richardson(sin, 1.0, h) - cos(1.0)));
    }

    /* Error model E(h) = truncation + rounding:
     *   forward: h|f''|/2   + 2 eps|f|/h  -> h* = 2 sqrt(eps|f|/|f''|)
     *   central: h^2|f'''|/6 + eps|f|/h   -> h* = (3 eps|f|/|f'''|)^(1/3) */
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
    check("forward: optimal h within 10x of 2 sqrt(eps)",
          hf > hf_pred / 10 && hf < hf_pred * 10);
    check("forward: minimum error within 10x of the model (~eps^(1/2))",
          ef > ef_pred / 10 && ef < ef_pred * 10);
    check("central: optimal h within 10x of (3 eps |f/f'''|)^(1/3)",
          hc > hc_pred / 10 && hc < hc_pred * 10);
    check("central: minimum error within 10x of the model (~eps^(2/3))",
          ec > ec_pred / 10 && ec < ec_pred * 10);
    check("Richardson (O(h^4)) beats central by > 100x at its optimum", er < ec / 100);

    /* Summation: naive error ~ n eps, Kahan compensated ~ eps. */
    const long n = 10000000;
    double s = 0.0, k = 0.0, c = 0.0;
    for (long i = 0; i < n; i++) s += 0.1;
    for (long i = 0; i < n; i++) {
        double yk = 0.1 - c;
        double t = k + yk;
        c = (t - k) - yk;
        k = t;
    }
    printf("sum of 1e7 x 0.1: naive = %.10f (err %.2e), Kahan = %.10f (err %.2e)\n",
           s, fabs(s - 1e6), k, fabs(k - 1e6));
    check("naive summation error is > 1e-5 absolute", fabs(s - 1e6) > 1e-5);
    check("Kahan summation is exact to the last ulp of 1e6", fabs(k - 1e6) <= 1.2e-10);

    /* Variance: textbook <x^2>-<x>^2 vs Welford's update on shifted data. */
    const double data[4] = { 4, 7, 13, 16 };
    const double shift = 1e9;
    double sx = 0, sxx = 0, mean = 0, m2 = 0;
    for (int i = 0; i < 4; i++) {
        double x = shift + data[i];
        sx += x; sxx += x * x;
        double d = x - mean;
        mean += d / (i + 1);
        m2 += d * (x - mean);
    }
    double var_naive = sxx / 4 - (sx / 4) * (sx / 4);
    double var_welford = m2 / 4;
    printf("variance of 1e9 + {4,7,13,16} (exact 22.5): naive %.3f, Welford %.6f\n",
           var_naive, var_welford);
    check("naive one-pass variance is badly wrong", fabs(var_naive - 22.5) > 1.0);
    check_close("Welford variance exact", var_welford, 22.5, 1e-6);
}

/* ===========================================================================
 * §2  LINEAR ALGEBRA: LU, condition number, power/inverse/RQI, Jacobi, Sturm
 * ===========================================================================
 */
static int lu_factor(double *A, int n, int *perm)
{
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
            for (int c = k + 1; c < n; c++) A[r * n + c] -= l * A[k * n + c];
        }
    }
    return 1;
}

static void lu_solve(const double *LU, int n, const int *perm, const double *b, double *x)
{
    for (int i = 0; i < n; i++) {
        double s = b[perm[i]];
        for (int j = 0; j < i; j++) s -= LU[i * n + j] * x[j];
        x[i] = s;
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = x[i];
        for (int j = i + 1; j < n; j++) s -= LU[i * n + j] * x[j];
        x[i] = s / LU[i * n + i];
    }
}

static double norm1(const double *A, int n)
{
    double m = 0;
    for (int c = 0; c < n; c++) {
        double s = 0;
        for (int r = 0; r < n; r++) s += fabs(A[r * n + c]);
        if (s > m) m = s;
    }
    return m;
}

static double cond1(const double *A, int n)
{
    double *LU = xcalloc((size_t)n * n, sizeof *LU), *Ai = xcalloc((size_t)n * n, sizeof *Ai);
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
    double k = norm1(A, n) * norm1(Ai, n);
    free(LU); free(Ai); free(e); free(col); free(perm);
    return k;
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

/* Cyclic Jacobi with optional eigenvectors (V, columns) and an optional
 * history of off(A) = sqrt(sum_{i!=j} a_ij^2) after each sweep. Returns the
 * number of sweeps. Eigenpairs are sorted ascending. */
static double offnorm(const double *A, int n)
{
    double off = 0;
    for (int p = 0; p < n; p++)
        for (int q = 0; q < n; q++)
            if (p != q) off += A[p * n + q] * A[p * n + q];
    return sqrt(off);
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
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = A[p * n + q];
                if (fabs(apq) < 1e-300) continue;
                double theta = (A[q * n + q] - A[p * n + p]) / (2 * apq);
                double t = (theta >= 0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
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
    /* selection sort, permuting eigenvector columns alongside */
    for (int i = 0; i < n; i++) {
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

/* Sturm-sequence count: number of eigenvalues < x of the symmetric
 * tridiagonal matrix (diag d, off-diag e). O(n), no matrix storage. */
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

/* k-th smallest eigenvalue (k = 0, 1, ...) by bisection on the Sturm count. */
static double sturm_eig(const double *d, const double *e, int n, int k, double lo, double hi)
{
    for (int it = 0; it < 200 && hi - lo > 1e-15 * fmax(1.0, fabs(hi)); it++) {
        double mid = 0.5 * (lo + hi);
        if (sturm_count(d, e, n, mid) > k) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

static void ex2_linear_algebra(void)
{
    /* --- conditioning: Hilbert matrices --- */
    printf("Hilbert systems H x = H*1 solved by LU with partial pivoting:\n");
    printf("   n    kappa_1(H)   forward err   err/(kappa*eps)   backward err\n");
    int ok_bound = 1, ok_backward = 1;
    double err12 = 0;
    for (int n = 4; n <= 12; n += 2) {
        double *H = xcalloc((size_t)n * n, sizeof *H), *LU = xcalloc((size_t)n * n, sizeof *LU);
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
            double rs = 0;
            for (int j = 0; j < n; j++) rs += fabs(H[i * n + j]);
            hm = fmax(hm, rs);
        }
        double kap = cond1(H, n), be = rm / (hm * xm);
        printf("  %2d   %.3e    %.3e      %.3e         %.2e\n",
               n, kap, fe, fe / (kap * DBL_EPSILON), be);
        if (fe > kap * DBL_EPSILON * n) ok_bound = 0;
        if (be > 10 * DBL_EPSILON) ok_backward = 0;
        if (n == 12) err12 = fe;
        free(H); free(LU);
    }
    check("forward error <= n * kappa * eps for every n", ok_bound);
    check("backward error (residual) < 10 eps even when kappa ~ 1e16", ok_backward);
    check("n = 12: forward error > 1e-4 — conditioning, not the algorithm", err12 > 1e-4);

    /* --- power, inverse and Rayleigh-quotient iteration on tridiag(-1,2,-1) --- */
    enum { N = 10 };
    double A[N * N] = { 0 };
    for (int i = 0; i < N; i++) {
        A[i * N + i] = 2;
        if (i) A[i * N + i - 1] = A[(i - 1) * N + i] = -1;
    }
    double lam[N];
    for (int k = 1; k <= N; k++) lam[k - 1] = 4 * pow(sin(k * M_PI / (2.0 * (N + 1))), 2);

    rng_seed(7);
    double v[N], w[N], err[200];
    for (int i = 0; i < N; i++) v[i] = rng_uniform() - 0.5;
    normalize(v, N);
    for (int it = 0; it < 200; it++) {
        matvec(A, N, v, w);
        err[it] = fabs(dotn(v, w, N) - lam[N - 1]);
        memcpy(v, w, sizeof v);
        normalize(v, N);
    }
    double pr_meas = err[61] / err[60], pr_theory = pow(lam[N - 2] / lam[N - 1], 2);
    printf("power iteration: error ratio per step %.6f, theory (lam9/lam10)^2 = %.6f\n",
           pr_meas, pr_theory);
    check_close("power-iteration rate = (lambda_2/lambda_1)^2", pr_meas, pr_theory, 1e-3);

    double LU[N * N];
    int perm[N];
    memcpy(LU, A, sizeof LU);
    lu_factor(LU, N, perm);
    for (int i = 0; i < N; i++) v[i] = rng_uniform() - 0.5;
    normalize(v, N);
    for (int it = 0; it < 12; it++) {
        matvec(A, N, v, w);
        err[it] = fabs(dotn(v, w, N) - lam[0]);
        lu_solve(LU, N, perm, v, w);
        memcpy(v, w, sizeof v);
        normalize(v, N);
    }
    double ir_meas = err[9] / err[8], ir_theory = pow(lam[0] / lam[1], 2);
    printf("inverse iteration: error ratio per step %.5f, theory (lam1/lam2)^2 = %.5f\n",
           ir_meas, ir_theory);
    check_close("inverse-iteration rate = (lambda_1/lambda_2)^2", ir_meas, ir_theory, 2e-3);

    /* Rayleigh-quotient iteration: cubic convergence of the residual. */
    for (int i = 0; i < N; i++) v[i] = 1.0 + 0.3 * sin(3.0 * i);
    normalize(v, N);
    printf("Rayleigh-quotient iteration residuals |Av - sigma v|:");
    int rqi_its = 0;
    double res = 1;
    for (int it = 0; it < 8 && res > 1e-14; it++) {
        matvec(A, N, v, w);
        double sigma = dotn(v, w, N);
        res = 0;
        for (int i = 0; i < N; i++) res += (w[i] - sigma * v[i]) * (w[i] - sigma * v[i]);
        res = sqrt(res);
        printf(" %.1e", res);
        if (res <= 1e-14) break;
        memcpy(LU, A, sizeof LU);
        for (int i = 0; i < N; i++) LU[i * N + i] -= sigma;
        lu_factor(LU, N, perm);
        lu_solve(LU, N, perm, v, w);
        memcpy(v, w, sizeof v);
        normalize(v, N);
        rqi_its++;
    }
    printf("\n");
    check("RQI converges to residual < 1e-14 within 5 solves", res <= 1e-14 && rqi_its <= 5);

    /* --- Jacobi: quadratic convergence of off(A) per sweep --- */
    enum { M = 8 };
    double S[M * M], eig[M], hist[20];
    rng_seed(11);
    for (int i = 0; i < M; i++)
        for (int j = 0; j <= i; j++) S[i * M + j] = S[j * M + i] = 2 * rng_uniform() - 1;
    int sweeps = jacobi_eig(S, M, eig, NULL, hist, 20);
    printf("Jacobi on a random 8x8 symmetric matrix, off(A) per sweep:\n ");
    for (int s = 0; s <= sweeps && s < 20; s++) printf(" %.1e", hist[s]);
    printf("\n");
    int quad = 1;
    for (int s = 2; s < sweeps; s++)
        if (hist[s] > 1e-8 && hist[s + 1] > 5.0 * hist[s] * hist[s]) quad = 0;
    check("Jacobi converges in <= 8 sweeps", sweeps <= 8);
    check("asymptotically off_{k+1} <= 5 off_k^2 (quadratic)", quad);

    /* --- Sturm bisection on the same tridiagonal matrix --- */
    double d[N], e[N - 1];
    for (int i = 0; i < N; i++) d[i] = 2;
    for (int i = 0; i < N - 1; i++) e[i] = -1;
    double maxd = 0;
    for (int k = 0; k < N; k++) maxd = fmax(maxd, fabs(sturm_eig(d, e, N, k, 0, 4) - lam[k]));
    printf("Sturm bisection, all 10 eigenvalues: max error %.1e\n", maxd);
    check("Sturm-count bisection recovers the spectrum to 1e-14", maxd < 1e-14);
}

/* ===========================================================================
 * §3  INTEGRATORS behind one interface; order, symplecticity, shadow energy
 * ===========================================================================
 */
#define MAXDIM 16

typedef struct System System;
struct System {
    const char *name;
    int dim;                                     /* separable: y = (q, p), dim/2 each */
    void (*rhs)(const System *, const double *y, double *dy);
    void (*dTdp)(const System *, const double *p, double *out);   /* NULL if not separable */
    void (*dUdq)(const System *, const double *q, double *out);
    double (*energy)(const System *, const double *y);           /* NULL if none */
    double par[4];
};

typedef struct Integrator Integrator;
struct Integrator {
    const char *name;
    int order;
    int symplectic;
    int needs_separable;
    void (*step)(const Integrator *, const System *, double *y, double h);
};

/* Generic Hamiltonian vector field for separable H = T(p) + U(q). */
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

static void kick(const System *s, double *y, double h)    /* p -= h dU/dq */
{
    int n = s->dim / 2;
    double f[MAXDIM];
    s->dUdq(s, y, f);
    for (int i = 0; i < n; i++) y[n + i] -= h * f[i];
}

static void drift(const System *s, double *y, double h)   /* q += h dT/dp */
{
    int n = s->dim / 2;
    double v[MAXDIM];
    s->dTdp(s, y + n, v);
    for (int i = 0; i < n; i++) y[i] += h * v[i];
}

static void sympeuler_step(const Integrator *self, const System *s, double *y, double h)
{
    (void)self;
    kick(s, y, h);
    drift(s, y, h);
}

static void verlet_step(const Integrator *self, const System *s, double *y, double h)
{
    (void)self;
    kick(s, y, h / 2);
    drift(s, y, h);
    kick(s, y, h / 2);
}

static void yoshida4_step(const Integrator *self, const System *s, double *y, double h)
{
    const double c = cbrt(2.0), w1 = 1.0 / (2.0 - c), w0 = -c / (2.0 - c);
    verlet_step(self, s, y, w1 * h);
    verlet_step(self, s, y, w0 * h);
    verlet_step(self, s, y, w1 * h);
}

static const Integrator EULER     = { "explicit Euler",   1, 0, 0, euler_step };
static const Integrator SYMPEULER = { "symplectic Euler", 1, 1, 1, sympeuler_step };
static const Integrator VERLET    = { "velocity Verlet",  2, 1, 1, verlet_step };
static const Integrator RK4       = { "RK4",              4, 0, 0, rk4_step };
static const Integrator YOSHIDA4  = { "Yoshida-4",        4, 1, 1, yoshida4_step };
static const Integrator *const ALL_INTEGRATORS[] = { &EULER, &SYMPEULER, &VERLET, &RK4, &YOSHIDA4 };
enum { N_INTEGRATORS = sizeof ALL_INTEGRATORS / sizeof ALL_INTEGRATORS[0] };

static void integrate(const Integrator *m, const System *s, double *y, double h, long n)
{
    for (long i = 0; i < n; i++) m->step(m, s, y, h);
}

/* --- systems --- */
static void id_p(const System *s, const double *p, double *o) { for (int i = 0; i < s->dim / 2; i++) o[i] = p[i]; }
static void ho_dU(const System *s, const double *q, double *o) { (void)s; o[0] = q[0]; }
static double ho_E(const System *s, const double *y) { (void)s; return 0.5 * (y[0] * y[0] + y[1] * y[1]); }
static const System HO = { "harmonic oscillator", 2, separable_rhs, id_p, ho_dU, ho_E, { 0 } };

static void pend_dU(const System *s, const double *q, double *o) { (void)s; o[0] = sin(q[0]); }
static double pend_E(const System *s, const double *y) { (void)s; return 0.5 * y[1] * y[1] + 1 - cos(y[0]); }
static const System PENDULUM = { "pendulum", 2, separable_rhs, id_p, pend_dU, pend_E, { 0 } };

static void kep_dU(const System *s, const double *q, double *o)
{
    (void)s;
    double r2 = q[0] * q[0] + q[1] * q[1], r3 = r2 * sqrt(r2);
    o[0] = q[0] / r3; o[1] = q[1] / r3;
}
static double kep_E(const System *s, const double *y)
{
    (void)s;
    return 0.5 * (y[2] * y[2] + y[3] * y[3]) - 1.0 / sqrt(y[0] * y[0] + y[1] * y[1]);
}
static const System KEPLER = { "Kepler", 4, separable_rhs, id_p, kep_dU, kep_E, { 0 } };

/* Lotka-Volterra in canonical log variables q = ln y, p = ln x:
 * H = e^q - q + e^p - p is SEPARABLE, so leapfrog applies. */
static void lv_dT(const System *s, const double *p, double *o) { (void)s; o[0] = exp(p[0]) - 1; }
static void lv_dU(const System *s, const double *q, double *o) { (void)s; o[0] = exp(q[0]) - 1; }
static double lv_E(const System *s, const double *y) { (void)s; return exp(y[0]) - y[0] + exp(y[1]) - y[1]; }
static const System LOTKA = { "Lotka-Volterra (log vars)", 2, separable_rhs, lv_dT, lv_dU, lv_E, { 0 } };

static void vdp_rhs(const System *s, const double *y, double *dy)
{
    dy[0] = y[1];
    dy[1] = s->par[0] * (1 - y[0] * y[0]) * y[1] - y[0];
}

static void lorenz_f(const double *x, double *f)
{
    const double SIG = 10.0, RHO = 28.0, BET = 8.0 / 3.0;
    f[0] = SIG * (x[1] - x[0]);
    f[1] = x[0] * (RHO - x[2]) - x[1];
    f[2] = x[0] * x[1] - BET * x[2];
}

/* Lorenz state + three tangent vectors: y = (x[3], v1[3], v2[3], v3[3]). */
static void lorenz_tangent_rhs(const System *s, const double *y, double *dy)
{
    (void)s;
    const double SIG = 10.0, RHO = 28.0, BET = 8.0 / 3.0;
    const double *x = y;
    lorenz_f(x, dy);
    for (int j = 0; j < 3; j++) {
        const double *v = y + 3 + 3 * j;
        double *dv = dy + 3 + 3 * j;
        dv[0] = SIG * (v[1] - v[0]);
        dv[1] = (RHO - x[2]) * v[0] - v[1] - x[0] * v[2];
        dv[2] = x[1] * v[0] + x[0] * v[1] - BET * v[2];
    }
}
static const System LORENZ_TAN = { "Lorenz + tangent", 12, lorenz_tangent_rhs, NULL, NULL, NULL, { 0 } };

/* Reference solution by RK4 with a tiny step. */
static void reference(const System *s, double *y, double t, long nsub)
{
    integrate(&RK4, s, y, t / nsub, nsub);
}

static void ex3_integrators(void)
{
    /* --- global order on the nonlinear pendulum, t = 10 --- */
    printf("global error at t = 10 (pendulum, theta0 = 1), h = 0.1, 0.05, 0.025:\n");
    double yref[2] = { 1.0, 0.0 };
    reference(&PENDULUM, yref, 10.0, 200000);
    int ok_order = 1;
    for (int m = 0; m < N_INTEGRATORS; m++) {
        const Integrator *ig = ALL_INTEGRATORS[m];
        double e[3];
        for (int j = 0; j < 3; j++) {
            double h = 0.1 / (1 << j), y[2] = { 1.0, 0.0 };
            integrate(ig, &PENDULUM, y, h, lround(10.0 / h));
            e[j] = hypot(y[0] - yref[0], y[1] - yref[1]);
        }
        double p = log2(e[1] / e[2]);
        printf("  %-17s errors %.2e %.2e %.2e   measured order %.2f (nominal %d)\n",
               ig->name, e[0], e[1], e[2], p, ig->order);
        if (fabs(p - ig->order) > 0.15) ok_order = 0;
    }
    check("every integrator shows its nominal global order (+-0.15)", ok_order);

    /* --- local error: one step is O(h^(p+1)) --- */
    printf("local (one-step) error order from (1, 0.5):\n");
    int ok_local = 1;
    for (int m = 0; m < N_INTEGRATORS; m++) {
        const Integrator *ig = ALL_INTEGRATORS[m];
        double e[2];
        for (int j = 0; j < 2; j++) {
            double h = 0.1 / (1 << j), y[2] = { 1.0, 0.5 }, r[2] = { 1.0, 0.5 };
            ig->step(ig, &PENDULUM, y, h);
            reference(&PENDULUM, r, h, 2000);
            e[j] = hypot(y[0] - r[0], y[1] - r[1]);
        }
        double p = log2(e[0] / e[1]);
        printf("  %-17s local order %.2f (theory %d)\n", ig->name, p, ig->order + 1);
        if (fabs(p - (ig->order + 1)) > 0.2) ok_local = 0;
    }
    check("local error order = global order + 1 for every integrator", ok_local);

    /* --- the shadow Hamiltonian of Verlet on the oscillator --- */
    const double h = 0.02;
    const long steps = (long)(100.0 * 2.0 * M_PI / h);   /* main.c's experiment */
    double y[2] = { 1.0, 0.0 };
    double Hs0 = 0.5 * (y[1] * y[1] + (1 - h * h / 4) * y[0] * y[0]);
    double worstE = 0, worstHs = 0;
    for (long i = 0; i < steps; i++) {
        VERLET.step(&VERLET, &HO, y, h);
        worstE = fmax(worstE, fabs(HO.energy(&HO, y) - 0.5) / 0.5);
        double Hs = 0.5 * (y[1] * y[1] + (1 - h * h / 4) * y[0] * y[0]);
        worstHs = fmax(worstHs, fabs(Hs - Hs0) / Hs0);
    }
    printf("Verlet, oscillator, h = 0.02, %ld steps:\n", steps);
    printf("  max relative error of H          = %.6e   (theory h^2/4 = %.6e)\n",
           worstE, h * h / 4);
    printf("  max relative drift of H~ = (p^2 + (1-h^2/4) q^2)/2 = %.2e\n", worstHs);
    check_close("Verlet energy error is exactly h^2/4", worstE, h * h / 4, 1e-9);
    check("the shadow Hamiltonian H~ is conserved to roundoff", worstHs < 1e-12);

    /* Nonlinear case, from BCH: H~ = H + h^2 [ {T,{T,U}}/12 - {U,{U,T}}/24 ] + O(h^4);
     * for the pendulum {T,{T,U}} = p^2 cos q and {U,{U,T}} = sin^2 q. */
    {
        const double hp = 0.05;
        double z[2] = { 2.0, 0.0 };
        double H0 = PENDULUM.energy(&PENDULUM, z), Ht0 = H0 + hp * hp * (-sin(2.0) * sin(2.0) / 24);
        double eH = 0, eHt = 0;
        for (long i = 0; i < 100000; i++) {
            VERLET.step(&VERLET, &PENDULUM, z, hp);
            double Hn = PENDULUM.energy(&PENDULUM, z);
            double Htn = Hn + hp * hp * (z[1] * z[1] * cos(z[0]) / 12 - sin(z[0]) * sin(z[0]) / 24);
            eH = fmax(eH, fabs(Hn - H0));
            eHt = fmax(eHt, fabs(Htn - Ht0));
        }
        printf("Verlet, pendulum theta0 = 2, h = 0.05, 1e5 steps: max|dH| = %.2e, "
               "max|dH~| (h^2-corrected) = %.2e\n", eH, eHt);
        check("BCH shadow Hamiltonian is conserved 50x better than H (O(h^4) vs O(h^2))",
              eHt * 50 < eH);
    }

    /* Euler and RK4 have no shadow energy: their errors are predicted by
     * the modulus of the amplification factor R(ih). */
    double ye[2] = { 1.0, 0.0 }, yr[2] = { 1.0, 0.0 };
    integrate(&EULER, &HO, ye, h, steps);
    integrate(&RK4, &HO, yr, h, steps);
    double eE = (HO.energy(&HO, ye) - 0.5) / 0.5, eR = (HO.energy(&HO, yr) - 0.5) / 0.5;
    double pE = pow(1 + h * h, (double)steps) - 1;
    double pR = pow(1 - pow(h, 6) / 72 + pow(h, 8) / 576, (double)steps) - 1;
    printf("  Euler: dE/E = %.6e, predicted (1+h^2)^n - 1          = %.6e\n", eE, pE);
    printf("  RK4  : dE/E = %.6e, predicted (1-h^6/72+h^8/576)^n - 1 = %.6e\n", eR, pR);
    check("Euler energy growth matches |R(ih)|^2n to 1e-6 relative", fabs(eE / pE - 1) < 1e-6);
    check("RK4 energy decay matches |R(ih)|^2n to 1% relative", fabs(eR / pR - 1) < 1e-2);

    /* --- symplecticity: det of the one-step Jacobian on the pendulum --- */
    printf("det of the one-step Jacobian at (q,p) = (2, 0.3), h = 0.1:\n");
    int ok_det = 1;
    for (int m = 0; m < N_INTEGRATORS; m++) {
        const Integrator *ig = ALL_INTEGRATORS[m];
        const double y0[2] = { 2.0, 0.3 };
        double J[2][2];
        for (int c = 0; c < 2; c++) {
            double D[2][2];                       /* central differences at d, d/2 */
            for (int lev = 0; lev < 2; lev++) {
                double d = lev ? 5e-4 : 1e-3;
                double a[2] = { y0[0], y0[1] }, b[2] = { y0[0], y0[1] };
                a[c] += d; b[c] -= d;
                ig->step(ig, &PENDULUM, a, 0.1);
                ig->step(ig, &PENDULUM, b, 0.1);
                D[lev][0] = (a[0] - b[0]) / (2 * d);
                D[lev][1] = (a[1] - b[1]) / (2 * d);
            }
            for (int r = 0; r < 2; r++) J[r][c] = (4 * D[1][r] - D[0][r]) / 3;   /* Richardson */
        }
        double det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
        printf("  %-17s det - 1 = %+.2e%s\n", ig->name, det - 1, ig->symplectic ? "   (symplectic)" : "");
        if (ig->symplectic && fabs(det - 1) > 1e-11) ok_det = 0;
        if (!ig->symplectic && fabs(det - 1) < 1e-10) ok_det = 0;
    }
    check("det J = 1 exactly for the symplectic methods, != 1 otherwise", ok_det);
    double detE_theory = 1 + 0.01 * cos(2.0);
    printf("  (explicit Euler theory: h^2 cos q = %+.2e)\n", detE_theory - 1);

    /* --- Kepler, e = 0.6, 500 orbits, equal force-evaluation budget --- */
    const double ecc = 0.6;
    const double y0[4] = { 1 - ecc, 0, 0, sqrt((1 + ecc) / (1 - ecc)) };
    const double E0 = -0.5, L0 = y0[0] * y0[3] - y0[1] * y0[2];
    const Integrator *kep_methods[3] = { &VERLET, &RK4, &YOSHIDA4 };
    const double kep_h[3] = { 2 * M_PI / 2000, 2 * M_PI / 500, 2 * M_PI / 667 };
    printf("Kepler orbit e = 0.6, 500 periods, ~2000 force evaluations per orbit:\n");
    double ratioE[3], dLmax[3];
    for (int m = 0; m < 3; m++) {
        double yk[4];
        memcpy(yk, y0, sizeof yk);
        long per = lround(2 * M_PI / kep_h[m]);
        double first = 0, last = 0;
        dLmax[m] = 0;
        for (int orbit = 0; orbit < 500; orbit++) {
            for (long i = 0; i < per; i++) {
                kep_methods[m]->step(kep_methods[m], &KEPLER, yk, kep_h[m]);
                double dE = fabs(KEPLER.energy(&KEPLER, yk) - E0);
                double dL = fabs(yk[0] * yk[3] - yk[1] * yk[2] - L0);
                if (orbit < 50) first = fmax(first, dE);
                if (orbit >= 450) last = fmax(last, dE);
                dLmax[m] = fmax(dLmax[m], dL);
            }
        }
        ratioE[m] = last / first;
        printf("  %-17s max|dE| orbits 0-49: %.2e, 450-499: %.2e (ratio %.2f); max|dL| %.1e\n",
               kep_methods[m]->name, first, last, ratioE[m], dLmax[m]);
    }
    check("Verlet energy error does not grow (late/early < 1.5)", ratioE[0] < 1.5);
    check("RK4 energy error grows secularly (late/early > 5)", ratioE[1] > 5);
    check("Verlet conserves angular momentum to roundoff (< 1e-11)", dLmax[0] < 1e-11);
}

/* ===========================================================================
 * §4  NORMAL MODES AND DISPERSION
 * ===========================================================================
 */
static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void ex4_normal_modes(void)
{
    /* Periodic ring of N unit masses: omega(k) = 2|sin(k/2)|, k = 2 pi m/N. */
    enum { NR = 8 };
    double K[NR * NR] = { 0 }, eig[NR], ex[NR];
    for (int i = 0; i < NR; i++) {
        K[i * NR + i] = 2;
        K[i * NR + (i + 1) % NR] -= 1;
        K[i * NR + (i + NR - 1) % NR] -= 1;
        ex[i] = 4 * pow(sin(M_PI * i / NR), 2);
    }
    jacobi_eig(K, NR, eig, NULL, NULL, 0);
    qsort(ex, NR, sizeof ex[0], cmp_double);
    double md = 0;
    for (int i = 0; i < NR; i++) md = fmax(md, fabs(eig[i] - ex[i]));
    printf("ring of 8: omega^2 = %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f\n",
           eig[0], eig[1], eig[2], eig[3], eig[4], eig[5], eig[6], eig[7]);
    check("ring spectrum = 4 sin^2(pi m/N), with the +-k degeneracy", md < 1e-12);

    /* Fixed chain: mode shapes are discrete sine transforms. */
    enum { NF = 5 };
    double F[NF * NF] = { 0 }, V[NF * NF], ef[NF];
    for (int i = 0; i < NF; i++) {
        F[i * NF + i] = 2;
        if (i) F[i * NF + i - 1] = F[(i - 1) * NF + i] = -1;
    }
    jacobi_eig(F, NF, ef, V, NULL, 0);
    double worst = 0;
    for (int k = 1; k <= NF; k++) {
        double ov = 0, nn = 0;
        for (int j = 1; j <= NF; j++) {
            double s = sin(j * k * M_PI / (NF + 1));
            ov += s * V[(j - 1) * NF + (k - 1)];
            nn += s * s;
        }
        worst = fmax(worst, fabs(fabs(ov) / sqrt(nn) - 1));
    }
    printf("fixed chain of 5: mode shapes vs sin(jk pi/(N+1)): max |1 - overlap| = %.1e\n", worst);
    check("Jacobi eigenvectors are the DST-I basis vectors", worst < 1e-12);

    /* Diatomic ring: masses 1, 2 alternating, 16 cells. Mass-weighted
     * D = M^-1/2 K M^-1/2; branches
     *   omega^2 = s +- sqrt(s^2 - 4 sin^2(k/2)/(m1 m2)),  s = 1/m1 + 1/m2. */
    enum { NC = 16, ND = 2 * NC };
    const double m1 = 1.0, m2 = 2.0;
    double *D = xcalloc(ND * ND, sizeof *D), ed[ND], th[ND];
    for (int i = 0; i < ND; i++) {
        double mi = (i % 2) ? m2 : m1;
        int r = (i + 1) % ND, l = (i + ND - 1) % ND;
        double mr = (r % 2) ? m2 : m1, ml = (l % 2) ? m2 : m1;
        D[i * ND + i] = 2.0 / mi;
        D[i * ND + r] = -1.0 / sqrt(mi * mr);
        D[i * ND + l] = -1.0 / sqrt(mi * ml);
    }
    jacobi_eig(D, ND, ed, NULL, NULL, 0);
    const double s = 1 / m1 + 1 / m2;
    for (int m = 0; m < NC; m++) {
        double k = 2 * M_PI * m / NC, root = sqrt(s * s - 4 * pow(sin(k / 2), 2) / (m1 * m2));
        th[2 * m] = s - root;
        th[2 * m + 1] = s + root;
    }
    qsort(th, ND, sizeof th[0], cmp_double);
    md = 0;
    for (int i = 0; i < ND; i++) md = fmax(md, fabs(ed[i] - th[i]));
    double ac_top = sqrt(ed[NC - 1]), op_bot = sqrt(ed[NC]), op_top = sqrt(ed[ND - 1]);
    printf("diatomic ring (m = 1, 2): acoustic top %.6f, optical bottom %.6f, optical top %.6f\n",
           ac_top, op_bot, op_top);
    printf("  gap (%.4f, %.4f) = (sqrt(2/m2), sqrt(2/m1)); max |omega^2 - theory| = %.1e\n",
           sqrt(2 / m2), sqrt(2 / m1), md);
    check("diatomic spectrum matches the two-branch dispersion relation", md < 1e-12);
    check_close("acoustic branch tops out at sqrt(2/m2)", ac_top, sqrt(2 / m2), 1e-12);
    check_close("optical branch starts at sqrt(2/m1)", op_bot, sqrt(2 / m1), 1e-12);
    free(D);
}

/* ===========================================================================
 * §5  THE PENDULUM PERIOD: AGM, spectral quadrature, series, separatrix
 * ===========================================================================
 */
static double agm_K(double k, int *iters, double *hist, int nh)
{
    double a = 1.0, b = sqrt(1.0 - k * k);
    int i = 0;
    while (fabs(a - b) > 1e-15 * a && i < 60) {
        if (hist && i < nh) hist[i] = fabs(a - b);
        double an = 0.5 * (a + b);
        b = sqrt(a * b);
        a = an;
        i++;
    }
    if (iters) *iters = i;
    return M_PI / (2.0 * a);
}

/* K(k) = (1/2) int_0^pi dphi / sqrt(1 - k^2 sin^2 phi): periodic integrand,
 * so the N-point rectangle rule converges geometrically. */
static double trap_K(double k, int N)
{
    double s = 0;
    for (int j = 0; j < N; j++) {
        double sp = sin(M_PI * j / N);
        s += 1.0 / sqrt(1.0 - k * k * sp * sp);
    }
    return 0.5 * M_PI / N * s;
}

static void ex5_pendulum(void)
{
    double hist[10];
    int it;
    double k3 = sin(1.5), K3 = agm_K(k3, &it, hist, 10);
    printf("AGM for k = sin(1.5): |a_n - b_n| =");
    for (int i = 0; i < it && i < 10; i++) printf(" %.1e", hist[i]);
    printf("   (%d iterations)\n", it);
    check("AGM converges to 1e-15 in <= 6 iterations even at theta0 = 3", it <= 6);

    printf("rectangle rule for K(k), error vs N:\n   N    theta0=1      theta0=3\n");
    double k1 = sin(0.5), K1 = agm_K(k1, NULL, NULL, 0);
    double e1_16 = 0, e3_64 = 0, e3_256 = 0;
    for (int N = 4; N <= 256; N *= 2) {
        double e1 = fabs(trap_K(k1, N) - K1), e3 = fabs(trap_K(k3, N) - K3);
        printf("  %3d   %.2e      %.2e\n", N, e1, e3);
        if (N == 16) e1_16 = e1;
        if (N == 64) e3_64 = e3;
        if (N == 256) e3_256 = e3;
    }
    double d1 = acosh(1 / k1), d3 = acosh(1 / k3);
    printf("  singularity distance from the real axis: %.4f (theta0=1), %.4f (theta0=3)\n", d1, d3);
    printf("  predicted error ~ exp(-2 d N): N=64, theta0=3: %.1e\n", exp(-2 * d3 * 64));
    check("theta0 = 1: 16 points already give 1e-14", e1_16 < 1e-14);
    check("theta0 = 3: geometric convergence, rate exp(-2 d N)",
          e3_64 > 0.1 * exp(-2 * d3 * 64) && e3_64 < 10 * exp(-2 * d3 * 64) && e3_256 < 1e-13);

    /* Small-amplitude series. */
    double th = 0.5, ratio = 4 * agm_K(sin(th / 2), NULL, NULL, 0) / (2 * M_PI);
    double series = 1 + th * th / 16 + 11 * pow(th, 4) / 3072 + 173 * pow(th, 6) / 737280;
    printf("theta0 = 0.5: T/T0 = %.12f, series to theta^6 = %.12f (diff %.1e, next term %.1e)\n",
           ratio, series, ratio - series, 22931 * pow(th, 8) / 1321205760);
    check("series T/T0 = 1 + th^2/16 + 11 th^4/3072 + ... agrees to 1e-7", fabs(ratio - series) < 1e-7);

    /* Logarithmic divergence at the separatrix. */
    double delta = 1e-4, Tsep = 4 * agm_K(sin((M_PI - delta) / 2), NULL, NULL, 0);
    double Tlog = 4 * log(8 / delta);
    printf("theta0 = pi - 1e-4: T = %.8f, 4 ln(8/delta) = %.8f\n", Tsep, Tlog);
    check("near the separatrix T -> 4 ln(8/(pi - theta0))", fabs(Tsep / Tlog - 1) < 1e-6);
}

/* ===========================================================================
 * §6  COUPLED NONLINEAR: LV as a Hamiltonian system, Van der Pol
 * ===========================================================================
 */

/* Average time between upward crossings of y[idx] through `level`, after a
 * transient; also reports the max |y[idx] - level| seen while measuring. */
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

static void ex6_coupled(void)
{
    double amp;
    /* LV small oscillations about (1,1): linearization has eigenvalues +-i. */
    double y[2] = { 0.0, log(1.001) };
    double T_small = measure_period(&RK4, &LOTKA, y, 0.001, 0, 5, 1, 0.0, &amp);
    double y2[2] = { 0.0, log(2.0) };
    double T_big = measure_period(&RK4, &LOTKA, y2, 0.001, 0, 5, 1, 0.0, &amp);
    printf("Lotka-Volterra period: x0 = 1.001 -> %.8f (2 pi = %.8f); x0 = 2 -> %.6f\n",
           T_small, 2 * M_PI, T_big);
    check_close("small-amplitude LV period -> 2 pi", T_small, 2 * M_PI, 1e-5);

    /* Leapfrog vs RK4 in canonical variables, equal force budget, t = 2000. */
    double yv[2] = { 0.0, log(2.0) }, yr[2] = { 0.0, log(2.0) };
    double H0 = LOTKA.energy(&LOTKA, yv), fV = 0, lV = 0, fR = 0, lR = 0;
    const double hv = 0.05, hr = 0.2;
    long nv = lround(2000 / hv), nr = lround(2000 / hr);
    for (long i = 0; i < nv; i++) {
        VERLET.step(&VERLET, &LOTKA, yv, hv);
        double d = fabs(LOTKA.energy(&LOTKA, yv) - H0);
        if (i < nv / 10) fV = fmax(fV, d);
        if (i >= nv - nv / 10) lV = fmax(lV, d);
    }
    for (long i = 0; i < nr; i++) {
        RK4.step(&RK4, &LOTKA, yr, hr);
        double d = fabs(LOTKA.energy(&LOTKA, yr) - H0);
        if (i < nr / 10) fR = fmax(fR, d);
        if (i >= nr - nr / 10) lR = fmax(lR, d);
    }
    printf("LV invariant error, t = 0-200 vs 1800-2000 (equal force budget):\n");
    printf("  leapfrog h=0.05: %.2e -> %.2e      RK4 h=0.2: %.2e -> %.2e\n", fV, lV, fR, lR);
    check("leapfrog: LV invariant error bounded (late/early < 1.5)", lV / fV < 1.5);
    check("RK4: LV invariant error grows secularly (late/early > 5)", lR / fR > 5);

    /* Van der Pol: weakly nonlinear (averaging) and relaxation regimes. */
    System vdp = { "Van der Pol", 2, vdp_rhs, NULL, NULL, NULL, { 0.1 } };
    double yv1[2] = { 0.5, 0.0 };
    double T01 = measure_period(&RK4, &vdp, yv1, 0.001, 300, 10, 0, 0.0, &amp);
    double T01_th = 2 * M_PI * (1 + 0.01 / 16);
    printf("Van der Pol mu = 0.1: period %.6f (2 pi (1 + mu^2/16) = %.6f), amplitude %.6f\n",
           T01, T01_th, amp);
    check_close("weak VdP: averaging predicts amplitude 2", amp, 2.0, 1e-3);
    check_close("weak VdP: period 2 pi (1 + mu^2/16)", T01, T01_th, 1e-4);

    printf("Van der Pol relaxation regime (T vs (3 - 2 ln 2) mu + 3 a1 mu^(-1/3), a1 = 2.3381):\n");
    double rel_err = 0;
    for (int j = 0; j < 3; j++) {
        double mu = 10.0 * (1 << j);
        vdp.par[0] = mu;
        double yr2[2] = { 2.0, 0.0 };
        double T = measure_period(&RK4, &vdp, yr2, 0.0005, 3 * mu, 3, 0, 0.0, &amp);
        double T1 = (3 - 2 * log(2.0)) * mu, T2 = T1 + 3 * 2.338107 * pow(mu, -1.0 / 3.0);
        printf("  mu = %4.0f: T = %.4f   leading %.4f   two-term %.4f   (rel. err %.2e)\n",
               mu, T, T1, T2, fabs(T - T2) / T);
        rel_err = fabs(T - T2) / T;
    }
    check("relaxation period matches the two-term asymptotics to 3% at mu = 40", rel_err < 0.03);
}

/* ===========================================================================
 * §7  LOGISTIC MAP: Feigenbaum delta and alpha, Lyapunov exponents
 * ===========================================================================
 */

/* Newton on g(r) = f_r^m(1/2) - 1/2 with dg/dr by forward-mode differentiation. */
static double superstable_newton(double r, long m)
{
    for (int it = 0; it < 60; it++) {
        double x = 0.5, dx = 0.0;
        for (long i = 0; i < m; i++) {
            dx = x * (1 - x) + r * (1 - 2 * x) * dx;
            x = r * x * (1 - x);
        }
        double step = (x - 0.5) / dx;
        r -= step;
        if (fabs(step) < 1e-15) break;
    }
    return r;
}

static double lyap_map(double (*f)(double, double), double (*df)(double, double),
                       double r, double x, long n)
{
    for (int i = 0; i < 1000; i++) x = f(r, x);
    double s = 0;
    for (long i = 0; i < n; i++) {
        s += log(fabs(df(r, x)) + 1e-300);
        x = f(r, x);
    }
    return s / (double)n;
}
static double logistic(double r, double x) { return r * x * (1 - x); }
static double dlogistic(double r, double x) { return r * (1 - 2 * x); }

static void ex7_logistic(void)
{
    enum { NMAX = 13 };
    double R[NMAX], dlt[NMAX], alp[NMAX];
    R[0] = 2.0;
    R[1] = 1.0 + sqrt(5.0);
    double dguess = 4.7;
    for (int n = 2; n < NMAX; n++) {
        double guess = R[n - 1] + (R[n - 1] - R[n - 2]) / dguess;
        R[n] = superstable_newton(guess, 1L << n);
        dlt[n] = (R[n - 1] - R[n - 2]) / (R[n] - R[n - 1]);
        dguess = dlt[n];
    }
    /* alpha: d_n = f^{2^(n-1)}(1/2) - 1/2 at R_n, alpha_n = d_n / d_{n+1} */
    double d[NMAX];
    for (int n = 1; n < NMAX; n++) {
        double x = 0.5;
        for (long i = 0; i < (1L << (n - 1)); i++) x = R[n] * x * (1 - x);
        d[n] = x - 0.5;
    }
    for (int n = 1; n < NMAX - 1; n++) alp[n] = d[n] / d[n + 1];
    printf("  n   R_n (superstable)     delta_n     alpha_n\n");
    for (int n = 0; n < NMAX; n++) {
        printf("  %2d  %.12f", n, R[n]);
        if (n >= 2) printf("   %.6f", dlt[n]); else printf("           ");
        if (n >= 1 && n < NMAX - 1) printf("   %.5f", alp[n]);
        printf("\n");
    }
    check_close("delta_12 -> Feigenbaum delta = 4.6692016", dlt[NMAX - 1], 4.6692016, 1e-5);
    check_close("alpha_11 -> Feigenbaum alpha = -2.5029079", alp[NMAX - 2], -2.5029079, 1e-4);
    double Rinf = R[NMAX - 1] + (R[NMAX - 1] - R[NMAX - 2]) / (4.6692016 - 1);
    printf("extrapolated accumulation point r_inf = %.10f (literature 3.5699456718)\n", Rinf);
    check_close("geometric extrapolation gives r_inf", Rinf, 3.5699456718, 1e-9);

    /* Lyapunov exponents. */
    double l4 = lyap_map(logistic, dlogistic, 4.0, 0.31415926, 2000000);
    double l3w = lyap_map(logistic, dlogistic, 3.835, 0.31415926, 200000);
    double lR3 = lyap_map(logistic, dlogistic, R[3], 0.31415926, 200000);
    double l32 = lyap_map(logistic, dlogistic, 3.2, 0.31415926, 200000);
    double l32_th = 0.5 * log(fabs(4 + 2 * 3.2 - 3.2 * 3.2));   /* f'(x+) f'(x-) = 4 + 2r - r^2 */
    printf("lambda(3.2) = %.6f; period-2 cycle exact (1/2) ln|4 + 2r - r^2| = %.6f\n", l32, l32_th);
    check_close("lambda on the 2-cycle = (1/2) ln|f'(x+) f'(x-)|", l32, l32_th, 1e-6);
    printf("lambda(4) = %.6f (ln 2 = %.6f); lambda(3.835, period-3 window) = %.4f; "
           "lambda(R_3) = %.2f\n", l4, log(2.0), l3w, lR3);
    check_close("lambda(r=4) = ln 2", l4, log(2.0), 2e-3);
    check("period-3 window is stable (lambda < 0)", l3w < 0);
    check("at a superstable parameter lambda is strongly negative (< -3; -inf in exact arithmetic)", lR3 < -3);

    /* Failure mode: the tent map in binary floating point. */
    double x = 0.31415926;
    int steps = 0;
    while (x != 0.0 && steps < 1000) { x = 1.0 - 2.0 * fabs(x - 0.5); steps++; }
    printf("tent map x -> 1 - 2|x - 1/2| in doubles collapses to 0 after %d steps\n", steps);
    check("tent-map orbit dies within 60 iterations (each step shifts out a bit)", x == 0.0 && steps <= 60);
}

/* ===========================================================================
 * §8  LORENZ: the full Lyapunov spectrum by tangent dynamics + Gram-Schmidt
 * ===========================================================================
 */
static void ex8_lorenz(void)
{
    double y[12] = { 1, 1, 1 };
    integrate(&RK4, &LORENZ_TAN, y, 0.01, 1000);           /* tangents still zero */
    for (int j = 0; j < 3; j++)
        for (int i = 0; i < 3; i++) y[3 + 3 * j + i] = (i == j);
    const double h = 0.005;
    const long steps = 200000;                               /* t = 1000 */
    double sum[3] = { 0, 0, 0 };
    for (long n = 0; n < steps; n++) {
        RK4.step(&RK4, &LORENZ_TAN, y, h);
        for (int j = 0; j < 3; j++) {                        /* modified Gram-Schmidt */
            double *v = y + 3 + 3 * j;
            for (int k = 0; k < j; k++) {
                double *u = y + 3 + 3 * k;
                double pr = dotn(v, u, 3);
                for (int i = 0; i < 3; i++) v[i] -= pr * u[i];
            }
            double nv = sqrt(dotn(v, v, 3));
            sum[j] += log(nv);
            for (int i = 0; i < 3; i++) v[i] /= nv;
        }
    }
    double T = steps * h, l1 = sum[0] / T, l2 = sum[1] / T, l3 = sum[2] / T;
    double tr = -(10.0 + 1.0 + 8.0 / 3.0);
    printf("Lyapunov spectrum (t = %.0f): %.4f  %.4f  %.4f   sum = %.6f (trace = %.6f)\n",
           T, l1, l2, l3, l1 + l2 + l3, tr);
    double dky = 2.0 + (l1 + l2) / fabs(l3);
    printf("Kaplan-Yorke dimension 2 + (l1 + l2)/|l3| = %.4f\n", dky);
    check_close("lambda_1 ~ 0.906", l1, 0.906, 0.02);
    check_close("lambda_2 = 0 (flow direction)", l2, 0.0, 0.01);
    check_close("sum of exponents = div f = -(sigma + 1 + beta)", l1 + l2 + l3, tr, 2e-5);
    check_close("Kaplan-Yorke dimension ~ 2.06", dky, 2.06, 0.01);
}

/* ===========================================================================
 * §9  INFORMATION: KL divergence, free energy, entropy rates
 * ===========================================================================
 */
static double kl_nats(const double *p, const double *q, int n)
{
    double d = 0;
    for (int i = 0; i < n; i++)
        if (p[i] > 0) d += p[i] * log(p[i] / q[i]);
    return d;
}

static double block_entropy(double r, int k, long n)
{
    int nb = 1 << k;
    long *cnt = xcalloc((size_t)nb, sizeof *cnt);
    double x = 0.31415926;
    for (int i = 0; i < 1000; i++) x = r * x * (1 - x);
    unsigned blk = 0, mask = (unsigned)nb - 1;
    for (long i = 0; i < n + k - 1; i++) {
        x = r * x * (1 - x);
        blk = ((blk << 1) | (x >= 0.5)) & mask;
        if (i >= k - 1) cnt[blk]++;
    }
    double H = 0;
    for (int i = 0; i < nb; i++)
        if (cnt[i]) { double p = (double)cnt[i] / n; H -= p * log2(p); }
    free(cnt);
    return H;
}

static void ex9_information(void)
{
    /* Gaussian KL: closed form vs discretized sum. */
    const double m1 = 0.3, s1 = 1.0, m2 = -0.5, s2 = 1.7, hx = 1e-3;
    int nx = (int)(40 / hx);
    double *p = xcalloc((size_t)nx, sizeof *p), *q = xcalloc((size_t)nx, sizeof *q);
    for (int i = 0; i < nx; i++) {
        double x = -20 + (i + 0.5) * hx;
        p[i] = exp(-0.5 * pow((x - m1) / s1, 2)) / (s1 * sqrt(2 * M_PI)) * hx;
        q[i] = exp(-0.5 * pow((x - m2) / s2, 2)) / (s2 * sqrt(2 * M_PI)) * hx;
    }
    double kl_num = kl_nats(p, q, nx), kl_rev = kl_nats(q, p, nx);
    double kl_th = log(s2 / s1) + (s1 * s1 + (m1 - m2) * (m1 - m2)) / (2 * s2 * s2) - 0.5;
    printf("KL(N(0.3,1) || N(-0.5,1.7)) = %.10f nats (closed form %.10f); reverse = %.6f\n",
           kl_num, kl_th, kl_rev);
    check_close("discretized KL matches the Gaussian closed form", kl_num, kl_th, 1e-8);
    check("KL is not symmetric", fabs(kl_num - kl_rev) > 0.05);
    free(p); free(q);

    /* Free energy: F[p] - F_eq = T KL(p || p_Boltzmann), and Gibbs' inequality. */
    rng_seed(3);
    enum { NS = 16 };
    double E[NS], pe[NS], pr[NS], Tt = 1.3, Z = 0, worst = 0, minD = 1;
    for (int i = 0; i < NS; i++) { E[i] = 3 * rng_uniform(); Z += exp(-E[i] / Tt); }
    for (int i = 0; i < NS; i++) pe[i] = exp(-E[i] / Tt) / Z;
    double Feq = -Tt * log(Z);
    for (int trial = 0; trial < 1000; trial++) {
        double s = 0;
        for (int i = 0; i < NS; i++) { pr[i] = pow(rng_uniform(), 3); s += pr[i]; }
        double U = 0, S = 0;
        for (int i = 0; i < NS; i++) { pr[i] /= s; U += pr[i] * E[i]; S -= pr[i] * log(pr[i]); }
        double D = kl_nats(pr, pe, NS);
        worst = fmax(worst, fabs((U - Tt * S) - Feq - Tt * D));
        minD = fmin(minD, D);
    }
    printf("1000 random p: max |F[p] - F_eq - T KL(p||p_eq)| = %.1e, min KL = %.3e\n", worst, minD);
    check("F[p] = F_eq + T KL(p || p_eq) to 1e-13", worst < 1e-13);
    check("Gibbs inequality: KL >= 0", minD >= 0);

    /* Entropy rate: block average H_k/k vs conditional h_k = H_{k+1} - H_k. */
    printf("symbolic dynamics, partition at x = 1/2, n = 2e5:\n");
    printf("   r     H_8/8    h_8 = H_9 - H_8\n");
    const double rs[3] = { 4.0, 3.5, 3.2 };
    double hk[3], Hk8[3];
    for (int j = 0; j < 3; j++) {
        double H8 = block_entropy(rs[j], 8, 200000), H9 = block_entropy(rs[j], 9, 200000);
        Hk8[j] = H8 / 8; hk[j] = H9 - H8;
        printf("  %.1f   %.4f   %.4f\n", rs[j], Hk8[j], hk[j]);
    }
    check_close("r = 4: conditional entropy = 1 bit/step", hk[0], 1.0, 5e-3);
    check("r = 3.5 (period 4): H_k/k = 2/k still large but h_k = 0",
          fabs(Hk8[1] - 0.25) < 1e-3 && hk[1] < 1e-3);

    /* Empirical vs invariant density at r = 4: rho = 1/(pi sqrt(x(1-x))). */
    enum { B = 64 };
    const long ns = 1L << 20;
    long cnt[B] = { 0 };
    double x = 0.31415926;
    for (int i = 0; i < 1000; i++) x = 4 * x * (1 - x);
    for (long i = 0; i < ns; i++) {
        x = 4 * x * (1 - x);
        int b = (int)(x * B);
        cnt[b < B ? b : B - 1]++;
    }
    double pe2[B], pt[B];
    for (int b = 0; b < B; b++) {
        pe2[b] = (double)cnt[b] / ns;
        pt[b] = 2 / M_PI * (asin(sqrt((b + 1.0) / B)) - asin(sqrt((double)b / B)));
    }
    double Dh = kl_nats(pe2, pt, B), Dexp = (B - 1) / (2.0 * ns);
    printf("KL(empirical || invariant density), 64 bins, 2^20 samples = %.2e nats "
           "(pure sampling noise predicts (B-1)/2n = %.2e)\n", Dh, Dexp);
    check("orbit histogram matches 1/(pi sqrt(x(1-x))) at the sampling-noise level",
          Dh < 5 * Dexp);
}

/* ===========================================================================
 * §10  ISING: detailed balance, exact enumeration, Onsager, slowing down
 * ===========================================================================
 */
typedef struct {
    int L;
    int *s;
    double T;
    double w[17];          /* Metropolis acceptance exp(-dE/T), index dE + 8 */
    int *stack;
    unsigned char *mark;
} Ising;

static Ising *ising_new(int L, double T)
{
    Ising *m = xcalloc(1, sizeof *m);
    m->L = L;
    m->s = xcalloc((size_t)L * L, sizeof *m->s);
    m->stack = xcalloc((size_t)L * L, sizeof *m->stack);
    m->mark = xcalloc((size_t)L * L, 1);
    for (int i = 0; i < L * L; i++) m->s[i] = 1;
    m->T = T;
    for (int dE = -8; dE <= 8; dE++) m->w[dE + 8] = exp(-dE / T);
    return m;
}
static void ising_free(Ising *m) { free(m->s); free(m->stack); free(m->mark); free(m); }

static int ising_nbsum(const Ising *m, int i)
{
    int L = m->L, r = i / L, c = i % L;
    return m->s[((r + 1) % L) * L + c] + m->s[((r + L - 1) % L) * L + c]
         + m->s[r * L + (c + 1) % L] + m->s[r * L + (c + L - 1) % L];
}

static double ising_absM(const Ising *m)
{
    long M = 0;
    for (int i = 0; i < m->L * m->L; i++) M += m->s[i];
    return fabs((double)M) / (m->L * m->L);
}

static double ising_E(const Ising *m)
{
    int L = m->L;
    long E = 0;
    for (int r = 0; r < L; r++)
        for (int c = 0; c < L; c++)
            E -= m->s[r * L + c] * (m->s[((r + 1) % L) * L + c] + m->s[r * L + (c + 1) % L]);
    return (double)E;
}

typedef struct Sampler Sampler;
struct Sampler {
    const char *name;
    void (*sweep)(const Sampler *, Ising *);
};

static void metropolis_sweep(const Sampler *self, Ising *m)
{
    (void)self;
    int N = m->L * m->L;
    for (int k = 0; k < N; k++) {
        int i = (int)(rng_uniform() * N);
        int dE = 2 * m->s[i] * ising_nbsum(m, i);
        if (dE <= 0 || rng_uniform() < m->w[dE + 8]) m->s[i] = -m->s[i];
    }
}

/* Wolff: grow a cluster with bond probability 1 - exp(-2/T), flip it.
 * One "sweep" = clusters until >= N spins have been flipped. */
static void wolff_sweep(const Sampler *self, Ising *m)
{
    (void)self;
    int L = m->L, N = L * L, flipped = 0;
    double padd = 1 - exp(-2.0 / m->T);
    while (flipped < N) {
        int seed = (int)(rng_uniform() * N), sp = 0, s0 = m->s[seed];
        memset(m->mark, 0, (size_t)N);
        m->stack[sp++] = seed;
        m->mark[seed] = 1;
        while (sp) {
            int i = m->stack[--sp], r = i / L, c = i % L;
            m->s[i] = -s0;
            flipped++;
            int nb[4] = { ((r + 1) % L) * L + c, ((r + L - 1) % L) * L + c,
                          r * L + (c + 1) % L, r * L + (c + L - 1) % L };
            for (int k = 0; k < 4; k++) {
                int j = nb[k];
                if (!m->mark[j] && m->s[j] == s0 && rng_uniform() < padd) {
                    m->mark[j] = 1;
                    m->stack[sp++] = j;
                }
            }
        }
    }
}

static const Sampler METROPOLIS = { "Metropolis", metropolis_sweep };
static const Sampler WOLFF = { "Wolff", wolff_sweep };

/* Integrated autocorrelation time with Sokal's self-consistent window. */
static double tau_int(const double *x, long n)
{
    double mean = 0, c0 = 0;
    for (long i = 0; i < n; i++) mean += x[i];
    mean /= n;
    for (long i = 0; i < n; i++) c0 += (x[i] - mean) * (x[i] - mean);
    c0 /= n;
    double tau = 0.5;
    for (long t = 1; t < n / 2; t++) {
        double ct = 0;
        for (long i = 0; i + t < n; i++) ct += (x[i] - mean) * (x[i + t] - mean);
        tau += ct / (n - t) / c0;
        if (t >= 6 * tau) break;
    }
    return tau;
}

typedef double (*accept_fn)(int dE, double T);
static double acc_metropolis(int dE, double T) { return dE <= 0 ? 1.0 : exp(-dE / T); }
static double acc_glauber(int dE, double T) { return 1.0 / (1.0 + exp(dE / T)); }

static int lattice_energy_bits(unsigned st, int L)
{
    int E = 0;
    for (int r = 0; r < L; r++)
        for (int c = 0; c < L; c++) {
            int s = (st >> (r * L + c)) & 1 ? 1 : -1;
            int sd = (st >> (((r + 1) % L) * L + c)) & 1 ? 1 : -1;
            int sr = (st >> (r * L + (c + 1) % L)) & 1 ? 1 : -1;
            E -= s * (sd + sr);
        }
    return E;
}

static void ex10_ising(void)
{
    /* --- exact transition matrices on the 3x3 torus (512 states) --- */
    enum { L3 = 3, N3 = 9, NS = 1 << N3 };
    const double T = 2.0;
    static int E3[NS];
    static double pi3[NS];
    double Z = 0;
    for (unsigned st = 0; st < NS; st++) { E3[st] = lattice_energy_bits(st, L3); Z += exp(-E3[st] / T); }
    for (unsigned st = 0; st < NS; st++) pi3[st] = exp(-E3[st] / T) / Z;

    const accept_fn rules[2] = { acc_metropolis, acc_glauber };
    const char *rname[2] = { "Metropolis", "Glauber (heat bath)" };
    for (int rr = 0; rr < 2; rr++) {
        double db = 0, stat = 0;
        for (unsigned j = 0; j < NS; j++) {
            double inflow = 0, stay = 1;
            for (int k = 0; k < N3; k++) {
                unsigned i = j ^ (1u << k);
                double Pij = rules[rr](E3[j] - E3[i], T) / N3;   /* i -> j */
                double Pji = rules[rr](E3[i] - E3[j], T) / N3;   /* j -> i */
                db = fmax(db, fabs(pi3[i] * Pij - pi3[j] * Pji));
                inflow += pi3[i] * Pij;
                stay -= Pji;
            }
            stat = fmax(stat, fabs(inflow + pi3[j] * stay - pi3[j]));
        }
        printf("3x3 torus, random-site %s: max |pi_i P_ij - pi_j P_ji| = %.1e, "
               "max |(pi P)_j - pi_j| = %.1e\n", rname[rr], db, stat);
        check(rr == 0 ? "Metropolis satisfies detailed balance exactly"
                      : "Glauber satisfies detailed balance exactly", db < 1e-17 && stat < 1e-16);
    }

    /* Sequential-sweep Metropolis: product of 9 single-site kernels. */
    double *S = xcalloc((size_t)NS * NS, sizeof *S), *S2 = xcalloc((size_t)NS * NS, sizeof *S2);
    for (unsigned i = 0; i < NS; i++) S[i * NS + i] = 1;
    for (int k = 0; k < N3; k++) {
        for (unsigned i = 0; i < NS; i++)
            for (unsigned j = 0; j < NS; j++) {
                unsigned jf = j ^ (1u << k);
                double a_from_jf = acc_metropolis(E3[j] - E3[jf], T);   /* jf -> j */
                double a_from_j = acc_metropolis(E3[jf] - E3[j], T);    /* j -> jf */
                S2[i * NS + j] = S[i * NS + j] * (1 - a_from_j) + S[i * NS + jf] * a_from_jf;
            }
        double *t = S; S = S2; S2 = t;
    }
    double gb = 0, dbv = 0;
    for (unsigned j = 0; j < NS; j++) {
        double in = 0;
        for (unsigned i = 0; i < NS; i++) {
            in += pi3[i] * S[i * NS + j];
            dbv = fmax(dbv, fabs(pi3[i] * S[i * NS + j] - pi3[j] * S[j * NS + i]));
        }
        gb = fmax(gb, fabs(in - pi3[j]));
    }
    printf("sequential sweep (9 sites in order): global balance error %.1e, "
           "detailed-balance violation %.1e\n", gb, dbv);
    check("sequential sweep preserves pi (global balance)", gb < 1e-15);
    check("... but violates detailed balance", dbv > 1e-4);
    free(S); free(S2);

    /* --- exact 4x4 enumeration: the finite-size specific-heat peak --- */
    enum { L4 = 4, N4 = 16 };
    static double g[33];       /* density of states, index (E + 32) / 2 */
    memset(g, 0, sizeof g);
    for (unsigned st = 0; st < (1u << N4); st++) g[(lattice_energy_bits(st, L4) + 32) / 2] += 1;
    double Tpk = 0, Cpk = 0, E25 = 0;
    for (int it = 0; it <= 20000; it++) {
        double Tt = 1.5 + it * 1e-4, Zt = 0, e1 = 0, e2 = 0;
        for (int b = 0; b < 33; b++) {
            if (!g[b]) continue;
            double En = 2.0 * b - 32, wgt = g[b] * exp(-(En + 32) / Tt);
            Zt += wgt; e1 += wgt * En; e2 += wgt * En * En;
        }
        e1 /= Zt; e2 /= Zt;
        double C = (e2 - e1 * e1) / (Tt * Tt) / N4;
        if (C > Cpk) { Cpk = C; Tpk = Tt; }
        if (it == 10000) E25 = e1 / N4;
    }
    printf("exact 4x4 torus (65536 states): C peak %.4f at T = %.4f; <E>/N at T = 2.5: %.6f\n",
           Cpk, Tpk, E25);
    rng_seed(2024);
    Ising *m4 = ising_new(4, 2.5);
    double se = 0;
    long nmeas = 1000000;
    for (int i = 0; i < 2000; i++) METROPOLIS.sweep(&METROPOLIS, m4);
    for (long i = 0; i < nmeas; i++) { METROPOLIS.sweep(&METROPOLIS, m4); se += ising_E(m4); }
    printf("Metropolis 4x4 at T = 2.5, 1e6 sweeps: <E>/N = %.6f\n", se / nmeas / 16);
    check_close("Metropolis reproduces the exact 4x4 energy", se / nmeas / 16, E25, 5e-3);
    ising_free(m4);

    /* --- Onsager: Tc from sinh(2/Tc) = 1, spontaneous magnetization --- */
    double Tc = 2.0 / log(1.0 + sqrt(2.0));
    printf("Onsager: Tc = %.10f, sinh(2/Tc) = %.15f\n", Tc, sinh(2.0 / Tc));
    double Tm = 2.0, M_ons = pow(1.0 - pow(sinh(2.0 / Tm), -4), 0.125);
    Ising *m32 = ising_new(32, Tm);
    double sm = 0;
    for (int i = 0; i < 1000; i++) METROPOLIS.sweep(&METROPOLIS, m32);
    for (int i = 0; i < 5000; i++) { METROPOLIS.sweep(&METROPOLIS, m32); sm += ising_absM(m32); }
    printf("T = 2.0: <|M|> (32x32 Metropolis) = %.4f, Onsager-Yang (1 - sinh^-4(2/T))^(1/8) = %.4f\n",
           sm / 5000, M_ons);
    check_close("MC magnetization matches Onsager-Yang below Tc", sm / 5000, M_ons, 0.01);
    ising_free(m32);

    /* --- critical slowing down --- */
    printf("integrated autocorrelation time of |M| at Tc (units: sweeps):\n");
    const long nsw = 100000;
    double *series = xcalloc(nsw, sizeof *series);
    double tauM[2], tauW = 0;
    const int Ls[2] = { 8, 16 };
    for (int j = 0; j < 2; j++) {
        Ising *m = ising_new(Ls[j], Tc);
        for (int i = 0; i < 5000; i++) METROPOLIS.sweep(&METROPOLIS, m);
        for (long i = 0; i < nsw; i++) { METROPOLIS.sweep(&METROPOLIS, m); series[i] = ising_absM(m); }
        tauM[j] = tau_int(series, nsw);
        printf("  %-10s L = %2d: tau = %.1f\n", METROPOLIS.name, Ls[j], tauM[j]);
        ising_free(m);
    }
    {
        Ising *m = ising_new(16, Tc);
        long nw = 20000;
        for (int i = 0; i < 500; i++) WOLFF.sweep(&WOLFF, m);
        for (long i = 0; i < nw; i++) { WOLFF.sweep(&WOLFF, m); series[i] = ising_absM(m); }
        tauW = tau_int(series, nw);
        printf("  %-10s L = 16: tau = %.2f\n", WOLFF.name, tauW);
        ising_free(m);
    }
    double z = log(tauM[1] / tauM[0]) / log(2.0);
    printf("  Metropolis dynamic exponent estimate z = log2(tau16/tau8) = %.2f (literature ~2.17)\n", z);
    check("Metropolis slows down with L at Tc (z > 1.5)", z > 1.5);
    check("Wolff beats Metropolis by > 5x at L = 16", tauW * 5 < tauM[1]);
    free(series);
}

/* ===========================================================================
 * §11  QUANTUM STATIONARY STATES: FD exactness, Numerov shooting, order
 * ===========================================================================
 */
static double numerov_end(double E, double xmax, int N)
{
    double h = 2 * xmax / N, h2 = h * h / 12.0;
    double x0 = -xmax, x1 = -xmax + h;
    double k0 = 2 * (E - 0.5 * x0 * x0), k1 = 2 * (E - 0.5 * x1 * x1);
    double p0 = 0.0, p1 = 1e-10;
    for (int i = 1; i < N; i++) {
        double x2 = -xmax + (i + 1) * h, k2 = 2 * (E - 0.5 * x2 * x2);
        double p2 = (2 * (1 - 5 * h2 * k1) * p1 - (1 + h2 * k0) * p0) / (1 + h2 * k2);
        p0 = p1; p1 = p2; k0 = k1; k1 = k2;
        if (fabs(p1) > 1e200) { p0 *= 1e-200; p1 *= 1e-200; }
    }
    return p1;
}

static double shoot(int n, double xmax, int N)
{
    double lo = n + 0.1, hi = n + 0.9;
    double flo = numerov_end(lo, xmax, N);
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi), fm = numerov_end(mid, xmax, N);
        if ((fm < 0) == (flo < 0)) { lo = mid; flo = fm; } else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static double fd_ho_level(int n, double L, int npts)
{
    double h = L / (npts + 1);
    double *d = xcalloc((size_t)npts, sizeof *d), *e = xcalloc((size_t)npts, sizeof *e);
    for (int i = 0; i < npts; i++) {
        double x = -L / 2 + (i + 1) * h;
        d[i] = 1 / (h * h) + 0.5 * x * x;
        e[i] = -0.5 / (h * h);
    }
    double E = sturm_eig(d, e, npts, n, 0, 50);
    free(d); free(e);
    return E;
}

static void ex11_stationary(void)
{
    /* Box: the FD eigenvalues are EXACTLY (2/h^2) sin^2(k pi h / 2). */
    int n = 100;
    double h = 1.0 / (n + 1);
    double *H = xcalloc((size_t)n * n, sizeof *H), *eig = xcalloc((size_t)n, sizeof *eig);
    double *V = xcalloc((size_t)n * n, sizeof *V);
    for (int i = 0; i < n; i++) {
        H[i * n + i] = 1 / (h * h);
        if (i + 1 < n) H[i * n + i + 1] = H[(i + 1) * n + i] = -0.5 / (h * h);
    }
    jacobi_eig(H, n, eig, V, NULL, 0);
    double md = 0;
    for (int k = 1; k <= 3; k++) {
        double lat = 2 / (h * h) * pow(sin(k * M_PI * h / 2), 2);
        double cont = k * k * M_PI * M_PI / 2;
        printf("box E_%d: Jacobi %.10f  lattice formula %.10f  continuum %.10f\n",
               k, eig[k - 1], lat, cont);
        md = fmax(md, fabs(eig[k - 1] - lat));
    }
    printf("  leading error -pi^4 h^2 k^4/24 for k = 1: %.6f (actual %.6f)\n",
           -pow(M_PI, 4) * h * h / 24, eig[0] - M_PI * M_PI / 2);
    check("FD box levels equal the lattice dispersion to 1e-9 (all error is O(h^2))", md < 1e-9);
    double ov = 0;
    for (int i = 0; i < n; i++) ov += V[i * n] * sin(M_PI * (i + 1) * h);
    ov = fabs(ov) / sqrt((n + 1) / 2.0);
    check_close("ground-state eigenvector is sin(pi x)", ov, 1.0, 1e-12);
    free(H); free(eig); free(V);

    /* HO: FD (O(h^2)) vs Numerov shooting (O(h^4)). */
    printf("harmonic oscillator E_0..E_3, Numerov shooting on [-7,7]:\n");
    double eN1[4], eN2[4];
    for (int k = 0; k < 4; k++) {
        eN1[k] = shoot(k, 7.0, 140);
        eN2[k] = shoot(k, 7.0, 280);
        printf("  E_%d: h=0.1 %.12f   h=0.05 %.12f   errors %.2e %.2e\n",
               k, eN1[k], eN2[k], fabs(eN1[k] - k - 0.5), fabs(eN2[k] - k - 0.5));
    }
    double pN = log2(fabs(eN1[3] - 3.5) / fabs(eN2[3] - 3.5));
    double f1 = fd_ho_level(3, 16.0, 159), f2 = fd_ho_level(3, 16.0, 319);
    double pF = log2(fabs(f1 - 3.5) / fabs(f2 - 3.5));
    printf("  FD (Sturm bisection) E_3: h=0.1 %.8f  h=0.05 %.8f   order %.2f\n", f1, f2, pF);
    printf("  Numerov E_3 order %.2f\n", pN);
    check_close("FD Hamiltonian converges at O(h^2)", pF, 2.0, 0.05);
    check_close("Numerov shooting converges at O(h^4)", pN, 4.0, 0.1);
    check("Numerov E_0 at h = 0.05 accurate to 3e-8", fabs(eN2[0] - 0.5) < 3e-8);
}

/* ===========================================================================
 * §12  QUANTUM DYNAMICS: CN and split-operator behind one interface;
 *      unitarity, time order, and transmission vs the analytic T(E)
 * ===========================================================================
 */
typedef struct Propagator Propagator;
struct Propagator {
    const char *name;
    int n;
    double h, dt;
    void (*step)(Propagator *self, double complex *psi);
    void (*destroy)(Propagator *self);
    double complex *a, *b, *c, *d;      /* implementation buffers */
};

/* --- Crank-Nicolson, FD Laplacian, Dirichlet walls --- */
static void cn_step(Propagator *P, double complex *psi)
{
    int n = P->n;
    double complex off = I * P->dt / 2.0 * (-0.5 / (P->h * P->h));
    double complex *ad = P->a, *bd = P->b, *cp = P->c, *rhs = P->d;
    for (int i = 0; i < n; i++) {
        rhs[i] = bd[i] * psi[i];
        if (i > 0) rhs[i] -= off * psi[i - 1];
        if (i + 1 < n) rhs[i] -= off * psi[i + 1];
    }
    cp[0] = off / ad[0];
    rhs[0] /= ad[0];
    for (int i = 1; i < n; i++) {
        double complex m = ad[i] - off * cp[i - 1];
        cp[i] = off / m;
        rhs[i] = (rhs[i] - off * rhs[i - 1]) / m;
    }
    psi[n - 1] = rhs[n - 1];
    for (int i = n - 2; i >= 0; i--) psi[i] = rhs[i] - cp[i] * psi[i + 1];
}

static void prop_free(Propagator *P) { free(P->a); free(P->b); free(P->c); free(P->d); free(P); }

static Propagator *cn_new(int n, double h, double dt, const double *V)
{
    Propagator *P = xcalloc(1, sizeof *P);
    *P = (Propagator){ "Crank-Nicolson", n, h, dt, cn_step, prop_free, NULL, NULL, NULL, NULL };
    P->a = xcalloc((size_t)n, sizeof *P->a); P->b = xcalloc((size_t)n, sizeof *P->b);
    P->c = xcalloc((size_t)n, sizeof *P->c); P->d = xcalloc((size_t)n, sizeof *P->d);
    for (int i = 0; i < n; i++) {
        double Hd = 1 / (h * h) + V[i];
        P->a[i] = 1.0 + I * dt / 2 * Hd;
        P->b[i] = 1.0 - I * dt / 2 * Hd;
    }
    return P;
}

/* --- radix-2 FFT with a precomputed twiddle table --- */
static void fft(double complex *x, int n, const double complex *tw, int inverse)
{
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { double complex t = x[i]; x[i] = x[j]; x[j] = t; }
    }
    for (int len = 2; len <= n; len <<= 1) {
        int stride = n / len;
        for (int i = 0; i < n; i += len)
            for (int k = 0; k < len / 2; k++) {
                double complex w = inverse ? conj(tw[k * stride]) : tw[k * stride];
                double complex u = x[i + k], v = x[i + k + len / 2] * w;
                x[i + k] = u + v;
                x[i + k + len / 2] = u - v;
            }
    }
    if (inverse) for (int i = 0; i < n; i++) x[i] /= n;
}

/* --- Strang split-operator, spectral kinetic energy, periodic box --- */
static void split_step(Propagator *P, double complex *psi)
{
    int n = P->n;
    for (int i = 0; i < n; i++) psi[i] *= P->a[i];      /* exp(-i V dt/2)   */
    fft(psi, n, P->c, 0);
    for (int i = 0; i < n; i++) psi[i] *= P->b[i];      /* exp(-i k^2 dt/2) */
    fft(psi, n, P->c, 1);
    for (int i = 0; i < n; i++) psi[i] *= P->a[i];
}

static Propagator *split_new(int n, double h, double dt, const double *V)
{
    Propagator *P = xcalloc(1, sizeof *P);
    *P = (Propagator){ "split-operator", n, h, dt, split_step, prop_free, NULL, NULL, NULL, NULL };
    P->a = xcalloc((size_t)n, sizeof *P->a); P->b = xcalloc((size_t)n, sizeof *P->b);
    P->c = xcalloc((size_t)n, sizeof *P->c); P->d = NULL;
    double L = n * h;
    for (int i = 0; i < n; i++) {
        P->a[i] = cexp(-I * V[i] * dt / 2);
        int m = i < n / 2 ? i : i - n;
        double k = 2 * M_PI * m / L;
        P->b[i] = cexp(-I * k * k / 2 * dt);
        P->c[i] = cexp(-2 * M_PI * I * i / n);
    }
    return P;
}

static double norm2(const double complex *psi, int n, double h)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += creal(psi[i] * conj(psi[i]));
    return s * h;
}

/* Continuum rectangular barrier, hbar = m = 1. */
static double T_barrier(double E, double V0, double w)
{
    if (fabs(E - V0) < 1e-12) return 1.0 / (1.0 + V0 * w * w / 2);
    if (E < V0) {
        double k = sqrt(2 * (V0 - E));
        return 1.0 / (1.0 + V0 * V0 * pow(sinh(k * w), 2) / (4 * E * (V0 - E)));
    }
    double q = sqrt(2 * (E - V0));
    return 1.0 / (1.0 + V0 * V0 * pow(sin(q * w), 2) / (4 * E * (E - V0)));
}

/* Exact transmission of the FD lattice Hamiltonian (hopping -1/(2h^2)),
 * by transfer from the transmitted side. Same group velocity both sides. */
static double T_lattice(const double *V, int n, double h, double k)
{
    double E = (1 - cos(k * h)) / (h * h), th = k * h;
    int lo = -1, hi = -1;
    for (int i = 0; i < n; i++) if (V[i] != 0) { if (lo < 0) lo = i; hi = i; }
    int a = lo - 2, b = hi + 2;
    double complex pn = cexp(I * th * (b + 1)), pc = cexp(I * th * b);   /* psi_{b+1}, psi_b */
    for (int j = b; j > a; j--) {
        double complex pm = 2.0 * pc - pn + 2 * h * h * (V[j] - E) * pc;   /* psi_{j-1} */
        pn = pc; pc = pm;
    }
    /* now pc = psi_a, pn = psi_{a+1}: decompose A e^{i th j} + B e^{-i th j} */
    double complex A = (pn - pc * cexp(-I * th)) / (cexp(I * th * a) * 2.0 * I * sin(th));
    return 1.0 / creal(A * conj(A));
}

static void ex12_dynamics(void)
{
    /* --- unitarity and time order on the harmonic oscillator --- */
    const int n = 256;
    const double L = 20.0, h = L / n;
    double *V = xcalloc((size_t)n, sizeof *V);
    for (int i = 0; i < n; i++) { double x = -L / 2 + (i + 0.5) * h; V[i] = 0.5 * x * x; }
    double complex *psi0 = xcalloc((size_t)n, sizeof *psi0), *psi = xcalloc((size_t)n, sizeof *psi);
    double complex *ref = xcalloc((size_t)n, sizeof *ref);
    for (int i = 0; i < n; i++) {
        double x = -L / 2 + (i + 0.5) * h;
        psi0[i] = pow(M_PI, -0.25) * exp(-0.5 * (x - 2) * (x - 2));
    }
    Propagator *(*makers[2])(int, double, double, const double *) = { cn_new, split_new };
    printf("coherent state in V = x^2/2, t = 1: error vs dt (reference: same method, dt/64)\n");
    for (int m = 0; m < 2; m++) {
        double err[3];
        memcpy(ref, psi0, (size_t)n * sizeof *ref);
        Propagator *R = makers[m](n, h, 0.1 / 64, V);
        for (int s = 0; s < 640; s++) R->step(R, ref);
        R->destroy(R);
        for (int j = 0; j < 3; j++) {
            double dt = 0.1 / (1 << j);
            memcpy(psi, psi0, (size_t)n * sizeof *psi);
            Propagator *P = makers[m](n, h, dt, V);
            for (int s = 0; s < (10 << j); s++) P->step(P, psi);
            double e = 0;
            for (int i = 0; i < n; i++) e += creal((psi[i] - ref[i]) * conj(psi[i] - ref[i]));
            err[j] = sqrt(e * h);
            if (j == 0) {
                double xm = 0;
                for (int i = 0; i < n; i++) xm += (-L / 2 + (i + 0.5) * h) * creal(psi[i] * conj(psi[i])) * h;
                printf("  %-15s <x>(t=1) at dt=0.1: %.6f (exact 2 cos 1 = %.6f)\n", P->name, xm, 2 * cos(1.0));
            }
            P->destroy(P);
        }
        double p = log2(err[1] / err[2]);
        printf("  %-15s errors %.2e %.2e %.2e   order %.2f\n", m ? "split-operator" : "Crank-Nicolson",
               err[0], err[1], err[2], p);
        check_close(m ? "Strang splitting is second order in dt" : "Crank-Nicolson is second order in dt",
                    p, 2.0, 0.05);
    }

    /* unitarity over 20000 steps */
    for (int m = 0; m < 2; m++) {
        memcpy(psi, psi0, (size_t)n * sizeof *psi);
        Propagator *P = makers[m](n, h, 0.01, V);
        double n0 = norm2(psi, n, h);
        for (int s = 0; s < 20000; s++) P->step(P, psi);
        double dn = fabs(norm2(psi, n, h) - n0);
        printf("  %-15s |norm drift| after 20000 steps: %.1e\n", P->name, dn);
        check(m ? "split-operator is unitary to roundoff" : "Crank-Nicolson is unitary to roundoff",
              dn < 1e-12);
        P->destroy(P);
    }
    free(V); free(psi0); free(psi); free(ref);

    /* --- main.c's tunneling experiment, reproduced exactly --- */
    {
        const int nn = 800;
        const double LL = 80.0, hh = LL / nn, dt = 0.005;
        const double x0 = -15.0, k0 = 2.0, sigma = 2.0, V0 = 2.0;
        double *VV = xcalloc((size_t)nn, sizeof *VV);
        double complex *ps = xcalloc((size_t)nn, sizeof *ps);
        int nbar = 0;
        double nrm = 0;
        for (int i = 0; i < nn; i++) {
            double x = -LL / 2 + i * hh;
            VV[i] = (x >= 0.0 && x <= 1.0) ? V0 : 0.0;
            nbar += VV[i] != 0;
            double gg = exp(-(x - x0) * (x - x0) / (4 * sigma * sigma));
            ps[i] = gg * cexp(I * k0 * x);
            nrm += gg * gg * hh;
        }
        for (int i = 0; i < nn; i++) ps[i] /= sqrt(nrm);
        Propagator *P = cn_new(nn, hh, dt, VV);
        for (int s = 0; s < 4000; s++) P->step(P, ps);
        P->destroy(P);
        double Tcn = 0;
        for (int i = 0; i < nn; i++) if (-LL / 2 + i * hh > 1.0) Tcn += creal(ps[i] * conj(ps[i])) * hh;

        /* averages over the packet's momentum density exp(-2 sigma^2 (k-k0)^2) */
        double wsum = 0, Tw1 = 0, Tw11 = 0, Tlat = 0;
        for (int j = 1; j <= 4000; j++) {
            double k = j * 1e-3, wk = exp(-2 * sigma * sigma * (k - k0) * (k - k0));
            wsum += wk;
            Tw1 += wk * T_barrier(k * k / 2, V0, 1.0);
            Tw11 += wk * T_barrier(k * k / 2, V0, nbar * hh);
            Tlat += wk * T_lattice(VV, nn, hh, k);
        }
        Tw1 /= wsum; Tw11 /= wsum; Tlat /= wsum;
        printf("main.c tunneling setup: barrier occupies %d grid points (width %.1f on the lattice)\n",
               nbar, nbar * hh);
        printf("  plane wave at E = V0, w = 1:               T = %.4f\n", T_barrier(V0, V0, 1.0));
        printf("  packet-averaged continuum T, w = 1.0:      %.4f\n", Tw1);
        printf("  packet-averaged continuum T, w = 1.1:      %.4f\n", Tw11);
        printf("  packet-averaged exact LATTICE T:           %.4f\n", Tlat);
        printf("  lattice T at k0 alone:                     %.4f\n", T_lattice(VV, nn, hh, k0));
        printf("  Crank-Nicolson simulation (as in main.c):  %.4f\n", Tcn);
        check("energy spread RAISES T above 0.5 for w = 1 (not the cause of 0.457)", Tw1 > 0.5);
        check_close("CN transmission = packet-averaged lattice T", Tcn, Tlat, 1e-5);
        free(VV); free(ps);
    }

    /* --- split-operator, width exactly 1: energy-resolved T(k) from ONE run --- */
    {
        const int nn = 2048;
        const double hh = 0.1, LL = nn * hh, dt = 0.01, V0 = 2.0;
        double *VV = xcalloc((size_t)nn, sizeof *VV);
        double complex *ps = xcalloc((size_t)nn, sizeof *ps), *ph0 = xcalloc((size_t)nn, sizeof *ph0);
        double nrm = 0;
        for (int i = 0; i < nn; i++) {
            double x = -LL / 2 + (i + 0.5) * hh;
            VV[i] = (x > 0 && x < 1) ? V0 : 0.0;
            ps[i] = exp(-(x + 30) * (x + 30) / 16) * cexp(2.0 * I * x);
            nrm += creal(ps[i] * conj(ps[i])) * hh;
        }
        for (int i = 0; i < nn; i++) ps[i] /= sqrt(nrm);
        Propagator *P = split_new(nn, hh, dt, VV);
        memcpy(ph0, ps, (size_t)nn * sizeof *ps);
        fft(ph0, nn, P->c, 0);
        for (int s = 0; s < 3500; s++) P->step(P, ps);
        double Tsim = 0, Tavg = 0, wsum = 0, maxdev = 0;
        for (int i = 0; i < nn; i++) {
            double x = -LL / 2 + (i + 0.5) * hh;
            if (x > 1) Tsim += creal(ps[i] * conj(ps[i])) * hh; else ps[i] = 0;
        }
        fft(ps, nn, P->c, 0);
        printf("split-operator, N = 2048, h = 0.1, barrier width exactly 1, t = 35:\n");
        printf("     k      T from spectrum   analytic T(k^2/2)\n");
        for (int i = 0; i < nn; i++) {
            int m = i < nn / 2 ? i : i - nn;
            double k = 2 * M_PI * m / LL, w0 = creal(ph0[i] * conj(ph0[i]));
            wsum += w0;
            if (k <= 0) continue;
            Tavg += w0 * T_barrier(k * k / 2, V0, 1.0);
            if (k > 1.6 && k < 2.4) {
                double Tk = creal(ps[i] * conj(ps[i])) / w0, Ta = T_barrier(k * k / 2, V0, 1.0);
                maxdev = fmax(maxdev, fabs(Tk - Ta));
                if (m % 5 == 0) printf("  %.4f     %.4f           %.4f\n", k, Tk, Ta);
            }
        }
        Tavg /= wsum;
        printf("  total transmitted %.4f vs packet-averaged analytic %.4f; max |T(k) dev| on [1.6, 2.4] = %.4f\n",
               Tsim, Tavg, maxdev);
        check_close("split-operator T matches the analytic packet average", Tsim, Tavg, 5e-3);
        check("one wave-packet run resolves T(E) to 0.01 across the band", maxdev < 0.01);
        P->destroy(P);
        free(VV); free(ps); free(ph0);
    }
}

/* ===========================================================================
 * MAIN
 * ===========================================================================
 */
int main(void)
{
    printf("theory_examples — worked examples for THEORY.md (all self-checking)\n");
    section("1. Floating point: optimal step, summation, variance");
    ex1_floating_point();
    section("2. Linear algebra: conditioning, iterations, Jacobi, Sturm");
    ex2_linear_algebra();
    section("3. Integrators: order, symplecticity, shadow Hamiltonian");
    ex3_integrators();
    section("4. Normal modes and dispersion");
    ex4_normal_modes();
    section("5. Pendulum: AGM, spectral quadrature, asymptotics");
    ex5_pendulum();
    section("6. Coupled nonlinear: LV as Hamiltonian, Van der Pol");
    ex6_coupled();
    section("7. Logistic map: Feigenbaum constants, Lyapunov");
    ex7_logistic();
    section("8. Lorenz: the Lyapunov spectrum");
    ex8_lorenz();
    section("9. Information: KL, free energy, entropy rate");
    ex9_information();
    section("10. Ising: balance, exact enumeration, Onsager, slowing down");
    ex10_ising();
    section("11. Quantum stationary: FD exactness, Numerov shooting");
    ex11_stationary();
    section("12. Quantum dynamics: CN vs split-operator, T(E)");
    ex12_dynamics();

    printf("\n=============================================\n");
    printf(" theory scorecard: %d / %d checks passed\n", g_pass, g_total);
    printf("=============================================\n");
    return g_pass == g_total ? 0 : 1;
}
