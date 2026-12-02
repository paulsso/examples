/* ============================================================================
 * ch11.c - worked examples of Chapter 11, "Quantum Stationary States".
 *
 * Every number quoted in book/11-quantum-stationary.md is printed here and
 * checked against an independent value: a closed-form lattice spectrum, the
 * exact continuum levels, a second method, or a known constant.
 *
 * Units: hbar = m = 1 throughout, so -psi''/2 + V psi = E psi.
 *
 * The course's Jacobi eigenvalue routine is reused from main.c.
 * ========================================================================== */
#define main course_main
#include "../../main.c"
#undef main

#include "book_check.h"

/* ---------------------------------------------------------------------------
 * Potentials behind one interface: V(x; parameters).
 * ------------------------------------------------------------------------- */
typedef double (*Potential)(double x, const double *par);

static double V_harmonic(double x, const double *par)
{
    (void)par;
    return 0.5 * x * x;
}

/* V = x^2/2 + lambda x^4, par[0] = lambda. */
static double V_quartic(double x, const double *par)
{
    return 0.5 * x * x + par[0] * x * x * x * x;
}

/* Double well V = (x^2 - a^2)^2 / (2 a^2), par[0] = a: minima at +-a with
 * curvature V'' = 4 (omega = 2), barrier height a^2/2 at x = 0. */
static double V_double(double x, const double *par)
{
    double a = par[0], u = x * x - a * a;
    return u * u / (2 * a * a);
}

/* ---------------------------------------------------------------------------
 * Finite-difference Hamiltonian H = -D2/2 + V on n interior points of
 * (x0, x0 + L) with Dirichlet walls: diag d, off-diagonal e (constant).
 * ------------------------------------------------------------------------- */
static void fd_tridiag(Potential V, const double *par, double x0, double L, int n,
                       double *d, double *e)
{
    double h = L / (n + 1);
    for (int i = 0; i < n; i++) {
        double x = x0 + (i + 1) * h;
        d[i] = 1.0 / (h * h) + V(x, par);
        e[i] = -0.5 / (h * h);
    }
}

static double *fd_dense(Potential V, const double *par, double x0, double L, int n)
{
    double *d = malloc((size_t)n * sizeof *d), *e = malloc((size_t)n * sizeof *e);
    double *H = calloc((size_t)n * n, sizeof *H);
    fd_tridiag(V, par, x0, L, n, d, e);
    for (int i = 0; i < n; i++) {
        H[i * n + i] = d[i];
        if (i + 1 < n) H[i * n + i + 1] = H[(i + 1) * n + i] = e[i];
    }
    free(d); free(e);
    return H;
}

static double V_zero(double x, const double *par) { (void)x; (void)par; return 0.0; }

/* Sturm count: number of eigenvalues below E of the symmetric tridiagonal
 * matrix (diag d, off-diagonal e). The pivots of the LDL^T factorization
 * of H - E I; Sylvester's law of inertia says #negative pivots = #levels < E. */
static int sturm_count(const double *d, const double *e, int n, double E)
{
    int cnt = 0;
    double q = d[0] - E;
    if (q < 0) cnt++;
    for (int i = 1; i < n; i++) {
        if (q == 0) q = 1e-300;
        q = d[i] - E - e[i - 1] * e[i - 1] / q;
        if (q < 0) cnt++;
    }
    return cnt;
}

/* Level k (k = 0, 1, ...) by bisection on the Sturm count. */
static double sturm_level(const double *d, const double *e, int n, int k, double lo, double hi)
{
    for (int it = 0; it < 200 && hi - lo > 1e-15 * fmax(1.0, fabs(hi)); it++) {
        double mid = 0.5 * (lo + hi);
        if (sturm_count(d, e, n, mid) > k) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

static double fd_level(Potential V, const double *par, double x0, double L, int n, int k)
{
    double *d = malloc((size_t)n * sizeof *d), *e = malloc((size_t)n * sizeof *e);
    fd_tridiag(V, par, x0, L, n, d, e);
    double E = sturm_level(d, e, n, k, -10.0, 1e6);
    free(d); free(e);
    return E;
}

/* Cyclic Jacobi with eigenvectors (columns of Q), sorted ascending. The
 * course's jacobi_eigenvalues() returns eigenvalues only. */
static void jacobi_vectors(double *A, int n, double *eig, double *Q)
{
    for (int i = 0; i < n * n; i++) Q[i] = 0.0;
    for (int i = 0; i < n; i++) Q[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 100; sweep++) {
        double off = 0.0, diag = 0.0;
        for (int p = 0; p < n; p++) {
            diag += A[p * n + p] * A[p * n + p];
            for (int q = p + 1; q < n; q++) off += A[p * n + q] * A[p * n + q];
        }
        if (off <= 1e-30 * diag) break;
        for (int p = 0; p < n; p++)
            for (int q = p + 1; q < n; q++) {
                double apq = A[p * n + q];
                if (fabs(apq) < 1e-300) continue;
                double th = (A[q * n + q] - A[p * n + p]) / (2 * apq);
                double t = (th >= 0 ? 1.0 : -1.0) / (fabs(th) + sqrt(th * th + 1.0));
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
                for (int k = 0; k < n; k++) {
                    double qkp = Q[k * n + p], qkq = Q[k * n + q];
                    Q[k * n + p] = c * qkp - s * qkq;
                    Q[k * n + q] = s * qkp + c * qkq;
                }
            }
    }
    for (int i = 0; i < n; i++) eig[i] = A[i * n + i];
    for (int i = 0; i < n; i++) {          /* selection sort, columns follow */
        int m = i;
        for (int j = i + 1; j < n; j++) if (eig[j] < eig[m]) m = j;
        if (m != i) {
            double t = eig[i]; eig[i] = eig[m]; eig[m] = t;
            for (int k = 0; k < n; k++) {
                double u = Q[k * n + i]; Q[k * n + i] = Q[k * n + m]; Q[k * n + m] = u;
            }
        }
    }
}

/* ---------------------------------------------------------------------------
 * Numerov shooting for psi'' = -k(x) psi, k = 2(E - V), on [a, b] with N
 * steps (h = (b - a)/N), psi(a) = 0, psi(a + h) = 1e-10. Returns psi(b) and,
 * through *nodes, the number of sign changes of psi on (a, b].
 * ------------------------------------------------------------------------- */
static double numerov_shoot(Potential V, const double *par, double E,
                            double a, double b, int N, int *nodes)
{
    double h = (b - a) / N, h2 = h * h / 12.0;
    double x0 = a, x1 = a + h;
    double k0 = 2 * (E - V(x0, par)), k1 = 2 * (E - V(x1, par));
    double p0 = 0.0, p1 = 1e-10;
    int cnt = 0;
    for (int i = 1; i < N; i++) {
        double x2 = a + (i + 1) * h, k2 = 2 * (E - V(x2, par));
        double p2 = (2 * (1 - 5 * h2 * k1) * p1 - (1 + h2 * k0) * p0) / (1 + h2 * k2);
        if ((p2 < 0) != (p1 < 0)) cnt++;                          /* a node */
        p0 = p1; p1 = p2; k0 = k1; k1 = k2;
        if (fabs(p1) > 1e200) { p0 *= 1e-200; p1 *= 1e-200; }   /* rescaling guard */
    }
    if (nodes) *nodes = cnt;
    return p1;
}

/* Level n by bisection on the SIGN of psi(b), inside a bracket [lo, hi]
 * that contains exactly one level (as the course's shoot()). */
static double shoot_sign(Potential V, const double *par, double lo, double hi,
                         double a, double b, int N)
{
    double flo = numerov_shoot(V, par, lo, a, b, N, NULL);
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi), fm = numerov_shoot(V, par, mid, a, b, N, NULL);
        if ((fm < 0) == (flo < 0)) { lo = mid; flo = fm; } else hi = mid;
    }
    return 0.5 * (lo + hi);
}

/* Number of levels below E, from the nodes of the shooting solution (Sturm
 * oscillation theorem). A sign change on the last step counts too: it is
 * the node that is about to enter the interval as E grows. */
static int node_count(Potential V, const double *par, double E, double a, double b, int N)
{
    int nodes;
    numerov_shoot(V, par, E, a, b, N, &nodes);
    return nodes;
}

/* Level n with no bracket: bisection on the node count in [lo, hi]. */
static double shoot_nodes(Potential V, const double *par, int n, double lo, double hi,
                          double a, double b, int N)
{
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi);
        if (node_count(V, par, mid, a, b, N) > n) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

/* Sinc DVR (Colbert-Miller) Hamiltonian on x_i = i h, |i| <= M. */
static void dvr_levels(Potential V, const double *par, double h, int M, double *eig4)
{
    int n = 2 * M + 1;
    double *H = calloc((size_t)n * n, sizeof *H), *ev = malloc((size_t)n * sizeof *ev);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            int d = i - j;
            double t = d == 0 ? M_PI * M_PI / (6 * h * h)
                              : ((d % 2) ? -1.0 : 1.0) / (h * h * d * d);
            H[i * n + j] = t + (i == j ? V((i - M) * h, par) : 0.0);
        }
    jacobi_eigenvalues(H, n, ev);
    for (int k = 0; k < 4; k++) eig4[k] = ev[k];
    free(H); free(ev);
}

/* FEM (linear elements) box levels: K - lambda M is tridiagonal; Sylvester
 * inertia of (K - 2E M) counts levels below E, exactly like sturm_count. */
static int fem_count(int n, double h, double E)
{
    double *d = malloc((size_t)n * sizeof *d), *e = malloc((size_t)n * sizeof *e);
    double lam = 2 * E;   /* -psi''/2 = E psi  <=>  -psi'' = 2E psi */
    for (int i = 0; i < n; i++) {
        d[i] = 2.0 / h - lam * 4.0 * h / 6.0;
        e[i] = -1.0 / h - lam * h / 6.0;
    }
    int c = sturm_count(d, e, n, 0.0);
    free(d); free(e);
    return c;
}

static double fem_level(int n, double h, int k)
{
    double lo = 0, hi = 1e3;
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi);
        if (fem_count(n, h, mid) > k) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

static int count_sign_changes(const double *v, int n, int stride)
{
    int c = 0;
    for (int i = 1; i < n; i++)
        if ((v[i * stride] < 0) != (v[(i - 1) * stride] < 0)) c++;
    return c;
}

int main(void)
{
    const double pi = M_PI;

    /* ----------------------------------------------------------------- */
    example("11.1", "Natural units for an electron in a 1 nm box");
    {
        const double hbar = 1.054571817e-34, me = 9.1093837015e-31;
        const double eV = 1.602176634e-19, hP = 6.62607015e-34, L = 1e-9;
        double eps = hbar * hbar / (me * L * L) / eV;
        double E1 = pi * pi / 2 * eps;
        double E1_planck = hP * hP / (8 * me * L * L) / eV;
        printf("energy unit hbar^2/(m L^2) = %.4f eV\n", eps);
        printf("E_1 = (pi^2/2) x unit = %.4f eV   h^2/(8 m L^2) = %.4f eV\n", E1, E1_planck);
        CHECK_CLOSE(E1, E1_planck, 1e-9, "pi^2 hbar^2/(2mL^2) = h^2/(8mL^2)");
        CHECK_CLOSE(eps, 0.0762, 1e-3, "energy unit 0.0762 eV");
        CHECK_CLOSE(E1, 0.376, 2e-3, "E_1 = 0.376 eV");
    }

    /* ----------------------------------------------------------------- */
    example("11.2", "The 3x3 box Hamiltonian");
    {
        double H[9] = { 16, -8, 0, -8, 16, -8, 0, -8, 16 };
        double eig[3];
        jacobi_eigenvalues(H, 3, eig);
        printf("h = 1/4, H = 16 tridiag(-1/2, 1, -1/2)\n");
        for (int k = 1; k <= 3; k++) {
            double lat = 16.0 * (1 - cos(k * pi / 4));
            printf("  E_%d: Jacobi %.6f   lattice %.6f   continuum %.6f\n",
                   k, eig[k - 1], lat, k * k * pi * pi / 2);
            CHECK_CLOSE(eig[k - 1], lat, 1e-12, "3x3 box level equals lattice formula");
        }
        CHECK_CLOSE(eig[0], 8 * (2 - sqrt(2.0)), 1e-12, "E_1 = 8 (2 - sqrt 2)");
        CHECK_CLOSE(eig[2], 8 * (2 + sqrt(2.0)), 1e-12, "E_3 = 8 (2 + sqrt 2)");
        CHECK(fabs(eig[0] / (pi * pi / 2) - 1) < 0.051, "ground state within 5%%");
        CHECK(fabs(eig[2] / (9 * pi * pi / 2) - 1) > 0.38 && fabs(eig[2] / (9 * pi * pi / 2) - 1) < 0.40, "top level off by almost 40%%");
    }

    /* ----------------------------------------------------------------- */
    example("11.3", "The course's box levels");
    {
        int n = 100;
        double *H = fd_dense(V_zero, NULL, 0.0, 1.0, n);
        double *eig = malloc((size_t)n * sizeof *eig);
        jacobi_eigenvalues(H, n, eig);
        printf("n = 100 interior points, h = 1/101\n");
        for (int k = 1; k <= 3; k++) {
            double ex = k * k * pi * pi / 2;
            double rel = (eig[k - 1] - ex) / ex;
            printf("  E_%d = %.4f   exact = %.4f   relative error %+.2e\n", k, eig[k - 1], ex, rel);
            CHECK(fabs(rel) < 0.01, "box level within 1%%");
            CHECK(rel < 0, "FD box level lies below the exact level");
        }
        free(H); free(eig);
    }

    /* ----------------------------------------------------------------- */
    example("11.4", "The oscillator ladder from a matrix");
    {
        int n = 160;
        double L = 16.0, h = L / (n + 1);
        double *H = fd_dense(V_harmonic, NULL, -8.0, L, n);
        double *eig = malloc((size_t)n * sizeof *eig);
        jacobi_eigenvalues(H, n, eig);
        printf("V = x^2/2 on [-8, 8], n = 160, h = %.5f\n", h);
        for (int k = 0; k < 4; k++) {
            double pred = k + 0.5 - h * h * (2 * k * k + 2 * k + 1) / 32.0;
            printf("  E_%d = %.4f   exact %.1f   O(h^2) formula %.4f", k, eig[k], k + 0.5, pred);
            if (k > 0) printf("   spacing %.4f", eig[k] - eig[k - 1]);
            if (k > 0) CHECK(fabs(eig[k] - eig[k - 1] - 1) < 0.005, "spacing within half a percent");
            printf("\n");
            CHECK(fabs(eig[k] - k - 0.5) < 0.01, "ladder within 0.01 of n + 1/2");
            CHECK_CLOSE(eig[k], pred, 2e-5, "O(h^2) ladder formula");
        }
        free(H); free(eig);
    }

    /* ----------------------------------------------------------------- */
    example("11.5", "Eigenvectors: sin(k pi x), orthonormal, k - 1 nodes");
    {
        int n = 100;
        double h = 1.0 / (n + 1);
        double *H = fd_dense(V_zero, NULL, 0.0, 1.0, n);
        double *eig = malloc((size_t)n * sizeof *eig), *Q = malloc((size_t)n * n * sizeof *Q);
        jacobi_vectors(H, n, eig, Q);
        double norm = sqrt((n + 1) / 2.0), orth = 0;
        for (int k = 1; k <= 4; k++) {
            double ov = 0;
            for (int i = 0; i < n; i++) ov += Q[i * n + k - 1] * sin(k * pi * (i + 1) * h);
            ov = fabs(ov) / norm;
            int nodes = count_sign_changes(&Q[k - 1], n, n);
            printf("  k = %d: |<v_k, sin(k pi x)>| = %.15f   nodes = %d\n", k, ov, nodes);
            CHECK_CLOSE(ov, 1.0, 1e-12, "eigenvector is the discrete sine");
            CHECK(nodes == k - 1, "k-th eigenvector has k - 1 nodes");
        }
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++) {
                double s = 0;
                for (int i = 0; i < n; i++) s += Q[i * n + a] * Q[i * n + b];
                orth = fmax(orth, fabs(s - (a == b)));
            }
        printf("  max |Q^T Q - I| over all 100 eigenvectors: %.1e\n", orth);
        CHECK(orth < 1e-12, "eigenvectors orthonormal");
        free(H); free(eig); free(Q);
    }

    /* ----------------------------------------------------------------- */
    example("11.6", "Jacobi, lattice formula and continuum");
    double box_eig[3];
    {
        int n = 100;
        double h = 1.0 / (n + 1);
        double *H = fd_dense(V_zero, NULL, 0.0, 1.0, n);
        double *eig = malloc((size_t)n * sizeof *eig);
        jacobi_eigenvalues(H, n, eig);
        for (int k = 1; k <= 3; k++) {
            double lat = 2 / (h * h) * pow(sin(k * pi * h / 2), 2);
            double lat2 = (1 - cos(k * pi * h)) / (h * h);
            double cont = k * k * pi * pi / 2;
            printf("box E_%d: Jacobi %.10f  lattice formula %.10f  continuum %.10f\n",
                   k, eig[k - 1], lat, cont);
            CHECK_CLOSE(eig[k - 1], lat, 1e-9, "Jacobi equals (2/h^2) sin^2(k pi h/2)");
            CHECK_CLOSE(lat, lat2, 1e-10, "(2/h^2) sin^2 = (1 - cos)/h^2");
            box_eig[k - 1] = eig[k - 1];
        }
        free(H); free(eig);
    }

    /* ----------------------------------------------------------------- */
    example("11.7", "The leading error -pi^4 h^2 k^4/24");
    {
        double h = 1.0 / 101;
        for (int k = 1; k <= 3; k++) {
            double lead = -pow(pi, 4) * h * h * pow(k, 4) / 24;
            double act = box_eig[k - 1] - k * k * pi * pi / 2;
            printf("  k = %d: leading error %.6f   actual %.6f   ratio %.4f\n",
                   k, lead, act, act / lead);
            /* next term + k^6 pi^6 h^4/720 accounts for the rest */
            double next = pow(k * pi, 6) * pow(h, 4) / 720;
            CHECK_CLOSE(act, lead + next, 1e-9 * pow(k, 8) + 1e-10, "two-term expansion");
            CHECK(fabs(act / lead - 1) < 0.003, "leading term within 0.3%%");
        }
    }

    /* ----------------------------------------------------------------- */
    example("11.8", "How much of the spectrum is trustworthy");
    {
        int n = 100;
        double h = 1.0 / (n + 1);
        int good = 0;
        for (int k = 1; k <= n; k++) {
            double lat = 2 / (h * h) * pow(sin(k * pi * h / 2), 2);
            if (fabs(lat - k * k * pi * pi / 2) < 0.01 * k * k * pi * pi / 2) good = k;
        }
        double top = 2 / (h * h) * pow(sin(n * pi * h / 2), 2), topc = n * n * pi * pi / 2;
        /* closed form for the 1% cutoff: theta^2/12 ~ 0.01 at theta = k pi h */
        double kcut = sqrt(0.12) / (pi * h);
        printf("levels within 1%% of k^2 pi^2/2: k = 1..%d of %d  (estimate sqrt(0.12)/(pi h) = %.1f)\n",
               good, n, kcut);
        printf("top level: lattice %.1f   continuum %.1f   ratio %.4f   (4/pi^2 = %.4f)\n",
               top, topc, top / topc, 4 / (pi * pi));
        CHECK(good == 11, "11 levels within 1%%");
        CHECK(fabs(kcut - good) < 1.0, "series estimate of the cutoff");
        CHECK_CLOSE(top, 2 / (h * h) * pow(cos(pi * h / 2), 2), 1e-9, "top level = (2/h^2) cos^2(pi h/2)");
        CHECK(fabs(top / topc - 4 / (pi * pi)) < 0.01, "top ratio near 4/pi^2");
    }

    /* ----------------------------------------------------------------- */
    example("11.9", "Finite differences below, finite elements above");
    {
        int n = 100;
        double h = 1.0 / (n + 1);
        for (int k = 1; k <= 3; k++) {
            double th = k * pi * h, cont = k * k * pi * pi / 2;
            double fd = (1 - cos(th)) / (h * h);
            double femc = 3.0 / (h * h) * (1 - cos(th)) / (2 + cos(th));
            double fem = fem_level(n, h, k - 1);
            double avg = 0.5 * (fd + fem);
            printf("  E_%d: FD %.7f  FEM %.7f  continuum %.7f  (FD+FEM)/2 error %+.1e\n",
                   k, fd, fem, cont, avg - cont);
            CHECK_CLOSE(fem, femc, 1e-11, "FEM inertia count matches closed form");
            CHECK(fd < cont && fem > cont, "FD below, FEM above");
            CHECK_CLOSE(fem - cont, pow(pi, 4) * h * h * pow(k, 4) / 24, 2e-3 * pow(k, 4) * 1e-3,
                        "FEM error +pi^4 h^2 k^4/24");
            CHECK(fabs(avg - cont) < pow(k * pi, 6) * pow(h, 4) / 100, "average is O(h^4)");
        }
    }

    /* ----------------------------------------------------------------- */
    example("11.10", "The h^4/12 term of the second difference");
    {
        for (int i = 0; i < 2; i++) {
            double h = i ? 0.05 : 0.1;
            double d2 = (exp(h) - 2 + exp(-h)) / (h * h);
            printf("  h = %.2f: error %.4e   h^2/12 %.4e   h^2/12 + h^4/360 %.4e\n",
                   h, d2 - 1, h * h / 12, h * h / 12 + pow(h, 4) / 360);
            CHECK_CLOSE(d2 - 1, h * h / 12 + pow(h, 4) / 360 + pow(h, 6) / 20160, 1e-12, "series of 2(cosh h - 1)/h^2");
        }
    }

    /* ----------------------------------------------------------------- */
    example("11.11", "Numerov's local and global error on psi'' = -psi");
    {
        double loc[2], glob[2];
        for (int i = 0; i < 2; i++) {
            double h = i ? 0.05 : 0.1, a = h * h / 12;
            /* one step from exact values at x - h, x, with x = pi/2 */
            double x = pi / 2;
            double p2 = (2 * (1 - 5 * a) * sin(x) - (1 + a) * sin(x - h)) / (1 + a);
            loc[i] = p2 - sin(x + h);
            /* integrate from exact psi(0), psi(h) to x = 10 */
            int N = (int)lround(10.0 / h);
            double p0 = 0, p1 = sin(h);
            for (int j = 1; j < N; j++) {
                double pn = (2 * (1 - 5 * a) * p1 - (1 + a) * p0) / (1 + a);
                p0 = p1; p1 = pn;
            }
            glob[i] = p1 - sin(10.0);
            printf("  h = %.2f: local error %.3e (-h^6/240 = %.3e)   global error at x = 10: %.3e\n",
                   h, loc[i], -pow(h, 6) / 240, glob[i]);
            CHECK_CLOSE(loc[i], -pow(h, 6) / 240, 0.01 * pow(h, 6) / 240, "local error h^6 psi^(6)/240 = -h^6/240");
            /* closed-form discrete solution: psi_n = sin h sin(n theta)/sin theta */
            double th = acos((1 - 5 * a) / (1 + a));
            CHECK_CLOSE(p1, sin(h) * sin(N * th) / sin(th), 1e-12, "recursion = discrete closed form");
        }
        printf("  local ratio %.1f (2^6 = 64)   global ratio %.1f (2^4 = 16)\n",
               loc[0] / loc[1], glob[0] / glob[1]);
        CHECK(fabs(loc[0] / loc[1] - 64) < 1.0, "local error O(h^6)");
        CHECK(fabs(glob[0] / glob[1] - 16) < 0.2, "global error O(h^4)");
    }

    /* ----------------------------------------------------------------- */
    example("11.12", "The end value psi(7) changes sign at E_0");
    {
        double Es[4] = { 0.4, 0.499, 0.501, 0.6 }, end[4];
        for (int i = 0; i < 4; i++) {
            end[i] = numerov_shoot(V_harmonic, NULL, Es[i], -7.0, 7.0, 140, NULL);
            printf("  E = %.3f: psi(7) = %+.3e\n", Es[i], end[i]);
        }
        CHECK(end[0] > 0 && end[1] > 0, "below E_0 psi(7) > 0");
        CHECK(end[2] < 0 && end[3] < 0, "above E_0 psi(7) < 0");
        printf("  e^{x^2/2} growth from 0 to 7: e^24.5 = %.2e\n", exp(24.5));
        CHECK_CLOSE(exp(24.5), 4.37e10, 1e-3, "e^24.5");
    }

    /* ----------------------------------------------------------------- */
    example("11.13", "Numerov's stability limit and phase error");
    {
        double s[2] = { 5.9, 6.1 };
        for (int i = 0; i < 2; i++) {
            double a = s[i] / 12, c = (1 - 5 * a) / (1 + a);
            /* roots of r^2 - 2c r + 1 = 0 */
            double rmax = fabs(c) <= 1 ? 1.0 : fabs(c) + sqrt(c * c - 1);
            printf("  h^2 k = %.1f: (1 - 5a)/(1 + a) = %+.5f   max |r| = %.4f\n", s[i], c, rmax);
            CHECK(i == 0 ? rmax == 1.0 : rmax > 1.0, "stable below 6, unstable above");
        }
        double phis[2] = { 0.5, 0.25 };
        for (int i = 0; i < 2; i++) {
            double phi = phis[i], a = phi * phi / 12;
            double th = acos((1 - 5 * a) / (1 + a));
            printf("  h sqrt(k) = %.2f: phase per step %.10f   error %.3e   phi^5/480 = %.3e\n",
                   phi, th, th - phi, pow(phi, 5) / 480);
            CHECK_CLOSE(th - phi, pow(phi, 5) / 480, 0.02 * pow(phi, 5) / 480, "phase error phi^5/480");
        }
    }

    /* ----------------------------------------------------------------- */
    example("11.14", "Numerov shooting for the oscillator");
    double eN1[4], eN2[4];
    {
        printf("harmonic oscillator E_0..E_3, Numerov shooting on [-7,7]:\n");
        for (int k = 0; k < 4; k++) {
            eN1[k] = shoot_sign(V_harmonic, NULL, k + 0.1, k + 0.9, -7.0, 7.0, 140);
            eN2[k] = shoot_sign(V_harmonic, NULL, k + 0.1, k + 0.9, -7.0, 7.0, 280);
            printf("  E_%d: h=0.1 %.12f   h=0.05 %.12f   errors %.2e %.2e\n",
                   k, eN1[k], eN2[k], fabs(eN1[k] - k - 0.5), fabs(eN2[k] - k - 0.5));
            CHECK(fabs(eN1[k] - k - 0.5) < 3e-5, "Numerov h = 0.1 within 3e-5");
            CHECK(eN1[k] < k + 0.5 && eN2[k] < k + 0.5, "Numerov levels below exact");
            CHECK_CLOSE(fabs(eN1[k] - k - 0.5) / fabs(eN2[k] - k - 0.5), 16.0, 0.01, "error ratio 16");
        }
        CHECK(fabs(eN2[0] - 0.5) < 3e-8, "Numerov E_0 at h = 0.05 accurate to 3e-8");
    }

    /* ----------------------------------------------------------------- */
    example("11.15", "Fourth order against second order");
    double fdE3h1;
    {
        double f1 = fd_level(V_harmonic, NULL, -8.0, 16.0, 159, 3);
        double f2 = fd_level(V_harmonic, NULL, -8.0, 16.0, 319, 3);
        double pF = log2(fabs(f1 - 3.5) / fabs(f2 - 3.5));
        double pN = log2(fabs(eN1[3] - 3.5) / fabs(eN2[3] - 3.5));
        fdE3h1 = f1;
        printf("  FD (Sturm bisection) E_3: h=0.1 %.8f  h=0.05 %.8f   order %.2f\n", f1, f2, pF);
        printf("  Numerov E_3 order %.2f\n", pN);
        printf("  at h = 0.1: FD error %.2e, Numerov error %.2e, ratio %.0f\n",
               fabs(f1 - 3.5), fabs(eN1[3] - 3.5), fabs(f1 - 3.5) / fabs(eN1[3] - 3.5));
        CHECK_CLOSE(pF, 2.0, 0.05, "FD order 2");
        CHECK_CLOSE(pN, 4.0, 0.1, "Numerov order 4");
        CHECK_CLOSE(f1, 3.5 - 0.01 * 25 / 32.0, 1e-4, "FD E_3 = 3.5 - 25 h^2/32");
        CHECK(fabs(f1 - 3.5) / fabs(eN1[3] - 3.5) > 300, "Numerov 300x better at h = 0.1");
    }

    /* ----------------------------------------------------------------- */
    example("11.16", "Nodes of the shooting solution count the levels below E");
    {
        double Es[5] = { 0.3, 1.0, 2.0, 3.0, 4.2 };
        int n = 319;
        double *d = malloc((size_t)n * sizeof *d), *e = malloc((size_t)n * sizeof *e);
        fd_tridiag(V_harmonic, NULL, -8.0, 16.0, n, d, e);
        for (int i = 0; i < 5; i++) {
            int nodes = node_count(V_harmonic, NULL, Es[i], -7.0, 7.0, 280);
            int sc = sturm_count(d, e, n, Es[i]);
            int exact = (int)floor(Es[i] + 0.5);
            printf("  E = %.1f: Numerov nodes %d   FD Sturm count %d   exact %d\n",
                   Es[i], nodes, sc, exact);
            CHECK(nodes == exact && sc == exact, "node count = Sturm count = exact count");
        }
        free(d); free(e);
    }

    /* ----------------------------------------------------------------- */
    example("11.17", "Bisection on the node count finds level n");
    {
        int ns[3] = { 0, 5, 9 };
        for (int i = 0; i < 3; i++) {
            int k = ns[i];
            double E = shoot_nodes(V_harmonic, NULL, k, 0.0, 20.0, -7.0, 7.0, 280);
            double Es = shoot_sign(V_harmonic, NULL, k + 0.1, k + 0.9, -7.0, 7.0, 280);
            printf("  n = %d: node bisection on [0, 20] E = %.10f   sign bisection %.10f   error %.1e\n",
                   k, E, Es, fabs(E - k - 0.5));
            CHECK_CLOSE(E, Es, 1e-11, "node and sign bisection agree");
            CHECK(fabs(E - k - 0.5) < 2e-4, "level n found to O(h^4)");
        }
    }

    /* ----------------------------------------------------------------- */
    example("11.18", "Grid points for E_3 to 1e-6");
    {
        double C2 = 25.0 / 32.0;                       /* FD:      C2 h^2 */
        double C4 = fabs(eN1[3] - 3.5) / 1e-4;         /* Numerov: C4 h^4 */
        double hF = sqrt(1e-6 / C2), hN = pow(1e-6 / C4, 0.25);
        int nF = (int)ceil(16.0 / hF), nN = (int)ceil(14.0 / hN);
        double eF = fd_level(V_harmonic, NULL, -8.0, 16.0, nF - 1, 3);
        double eNu = shoot_sign(V_harmonic, NULL, 3.1, 3.9, -7.0, 7.0, nN);
        printf("  FD: C2 = 25/32, h = %.2e, %d points, error %.2e\n", hF, nF, fabs(eF - 3.5));
        printf("  Numerov: C4 = %.3f, h = %.4f, %d points, error %.2e\n", C4, hN, nN, fabs(eNu - 3.5));
        CHECK(fabs(eF - 3.5) < 1.05e-6, "FD reaches 1e-6");
        CHECK(fabs(eNu - 3.5) < 1.05e-6, "Numerov reaches 1e-6");
        printf("  FD needs %.0f times as many points\n", (double)nF / nN);
        CHECK(nF > 40 * nN, "FD needs more than 40x the points");
        CHECK(nF == 14143 && nN == 313, "point counts");
    }

    /* ----------------------------------------------------------------- */
    example("11.19", "Sinc DVR: exponential convergence");
    double hs[3] = { 1.0, 0.75, 0.5 }, err[3];
    {
        for (int i = 0; i < 3; i++) {
            int M = (int)floor(7.0 / hs[i]);
            double ev[4];
            dvr_levels(V_harmonic, NULL, hs[i], M, ev);
            err[i] = 0;
            for (int k = 0; k < 4; k++) err[i] = fmax(err[i], fabs(ev[k] - k - 0.5));
            printf("  h = %.2f (%2d points): E_0..E_3 = %.10f %.10f %.10f %.10f   max error %.1e\n",
                   hs[i], 2 * M + 1, ev[0], ev[1], ev[2], ev[3], err[i]);
        }
        CHECK(err[1] < err[0] / 100 && err[2] < err[1] / 100, "error falls faster than any power");
        CHECK(err[2] < 1e-8, "29 DVR points beat Numerov's 280");
        CHECK(err[1] / err[2] > 1e8, "eight orders of magnitude from h = 0.75 to 0.5");
        CHECK(fabs(eN2[3] - 3.5) / err[2] > 1e5, "DVR beats Numerov h = 0.05 by > 1e5");
    }

    /* =================================================================== */
    printf("\n--- Exercise answers\n");
    {
        /* Ex 11.1: E_2 - E_1 = 3 E_1, photon wavelength */
        const double hbar = 1.054571817e-34, me = 9.1093837015e-31, eV = 1.602176634e-19;
        const double hP = 6.62607015e-34, c = 299792458.0;
        double E1 = pi * pi * hbar * hbar / (2 * me * 1e-18) / eV;
        double lam = hP * c / (3 * E1 * eV) * 1e9;
        printf("Ex 11.1: E_2 - E_1 = %.3f eV, wavelength %.0f nm\n", 3 * E1, lam);
        CHECK_CLOSE(3 * E1, 1.128, 1e-3, "Ex 11.1 transition energy");
        CHECK(fabs(lam - 1099) < 1.0, "Ex 11.1 wavelength 1099 nm");

        /* Ex 11.2: trace = sum of eigenvalues = n/h^2 = 48 */
        double s = 8 * (2 - sqrt(2.0)) + 16 + 8 * (2 + sqrt(2.0));
        printf("Ex 11.2: trace 48, sum of levels %.12f\n", s);
        CHECK_CLOSE(s, 48.0, 1e-12, "Ex 11.2 trace");

        /* Ex 11.4: n = 50 box */
        double h = 1.0 / 51;
        double lat = 2 / (h * h) * pow(sin(pi * h / 2), 2), lead = -pow(pi, 4) * h * h / 24;
        printf("Ex 11.4: n = 50: E_1 error %.6f, leading term %.6f\n", lat - pi * pi / 2, lead);
        CHECK_CLOSE(lat - pi * pi / 2, -0.001560, 1e-6, "Ex 11.4 actual");
        CHECK_CLOSE(lead, -0.001561, 1e-6, "Ex 11.4 leading");

        /* Ex 11.6: V(8) = 32; ground-state amplitude e^{-32} */
        printf("Ex 11.6: V(8) = %.0f, psi_0(8)/psi_0(0) = e^-32 = %.1e\n", 32.0, exp(-32.0));
        CHECK_CLOSE(exp(-32.0), 1.3e-14, 0.05, "Ex 11.6 tail");

        /* Ex 11.7: sum sin(k pi j h) sin(l pi j h) = (n + 1)/2 delta */
        int n = 100;
        h = 1.0 / (n + 1);
        double skk = 0, skl = 0;
        for (int j = 1; j <= n; j++) {
            skk += pow(sin(3 * pi * j * h), 2);
            skl += sin(3 * pi * j * h) * sin(5 * pi * j * h);
        }
        printf("Ex 11.7: sum sin^2 = %.10f, cross sum %.1e\n", skk, skl);
        CHECK_CLOSE(skk, 50.5, 1e-12, "Ex 11.7 norm (n+1)/2");
        CHECK(fabs(skl) < 1e-12, "Ex 11.7 orthogonal");

        /* Ex 11.8: next term k^6 pi^6 h^4/720 */
        double rest = box_eig[0] - pi * pi / 2 + pow(pi, 4) * h * h / 24;
        printf("Ex 11.8: residual after leading term %.3e, pi^6 h^4/720 = %.3e\n",
               rest, pow(pi, 6) * pow(h, 4) / 720);
        CHECK_CLOSE(rest, pow(pi, 6) * pow(h, 4) / 720, 1e-10, "Ex 11.8 next term");
        CHECK_CLOSE(pow(pi, 6) * pow(h, 4) / 720, 1.28e-8, 1e-10, "Ex 11.8 1.28e-8");

        /* Ex 11.10: points per wavelength for 1% */
        double th = sqrt(0.12);
        printf("Ex 11.10: theta = %.4f, points per wavelength 2 pi/theta = %.1f\n", th, 2 * pi / th);
        CHECK_CLOSE(2 * pi / th, 18.1, 3e-3, "Ex 11.10");
        /* Ex 11.27: points per wavelength for 1e-3 relative accuracy */
        double th3 = sqrt(12 * 1e-3);
        printf("Ex 11.27: theta = %.4f for 1e-3, points per wavelength 2 pi/theta = %.1f; 200 levels -> %.0f points\n",
               th3, 2 * pi / th3, 100 * 2 * pi / th3);
        CHECK_CLOSE(2 * pi / th3, 57.4, 1e-3, "Ex 11.27: 57 points per wavelength");
        CHECK(100 * 2 * pi / th3 > 5000 && 100 * 2 * pi / th3 < 7000, "Ex 11.27: roughly 6000 points");

        /* Ex 11.16: max h for E_20 */
        double kmax = 2 * 20.5;
        printf("Ex 11.16: k_max = %.0f, h < sqrt(6/k_max) = %.4f\n", kmax, sqrt(6 / kmax));
        CHECK_CLOSE(sqrt(6 / kmax), 0.3825, 1e-4, "Ex 11.16");

        /* Ex 11.17: e^{49} */
        printf("Ex 11.17: e^49 = %.2e\n", exp(49.0));
        CHECK_CLOSE(exp(49.0), 1.91e21, 0.005, "Ex 11.17");

        /* Ex 11.19: curvature of the FD ladder */
        double f[3];
        for (int k = 0; k < 3; k++) f[k] = fd_level(V_harmonic, NULL, -8.0, 16.0, 159, k);
        double curv = f[2] - 2 * f[1] + f[0];
        printf("Ex 11.19: FD ladder second difference %.6f, -h^2/8 = %.6f; E_3 formula %.7f vs %.7f\n",
               curv, -0.01 / 8, 3.5 - 0.01 * 25 / 32, fdE3h1);
        CHECK_CLOSE(curv, -0.00125, 2e-5, "Ex 11.19 curvature");

        /* Ex 11.20: anharmonic oscillator */
        double lam4[1] = { 0.1 };
        printf("Ex 11.20: lambda = 0.1\n");
        double ref[4] = { 0.559146327, 1.769502644, 3.138624308, 4.628882107 };
        for (int k = 0; k < 4; k++) {
            double E = shoot_nodes(V_quartic, lam4, k, 0.0, 20.0, -6.0, 6.0, 480);
            double pt = k + 0.5 + 0.3 * (2 * k * k + 2 * k + 1) / 4;
            printf("  E_%d: Numerov %.6f   first-order PT %.4f\n", k, E, pt);
            CHECK(fabs(E - ref[k]) < 2e-6, "Ex 11.20 anharmonic level");
            CHECK(pt > E, "Ex 11.20 PT overestimates");
        }

        /* Ex 11.21: Richardson */
        double R = (16 * eN2[3] - eN1[3]) / 15;
        printf("Ex 11.21: Richardson E_3 = %.12f, error %.1e\n", R, fabs(R - 3.5));
        CHECK(fabs(R - 3.5) < 1e-8, "Ex 11.21 Richardson");
        CHECK(fabs(fabs(eN2[3] - 3.5) / fabs(R - 3.5) - 440) < 10, "Ex 11.21 about 440x");

        /* Ex 11.22: asymptotic BC */
        double Ea = shoot_sign(V_harmonic, NULL, 0.1, 0.9, -7.0, 7.0, 280);
        double Eb = shoot_sign(V_harmonic, NULL, 0.1, 0.9, -8.0, 8.0, 320);
        printf("Ex 11.22: e^-24.5 = %.1e; E_0 walls at 7: %.12f, at 8: %.12f\n", exp(-24.5), Ea, Eb);
        CHECK(fabs(Ea - Eb) < 1e-10, "Ex 11.22 wall position irrelevant");
        CHECK_CLOSE(exp(-24.5), 2.3e-11, 0.01, "Ex 11.22 e^-24.5");

        /* Ex 11.23: box levels below 100 */
        n = 100;
        double *d = malloc((size_t)n * sizeof *d), *e = malloc((size_t)n * sizeof *e);
        fd_tridiag(V_zero, NULL, 0.0, 1.0, n, d, e);
        int cnt = sturm_count(d, e, n, 100.0);
        double E4 = 2 / (h * h) * pow(sin(4 * pi * h / 2), 2), E5 = 2 / (h * h) * pow(sin(5 * pi * h / 2), 2);
        printf("Ex 11.23: Sturm count below 100: %d; floor(sqrt(200)/pi) = %d; lattice E_4 = %.1f, E_5 = %.1f\n",
               cnt, (int)floor(sqrt(200.0) / pi), E4, E5);
        CHECK(E4 < 100 && E5 > 100, "Ex 11.23 E_4 < 100 < E_5");
        CHECK(cnt == 4 && (int)floor(sqrt(200.0) / pi) == 4, "Ex 11.23");
        free(d); free(e);

        /* Ex 11.25: double well splitting */
        double split[2];
        for (int i = 0; i < 2; i++) {
            double a[1] = { i ? 3.0 : 2.0 };
            double x0 = -a[0] - 6, L = 2 * a[0] + 12;
            int N = (int)lround(L / 0.025), N2 = 2 * N, nfd = (int)lround(L / 0.1) - 1;
            double E0 = shoot_nodes(V_double, a, 0, 0.0, 10.0, x0, x0 + L, N);
            double E1 = shoot_nodes(V_double, a, 1, 0.0, 10.0, x0, x0 + L, N);
            double G0 = shoot_nodes(V_double, a, 0, 0.0, 10.0, x0, x0 + L, N2);
            double G1 = shoot_nodes(V_double, a, 1, 0.0, 10.0, x0, x0 + L, N2);
            double F0 = fd_level(V_double, a, x0, L, nfd, 0);
            double F1 = fd_level(V_double, a, x0, L, nfd, 1);
            split[i] = G1 - G0;
            printf("Ex 11.25: a = %.0f (barrier %.1f): E_0 %.8f  E_1 - E_0 = %.4e;  FD h = 0.1: E_0 error %.1e, splitting %.4e\n",
                   a[0], a[0] * a[0] / 2, G0, G1 - G0, fabs(F0 - G0), F1 - F0);
            CHECK_CLOSE(E1 - E0, G1 - G0, 1e-8, "Ex 11.25 Numerov splitting converged");
            CHECK(fabs((F1 - F0) / (G1 - G0) - 1) < 0.02, "Ex 11.25 FD splitting within 2%%");
            if (i == 1) CHECK(fabs(F0 - G0) > 5 * (G1 - G0), "Ex 11.25 FD level error > 5x splitting");
        }
        printf("Ex 11.25: splitting ratio %.0f; e^{(4/3)(9 - 4)} = %.0f\n", split[0] / split[1], exp(20.0 / 3));
        CHECK(split[0] / split[1] > 300 && split[0] / split[1] < 800, "Ex 11.25 ratio");

        /* Ex 11.26: DVR error falls like exp(-pi^2/h^2): slope of ln err vs 1/h^2 */
        double s1 = log(err[0] / err[1]) / (1 / (hs[1] * hs[1]) - 1 / (hs[0] * hs[0]));
        double s2 = log(err[1] / err[2]) / (1 / (hs[2] * hs[2]) - 1 / (hs[1] * hs[1]));
        printf("Ex 11.26: slopes of -ln(error) against 1/h^2: %.1f, %.1f (pi^2 = %.2f)\n", s1, s2, pi * pi);
        CHECK(s1 < s2 && s2 < pi * pi, "Ex 11.26 slopes approach pi^2 from below");
    }

    /* =================================================================== */
    printf("\n--- Analytic results quoted in the discussion\n");
    {
        /* Sec 11.2.1: E_k(h)/(k^2 pi^2/2) = (sin(pi/P)/(pi/P))^2, P = 2 pi/theta points per wavelength */
        double h = 1.0 / 101, worst = 0;
        for (int k = 1; k <= 100; k++) {
            double th = k * pi * h, P = 2 * pi / th;
            double lat = 2 / (h * h) * pow(sin(th / 2), 2) / (k * k * pi * pi / 2);
            double poly = pow(sin(pi / P) / (pi / P), 2);
            if (fabs(lat - poly) > worst) worst = fabs(lat - poly);
        }
        printf("Sec 11.2.1: max |lattice ratio - polygon ratio^2| over k = 1..100: %.1e\n", worst);
        CHECK(worst < 1e-13, "lattice level ratio is the squared polygon ratio");

        /* Sec 11.4.2: Bohr-Sommerfeld for V = x^2/2: int sqrt(2E - x^2) dx = pi E, so E = n + 1/2 */
        for (int n = 0; n < 4; n++) {
            double E = n + 0.5, a2 = 2 * E, phase = 0;
            int M = 2000;                               /* x = sqrt(2E) sin t, midpoint rule in t */
            for (int i = 0; i < M; i++) {
                double t = -pi / 2 + (i + 0.5) * pi / M;
                phase += a2 * cos(t) * cos(t) * pi / M;
            }
            printf("Sec 11.4.2: E = %.1f: phase integral %.12f, (n + 1/2) pi = %.12f\n", E, phase, (n + 0.5) * pi);
            CHECK_CLOSE(phase, (n + 0.5) * pi, 1e-12, "Bohr-Sommerfeld gives the oscillator ladder exactly");
        }

        /* Sec 11.4.3: band average of q^2/2 over |q| < pi/h is pi^2/(6 h^2) (Simpson, exact for q^2) */
        double hh = 0.5, qm = pi / hh, avg = (hh / (2 * pi)) * (2 * qm / 6) * (qm * qm / 2 + 0 + qm * qm / 2);
        printf("Sec 11.4.3: h = 0.5: band average %.12f, pi^2/(6h^2) = %.12f\n", avg, pi * pi / (6 * hh * hh));
        CHECK_CLOSE(avg, pi * pi / (6 * hh * hh), 1e-14, "DVR diagonal is the band-averaged kinetic energy");
    }

    return book_finish(11);
}
