/* ============================================================================
 * ch10.c - worked examples of Chapter 10, "The 2D Ising Model".
 *
 * Every number quoted in book/10-ising.md is printed here and checked against
 * an independent value: an exact enumeration, an analytic result (Onsager,
 * Yang, Kramers-Wannier), a second algorithm, or a conservation law.
 *
 * Building blocks:
 *   - a seeded xorshift64* RNG (the course's generator, main.c);
 *   - an Ising lattice on an L x L torus and a Sampler interface (one Monte
 *     Carlo sweep through a function pointer): Metropolis, Glauber, Wolff;
 *   - exact enumeration of the joint density of states g(E, M) for L <= 5
 *     by a Gray-code walk through all 2^N states;
 *   - Sokal's windowed estimator of the integrated autocorrelation time.
 *
 * Deterministic (fixed seeds), no timings; runs in a few seconds.
 * ========================================================================== */
#include "book_check.h"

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
 * Deterministic RNG: xorshift64*, as in the course's main.c.
 * ------------------------------------------------------------------------- */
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
    if (!p) {
        fprintf(stderr, "out of memory\n");
        exit(2);
    }
    return p;
}

static const double TC = 2.2691853142130216;   /* 2 / ln(1 + sqrt 2), checked in 10.12 */

/* ---------------------------------------------------------------------------
 * The lattice and the Sampler interface.
 * ------------------------------------------------------------------------- */
typedef struct {
    int L, N;
    int *s;                /* spins +-1, site i = r * L + c */
    double T;
    double w[17];          /* exp(-dE/T), index dE + 8 */
    int *stack;            /* Wolff work space */
    unsigned char *mark;
    long accepted;         /* accepted single-spin flips (Metropolis, Glauber) */
    long last_cluster;     /* size of the last Wolff cluster */
} Ising;

static Ising *ising_new(int L, double T)
{
    Ising *m = xcalloc(1, sizeof *m);
    m->L = L;
    m->N = L * L;
    m->s = xcalloc((size_t)m->N, sizeof *m->s);
    m->stack = xcalloc((size_t)m->N, sizeof *m->stack);
    m->mark = xcalloc((size_t)m->N, 1);
    for (int i = 0; i < m->N; i++) m->s[i] = 1;       /* cold start */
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

static double ising_E(const Ising *m)        /* total energy, each bond once */
{
    int L = m->L;
    long E = 0;
    for (int r = 0; r < L; r++)
        for (int c = 0; c < L; c++)
            E -= m->s[r * L + c] * (m->s[((r + 1) % L) * L + c] + m->s[r * L + (c + 1) % L]);
    return (double)E;
}

static double ising_M(const Ising *m)        /* total magnetization */
{
    long M = 0;
    for (int i = 0; i < m->N; i++) M += m->s[i];
    return (double)M;
}

typedef struct Sampler Sampler;
struct Sampler {
    const char *name;
    void (*sweep)(const Sampler *, Ising *);
};

/* Random-site Metropolis: N proposals, accept with min(1, exp(-dE/T)). */
static void metropolis_sweep(const Sampler *self, Ising *m)
{
    (void)self;
    for (int k = 0; k < m->N; k++) {
        int i = (int)(rng_uniform() * m->N);
        int dE = 2 * m->s[i] * ising_nbsum(m, i);
        if (dE <= 0 || rng_uniform() < m->w[dE + 8]) {
            m->s[i] = -m->s[i];
            m->accepted++;
        }
    }
}

/* Random-site heat bath (Glauber): accept with 1 / (1 + exp(dE/T)). */
static void glauber_sweep(const Sampler *self, Ising *m)
{
    (void)self;
    for (int k = 0; k < m->N; k++) {
        int i = (int)(rng_uniform() * m->N);
        int dE = 2 * m->s[i] * ising_nbsum(m, i);
        if (rng_uniform() < 1.0 / (1.0 + 1.0 / m->w[dE + 8])) {
            m->s[i] = -m->s[i];
            m->accepted++;
        }
    }
}

/* One Wolff cluster: grow from a random seed with bond probability
 * p = 1 - exp(-2/T) and flip it. Returns the cluster size. */
static int wolff_cluster(Ising *m)
{
    int L = m->L, N = m->N, size = 0, sp = 0;
    double padd = 1 - exp(-2.0 / m->T);
    int seed = (int)(rng_uniform() * N), s0 = m->s[seed];
    memset(m->mark, 0, (size_t)N);
    m->stack[sp++] = seed;
    m->mark[seed] = 1;
    while (sp) {
        int i = m->stack[--sp], r = i / L, c = i % L;
        m->s[i] = -s0;
        size++;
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
    m->last_cluster = size;
    return size;
}

/* A Wolff "sweep": clusters until at least N spins have been flipped. */
static void wolff_sweep(const Sampler *self, Ising *m)
{
    (void)self;
    int flipped = 0;
    while (flipped < m->N) flipped += wolff_cluster(m);
}

static const Sampler METROPOLIS = { "Metropolis", metropolis_sweep };
static const Sampler GLAUBER = { "Glauber", glauber_sweep };
static const Sampler WOLFF = { "Wolff", wolff_sweep };

/* ---------------------------------------------------------------------------
 * Time-series statistics.
 * ------------------------------------------------------------------------- */
static double series_mean(const double *x, long n)
{
    double s = 0;
    for (long i = 0; i < n; i++) s += x[i];
    return s / n;
}

static double series_var(const double *x, long n)   /* two-pass, 1/n */
{
    double mu = series_mean(x, n), s = 0;
    for (long i = 0; i < n; i++) s += (x[i] - mu) * (x[i] - mu);
    return s / n;
}

/* Integrated autocorrelation time with Sokal's self-consistent window:
 * tau = 1/2 + sum_{t=1}^{W} rho(t), stopping at the first W >= 6 tau. */
static double tau_int(const double *x, long n)
{
    double mean = series_mean(x, n), c0 = series_var(x, n);
    double tau = 0.5;
    for (long t = 1; t < n / 2; t++) {
        double ct = 0;
        for (long i = 0; i + t < n; i++) ct += (x[i] - mean) * (x[i + t] - mean);
        tau += ct / (n - t) / c0;
        if (t >= 6 * tau) break;
    }
    return tau;
}

/* Blocking: error of the mean from the scatter of nb block means. */
static double blocking_error(const double *x, long n, long nb)
{
    long bl = n / nb;
    double *b = xcalloc((size_t)nb, sizeof *b);
    for (long k = 0; k < nb; k++) b[k] = series_mean(x + k * bl, bl);
    double v = series_var(b, nb) * nb / (nb - 1);
    free(b);
    return sqrt(v / nb);
}

/* ---------------------------------------------------------------------------
 * Exact enumeration: joint density of states g(b, M) on the L x L torus,
 * b = number of unsatisfied bonds (E = -2N + 2b), by a Gray-code walk:
 * consecutive states differ by one spin, so E and M update locally.
 * ------------------------------------------------------------------------- */
#define LMAX 5
#define NMAX (LMAX * LMAX)
typedef struct {
    int L, N;
    double g[2 * NMAX + 1][NMAX + 1];   /* g[b][(M + N) / 2] */
} DOS;

static void dos_enumerate(DOS *d, int L)
{
    int N = L * L, s[NMAX];
    memset(d, 0, sizeof *d);
    d->L = L;
    d->N = N;
    for (int i = 0; i < N; i++) s[i] = 1;
    int b = 0, M = N;
    d->g[b][(M + N) / 2] += 1;
    for (uint64_t k = 1; k < (1ULL << N); k++) {
        int i = __builtin_ctzll(k), r = i / L, c = i % L;
        int h = s[((r + 1) % L) * L + c] + s[((r + L - 1) % L) * L + c]
              + s[r * L + (c + 1) % L] + s[r * L + (c + L - 1) % L];
        b += s[i] * h;               /* dE = 2 s h, db = dE / 2 */
        M -= 2 * s[i];
        s[i] = -s[i];
        d->g[b][(M + N) / 2] += 1;
    }
}

static double dos_gE(const DOS *d, int b)   /* marginal g(E) */
{
    double t = 0;
    for (int k = 0; k <= d->N; k++) t += d->g[b][k];
    return t;
}

typedef struct {
    double lnZ, u, c, f;         /* per spin: <E>/N, C/N, F/N */
    double m2, m4, absm;         /* <M^2>, <M^4>, <|M|> with M the total */
    double varE;                 /* <(E - <E>)^2> */
} Thermo;

static Thermo dos_thermo(const DOS *d, double T)
{
    int N = d->N;
    double Z = 0, e1 = 0, m2 = 0, m4 = 0, am = 0;
    for (int b = 0; b <= 2 * N; b++)
        for (int k = 0; k <= N; k++) {
            if (!d->g[b][k]) continue;
            double E = -2.0 * N + 2.0 * b, M = 2.0 * k - N;
            double w = d->g[b][k] * exp(-(E + 2.0 * N) / T);   /* shifted by E_min */
            Z += w;
            e1 += w * E;
            m2 += w * M * M;
            m4 += w * M * M * M * M;
            am += w * fabs(M);
        }
    e1 /= Z;
    double v = 0;
    for (int b = 0; b <= 2 * N; b++) {
        double gE = dos_gE(d, b);
        if (!gE) continue;
        double E = -2.0 * N + 2.0 * b;
        v += gE * exp(-(E + 2.0 * N) / T) * (E - e1) * (E - e1);
    }
    v /= Z;
    Thermo t;
    t.lnZ = log(Z) + 2.0 * N / T;
    t.u = e1 / N;
    t.varE = v;
    t.c = v / (T * T) / N;
    t.f = -T * t.lnZ / N;
    t.m2 = m2 / Z;
    t.m4 = m4 / Z;
    t.absm = am / Z;
    return t;
}

/* Location and height of the specific-heat maximum (golden section). */
static void dos_cpeak(const DOS *d, double lo, double hi, double *Tpk, double *Cpk)
{
    const double gr = 0.5 * (sqrt(5.0) - 1.0);
    double a = lo, b = hi;
    for (int it = 0; it < 200 && b - a > 1e-12; it++) {
        double x1 = b - gr * (b - a), x2 = a + gr * (b - a);
        if (dos_thermo(d, x1).c > dos_thermo(d, x2).c) b = x2; else a = x1;
    }
    *Tpk = 0.5 * (a + b);
    *Cpk = dos_thermo(d, *Tpk).c;
}

static double binder(const DOS *d, double T)
{
    Thermo t = dos_thermo(d, T);
    return 1.0 - t.m4 / (3.0 * t.m2 * t.m2);
}

/* Temperature where two Binder curves cross (bisection on the difference). */
static double binder_cross(const DOS *a, const DOS *b, double lo, double hi)
{
    double flo = binder(a, lo) - binder(b, lo);
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi), fm = binder(a, mid) - binder(b, mid);
        if ((fm > 0) == (flo > 0)) { lo = mid; flo = fm; } else hi = mid;
    }
    return 0.5 * (lo + hi);
}

/* Energy of a state given as a bit pattern (bit set = spin up). */
static int lattice_energy_bits(uint64_t st, int L)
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

/* Onsager: internal energy per spin u(T) and spontaneous magnetization. */
static double elliptic_K(double k)     /* K(k) = pi / (2 AGM(1, sqrt(1 - k^2))) */
{
    double a = 1.0, b = sqrt(1.0 - k * k);
    for (int i = 0; i < 60 && fabs(a - b) > 1e-16 * a; i++) {
        double an = 0.5 * (a + b);
        b = sqrt(a * b);
        a = an;
    }
    return M_PI / (2.0 * a);
}

static double onsager_u(double T)
{
    double K = 1.0 / T, s = sinh(2 * K), c = cosh(2 * K), t = tanh(2 * K);
    double kappa = 2 * s / (c * c);
    if (kappa >= 1.0) return -c / s;       /* at Tc the elliptic term vanishes */
    return -(c / s) * (1.0 + (2.0 / M_PI) * (2 * t * t - 1) * elliptic_K(kappa));
}

/* Onsager's free energy: -beta f = ln 2 + (1/(2 pi^2)) int_0^pi int_0^pi
 * ln[cosh^2 2K - sinh 2K (cos a + cos b)] da db, by the midpoint rule. */
static double onsager_lnZ_per_spin(double K, int n)
{
    double c2 = cosh(2 * K) * cosh(2 * K), s2 = sinh(2 * K), h = M_PI / n, sum = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            sum += log(c2 - s2 * (cos((i + 0.5) * h) + cos((j + 0.5) * h)));
    return log(2.0) + sum * h * h / (2 * M_PI * M_PI);
}

static double onsager_M(double T)
{
    return T < TC ? pow(1.0 - pow(sinh(2.0 / T), -4), 0.125) : 0.0;
}

/* ---------------------------------------------------------------------------
 * Exact transition matrices on the 3x3 torus (512 states).
 * ------------------------------------------------------------------------- */
enum { L3 = 3, N3 = 9, NS3 = 1 << N3 };
static int E3[NS3];
static double pi3[NS3];

static void torus3_setup(double T)
{
    double Z = 0;
    for (unsigned st = 0; st < NS3; st++) {
        E3[st] = lattice_energy_bits(st, L3);
        Z += exp(-E3[st] / T);
    }
    for (unsigned st = 0; st < NS3; st++) pi3[st] = exp(-E3[st] / T) / Z;
}

typedef double (*accept_fn)(int dE, double T);
static double acc_metropolis(int dE, double T) { return dE <= 0 ? 1.0 : exp(-dE / T); }
static double acc_glauber(int dE, double T) { return 1.0 / (1.0 + exp(dE / T)); }

/* y = B v with B = (I + A)/2, A = D^{1/2} P D^{-1/2} the symmetrized
 * random-site Metropolis matrix on the 3x3 torus. */
static void lazy_sym_apply(const double *v, double *y, double T)
{
    for (unsigned i = 0; i < NS3; i++) {
        double out = 0, acc = v[i];
        for (int k = 0; k < N3; k++) {
            unsigned j = i ^ (1u << k);
            double Pij = acc_metropolis(E3[j] - E3[i], T) / N3;
            out += Pij;
            acc += sqrt(pi3[i] / pi3[j]) * Pij * v[j];     /* A_ij v_j */
        }
        acc -= out * v[i];                                  /* P_ii = 1 - out */
        y[i] = 0.5 * (v[i] + acc);
    }
}

/* Power iteration for the slowest mode in the sector of the start vector
 * f(state); "even" removes the stationary direction sqrt(pi) each step.
 * Returns lambda of P and the eigen-residual |A v - lambda v|. */
static double slowest_mode(double T, int use_M, double *resid)
{
    double *v = xcalloc(NS3, sizeof *v), *y = xcalloc(NS3, sizeof *y);
    for (unsigned i = 0; i < NS3; i++) {
        double f = use_M ? (double)(2 * __builtin_popcount(i) - N3) : (double)E3[i];
        v[i] = sqrt(pi3[i]) * f;
    }
    double mu = 0;
    for (int it = 0; it < 1000000; it++) {
        if (!use_M) {                          /* project out sqrt(pi) */
            double dot = 0;
            for (unsigned i = 0; i < NS3; i++) dot += sqrt(pi3[i]) * v[i];
            for (unsigned i = 0; i < NS3; i++) v[i] -= dot * sqrt(pi3[i]);
        }
        double nv = 0;
        for (unsigned i = 0; i < NS3; i++) nv += v[i] * v[i];
        nv = sqrt(nv);
        for (unsigned i = 0; i < NS3; i++) v[i] /= nv;
        lazy_sym_apply(v, y, T);
        mu = 0;
        for (unsigned i = 0; i < NS3; i++) mu += v[i] * y[i];
        double r = 0;
        for (unsigned i = 0; i < NS3; i++) r += (y[i] - mu * v[i]) * (y[i] - mu * v[i]);
        if (sqrt(r) < 1e-14) break;
        memcpy(v, y, NS3 * sizeof *v);
    }
    /* residual of the eigen-equation, with a fresh normalization */
    double nv = 0;
    for (unsigned i = 0; i < NS3; i++) nv += v[i] * v[i];
    for (unsigned i = 0; i < NS3; i++) v[i] /= sqrt(nv);
    lazy_sym_apply(v, y, T);
    mu = 0;
    for (unsigned i = 0; i < NS3; i++) mu += v[i] * y[i];
    double r = 0;
    for (unsigned i = 0; i < NS3; i++) r += (y[i] - mu * v[i]) * (y[i] - mu * v[i]);
    *resid = 2 * sqrt(r);                      /* residual for A = 2B - I */
    free(v);
    free(y);
    return 2 * mu - 1;
}

/* ---------------------------------------------------------------------------
 * The course's run (main.c demo_ising): 16 x 16, seed 42, cold start at each
 * T, 2000 + 4000 sweeps, two random numbers for the site, one for the test.
 * ------------------------------------------------------------------------- */
static void course_scan(double *temps, double *mags, double *energies, double *heats)
{
    enum { L = 16, N = L * L };
    int s[N];
    rng_seed(42);
    for (int t = 0; t < 9; t++) {
        double T = 1.5 + 0.25 * t;
        temps[t] = T;
        for (int i = 0; i < N; i++) s[i] = 1;
        double w[9];
        for (int dE = -8; dE <= 8; dE += 2) w[(dE + 8) / 2] = exp(-dE / T);
        double sumE = 0, sumE2 = 0, sumM = 0;
        long measures = 0;
        for (int sweep = 0; sweep < 6000; sweep++) {
            for (int k = 0; k < N; k++) {
                int i = (int)(rng_uniform() * L), j = (int)(rng_uniform() * L);
                int h = s[((i - 1 + L) % L) * L + j] + s[((i + 1) % L) * L + j]
                      + s[i * L + (j - 1 + L) % L] + s[i * L + (j + 1) % L];
                int dE = 2 * s[i * L + j] * h;
                if (dE <= 0 || rng_uniform() < w[(dE + 8) / 2]) s[i * L + j] = -s[i * L + j];
            }
            if (sweep >= 2000) {
                long E = 0, M = 0;
                for (int i = 0; i < L; i++)
                    for (int j = 0; j < L; j++) {
                        E -= s[i * L + j] * (s[((i + 1) % L) * L + j] + s[i * L + (j + 1) % L]);
                        M += s[i * L + j];
                    }
                sumE += E;
                sumE2 += (double)E * E;
                sumM += labs(M);
                measures++;
            }
        }
        double meanE = sumE / measures;
        mags[t] = sumM / measures / N;
        energies[t] = meanE / N;
        heats[t] = (sumE2 / measures - meanE * meanE) / (T * T) / N;
    }
}

/* Mean and per-spin specific heat of one Metropolis run (course protocol). */
static double run_C(int L, double T, int neq, int nmeas, double *series)
{
    Ising *m = ising_new(L, T);
    for (int i = 0; i < neq; i++) METROPOLIS.sweep(&METROPOLIS, m);
    for (int i = 0; i < nmeas; i++) {
        METROPOLIS.sweep(&METROPOLIS, m);
        series[i] = ising_E(m);
    }
    double C = series_var(series, nmeas) / (T * T) / m->N;
    ising_free(m);
    return C;
}

/* Integrated autocorrelation time of |M| per spin at temperature T. */
static double tau_absM(const Sampler *smp, int L, double T, int neq, long n, double *series)
{
    Ising *m = ising_new(L, T);
    for (int i = 0; i < neq; i++) smp->sweep(smp, m);
    for (long i = 0; i < n; i++) {
        smp->sweep(smp, m);
        series[i] = fabs(ising_M(m)) / m->N;
    }
    ising_free(m);
    return tau_int(series, n);
}

/* ======================================================================== */
int main(void)
{
    static DOS d3, d4, d5;
    dos_enumerate(&d3, 3);
    dos_enumerate(&d4, 4);
    dos_enumerate(&d5, 5);

    /* ------------------------------------------------------------------ */
    example("10.1", "energies and local fields on the 4x4 torus");
    {
        Ising *m = ising_new(4, 1.0);
        double Eup = ising_E(m);
        for (int i = 0; i < 16; i++) m->s[i] = ((i / 4 + i % 4) % 2) ? 1 : -1;
        double Ecb = ising_E(m);
        printf("N = 16, bonds = 32, E(all up) = %.0f, E(checkerboard) = %.0f\n", Eup, Ecb);
        CHECK_CLOSE(Eup, -32, 0, "ground state E = -2N");
        CHECK_CLOSE(Ecb, 32, 0, "checkerboard E = +2N");
        /* distribution of dE over all 2^16 states and 16 sites */
        double cnt[5] = { 0 };
        for (uint64_t st = 0; st < (1u << 16); st++) {
            for (int k = 0; k < 16; k++) m->s[k] = (st >> k) & 1 ? 1 : -1;
            for (int i = 0; i < 16; i++) cnt[(2 * m->s[i] * ising_nbsum(m, i) + 8) / 4] += 1;
        }
        const double binom[5] = { 1, 4, 6, 4, 1 };
        printf("dE over all states and sites: ");
        for (int k = 0; k < 5; k++) {
            double frac = cnt[k] / (65536.0 * 16);
            printf("%+d: %.4f%s", 4 * k - 8, frac, k < 4 ? ", " : "\n");
            CHECK_CLOSE(frac, binom[k] / 16, 1e-15, "dE fractions are binomial(4)/16");
        }
        ising_free(m);
    }

    /* ------------------------------------------------------------------ */
    example("10.2", "partition function of the 3x3 torus at T = 2");
    {
        double T = 2.0, h = 1e-5;
        Thermo t = dos_thermo(&d3, T);
        /* -d lnZ / d beta by central differences in beta */
        double b = 1 / T;
        double dlnZ = (dos_thermo(&d3, 1 / (b + h)).lnZ - dos_thermo(&d3, 1 / (b - h)).lnZ) / (2 * h);
        double dU = (dos_thermo(&d3, T + h).u - dos_thermo(&d3, T - h).u) / (2 * h);
        printf("ln Z = %.10f, F/N = %.10f\n", t.lnZ, t.f);
        printf("<E>/N direct = %.8f, -dlnZ/dbeta / N = %.8f\n", t.u, -dlnZ / 9);
        printf("C/N as variance = %.8f, as dU/dT = %.8f\n", t.c, dU);
        CHECK_CLOSE(-dlnZ / 9, t.u, 1e-8, "<E> = -d lnZ/d beta");
        CHECK_CLOSE(dU, t.c, 1e-7, "C = variance / T^2 = dU/dT");
        /* direct sum over the 512 states as a second method */
        double Z = 0;
        for (unsigned st = 0; st < 512; st++) Z += exp(-lattice_energy_bits(st, 3) / T);
        CHECK_CLOSE(log(Z), t.lnZ, 1e-13, "ln Z from g(E) equals the direct sum");
    }

    /* ------------------------------------------------------------------ */
    example("10.3", "density of states of the 4x4 torus");
    {
        double total = 0, sym = 0;
        printf("  E    g(E)\n");
        for (int b = 0; b <= 32; b++) {
            double g = dos_gE(&d4, b);
            total += g;
            sym = fmax(sym, fabs(g - dos_gE(&d4, 32 - b)));
            if (g && b <= 16) printf("%4d  %6.0f\n", -32 + 2 * b, g);
        }
        printf("sum of g(E) = %.0f, max |g(E) - g(-E)| = %.0f\n", total, sym);
        CHECK_CLOSE(total, 65536, 0, "g sums to 2^16");
        CHECK_CLOSE(sym, 0, 0, "g(E) = g(-E) (bipartite lattice)");
        CHECK_CLOSE(dos_gE(&d4, 0), 2, 0, "g(-32) = 2");
        CHECK_CLOSE(dos_gE(&d4, 2), 0, 0, "g(-28) = 0");
        CHECK_CLOSE(dos_gE(&d4, 4), 2 * 16, 0, "g(-24) = 2N (one flipped spin)");
        CHECK_CLOSE(dos_gE(&d4, 6), 2 * 32, 0, "g(-20) = 2 x 2N (flipped adjacent pair)");
        CHECK_CLOSE(dos_gE(&d4, 16), 20524, 0, "g(0) = 20524");
    }

    /* ------------------------------------------------------------------ */
    double Tpk4, Cpk4;
    example("10.4", "exact specific-heat peak of the 4x4 torus");
    {
        dos_cpeak(&d4, 1.5, 3.5, &Tpk4, &Cpk4);
        double u25 = dos_thermo(&d4, 2.5).u;
        printf("C/N peak %.4f at T = %.4f (%.1f%% above Tc = %.4f)\n",
               Cpk4, Tpk4, 100 * (Tpk4 / TC - 1), TC);
        printf("<E>/N at T = 2.5: %.6f\n", u25);
        /* second method: grid scan with step 1e-4 as in THEORY.md */
        double Tg = 0, Cg = 0;
        for (int it = 0; it <= 20000; it++) {
            double T = 1.5 + 1e-4 * it, c = dos_thermo(&d4, T).c;
            if (c > Cg) { Cg = c; Tg = T; }
        }
        CHECK_CLOSE(Tpk4, Tg, 1e-4, "golden section agrees with the grid scan");
        CHECK_CLOSE(Cpk4, 0.8165, 5e-5, "C peak 0.8165");
        CHECK_CLOSE(Tpk4, 2.4390, 5e-5, "T peak 2.4390");
        /* <E> at 2.5 directly from all 65536 states */
        double Z = 0, E1 = 0;
        for (uint64_t st = 0; st < 65536; st++) {
            int E = lattice_energy_bits(st, 4);
            double w = exp(-(E + 32) / 2.5);
            Z += w;
            E1 += w * E;
        }
        CHECK_CLOSE(E1 / Z / 16, u25, 1e-11, "<E>/N from g(E) equals the direct sum");
        CHECK_CLOSE(u25, -1.379116, 5e-7, "<E>/N at 2.5");
    }

    /* ------------------------------------------------------------------ */
    example("10.5", "cancellation in <E^2> - <E>^2");
    {
        printf("  T     Var(E)       <E^2>/Var   rel. error: float naive  double naive  float two-pass\n");
        const double Ts[3] = { 1.0, 0.7, 0.5 };
        for (int k = 0; k < 3; k++) {
            double T = Ts[k];
            Thermo t = dos_thermo(&d4, T);
            float Zf = 0, e1 = 0, e2 = 0, v2 = 0;
            double Zd = 0, d1 = 0, d2 = 0;
            for (int b = 0; b <= 32; b++) {
                double g = dos_gE(&d4, b);
                if (!g) continue;
                double E = -32 + 2 * b, w = g * exp(-(E + 32) / T);
                Zf += (float)w;
                e1 += (float)w * (float)E;
                e2 += (float)w * (float)E * (float)E;
                Zd += w;
                d1 += w * E;
                d2 += w * E * E;
            }
            e1 /= Zf;
            e2 /= Zf;
            for (int b = 0; b <= 32; b++) {                 /* second pass, in float */
                double g = dos_gE(&d4, b);
                if (!g) continue;
                float E = (float)(-32 + 2 * b), w = (float)(g * exp(-(E + 32) / T));
                v2 += w * (E - e1) * (E - e1);
            }
            v2 /= Zf;
            double naive_f = (double)(e2 - e1 * e1), naive_d = d2 / Zd - (d1 / Zd) * (d1 / Zd);
            double kappa = (d2 / Zd) / t.varE;
            double rf = fabs(naive_f - t.varE) / t.varE, rd = fabs(naive_d - t.varE) / t.varE;
            double r2 = fabs(v2 - t.varE) / t.varE;
            printf("%4.1f  %.4e  %10.3e   %9.1e  %12.1e  %14.1e\n", T, t.varE, kappa, rf, rd, r2);
            /* the cancellation amplifies the rounding error by about kappa */
            CHECK(rf > 1000 * FLT_EPSILON && rf < 10 * FLT_EPSILON * kappa,
                  "float naive loses >= 3 digits, bounded by kappa eps_float at T = %.1f", T);
            CHECK(rd < 100 * DBL_EPSILON * kappa, "double naive error <= kappa eps_double");
            CHECK(r2 < 1e-5, "two-pass variance accurate in float");
            double h = 1e-4;
            double dU = (dos_thermo(&d4, T + h).u - dos_thermo(&d4, T - h).u) / (2 * h) * 16 * T * T;
            CHECK_CLOSE(t.varE, dU, 1e-6, "Var(E) = T^2 dU/dT");
        }
    }

    /* ------------------------------------------------------------------ */
    example("10.6", "a single spin in a field: the two-state chain");
    {
        double h = 1.0, T = 2.0;
        double piu = 1 / (1 + exp(-2 * h / T));            /* Boltzmann */
        /* Metropolis: up -> down costs 2h, down -> up is downhill */
        double a = exp(-2 * h / T), b = 1.0;
        double pis = b / (a + b), lam = 1 - a - b;
        /* Glauber */
        double ag = 1 / (1 + exp(2 * h / T)), bg = 1 / (1 + exp(-2 * h / T));
        double lamg = 1 - ag - bg;
        printf("Boltzmann pi_up = %.6f; Metropolis stationary pi_up = %.6f, lambda_2 = %.6f\n",
               piu, pis, lam);
        printf("Glauber stationary pi_up = %.6f, lambda_2 = %.1e\n", bg / (ag + bg), fabs(lamg));
        CHECK_CLOSE(pis, piu, 1e-15, "Metropolis two-state chain is stationary at Boltzmann");
        CHECK_CLOSE(bg / (ag + bg), piu, 1e-15, "Glauber two-state chain is stationary at Boltzmann");
        CHECK_CLOSE(lam, -exp(-1.0), 1e-15, "Metropolis lambda_2 = -e^{-2h/T}");
        CHECK(fabs(lamg) < 1e-15, "Glauber lambda_2 = 0: exact in one step");
        /* iterate p_{n+1} = p_n P from all-down: error shrinks by |lambda_2| */
        double p = 0, e0 = fabs(p - piu);
        for (int n = 0; n < 10; n++) p = p * (1 - a) + (1 - p) * b;
        printf("after 10 Metropolis steps from 'down': |p - pi| = %.3e = |lambda_2|^10 x %.6f\n",
               fabs(p - piu), e0);
        CHECK_CLOSE(fabs(p - piu), pow(fabs(lam), 10) * e0, 1e-15, "error decays as lambda_2^n");
    }

    /* ------------------------------------------------------------------ */
    torus3_setup(2.0);
    example("10.7", "detailed balance on the 3x3 torus, every pair of states");
    {
        const accept_fn rules[2] = { acc_metropolis, acc_glauber };
        const char *rname[2] = { "Metropolis", "Glauber (heat bath)" };
        for (int rr = 0; rr < 2; rr++) {
            double db = 0, stat = 0;
            for (unsigned j = 0; j < NS3; j++) {
                double inflow = 0, stay = 1;
                for (int k = 0; k < N3; k++) {
                    unsigned i = j ^ (1u << k);
                    double Pij = rules[rr](E3[j] - E3[i], 2.0) / N3;   /* i -> j */
                    double Pji = rules[rr](E3[i] - E3[j], 2.0) / N3;   /* j -> i */
                    db = fmax(db, fabs(pi3[i] * Pij - pi3[j] * Pji));
                    inflow += pi3[i] * Pij;
                    stay -= Pji;
                }
                stat = fmax(stat, fabs(inflow + pi3[j] * stay - pi3[j]));
            }
            printf("random-site %s: max |pi_i P_ij - pi_j P_ji| = %.1e, max |(pi P)_j - pi_j| = %.1e\n",
                   rname[rr], db, stat);
            CHECK(db < 1e-17 && stat < 1e-16, "%s satisfies detailed balance and stationarity",
                  rname[rr]);
        }
    }

    /* ------------------------------------------------------------------ */
    example("10.8", "the Metropolis acceptance table");
    {
        Ising *m = ising_new(4, 2.0), *mc = ising_new(4, TC);
        printf("dE:          -8      -4       0       4       8\n");
        printf("T = 2.00: ");
        for (int dE = -8; dE <= 8; dE += 4) printf(" %7.5f", fmin(1, m->w[dE + 8]));
        printf("\nT = Tc:   ");
        for (int dE = -8; dE <= 8; dE += 4) printf(" %7.5f", fmin(1, mc->w[dE + 8]));
        printf("\n");
        CHECK_CLOSE(m->w[12], exp(-2.0), 1e-15, "a(4) = e^-2 at T = 2");
        CHECK_CLOSE(m->w[16], exp(-4.0), 1e-15, "a(8) = e^-4 at T = 2");
        /* at Tc: e^{-4/Tc} = (sqrt2 - 1)^2 since e^{-2Kc} = sqrt2 - 1 */
        CHECK_CLOSE(mc->w[12], pow(sqrt(2.0) - 1, 2), 1e-14, "a(4) at Tc = (sqrt2-1)^2");
        CHECK_CLOSE(mc->w[16], pow(sqrt(2.0) - 1, 4), 1e-14, "a(8) at Tc = (sqrt2-1)^4");
        ising_free(m);
        ising_free(mc);
    }

    /* ------------------------------------------------------------------ */
    example("10.9", "a sequential sweep: global but not detailed balance");
    {
        double *S = xcalloc((size_t)NS3 * NS3, sizeof *S), *S2 = xcalloc((size_t)NS3 * NS3, sizeof *S2);
        for (unsigned i = 0; i < NS3; i++) S[i * NS3 + i] = 1;
        for (int k = 0; k < N3; k++) {         /* S <- S K_k, site k visited k-th */
            for (unsigned i = 0; i < NS3; i++)
                for (unsigned j = 0; j < NS3; j++) {
                    unsigned jf = j ^ (1u << k);
                    double a_in = acc_metropolis(E3[j] - E3[jf], 2.0);    /* jf -> j */
                    double a_out = acc_metropolis(E3[jf] - E3[j], 2.0);   /* j -> jf */
                    S2[i * NS3 + j] = S[i * NS3 + j] * (1 - a_out) + S[i * NS3 + jf] * a_in;
                }
            double *t = S; S = S2; S2 = t;
        }
        double gb = 0, dbv = 0, rows = 0;
        for (unsigned j = 0; j < NS3; j++) {
            double in = 0, rs = 0;
            for (unsigned i = 0; i < NS3; i++) {
                in += pi3[i] * S[i * NS3 + j];
                rs += S[j * NS3 + i];
                dbv = fmax(dbv, fabs(pi3[i] * S[i * NS3 + j] - pi3[j] * S[j * NS3 + i]));
            }
            gb = fmax(gb, fabs(in - pi3[j]));
            rows = fmax(rows, fabs(rs - 1));
        }
        printf("sequential sweep (9 sites in order): global balance error %.1e, "
               "detailed-balance violation %.1e\n", gb, dbv);
        CHECK(gb < 1e-15, "sequential sweep preserves pi");
        CHECK(dbv > 1e-4, "sequential sweep is not reversible");
        CHECK(rows < 1e-13, "sweep matrix is stochastic");
        free(S);
        free(S2);
    }

    /* ------------------------------------------------------------------ */
    double u25_exact = dos_thermo(&d4, 2.5).u;
    example("10.10", "Metropolis and heat bath against the exact 4x4 energy");
    {
        const Sampler *smp[2] = { &METROPOLIS, &GLAUBER };
        const long n = 200000;
        double *x = xcalloc(n, sizeof *x);
        rng_seed(7);
        printf("exact <E>/N at T = 2.5: %.6f\n", u25_exact);
        for (int k = 0; k < 2; k++) {
            Ising *m = ising_new(4, 2.5);
            for (int i = 0; i < 2000; i++) smp[k]->sweep(smp[k], m);
            m->accepted = 0;
            for (long i = 0; i < n; i++) {
                smp[k]->sweep(smp[k], m);
                x[i] = ising_E(m) / 16;
            }
            double mu = series_mean(x, n), tau = tau_int(x, n);
            double err = sqrt(series_var(x, n) * 2 * tau / n);
            double acc = (double)m->accepted / (16.0 * n);
            printf("%-10s <E>/N = %.5f +- %.5f (%+.1f sigma), acceptance %.3f, tau_E = %.2f sweeps\n",
                   smp[k]->name, mu, err, (mu - u25_exact) / err, acc, tau);
            CHECK(fabs(mu - u25_exact) < 3 * err, "%s within 3 sigma of exact", smp[k]->name);
            ising_free(m);
        }
        free(x);
    }

    /* ------------------------------------------------------------------ */
    example("10.11", "high-temperature expansion of the 4x4 torus");
    {
        /* Edges: horizontal (r,c)-(r,c+1) id = r*4+c, vertical (r,c)-(r+1,c) id = 16+r*4+c.
         * Cycle space basis: 15 plaquettes + one horizontal and one vertical winding loop. */
        uint32_t basis[17];
        int nb = 0;
        for (int r = 0; r < 4; r++)
            for (int c = 0; c < 4; c++) {
                if (r == 3 && c == 3) continue;          /* the 16th is dependent */
                uint32_t p = 0;
                p |= 1u << (r * 4 + c);                  /* top    */
                p |= 1u << (((r + 1) % 4) * 4 + c);      /* bottom */
                p |= 1u << (16 + r * 4 + c);             /* left   */
                p |= 1u << (16 + r * 4 + (c + 1) % 4);   /* right  */
                basis[nb++] = p;
            }
        basis[nb++] = 0xFu;                              /* row 0 horizontal loop */
        basis[nb++] = (1u << 16) | (1u << 20) | (1u << 24) | (1u << 28);   /* column 0 */
        double n_k[33] = { 0 };
        uint32_t cur = 0;
        n_k[0] = 1;
        for (uint32_t k = 1; k < (1u << 17); k++) {      /* Gray code over the basis */
            cur ^= basis[__builtin_ctz(k)];
            n_k[__builtin_popcount(cur)] += 1;
        }
        /* brute-force count of even 4-edge subgraphs: all C(32,4) subsets */
        long brute4 = 0;
        for (int a = 0; a < 32; a++)
            for (int b = a + 1; b < 32; b++)
                for (int c = b + 1; c < 32; c++)
                    for (int e = c + 1; e < 32; e++) {
                        uint32_t sub = (1u << a) | (1u << b) | (1u << c) | (1u << e);
                        int deg[16] = { 0 }, ok = 1;
                        for (int q = 0; q < 32; q++) {
                            if (!((sub >> q) & 1)) continue;
                            int r = (q % 16) / 4, cc = q % 4;
                            int u = r * 4 + cc;
                            int v = q < 16 ? r * 4 + (cc + 1) % 4 : ((r + 1) % 4) * 4 + cc;
                            deg[u]++;
                            deg[v]++;
                        }
                        for (int q = 0; q < 16; q++) if (deg[q] % 2) ok = 0;
                        brute4 += ok;
                    }
        double T = 2.5, K = 1 / T, t = tanh(K), poly = 0, total = 0;
        for (int k = 0; k <= 32; k++) { poly += n_k[k] * pow(t, k); total += n_k[k]; }
        double lnZ_ht = 16 * log(2.0) + 32 * log(cosh(K)) + log(poly);
        printf("even subgraphs: %.0f = 2^17; n_0..n_8 = %.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f\n",
               total, n_k[0], n_k[1], n_k[2], n_k[3], n_k[4], n_k[5], n_k[6], n_k[7], n_k[8]);
        printf("T = 2.5: ln Z (loop expansion) = %.12f, ln Z (g(E)) = %.12f\n",
               lnZ_ht, dos_thermo(&d4, T).lnZ);
        CHECK_CLOSE(total, 131072, 0, "cycle space has 2^17 elements");
        CHECK_CLOSE(n_k[4], (double)brute4, 0, "n_4 agrees with brute force over C(32,4)");
        CHECK_CLOSE(n_k[4], 24, 0, "n_4 = 16 plaquettes + 8 winding lines");
        CHECK_CLOSE(lnZ_ht, dos_thermo(&d4, T).lnZ, 1e-13, "high-T expansion is exact on the torus");
    }

    /* ------------------------------------------------------------------ */
    example("10.12", "Kramers-Wannier duality and the self-dual point");
    {
        double K = 0.3, Ks = -0.5 * log(tanh(K));          /* tanh K* = e^{-2K} */
        double Kc = 0.5 * log(1 + sqrt(2.0)), Tc = 1 / Kc;
        printf("K = 0.3 -> K* = %.10f, sinh(2K) sinh(2K*) = %.15f\n", Ks, sinh(2 * K) * sinh(2 * Ks));
        printf("Kc = %.10f, Tc = %.10f, sinh(2/Tc) = %.15f, tanh Kc = %.10f = sqrt2 - 1\n",
               Kc, Tc, sinh(2.0 / Tc), tanh(Kc));
        CHECK_CLOSE(sinh(2 * K) * sinh(2 * Ks), 1.0, 1e-14, "duality relation");
        CHECK_CLOSE(-0.5 * log(tanh(Ks)), K, 1e-14, "duality is an involution");
        CHECK_CLOSE(sinh(2.0 / Tc), 1.0, 1e-15, "self-dual point");
        CHECK_CLOSE(Tc, TC, 1e-15, "Tc = 2.2691853142");
        CHECK_CLOSE(tanh(Kc), sqrt(2.0) - 1, 1e-15, "tanh Kc = sqrt2 - 1");
        CHECK_CLOSE(exp(-2 * Kc), sqrt(2.0) - 1, 1e-15, "e^{-2Kc} = sqrt2 - 1");
        /* low-T counts g/2 versus high-T counts n_k on the torus */
        printf("domain-wall polygons g(-32+2k)/2 for k = 0, 4, 6, 8: %.0f %.0f %.0f %.0f\n",
               dos_gE(&d4, 0) / 2, dos_gE(&d4, 4) / 2, dos_gE(&d4, 6) / 2, dos_gE(&d4, 8) / 2);
        CHECK_CLOSE(dos_gE(&d4, 4) / 2, 16, 0, "16 single-spin walls");
        CHECK_CLOSE(dos_gE(&d4, 6) / 2, 32, 0, "32 dimer walls");
    }

    /* ------------------------------------------------------------------ */
    example("10.13", "Onsager's internal energy");
    {
        printf("u(2.0) = %.6f, u(Tc) = %.6f = -sqrt2, u(3.0) = %.6f\n",
               onsager_u(2.0), onsager_u(TC), onsager_u(3.0));
        CHECK_CLOSE(onsager_u(TC), -sqrt(2.0), 1e-15, "u(Tc) = -sqrt 2");
        CHECK_CLOSE(onsager_u(TC * (1 - 1e-9)), -sqrt(2.0), 1e-6, "u continuous at Tc");
        /* high-temperature series: u = -2 tanh K (1 + O(t^2)) ; check at T = 50 */
        double th = tanh(0.02);
        CHECK_CLOSE(onsager_u(50.0),
                    -2 * th - (4 * pow(th, 3) + 12 * pow(th, 5)) * (1 - th * th), 1e-10,
                    "high-T series lnZ/N = ln2 + 2 ln cosh K + t^4 + 2 t^6 + ...");
        CHECK_CLOSE(onsager_u(0.5), -2.0, 1e-5, "low-T limit u -> -2");
        /* second method: differentiate Onsager's free energy integral */
        for (int k = 0; k < 2; k++) {
            double T = k ? 3.0 : 2.0, K = 1 / T, dK = 1e-4;
            double uq = -(onsager_lnZ_per_spin(K + dK, 400) - onsager_lnZ_per_spin(K - dK, 400)) / (2 * dK);
            CHECK_CLOSE(uq, onsager_u(T), 1e-7, "u = -d(-beta f)/dK from the double integral");
        }
        printf("-beta f from the double integral at T = 3.0: %.6f (ln 2 = %.6f at T = inf)\n",
               onsager_lnZ_per_spin(1 / 3.0, 400), log(2.0));
        rng_seed(11);
        const double Ts[2] = { 2.0, 3.0 };
        const int n = 4000;
        double *x = xcalloc(n, sizeof *x);
        for (int k = 0; k < 2; k++) {
            Ising *m = ising_new(32, Ts[k]);
            for (int i = 0; i < 1000; i++) METROPOLIS.sweep(&METROPOLIS, m);
            for (int i = 0; i < n; i++) {
                METROPOLIS.sweep(&METROPOLIS, m);
                x[i] = ising_E(m) / m->N;
            }
            double mu = series_mean(x, n), err = sqrt(series_var(x, n) * 2 * tau_int(x, n) / n);
            printf("32x32 Metropolis T = %.1f: <E>/N = %.4f +- %.4f, Onsager %.4f\n",
                   Ts[k], mu, err, onsager_u(Ts[k]));
            CHECK_CLOSE(mu, onsager_u(Ts[k]), 0.005, "32x32 energy close to Onsager");
            ising_free(m);
        }
        free(x);
    }

    /* ------------------------------------------------------------------ */
    example("10.14", "spontaneous magnetization and beta = 1/8");
    {
        rng_seed(2024);
        Ising *m = ising_new(32, 2.0);
        double sm = 0;
        for (int i = 0; i < 1000; i++) METROPOLIS.sweep(&METROPOLIS, m);
        for (int i = 0; i < 5000; i++) {
            METROPOLIS.sweep(&METROPOLIS, m);
            sm += fabs(ising_M(m)) / m->N;
        }
        printf("T = 2.0: <|M|> (32x32 Metropolis) = %.4f, Onsager-Yang = %.4f\n",
               sm / 5000, onsager_M(2.0));
        CHECK_CLOSE(sm / 5000, onsager_M(2.0), 0.01, "MC magnetization matches Onsager-Yang");
        CHECK_CLOSE(sm / 5000 / onsager_M(2.0), 1.002, 5e-4, "0.2%");
        ising_free(m);
        printf("M(T): T = 1.5 %.4f, 2.0 %.4f, 2.2 %.4f, 2.26 %.4f\n",
               onsager_M(1.5), onsager_M(2.0), onsager_M(2.2), onsager_M(2.26));
        double t1 = 1e-6, t2 = 1e-7;
        double slope = log(onsager_M(TC * (1 - t1)) / onsager_M(TC * (1 - t2))) / log(t1 / t2);
        printf("d ln M / d ln(1 - T/Tc) at 1 - T/Tc ~ 1e-6: %.5f\n", slope);
        CHECK_CLOSE(slope, 0.125, 1e-4, "beta = 1/8");
        CHECK_CLOSE(onsager_M(2.0), 0.9113, 5e-5, "M(2.0) = 0.9113");
    }

    /* ------------------------------------------------------------------ */
    double ctemps[9], cmags[9], cener[9], cheats[9];
    example("10.15", "the course's 16x16 temperature scan");
    {
        course_scan(ctemps, cmags, cener, cheats);
        printf("   T    <|M|>/N   <E>/N     C/N   Onsager M   Onsager u\n");
        int pk = 0;
        for (int t = 0; t < 9; t++) {
            printf("%5.2f  %7.4f  %8.4f  %6.4f   %7.4f    %8.4f\n", ctemps[t], cmags[t], cener[t],
                   cheats[t], onsager_M(ctemps[t]), onsager_u(ctemps[t]));
            if (cheats[t] > cheats[pk]) pk = t;
        }
        printf("C peak on the grid at T = %.2f; Tc = %.4f\n", ctemps[pk], TC);
        /* main.c's published run (out/ising.dat) */
        CHECK_CLOSE(cmags[0], 0.9863, 5e-5, "reproduces course |M|(1.5)");
        CHECK_CLOSE(cmags[8], 0.1244, 5e-5, "reproduces course |M|(3.5)");
        CHECK_CLOSE(cheats[3], 1.3895, 5e-5, "reproduces course C(2.25)");
        CHECK_CLOSE(ctemps[pk], 2.25, 0, "peak at 2.25");
        CHECK(fabs(ctemps[pk] - TC) <= 0.125, "peak within half a grid step of Tc");
        CHECK_CLOSE(cmags[0], onsager_M(1.5), 0.002, "|M|(1.5) matches Onsager-Yang");
        CHECK_CLOSE(cener[0], onsager_u(1.5), 0.002, "u(1.5) matches Onsager");
        CHECK_CLOSE(cener[8], onsager_u(3.5), 0.01, "u(3.5) matches Onsager");
        int far[5] = { 0, 1, 6, 7, 8 };
        for (int k = 0; k < 5; k++)
            CHECK(fabs(cener[far[k]] - onsager_u(ctemps[far[k]])) < 0.005, "few thousandths far from Tc");
        CHECK_CLOSE(cener[3] - onsager_u(2.25), -0.031, 0.002, "0.03 in u near Tc");
        CHECK_CLOSE(cmags[3] - onsager_M(2.25), 0.081, 0.002, "0.08 in |M| near Tc");
    }

    /* ------------------------------------------------------------------ */
    double Tp[3], Cp[3];
    example("10.16", "exact finite-size specific-heat peaks, L = 3, 4, 5");
    {
        const DOS *ds[3] = { &d3, &d4, &d5 };
        printf(" L   T_peak   (T_peak - Tc) L   C_peak\n");
        for (int k = 0; k < 3; k++) {
            dos_cpeak(ds[k], 1.5, 4.0, &Tp[k], &Cp[k]);
            printf("%2d   %.4f   %.4f            %.4f\n", k + 3, Tp[k], (Tp[k] - TC) * (k + 3), Cp[k]);
        }
        double A = 8 * pow(0.5 * log(1 + sqrt(2.0)), 2) / M_PI;
        double slope = (Cp[2] - Cp[1]) / log(5.0 / 4.0);
        printf("dC_peak/d ln L (L = 4 -> 5) = %.3f; Onsager amplitude 8 Kc^2 / pi = %.4f\n", slope, A);
        CHECK(Tp[0] > Tp[1] && Tp[1] > Tp[2] && Tp[2] > TC, "peak moves down toward Tc");
        CHECK(Cp[0] < Cp[1] && Cp[1] < Cp[2], "peak grows with L");
        CHECK_CLOSE(A, 0.4945, 5e-5, "log amplitude 0.4945");
        CHECK_CLOSE(Tp[1], Tpk4, 1e-6, "L = 4 peak as in Example 10.4");
        CHECK(fabs(slope - A) < 0.15, "growth rate near the Onsager log amplitude");
        CHECK_CLOSE(slope / A, 1.12, 0.01, "within 12%");
    }

    /* ------------------------------------------------------------------ */
    example("10.17", "Binder cumulant crossings");
    {
        double x34 = binder_cross(&d3, &d4, 1.8, 3.0), x45 = binder_cross(&d4, &d5, 1.8, 3.0);
        printf("U at T = 1.5: %.4f %.4f %.4f;  at T = 5: %.4f %.4f %.4f  (L = 3, 4, 5)\n",
               binder(&d3, 1.5), binder(&d4, 1.5), binder(&d5, 1.5),
               binder(&d3, 5.0), binder(&d4, 5.0), binder(&d5, 5.0));
        printf("U at Tc: %.4f %.4f %.4f\n", binder(&d3, TC), binder(&d4, TC), binder(&d5, TC));
        printf("crossings: U3 = U4 at T = %.4f (%+.2f%%), U4 = U5 at T = %.4f (%+.2f%%)\n",
               x34, 100 * (x34 / TC - 1), x45, 100 * (x45 / TC - 1));
        printf("compare C peaks: %+.1f%% (L = 4), %+.1f%% (L = 5)\n",
               100 * (Tp[1] / TC - 1), 100 * (Tp[2] / TC - 1));
        CHECK(fabs(x45 - TC) < fabs(Tp[2] - TC) / 2, "Binder crossing closer than C peak");
        CHECK(fabs(x45 - TC) < fabs(x34 - TC), "crossings approach Tc as L grows");
        CHECK(fabs(binder(&d5, 1.5) - 2.0 / 3) < 0.01, "U -> 2/3 in the ordered phase");
        CHECK_CLOSE(fabs(Tp[2] - TC) / fabs(x45 - TC), 2.5, 0.01, "2.5 times closer");
        CHECK(binder(&d5, 5.0) < binder(&d4, 5.0), "U falls toward 0 with L at high T");
        /* sanity: at T = infinity, spins independent, U = 1 - (3N^2 - 2N)/(3N^2) = 2/(3N) */
        CHECK_CLOSE(binder(&d5, 1e9), 2.0 / (3 * 25), 1e-6, "U(T = inf) = 2/(3N)");
    }

    /* ------------------------------------------------------------------ */
    example("10.18", "testing the autocorrelation estimator on AR(1)");
    {
        rng_seed(99);
        const long n = 1000000;
        const double phi = 0.9;
        double *x = xcalloc(n, sizeof *x), y = 0;
        for (long i = 0; i < n; i++) {
            double g = sqrt(-2 * log(1 - rng_uniform())) * cos(2 * M_PI * rng_uniform());
            y = phi * y + g;
            x[i] = y;
        }
        double tau = tau_int(x, n), exact = (1 + phi) / (2 * (1 - phi));
        double eb = blocking_error(x, n, 100), en = sqrt(series_var(x, n) / n);
        printf("phi = 0.9: tau_int estimated %.2f, exact (1+phi)/(2(1-phi)) = %.2f\n", tau, exact);
        printf("error of mean: naive %.4f, blocking %.4f, ratio^2 = %.1f = 2 tau\n",
               en, eb, (eb / en) * (eb / en));
        CHECK_CLOSE(tau, exact, 0.05, "tau_int within 5%");
        CHECK_CLOSE((eb / en) * (eb / en), 2 * exact, 0.25, "blocking gives 2 tau within 25%");
        free(x);
    }

    /* ------------------------------------------------------------------ */
    example("10.19", "an honest error bar for the 4x4 energy");
    {
        rng_seed(2024);
        const long n = 1000000;
        double *x = xcalloc(n, sizeof *x);
        Ising *m = ising_new(4, 2.5);
        for (int i = 0; i < 2000; i++) METROPOLIS.sweep(&METROPOLIS, m);
        for (long i = 0; i < n; i++) {
            METROPOLIS.sweep(&METROPOLIS, m);
            x[i] = ising_E(m) / 16;
        }
        double mu = series_mean(x, n), tau = tau_int(x, n), sd = sqrt(series_var(x, n));
        double naive = sd / sqrt((double)n), err = sd * sqrt(2 * tau / n);
        double eb = blocking_error(x, n, 100);
        printf("1e6 sweeps: <E>/N = %.6f, exact %.6f, deviation %.6f\n", mu, u25_exact, mu - u25_exact);
        printf("tau_int(E) = %.2f sweeps; naive error %.6f, corrected %.6f, blocking %.6f\n",
               tau, naive, err, eb);
        CHECK(fabs(mu - u25_exact) < 3 * err, "within 3 corrected sigma of exact");
        CHECK_CLOSE((mu - u25_exact) / naive, 1.25, 0.01, "1.25 naive sigma");
        CHECK_CLOSE((mu - u25_exact) / err, 0.54, 0.01, "0.5 corrected sigma");
        CHECK_CLOSE(sqrt(2 * tau), 2.3, 0.01, "sqrt(2 tau) = 2.3");
        CHECK(fabs(eb / err - 1) < 0.1, "blocking within 10%%");
        CHECK_CLOSE(eb, err, 0.2 * err, "blocking agrees with sqrt(2 tau / n) to 20%");
        CHECK_CLOSE(mu, u25_exact, 5e-3, "Metropolis 4x4 energy within 5e-3");
        ising_free(m);
        free(x);
    }

    /* ------------------------------------------------------------------ */
    double tauE16 = 0;
    example("10.20", "how noisy is the course's specific heat?");
    {
        rng_seed(5);
        const int R = 20, nmeas = 4000;
        double *x = xcalloc(nmeas, sizeof *x), *q = xcalloc(nmeas, sizeof *q), Cs[20];
        double tsum = 0, qsum = 0, ksum = 0;
        for (int r = 0; r < R; r++) {
            Cs[r] = run_C(16, 2.25, 2000, nmeas, x);
            double mu = series_mean(x, nmeas), v = series_var(x, nmeas), m4 = 0;
            for (int i = 0; i < nmeas; i++) {
                q[i] = (x[i] - mu) * (x[i] - mu);
                m4 += q[i] * q[i];
            }
            tsum += tau_int(x, nmeas);
            qsum += tau_int(q, nmeas);
            ksum += m4 / nmeas / (v * v);
        }
        tauE16 = tsum / R;
        double tauQ = qsum / R, kurt = ksum / R;
        double Cm = series_mean(Cs, R), Csd = sqrt(series_var(Cs, R) * R / (R - 1));
        double pred = sqrt((kurt - 1) * 2 * tauQ / nmeas);
        printf("16x16, T = 2.25, %d runs of 2000 + 4000 sweeps: C/N = %.3f, run-to-run spread %.3f (%.1f%%)\n",
               R, Cm, Csd, 100 * Csd / Cm);
        printf("tau_int(E) = %.1f, tau_int((E-<E>)^2) = %.1f sweeps, <dE^4>/<dE^2>^2 = %.2f\n",
               tauE16, tauQ, kurt);
        printf("predicted relative error sqrt((k - 1) 2 tau_sq / n) = %.1f%%; crude sqrt(4 tau_E / n) = %.1f%%\n",
               100 * pred, 100 * sqrt(4 * tauE16 / nmeas));
        CHECK(fabs(Csd / Cm - pred) < 0.35 * pred, "spread matches the prediction within its own 1/sqrt(2R) noise x 2");
        CHECK(fabs(cheats[3] - Cm) < 3 * Csd, "course value consistent with the replicas");
        CHECK_CLOSE((Cm - cheats[3]) / Csd, 0.5, 0.05, "course C 0.5 sigma below the mean");
        CHECK_CLOSE(1 / sqrt(2.0 * (R - 1)), 0.16, 0.01, "uncertainty of a 20-run sd");
        free(x);
        free(q);
    }

    /* ------------------------------------------------------------------ */
    example("10.21", "exact relaxation times from the spectral gap (3x3)");
    {
        const double Ts[3] = { 1.5, TC, 3.0 };
        printf("   T     lambda_M (odd)     tau_M   lambda_E (even)   tau_E   (tau in sweeps)\n");
        double tauM[3], tauE[3];
        for (int k = 0; k < 3; k++) {
            torus3_setup(Ts[k]);
            double rM, rE;
            double lM = slowest_mode(Ts[k], 1, &rM), lE = slowest_mode(Ts[k], 0, &rE);
            tauM[k] = -1 / (N3 * log(lM));
            tauE[k] = -1 / (N3 * log(lE));
            printf("%6.3f  %.10f  %8.2f   %.10f   %6.3f\n", Ts[k], lM, tauM[k], lE, tauE[k]);
            CHECK(rM < 1e-9 && rE < 1e-9, "eigen-residuals small at T = %.3f", Ts[k]);
            CHECK(lM < 1 && lE < 1, "gap is positive");
        }
        CHECK(tauM[0] > tauM[1] && tauM[1] > tauM[2], "magnetization relaxes slower as T falls");
        /* barrier estimate at T = 1.5: reversal needs two straight walls of 3 bonds, dE = 12 */
        printf("tau_M(1.5) / exp(12/1.5) = %.3f\n", tauM[0] / exp(12 / 1.5));
        CHECK(tauM[0] / exp(12 / 1.5) > 0.1 && tauM[0] / exp(12 / 1.5) < 10,
              "low-T relaxation follows the Arrhenius factor e^{dE/T}");
        torus3_setup(2.0);
    }

    /* ------------------------------------------------------------------ */
    double tM8, tM16, tW16;
    double *series = xcalloc(200000, sizeof *series);
    example("10.22", "critical slowing down of Metropolis");
    {
        rng_seed(2024);
        tM8 = tau_absM(&METROPOLIS, 8, TC, 5000, 100000, series);
        tM16 = tau_absM(&METROPOLIS, 16, TC, 5000, 100000, series);
        double z = log(tM16 / tM8) / log(2.0);
        printf("tau_int(|M|) at Tc: L = 8: %.1f sweeps, L = 16: %.1f sweeps\n", tM8, tM16);
        printf("z = log2(tau16 / tau8) = %.2f (literature 2.17)\n", z);
        CHECK(z > 1.8 && z < 2.6, "z near 2");
        printf("independent samples in 4000 sweeps at L = 16: 4000 / (2 tau) = %.0f\n", 4000 / (2 * tM16));
        CHECK_CLOSE(4000 / (2 * tM16), 51, 0.02, "about 50 independent samples");
    }

    /* ------------------------------------------------------------------ */
    example("10.23", "Wolff against exact enumeration (4x4, T = 2.5)");
    {
        rng_seed(31);
        Thermo t = dos_thermo(&d4, 2.5);
        Ising *m = ising_new(4, 2.5);
        for (int i = 0; i < 1000; i++) wolff_cluster(m);
        const long n = 400000;
        double *x = xcalloc(n, sizeof *x), csum = 0, m2 = 0;
        for (long i = 0; i < n; i++) {
            csum += wolff_cluster(m);
            double M = ising_M(m);
            m2 += M * M;
            x[i] = ising_E(m) / 16;
        }
        double mu = series_mean(x, n), err = sqrt(series_var(x, n) * 2 * tau_int(x, n) / n);
        printf("<E>/N = %.5f +- %.5f, exact %.6f\n", mu, err, t.u);
        printf("mean cluster size %.4f; exact <M^2>/N = %.4f; MC <M^2>/N = %.4f\n",
               csum / n, t.m2 / 16, m2 / n / 16);
        CHECK(fabs(mu - t.u) < 3 * err, "Wolff energy within 3 sigma of exact");
        CHECK_CLOSE(csum / n, t.m2 / 16, 0.01, "<|C|> = <M^2>/N");
        CHECK_CLOSE(m2 / n / 16, t.m2 / 16, 0.01, "<M^2> sampled correctly");
        ising_free(m);
        free(x);
    }

    /* ------------------------------------------------------------------ */
    example("10.24", "Wolff at Tc: critical slowing down removed");
    {
        rng_seed(2025);
        double tW8 = tau_absM(&WOLFF, 8, TC, 500, 20000, series);
        tW16 = tau_absM(&WOLFF, 16, TC, 500, 20000, series);
        double tW32 = tau_absM(&WOLFF, 32, TC, 500, 20000, series);
        printf("Wolff tau_int(|M|) at Tc: L = 8: %.2f, L = 16: %.2f, L = 32: %.2f sweeps\n",
               tW8, tW16, tW32);
        printf("Metropolis / Wolff at L = 16: %.0f x\n", tM16 / tW16);
        CHECK(tW16 * 5 < tM16, "Wolff beats Metropolis by > 5x at L = 16");
        CHECK(tW8 < 1 && tW16 < 1 && tW32 < 1, "Wolff tau below one sweep");
        CHECK(tW32 < 2 * tW8, "Wolff tau barely grows with L");
    }

    /* ------------------------------------------------------------------ */
    printf("\n--- Exercise answers\n");
    {
        /* 10.1: largest energy of the 3x3 torus is 2N - 4L = 6 */
        int Emax3 = -100;
        for (unsigned st = 0; st < 512; st++) {
            int E = lattice_energy_bits(st, 3);
            if (E > Emax3) Emax3 = E;
        }
        printf("10.1: E_max(3x3) = %d = 2N - 4L\n", Emax3);
        CHECK(Emax3 == 18 - 12, "odd torus E_max = 2N - 4L");
        /* 10.3: T = infinity: Var(E) = 2N, S/N = ln 2 */
        Thermo ti = dos_thermo(&d4, 1e12);
        printf("10.2: Var(E) at T = inf (4x4) = %.6f = 2N, S/N = %.6f\n", ti.varE, log(65536.0) / 16);
        CHECK_CLOSE(ti.varE, 32, 1e-9, "Var(E) = 2N at infinite T");
        CHECK_CLOSE(log(65536.0) / 16, log(2.0), 1e-15, "S/N = ln 2");
        /* 10.5: cost of enumeration */
        printf("10.5: 2^25 = %.0f, 2^36 = %.3e\n", pow(2, 25), pow(2, 36));
        CHECK_CLOSE(pow(2, 36), 6.872e10, 1e-4, "2^36");
        /* 10.6: low-T specific heat 64/T^2 e^{-8/T} */
        double c05 = dos_thermo(&d4, 0.5).c, c05a = 64 / 0.25 * exp(-16.0);
        printf("10.4: C/N(T = 0.5) exact %.6e, two-level 64/T^2 e^{-8/T} = %.6e, ratio %.4f\n",
               c05, c05a, c05 / c05a);
        CHECK_CLOSE(c05 / c05a, 1.0, 2e-3, "low-T two-level approximation");
        /* 10.10: Peskun: acceptance at dE = 0 */
        printf("10.8: a(0): Metropolis %.1f, Glauber %.1f\n", acc_metropolis(0, 2.5), acc_glauber(0, 2.5));
        CHECK_CLOSE(acc_glauber(0, 2.5), 0.5, 1e-15, "Glauber a(0) = 1/2");
        /* 10.14: n_6 = 2N rectangles + 96 winding loops with one jog */
        printf("10.11: n_6 = 32 + 2 x 4 x (4 x 3) = %d\n", 32 + 2 * 4 * 4 * 3);
        CHECK(32 + 2 * 4 * 4 * 3 == 128, "n_6 = 128");
        /* 10.15 */
        printf("10.10: Kc = ln(1 + sqrt2)/2 = %.7f\n", 0.5 * log(1 + sqrt(2.0)));
        CHECK_CLOSE(0.5 * log(1 + sqrt(2.0)), 0.4406868, 1e-7, "Kc");
        /* 10.16: amplitude of M near Tc: M ~ (8 sqrt2 Kc (1 - T/Tc))^{1/8} */
        double Kc = 0.5 * log(1 + sqrt(2.0)), amp = 8 * sqrt(2.0) * Kc;
        double tt = 1e-7, ratio = onsager_M(TC * (1 - tt)) / pow(amp * tt, 0.125);
        printf("10.12: 8 sqrt2 Kc = %.4f; M / (8 sqrt2 Kc t)^(1/8) at t = 1e-7: %.6f\n", amp, ratio);
        CHECK_CLOSE(amp, 4.9858, 1e-5, "amplitude 4.9858");
        CHECK_CLOSE(ratio, 1.0, 1e-6, "leading behaviour of M near Tc");
        /* 10.17: 16x16 at T = 2.25, long Wolff run: finite-size vs statistical */
        {
            rng_seed(77);
            Ising *m = ising_new(16, 2.25);
            const long n = 40000;
            double *x = xcalloc(n, sizeof *x), *y = xcalloc(n, sizeof *y);
            for (int i = 0; i < 1000; i++) WOLFF.sweep(&WOLFF, m);
            for (long i = 0; i < n; i++) {
                WOLFF.sweep(&WOLFF, m);
                x[i] = ising_E(m) / m->N;
                y[i] = fabs(ising_M(m)) / m->N;
            }
            double ux = series_mean(x, n), ue = sqrt(series_var(x, n) * 2 * tau_int(x, n) / n);
            double mx = series_mean(y, n), me = sqrt(series_var(y, n) * 2 * tau_int(y, n) / n);
            double sdc = sqrt(series_var(x, n));
            double course_err = sdc * sqrt(2 * tauE16 / 4000);
            printf("10.13: 16x16 at T = 2.25 (Wolff, 4e4 sweeps): u = %.4f +- %.4f, |M| = %.4f +- %.4f\n",
                   ux, ue, mx, me);
            printf("       finite-size shift u_16 - u_inf = %.4f, |M|_16 - M_inf = %.4f; course run error in u ~ %.4f\n",
                   ux - onsager_u(2.25), mx - onsager_M(2.25), course_err);
            CHECK_CLOSE(ux - onsager_u(2.25), -0.045, 0.002, "u finite-size shift -0.045");
            CHECK_CLOSE(mx - onsager_M(2.25), 0.096, 0.002, "|M| finite-size shift 0.096");
            CHECK_CLOSE(course_err, 0.017, 0.001, "course u error 0.017");
            CHECK(fabs(ux - cener[3]) < 3 * course_err, "course u(2.25) consistent with long run");
            CHECK(mx - onsager_M(2.25) > 0.05, "|M| finite-size excess");
            CHECK(fabs(mx - cmags[3]) < 0.05, "course |M|(2.25) near the long run");
            ising_free(m);
            free(x);
            free(y);
        }
        /* 10.12: per-spin standard deviation of E at 4x4, T = 2.5 */
        double sd25 = sqrt(dos_thermo(&d4, 2.5).varE) / 16;
        printf("10.9: sd of E/N (4x4, T = 2.5) = %.3f; error from 1e6 sweeps with tau = 2.67: %.4f\n",
               sd25, sd25 * sqrt(2 * 2.67 / 1e6));
        CHECK_CLOSE(sd25, 0.56, 0.01, "sd 0.56");
        /* 10.18: M at 0.99 Tc */
        printf("10.12: M(0.99 Tc) = %.4f, leading form %.4f\n", onsager_M(0.99 * TC),
               pow(amp * 0.01, 0.125));
        CHECK_CLOSE(onsager_M(0.99 * TC), 0.6859, 5e-5, "M(0.99 Tc)");
        CHECK_CLOSE(pow(amp * 0.01, 0.125), 0.6874, 5e-5, "leading form at t = 0.01");
        /* 10.20: U at T = infinity */
        printf("Binder U(T = inf, L = 5) = %.5f = 2/75\n", binder(&d5, 1e12));
        CHECK_CLOSE(binder(&d5, 1e12), 2.0 / 75, 1e-9, "U = 2/(3N)");
        /* 10.21: 1/L extrapolation of the C peaks */
        double Tex = (5 * Tp[2] - 4 * Tp[1]) / (5 - 4);
        printf("10.15: Tc from L = 4, 5 peaks with a 1/L shift: %.3f (%.1f%% off)\n",
               Tex, 100 * (Tex / TC - 1));
        CHECK_CLOSE(Tex, 2.297, 5e-4, "extrapolated Tc");
        /* 10.22: AR(1) */
        printf("10.16: phi = 0.9: tau_exp = %.2f, tau_int = %.2f\n", -1 / log(0.9), 1.9 / 0.2);
        CHECK_CLOSE(-1 / log(0.9), 9.49, 5e-3, "tau_exp");
        /* 10.23: course C error estimate */
        printf("10.17: crude sqrt(4 tau_E / n) with tau_E = %.1f: %.0f%%\n",
               tauE16, 100 * sqrt(4 * tauE16 / 4000));
        CHECK(sqrt(4 * tauE16 / 4000) > 0.1 && sqrt(4 * tauE16 / 4000) < 0.2, "about 15%%");
        /* 10.24: window bias */
        /* discussion: open 4x4 lattice has L^2 - (L-2)^2 border sites; Gray code 7 -> 8 */
        printf("discussion: border sites of an open 4x4 lattice = %d of 16; binary 0111 -> 1000 changes %d bits\n",
               16 - 2 * 2, __builtin_popcount(7 ^ 8));
        CHECK(16 - (4 - 2) * (4 - 2) == 12, "12 of 16 sites on the border");
        CHECK(__builtin_popcount(7 ^ 8) == 4, "binary counter 7 -> 8 flips four bits");
        printf("window bias: e^-6 = %.4f\n", exp(-6.0));
        CHECK_CLOSE(exp(-6.0), 0.0025, 5e-5, "e^-6");
        /* 10.25: L = 64 cost */
        double t64 = tM16 * pow(4.0, 2.17);
        printf("10.18: tau(64) ~ %.0f x 4^2.17 = %.0f sweeps; 1000 samples ~ %.1e sweeps\n",
               tM16, t64, 2 * t64 * 1000);
        CHECK_CLOSE(pow(4.0, 2.17), 20.2, 5e-3, "4^2.17");
        printf("       spin updates %.1e; L = 256 vs 64: 4^4.17 = %.0f\n", 2 * t64 * 1000 * 4096, pow(4.0, 4.17));
        CHECK_CLOSE(2 * t64 * 1000 * 4096 / 1e9, 6.5, 0.01, "6.5e9 updates");
        CHECK(pow(4.0, 4.17) > 300, "more than 300 x");
        /* 10.26: reversal barrier on 16x16 at T = 1.5 */
        printf("10.19: e^(4L/T) for L = 16, T = 1.5: %.1e\n", exp(64 / 1.5));
        CHECK_CLOSE(exp(64 / 1.5) / 1e18, 3.4, 0.01, "e^42.7");
        /* 10.29: Wolff bond probability */
        printf("10.22-10.23: p_add at T = 5: %.3f, at Tc: %.4f = 2 - sqrt2\n", 1 - exp(-0.4), 1 - exp(-2 / TC));
        CHECK_CLOSE(1 - exp(-2 / TC), 2 - sqrt(2.0), 1e-15, "p at Tc = 2 - sqrt2");
        CHECK_CLOSE(1 - exp(-0.4), 0.330, 5e-4, "p at T = 5");
    }

    free(series);
    return book_finish(10);
}
