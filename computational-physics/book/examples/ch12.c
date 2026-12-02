/* ============================================================================
 * ch12.c - worked examples for Chapter 12, Quantum Dynamics: Unitarity and
 * Transmission. Every number the chapter quotes is printed and checked here.
 *
 *   make book-check CH=12
 *
 * Natural units hbar = m = 1. The lattice Hamiltonian is the course's
 * finite-difference H = -(1/2) d^2/dx^2 + V on a uniform grid (main.c,
 * demo_quantum_dynamics). Two propagators share one interface, as in
 * theory_examples.c: Crank-Nicolson (FD Laplacian, Dirichlet walls) and
 * Strang split-operator (spectral kinetic energy, periodic box).
 * ========================================================================== */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "book_check.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void *xcalloc(size_t n, size_t size)
{
    void *p = calloc(n, size);
    if (!p) { perror("calloc"); exit(2); }
    return p;
}

/* ---------------------------------------------------------------------------
 * The lattice Hamiltonian and grid functions
 * ------------------------------------------------------------------------- */

/* out = H psi, H = -(1/2) D2 + V, spacing h, Dirichlet walls (psi = 0 outside). */
static void apply_H(const double *V, int n, double h, const double complex *psi, double complex *out)
{
    double t = 0.5 / (h * h);                       /* hopping amplitude */
    for (int i = 0; i < n; i++) {
        double complex s = (2 * t + V[i]) * psi[i];
        if (i > 0) s -= t * psi[i - 1];
        if (i + 1 < n) s -= t * psi[i + 1];
        out[i] = s;
    }
}

static double norm2(const double complex *psi, int n, double h)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += creal(psi[i] * conj(psi[i]));
    return s * h;
}

/* Probability to the right of xr (> xr) and to the left of xl (< xl), x_i = x0 + i h. */
static double prob_right(const double complex *psi, int n, double x0, double h, double xr)
{
    double s = 0;
    for (int i = 0; i < n; i++) if (x0 + i * h > xr) s += creal(psi[i] * conj(psi[i])) * h;
    return s;
}
static double prob_left(const double complex *psi, int n, double x0, double h, double xl)
{
    double s = 0;
    for (int i = 0; i < n; i++) if (x0 + i * h < xl) s += creal(psi[i] * conj(psi[i])) * h;
    return s;
}

/* <x> and <x^2> on the grid x_i = x0 + i h. */
static void moments_x(const double complex *psi, int n, double x0, double h, double *m1, double *m2)
{
    double a = 0, b = 0, c = 0;
    for (int i = 0; i < n; i++) {
        double x = x0 + i * h, p = creal(psi[i] * conj(psi[i]));
        a += p; b += p * x; c += p * x * x;
    }
    *m1 = b / a; *m2 = c / a;
}

/* Normalized Gaussian packet exp(-(x-xc)^2/(4 sigma^2)) e^{i k0 x}, x_i = x0 + i h.
 * |psi|^2 has standard deviation sigma; |phi(k)|^2 ~ exp(-2 sigma^2 (k-k0)^2). */
static void gaussian(double complex *psi, int n, double x0, double h, double xc, double k0, double sigma)
{
    double s = 0;
    for (int i = 0; i < n; i++) {
        double x = x0 + i * h, g = exp(-(x - xc) * (x - xc) / (4 * sigma * sigma));
        psi[i] = g * cexp(I * k0 * x);
        s += g * g * h;
    }
    for (int i = 0; i < n; i++) psi[i] /= sqrt(s);
}

/* ---------------------------------------------------------------------------
 * Propagators behind one interface (as in theory_examples.c)
 * ------------------------------------------------------------------------- */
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
    for (int i = 0; i < n; i++) {                   /* rhs = (I - i dt H/2) psi */
        rhs[i] = bd[i] * psi[i];
        if (i > 0) rhs[i] -= off * psi[i - 1];
        if (i + 1 < n) rhs[i] -= off * psi[i + 1];
    }
    cp[0] = off / ad[0];                            /* Thomas: (I + i dt H/2) psi = rhs */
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

static double kgrid(int i, int n, double L) { int m = i < n / 2 ? i : i - n; return 2 * M_PI * m / L; }

static Propagator *split_new(int n, double h, double dt, const double *V)
{
    Propagator *P = xcalloc(1, sizeof *P);
    *P = (Propagator){ "split-operator", n, h, dt, split_step, prop_free, NULL, NULL, NULL, NULL };
    P->a = xcalloc((size_t)n, sizeof *P->a); P->b = xcalloc((size_t)n, sizeof *P->b);
    P->c = xcalloc((size_t)n, sizeof *P->c); P->d = NULL;
    double L = n * h;
    for (int i = 0; i < n; i++) {
        double k = kgrid(i, n, L);
        P->a[i] = cexp(-I * V[i] * dt / 2);
        P->b[i] = cexp(-I * k * k / 2 * dt);
        P->c[i] = cexp(-2 * M_PI * I * i / n);
    }
    return P;
}

/* ---------------------------------------------------------------------------
 * Transmission: continuum rectangular barrier and exact lattice transfer
 * ------------------------------------------------------------------------- */

/* Continuum rectangular barrier V0 on [0, w], hbar = m = 1. */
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

/* Exact transmission of the FD lattice Hamiltonian (hopping -1/(2h^2)) at
 * wavenumber k, by transfer from the transmitted side. */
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

/* A barrier of nb lattice points with 4 empty points on either side. */
static double *lattice_barrier(int nb, double V0, int *n)
{
    *n = nb + 8;
    double *V = xcalloc((size_t)*n, sizeof *V);
    for (int i = 4; i < 4 + nb; i++) V[i] = V0;
    return V;
}

/* Average of T over the packet's momentum density exp(-2 sigma^2 (k - k0)^2).
 * mode 0: continuum barrier of width w; mode 1: lattice barrier V[n], spacing h. */
static double packet_average(int mode, double V0, double w, const double *V, int n, double h,
                             double k0, double sigma)
{
    double wsum = 0, s = 0;
    for (int j = 1; j <= 4000; j++) {
        double k = j * 1e-3, wk = exp(-2 * sigma * sigma * (k - k0) * (k - k0));
        wsum += wk;
        s += wk * (mode == 0 ? T_barrier(k * k / 2, V0, w) : T_lattice(V, n, h, k));
    }
    return s / wsum;
}

/* main.c's tunnelling grid: n = 800 on [-40, 40), h = 0.1, barrier test x in [0, 1]. */
enum { MC_N = 800 };
static const double MC_L = 80.0, MC_H = 0.1, MC_DT = 0.005, MC_X0 = -15.0, MC_K0 = 2.0,
                    MC_SIGMA = 2.0, MC_V0 = 2.0;

static int mainc_potential(double *V)
{
    int nbar = 0;
    for (int i = 0; i < MC_N; i++) {
        double x = -MC_L / 2 + i * MC_H;
        V[i] = (x >= 0.0 && x <= 1.0) ? MC_V0 : 0.0;
        nbar += V[i] != 0;
    }
    return nbar;
}

/* Run main.c's experiment with a given dt to time tmax; psi returns the final state. */
static void mainc_run(double dt, long steps, const double *V, double complex *psi)
{
    gaussian(psi, MC_N, -MC_L / 2, MC_H, MC_X0, MC_K0, MC_SIGMA);
    Propagator *P = cn_new(MC_N, MC_H, dt, V);
    for (long s = 0; s < steps; s++) P->step(P, psi);
    P->destroy(P);
}

/* Spectral-ratio experiment: split-operator run on a half-integer grid with a
 * barrier of width exactly 1; returns T(k) on the k grid and the total T. */
static double spectral_ratio_run(int nn, double hh, double dt, long steps, double xc, double k0,
                                 double sigma, double *kk, double *Tk, double *w0out)
{
    const double LL = nn * hh, V0 = 2.0;
    double *VV = xcalloc((size_t)nn, sizeof *VV);
    double complex *ps = xcalloc((size_t)nn, sizeof *ps), *ph0 = xcalloc((size_t)nn, sizeof *ph0);
    for (int i = 0; i < nn; i++) {
        double x = -LL / 2 + (i + 0.5) * hh;
        VV[i] = (x > 0 && x < 1) ? V0 : 0.0;
    }
    gaussian(ps, nn, -LL / 2 + 0.5 * hh, hh, xc, k0, sigma);
    Propagator *P = split_new(nn, hh, dt, VV);
    memcpy(ph0, ps, (size_t)nn * sizeof *ps);
    fft(ph0, nn, P->c, 0);
    for (long s = 0; s < steps; s++) P->step(P, ps);
    double Tsim = 0;
    for (int i = 0; i < nn; i++) {
        double x = -LL / 2 + (i + 0.5) * hh;
        if (x > 1) Tsim += creal(ps[i] * conj(ps[i])) * hh; else ps[i] = 0;
    }
    fft(ps, nn, P->c, 0);
    for (int i = 0; i < nn; i++) {
        kk[i] = kgrid(i, nn, LL);
        w0out[i] = creal(ph0[i] * conj(ph0[i]));
        Tk[i] = w0out[i] > 0 ? creal(ps[i] * conj(ps[i])) / w0out[i] : 0;
    }
    P->destroy(P);
    free(VV); free(ps); free(ph0);
    return Tsim;
}

/* ---------------------------------------------------------------------------
 * Worked examples
 * ------------------------------------------------------------------------- */

static void ex_lattice_spectrum(void)
{
    example("12.1", "Spectrum of the lattice Hamiltonian");
    const int n = MC_N;
    const double h = MC_H;
    double *V = xcalloc((size_t)n, sizeof *V);
    double complex *v = xcalloc((size_t)n, sizeof *v), *Hv = xcalloc((size_t)n, sizeof *Hv);
    double E1 = (1 - cos(M_PI / (n + 1))) / (h * h), Emax = (1 - cos(n * M_PI / (n + 1))) / (h * h);
    double res = 0;
    for (int m = 1; m <= n; m += n - 1) {           /* lowest and highest mode */
        double E = (1 - cos(m * M_PI / (n + 1))) / (h * h), vmax = 0;
        for (int i = 0; i < n; i++) { v[i] = sin((i + 1) * m * M_PI / (n + 1)); vmax = fmax(vmax, cabs(v[i])); }
        apply_H(V, n, h, v, Hv);
        for (int i = 0; i < n; i++) res = fmax(res, cabs(Hv[i] - E * v[i]) / (2 / (h * h) * vmax));
    }
    double Lbox = (n + 1) * h, k = 2.0;
    double Elat = (1 - cos(k * h)) / (h * h), Eser = k * k / 2 - h * h * pow(k, 4) / 24, vg = sin(k * h) / h;
    printf("free lattice, n = %d, h = %.1f (main.c's grid), Dirichlet walls\n", n, h);
    printf("  lowest  E_1   = %.4e   continuum box pi^2/(2 L^2) = %.4e\n", E1, M_PI * M_PI / (2 * Lbox * Lbox));
    printf("  highest E_max = %.4f   bound 2/h^2 = %.0f\n", Emax, 2 / (h * h));
    printf("  eigen-residual max|Hv - Ev| / (2/h^2 max|v|) = %.1e\n", res);
    printf("  dispersion at k = 2: lattice %.6f, k^2/2 - h^2 k^4/24 = %.6f, continuum 2\n", Elat, Eser);
    printf("  group velocity at k = 2: sin(kh)/h = %.6f, continuum 2\n", vg);
    CHECK_CLOSE(E1, M_PI * M_PI / (2 * Lbox * Lbox), 1e-6, "E_1 matches the continuum box");
    CHECK(Emax < 2 / (h * h) && Emax > 199.99, "E_max just below 2/h^2");
    CHECK(res < 1e-12, "sine vectors are exact eigenvectors of the lattice H");
    CHECK_CLOSE(Elat, Eser, 1e-5, "lattice dispersion matches its Taylor series");
    CHECK_CLOSE(vg, k - h * h * pow(k, 3) / 6 + pow(h, 4) * pow(k, 5) / 120, 1e-7, "group velocity series");
    free(V); free(v); free(Hv);
}

static void ex_two_site(void)
{
    example("12.2", "Two-site hopping");
    const double J = 1.0;
    double ts[2] = { M_PI / 4, M_PI / 2 };
    printf("H = -J (|1><2| + |2><1|), J = 1, psi(0) = |1>; Crank-Nicolson, 1000 steps\n");
    for (int t = 0; t < 2; t++) {
        int N = 1000;
        double dt = ts[t] / N, a = dt / 2;
        double complex p1 = 1, p2 = 0;
        for (int s = 0; s < N; s++) {
            /* (I + i a H) psi' = (I - i a H) psi, H = [[0,-J],[-J,0]] */
            double complex r1 = p1 + I * a * J * p2, r2 = p2 + I * a * J * p1;
            double complex m = -I * a * J;           /* off-diagonal of I + i a H */
            double complex det = 1 - m * m;
            p1 = (r1 - m * r2) / det;
            p2 = (r2 - m * r1) / det;
        }
        double P1 = creal(p1 * conj(p1)), nrm = P1 + creal(p2 * conj(p2));
        double Pcn = pow(cos(2 * N * atan(J * dt / 2)), 2), Pex = pow(cos(J * ts[t]), 2);
        printf("  t = %.4f: P1 = %.12f   CN formula cos^2(2N arctan(J dt/2)) = %.12f   exact cos^2(Jt) = %.6f   norm - 1 = %.0e\n",
               ts[t], P1, Pcn, Pex, nrm - 1);
        CHECK_CLOSE(P1, Pcn, 1e-12, "two-site CN matches the Cayley phase formula");
        CHECK_CLOSE(P1, Pex, 1e-6, "two-site CN close to cos^2(Jt)");
        CHECK(fabs(nrm - 1) < 1e-12, "two-site CN conserves the norm");
    }
}

static void ex_euler(void)
{
    example("12.3", "Explicit Euler's growth factor");
    const double dt = MC_DT;
    double complex y = 1;
    double E = 2.0;
    for (int s = 0; s < 4000; s++) y -= I * E * dt * y;
    double pred = pow(1 + E * E * dt * dt, 2000);
    printf("Euler on one mode, E = 2 (the packet's energy), dt = %.3f, 4000 steps (t = 20):\n", dt);
    printf("  |amplitude| = %.6f   (1 + E^2 dt^2)^2000 = %.6f   ~ exp(E^2 dt t / 2) = %.6f\n",
           cabs(y), pred, exp(E * E * dt * 20 / 2));
    CHECK_CLOSE(cabs(y), pred, 1e-12, "Euler growth matches (1+E^2 dt^2)^(N/2)");
    CHECK_CLOSE(pred, 1.2214, 1e-4, "Euler gains 22%% norm on the packet energy");

    /* the full grid: tiny high-energy content grows until it swamps the packet */
    double *V = xcalloc(MC_N, sizeof *V);
    double complex *psi = xcalloc(MC_N, sizeof *psi), *Hp = xcalloc(MC_N, sizeof *Hp);
    int blow[2];
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 0) mainc_potential(V); else memset(V, 0, MC_N * sizeof *V);
        gaussian(psi, MC_N, -MC_L / 2, MC_H, MC_X0, MC_K0, MC_SIGMA);
        blow[pass] = -1;
        for (int s = 1; s <= 4000 && blow[pass] < 0; s++) {
            apply_H(V, MC_N, MC_H, psi, Hp);
            for (int i = 0; i < MC_N; i++) psi[i] -= I * dt * Hp[i];
            if (norm2(psi, MC_N, MC_H) > 2) blow[pass] = s;
        }
    }
    printf("  Euler on main.c's full grid: norm^2 exceeds 2 after %d steps (t = %.3f)\n", blow[0], blow[0] * dt);
    printf("  same grid without the barrier:   norm^2 exceeds 2 after %d steps (t = %.3f)\n", blow[1], blow[1] * dt);
    double tail = exp(-MC_X0 * MC_X0 / (4 * MC_SIGMA * MC_SIGMA)) / pow(2 * M_PI * MC_SIGMA * MC_SIGMA, 0.25);
    printf("  packet amplitude at the barrier edge x = 0 at t = 0: %.1e\n", tail);
    CHECK(tail > 1e-7 && tail < 1e-6, "tail at the barrier ~ 1e-6");
    CHECK(blow[0] > 50 && blow[0] < 100, "Euler with the barrier blows up within 100 steps");
    CHECK(blow[1] > blow[0] && blow[1] < 300, "rounding alone blows it up a little later");
    free(V); free(psi); free(Hp);
}

static double rk4_amp(double y)
{
    double complex z = -I * y;
    return cabs(1 + z + z * z / 2 + z * z * z / 6 + z * z * z * z / 24);
}

static void ex_rk4(void)
{
    example("12.4", "RK4 on the imaginary axis");
    double ys[5] = { 0.1, 0.5, 1.0, 2 * sqrt(2.0), 3.0 };
    printf("   y = E dt   |R(-iy)|        sqrt(1 - y^6/72 + y^8/576)\n");
    for (int j = 0; j < 5; j++) {
        double y = ys[j], f = sqrt(1 - pow(y, 6) / 72 + pow(y, 8) / 576);
        printf("  %6.4f    %.10f    %.10f\n", y, rk4_amp(y), f);
        CHECK_CLOSE(rk4_amp(y), f, 1e-13, "RK4 amplification closed form");
    }
    printf("  largest stable dt on main.c's grid: 2 sqrt(2)/E_max = %.5f\n", 2 * sqrt(2.0) / 200);
    CHECK_CLOSE(rk4_amp(2 * sqrt(2.0)), 1.0, 1e-13, "RK4 neutral at y = 2 sqrt 2");
    CHECK(rk4_amp(1.0) < 1 && rk4_amp(3.0) > 1, "RK4 damps inside, grows outside");
}

static void ex_cn_factor(void)
{
    example("12.5", "Crank-Nicolson on the top lattice mode");
    const int n = MC_N;
    const double h = MC_H, dt = MC_DT;
    double *V = xcalloc((size_t)n, sizeof *V);
    double complex *v = xcalloc((size_t)n, sizeof *v), *v0 = xcalloc((size_t)n, sizeof *v0);
    double E = (1 - cos(n * M_PI / (n + 1))) / (h * h);
    for (int i = 0; i < n; i++) v[i] = v0[i] = sin((i + 1) * n * M_PI / (n + 1));
    Propagator *P = cn_new(n, h, dt, V);
    P->step(P, v);
    int imax = 0;
    for (int i = 0; i < n; i++) if (cabs(v0[i]) > cabs(v0[imax])) imax = i;
    double complex g = v[imax] / v0[imax];
    double complex gf = (1 - I * E * dt / 2) / (1 + I * E * dt / 2);
    double dev = 0;
    for (int i = 0; i < n; i++) dev = fmax(dev, cabs(v[i] - gf * v0[i]));
    printf("top mode E = %.4f, dt = %.3f, E dt = %.5f\n", E, dt, E * dt);
    printf("  measured factor  %.6f %+.6fi   |g| = %.15f\n", creal(g), cimag(g), cabs(g));
    printf("  Cayley formula   %.6f %+.6fi   phase -2 arctan(E dt/2) = %.6f, exact -E dt = %.6f\n",
           creal(gf), cimag(gf), -2 * atan(E * dt / 2), -E * dt);
    printf("  max |v_new - g v_old| over the grid = %.1e\n", dev);
    CHECK_CLOSE(cabs(g), 1.0, 1e-14, "CN factor has modulus one");
    CHECK(dev < 1e-12, "CN multiplies the eigenvector by the Cayley factor");
    CHECK_CLOSE(carg(gf), -2 * atan(E * dt / 2), 1e-14, "phase = -2 arctan(E dt/2)");
    CHECK_CLOSE(-2 * atan(0.5), -0.927295, 1e-6, "phase at E dt = 1");
    P->destroy(P);
    free(V); free(v); free(v0);
}

static void ex_cn_phase(void)
{
    example("12.6", "Crank-Nicolson's phase error");
    double ys[4] = { 0.4, 0.2, 0.1, 0.05 };
    printf("   E dt    phase error E dt - 2 arctan(E dt/2)    ratio to (E dt)^3/12\n");
    for (int j = 0; j < 4; j++) {
        double y = ys[j], err = y - 2 * atan(y / 2);
        printf("  %5.2f    %.6e                         %.6f\n", y, err, err / (pow(y, 3) / 12));
        CHECK_CLOSE(err / (pow(y, 3) / 12), 1 - 3 * y * y / 20, 1e-3, "phase error ratio 1 - 3(E dt)^2/20");
    }
    double big[2] = { 1e2, 1e4 };
    for (int j = 0; j < 2; j++) {
        double complex g = (1 - I * big[j] / 2) / (1 + I * big[j] / 2);
        printf("  E dt = %.0e: factor %.6f %+.6fi (|g| = %.15f): no damping, phase near pi\n",
               big[j], creal(g), cimag(g), cabs(g));
        CHECK_CLOSE(cabs(g), 1.0, 1e-15, "CN is not L-stable: |g| = 1 for huge E dt");
    }
    CHECK_CLOSE(0.1 - 2 * atan(0.05), 1e-3 / 12 - 1e-5 / 80, 1e-9, "phase error at E dt = 0.1");
}

static void ex_thomas(void)
{
    example("12.7", "Diagonal dominance and the Thomas residual");
    double *V = xcalloc(MC_N, sizeof *V);
    mainc_potential(V);
    double complex *psi0 = xcalloc(MC_N, sizeof *psi0), *psi1 = xcalloc(MC_N, sizeof *psi1);
    double complex *Hp = xcalloc(MC_N, sizeof *Hp);
    gaussian(psi0, MC_N, -MC_L / 2, MC_H, MC_X0, MC_K0, MC_SIGMA);
    memcpy(psi1, psi0, MC_N * sizeof *psi0);
    Propagator *P = cn_new(MC_N, MC_H, MC_DT, V);
    P->step(P, psi1);
    double off = MC_DT / 2 * 0.5 / (MC_H * MC_H);
    double dmin = 1e300;
    for (int i = 0; i < MC_N; i++) dmin = fmin(dmin, cabs(P->a[i]));
    /* residual of A psi1 = B psi0, A = I + i dt H/2, B = I - i dt H/2 */
    double res = 0;
    double complex *Hq = xcalloc(MC_N, sizeof *Hq);
    apply_H(V, MC_N, MC_H, psi1, Hp);
    apply_H(V, MC_N, MC_H, psi0, Hq);
    for (int i = 0; i < MC_N; i++) {
        double complex r = psi1[i] + I * MC_DT / 2 * Hp[i] - (psi0[i] - I * MC_DT / 2 * Hq[i]);
        res = fmax(res, cabs(r));
    }
    printf("main.c's CN matrix A = I + i dt H/2 (dt = 0.005, h = 0.1):\n");
    printf("  smallest |diagonal| = %.6f   sum of |off-diagonals| = %.6f\n", dmin, 2 * off);
    printf("  one step: max |A psi_1 - B psi_0| = %.1e\n", res);
    CHECK_CLOSE(dmin, sqrt(1 + 0.25 * 0.25), 1e-12, "|1 + i dt/(2h^2)| = sqrt(1.0625)");
    CHECK_CLOSE(2 * off, 0.25, 1e-15, "off-diagonal sum dt/(2h^2)");
    CHECK(res < 1e-14, "Thomas solve exact to roundoff");
    P->destroy(P);
    free(V); free(psi0); free(psi1); free(Hp); free(Hq);
}

static void ex_mainc_run(void)
{
    example("12.8", "main.c's tunnelling run");
    double *V = xcalloc(MC_N, sizeof *V);
    mainc_potential(V);
    double complex *psi = xcalloc(MC_N, sizeof *psi);
    mainc_run(MC_DT, 4000, V, psi);
    double nrm = norm2(psi, MC_N, MC_H);
    double T = prob_right(psi, MC_N, -MC_L / 2, MC_H, 1.0), R = prob_left(psi, MC_N, -MC_L / 2, MC_H, 0.0);
    printf("4000 CN steps of dt = 0.005 (t = 20), O(N) Thomas solve per step:\n");
    printf("  norm - 1 = %.1e\n", nrm - 1);
    printf("  transmitted T = %.3f   reflected R = %.3f   1 - T - R = %.1e\n", T, R, 1 - T - R);
    CHECK(fabs(nrm - 1) < 1e-12, "CN conserves the norm over 4000 steps");
    CHECK_CLOSE(T, 0.457, 5e-4, "T = 0.457");
    CHECK_CLOSE(R, 0.543, 5e-4, "R = 0.543");
    CHECK(fabs(1 - T - R) < 1e-6, "T + R = 1 to 1e-6");
    free(V); free(psi);
}

static void ex_energy_moments(void)
{
    example("12.9", "Conserved energy moments");
    double *V = xcalloc(MC_N, sizeof *V);
    mainc_potential(V);
    double complex *psi = xcalloc(MC_N, sizeof *psi), *Hp = xcalloc(MC_N, sizeof *Hp);
    double mom[2][2];
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 0) gaussian(psi, MC_N, -MC_L / 2, MC_H, MC_X0, MC_K0, MC_SIGMA);
        else mainc_run(MC_DT, 4000, V, psi);
        apply_H(V, MC_N, MC_H, psi, Hp);
        double e1 = 0, e2 = 0;
        for (int i = 0; i < MC_N; i++) {
            e1 += creal(conj(psi[i]) * Hp[i]) * MC_H;
            e2 += creal(conj(Hp[i]) * Hp[i]) * MC_H;
        }
        mom[pass][0] = e1; mom[pass][1] = e2;
    }
    double h = MC_H, s = MC_SIGMA, k0 = MC_K0;
    double Elat = (1 - cos(k0 * h) * exp(-h * h / (8 * s * s))) / (h * h);
    printf("main.c's packet, before and after 4000 CN steps through the barrier:\n");
    printf("  <H>   t = 0: %.10f   t = 20: %.10f\n", mom[0][0], mom[1][0]);
    printf("  <H^2> t = 0: %.10f   t = 20: %.10f\n", mom[0][1], mom[1][1]);
    printf("  lattice prediction <H>(0) = (1 - cos(k0 h) e^{-h^2/(8 sigma^2)})/h^2 = %.10f\n", Elat);
    printf("  continuum k0^2/2 + 1/(8 sigma^2) = %.5f\n", k0 * k0 / 2 + 1 / (8 * s * s));
    CHECK_CLOSE(mom[0][0], Elat, 1e-10, "lattice <H> of a Gaussian");
    CHECK(fabs(mom[1][0] - mom[0][0]) < 1e-10, "CN conserves <H>");
    CHECK(fabs(mom[1][1] - mom[0][1]) < 1e-9, "CN conserves <H^2>");
    CHECK_CLOSE(k0 * k0 / 2 + 1 / (8 * s * s), 2.03125, 1e-15, "continuum <H>");
    free(V); free(psi); free(Hp);
}

static void ex_when_vs_how_much(void)
{
    example("12.10", "Arrival time versus transmission");
    double dts[2] = { 0.005, 0.1 };
    double *V0 = xcalloc(MC_N, sizeof *V0), *V = xcalloc(MC_N, sizeof *V);
    mainc_potential(V);
    double complex *psi = xcalloc(MC_N, sizeof *psi);
    double Tl = packet_average(1, 0, 0, V, MC_N, MC_H, MC_K0, MC_SIGMA);
    printf("free packet from x0 = -25 (no barrier), and main.c's barrier run, both to t = 20:\n");
    printf("     dt    <x>(20) free   predicted x0 + t<v_CN>   T (barrier)\n");
    double xs[2], Ts[2];
    for (int j = 0; j < 2; j++) {
        double dt = dts[j];
        long steps = lround(20.0 / dt);
        /* free packet */
        gaussian(psi, MC_N, -MC_L / 2, MC_H, -25.0, MC_K0, MC_SIGMA);
        Propagator *P = cn_new(MC_N, MC_H, dt, V0);
        for (long s = 0; s < steps; s++) P->step(P, psi);
        P->destroy(P);
        double m1, m2;
        moments_x(psi, MC_N, -MC_L / 2, MC_H, &m1, &m2);
        /* prediction: <x>(t) = x0 + t <omega'(k)>, omega = (2/dt) arctan(E dt/2) */
        double wsum = 0, vs = 0;
        for (int q = 1; q <= 4000; q++) {
            double k = q * 1e-3, wk = exp(-2 * MC_SIGMA * MC_SIGMA * (k - MC_K0) * (k - MC_K0));
            double E = (1 - cos(k * MC_H)) / (MC_H * MC_H);
            wsum += wk;
            vs += wk * (sin(k * MC_H) / MC_H) / (1 + E * E * dt * dt / 4);
        }
        double pred = -25.0 + 20.0 * vs / wsum;
        mainc_run(dt, steps, V, psi);
        double T = prob_right(psi, MC_N, -MC_L / 2, MC_H, 1.0);
        printf("  %5.3f    %.4f         %.4f                  %.7f\n", dt, m1, pred, T);
        CHECK_CLOSE(m1, pred, 1e-6, "free CN packet moves at the CN group velocity");
        CHECK_CLOSE(T, Tl, 1e-5, "CN transmission = lattice packet average, any dt");
        xs[j] = m1; Ts[j] = T;
    }
    printf("  arrival shift %.4f, transmission change %.1e; lattice packet-averaged T = %.7f\n",
           xs[0] - xs[1], fabs(Ts[0] - Ts[1]), Tl);
    CHECK(xs[0] - xs[1] > 0.3, "large dt delays the packet visibly");
    CHECK(fabs(Ts[0] - Ts[1]) < 1e-5, "but leaves T unchanged");
    free(V0); free(V); free(psi);
}

static void ex_free_spread(void)
{
    example("12.11", "Free spreading under the split operator");
    const int n = 1024;
    const double h = 0.1, L = n * h, sigma = 1.0, k0 = 1.0, x0 = -10.0, t = 10.0;
    double *V = xcalloc((size_t)n, sizeof *V);
    double complex *psi = xcalloc((size_t)n, sizeof *psi);
    double ex_w = sigma * sqrt(1 + pow(t / (2 * sigma * sigma), 2));
    printf("Gaussian sigma = 1, k0 = 1 from x = -10, V = 0, N = 1024, h = 0.1; t = 10\n");
    double dts[2] = { 0.5, 10.0 };
    for (int j = 0; j < 2; j++) {
        gaussian(psi, n, -L / 2 + 0.5 * h, h, x0, k0, sigma);
        Propagator *P = split_new(n, h, dts[j], V);
        for (int s = 0; s < lround(t / dts[j]); s++) P->step(P, psi);
        P->destroy(P);
        double m1, m2;
        moments_x(psi, n, -L / 2 + 0.5 * h, h, &m1, &m2);
        double w = sqrt(m2 - m1 * m1);
        printf("  dt = %4.1f (%2ld steps): <x> = %+.2e   width = %.10f\n", dts[j], lround(t / dts[j]), m1, w);
        CHECK(fabs(m1) < 1e-9, "centre moves at exactly k0");
        CHECK_CLOSE(w, ex_w, 1e-9, "width matches sigma sqrt(1 + (t/2sigma^2)^2)");
    }
    printf("  exact width sigma sqrt(1 + (t/(2 sigma^2))^2) = %.10f\n", ex_w);
    CHECK_CLOSE(ex_w, sqrt(26.0), 1e-15, "width sqrt 26");
    free(V); free(psi);
}

/* The harmonic-oscillator test bed of THEORY.md section 12. */
enum { HO_N = 256 };
static const double HO_L = 20.0;
static void ho_setup(double *V, double complex *psi0)
{
    double h = HO_L / HO_N;
    for (int i = 0; i < HO_N; i++) {
        double x = -HO_L / 2 + (i + 0.5) * h;
        V[i] = 0.5 * x * x;
        psi0[i] = pow(M_PI, -0.25) * exp(-0.5 * (x - 2) * (x - 2));
    }
}

static Propagator *(*makers[2])(int, double, double, const double *) = { cn_new, split_new };

static void ex_unitarity(void)
{
    example("12.12", "Unitarity of both propagators");
    const int n = HO_N;
    const double h = HO_L / n;
    double *V = xcalloc((size_t)n, sizeof *V);
    double complex *psi0 = xcalloc((size_t)n, sizeof *psi0), *psi = xcalloc((size_t)n, sizeof *psi);
    ho_setup(V, psi0);
    printf("coherent state in V = x^2/2, dt = 0.01:\n");
    for (int m = 0; m < 2; m++) {
        memcpy(psi, psi0, (size_t)n * sizeof *psi);
        Propagator *P = makers[m](n, h, 0.01, V);
        double n0 = norm2(psi, n, h);
        for (int s = 0; s < 20000; s++) P->step(P, psi);
        double dn = fabs(norm2(psi, n, h) - n0);
        printf("  %-15s |norm drift| after 20000 steps: %.1e\n", P->name, dn);
        CHECK(dn < 1e-12, "unitary to roundoff over 20000 steps");
        P->destroy(P);
    }
    free(V); free(psi0); free(psi);
}

static void ex_order(void)
{
    example("12.13", "Second order in time, and a factor of 35");
    const int n = HO_N;
    const double h = HO_L / n;
    double *V = xcalloc((size_t)n, sizeof *V);
    double complex *psi0 = xcalloc((size_t)n, sizeof *psi0), *psi = xcalloc((size_t)n, sizeof *psi);
    double complex *ref = xcalloc((size_t)n, sizeof *ref);
    ho_setup(V, psi0);
    double e0[2];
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
                for (int i = 0; i < n; i++) xm += (-HO_L / 2 + (i + 0.5) * h) * creal(psi[i] * conj(psi[i])) * h;
                printf("  %-15s <x>(t=1) at dt=0.1: %.6f (exact 2 cos 1 = %.6f)\n", P->name, xm, 2 * cos(1.0));
            }
            P->destroy(P);
        }
        double p = log2(err[1] / err[2]);
        printf("  %-15s errors %.2e %.2e %.2e   order %.2f\n", m ? "split-operator" : "Crank-Nicolson",
               err[0], err[1], err[2], p);
        CHECK_CLOSE(p, 2.0, 0.05, "second order in dt");
        e0[m] = err[0];
    }
    printf("  error ratio CN / split at dt = 0.1: %.1f\n", e0[0] / e0[1]);
    CHECK_CLOSE(e0[0] / e0[1], 35, 0.03, "split-operator ~35x more accurate");
    CHECK_CLOSE(HO_L / n, 0.078125, 1e-15, "grid spacing 0.078");
    free(V); free(psi0); free(psi); free(ref);
}

static void ex_verlet(void)
{
    example("12.14", "Strang splitting is Verlet for the means");
    const int n = HO_N;
    const double h = HO_L / n, dt = 0.1;
    double *V = xcalloc((size_t)n, sizeof *V);
    double complex *psi = xcalloc((size_t)n, sizeof *psi), *ph = xcalloc((size_t)n, sizeof *ph);
    ho_setup(V, psi);
    Propagator *P = split_new(n, h, dt, V);
    for (int s = 0; s < 10; s++) P->step(P, psi);
    double xm = 0, pm = 0, ws = 0;
    for (int i = 0; i < n; i++) xm += (-HO_L / 2 + (i + 0.5) * h) * creal(psi[i] * conj(psi[i])) * h;
    memcpy(ph, psi, (size_t)n * sizeof *ph);
    fft(ph, n, P->c, 0);
    for (int i = 0; i < n; i++) {
        double w = creal(ph[i] * conj(ph[i]));
        ws += w; pm += w * kgrid(i, n, HO_L);
    }
    pm /= ws;
    P->destroy(P);
    /* velocity Verlet for x'' = -x from (2, 0) */
    double x = 2, p = 0;
    for (int s = 0; s < 10; s++) { p -= x * dt / 2; x += p * dt; p -= x * dt / 2; }
    printf("V = x^2/2, coherent state from (x, p) = (2, 0), dt = 0.1, 10 steps:\n");
    printf("  split-operator  <x> = %.10f   <p> = %.10f\n", xm, pm);
    printf("  velocity Verlet  x  = %.10f    p  = %.10f\n", x, p);
    printf("  exact           2 cos 1 = %.6f   -2 sin 1 = %.6f\n", 2 * cos(1.0), -2 * sin(1.0));
    CHECK_CLOSE(xm, x, 1e-9, "split-operator <x> = Verlet x");
    CHECK_CLOSE(pm, p, 1e-9, "split-operator <p> = Verlet p");
    CHECK_CLOSE(xm, 1.079903, 1e-6, "<x>(1) = 1.079903");
    free(V); free(psi); free(ph);
}

static void ex_barrier_values(void)
{
    example("12.15", "The rectangular barrier below, at and above V0");
    const double V0 = 2.0, w = 1.0;
    double Es[3] = { 1.0, 2.0, 3.0 };
    printf("V0 = 2, w = 1:\n");
    for (int j = 0; j < 3; j++) printf("  E = %.1f   T = %.6f\n", Es[j], T_barrier(Es[j], V0, w));
    double lo = T_barrier(V0 - 1e-6, V0, w), hi = T_barrier(V0 + 1e-6, V0, w);
    printf("  limits: T(V0 - 1e-6) = %.6f, T(V0 + 1e-6) = %.6f, 1/(1 + V0 w^2/2) = %.6f\n",
           lo, hi, 1 / (1 + V0 * w * w / 2));
    printf("  1/(1 + (k0 w/2)^2) at k0 = 2: %.6f\n", 1 / (1 + pow(2.0 * w / 2, 2)));
    double k1 = sqrt(2 * (V0 - 1.0));
    CHECK_CLOSE(T_barrier(1.0, V0, w), 1 / (1 + 4 * pow(sinh(k1), 2) / 4), 1e-15, "E = 1 tunnelling formula");
    CHECK_CLOSE(T_barrier(2.0, V0, w), 0.5, 1e-15, "T = 1/2 at E = V0");
    CHECK_CLOSE(lo, 0.5, 1e-6, "limit from below");
    CHECK_CLOSE(hi, 0.5, 1e-6, "limit from above");
    CHECK_CLOSE(T_barrier(1.0, V0, w), 0.210771, 1e-6, "T(1)");
    CHECK_CLOSE(T_barrier(3.0, V0, w), 0.754588, 1e-6, "T(3)");
}

static void ex_resonance(void)
{
    example("12.16", "Transmission resonances above the barrier");
    const double V0 = 2.0, w = 1.0;
    printf("V0 = 2, w = 1: resonances at q w = n pi, E_n = V0 + n^2 pi^2/2\n");
    for (int m = 1; m <= 2; m++) {
        double E = V0 + m * m * M_PI * M_PI / 2;
        printf("  n = %d: E = %.4f, k = %.4f, T = %.12f\n", m, E, sqrt(2 * E), T_barrier(E, V0, w));
        CHECK_CLOSE(T_barrier(E, V0, w), 1.0, 1e-12, "T = 1 at resonance");
    }
    double Em = V0 + pow(1.5 * M_PI, 2) / 2;
    printf("  between them, q w = 3pi/2: E = %.4f, T = %.6f\n", Em, T_barrier(Em, V0, w));
    CHECK_CLOSE(T_barrier(Em, V0, w), 1 / (1 + V0 * V0 / (4 * Em * (Em - V0))), 1e-12, "sin^2 = 1 value");
    CHECK_CLOSE(V0 + M_PI * M_PI / 2, 6.9348, 1e-4, "first resonance energy");
}

static void ex_packet_average(void)
{
    example("12.17", "The packet average raises T");
    const double V0 = 2.0, w = 1.0, k0 = 2.0, sigma = 2.0;
    double Tav = packet_average(0, V0, w, NULL, 0, 0, k0, sigma);
    double dk = 1e-3;
    double Tk0 = T_barrier(k0 * k0 / 2, V0, w);
    double Tp = T_barrier((k0 + dk) * (k0 + dk) / 2, V0, w), Tm = T_barrier((k0 - dk) * (k0 - dk) / 2, V0, w);
    double d2 = (Tp - 2 * Tk0 + Tm) / (dk * dk), vark = 1 / (4 * sigma * sigma);
    printf("k0 = 2, sigma = 2 (momentum spread 1/(2 sigma) = 0.25), V0 = 2, w = 1:\n");
    printf("  T(k0)                     = %.4f\n", Tk0);
    printf("  d^2T/dk^2 at k0           = %.4f  (convex)\n", d2);
    printf("  T(k0) + T''(k0) var(k)/2  = %.4f\n", Tk0 + 0.5 * d2 * vark);
    printf("  packet average <T>        = %.4f\n", Tav);
    CHECK(d2 > 0, "T(k) convex at k0");
    CHECK_CLOSE(Tav, 0.5033, 5e-5, "packet average 0.5033");
    CHECK_CLOSE(Tav, Tk0 + 0.5 * d2 * vark, 1e-3, "second-order estimate");
}

static void ex_spectral_ratio(void)
{
    example("12.18", "One run gives the whole T(k) curve");
    const int nn = 2048;
    const double hh = 0.1, LL = nn * hh;
    double *kk = xcalloc(nn, sizeof *kk), *Tk = xcalloc(nn, sizeof *Tk), *w0 = xcalloc(nn, sizeof *w0);
    double Tsim = spectral_ratio_run(nn, hh, 0.01, 3500, -30.0, 2.0, 2.0, kk, Tk, w0);
    double Tavg = 0, wsum = 0, maxdev = 0;
    printf("split-operator, N = 2048, h = 0.1, barrier width exactly 1, t = 35:\n");
    printf("     k      T from spectrum   analytic T(k^2/2)\n");
    for (int i = 0; i < nn; i++) {
        int m = i < nn / 2 ? i : i - nn;
        double k = kk[i];
        wsum += w0[i];
        if (k <= 0) continue;
        Tavg += w0[i] * T_barrier(k * k / 2, 2.0, 1.0);
        if (k > 1.6 && k < 2.4) {
            double Ta = T_barrier(k * k / 2, 2.0, 1.0);
            maxdev = fmax(maxdev, fabs(Tk[i] - Ta));
            if (m % 5 == 0) printf("  %.4f     %.4f           %.4f\n", k, Tk[i], Ta);
        }
    }
    Tavg /= wsum;
    printf("  total transmitted %.4f vs packet-averaged analytic %.4f; max |T(k) dev| on [1.6, 2.4] = %.4f\n",
           Tsim, Tavg, maxdev);
    printf("  k resolution 2 pi/L = %.4f\n", 2 * M_PI / LL);
    CHECK_CLOSE(Tsim, Tavg, 5e-3, "split-operator T matches the analytic packet average");
    CHECK(maxdev < 0.003, "T(k) to 0.3%% across the band");
    free(kk); free(Tk); free(w0);
}

static void ex_mainc_explained(void)
{
    example("12.19", "What main.c's 0.457 is");
    double *VV = xcalloc(MC_N, sizeof *VV);
    double complex *ps = xcalloc(MC_N, sizeof *ps);
    int nbar = mainc_potential(VV);
    mainc_run(MC_DT, 4000, VV, ps);
    double Tcn = prob_right(ps, MC_N, -MC_L / 2, MC_H, 1.0);
    double Tw1 = packet_average(0, MC_V0, 1.0, NULL, 0, 0, MC_K0, MC_SIGMA);
    double Tw11 = packet_average(0, MC_V0, nbar * MC_H, NULL, 0, 0, MC_K0, MC_SIGMA);
    double Tlat = packet_average(1, 0, 0, VV, MC_N, MC_H, MC_K0, MC_SIGMA);
    printf("main.c tunnelling setup: barrier occupies %d grid points (width %.1f on the lattice)\n",
           nbar, nbar * MC_H);
    printf("  plane wave at E = V0, w = 1:               T = %.4f\n", T_barrier(MC_V0, MC_V0, 1.0));
    printf("  packet-averaged continuum T, w = 1.0:      %.4f\n", Tw1);
    printf("  packet-averaged continuum T, w = 1.1:      %.4f\n", Tw11);
    printf("  packet-averaged exact LATTICE T:           %.4f\n", Tlat);
    printf("  lattice T at k0 alone:                     %.4f\n", T_lattice(VV, MC_N, MC_H, MC_K0));
    printf("  Crank-Nicolson simulation (as in main.c):  %.4f\n", Tcn);
    printf("  |CN - lattice average| = %.0e\n", fabs(Tcn - Tlat));
    CHECK(nbar == 11, "x in [0,1] selects 11 points");
    CHECK(Tw1 > 0.5, "energy spread raises T above 0.5");
    CHECK_CLOSE(Tw11, 0.4618, 5e-5, "continuum w = 1.1 average");
    CHECK_CLOSE(Tlat, 0.4573, 5e-5, "lattice average 0.4573");
    CHECK_CLOSE(T_lattice(VV, MC_N, MC_H, MC_K0), 0.4479, 5e-5, "lattice T at k0");
    CHECK_CLOSE(Tcn, Tlat, 1e-6, "CN transmission = packet-averaged lattice T");
    free(VV); free(ps);
}

static void ex_refinement(void)
{
    example("12.20", "Refining the grid");
    const double V0 = 2.0, k0 = 2.0, sigma = 2.0;
    double Tc = packet_average(0, V0, 1.0, NULL, 0, 0, k0, sigma);
    printf("packet-averaged lattice T; continuum target %.4f\n", Tc);
    printf("  main.c's test x in [0,1] (points at x = j h):\n");
    printf("      h       points  width    T        T - target\n");
    double hs[4] = { 0.1, 0.05, 0.025, 0.0125 }, dinc[4], dhalf[4];
    for (int j = 0; j < 4; j++) {
        int nb = (int)lround(1.0 / hs[j]) + 1, n;
        double *V = lattice_barrier(nb, V0, &n);
        double T = packet_average(1, 0, 0, V, n, hs[j], k0, sigma);
        dinc[j] = T - Tc;
        printf("    %.4f    %3d    %.4f   %.4f   %+.4f\n", hs[j], nb, nb * hs[j], T, dinc[j]);
        free(V);
    }
    printf("  barrier edges between grid points (width exactly 1):\n");
    printf("      h       points  width    T        T - target\n");
    for (int j = 1; j < 4; j++) {
        int nb = (int)lround(1.0 / hs[j]), n;
        double *V = lattice_barrier(nb, V0, &n);
        double T = packet_average(1, 0, 0, V, n, hs[j], k0, sigma);
        dhalf[j] = T - Tc;
        printf("    %.4f    %3d    %.4f   %.4f   %+.6f\n", hs[j], nb, nb * hs[j], T, dhalf[j]);
        free(V);
    }
    printf("  error ratios on halving h: inclusive %.2f %.2f %.2f, exact width %.2f %.2f\n",
           dinc[0] / dinc[1], dinc[1] / dinc[2], dinc[2] / dinc[3], dhalf[1] / dhalf[2], dhalf[2] / dhalf[3]);
    CHECK_CLOSE(dinc[2] / dinc[3], 2.0, 0.05, "inclusive test: first-order convergence");
    CHECK_CLOSE(dhalf[2] / dhalf[3], 4.0, 0.05, "exact width: second-order convergence");
}

/* ---------------------------------------------------------------------------
 * Numbers stated in the exercise answers
 * ------------------------------------------------------------------------- */
static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");
    /* top mode under Euler */
    double Emax = (1 - cos(MC_N * M_PI / (MC_N + 1))) / (MC_H * MC_H), y = Emax * MC_DT;
    printf("Euler top mode: E dt = %.5f, factor per two steps %.5f\n", y, 1 + y * y);
    CHECK_CLOSE(1 + y * y, 2.0, 1e-4, "Euler doubles the top mode every two steps");

    /* 10-point barrier at h = 0.1 */
    int n;
    double *V = lattice_barrier(10, 2.0, &n);
    double T10 = packet_average(1, 0, 0, V, n, 0.1, 2.0, 2.0);
    printf("10-point lattice barrier at h = 0.1: packet-averaged T = %.4f\n", T10);
    CHECK(T10 > 0.4573 && T10 < 0.5033, "10-point barrier between 0.457 and 0.503");
    double Tl10k0 = T_lattice(V, n, 0.1, 2.0);
    printf("10-point lattice barrier at k0 = 2 alone: T = %.4f\n", Tl10k0);
    free(V);

    /* resonance by spectral ratio */
    const int nn = 2048;
    double *kk = xcalloc(nn, sizeof *kk), *Tk = xcalloc(nn, sizeof *Tk), *w0 = xcalloc(nn, sizeof *w0);
    spectral_ratio_run(nn, 0.1, 0.01, 2000, -30.0, 3.7, 1.0, kk, Tk, w0);
    double best = 0, kbest = 0;
    for (int i = 0; i < nn; i++)
        if (kk[i] > 3.0 && kk[i] < 4.5 && Tk[i] > best) { best = Tk[i]; kbest = kk[i]; }
    printf("spectral-ratio resonance: k = %.4f, T = %.4f; predicted k = %.4f (E = %.4f)\n",
           kbest, best, sqrt(2 * (2 + M_PI * M_PI / 2)), 2 + M_PI * M_PI / 2);
    CHECK(fabs(kbest - sqrt(2 * (2 + M_PI * M_PI / 2))) < 2 * M_PI / (nn * 0.1), "resonance within one k spacing");
    CHECK(best > 0.98, "T near 1 at the resonance");
    free(kk); free(Tk); free(w0);

    /* RK4 per-step loss at E dt = 1 over 4000 steps */
    printf("RK4 at E dt = 1: norm after 4000 steps %.3e\n", pow(rk4_amp(1.0), 4000));

    /* CN group-velocity slowdown factor at E = 2, dt = 0.1 */
    printf("CN slowdown 1/(1 + (E dt/2)^2) at E = 2, dt = 0.1: %.4f\n", 1 / (1 + 0.01));
    {   /* Ex 12.14: arrival shift from the central wave number alone */
        double vk = sin(2 * 0.1) / 0.1, frac = 1 - 1 / (1 + 0.01);
        printf("Ex 12.14: 1 - 1/1.01 = %.4f, 20 v(k0) x %.4f = %.3f\n", frac, frac, 20 * vk * frac);
        CHECK_CLOSE(frac, 0.0099, 1e-5, "Ex 12.14: fractional slowdown 0.0099");
        CHECK_CLOSE(20 * vk * frac, 0.39, 0.01, "Ex 12.14: central-k shift 0.39");
    }

    /* lattice energy error at k0 = 2 */
    double Ek = (1 - cos(2 * MC_H)) / (MC_H * MC_H);
    printf("lattice energy error at k0 = 2: relative %.5f (h^2 k^2/12 = %.5f)\n", (2 - Ek) / 2, MC_H * MC_H * 4 / 12);
    CHECK_CLOSE((2 - Ek) / 2, 0.00333, 1e-5, "0.33%% energy error");

    /* detuned two-site Rabi problem: max transfer J^2/(J^2 + Delta^2/4) */
    {
        double J = 1, D = 2, dt = 1e-4, a = dt / 2, Pmax = 0;
        double complex p1 = 1, p2 = 0;
        for (int s = 0; s < 40000; s++) {
            /* H = [[D/2, -J], [-J, -D/2]]; (I + i a H) psi' = (I - i a H) psi */
            double complex r1 = (1 - I * a * D / 2) * p1 + I * a * J * p2;
            double complex r2 = I * a * J * p1 + (1 + I * a * D / 2) * p2;
            double complex m11 = 1 + I * a * D / 2, m22 = 1 - I * a * D / 2, m12 = -I * a * J;
            double complex det = m11 * m22 - m12 * m12;
            p1 = (m22 * r1 - m12 * r2) / det;
            p2 = (m11 * r2 - m12 * r1) / det;
            Pmax = fmax(Pmax, creal(p2 * conj(p2)));
        }
        printf("detuned two-site, J = 1, Delta = 2: max P2 = %.6f (J^2/(J^2 + Delta^2/4) = 0.5)\n", Pmax);
        CHECK_CLOSE(Pmax, 0.5, 1e-6, "Rabi formula");
    }

    /* RK4 and the packet mode */
    double loss = 1 - pow(rk4_amp(0.01), 4000);
    printf("RK4 at E dt = 0.01 (packet): norm loss over 4000 steps %.2e (4000 y^6/144 = %.2e)\n",
           loss, 4000 * pow(0.01, 6) / 144);
    CHECK(pow(rk4_amp(1.0), 4000) < 1e-10, "RK4 damps the top mode away");
    CHECK_CLOSE(loss, 4000 * pow(0.01, 6) / 144, 1e-12, "RK4 loss on the packet negligible");

    /* leapfrog limit */
    printf("leapfrog stability limit dt <= 1/E_max = %.6f\n", 1 / Emax);
    CHECK_CLOSE(1 / Emax, 0.005, 1e-6, "leapfrog limit equals main.c's dt");

    /* CN phase drift of the packet mode over the run, and implicit Euler damping */
    double ph = 4000 * (0.01 - 2 * atan(0.005));
    printf("CN phase drift at E = 2 over 4000 steps: %.3e rad\n", ph);
    CHECK_CLOSE(ph, 4000 * 1e-6 / 12, 1e-8, "phase drift 3.3e-4");
    double ie = pow(1 + 1e-4, -2000);
    printf("implicit Euler at E = 2 over 4000 steps: norm factor %.4f\n", ie);
    CHECK_CLOSE(ie, 0.8187, 1e-4, "implicit Euler damping");

    /* CN arrival lag at dt = 0.1: k0 alone and averaged */
    {
        double Ek0 = (1 - cos(MC_K0 * MC_H)) / (MC_H * MC_H), vk0 = sin(MC_K0 * MC_H) / MC_H;
        double lag0 = 20 * vk0 * (1 - 1 / (1 + Ek0 * Ek0 * 0.01 / 4)) - 20 * vk0 * (1 - 1 / (1 + Ek0 * Ek0 * 0.005 * 0.005 / 4));
        double ws = 0, lag = 0;
        for (int q = 1; q <= 4000; q++) {
            double k = q * 1e-3, wk = exp(-2 * MC_SIGMA * MC_SIGMA * (k - MC_K0) * (k - MC_K0));
            double E = (1 - cos(k * MC_H)) / (MC_H * MC_H), v = sin(k * MC_H) / MC_H;
            ws += wk;
            lag += wk * 20 * v * (1 / (1 + E * E * 0.005 * 0.005 / 4) - 1 / (1 + E * E * 0.01 / 4));
        }
        lag /= ws;
        printf("CN lag dt = 0.1 vs 0.005 at t = 20: k0 alone %.3f, packet-averaged %.3f\n", lag0, lag);
        CHECK_CLOSE(lag, 0.4493, 1e-4, "packet-averaged lag reproduces Example 12.10");
        CHECK_CLOSE(lag0, 0.39, 0.01, "k0-only lag 0.39");
    }

    /* grid limits */
    printf("h = 0.1: k_max = pi/h = %.2f, spectral E_max = %.1f, FD E_max = %.0f\n",
           M_PI / 0.1, M_PI * M_PI / (2 * 0.01), 2 / 0.01);
    CHECK_CLOSE(M_PI * M_PI / 0.02, 493.5, 1e-4, "spectral kinetic maximum");

    /* shadow frequency of the Strang/Verlet oscillator */
    double wt = acos(1 - 0.01 / 2) / 0.1;
    printf("Verlet shadow frequency at dt = 0.1: %.6f, 1 + dt^2/24 = %.6f, sqrt((1+dt^2/6)(1-dt^2/12)) = %.6f\n",
           wt, 1 + 0.01 / 24, sqrt((1 + 0.01 / 6) * (1 - 0.01 / 12)));
    CHECK_CLOSE(wt, 1 + 0.01 / 24, 1e-6, "shadow frequency");
    CHECK_CLOSE(sqrt((1 + 0.01 / 6) * (1 - 0.01 / 12)), 1 + 0.01 / 24, 1e-6, "BCH shadow frequency");

    /* opaque-barrier limit */
    {
        double E = 1, V0 = 2, w = 3, kap = sqrt(2 * (V0 - E));
        double ex = T_barrier(E, V0, w), ap = 16 * E * (V0 - E) / (V0 * V0) * exp(-2 * kap * w);
        printf("opaque limit E = 1, V0 = 2, w = 3: exact T = %.4e, 16E(V0-E)/V0^2 e^{-2 kappa w} = %.4e\n", ex, ap);
        CHECK_CLOSE(ex / ap, 1, 1e-3, "opaque-barrier approximation");
    }

    /* packet average for a narrower packet */
    double T1 = packet_average(0, 2, 1, NULL, 0, 0, 2.0, 1.0);
    printf("packet-averaged continuum T, sigma = 1: %.4f\n", T1);
    CHECK(T1 > 0.5033, "wider momentum spread raises T further");

    /* inclusive-test width error estimate */
    double Tw1 = packet_average(0, 2, 1.0, NULL, 0, 0, 2, 2), Tw11 = packet_average(0, 2, 1.1, NULL, 0, 0, 2, 2);
    printf("width sensitivity dT/dw ~ %.3f; predicted shift at h = 0.05: %.4f\n", (Tw11 - Tw1) / 0.1, (Tw11 - Tw1) / 0.1 * 0.05);
    CHECK_CLOSE((Tw11 - Tw1) / 0.1 * 0.05, -0.0208, 2e-4, "width-error estimate");
}

int main(void)
{
    ex_lattice_spectrum();
    ex_two_site();
    ex_euler();
    ex_rk4();
    ex_cn_factor();
    ex_cn_phase();
    ex_thomas();
    ex_mainc_run();
    ex_energy_moments();
    ex_when_vs_how_much();
    ex_free_spread();
    ex_unitarity();
    ex_order();
    ex_verlet();
    ex_barrier_values();
    ex_resonance();
    ex_packet_average();
    ex_spectral_ratio();
    ex_mainc_explained();
    ex_refinement();
    exercise_answers();
    return book_finish(12);
}
