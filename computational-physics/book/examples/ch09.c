/* ============================================================================
 * ch09.c - worked examples of Chapter 9: Information Theory: Shannon, KL,
 *          Free Energy.
 *
 * Reuses the course code (entropy_bits, logistic_entropy_rate,
 * lyapunov_logistic, jacobi_eigenvalues, the xorshift64* generator) by
 * including main.c with its main() renamed. Every number the chapter quotes
 * is printed here and checked against an independent value.
 *
 *   make book-check CH=9
 * ========================================================================== */
#define main course_main
#include "../../main.c"
#undef main

#include <float.h>

#include "book_check.h"

/* ---------------------------------------------------------------------------
 * Small information-theory toolkit shared by the examples.
 * ------------------------------------------------------------------------- */

/* Relative entropy D(p || q) in nats; terms with p_i = 0 contribute 0. */
static double kl_nats(const double *p, const double *q, int n)
{
    double d = 0.0;
    for (int i = 0; i < n; i++)
        if (p[i] > 0) d += p[i] * log(p[i] / q[i]);
    return d;
}

/* Binary entropy H2(p) in bits. */
static double h2(double p)
{
    double q[2] = { p, 1.0 - p };
    return entropy_bits(q, 2);
}

/* KL divergence between two Bernoulli distributions, in nats. */
static double kl_bern(double a, double b)
{
    double p[2] = { a, 1 - a }, q[2] = { b, 1 - b };
    return kl_nats(p, q, 2);
}

/* I(X;Y) = H(X) + H(Y) - H(X,Y) in bits for a joint table joint[x*ny + y]. */
static double mutual_info_bits(const double *joint, int nx, int ny)
{
    double px[16] = { 0 }, py[16] = { 0 };
    for (int x = 0; x < nx; x++)
        for (int y = 0; y < ny; y++) {
            px[x] += joint[x * ny + y];
            py[y] += joint[x * ny + y];
        }
    return entropy_bits(px, nx) + entropy_bits(py, ny) - entropy_bits(joint, nx * ny);
}

/* Joint table of a binary symmetric channel: P(X=1) = q, flip prob. f. */
static void bsc_joint(double q, double f, double *joint)
{
    joint[0] = (1 - q) * (1 - f);   /* x=0, y=0 */
    joint[1] = (1 - q) * f;         /* x=0, y=1 */
    joint[2] = q * f;               /* x=1, y=0 */
    joint[3] = q * (1 - f);         /* x=1, y=1 */
}

/* Block entropy H_k (bits) of the logistic-map symbol stream, symbol 1 iff
 * x >= cut, estimated from n overlapping k-blocks after a 1000-step transient. */
static double block_entropy(double r, int k, long n, double cut)
{
    int nb = 1 << k;
    long *cnt = calloc((size_t)nb, sizeof *cnt);
    double x = 0.31415926;
    for (int i = 0; i < 1000; i++) x = r * x * (1 - x);
    unsigned blk = 0, mask = (unsigned)nb - 1;
    for (long i = 0; i < n + k - 1; i++) {
        x = r * x * (1 - x);
        blk = ((blk << 1) | (x >= cut ? 1u : 0u)) & mask;
        if (i >= k - 1) cnt[blk]++;
    }
    double H = 0.0;
    for (int i = 0; i < nb; i++)
        if (cnt[i]) { double p = (double)cnt[i] / (double)n; H -= p * log2(p); }
    free(cnt);
    return H;
}

/* Gaussian density. */
static double gauss_pdf(double x, double mu, double s)
{
    return exp(-0.5 * (x - mu) * (x - mu) / (s * s)) / (s * sqrt(2 * M_PI));
}

/* Closed-form D(N(m1,s1^2) || N(m2,s2^2)) in nats. */
static double kl_gauss(double m1, double s1, double m2, double s2)
{
    return log(s2 / s1) + (s1 * s1 + (m1 - m2) * (m1 - m2)) / (2 * s2 * s2) - 0.5;
}

/* Midpoint-rule KL on [-20, 20] with cell width hx (the "discretized" KL). */
static double kl_gauss_grid(double m1, double s1, double m2, double s2, double hx,
                            double *reverse)
{
    int nx = (int)lround(40.0 / hx);
    double *p = calloc((size_t)nx, sizeof *p), *q = calloc((size_t)nx, sizeof *q);
    for (int i = 0; i < nx; i++) {
        double x = -20 + (i + 0.5) * hx;
        p[i] = gauss_pdf(x, m1, s1) * hx;
        q[i] = gauss_pdf(x, m2, s2) * hx;
    }
    double d = kl_nats(p, q, nx);
    if (reverse) *reverse = kl_nats(q, p, nx);
    free(p); free(q);
    return d;
}

/* log of the binomial tail P(K >= k0), K ~ Bin(n, 1/2), via log-sum-exp. */
static double log_binom_tail_half(long n, long k0)
{
    double lmax = -INFINITY, s = 0.0;
    double *lt = malloc((size_t)(n - k0 + 1) * sizeof *lt);
    for (long k = k0; k <= n; k++) {
        lt[k - k0] = lgamma(n + 1.0) - lgamma(k + 1.0) - lgamma(n - k + 1.0) - n * log(2.0);
        if (lt[k - k0] > lmax) lmax = lt[k - k0];
    }
    for (long k = k0; k <= n; k++) s += exp(lt[k - k0] - lmax);
    free(lt);
    return lmax + log(s);
}

/* --- A Metropolis chain on an energy ladder E_i = i (Chapter 10's dynamics
 *     on the smallest possible state space). --------------------------------- */
enum { NL = 6 };

static void ladder_matrix(double T, double P[NL][NL])
{
    for (int i = 0; i < NL; i++) {
        for (int j = 0; j < NL; j++) P[i][j] = 0.0;
        double stay = 1.0;
        for (int d = -1; d <= 1; d += 2) {
            int j = i + d;
            if (j < 0 || j >= NL) continue;          /* proposal off the end: rejected */
            double acc = fmin(1.0, exp(-(double)(j - i) / T));
            P[i][j] = 0.5 * acc;
            stay -= 0.5 * acc;
        }
        P[i][i] = stay;
    }
}

static void boltzmann(const double *E, int n, double T, double *p)
{
    double Z = 0.0;
    for (int i = 0; i < n; i++) Z += exp(-E[i] / T);
    for (int i = 0; i < n; i++) p[i] = exp(-E[i] / T) / Z;
}

static void markov_step(double P[NL][NL], const double *p, double *out)
{
    for (int j = 0; j < NL; j++) {
        out[j] = 0.0;
        for (int i = 0; i < NL; i++) out[j] += p[i] * P[i][j];
    }
}

static double entropy_nats(const double *p, int n)
{
    return entropy_bits(p, n) * log(2.0);
}

/* =========================================================================== */

int main(void)
{
    const double LN2 = log(2.0);
    /* values quoted in the discussion after an example, checked at the end */
    double q_err_h2 = 0, q_err_h1 = 0, q_rate = 0, q_dsan = 0, q_dev = 0, q_sigma = 0, q_hc = 0, q_dh = 0;

    /* ---------------------------------------------------------------- 9.1 */
    example("9.1", "Fair and biased coins");
    {
        double fair[2] = { 0.5, 0.5 }, biased[2] = { 0.9, 0.1 };
        double hf = entropy_bits(fair, 2), hb = entropy_bits(biased, 2);
        printf("H(fair coin)   = %.4f bits\n", hf);
        printf("H(90/10 coin)  = %.4f bits = %.4f nats\n", hb, hb * LN2);
        double best = 0, pbest = 0;
        for (int i = 1; i < 1000; i++) {
            double p = i / 1000.0, h = h2(p);
            if (h > best) { best = h; pbest = p; }
        }
        printf("max of H2(p) on a grid of 999 points: %.4f bits at p = %.3f\n", best, pbest);
        CHECK_CLOSE(hf, 1.0, 1e-15, "fair coin carries exactly one bit");
        CHECK_CLOSE(hb, -(0.9 * log(0.9) + 0.1 * log(0.1)) / LN2, 1e-14, "90/10 coin closed form");
        CHECK_CLOSE(hb, 0.4690, 5e-5, "quoted 0.4690 bits");
        CHECK_CLOSE(hb * LN2, 0.3251, 5e-5, "quoted 0.3251 nats");
        CHECK_CLOSE(pbest, 0.5, 1e-12, "H2 is maximal at p = 1/2");
        CHECK_CLOSE(best, 1.0, 1e-14, "and the maximum is one bit");
    }

    /* ---------------------------------------------------------------- 9.2 */
    example("9.2", "The grouping axiom");
    {
        double p1[3] = { 0.5, 0.25, 0.25 }, p2[3] = { 0.5, 0.3, 0.2 };
        double half[2] = { 0.5, 0.5 }, sub2[2] = { 0.6, 0.4 };
        double l1 = entropy_bits(p1, 3), r1 = h2(0.5) + 0.5 * entropy_bits(half, 2);
        double l2 = entropy_bits(p2, 3), r2 = h2(0.5) + 0.5 * entropy_bits(sub2, 2);
        printf("H(1/2,1/4,1/4) = %.5f bits;  H2(1/2) + (1/2) H(1/2,1/2) = %.5f\n", l1, r1);
        printf("H(0.5,0.3,0.2) = %.5f bits;  H2(0.5) + 0.5 H(0.6,0.4)   = %.5f\n", l2, r2);
        CHECK_CLOSE(l1, 1.5, 1e-15, "H(1/2,1/4,1/4) = 3/2 bits");
        CHECK_CLOSE(l1, r1, 1e-14, "grouping, dyadic case");
        CHECK_CLOSE(l2, r2, 1e-14, "grouping, general case");
        CHECK_CLOSE(l2, 1.48548, 5e-6, "quoted 1.48548");
    }

    /* ---------------------------------------------------------------- 9.3 */
    example("9.3", "Entropies of a noisy channel");
    {
        double joint[4];
        bsc_joint(0.5, 0.1, joint);
        double px[2] = { 0.5, 0.5 };
        double hxy = entropy_bits(joint, 4), hx = entropy_bits(px, 2);
        double hy_x = hxy - hx;
        printf("p(x,y) = %.2f %.2f %.2f %.2f\n", joint[0], joint[1], joint[2], joint[3]);
        printf("H(X) = %.4f  H(Y) = %.4f  H(X,Y) = %.4f bits\n", hx, hx, hxy);
        printf("H(Y|X) = H(X,Y) - H(X) = %.4f bits = H2(0.1)\n", hy_x);
        CHECK_CLOSE(hxy, 1.0 + h2(0.1), 1e-14, "H(X,Y) = 1 + H2(0.1)");
        CHECK_CLOSE(hy_x, h2(0.1), 1e-14, "H(Y|X) = H2(0.1)");
        CHECK_CLOSE(hxy, 1.4690, 5e-5, "quoted 1.4690");
    }

    /* ---------------------------------------------------------------- 9.4 */
    example("9.4", "Capacity of the binary symmetric channel");
    {
        double joint[4];
        bsc_joint(0.5, 0.1, joint);
        double mi = mutual_info_bits(joint, 2, 2);
        printf("uniform input: I(X;Y) = %.4f bits (analytic 1 - H2(0.1) = %.4f)\n",
               mi, 1.0 - h2(0.1));
        CHECK_CLOSE(mi, 1.0 - h2(0.1), 1e-9, "course value I = 1 - H2(0.1)");
        CHECK_CLOSE(mi, 0.5310, 5e-5, "quoted 0.5310 bits");
        printf("  P(X=1)    I(X;Y)\n");
        const double qs[4] = { 0.1, 0.2, 0.3, 0.5 };
        double prev = 0;
        for (int j = 0; j < 4; j++) {
            bsc_joint(qs[j], 0.1, joint);
            double mi = mutual_info_bits(joint, 2, 2);
            double py1 = qs[j] * 0.9 + (1 - qs[j]) * 0.1;
            printf("  %.1f       %.4f\n", qs[j], mi);
            CHECK_CLOSE(mi, h2(py1) - h2(0.1), 1e-13, "I = H(Y) - H2(f)");
            CHECK(mi > prev, "I grows toward the uniform input");
            prev = mi;
        }
    }

    /* ---------------------------------------------------------------- 9.5 */
    example("9.5", "Gibbs' inequality for two coins");
    {
        double dpq = kl_bern(0.5, 0.9), dqp = kl_bern(0.9, 0.5);
        printf("D(fair || 90/10) = %.4f nats\n", dpq);
        printf("D(90/10 || fair) = %.4f nats\n", dqp);
        CHECK_CLOSE(dpq, 0.5 * log(25.0 / 9.0), 1e-14, "D(fair||biased) = (1/2) ln(25/9)");
        CHECK_CLOSE(dqp, 0.9 * log(1.8) + 0.1 * log(0.2), 1e-14, "D(biased||fair) closed form");
        g_rng = 9;
        double minD = 1e9, minRatio = 1e9;
        double p[5], q[5];
        for (int t = 0; t < 100000; t++) {
            double sp = 0, sq = 0;
            for (int i = 0; i < 5; i++) { p[i] = rng_uniform(); q[i] = rng_uniform(); sp += p[i]; sq += q[i]; }
            double l1 = 0;
            for (int i = 0; i < 5; i++) { p[i] /= sp; q[i] /= sq; l1 += fabs(p[i] - q[i]); }
            double D = kl_nats(p, q, 5);
            minD = fmin(minD, D);
            minRatio = fmin(minRatio, D / (0.5 * l1 * l1));
        }
        printf("100000 random pairs on 5 outcomes: min D = %.2e, min D/(||p-q||^2/2) = %.3f\n",
               minD, minRatio);
        CHECK(minD > 0, "Gibbs: D >= 0");
        CHECK(minRatio >= 1.0, "Pinsker: D >= ||p-q||_1^2 / 2");
    }

    /* ---------------------------------------------------------------- 9.6 */
    example("9.6", "The triangle inequality fails");
    {
        double dac = kl_bern(0.1, 0.9), dab = kl_bern(0.1, 0.5), dbc = kl_bern(0.5, 0.9);
        printf("D(a||c) = %.4f   D(a||b) + D(b||c) = %.4f + %.4f = %.4f nats\n",
               dac, dab, dbc, dab + dbc);
        CHECK_CLOSE(dac, 0.8 * log(9.0), 1e-14, "D(0.1||0.9) = 0.8 ln 9");
        CHECK(dac > dab + dbc, "triangle inequality violated");
        double eps = 1e-3, d = kl_bern(0.5 + eps, 0.5);
        printf("small perturbation: D(0.5+1e-3 || 0.5) = %.4e, chi^2/2 = %.4e\n", d, 2 * eps * eps);
        CHECK_CLOSE(d / (2 * eps * eps), 1.0, 1e-5, "D ~ chi^2/2 = 2 eps^2 for a coin");
    }

    /* ---------------------------------------------------------------- 9.7 */
    example("9.7", "The price of the wrong code");
    {
        double p[4] = { 0.5, 0.25, 0.125, 0.125 }, q[4] = { 0.25, 0.25, 0.25, 0.25 };
        double H = entropy_bits(p, 4), L = 0;
        for (int i = 0; i < 4; i++) L += p[i] * (-log2(q[i]));
        double D = kl_nats(p, q, 4) / LN2;
        printf("H(p) = %.4f bits (code 0, 10, 110, 111)\n", H);
        printf("expected length with the uniform 2-bit code = %.4f bits\n", L);
        printf("excess = %.4f bits = D(p||q)/ln 2 = %.4f bits\n", L - H, D);
        CHECK_CLOSE(H, 1.75, 1e-15, "H = 7/4 bits");
        CHECK_CLOSE(L, 2.0, 1e-15, "two bits per symbol");
        CHECK_CLOSE(L - H, D, 1e-14, "excess length is the KL divergence");
    }

    /* ---------------------------------------------------------------- 9.8 */
    example("9.8", "Sanov's theorem for coin flips");
    {
        double a = 0.6, D = kl_bern(a, 0.5), rho = (1 - a) / a;
        printf("P(at least 60%% heads in n fair flips); D(0.6||0.5) = %.6f nats\n", D);
        printf("      n    -ln(P)/n    exact/refined\n");
        const long ns[3] = { 100, 1000, 10000 };
        double rate[3], ratio[3];
        for (int j = 0; j < 3; j++) {
            long n = ns[j], k0 = (long)lround(a * n);
            double lp = log_binom_tail_half(n, k0);
            double lref = -n * D - 0.5 * log(2 * M_PI * n * a * (1 - a)) - log(1 - rho);
            rate[j] = -lp / n;
            ratio[j] = exp(lp - lref);
            printf("  %5ld    %.6f    %.4f\n", n, rate[j], ratio[j]);
        }
        q_rate = rate[2];
        q_dsan = D;
        CHECK_CLOSE(D, 0.6 * log(1.2) + 0.4 * log(0.8), 1e-15, "Bernoulli KL closed form");
        CHECK(rate[0] > rate[1] && rate[1] > rate[2] && rate[2] > D, "rate decreases toward D from above");
        CHECK(fabs(rate[2] - D) < 0.02 * D, "n = 1e4 rate within 2% of D");
        CHECK(fabs(ratio[2] - 1) < 0.01 && fabs(ratio[2] - 1) < fabs(ratio[0] - 1),
              "refined (Bahadur-Rao) estimate converges");
    }

    /* ---------------------------------------------------------------- 9.9 */
    example("9.9", "KL between two Gaussians");
    {
        double rev, num = kl_gauss_grid(0.3, 1.0, -0.5, 1.7, 1e-3, &rev);
        double th = kl_gauss(0.3, 1.0, -0.5, 1.7), thr = kl_gauss(-0.5, 1.7, 0.3, 1.0);
        printf("KL(N(0.3,1) || N(-0.5,1.7)) = %.10f nats (closed form %.10f); reverse = %.6f\n",
               num, th, rev);
        CHECK_CLOSE(num, th, 1e-8, "discretized KL matches closed form");
        CHECK_CLOSE(rev, thr, 1e-8, "reverse KL matches its closed form");
        CHECK(fabs(num - rev) > 0.05, "KL is not symmetric");
    }

    /* ---------------------------------------------------------------- 9.10 */
    example("9.10", "Spectral accuracy of the midpoint sum");
    {
        double th = kl_gauss(0.3, 1.0, -0.5, 1.7);
        const double hs[5] = { 2.0, 1.6, 1.0, 0.8, 0.5 };
        double err[5];
        printf("  cell width h    |D_h - D|\n");
        for (int j = 0; j < 5; j++) {
            err[j] = fabs(kl_gauss_grid(0.3, 1.0, -0.5, 1.7, hs[j], NULL) - th);
            printf("  %.1f             %.2e\n", hs[j], err[j]);
        }
        q_err_h2 = err[0];
        q_err_h1 = err[2];
        CHECK(err[0] > 1e-3 && err[0] < 1e-1, "h = 2: error of order 1e-2");
        CHECK(err[1] > err[2] && err[2] > err[3], "error falls faster than any power");
        CHECK(err[2] < 1e-7, "h = 1 already better than 1e-7");
        CHECK(err[4] < 1e-13, "h = 0.5 at rounding level");
        /* faster than any power: halving h from 1.0 to 0.5 gains > 1e5, not 4 */
        CHECK(err[2] / fmax(err[4], 1e-300) > 1e5, "not algebraic convergence");
    }

    /* ---------------------------------------------------------------- 9.11 */
    example("9.11", "Free energy of a two-level system");
    {
        double E[2] = { 0.0, 1.0 }, T = 1.0, peq[2], p[2] = { 0.5, 0.5 };
        boltzmann(E, 2, T, peq);
        double U = 0.5 * (E[0] + E[1]), S = log(2.0);
        double Fp = U - T * S, Feq = -T * log(exp(-E[0] / T) + exp(-E[1] / T));
        double D = kl_nats(p, peq, 2);
        printf("p_eq = (%.6f, %.6f)\n", peq[0], peq[1]);
        printf("F[uniform] = %.6f   F_eq = %.6f   T*D(p||p_eq) = %.6f\n", Fp, Feq, T * D);
        CHECK_CLOSE(Fp - Feq, T * D, 1e-15, "F[p] - F_eq = T D");
        CHECK_CLOSE(Fp, 0.5 - log(2.0), 1e-15, "F[uniform] = 1/2 - ln 2");
        CHECK_CLOSE(Feq, -log(1 + exp(-1.0)), 1e-15, "F_eq = -ln(1 + 1/e)");
        double Ueq = peq[1], Seq = entropy_nats(peq, 2);
        CHECK_CLOSE(Ueq - T * Seq, Feq, 1e-15, "F_eq = U - TS at equilibrium");
    }

    /* ---------------------------------------------------------------- 9.12 */
    example("9.12", "The variational principle, tested");
    {
        g_rng = 3;    /* the same xorshift64* stream as theory_examples.c */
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
        printf("1000 random p: max |F[p] - F_eq - T KL(p||p_eq)| = %.1e, min KL = %.3e\n",
               worst, minD);
        CHECK(worst < 1e-13, "F[p] = F_eq + T KL to 1e-13");
        CHECK(minD > 0, "every random p has higher free energy");
        CHECK_CLOSE(minD, 0.2931, 1e-4, "quoted min KL 0.2931");
    }

    /* ---------------------------------------------------------------- 9.13 */
    double P[NL][NL], pi[NL], lam2 = 0;
    const double TL = 1.5;
    example("9.13", "A Metropolis chain on an energy ladder");
    {
        double E[NL];
        for (int i = 0; i < NL; i++) E[i] = i;
        ladder_matrix(TL, P);
        boltzmann(E, NL, TL, pi);
        double piP[NL], res = 0, db = 0, rows = 0;
        markov_step(P, pi, piP);
        for (int i = 0; i < NL; i++) {
            res = fmax(res, fabs(piP[i] - pi[i]));
            double rs = 0;
            for (int j = 0; j < NL; j++) {
                rs += P[i][j];
                db = fmax(db, fabs(pi[i] * P[i][j] - pi[j] * P[j][i]));
            }
            rows = fmax(rows, fabs(rs - 1));
        }
        printf("T = %.1f, levels E = 0..5, pi = Boltzmann:\n  pi =", TL);
        for (int i = 0; i < NL; i++) printf(" %.4f", pi[i]);
        printf("\n  max |row sum - 1| = %.1e   max |pi P - pi| = %.1e   max detailed-balance defect = %.1e\n",
               rows, res, db);
        CHECK(rows < 1e-15, "P is stochastic");
        CHECK(res < 1e-15, "Boltzmann is stationary");
        CHECK(db < 1e-15, "detailed balance");
        /* Symmetrize S = D^1/2 P D^-1/2 and diagonalize with Chapter 2's Jacobi. */
        double S[NL * NL], eig[NL];
        for (int i = 0; i < NL; i++)
            for (int j = 0; j < NL; j++) S[i * NL + j] = sqrt(pi[i] / pi[j]) * P[i][j];
        jacobi_eigenvalues(S, NL, eig);
        lam2 = fmax(fabs(eig[0]), fabs(eig[NL - 2]));
        printf("  eigenvalues of P:");
        for (int i = NL - 1; i >= 0; i--) printf(" %.4f", eig[i]);
        printf("\n  second-largest modulus |lambda_2| = %.4f\n", lam2);
        CHECK_CLOSE(eig[NL - 1], 1.0, 1e-12, "top eigenvalue is 1");
        CHECK(eig[0] > -1 && lam2 < 1, "spectral gap: |lambda_2| < 1");
    }

    /* ---------------------------------------------------------------- 9.14 */
    example("9.14", "The H-theorem on the ladder");
    {
        double p[NL] = { 0 }, nx[NL];
        p[NL - 1] = 1.0;   /* start at the top of the ladder */
        double Dprev = kl_nats(p, pi, NL), Dlast = 0, ratio = 0;
        int mono = 1;
        printf("    t    D(p_t || pi) [nats]\n");
        for (int t = 0; t <= 60; t++) {
            double D = kl_nats(p, pi, NL);
            if (t == 0 || t == 1 || t == 2 || t == 5 || t == 10 || t == 20 || t == 40 || t == 60)
                printf("  %3d    %.6e\n", t, D);
            if (t > 0 && D > Dprev + 1e-16) mono = 0;
            if (t == 60) ratio = D / Dlast;
            Dlast = D;
            Dprev = D;
            markov_step(P, p, nx);
            memcpy(p, nx, sizeof p);
        }
        printf("D(61)/D(60) at t = 60: %.6f   |lambda_2|^2 = %.6f\n", ratio, lam2 * lam2);
        CHECK(mono, "D(p_t || pi) never increases");
        CHECK_CLOSE(ratio, lam2 * lam2, 1e-4, "asymptotic decay rate is lambda_2^2");
    }

    /* ---------------------------------------------------------------- 9.15 */
    example("9.15", "The course's entropy rate");
    {
        double r4 = logistic_entropy_rate(4.0, 8), r32 = logistic_entropy_rate(3.2, 8);
        double lam = lyapunov_logistic(4.0);
        printf("H_8/8 at r = 4.0: %.3f bits/step;  at r = 3.2: %.3f bits/step\n", r4, r32);
        printf("Lyapunov exponent at r = 4: %.6f, lambda/ln 2 = %.3f bits/step\n", lam, lam / LN2);
        CHECK_CLOSE(r4, 1.0, 2e-3, "one bit per step at r = 4");
        CHECK_CLOSE(r32, 0.0, 1e-12, "no information at r = 3.2");
        CHECK_CLOSE(lam, LN2, 1e-5, "lambda = ln 2 at r = 4");
        double a = logistic_iterate(3.2, 0.31415926, 100000), b = 3.2 * a * (1 - a);
        double lo = fmin(a, b), hi = fmax(a, b), disc = sqrt((3.2 - 3) * (3.2 + 1));
        printf("r = 3.2 two-cycle: %.4f and %.4f, both >= 1/2, so every symbol is 1\n", lo, hi);
        CHECK_CLOSE(lo, (4.2 - disc) / 6.4, 1e-12, "lower 2-cycle point, closed form");
        CHECK_CLOSE(hi, (4.2 + disc) / 6.4, 1e-12, "upper 2-cycle point, closed form");
        CHECK(lo >= 0.5, "both points above the cut");
    }

    /* ---------------------------------------------------------------- 9.16 */
    example("9.16", "Two estimators of the entropy rate");
    {
        printf("symbolic dynamics, partition at x = 1/2, n = 2e5:\n");
        printf("   r     H_8/8    h_8 = H_9 - H_8\n");
        const double rs[3] = { 4.0, 3.5, 3.2 };
        double hk[3], Hk8[3];
        for (int j = 0; j < 3; j++) {
            double H8 = block_entropy(rs[j], 8, 200000, 0.5), H9 = block_entropy(rs[j], 9, 200000, 0.5);
            Hk8[j] = H8 / 8;
            hk[j] = H9 - H8;
            printf("  %.1f   %.4f   %.4f\n", rs[j], Hk8[j], hk[j]);
        }
        CHECK_CLOSE(hk[0], 1.0, 5e-3, "r = 4: conditional entropy = 1 bit/step");
        CHECK_CLOSE(Hk8[0], 1.0, 5e-4, "r = 4: H_8/8 = 1 bit/step");
        CHECK_CLOSE(Hk8[1], 0.25, 1e-3, "r = 3.5: H_8/8 = 2/8");
        CHECK(hk[1] < 1e-3, "r = 3.5: h_8 = 0");
        CHECK(Hk8[2] < 1e-12 && fabs(hk[2]) < 1e-12, "r = 3.2: everything zero");
    }

    /* ---------------------------------------------------------------- 9.17 */
    example("9.17", "Excess entropy of the 4-cycle");
    {
        double x = logistic_iterate(3.5, 0.31415926, 100000);
        printf("r = 3.5 attracting 4-cycle:");
        int ones = 0;
        double minx = 1;
        for (int i = 0; i < 4; i++) {
            printf(" %.4f", x);
            ones += x >= 0.5;
            minx = fmin(minx, fabs(x - 0.5));
            x = 3.5 * x * (1 - x);
        }
        printf("\n   k   H_k     H_k/k   h_k = H_{k+1} - H_k\n");
        double H[11];
        for (int k = 1; k <= 10; k++) H[k] = block_entropy(3.5, k, 200000, 0.5);
        for (int k = 1; k <= 9; k++)
            printf("  %2d   %.4f  %.4f  %.4f\n", k, H[k], H[k] / k, H[k + 1] - H[k]);
        printf("excess entropy C = lim (H_k - k h) = %.4f bits\n", H[9]);
        CHECK(ones == 3, "symbols 0111: three of the four points lie above 1/2");
        CHECK(minx < 0.001, "one cycle point sits within 1e-3 of the cut");
        CHECK_CLOSE(H[1], h2(0.25), 1e-3, "H_1 = H2(1/4) = 0.811");
        CHECK_CLOSE(H[2], 1.5, 1e-3, "H_2 = 1.5 bits");
        for (int k = 3; k <= 10; k++) CHECK_CLOSE(H[k], 2.0, 1e-3, "H_k = 2 bits for k >= 3");
    }

    /* ---------------------------------------------------------------- 9.18 */
    example("9.18", "The bit shift at r = 4");
    {
        long n = 1L << 22;
        int k = 8, nb = 1 << k;
        long *cnt = calloc((size_t)nb, sizeof *cnt);
        double x = 0.31415926;
        for (int i = 0; i < 1000; i++) x = 4 * x * (1 - x);
        unsigned blk = 0;
        for (long i = 0; i < n + k - 1; i++) {
            x = 4 * x * (1 - x);
            blk = ((blk << 1) | (x >= 0.5 ? 1u : 0u)) & (unsigned)(nb - 1);
            if (i >= k - 1) cnt[blk]++;
        }
        int seen = 0;
        double dev = 0;
        for (int b = 0; b < nb; b++) {
            seen += cnt[b] > 0;
            dev = fmax(dev, fabs((double)cnt[b] / n * nb - 1.0));
        }
        free(cnt);
        double sigma = sqrt((double)nb / n);   /* binomial relative std of one block */
        printf("8-blocks seen: %d of %d; max relative deviation from 1/256 = %.4f (one-sigma noise %.4f)\n",
               seen, nb, dev, sigma);
        double hc = block_entropy(4.0, 11, n, 0.3) - block_entropy(4.0, 10, n, 0.3);
        printf("cut at x = 0.3 (not generating): h_10 = %.4f bits/step < 1\n", hc);
        q_dev = dev;
        q_sigma = sigma;
        q_hc = hc;
        CHECK(seen == nb, "all 256 blocks occur");
        CHECK(dev < 4.5 * sigma, "blocks equally likely within sampling noise");
        CHECK(hc < 0.8 && hc > 0.75, "non-generating partition gives less than h_KS");
    }

    /* ---------------------------------------------------------------- 9.19 */
    example("9.19", "Pesin's identity across the chaotic band");
    {
        long n = 1L << 22;
        const double rs[4] = { 3.7, 3.8, 3.9, 4.0 };
        printf("   r     lambda/ln2   h_12 (n = 2^22)   difference\n");
        for (int j = 0; j < 4; j++) {
            double lam = lyapunov_logistic(rs[j]) / LN2;
            double h = block_entropy(rs[j], 13, n, 0.5) - block_entropy(rs[j], 12, n, 0.5);
            printf("  %.1f    %.4f       %.4f            %+.4f\n", rs[j], lam, h, h - lam);
            CHECK(fabs(h - lam) < 0.03 * lam, "Pesin within 3%% at r = %.1f", rs[j]);
            CHECK(h - lam > -0.002, "finite-k estimate approaches from above");
        }
    }

    /* ---------------------------------------------------------------- 9.20 */
    example("9.20", "The plug-in entropy estimator is biased low");
    {
        enum { B = 8 };
        const int n = 100, trials = 20000;
        g_rng = 20;
        double sum = 0;
        for (int t = 0; t < trials; t++) {
            int cnt[B] = { 0 };
            for (int i = 0; i < n; i++) cnt[(int)(rng_uniform() * B)]++;
            double p[B];
            for (int b = 0; b < B; b++) p[b] = (double)cnt[b] / n;
            sum += entropy_bits(p, B);
        }
        double mean = sum / trials, mm = (B - 1) / (2.0 * n * LN2);
        printf("uniform on 8 bins, n = 100, 20000 trials: mean plug-in H = %.4f bits\n", mean);
        printf("true H = 3 bits; bias = %.4f; Miller-Madow (B-1)/(2n ln2) = %.4f\n", 3.0 - mean, mm);
        CHECK(mean < 3.0, "biased low");
        CHECK_CLOSE(3.0 - mean, mm, 0.004, "bias matches Miller-Madow");
        CHECK_CLOSE(mm, 0.0505, 5e-5, "quoted 0.0505");
    }

    /* ---------------------------------------------------------------- 9.21 */
    example("9.21", "The noise floor of a density comparison");
    {
        enum { B = 64 };
        double pt[B];
        for (int b = 0; b < B; b++)
            pt[b] = 2 / M_PI * (asin(sqrt((b + 1.0) / B)) - asin(sqrt((double)b / B)));
        const long ns = 1L << 20;
        long cnt[B] = { 0 };
        double x = 0.31415926;
        for (int i = 0; i < 1000; i++) x = 4 * x * (1 - x);
        for (long i = 0; i < ns; i++) {
            x = 4 * x * (1 - x);
            int b = (int)(x * B);
            cnt[b < B ? b : B - 1]++;
        }
        double pe2[B];
        for (int b = 0; b < B; b++) pe2[b] = (double)cnt[b] / ns;
        double Dh = kl_nats(pe2, pt, B), Dexp = (B - 1) / (2.0 * ns);
        printf("KL(empirical || invariant density), 64 bins, 2^20 samples = %.2e nats "
               "(pure sampling noise predicts (B-1)/2n = %.2e)\n", Dh, Dexp);
        q_dh = Dh;
        CHECK(Dh < 5 * Dexp, "orbit histogram at the sampling-noise level");
        double ptsum = 0;
        for (int b = 0; b < B; b++) ptsum += pt[b];
        CHECK_CLOSE(ptsum, 1.0, 1e-14, "arcsine bin masses sum to one");

        /* Independent samples x = sin^2(pi U / 2) from the same density. */
        g_rng = 21;
        const long m = 1L << 14;
        const int trials = 400;
        double sum = 0;
        for (int t = 0; t < trials; t++) {
            long c[B] = { 0 };
            for (long i = 0; i < m; i++) {
                double s = sin(0.5 * M_PI * rng_uniform());
                int b = (int)(s * s * B);
                c[b < B ? b : B - 1]++;
            }
            double pp[B];
            for (int b = 0; b < B; b++) pp[b] = (double)c[b] / m;
            sum += kl_nats(pp, pt, B);
        }
        double mean = sum / trials, fl = (B - 1) / (2.0 * m);
        printf("i.i.d. arcsine samples, n = 2^14, 400 trials: mean KL = %.3e (floor %.3e, ratio %.3f)\n",
               mean, fl, mean / fl);
        CHECK_CLOSE(mean / fl, 1.0, 0.03, "mean plug-in KL equals (B-1)/2n");
    }

    /* ------------------------------------------------------ exercises */
    printf("\n--- Exercise answers\n");
    {
        /* 9.2: fair die and the sum of two dice */
        double die[6], sum2[11] = { 0 };
        for (int i = 0; i < 6; i++) die[i] = 1.0 / 6;
        for (int a = 1; a <= 6; a++)
            for (int b = 1; b <= 6; b++) sum2[a + b - 2] += 1.0 / 36;
        double hd = entropy_bits(die, 6), hs = entropy_bits(sum2, 11);
        printf("Ex 9.2: H(die) = %.4f bits, H(sum of two dice) = %.4f bits\n", hd, hs);
        CHECK_CLOSE(hd, log2(6.0), 1e-14, "die entropy log2 6");
        CHECK_CLOSE(hd, 2.585, 5e-4, "quoted 2.585");
        CHECK_CLOSE(hs, 3.2744, 5e-5, "quoted 3.2744");

        /* 9.4: BSC capacity at f = 0.1 */
        double C = 0;
        for (int i = 1; i < 1000; i++) {
            double joint[4];
            bsc_joint(i / 1000.0, 0.1, joint);
            C = fmax(C, mutual_info_bits(joint, 2, 2));
        }
        printf("Ex 9.4: max over inputs of I = %.4f bits = 1 - H2(0.1)\n", C);
        CHECK_CLOSE(C, 1 - h2(0.1), 1e-12, "capacity attained by uniform input");
        CHECK_CLOSE(C, 0.531, 5e-4, "quoted 0.531");

        /* 9.5: I(X;Y) = D(p(x,y) || p(x) p(y)) */
        double joint[4], prod[4] = { 0.25, 0.25, 0.25, 0.25 };
        bsc_joint(0.5, 0.1, joint);
        printf("Ex 9.5: D(p(x,y) || p(x)p(y)) = %.4f bits\n", kl_nats(joint, prod, 4) / LN2);
        CHECK_CLOSE(kl_nats(joint, prod, 4) / LN2, 1 - h2(0.1), 1e-13, "MI is a KL divergence");

        /* 9.6: non-uniform input */
        bsc_joint(0.2, 0.1, joint);
        double mi = mutual_info_bits(joint, 2, 2);
        printf("Ex 9.6: P(X=1) = 0.2: P(Y=1) = 0.26, H2(0.26) = %.4f, I = %.4f bits\n", h2(0.26), mi);
        CHECK_CLOSE(h2(0.26), 0.8267, 5e-5, "quoted H2(0.26)");
        CHECK_CLOSE(mi, 0.3578, 5e-5, "quoted I = 0.3578");

        /* 9.9: Pinsker for the coins */
        printf("Ex 9.9: ||p-q||_1^2/2 = %.2f <= %.4f and %.4f\n", 0.5 * 0.8 * 0.8,
               kl_bern(0.5, 0.9), kl_bern(0.9, 0.5));
        CHECK(0.32 <= kl_bern(0.9, 0.5) && 0.32 <= kl_bern(0.5, 0.9), "Pinsker on the coins");

        /* 9.11: reversed dyadic code */
        double p[4] = { 0.5, 0.25, 0.125, 0.125 }, q[4] = { 0.125, 0.125, 0.25, 0.5 };
        double L = 0;
        for (int i = 0; i < 4; i++) L += p[i] * (-log2(q[i]));
        double D = kl_nats(p, q, 4) / LN2;
        printf("Ex 9.11: L = %.4f bits, D = %.4f bits\n", L, D);
        CHECK_CLOSE(L, 2.625, 1e-15, "quoted 2.625");
        CHECK_CLOSE(D, 0.875, 1e-14, "quoted 0.875");

        /* 9.12: 700 heads in 1000 */
        double D7 = kl_bern(0.7, 0.5);
        printf("Ex 9.12: D(0.7||0.5) = %.6f nats, exp(-1000 D) = %.2e, exact P = %.2e\n",
               D7, exp(-1000 * D7), exp(log_binom_tail_half(1000, 700)));
        CHECK_CLOSE(D7, 0.082283, 5e-7, "quoted 0.082283");
        CHECK_CLOSE(exp(-1000 * D7) / 1.84e-36, 1.0, 0.01, "quoted 1.84e-36");
        CHECK_CLOSE(exp(log_binom_tail_half(1000, 700)) / 8.8e-38, 1.0, 0.01, "quoted exact 8.8e-38");

        /* 9.14: reverse Gaussian KL */
        printf("Ex 9.14: reverse closed form = %.6f nats\n", kl_gauss(-0.5, 1.7, 0.3, 1.0));
        CHECK_CLOSE(kl_gauss(-0.5, 1.7, 0.3, 1.0), 0.734372, 5e-7, "quoted 0.734372");
        CHECK_CLOSE(kl_gauss(1.0, 2.0, 0.0, 2.0), 1.0 / 8.0, 1e-15, "equal variance: dmu^2 / 2 sigma^2");

        /* 9.17: two-level T D -> 1/2 as T -> 0 */
        double Tt = 0.01, td = (0.5 - Tt * log(2.0)) + Tt * log(1 + exp(-1 / Tt));
        double pu[2] = { 0.5, 0.5 }, pq[2];
        double E2[2] = { 0, 1 };
        boltzmann(E2, 2, Tt, pq);
        printf("Ex 9.17: T = 0.01: T*D(uniform || p_eq) = %.6f (direct %.6f)\n", td, Tt * kl_nats(pu, pq, 2));
        CHECK_CLOSE(td, Tt * kl_nats(pu, pq, 2), 1e-12, "T D formula");
        CHECK_CLOSE(td, 0.493069, 5e-7, "quoted 0.493069");

        /* 9.20: uniform start on the ladder: S falls while F falls */
        double pl[NL], nx2[NL], E[NL];
        for (int i = 0; i < NL; i++) { pl[i] = 1.0 / NL; E[i] = i; }
        double Sprev = entropy_nats(pl, NL), Fprev = 1e9, S0 = Sprev;
        int sdown = 1, fdown = 1;
        for (int t = 0; t < 300; t++) {
            double U = 0;
            for (int i = 0; i < NL; i++) U += pl[i] * E[i];
            double S = entropy_nats(pl, NL), F = U - TL * S;
            if (t > 0 && S > Sprev + 1e-15) sdown = 0;
            if (F > Fprev + 1e-15) fdown = 0;
            Sprev = S;
            Fprev = F;
            markov_step(P, pl, nx2);
            memcpy(pl, nx2, sizeof pl);
        }
        printf("Ex 9.20: S from %.4f to %.4f nats while F decreases monotonically\n",
               S0, entropy_nats(pl, NL));
        CHECK(sdown && fdown, "entropy and free energy both fall from the uniform start");
        CHECK_CLOSE(entropy_nats(pl, NL), entropy_nats(pi, NL), 1e-6, "S -> S_eq");

        /* 9.21: C for r = 3.5 */
        double c = block_entropy(3.5, 8, 200000, 0.5) - 8 * (block_entropy(3.5, 9, 200000, 0.5) -
                                                            block_entropy(3.5, 8, 200000, 0.5));
        printf("Ex 9.21: C = H_8 - 8 h_8 = %.4f bits\n", c);
        CHECK_CLOSE(c, 2.0, 1e-3, "C = 2 bits");

        /* 9.22: iid 90/10 coin has C = 0 */
        printf("Ex 9.22: iid 90/10 coin: H_k = k * %.4f, C = 0\n", h2(0.1));

        /* 9.24: lambda at r = 4 from the invariant density */
        long M = 4000000;
        double s = 0;
        for (long i = 0; i < M; i++) s += log(fabs(4 * cos(M_PI * (i + 0.5) / M)));
        printf("Ex 9.24: int ln|4 cos(pi theta)| d theta = %.6f (ln 2 = %.6f)\n", s / M, LN2);
        CHECK_CLOSE(s / M, LN2, 1e-5, "lambda = ln 2 from the density");

        /* 9.26: samples needed to resolve 1e-4 nats with 64 bins */
        double nneed = 63 / (2 * 1e-4);
        printf("Ex 9.26: (B-1)/(2 D) = %.0f samples\n", nneed);
        CHECK_CLOSE(nneed, 315000, 1e-12, "quoted 315000");
        printf("Ex 9.28: nominal floor (B-1)/2n for 4096 bins, 1024 samples = %.4f nats\n", 4095 / 2048.0);
        CHECK_CLOSE(4095 / 2048.0, 2.0, 1e-3, "quoted ~2 nats");

        /* 9.12: prefactor of the 700-heads estimate */
        double pref = 1 / ((1 - 3.0 / 7.0) * sqrt(2 * M_PI * 1000 * 0.21));
        printf("Ex 9.12: prefactor 1/((1-3/7) sqrt(2 pi 1000 0.21)) = %.4f\n", pref);
        CHECK_CLOSE(pref, 0.048, 5e-4, "quoted prefactor 0.048");
        CHECK_CLOSE(pref * exp(-1000 * D7) / exp(log_binom_tail_half(1000, 700)), 1.0, 0.01,
                    "refined estimate within a percent of the exact tail");

        /* 9.15: predicted vs observed error ratio between h = 2 and h = 1 */
        double pred = exp(-1.5 * M_PI * M_PI), obs = q_err_h1 / q_err_h2;
        printf("Ex 9.15: predicted ratio %.2e, observed %.2e\n", pred, obs);
        CHECK_CLOSE(pred / 3.7e-7, 1.0, 0.03, "quoted 3.7e-7");
        CHECK_CLOSE(obs / 1.55e-6, 1.0, 0.03, "quoted 1.6e-6");

        /* 9.23: cut between the two points of the 2-cycle */
        double h1c = block_entropy(3.2, 1, 200000, 0.65), h5c = block_entropy(3.2, 5, 200000, 0.65);
        printf("Ex 9.23: r = 3.2, cut at 0.65: H_1 = %.4f, H_5 = %.4f bits\n", h1c, h5c);
        CHECK_CLOSE(h1c, 1.0, 1e-6, "H_1 = 1 bit");
        CHECK_CLOSE(h5c, 1.0, 1e-6, "H_5 = 1 bit");
        double tval = 0.3 * 0.7;
        CHECK_CLOSE(tval, 0.21, 1e-15, "a(1-a) = 0.21");
    }

    /* ------------------------------------------- numbers in the discussion */
    printf("\n--- Numbers quoted in the discussion\n");
    {
        /* 9.5: Pinsker bound on two coins is in Ex 9.9; 9.6: exactly twice */
        double ratio6 = kl_bern(0.1, 0.9) / (kl_bern(0.1, 0.5) + kl_bern(0.5, 0.9));
        printf("9.6: D(a||c) / (D(a||b) + D(b||c)) = %.12f\n", ratio6);
        CHECK_CLOSE(ratio6, 2.0, 1e-12, "direct route exactly twice the indirect one");
        printf("9.2: two dice as ordered pair: %.2f bits\n", 2 * log2(6.0));
        CHECK_CLOSE(2 * log2(6.0), 5.17, 5e-3, "quoted 5.17");
        printf("9.8: (rate - D)/D at n = 1e4 = %.4f; ln n/(2n)/D = %.4f\n",
               (q_rate - q_dsan) / q_dsan, log(1e4) / 2e4 / q_dsan);
        CHECK((q_rate - q_dsan) / q_dsan > 0.015 && (q_rate - q_dsan) / q_dsan < 0.02, "almost 2%% of D");
        printf("9.13: spectral gap 1 - |lambda_2| = %.4f\n", 1 - lam2);
        CHECK_CLOSE(1 - lam2, 0.136, 5e-4, "quoted gap 0.136");
        printf("9.14: -ln pi_5 = %.4f\n", -log(pi[NL - 1]));
        CHECK_CLOSE(-log(pi[NL - 1]), 4.035196, 1e-6, "D(p_0||pi) = -ln pi_5");
        printf("9.18: max deviation / sigma = %.2f; cut-0.3 deficit = %.3f\n", q_dev / q_sigma, 1 - q_hc);
        CHECK_CLOSE(q_dev / q_sigma, 2.4, 0.05, "quoted 2.4 sigma");
        CHECK(1 - q_hc > 0.2 && 1 - q_hc < 0.25, "almost a quarter");
        printf("9.19: Lorenz lambda/ln 2 = %.2f bits per unit time\n", 0.906 / LN2);
        CHECK_CLOSE(0.906 / LN2, 1.3, 0.01, "quoted ~1.3 bits per unit time");
        double two_n_d = 2.0 * (1L << 20) * q_dh;
        printf("9.21: D/floor = %.2f, 2nD = %.1f, sqrt(126) = %.2f, z = %.2f\n",
               q_dh / (63 / (2.0 * (1L << 20))), two_n_d, sqrt(126.0), (two_n_d - 63) / sqrt(126.0));
        CHECK_CLOSE(q_dh / (63 / (2.0 * (1L << 20))), 1.34, 0.004, "quoted 1.34 times the floor");
        CHECK_CLOSE(two_n_d, 84.7, 0.002, "quoted 2nD = 84.7");
        CHECK(fabs((two_n_d - 63) / sqrt(126.0) - 2.0) < 0.15, "about two standard deviations");

        /* 9.1 intro: twenty questions on (1/2, 1/4, 1/8, 1/8) */
        double qs = 0.5 * 1 + 0.25 * 2 + 0.125 * 3 + 0.125 * 3;
        printf("9.1: average number of questions for (1/2,1/4,1/8,1/8) = %.4f\n", qs);
        CHECK_CLOSE(qs, 1.75, 1e-15, "quoted 1.75 questions");

        /* 9.1.1: 1 - sum p^2 is not additive */
        double g1 = 1 - 2 * 0.25, g2 = 1 - 4 * 0.0625;
        printf("9.1.1: 1 - sum p^2: one fair coin %.4f, two independent fair coins %.4f\n", g1, g2);
        CHECK_CLOSE(g1, 0.5, 1e-15, "quoted 1/2");
        CHECK_CLOSE(g2, 0.75, 1e-15, "quoted 3/4, not 1");

        /* 9.1.2: three-fold repetition code on the BSC */
        double f = 0.1, prep = 3 * f * f * (1 - f) + f * f * f;
        printf("9.1.2: majority of three on BSC(0.1): error %.4f at rate 1/3\n", prep);
        CHECK_CLOSE(prep, 0.028, 1e-12, "quoted 0.028");
        CHECK(1.0 / 3.0 < 1 - h2(0.1), "repetition rate below capacity");

        /* 9.2.2: chi^2 approximation to the Sanov rate at a = 0.6 */
        double quad = 2 * 0.1 * 0.1;
        printf("9.2.2: 2(a - 1/2)^2 = %.4f vs D(0.6||0.5) = %.6f\n", quad, kl_bern(0.6, 0.5));
        CHECK_CLOSE(quad, 0.02, 1e-15, "quoted 0.02");
        CHECK(quad < kl_bern(0.6, 0.5), "quadratic below exact rate");
        CHECK_CLOSE(log(1.2) * 0.6 + 0.4 * log(0.8), log(2.0) + 0.6 * log(0.6) + 0.4 * log(0.4), 1e-15,
                    "D(a||1/2) = ln 2 - S(a)");

        /* 9.3.1: energy and entropy parts of Example 9.11 */
        double E2b[2] = { 0, 1 }, pe[2];
        boltzmann(E2b, 2, 1.0, pe);
        double dE = 0.5 - pe[1], dS = LN2 - entropy_nats(pe, 2);
        printf("9.3.1: uniform vs eq: energy excess %.6f, T * entropy excess %.6f, net %.6f\n",
               dE, dS, dE - dS);
        CHECK_CLOSE(dE, 0.231059, 5e-7, "quoted energy excess 0.231059");
        CHECK_CLOSE(dS, 0.110944, 5e-7, "quoted entropy excess 0.110944");
        CHECK_CLOSE(dE - dS, 0.120115, 5e-7, "net equals T D = 0.120115");

        /* 9.4.2: bits per decimal digit, and the 53 bits of a double */
        printf("9.4.2: log2(10) = %.4f bits per decimal digit; double significand = %d bits\n",
               log2(10.0), DBL_MANT_DIG);
        CHECK_CLOSE(log2(10.0), 3.32, 5e-3, "quoted 3.32 bits");
        CHECK(DBL_MANT_DIG == 53, "53-bit significand");
        CHECK_CLOSE(log(1e16) / LN2, 53.0, 0.5, "1e-16 error reaches order one in about 53 steps");
    }

    return book_finish(9);
}
