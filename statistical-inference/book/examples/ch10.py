"""ch10.py - the worked examples of Chapter 10, Bayesian Inference.

Prints the output quoted in book/10-bayesian-inference.md and checks every
number the chapter states against an independent value: a closed form, a
quadrature of likelihood x prior, a second algorithm (a grid, a sequential
update, a Monte Carlo) or a known constant.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, BELOW, ABOVE, book_finish
import statkit

from scipy import integrate, optimize, signal, special, stats


def log_binom(n, k):
    return special.gammaln(n + 1) - special.gammaln(k + 1) - special.gammaln(n - k + 1)


def beta_quad(f, a, b):
    """E[f(p)] under Beta(a, b) by quadrature with the algebraic weight
    p^(a-1) (1-p)^(b-1), which handles the endpoint singularities."""
    return integrate.quad(f, 0.0, 1.0, weight="alg", wvar=(a - 1.0, b - 1.0),
                          epsabs=0, epsrel=1e-12, limit=200)[0] / special.beta(a, b)


# The running data sets (seeds as in THEORY.md)
P_Z, N_SHOTS = 0.75, 1000
SHOTS = np.random.default_rng(1001).random(N_SHOTS) < P_Z

# =============================================================================
# 10.1 Bayes' theorem for parameters
# =============================================================================

example("10.1", "Three candidate preparations")
k10 = int(SHOTS[:10].sum())
cands = np.array([0.75, 0.5, 0.25])
prior3 = np.full(3, 1 / 3)
like3 = cands**k10 * (1 - cands) ** (10 - k10)
post3 = like3 * prior3 / np.sum(like3 * prior3)
print(f"first 10 z-basis shots (seed 1001): k = {k10} up")
print("theta      p_z    prior   likelihood    posterior")
for th, p, pr, l, po in zip(("pi/3", "pi/2", "2pi/3"), cands, prior3, like3, post3):
    print(f"{th:6s}   {p:.2f}   {pr:.4f}   {l:.4e}   {po:.6f}")
seq = prior3.copy()
for s in SHOTS[:10]:
    seq = seq * (cands if s else 1 - cands)
    seq /= seq.sum()
CHECK(np.max(np.abs(seq - post3)) < 1e-14, "ten one-shot updates = one batch update")
# two-hypothesis check against the event form of Bayes' theorem (Chapter 1's bayes_posterior)
lr_two = statkit.bayes_posterior(0.5, like3[0], like3[1])
CHECK_CLOSE(lr_two, like3[0] / (like3[0] + like3[1]), 1e-14, "bayes_posterior: pi/3 against pi/2 alone")
print(f"pi/3 against pi/2 alone (bayes_posterior, prior 1/2): {lr_two:.6f}")
CHECK_CLOSE(post3[0], 0.75**9 * 0.25 / (0.75**9 * 0.25 + 0.5**10 + 0.25**9 * 0.75), 1e-14,
            "posterior of pi/3 by hand (k = 9)")
CHECK(k10 == 9, "k = 9 of the first 10 shots")

example("10.2", "A grid posterior for p_z")
grid = (np.arange(2000) + 0.5) / 2000
post_g = grid**k10 * (1 - grid) ** (10 - k10)          # uniform prior
post_g /= post_g.sum()
gmean = float(np.sum(grid * post_g))
gsd = math.sqrt(float(np.sum((grid - gmean) ** 2 * post_g)))
gmode = float(grid[np.argmax(post_g)])
print(f"uniform prior, k = {k10} of 10, grid of 2000 midpoints:")
print(f"  posterior mean {gmean:.6f}  sd {gsd:.6f}  mode {gmode:.4f}")
print(f"  closed forms: mean (k + 1)/(n + 2) = {(k10 + 1) / 12:.6f}, mode k/n = {k10 / 10:.4f}")
mass_above_half = float(post_g[grid > 0.5].sum())
print(f"  posterior P(p_z > 1/2) = {mass_above_half:.6f}")
CHECK_CLOSE(gmean, (k10 + 1) / 12, 1e-6, "grid mean = (k+1)/(n+2)")
b_ab = statkit.Beta(k10 + 1, 10 - k10 + 1)
CHECK_CLOSE(gsd, b_ab.std(), 1e-6, "grid sd = Beta(k+1, n-k+1) sd")
CHECK_CLOSE(gmode, k10 / 10, 2.5e-4, "grid mode = k/n")
CHECK_CLOSE(mass_above_half, float(b_ab.sf(0.5)), 1e-6, "P(p > 1/2) = Beta sf")

example("10.3", "Is the z-basis coin fair? A Bayes factor")
print("  n      k    log10 m(k | p = 1/2)   log10 m(k | uniform)   log10 B01")
bf_rows = []
for n in (10, 1000):
    k = int(SHOTS[:n].sum())
    lm0 = (log_binom(n, k) - n * math.log(2)) / math.log(10)
    lm1 = -math.log(n + 1) / math.log(10)
    bf_rows.append(lm0 - lm1)
    print(f"{n:5d}  {k:5d}   {lm0:20.4f}   {lm1:20.4f}   {lm0 - lm1:9.4f}")
    # independent: the marginal likelihood under the uniform prior by quadrature (scaled)
    lmax = k * math.log(k / n) + (n - k) * math.log1p(-k / n)
    q = integrate.quad(lambda p: math.exp(k * math.log(p) + (n - k) * math.log1p(-p) - lmax), 0, 1,
                       points=[k / n], epsabs=0, epsrel=1e-12, limit=200)[0]
    lm1_q = (log_binom(n, k) + lmax + math.log(q)) / math.log(10)
    CHECK_CLOSE(lm1, lm1_q, 1e-9, f"m(k | uniform) = 1/(n+1) by quadrature, n = {n}")
print(f"B01 at n = 10: {10 ** bf_rows[0]:.4f}")
CHECK_CLOSE(10 ** bf_rows[0], 11 * math.comb(10, 9) / 1024, 1e-12, "B01 = (n+1) C(n,k) 2^-n at n = 10")
CHECK(bf_rows[1] < -50, "n = 1000: p = 1/2 rejected by more than 50 decades")

example("10.4", "Mean, median and mode of a skewed posterior")
a4, b4 = 10.5, 0.5
pb = statkit.Beta(a4, b4)
pmean, pmed = pb.mean(), float(pb.ppf(0.5))
print(f"k = n = 10 with the Jeffreys prior: posterior Beta({a4}, {b4})")
print(f"  mean {pmean:.6f}   median {pmed:.6f}   mode 1 (the density diverges at p = 1)")
sq = optimize.minimize_scalar(lambda a: beta_quad(lambda p: (p - a) ** 2, a4, b4), bounds=(0.8, 1.0),
                              method="bounded", options={"xatol": 1e-10})
ab = optimize.minimize_scalar(lambda a: beta_quad(lambda p: abs(p - a), a4, b4), bounds=(0.8, 1.0),
                              method="bounded", options={"xatol": 1e-10})
print(f"  argmin E[(p - a)^2] = {sq.x:.6f}   argmin E|p - a| = {ab.x:.6f}")
print(f"  expected squared loss at the mean {sq.fun:.6e}, at the median "
      f"{beta_quad(lambda p: (p - pmed) ** 2, a4, b4):.6e}")
CHECK_CLOSE(sq.x, 10.5 / 11, 1e-6, "squared loss is minimized by the posterior mean")
CHECK_CLOSE(ab.x, pmed, 1e-5, "absolute loss is minimized by the posterior median")
CHECK_CLOSE(sq.fun, pb.var(), 1e-10, "minimum expected squared loss = posterior variance")
CHECK(pmed > pmean, "the median lies above the mean for this left-skewed law")

example("10.5", "Equal-tailed and highest-density intervals")
et = (float(pb.ppf(0.025)), float(pb.ppf(0.975)))
hpd = (float(pb.ppf(0.05)), 1.0)
print(f"Beta(10.5, 0.5): equal-tailed [{et[0]:.4f}, {et[1]:.6f}] length {et[1] - et[0]:.4f}")
print(f"                 highest density [{hpd[0]:.4f}, 1] length {1 - hpd[0]:.4f}")
CHECK_CLOSE(beta_quad(lambda p: 1.0 if p >= hpd[0] else 0.0, a4, b4), 0.95, 1e-6, "HPD mass 0.95 (quadrature)")
CHECK(1 - hpd[0] < et[1] - et[0], "HPD shorter than equal-tailed")
# a symmetric-looking posterior: Beta(751.5, 249.5), HPD found by solving pdf(l) = pdf(u), mass 0.95
k_all = int(SHOTS.sum())
pbig = statkit.Beta(k_all + 0.5, N_SHOTS - k_all + 0.5)


def hpd_gap(l):
    u = float(pbig.ppf(float(pbig.cdf(l)) + 0.95))
    return float(pbig.logpdf(u) - pbig.logpdf(l))


lh = optimize.brentq(hpd_gap, float(pbig.ppf(0.001)), float(pbig.ppf(0.049)), xtol=1e-14)
uh = float(pbig.ppf(float(pbig.cdf(lh)) + 0.95))
el, eu = float(pbig.ppf(0.025)), float(pbig.ppf(0.975))
print(f"Beta(751.5, 249.5): equal-tailed [{el:.5f}, {eu:.5f}], highest density [{lh:.5f}, {uh:.5f}]")
print(f"                    lengths {eu - el:.6f} and {uh - lh:.6f}")
mass_h = integrate.quad(lambda p: float(pbig.pdf(p)), lh, uh, epsabs=0, epsrel=1e-12)[0]
CHECK_CLOSE(mass_h, 0.95, 1e-9, "HPD of Beta(751.5, 249.5) holds 0.95 (quadrature)")
CHECK_CLOSE(float(pbig.pdf(lh)), float(pbig.pdf(uh)), 1e-8 * float(pbig.pdf(lh)), "equal density at the HPD ends")
CHECK(uh - lh < eu - el and eu - el - (uh - lh) < 1e-4, "HPD barely shorter for a near-Gaussian posterior")

# =============================================================================
# 10.2 Conjugate families
# =============================================================================

example("10.6", "The running qubit: 1000 shots")
a1, b1 = statkit.beta_binomial_update(0.5, 0.5, k_all, N_SHOTS)
post = statkit.Beta(a1, b1)
lo, hi = statkit.JeffreysInterval().interval((k_all, N_SHOTS), 0.95)
print(f"k = {k_all} up of n = {N_SHOTS}; Jeffreys prior Beta(1/2, 1/2) -> Beta({a1}, {b1})")
print(f"posterior mean {post.mean():.6f}, sd {post.std():.6f}, 95 % credible interval [{lo:.4f}, {hi:.4f}]")
lmx = k_all * math.log(k_all / N_SHOTS) + (N_SHOTS - k_all) * math.log1p(-k_all / N_SHOTS)
dens = lambda p: math.exp(k_all * math.log(p) + (N_SHOTS - k_all) * math.log1p(-p) - lmx) / math.sqrt(p * (1 - p))
z0 = integrate.quad(dens, 0, 1, points=[0.751], epsabs=0, epsrel=1e-12, limit=200)[0]
m1 = integrate.quad(lambda p: p * dens(p), 0, 1, points=[0.751], epsabs=0, epsrel=1e-12, limit=200)[0] / z0
m2 = integrate.quad(lambda p: p * p * dens(p), 0, 1, points=[0.751], epsabs=0, epsrel=1e-12, limit=200)[0] / z0
tail = integrate.quad(dens, 0, lo, epsabs=0, epsrel=1e-12, limit=200)[0] / z0
print(f"quadrature of likelihood x prior: mean {m1:.6f}, sd {math.sqrt(m2 - m1 * m1):.6f}, "
      f"mass below {lo:.4f}: {tail:.4f}")
CHECK_CLOSE(post.mean(), m1, 1e-10, "posterior mean vs quadrature")
CHECK_CLOSE(post.mean(), (k_all + 0.5) / (N_SHOTS + 1), 1e-15, "mean = (k + 1/2)/(n + 1)")
CHECK_CLOSE(post.std(), math.sqrt(m2 - m1 * m1), 1e-9, "posterior sd vs quadrature")
CHECK_CLOSE(tail, 0.025, 1e-9, "mass below the lower limit")
CHECK(lo < P_Z < hi, "true p_z inside the credible interval")
CHECK(k_all == 751, "k = 751")

example("10.7", "One shot at a time")
g = (np.arange(20000) + 0.5) / 20000
w = 1 / np.sqrt(g * (1 - g))
print("  n     k    posterior            mean      sd        95 % credible interval")
for i, s in enumerate(SHOTS, start=1):
    w = w * (g if s else 1 - g)
    w /= w.max()
    if i in (10, 100, 1000):
        kk = int(SHOTS[:i].sum())
        bb = statkit.Beta(*statkit.beta_binomial_update(0.5, 0.5, kk, i))
        l_, h_ = statkit.JeffreysInterval().interval((kk, i))
        gm_ = float(np.sum(g * w) / np.sum(w))
        print(f"{i:4d}  {kk:4d}   Beta({bb.a:6.1f}, {bb.b:6.1f})   {bb.mean():.4f}   {bb.std():.4f}   "
              f"[{l_:.4f}, {h_:.4f}]")
        CHECK_CLOSE(gm_, bb.mean(), 1e-6, f"grid after {i} one-shot updates = conjugate mean")
grid_mean = float(np.sum(g * w) / np.sum(w))
print(f"grid after 1000 one-shot updates: mean {grid_mean:.10f}; conjugate (k + 1/2)/(n + 1) = {post.mean():.10f}")
CHECK_CLOSE(grid_mean, post.mean(), 1e-8, "1000 one-shot updates = batch")

example("10.8", "Three priors, three sample sizes")
priors = (("uniform Beta(1, 1)", 1.0, 1.0), ("Jeffreys Beta(1/2, 1/2)", 0.5, 0.5),
          ("confident Beta(50, 50)", 50.0, 50.0))
print("prior                      n = 10    n = 100   n = 1000   prior weight at n = 10, 100, 1000")
means8 = {}
for name, a, b in priors:
    row = []
    for n in (10, 100, 1000):
        kk = int(SHOTS[:n].sum())
        aa, bb_ = statkit.beta_binomial_update(a, b, kk, n)
        m = aa / (aa + bb_)
        wgt = (a + b) / (a + b + n)
        CHECK_CLOSE(m, wgt * a / (a + b) + (1 - wgt) * kk / n, 1e-14, f"{name}: weighted average at n = {n}")
        row.append(m)
        means8[(name, n)] = m
    ws = "  ".join(f"{(a + b) / (a + b + n):.4f}" for n in (10, 100, 1000))
    print(f"{name:24s}  {row[0]:.4f}    {row[1]:.4f}    {row[2]:.4f}     {ws}")
print("k/n (the MLE)             " + "    ".join(f"{int(SHOTS[:n].sum()) / n:.4f}" for n in (10, 100, 1000)))
spread = {n: max(means8[(p[0], n)] for p in priors) - min(means8[(p[0], n)] for p in priors) for n in (10, 100, 1000)}
print(f"spread of the three posterior means: {spread[10]:.4f}, {spread[100]:.4f}, {spread[1000]:.4f}")
CHECK(spread[10] > spread[100] > spread[1000], "the prior matters less as n grows")

example("10.9", "Photon counts and the Gamma posterior")
counts = np.random.default_rng(1002).poisson(4.0, 50)
al, be = statkit.gamma_poisson_update(0.5, 0.0, counts)
gpost = statkit.Gamma(al, 1 / be)
glo, ghi = gpost.ppf(np.array([0.025, 0.975]))
print(f"seed 1002: S = {int(counts.sum())} counts in n = {counts.size} windows")
print(f"Jeffreys prior Gamma(1/2, rate 0) -> Gamma({al}, rate {be:.0f}) = statkit.Gamma({al}, scale 1/{be:.0f})")
print(f"posterior mean {gpost.mean():.4f}, sd {gpost.std():.4f}, 95 % interval [{glo:.4f}, {ghi:.4f}]")
lg = lambda lam: (al - 1) * math.log(lam) - be * lam
lmax_g = lg((al - 1) / be)
zg = integrate.quad(lambda x: math.exp(lg(x) - lmax_g), 0, 20, points=[4.0], epsabs=0, epsrel=1e-12)[0]
mg = integrate.quad(lambda x: x * math.exp(lg(x) - lmax_g), 0, 20, points=[4.0], epsabs=0, epsrel=1e-12)[0] / zg
tg = integrate.quad(lambda x: math.exp(lg(x) - lmax_g), 0, float(glo), epsabs=0, epsrel=1e-12)[0] / zg
CHECK_CLOSE(gpost.mean(), mg, 1e-10, "Gamma posterior mean vs quadrature")
CHECK_CLOSE(gpost.mean(), (184 + 0.5) / 50, 1e-14, "(S + 1/2)/n")
CHECK_CLOSE(tg, 0.025, 1e-9, "mass below the lower limit")
CHECK_CLOSE(float(glo), float(stats.gamma.ppf(0.025, al, scale=1 / be)), 1e-12, "lower limit = scipy gamma quantile")
CHECK(glo < 4.0 < ghi, "true rate inside")
CHECK(int(counts.sum()) == 184, "S = 184")

example("10.10", "The predictive law of the next window")
pred = stats.nbinom(al, be / (be + 1))
lgam = math.lgamma(al)
mix = [integrate.quad(lambda x: math.exp(j * math.log(x) - x - math.lgamma(j + 1) + al * math.log(be)
                                         + (al - 1) * math.log(x) - be * x - lgam), 0, 20,
                      points=[4.0], epsabs=1e-14)[0] for j in range(16)]
pois = statkit.Poisson(gpost.mean())
obs = np.bincount(counts, minlength=16)[:16] / counts.size
print("count   predictive NegBin   Poisson(3.69)   observed fraction")
for j in (0, 2, 4, 6, 8, 10):
    print(f"{j:5d}   {pred.pmf(j):17.5f}   {float(pois.pmf(j)):13.5f}   {obs[j]:17.2f}")
CHECK(max(abs(mix[j] - pred.pmf(j)) for j in range(16)) < 1e-10, "NegBin = Poisson-Gamma mixture, 0..15")
print(f"predictive mean {pred.mean():.4f}, variance {pred.var():.4f} = Poisson {al / be:.4f} + posterior {al / be**2:.4f}")
CHECK_CLOSE(float(pred.var()), al / be + al / be**2, 1e-10, "Var = E[lambda] + Var[lambda]")
CHECK_CLOSE(float(pred.mean()), al / be, 1e-12, "predictive mean = posterior mean")
p_ge10_pred, p_ge10_pois = float(pred.sf(9)), float(pois.sf(9))
print(f"P(next count >= 10): predictive {p_ge10_pred:.3e}, plug-in Poisson {p_ge10_pois:.3e}, "
      f"ratio {p_ge10_pred / p_ge10_pois:.2f}")
CHECK(p_ge10_pred > p_ge10_pois, "the predictive tail is heavier than the plug-in tail")
CHECK_CLOSE(p_ge10_pred, 1 - sum(mix[:10]), 1e-9, "predictive tail from the mixture")

example("10.11", "Thermal light as a Poisson mixture")
mu = 4.0
therm = [integrate.quad(lambda x: math.exp(j * math.log(x) - x - math.lgamma(j + 1) - x / mu) / mu, 0, np.inf)[0]
         for j in range(31)]
be_law = statkit.BoseEinstein(mu)
print("n    mixture integral   Bose-Einstein 4^n/5^(n+1)")
for j in (0, 1, 4, 10, 20):
    print(f"{j:2d}   {therm[j]:.10f}       {float(be_law.pmf(j)):.10f}")
CHECK(max(abs(therm[j] - float(be_law.pmf(j))) for j in range(31)) < 1e-10, "Bose-Einstein = exponential mixture, 0..30")
mean_m = sum(j * therm[j] for j in range(31)) + 0.0
print(f"mean {be_law.mean():.1f}, variance {be_law.var():.1f} = mu + mu^2; coherent light of the same mean: variance {mu:.1f}")
CHECK_CLOSE(be_law.var(), mu + mu**2, 1e-12, "BE variance")
CHECK_CLOSE(4.0 + 16.0, 20.0, 0, "mu + mu^2 = 20")

# --- radar: noise power from reference cells
example("10.12", "The noise power of 16 reference cells")
N_REF = 16
ref = np.abs(statkit.complex_noise(np.random.default_rng(1010), N_REF)) ** 2
S_ref = float(ref.sum())
# Jeffreys prior 1/mu -> posterior on the rate 1/mu is Gamma(N, rate S); mu is inverse-gamma(N, S)
mu_mean = S_ref / (N_REF - 1)
mu_lo = S_ref / float(statkit.Gamma(N_REF, 1.0).isf(0.025))
mu_hi = S_ref / float(statkit.Gamma(N_REF, 1.0).ppf(0.025))
print(f"seed 1010: sum of 16 noise powers S = {S_ref:.4f}, sample mean {S_ref / N_REF:.4f} (true 1)")
print(f"Jeffreys prior 1/mu -> 1/mu ~ Gamma(16, rate S): posterior mean of mu S/(N - 1) = {mu_mean:.4f}")
print(f"95 % credible interval for mu [{mu_lo:.4f}, {mu_hi:.4f}]")
cf_lo, cf_hi = statkit.ExponentialMeanInterval().interval(ref, 0.95)
print(f"exact confidence interval (2S/mu ~ chi2(32), ExponentialMeanInterval) [{cf_lo:.4f}, {cf_hi:.4f}]")
lpost = lambda m: -(N_REF + 1) * math.log(m) - S_ref / m
lpm = lpost(S_ref / (N_REF + 1))
zmu = integrate.quad(lambda m: math.exp(lpost(m) - lpm), 0, np.inf, epsabs=0, epsrel=1e-12, limit=200)[0]
mmu = integrate.quad(lambda m: m * math.exp(lpost(m) - lpm), 0, np.inf, epsabs=0, epsrel=1e-12, limit=200)[0] / zmu
tmu = integrate.quad(lambda m: math.exp(lpost(m) - lpm), 0, mu_lo, epsabs=0, epsrel=1e-12, limit=200)[0] / zmu
CHECK_CLOSE(mmu, mu_mean, 1e-9, "posterior mean of mu by quadrature of likelihood x 1/mu")
CHECK_CLOSE(tmu, 0.025, 1e-9, "posterior mass below the lower limit")
CHECK_CLOSE(cf_lo, mu_lo, 1e-12, "credible lower = confidence lower")
CHECK_CLOSE(cf_hi, mu_hi, 1e-12, "credible upper = confidence upper")
CHECK(mu_lo < 1.0 < mu_hi, "true power inside")

example("10.13", "The predictive tail is the CA-CFAR false-alarm rate")
alpha6 = statkit.ca_cfar_alpha(N_REF, 1e-6)
thr = alpha6 * S_ref / N_REF
# predictive P(x > thr | S) = E[exp(-thr/mu)] over the posterior, by quadrature
pred_tail = integrate.quad(lambda m: math.exp(lpost(m) - lpm - thr / m), 0, np.inf, epsabs=0, epsrel=1e-12,
                           limit=200)[0] / zmu
print(f"alpha = ca_cfar_alpha(16, 1e-6) = {alpha6:.4f}; threshold alpha S/N = {thr:.4f}")
print(f"predictive P(cell under test > threshold | S) = {pred_tail:.6e}   (1 + alpha/N)^-N = {(1 + alpha6 / N_REF) ** -N_REF:.6e}")
CHECK_CLOSE(pred_tail / 1e-6, 1.0, 1e-8, "predictive tail = 1e-6 (quadrature)")
# the frequentist side, at P_fa = 1e-2, over many independent windows
rng = np.random.default_rng(1011)
M = 400_000
ref_mc = rng.exponential(1.0, (M, N_REF))
cut_mc = rng.exponential(1.0, M)
cfar = statkit.CACFAR(N_REF)
rate = float(np.mean(cfar.statistic((cut_mc, ref_mc)) > cfar.threshold(1e-2)))
se = math.sqrt(0.01 * 0.99 / M)
print(f"CA-CFAR at P_fa = 1e-2 over {M} noise-only windows (seed 1011): false-alarm rate {rate:.5f} +- {se:.5f}")
CHECK_CLOSE(rate, 0.01, 4 * se, "CA-CFAR rate = design P_fa (4 s.e.)")
for s_try in (8.0, 16.0, 40.0):
    lp2 = lambda m: -(N_REF + 1) * math.log(m) - s_try / m
    c2 = lp2(s_try / (N_REF + 1))
    z2 = integrate.quad(lambda m: math.exp(lp2(m) - c2), 0, np.inf, epsabs=0, epsrel=1e-12, limit=200)[0]
    t2 = integrate.quad(lambda m: math.exp(lp2(m) - c2 - alpha6 * s_try / N_REF / m), 0, np.inf, epsabs=0,
                        epsrel=1e-12, limit=200)[0] / z2
    CHECK_CLOSE(t2 / 1e-6, 1.0, 1e-7, f"predictive tail independent of S (S = {s_try})")

# =============================================================================
# 10.3 Priors and what they mean
# =============================================================================

example("10.14", "Uniform in what?")
print("event            uniform in p   Jeffreys Beta(1/2,1/2)   uniform theta on [0, pi]")
jb = statkit.Beta(0.5, 0.5)
for name, lo_, hi_ in (("p > 0.9", 0.9, 1.0), ("p < 0.1", 0.0, 0.1), ("0.4 < p < 0.6", 0.4, 0.6)):
    u = hi_ - lo_
    j = float(jb.cdf(hi_) - jb.cdf(lo_))
    # p = cos^2(theta/2): theta = 2 arccos(sqrt(p)), decreasing in p
    th_frac = (2 * math.acos(math.sqrt(lo_)) - 2 * math.acos(math.sqrt(hi_))) / math.pi
    print(f"{name:15s}  {u:12.4f}   {j:22.4f}   {th_frac:24.4f}")
    CHECK_CLOSE(j, th_frac, 1e-12, f"Jeffreys = uniform angle for {name}")
CHECK_CLOSE(float(jb.sf(0.9)), 2 / math.pi * math.asin(math.sqrt(0.1)), 1e-12, "Beta(1/2,1/2) sf = (2/pi) arcsin")

example("10.15", "The Bloch sphere's two natural priors")
th = np.random.default_rng(1005).uniform(0, np.pi, 100_000)
ks_j = stats.kstest(np.cos(th / 2) ** 2, jb.cdf).statistic
crit = 1.628 / math.sqrt(1e5)
print(f"theta uniform on [0, pi] (seed 1005): KS distance of cos^2(theta/2) to Beta(1/2, 1/2) {ks_j:.5f}")
v = np.random.default_rng(1012).standard_normal((100_000, 3))
v /= np.linalg.norm(v, axis=1)[:, None]
pz = (1 + v[:, 2]) / 2
ks_h = stats.kstest(pz, "uniform").statistic
print(f"Bloch vectors uniform on the sphere (seed 1012): KS distance of (1 + z)/2 to Uniform(0, 1) {ks_h:.5f}")
print(f"99 % critical value for 100000 draws: {crit:.5f}")
ks_cross = stats.kstest(pz, jb.cdf).statistic
print(f"for contrast, sphere-uniform p against Beta(1/2, 1/2): KS distance {ks_cross:.4f}")
CHECK(ks_j < crit, "uniform angle -> Beta(1/2,1/2)")
CHECK(ks_h < crit, "Haar -> uniform p")
CHECK(ks_cross > 10 * crit, "the two priors differ")
# closed form of the sup distance between Uniform and Beta(1/2,1/2) cdfs
xs = np.linspace(0, 1, 200001)
d_exact = float(np.max(np.abs(xs - jb.cdf(xs))))
CHECK_CLOSE(ks_cross, d_exact, 3 / math.sqrt(1e5), "KS contrast near the exact cdf gap")
print(f"exact largest gap between the two cdfs: {d_exact:.4f}")

example("10.16", "No counts in one window")
a0, b0 = statkit.gamma_poisson_update(0.5, 0.0, [0])
g0 = statkit.Gamma(a0, 1 / b0)
up_j = float(g0.ppf(0.95))
up_flat = float(statkit.Gamma(1.0, 1.0).ppf(0.95))
print(f"one window, zero counts: Jeffreys Gamma(1/2, rate 0) -> Gamma({a0}, rate {b0:.0f})")
print(f"posterior mean {g0.mean():.4f}, sd {g0.std():.4f}, 95 % upper limit {up_j:.4f} = chi2_1(0.95)/2")
print(f"flat prior Gamma(1, rate 0) -> Gamma(1, rate 1): 95 % upper limit {up_flat:.4f} = -ln 0.05; "
      f"classical (Garwood) upper limit {-math.log(0.05):.4f}")
CHECK_CLOSE(up_j, stats.chi2.ppf(0.95, 1) / 2, 1e-12, "Jeffreys upper limit = chi2_1/2")
CHECK_CLOSE(up_flat, -math.log(0.05), 1e-12, "flat-prior upper limit = -ln 0.05")
CHECK_CLOSE(up_flat, stats.chi2.ppf(0.95, 2) / 2, 1e-12, "Garwood upper limit for 0 counts")
CHECK_CLOSE(g0.mean(), 0.5, 1e-15, "posterior mean 1/2")

# credible vs confidence
example("10.17", "Ten ups in ten shots")
jl = float(statkit.JeffreysInterval().interval((10, 10), 0.95)[0])
cpl = float(statkit.ClopperPearsonInterval().interval((10, 10), 0.95)[0])
wl = float(statkit.WilsonInterval().interval((10, 10), 0.95)[0])
wal = statkit.WaldInterval().interval((10, 10), 0.95)
print(f"k = n = 10, 95 % two-sided intervals for p:")
print(f"  Jeffreys credible   [{jl:.4f}, 1]")
print(f"  Clopper-Pearson     [{cpl:.4f}, 1]   lower limit 0.025^(1/10)")
print(f"  Wilson              [{wl:.4f}, 1]")
print(f"  Wald                [{float(wal[0]):.4f}, {float(wal[1]):.4f}]")
jm = integrate.quad(lambda p: p**9.5 * (1 - p) ** -0.5, jl, 1)[0] / special.beta(10.5, 0.5)
CHECK_CLOSE(jm, 0.975, 1e-9, "Jeffreys mass above lower limit (quadrature)")
CHECK_CLOSE(cpl, 0.025 ** 0.1, 1e-12, "CP lower = 0.025^(1/10)")
z = stats.norm.ppf(0.975)
CHECK_CLOSE(wl, 1 / (1 + z * z / 10), 1e-12, "Wilson lower at k = n: 1/(1 + z^2/n)")
CHECK(float(wal[0]) == 1.0 == float(wal[1]), "Wald collapses to [1, 1]")

example("10.18", "The coverage of a credible interval")
ks_ = np.arange(11)
pm = stats.binom.pmf(ks_, 10, 0.75)
jint = [statkit.JeffreysInterval().interval((int(j), 10)) for j in ks_]
miss = [int(j) for j in ks_ if not jint[j][0] <= 0.75 <= jint[j][1]]
cov_j = float(statkit.binomial_coverage(statkit.JeffreysInterval(), 10, 0.75)[0])
cov_cp = float(statkit.binomial_coverage(statkit.ClopperPearsonInterval(), 10, 0.75)[0])
print(f"n = 10, p = 0.75: Jeffreys covers {cov_j:.4f} (misses k = {miss}), Clopper-Pearson {cov_cp:.4f}")
CHECK_CLOSE(cov_j, 1 - float(np.sum(stats.binom.pmf(miss, 10, 0.75))), 1e-12, "coverage = 1 - P(missed k)")
CHECK(cov_cp >= 0.95 > cov_j, "CP >= 0.95 > Jeffreys at p = 0.75")
CHECK_CLOSE(float(stats.binom.pmf(10, 10, 0.75)), 0.75**10, 1e-15, "P(k = 10) = 0.75^10")
print(f"P(k = 10 | p = 0.75) = 0.75^10 = {0.75 ** 10:.4f}")
pgrid = np.linspace(0.005, 0.995, 199)
cj = statkit.binomial_coverage(statkit.JeffreysInterval(), 10, pgrid)
ccp = statkit.binomial_coverage(statkit.ClopperPearsonInterval(), 10, pgrid)
print(f"over p = 0.005 ... 0.995 (199 points): Jeffreys mean {cj.mean():.4f}, min {cj.min():.4f}; "
      f"Clopper-Pearson mean {ccp.mean():.4f}, min {ccp.min():.4f}")
# independent: direct loop
cj_loop = np.array([sum(stats.binom.pmf(j, 10, p) for j in range(11) if jint[j][0] <= p <= jint[j][1]) for p in pgrid])
CHECK(np.max(np.abs(cj_loop - cj)) < 1e-12, "binomial_coverage = direct sum")
CHECK(ccp.min() >= 0.95, "CP never below 0.95")
CHECK(abs(cj.mean() - 0.95) < abs(ccp.mean() - 0.95), "Jeffreys closer to 0.95 on average")

example("10.19", "Bernstein-von Mises: the two schools converge")
print("   n     k    Jeffreys credible     Wilson confidence    largest gap   post. sd   sqrt(p(1-p)/n)")
gaps = []
for n in (10, 100, 1000):
    kk = int(SHOTS[:n].sum())
    jl_, jh_ = statkit.JeffreysInterval().interval((kk, n))
    wl_, wh_ = statkit.WilsonInterval().interval((kk, n))
    gap = max(abs(jl_ - wl_), abs(jh_ - wh_))
    gaps.append(gap)
    ph = kk / n
    sd_ = statkit.Beta(kk + 0.5, n - kk + 0.5).std()
    print(f"{n:5d}  {kk:4d}   [{jl_:.4f}, {jh_:.4f}]    [{wl_:.4f}, {wh_:.4f}]     {gap:.1e}     {sd_:.5f}    "
          f"{math.sqrt(ph * (1 - ph) / n):.5f}")
CHECK(gaps[0] > gaps[1] > gaps[2], "gap shrinks with n")
CHECK(gaps[2] < 1e-3, "n = 1000: gap < 1e-3")
CHECK_CLOSE(gaps[2], 2.4e-4, 0.05e-4, "n = 1000 gap 2.4e-4")
zq = stats.norm.ppf(0.975)
ph = 751 / 1000
cen = (ph + zq**2 / 2000) / (1 + zq**2 / 1000)
half = zq / (1 + zq**2 / 1000) * math.sqrt(ph * (1 - ph) / 1000 + zq**2 / 4e6)
CHECK_CLOSE(statkit.WilsonInterval().interval((751, 1000))[0], cen - half, 1e-14, "Wilson by hand")

# =============================================================================
# 10.4 Markov chain Monte Carlo
# =============================================================================

example("10.20", "Metropolis on a Gaussian target")
chain, acc = statkit.metropolis_hastings(lambda x: -0.5 * x * x, 0.0, 2.4, 20000, np.random.default_rng(1))
ess = statkit.effective_sample_size(chain)
tau = statkit.integrated_autocorr_time(chain)
print(f"target N(0, 1), step s = 2.4, 20000 steps (seed 1): acceptance {acc:.4f}; "
      f"(2/pi) arctan(2/2.4) = {2 / math.pi * math.atan(2 / 2.4):.4f}")
print(f"mean {chain.mean():+.4f}, variance {chain.var(ddof=1):.4f}; tau_int {tau:.2f}, ESS {ess:.0f}")
print(f"Monte Carlo s.e. of the mean: naive 1/sqrt(N) = {1 / math.sqrt(20000):.4f}, honest 1/sqrt(ESS) = {1 / math.sqrt(ess):.4f}")
CHECK_CLOSE(acc, 2 / np.pi * np.arctan(2 / 2.4), 0.02, "acceptance vs formula")
CHECK(abs(chain.mean()) < 4 / math.sqrt(ess), "mean within 4 MCSE of 0")
CHECK_CLOSE(chain.var(ddof=1), 1.0, 4 * math.sqrt(2 / ess), "variance within 4 s.e. of 1")
CHECK(statkit.gelman_rubin(np.array([chain[:10000], chain[10000:]])) < 1.01, "split R-hat < 1.01")

example("10.21", "Tuning the step")
print("step s/sigma   acceptance   (2/pi) arctan(2 sigma/s)   tau_int    ESS of 20000")
rows21 = {}
for i, s in enumerate((0.25, 1.0, 2.4, 6.0, 20.0)):
    ch, ac = statkit.metropolis_hastings(lambda x: -0.5 * x * x, 0.0, s, 20000, np.random.default_rng(1020 + i))
    ch = ch[1000:]
    tt = statkit.integrated_autocorr_time(ch)
    ex = 2 / math.pi * math.atan(2 / s)
    rows21[s] = (ac, tt)
    print(f"{s:10.2f}   {ac:10.4f}   {ex:24.4f}   {tt:8.2f}   {len(ch) / (2 * tt):8.0f}")
    CHECK_CLOSE(ac, ex, 4 * math.sqrt(ex * (1 - ex) / 20000 * 2 * tt), f"acceptance at s = {s}")
CHECK(min(rows21, key=lambda s: rows21[s][1]) == 2.4, "2.4 sigma has the smallest tau_int of the five")
print(f"seeds 1020 ... 1024; the first 1000 steps of each chain discarded")

example("10.22", "tau_int of an AR(1) series")
rho = 0.9
ar = signal.lfilter([1.0], [1.0, -rho], np.random.default_rng(1006).standard_normal(200_000))
tau_ar, win = statkit.autocorr_time_window(ar)
tau_true = 0.5 + rho / (1 - rho)
se_tau = tau_true * math.sqrt(2 * (2 * win + 1) / ar.size)
print(f"AR(1), rho = 0.9, N = 200000 (seed 1006): tau_int = {tau_ar:.2f}, window W = {win}")
print(f"exact 1/2 + rho/(1 - rho) = {tau_true:.1f}; Madras-Sokal s.e. {se_tau:.2f}; ESS = {ar.size / (2 * tau_ar):.0f}")
CHECK_CLOSE(tau_ar, tau_true, 3 * se_tau, "tau_int of AR(1) within 3 s.e.")
CHECK(win >= 6 * tau_ar, "window W >= 6 tau_int")
# the geometric sum, by hand
CHECK_CLOSE(0.5 + sum(rho**t for t in range(1, 2000)), tau_true, 1e-12, "1/2 + sum rho^t")

example("10.23", "R-hat from dispersed starts")
starts23 = (-20.0, -8.0, 8.0, 20.0)
c23 = {}
for s in (2.4, 0.5):
    rng = np.random.default_rng(1030)
    c23[s] = np.array([statkit.metropolis_hastings(lambda x: -0.5 * x * x, x0, s, 4000, rng)[0] for x0 in starts23])
print("four chains on N(0, 1) started at -20, -8, 8, 20 (seed 1030 for each step size)")
print("steps used       R-hat, step 2.4   R-hat, step 0.5")
rh = {}
for lo_, hi_ in ((0, 10), (0, 50), (0, 200), (1000, 4000)):
    for s in (2.4, 0.5):
        rh[(s, hi_)] = statkit.gelman_rubin(c23[s][:, lo_:hi_])
    print(f"{lo_:5d} ... {hi_:4d}   {rh[(2.4, hi_)]:15.4f}   {rh[(0.5, hi_)]:15.4f}")
# independent R-hat
sub = c23[0.5][:, 1000:]
nn = sub.shape[1]
W_ = np.mean([np.var(r, ddof=1) for r in sub])
B_n = np.var([r.mean() for r in sub], ddof=1)
CHECK_CLOSE(rh[(0.5, 4000)], math.sqrt(((nn - 1) / nn * W_ + B_n) / W_), 1e-12, "R-hat by hand")
CHECK(all(rh[(0.5, h)] > rh[(2.4, h)] for h in (10, 50, 200)), "timid chain R-hat larger early")
CHECK(rh[(0.5, 10)] > 2 and rh[(2.4, 10)] > 2, "R-hat large over the first 10 steps")
CHECK(rh[(0.5, 200)] > 1.1 and rh[(2.4, 200)] < 1.1, "after 200 steps only the timid chain is far from 1")
CHECK(rh[(2.4, 4000)] < 1.01 and rh[(0.5, 4000)] < 1.01, "R-hat near 1 after burn-in")

# --- the Rabi frequency
t_r = np.round(np.arange(41) * 0.1, 10)
NSH = 200
k_r = np.random.default_rng(1003).binomial(NSH, statkit.rabi_probability(t_r, 0.5))


def loglik(f):
    f = np.atleast_1d(np.asarray(f, float))
    p = statkit.rabi_probability(t_r[None, :], f[:, None])
    return (k_r * np.log(p) + (NSH - k_r) * np.log1p(-p)).sum(axis=1)


example("10.24", "The Rabi frequency on a grid")
fg = np.linspace(0.0, 5.0, 50_001)
llg = np.concatenate([loglik(c) for c in np.array_split(fg, 25)])
i0 = int(np.argmax(llg))
peaks = [i for i in range(1, fg.size - 1) if llg[i] >= llg[i - 1] and llg[i] >= llg[i + 1] and i != i0]
second = max(llg[i] for i in peaks)
print("scan (seed 1003): 41 times t = 0.1k us, 200 shots each; A = 0.95, B = 0.02 known; prior f uniform on [0, 5] MHz")
print(f"coarse grid, step 0.1 kHz: {len(peaks) + 1} local maxima; highest at f = {fg[i0]:.4f} MHz, "
      f"next highest {llg[i0] - second:.0f} nats lower")
CHECK(llg[i0] - second > 100, "every other mode > 100 nats down")
fl = np.linspace(fg[i0] - 0.01, fg[i0] + 0.01, 4001)
wr = np.exp(loglik(fl) - loglik(fl).max())
wr /= wr.sum()
gm = float(np.sum(wr * fl))
gsd_r = float(math.sqrt(np.sum(wr * (fl - gm) ** 2)))
fmap = float(fl[np.argmax(wr)])
hstep = 1e-4
d2 = (loglik(fmap + hstep)[0] - 2 * loglik(fmap)[0] + loglik(fmap - hstep)[0]) / hstep**2
lap = 1 / math.sqrt(-d2)
p0 = statkit.rabi_probability(t_r, 0.5)
dp = 0.95 * np.pi * t_r * np.sin(2 * np.pi * 0.5 * t_r)
fish = float(np.sum(NSH * dp**2 / (p0 * (1 - p0))))
print(f"fine grid (4001 points, +-10 kHz): posterior mean {gm:.6f} MHz, sd {gsd_r * 1e3:.4f} kHz, MAP {fmap:.6f} MHz")
print(f"Laplace sd (observed information) {lap * 1e3:.4f} kHz; Cramer-Rao bound at f = 0.5 MHz {1e3 / math.sqrt(fish):.4f} kHz")
CHECK_CLOSE(gsd_r * 1e3, lap * 1e3, 0.01 * lap * 1e3, "grid sd vs Laplace (1 %)")
CHECK_CLOSE(gsd_r * 1e3, 1e3 / math.sqrt(fish), 0.1e3 / math.sqrt(fish), "grid sd vs CRB (10 %)")
CHECK(abs(gm - 0.5) < 3 * gsd_r, "|mean - 0.5| < 3 sd")
# the Fisher information by a numerical derivative of the model, independent of the hand derivative
dpn = (statkit.rabi_probability(t_r, 0.5 + 1e-6) - statkit.rabi_probability(t_r, 0.5 - 1e-6)) / 2e-6
CHECK_CLOSE(float(np.sum(NSH * dpn**2 / (p0 * (1 - p0)))), fish, 1e-6 * fish, "Fisher: analytic derivative = numeric")


def logpost(f):
    return -math.inf if not 0.0 < f < 5.0 else float(loglik(f)[0])


example("10.25", "Four Metropolis chains on the Rabi posterior")
step = 2.4 * lap
rng = np.random.default_rng(1004)
starts = fmap + np.array([-5.0, -2.0, 2.0, 5.0]) * lap
runs = [statkit.metropolis_hastings(logpost, s, step, 5000, rng) for s in starts]
chains = np.array([c[1000:] for c, _ in runs])
acc = float(np.mean([r for _, r in runs]))
draws = chains.ravel()
taus = [statkit.integrated_autocorr_time(c) for c in chains]
ess_r = float(sum(len(c) / (2 * tt) for c, tt in zip(chains, taus)))
rhat = statkit.gelman_rubin(chains)
mm, ms = float(draws.mean()), float(draws.std(ddof=1))
mcse = ms / math.sqrt(ess_r)
print(f"seed 1004; starts at MAP -5, -2, +2, +5 Laplace sd; step 2.4 x Laplace sd = {step * 1e3:.4f} kHz")
print(f"4 chains x 5000 steps, first 1000 of each discarded: acceptance {acc:.3f} "
      f"(Gaussian target: {2 / np.pi * math.atan(2 / 2.4):.3f})")
print(f"tau_int = {np.mean(taus):.2f} (mean of 4), ESS = {ess_r:.0f} of {draws.size}, R-hat = {rhat:.4f}")
print(f"MCMC mean {mm:.6f} MHz, MCSE {mcse * 1e3:.4f} kHz (naive sd/sqrt(N) {ms / math.sqrt(draws.size) * 1e3:.4f} kHz)")
print(f"MCMC sd {ms * 1e3:.4f} kHz; grid: mean {gm:.6f} MHz, sd {gsd_r * 1e3:.4f} kHz")
CHECK_CLOSE(acc, 2 / np.pi * math.atan(2 / 2.4), 4 * math.sqrt(0.44 * 0.56 / 16000 * 2 * np.mean(taus)), "acceptance")
CHECK(rhat < 1.01, "R-hat < 1.01")
CHECK_CLOSE(mm, gm, 4 * mcse, "MCMC mean vs grid (4 MCSE)")
CHECK_CLOSE(ms * 1e3, gsd_r * 1e3, 4 * gsd_r * 1e3 / math.sqrt(2 * ess_r), "MCMC sd vs grid")
CHECK(ess_r < draws.size, "ESS < N")
CHECK_CLOSE(mcse / (ms / math.sqrt(draws.size)), math.sqrt(draws.size / ess_r), 1e-12, "MCSE ratio = sqrt(N/ESS)")

example("10.26", "The alias no chain sees")
fsym = np.linspace(0.0, 10.0, 100_001)
lls = np.concatenate([loglik(c) for c in np.array_split(fsym, 50)])
ws = np.exp(lls - lls.max())
upper = float(ws[fsym > 5.0].sum() / ws.sum())
print(f"prior f uniform on [0, 10] MHz: posterior mass above 5 MHz (grid) = {upper:.6f}")
print(f"largest |log L(10 MHz - f) - log L(f)| on the grid {BELOW(np.max(np.abs(lls - lls[::-1])), 1e-6, 'alias symmetry')} nats")
CHECK(np.max(np.abs(lls - lls[::-1])) < 1e-6, "likelihood symmetric under f -> 10 - f")
CHECK_CLOSE(upper, 0.5, 1e-6, "alias mode holds half the mass")
CHECK(np.max(np.abs(np.sin(np.pi * (10 - 0.5) * t_r) ** 2 - np.sin(np.pi * 0.5 * t_r) ** 2)) < 1e-12,
      "sin^2(pi (10 - f) t) = sin^2(pi f t) at t = 0.1 k")


def logpost10(f):
    return -math.inf if not 0.0 < f < 10.0 else float(loglik(f)[0])


rng = np.random.default_rng(1007)
ca = statkit.metropolis_hastings(logpost10, 0.4995, step, 5000, rng)[0][1000:]
cb = statkit.metropolis_hastings(logpost10, 9.5005, step, 5000, rng)[0][1000:]
r_one = statkit.gelman_rubin(np.array([ca[:2000], ca[2000:]]))
r_two = statkit.gelman_rubin(np.array([ca, cb]))
print(f"chain started at 0.4995 MHz (seed 1007): fraction above 5 MHz {np.mean(ca > 5):.3f}, "
      f"split R-hat {r_one:.4f}, ESS {statkit.effective_sample_size(ca):.0f}")
print(f"with a second chain started at 9.5005 MHz: R-hat {r_two:.1f}")
print(f"posterior mean from the single chain {ca.mean():.4f} MHz; true posterior mean (grid) {float(np.sum(ws * fsym) / ws.sum()):.4f} MHz")
CHECK(np.mean(ca > 5) == 0 and r_one < 1.01, "one chain looks converged and never visits the alias")
CHECK(r_two > 100, "two dispersed chains: R-hat > 100")
CHECK_CLOSE(float(np.sum(ws * fsym) / ws.sum()), 5.0, 1e-6, "symmetric posterior mean = 5 MHz")
# R-hat by hand for two chains whose means differ by D: sqrt(((n-1)/n W + D^2/2)/W)
D = cb.mean() - ca.mean()
Wab = 0.5 * (ca.var(ddof=1) + cb.var(ddof=1))
CHECK_CLOSE(r_two, math.sqrt(((ca.size - 1) / ca.size * Wab + D * D / 2) / Wab), 1e-9, "two-chain R-hat by hand")

# =============================================================================
# Exercise answers
# =============================================================================
print("\n--- Exercise answers")
# 10.1 -- discrete posterior with all 1000 shots: odds of pi/3 vs pi/2
lo_odds = (751 * math.log(0.75) + 249 * math.log(0.25) - 1000 * math.log(0.5)) / math.log(10)
print(f"10.1  1000 shots, pi/3 against pi/2: log10 posterior odds = {lo_odds:.2f}")
CHECK_CLOSE(lo_odds, (751 * math.log10(1.5) + 249 * math.log10(0.5)), 1e-10, "Ex 10.1 odds")
# 10.2 -- uniform prior, k = 8 of 10: P(p > 0.5)
p_gt = float(statkit.Beta(9, 3).sf(0.5))
print(f"10.2  Beta(9, 3): P(p > 1/2) = {p_gt:.6f} = 1 - 67/2048")
CHECK_CLOSE(p_gt, 1 - sum(math.comb(11, j) for j in range(9, 12)) / 2048, 1e-12, "Ex 10.2 via binomial identity")
CHECK_CLOSE(mass_above_half, 1 - 12 / 2048, 1e-6, "Example 10.2: P(p > 1/2) = 1 - 12/2048")
# 10.3 -- y basis Bayes factor (THEORY exercise 2)
ky = int((np.random.default_rng(1008).random(1000) < 0.5).sum())
bf = math.exp(log_binom(1000, ky) - 1000 * math.log(2)) * 1001
bf_q = 0.5**1000 / integrate.quad(lambda p: math.exp(ky * math.log(p) + (1000 - ky) * math.log1p(-p)), 0, 1,
                                  points=[0.5], epsabs=0, epsrel=1e-12)[0]
print(f"10.3  y basis, seed 1008: k = {ky}; B01 = (n + 1) C(n, k) 2^-n = {bf:.2f}")
CHECK_CLOSE(bf, bf_q, 1e-8, "Ex 10.3 B01 vs quadrature")
bf_lindley = math.sqrt(2 * 1000 / math.pi) * math.exp(-0.5 * ((ky - 500) / math.sqrt(250)) ** 2)
print(f"      Gaussian approximation sqrt(2n/pi) exp(-z^2/2), z = {(ky - 500) / math.sqrt(250):.3f}: {bf_lindley:.2f}")
CHECK_CLOSE(bf_lindley, bf, 0.01 * bf, "Ex 10.3 Laplace form within 1 %")
# 10.4 -- MAP vs mean vs median for Beta(751.5, 249.5)
mode_b = (a1 - 1) / (a1 + b1 - 2)
print(f"10.4  Beta(751.5, 249.5): mode {mode_b:.6f}, median {float(post.ppf(0.5)):.6f}, mean {post.mean():.6f}")
CHECK(mode_b > float(post.ppf(0.5)) > post.mean(), "Ex 10.4 ordering")
CHECK_CLOSE(float(post.ppf(0.5)), (a1 - 1 / 3) / (a1 + b1 - 2 / 3), 1e-5, "Ex 10.4 median approx")
# 10.5 -- HPD of Beta(1/2,1/2)? -> the interval excluding the middle; check its mass
mid = float(jb.ppf(0.525)) - float(jb.ppf(0.475))
print(f"10.5  Beta(1/2, 1/2): the central 5 % of mass occupies [{float(jb.ppf(0.475)):.4f}, {float(jb.ppf(0.525)):.4f}]")
CHECK_CLOSE(float(jb.ppf(0.475)), math.sin(math.pi / 2 * 0.475) ** 2, 1e-12, "Ex 10.5 arcsine quantile")
print(f"      equal-tailed 95 %: [{float(jb.ppf(0.025)):.4f}, {float(jb.ppf(0.975)):.4f}]")
CHECK_CLOSE(float(jb.ppf(0.025)), math.sin(math.pi / 2 * 0.025) ** 2, 1e-12, "Ex 10.5 equal-tailed lower")
CHECK_CLOSE(float(jb.pdf(0.4608)), float(jb.pdf(0.5392)), 1e-12, "Ex 10.5 HPD ends equal density by symmetry")
# 10.6 -- posterior after 0 ups in 5 shots, uniform vs Jeffreys
print(f"10.6  k = 0 of 5: uniform-prior mean 1/7 = {1 / 7:.4f}, Jeffreys mean 0.5/6 = {0.5 / 6:.4f}")
CHECK_CLOSE(statkit.Beta(*statkit.beta_binomial_update(1, 1, 0, 5)).mean(), 1 / 7, 1e-15, "Ex 10.6 uniform")
CHECK_CLOSE(statkit.Beta(*statkit.beta_binomial_update(0.5, 0.5, 0, 5)).mean(), 1 / 12, 1e-15, "Ex 10.6 Jeffreys")
# 10.7 -- order of updates; Beta(50,50) prior needs how many shots to move halfway? weight 1/2 at n = 100
print(f"10.7  Beta(50, 50): prior weight (a + b)/(a + b + n) = 1/2 at n = 100")
CHECK_CLOSE(100 / (100 + 100), 0.5, 0, "Ex 10.7")
# 10.8 -- Gamma-Poisson posterior weights (THEORY exercise 1), with a Gamma(8, 2) prior on the photon counts
a9, b9 = statkit.gamma_poisson_update(8.0, 2.0, counts)
w9 = 2.0 / (2.0 + 50)
print(f"10.8  Gamma(8, rate 2) prior: posterior Gamma({a9}, rate {b9}); mean {a9 / b9:.4f} = "
      f"{w9:.4f} x 4 + {1 - w9:.4f} x {184 / 50:.2f}")
CHECK_CLOSE(a9 / b9, w9 * 4 + (1 - w9) * 184 / 50, 1e-14, "Ex 10.8 weighted mean")
# 10.9 -- predictive for a window twice as long: NegBin(al, be/(be+2)), variance 2E + 4Var
pred2 = stats.nbinom(al, be / (be + 2))
print(f"10.9  a window twice as long: predictive mean {pred2.mean():.4f}, variance {pred2.var():.4f}")
CHECK_CLOSE(float(pred2.var()), 2 * al / be + 4 * al / be**2, 1e-10, "Ex 10.9")
# 10.10 -- predictive tail of CA-CFAR for N = 8 at 1e-4
al8 = statkit.ca_cfar_alpha(8, 1e-4)
print(f"10.10 N = 8, P_fa = 1e-4: alpha = {al8:.4f}; (1 + alpha/8)^-8 = {(1 + al8 / 8) ** -8:.1e}; "
      f"known-noise threshold ln 1e4 = {math.log(1e4):.4f}")
CHECK_CLOSE((1 + al8 / 8) ** -8, 1e-4, 1e-15, "Ex 10.10")
# 10.12 -- Jeffreys for the exponential mean (THEORY exercise 3): I(mu) = 1/mu^2, check by MC
x12 = np.random.default_rng(1040).exponential(2.0, 400_000)
score = -1 / 2.0 + x12 / 4.0
print(f"10.12 exponential mean mu = 2: Fisher information 1/mu^2 = 0.25; Monte Carlo E[score^2] (seed 1040) "
      f"{np.mean(score ** 2):.4f}")
CHECK_CLOSE(float(np.mean(score**2)), 0.25, 4 * float(np.std(score**2)) / math.sqrt(x12.size), "Ex 10.12")
# 10.13 -- Jeffreys for Poisson after S counts in n windows; 3 windows with 3, 5, 4 counts
print(f"10.13 counts 3, 5, 4 with Gamma(1/2, 0): posterior {statkit.gamma_poisson_update(0.5, 0.0, [3, 5, 4])}")
CHECK(statkit.gamma_poisson_update(0.5, 0.0, [3, 5, 4]) == (12.5, 3), "Ex 10.13")
# 10.14 -- zero false alarms in 3000 cells (THEORY exercise 4)
nfa = 3000
up_cp = 1 - 0.05 ** (1 / nfa)
up_jf = float(statkit.Beta(0.5, nfa + 0.5).ppf(0.95))
up_jchi = stats.chi2.ppf(0.95, 1) / (2 * nfa + 1)
print(f"10.14 0 of {nfa}: Clopper-Pearson {up_cp:.4e}, rule of three {3 / nfa:.4e}, Jeffreys {up_jf:.4e} "
      f"(chi2_1(0.95)/(2n + 1) = {up_jchi:.4e})")
CHECK_CLOSE(up_cp, float(stats.beta.ppf(0.95, 1, nfa)), 1e-15, "Ex 10.14 CP")
CHECK_CLOSE(up_jf, up_jchi, 1e-3 * up_jchi, "Ex 10.14 Jeffreys chi2 approx")
# 10.15 -- the gap times n
gn = [g_ * n for g_, n in zip(gaps, (10, 100, 1000))]
print(f"10.15 Jeffreys-Wilson gap x n: " + ", ".join(f"{x:.3f}" for x in gn))
CHECK(max(gn) / min(gn) < 1.2, "Ex 10.15 gap ~ 1/n")
# 10.16 -- acceptance at s = sigma (THEORY exercise 5)
a5 = 4 * integrate.quad(lambda x: math.exp(-x * x / 2) / math.sqrt(2 * math.pi) * (0.5 - special.ndtr(-2 * x)),
                        0, np.inf, epsabs=1e-13)[0]
print(f"10.16 Gaussian target, s = sigma: acceptance (2/pi) arctan 2 = {2 / np.pi * math.atan(2):.4f}")
CHECK_CLOSE(2 / np.pi * math.atan(2), a5, 1e-10, "Ex 10.16 vs quadrature")
s_half = 2 / math.tan(math.pi / 4)
print(f"      acceptance 1/2 at s = 2 sigma/tan(pi/4) = {s_half:.1f} sigma")
CHECK_CLOSE(2 / math.pi * math.atan(2 / s_half), 0.5, 1e-15, "Ex 10.16 half acceptance")
# 10.17 -- the Hastings correction for a multiplicative random walk on Gamma(12.5, rate 3)
def mult_walk(logp, x0, s, n, rng, correct):
    x, lp, out = x0, logp(x0), np.empty(n)
    for i in range(n):
        y = x * math.exp(s * rng.standard_normal())
        lq = logp(y)
        corr = math.log(y / x) if correct else 0.0
        if math.log(rng.random()) < lq - lp + corr:
            x, lp = y, lq
        out[i] = x
    return out


lgam125 = lambda x: 11.5 * math.log(x) - 3.0 * x
ch_ok = mult_walk(lgam125, 4.0, 0.6, 60000, np.random.default_rng(1051), True)[2000:]
ch_bad = mult_walk(lgam125, 4.0, 0.6, 60000, np.random.default_rng(1051), False)[2000:]
se_ok = ch_ok.std() / math.sqrt(statkit.effective_sample_size(ch_ok))
se_bad = ch_bad.std() / math.sqrt(statkit.effective_sample_size(ch_bad))
print(f"10.17 multiplicative walk on Gamma(12.5, rate 3) (seed 1051): with the Hastings factor y/x mean "
      f"{ch_ok.mean():.3f} +- {se_ok:.3f} (exact {12.5 / 3:.4f}); without {ch_bad.mean():.3f} +- {se_bad:.3f} "
      f"(Gamma(11.5, 3) mean {11.5 / 3:.4f})")
CHECK_CLOSE(ch_ok.mean(), 12.5 / 3, 4 * se_ok, "Ex 10.17 corrected chain")
CHECK_CLOSE(ch_bad.mean(), 11.5 / 3, 4 * se_bad, "Ex 10.17 uncorrected chain targets Gamma(11.5, 3)")
# 10.18 -- AR(1) tau for rho = 0.5 and 0.99
print(f"10.18 AR(1) tau_int: rho = 0.5 -> {0.5 + 0.5 / 0.5:.1f}, rho = 0.99 -> {0.5 + 0.99 / 0.01:.1f}; "
      f"ESS of 100000 draws: {1e5 / (2 * 1.5):.0f} and {1e5 / (2 * 99.5):.1f}")
for r_ in (0.5, 0.99):
    CHECK_CLOSE((1 + r_) / (2 * (1 - r_)), 0.5 + r_ / (1 - r_), 1e-12, "Ex 10.18 two forms of tau_int")
# 10.19 -- R-hat of two chains with means apart by D=2, within var 1, n large: sqrt(1 + 2) -> sqrt(3)
rng = np.random.default_rng(1052)
r23 = statkit.gelman_rubin(np.array([rng.standard_normal(100_000), 2.0 + rng.standard_normal(100_000)]))
print(f"10.19 two long chains, means 2 apart, unit within-chain variance: R-hat -> sqrt(1 + D^2/2) = {math.sqrt(3):.4f}; "
      f"simulated (seed 1052, n = 100000) {r23:.4f}")
CHECK_CLOSE(r23, math.sqrt(3), 0.01, "Ex 10.19")
# 10.20 -- Rabi alias with sampling at 0.05 us steps: f and 20 - f
tt2 = np.arange(81) * 0.05
CHECK(np.max(np.abs(np.sin(np.pi * 19.5 * tt2) ** 2 - np.sin(np.pi * 0.5 * tt2) ** 2)) < 1e-12, "Ex 10.20 alias at 20 MHz")
CHECK(np.max(np.abs(np.sin(np.pi * 9.5 * tt2) ** 2 - np.sin(np.pi * 0.5 * tt2) ** 2)) > 0.5, "Ex 10.20 9.5 MHz no longer an alias")
print("10.20 sampling every 0.05 us: f and 20 MHz - f alias; 9.5 MHz no longer does")
# 10.21 -- a mode-jumping proposal f -> 10 - f mixed with the random walk (seed 1050)
rng = np.random.default_rng(1050)
x, lp = 0.4995, logpost10(0.4995)
ch26 = np.empty(5000)
jumps = 0
for i in range(5000):
    if rng.random() < 0.1:
        y = 10.0 - x
    else:
        y = x + step * rng.standard_normal()
    lq = logpost10(y)
    if math.log(rng.random()) < lq - lp:
        jumps += abs(y - x) > 1.0
        x, lp = y, lq
    ch26[i] = x
frac26 = float(np.mean(ch26[1000:] > 5))
print(f"10.21 random walk plus the jump f -> 10 MHz - f with probability 0.1 (seed 1050): {jumps} jumps accepted, "
      f"fraction above 5 MHz {frac26:.3f}")
CHECK(abs(frac26 - 0.5) < 0.1, "Ex 10.21 the jump chain finds both modes")
CHECK(jumps > 300, "Ex 10.21 every jump is accepted")
se26 = math.sqrt(0.25 * 9 / 4000)        # the mode flips with probability 0.1 per step: rho(k) = 0.8^k, 2 tau_int = 9
print(f"10.21 standard error of the fraction over 4000 draws: sqrt(0.25 x 9/4000) = {se26:.3f}; "
      f"|fraction - 1/2| = {abs(frac26 - 0.5) / se26:.2f} standard errors")
CHECK(abs(frac26 - 0.5) < 2 * se26, "Ex 10.21 fraction within two standard errors of 1/2")

# numbers stated in the text of the examples (derived from the quoted outputs)
d8 = means8[("Jeffreys Beta(1/2, 1/2)", 1000)] - means8[("uniform Beta(1, 1)", 1000)]
print(f"text: Example 10.8 weak priors at n = 1000 differ by {d8:.2e}")
CHECK(abs(d8) < 3e-4, "Example 10.8: weak priors agree to 3e-4")
print(f"text: CA-CFAR threshold excess over ln 1e6 = {math.log(1e6):.4f}: "
      f"{10 * math.log10(alpha6 / math.log(1e6)):.2f} dB; N = 8, 1e-4: {10 * math.log10(al8 / math.log(1e4)):.2f} dB")
CHECK_CLOSE(10 * math.log10(alpha6 / math.log(1e6)), 2.0, 0.05, "Example 10.13: 2.0 dB")
CHECK_CLOSE(10 * math.log10(al8 / math.log(1e4)), 2.7, 0.05, "Ex 10.10: 2.7 dB")
print(f"text: sample mean of 16 cells {(S_ref / N_REF - 1) / 0.25:.2f} sigma above 1; "
      f"Example 10.6 width sqrt(p(1-p)/n) at n = 1000: {math.sqrt(0.75 * 0.25 / 1000):.4f}")
CHECK_CLOSE((S_ref / N_REF - 1) / 0.25, 0.85, 0.005, "Example 10.12: 0.85 sigma")
CHECK_CLOSE(math.sqrt(0.75 * 0.25 / 1000), 0.0137, 0.00005, "Example 10.6: width 0.0137")
CHECK_CLOSE(like3[0] / like3[1], 19.2, 0.05, "Example 10.1: ratio 19")
CHECK_CLOSE(like3[0] / like3[2], 6561, 1e-9, "Example 10.1: ratio 6561 = 3^8")
CHECK_CLOSE((0.5 - gm) / gsd_r, 1.5, 0.05, "Example 10.24: 1.5 sd from the truth")
CHECK_CLOSE(1e3 / math.sqrt(fish) / (gsd_r * 1e3), 1.012, 0.001, "Example 10.24: within 1.2 % of the CRB")
CHECK_CLOSE(abs(mm - gm) / mcse, 0.3, 0.1, "Example 10.25: mean within a third of an MCSE")
CHECK_CLOSE(abs(chain.mean()) * math.sqrt(ess), 1.3, 0.05, "Example 10.20: 1.3 honest errors")
CHECK_CLOSE(abs(chain.mean()) * math.sqrt(20000), 2.6, 0.1, "Example 10.20: 2.6 naive errors")
CHECK_CLOSE((tau_true - tau_ar) / se_tau, 1.4, 0.05, "Example 10.22: 1.4 s.e.")
CHECK_CLOSE(rows21[0.25][1] / rows21[2.4][1], 18.1, 0.1, "Example 10.21: factor 18 in ESS")
CHECK_CLOSE((1 - hpd[0]) / (et[1] - et[0]), 0.79, 0.01, "Example 10.5: a fifth shorter")
CHECK_CLOSE(gaps[2] / statkit.Beta(751.5, 249.5).std(), 1 / 57, 0.002, "Example 10.19: a sixtieth of the sd")

sys.exit(book_finish(10))
