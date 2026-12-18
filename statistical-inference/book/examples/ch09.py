"""ch09.py - the worked examples of Chapter 9, Confidence Intervals and Resampling.

Prints the output quoted in book/09-confidence-intervals.md and checks every
number the chapter states against an independent value: a closed form, an
exact sum over the sample space, a second root finder, or a seeded Monte
Carlo within a stated number of standard errors.

Seeds 901-904 are THEORY.md's (and give its numbers); 905-910 are this
chapter's own.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit

from scipy import optimize, stats

Z95 = stats.norm.isf(0.025)                 # 1.959964
CHI1 = stats.chi2.ppf(0.95, 1)              # 3.841459
P_X = (1 + math.sqrt(3) / 2) / 2            # spin-up fraction along x of the running qubit


def se_prop(p, n):
    """Standard error of a Monte Carlo proportion p from n trials."""
    return math.sqrt(p * (1 - p) / n)


def covers(lo, hi, v):
    return (lo <= v) & (v <= hi)


# =============================================================================
# 9.1 Coverage, pivots and inverted tests
# =============================================================================

example("9.1", "A net thrown 1000 times")
rng = np.random.default_rng(905)
sig, mu, n = 1 / math.sqrt(2), 0.1, 16
x = mu + sig * rng.standard_normal((1000, n))
xbar = x.mean(axis=1)
half = Z95 * sig / math.sqrt(n)
cov = float(np.mean(np.abs(xbar - mu) <= half))
print(f"I channel: sigma = 1/sqrt(2), n = {n}, true offset mu = {mu}; half-width 1.96 sigma/4 = {half:.4f}")
for i in range(5):
    tag = "covers" if abs(xbar[i] - mu) <= half else "misses"
    print(f"  data set {i + 1}: xbar = {xbar[i]:+.4f}  interval [{xbar[i] - half:+.4f}, {xbar[i] + half:+.4f}]  {tag}")
print(f"coverage over 1000 data sets (seed 905): {cov:.3f}  (s.e. {se_prop(0.95, 1000):.4f})")
CHECK_CLOSE(half, 1.959964 * 0.7071068 / 4, 1e-6, "half-width z sigma / sqrt(n)")
CHECK_CLOSE(stats.norm.cdf(Z95) - stats.norm.cdf(-Z95), 0.95, 1e-12, "P(|Z| <= 1.96) = 0.95")
CHECK_CLOSE(cov, 0.95, 3 * se_prop(0.95, 1000), "coverage within 3 s.e. of 0.95")

example("9.2", "The naive photon-count interval k +- 1.96 sqrt(k)")
print("   mu    exact coverage   covered k")
pois_cov = {}
for m in (1.0, 4.0, 10.0, 100.0):
    k = np.arange(0, 400)
    pmf = stats.poisson.pmf(k, m)
    inside = np.abs(k - m) <= Z95 * np.sqrt(k)
    pois_cov[m] = float(np.sum(pmf * inside))
    ks = k[inside]
    print(f"  {m:5.0f}      {pois_cov[m]:.4f}        {ks.min()} .. {ks.max()}")
    # second method: the Poisson cdf between the first and last covered k (the covered set is a run)
    CHECK(np.all(np.diff(ks) == 1), "covered k form one run at mu = %g", m)
    CHECK_CLOSE(stats.poisson.cdf(ks.max(), m) - stats.poisson.cdf(ks.min() - 1, m), pois_cov[m], 1e-12,
                "coverage by the Poisson cdf")
by_hand = sum(math.exp(-1) / math.factorial(j) for j in range(1, 6))
CHECK_CLOSE(pois_cov[1.0], by_hand, 1e-12, "mu = 1: e^-1 (1 + 1/2 + 1/6 + 1/24 + 1/120)")
CHECK(pois_cov[1.0] < 0.64 and pois_cov[100.0] > 0.94, "coverage rises with mu")

example("9.3", "Five samples: z against Student's t")
t4 = stats.t.isf(0.025, 4)
cz = 1 - 2 * stats.t.sf(Z95, 4)
rng = np.random.default_rng(906)
y = rng.standard_normal((100000, 5))
m, s = y.mean(axis=1), y.std(axis=1, ddof=1)
mc_z = float(np.mean(np.abs(m) <= Z95 * s / math.sqrt(5)))
mc_t = float(np.mean(np.abs(m) <= t4 * s / math.sqrt(5)))
print(f"n = 5: t_4 quantile {t4:.4f} (z = {Z95:.4f})")
print(f"coverage of xbar +- 1.96 s/sqrt(5): exact P(|T_4| <= 1.96) = {cz:.4f}, Monte Carlo {mc_z:.4f}")
print(f"coverage of xbar +- {t4:.3f} s/sqrt(5): exact 0.95, Monte Carlo {mc_t:.4f}  (100000 data sets, seed 906)")
CHECK_CLOSE(stats.t.sf(t4, 4), 0.025, 1e-12, "t_4 quantile")
CHECK_CLOSE(mc_z, cz, 3 * se_prop(cz, 100000), "z interval coverage, Monte Carlo against the t law")
CHECK_CLOSE(mc_t, 0.95, 3 * se_prop(0.95, 100000), "t interval coverage")

example("9.4", "The chi-square pivot for 16 reference cells")
f_lo, f_hi = 32 / stats.chi2.isf(0.025, 32), 32 / stats.chi2.ppf(0.025, 32)
lo1, hi1 = statkit.ExponentialMeanInterval().interval(np.ones(16))
print(f"chi2_32 quantiles: {stats.chi2.ppf(0.025, 32):.4f} and {stats.chi2.isf(0.025, 32):.4f}")
print(f"95% interval = xbar x [{f_lo:.4f}, {f_hi:.4f}] = xbar {10 * math.log10(f_lo):+.2f} dB to "
      f"{10 * math.log10(f_hi):+.2f} dB")
print(f"ExponentialMeanInterval on 16 cells of power 1: [{float(lo1):.4f}, {float(hi1):.4f}]")
CHECK_CLOSE(stats.chi2.sf(32 / f_lo, 32), 0.025, 1e-12, "lower factor: P(chi2_32 > 32/f_lo)")
CHECK_CLOSE(stats.gamma.cdf(1 / f_hi, 16, scale=1 / 16), 0.025, 1e-12, "upper factor via the gamma law of xbar")
CHECK_CLOSE(float(lo1), f_lo, 1e-12, "module lower end")
CHECK_CLOSE(float(hi1), f_hi, 1e-12, "module upper end")

example("9.5", "Pivot against Wald over 1000 data sets")
rng = np.random.default_rng(901)
x901 = rng.exponential(1.0, (1000, 16))
plo, phi = statkit.ExponentialMeanInterval().interval(x901)
xb = x901.mean(axis=1)
wl = Z95 * xb / 4
cov_piv = float(np.mean(covers(plo, phi, 1.0)))
cov_wald = float(np.mean(covers(xb - wl, xb + wl, 1.0)))
g16 = stats.gamma(16, scale=1 / 16)
ex_wald = float(g16.cdf(1 / (1 - Z95 / 4)) - g16.cdf(1 / (1 + Z95 / 4)))
ex_piv = float(g16.cdf(1 / f_lo) - g16.cdf(1 / f_hi))
print(f"seed 901, true mu = 1:     simulated   exact (gamma law of xbar)")
print(f"  pivot                       {cov_piv:.3f}      {ex_piv:.4f}")
print(f"  Wald xbar(1 +- 1.96/4)      {cov_wald:.3f}      {ex_wald:.4f}")
print(f"misses below / above: pivot {np.mean(plo > 1):.3f} / {np.mean(phi < 1):.3f}, "
      f"Wald {np.mean(xb - wl > 1):.3f} / {np.mean(xb + wl < 1):.3f}")
CHECK_CLOSE(ex_piv, 0.95, 1e-12, "pivot is exact")
CHECK_CLOSE(cov_piv, ex_piv, 3 * se_prop(0.95, 1000), "pivot coverage (3 s.e.)")
CHECK_CLOSE(cov_wald, ex_wald, 3 * se_prop(ex_wald, 1000), "Wald coverage against its exact value (3 s.e.)")
CHECK(np.mean(xb + wl < 1) > 10 * np.mean(xb - wl > 1), "Wald misses almost all on the high side")

example("9.6", "The noise-power interval against the number of cells")
print("     N    lower      upper     lower dB  upper dB   +-4.34 z/sqrt(N) dB")
spread = {}
for N in (4, 8, 16, 32, 64, 256):
    a = 2 * N / stats.chi2.isf(0.025, 2 * N)
    b = 2 * N / stats.chi2.ppf(0.025, 2 * N)
    spread[N] = (10 * math.log10(a), 10 * math.log10(b))
    approx = 10 / math.log(10) * Z95 / math.sqrt(N)
    print(f"  {N:4d}   {a:.4f}    {b:.4f}    {spread[N][0]:+6.2f}    {spread[N][1]:+6.2f}       {approx:.2f}")
CHECK(abs((spread[256][1] - spread[256][0]) / 2 - 10 / math.log(10) * Z95 / 16) < 0.01,
      "N = 256: half the dB spread is 4.343 z/sqrt(N) to 0.01 dB")
CHECK(all(spread[N][1] > -spread[N][0] for N in spread), "upper side always longer than lower side in dB")
CHECK_CLOSE((spread[64][1] - spread[64][0]) / (spread[16][1] - spread[16][0]), 0.5, 0.02,
            "four times the cells, half the dB spread")

example("9.7", "Inverting the Poisson test: six photons")
k = 6
g_lo, g_hi = stats.chi2.ppf(0.025, 2 * k) / 2, stats.chi2.ppf(0.975, 2 * k + 2) / 2
print(f"k = {k}: 95% interval for the mean count [{g_lo:.4f}, {g_hi:.4f}]")
print(f"  P(N >= 6 | mu = {g_lo:.4f}) = {stats.poisson.sf(k - 1, g_lo):.4f},  "
      f"P(N <= 6 | mu = {g_hi:.4f}) = {stats.poisson.cdf(k, g_hi):.4f}")
r_lo = optimize.brentq(lambda v: stats.poisson.sf(k - 1, v) - 0.025, 0.1, 6)
r_hi = optimize.brentq(lambda v: stats.poisson.cdf(k, v) - 0.025, 6, 30)
CHECK_CLOSE(g_lo, r_lo, 1e-9, "lower end: chi-square quantile against a root of the Poisson tail")
CHECK_CLOSE(g_hi, r_hi, 1e-9, "upper end: chi-square quantile against a root of the Poisson tail")

example("9.8", "No photons at all")
up1, up2 = -math.log(0.05), -math.log(0.025)
print(f"k = 0: one-sided 95% upper limit -ln 0.05 = {up1:.4f}; two-sided 95% upper end -ln 0.025 = {up2:.4f}")
CHECK_CLOSE(stats.poisson.pmf(0, up1), 0.05, 1e-12, "P(0 | mu_up) = 0.05")
CHECK_CLOSE(stats.chi2.ppf(0.95, 2) / 2, up1, 1e-12, "chi2_2(0.95)/2 = -ln 0.05")
CHECK_CLOSE(stats.chi2.ppf(0.975, 2) / 2, up2, 1e-12, "chi2_2(0.975)/2 = -ln 0.025")

# =============================================================================
# 9.2 Intervals for a proportion
# =============================================================================

wald, wilson, cp = statkit.WaldInterval(), statkit.WilsonInterval(), statkit.ClopperPearsonInterval()

example("9.9", "The Wald interval for the spin-up fraction along x")
rng = np.random.default_rng(902)
k902 = int(rng.binomial(1000, P_X))
wlo, whi = wald.interval((k902, 1000))
ph = k902 / 1000
print(f"p_x = {P_X:.7f}; k = {k902} of 1000 (seed 902), p_hat = {ph:.3f}")
print(f"Wald  {ph:.3f} +- {Z95:.4f} x {math.sqrt(ph * (1 - ph) / 1000):.6f} = [{float(wlo):.4f}, {float(whi):.4f}]")
CHECK_CLOSE(float(whi) - ph, Z95 * math.sqrt(0.94 * 0.06 / 1000), 1e-12, "Wald half-width by hand")
CHECK(float(wlo) <= P_X <= float(whi), "this Wald interval covers p_x")

example("9.10", "The Wilson interval for the same shots")
slo, shi = wilson.interval((k902, 1000))
centre = (ph + Z95**2 / 2000) / (1 + Z95**2 / 1000)
print(f"Wilson [{float(slo):.4f}, {float(shi):.4f}], centre {centre:.5f} (p_hat {ph:.3f}, pulled towards 1/2)")
for name, p in (("lower", float(slo)), ("upper", float(shi))):
    print(f"  {name} end {p:.6f}: |p_hat - p| = {abs(ph - p):.6f}, z sqrt(p(1-p)/n) = {Z95 * math.sqrt(p * (1 - p) / 1000):.6f}")
    CHECK_CLOSE(abs(ph - p), Z95 * math.sqrt(p * (1 - p) / 1000), 1e-12, "Wilson end solves the score equation")
CHECK_CLOSE((float(slo) + float(shi)) / 2, centre, 1e-12, "Wilson centre")
CHECK(0.5 < centre < ph, "centre between 1/2 and p_hat")

example("9.11", "Clopper-Pearson from the exact binomial tails")
clo, chi_ = cp.interval((k902, 1000))
print(f"Clopper-Pearson [{float(clo):.4f}, {float(chi_):.4f}]")
print(f"  P(Bin(1000, {float(chi_):.4f}) <= 940) = {stats.binom.cdf(k902, 1000, float(chi_)):.4f}")
print(f"  P(Bin(1000, {float(clo):.4f}) >= 940) = {stats.binom.sf(k902 - 1, 1000, float(clo)):.4f}")
print(f"widths: Wald {float(whi - wlo):.4f}, Wilson {float(shi - slo):.4f}, Clopper-Pearson {float(chi_ - clo):.4f}")
CHECK_CLOSE(stats.binom.cdf(k902, 1000, float(chi_)), 0.025, 1e-10, "upper end: binomial lower tail")
CHECK_CLOSE(stats.binom.sf(k902 - 1, 1000, float(clo)), 0.025, 1e-10, "lower end: binomial upper tail")
r_up = optimize.brentq(lambda p: stats.binom.cdf(k902, 1000, p) - 0.025, 0.9, 0.99, xtol=1e-14)
CHECK_CLOSE(float(chi_), r_up, 1e-9, "Beta quantile against a root of the binomial cdf")

example("9.12", "Exact coverage at p_x as a finite sum")
print("    n     Wald    Wilson   Clopper-Pearson")
covn = {}
for nn in (20, 43, 44, 50, 1000):
    covn[nn] = [float(statkit.binomial_coverage(mt, nn, P_X)[0]) for mt in (wald, wilson, cp)]
    print(f"  {nn:4d}   {covn[nn][0]:.4f}   {covn[nn][1]:.4f}   {covn[nn][2]:.4f}")
k20 = np.arange(21)
l20, h20 = wald.interval((k20, 20))
loop = sum(stats.binom.pmf(j, 20, P_X) for j in range(21) if l20[j] <= P_X <= h20[j])
CHECK_CLOSE(loop, covn[20][0], 1e-14, "Wald n = 20 by a loop over k")
CHECK(all(abs(c - 0.95) < 0.01 for c in covn[1000]), "n = 1000: all three within 1 point of 0.95")
CHECK(covn[44][2] >= 0.95 and covn[20][2] >= 0.95, "Clopper-Pearson at least 0.95")

example("9.13", "The sawtooth: one more shot")
for nn in (43, 44):
    kk = np.arange(nn + 1)
    lo_, hi_ = wald.interval((kk, nn))
    ins = kk[covers(lo_, hi_, P_X)]
    print(f"n = {nn}: Wald covers p_x for k = {ins.min()} .. {ins.max()}, coverage {covn[nn][0]:.4f}")
l43, h43 = wald.interval((43, 44))
pm43 = stats.binom.pmf(43, 44, P_X)
print(f"n = 44, k = 43 (probability {pm43:.3f}): Wald [{float(l43):.5f}, {float(h43):.5f}] just misses p_x = {P_X:.5f}")
p_grid = np.linspace(0.001, 0.999, 999)
mins = [float(statkit.binomial_coverage(mt, 50, p_grid).min()) for mt in (wald, wilson, cp)]
print(f"n = 50, minimum coverage over p = 0.001 .. 0.999: Wald {mins[0]:.4f}, Wilson {mins[1]:.4f}, "
      f"Clopper-Pearson {mins[2]:.4f}")
CHECK(float(l43) > P_X and pm43 > 0.14, "k = 43 of 44 excluded by Wald, probability > 0.14")
CHECK(abs(covn[44][0] + pm43 - covn[43][0]) < 0.005, "with k = 43 restored, n = 44 covers like n = 43")
CHECK(covn[43][0] - covn[44][0] > 0.10, "drop of more than 10 points")
CHECK(mins[2] >= 0.95, "Clopper-Pearson never below 0.95 on the grid")
w001 = sum(stats.binom.pmf(j, 50, 0.001) for j in (1, 2, 3))   # k = 1, 2, 3 cover 0.001; k = 0 gives [0, 0]
CHECK_CLOSE(mins[0], float(statkit.binomial_coverage(wald, 50, 0.001)[0]), 1e-15, "Wald minimum at p = 0.001")
CHECK(abs(mins[0] - w001) < 1e-12, "Wald minimum is P(1 <= k <= 3) at p = 0.001")

example("9.14", "A million noise cells without a false alarm")
N6 = 10**6
w0, s0, c0 = wald.interval((0, N6)), wilson.interval((0, N6)), cp.interval((0, N6))
print(f"0 alarms in {N6} cells: Wald [{float(w0[0]):.0f}, {float(w0[1]):.0f}], "
      f"Wilson upper {float(s0[1]):.3e}, Clopper-Pearson upper {float(c0[1]):.3e}")
print(f"ln(40)/n = {math.log(40) / N6:.3e}; z^2/(n + z^2) = {Z95**2 / (N6 + Z95**2):.3e}")
CHECK_CLOSE(float(c0[1]), -math.expm1(math.log(0.025) / N6), 1e-16, "Clopper-Pearson upper = 1 - 0.025^(1/n)")
CHECK_CLOSE(float(c0[1]) * N6, math.log(40), 2e-5, "... ~ ln(40)/n")
CHECK_CLOSE(float(s0[1]), Z95**2 / (N6 + Z95**2), 1e-18, "Wilson upper for k = 0 is z^2/(n + z^2)")
CHECK(float(w0[0]) == 0.0 and float(w0[1]) == 0.0, "Wald collapses to [0, 0]")

example("9.15", "The rule of three")
print("        n    exact 1 - 0.05^(1/n)     3/n        -ln(0.05)/n")
for nn in (10, 100, 1000, 10**6):
    ex = -math.expm1(math.log(0.05) / nn)
    print(f"  {nn:7d}      {ex:.6e}       {3 / nn:.4e}    {-math.log(0.05) / nn:.6e}")
    CHECK_CLOSE((1 - ex) ** nn, 0.05, 1e-10, "P(0 of n | p_up) = 0.05")
ex300 = -math.expm1(math.log(0.05) / 300)
print(f"qubit prepared along +z, measured along z: 0 'down' in 300 shots -> P(down) < {ex300:.5f} (95%, one-sided)")
CHECK(abs(ex300 - 0.01) < 2e-4, "300 clean shots bound the error near 1 %")

# =============================================================================
# 9.3 Likelihood intervals and nuisance parameters
# =============================================================================

example("9.16", "A likelihood-ratio interval for six photons")
k = 6
f2 = lambda v: 2 * (k * math.log(k / v) - (k - v)) - CHI1
lr_lo, lr_hi = optimize.brentq(f2, 0.1, 6, xtol=1e-14), optimize.brentq(f2, 6, 30, xtol=1e-14)
pin = statkit.OnOffProfileInterval(1e9)          # background pinned to 0 by a huge off measurement with no counts
pl, phh = pin.interval((6, 0))
print(f"k = 6, Poisson mean: likelihood ratio [{lr_lo:.3f}, {lr_hi:.3f}]  "
      f"(6 - {6 - lr_lo:.3f}, 6 + {lr_hi - 6:.3f})")
print(f"  exact (Example 9.7) [{g_lo:.3f}, {g_hi:.3f}];  Wald 6 +- 1.96 sqrt(6) = [{6 - Z95 * math.sqrt(6):.3f}, "
      f"{6 + Z95 * math.sqrt(6):.3f}]")
CHECK_CLOSE(float(pl), lr_lo, 1e-6, "OnOffProfileInterval with b pinned to 0, lower end")
CHECK_CLOSE(float(phh), lr_hi, 1e-6, "OnOffProfileInterval with b pinned to 0, upper end")
CHECK(lr_hi - 6 > 6 - lr_lo, "likelihood interval longer on the high side")
k_all = np.arange(0, 200)
lrs = np.array([[0.0 if kk == 0 else optimize.brentq(lambda v: 2 * (kk * math.log(kk / v) - (kk - v)) - CHI1, 1e-9, kk),
                 optimize.brentq(lambda v: 2 * ((kk * math.log(kk / v) if kk else 0.0) - (kk - v)) - CHI1, max(kk, 1e-9), 300)]
                for kk in k_all])
lr_cov = {mm: float(np.sum(stats.poisson.pmf(k_all, mm) * covers(lrs[:, 0], lrs[:, 1], mm))) for mm in (1.0, 4.0, 10.0)}
print("  exact coverage, likelihood ratio against Wald (Example 9.2):  "
      + ",  ".join(f"mu = {mm:.0f}: {lr_cov[mm]:.4f} / {pois_cov[mm]:.4f}" for mm in (1.0, 4.0, 10.0)))
CHECK(all(abs(lr_cov[mm] - 0.95) < abs(pois_cov[mm] - 0.95) for mm in lr_cov), "likelihood ratio closer to 0.95 than Wald")

example("9.17", "Three parametrizations of the noise power")
fr = lambda r: 2 * 16 * (r - 1 - math.log(r)) - CHI1          # r = xbar/mu
r1, r2 = optimize.brentq(fr, 1e-3, 1), optimize.brentq(fr, 1, 10)
lr_f = (1 / r2, 1 / r1)
fd = lambda d: 2 * 16 * (10 ** (-d / 10) - 1 + d / 10 * math.log(10)) - CHI1   # d = mu/xbar in dB
d1, d2 = optimize.brentq(fd, -5, 0), optimize.brentq(fd, 0, 5)
rows = (("exact pivot", (f_lo, f_hi)),
        ("likelihood ratio", lr_f),
        ("Wald in mu", (1 - Z95 / 4, 1 + Z95 / 4)),
        ("Wald in ln mu", (math.exp(-Z95 / 4), math.exp(Z95 / 4))))
print("16 exponential cells:   interval / xbar      in dB             exact coverage")
excov = {}
for name, (a, b) in rows:
    excov[name] = float(g16.cdf(1 / a) - g16.cdf(1 / b))
    print(f"  {name:17s}  [{a:.4f}, {b:.4f}]   {10 * math.log10(a):+.2f} / {10 * math.log10(b):+.2f}    {excov[name]:.4f}")
print(f"likelihood ratio solved in dB directly: {d1:+.4f} / {d2:+.4f} dB")
CHECK_CLOSE(d1, 10 * math.log10(lr_f[0]), 1e-9, "LR interval is invariant: dB root = mapped mu root (lower)")
CHECK_CLOSE(d2, 10 * math.log10(lr_f[1]), 1e-9, "LR interval is invariant (upper)")
CHECK(abs(excov["likelihood ratio"] - 0.95) < 0.002, "LR coverage within 0.2 points")
CHECK(excov["Wald in mu"] < excov["Wald in ln mu"] < 0.95, "Wald depends on the parametrization")

example("9.18", "On and off counts for the photon counter")
prof = statkit.OnOffProfileInterval(5.0)
rng = np.random.default_rng(903)
n_on, n_off = int(rng.poisson(5.0)), int(rng.poisson(5.0))
s_hat = n_on - n_off / 5
b_joint = n_off / 5
print(f"s = 4, b = 1, tau = 5 (seed 903): n_on = {n_on}, n_off = {n_off}")
print(f"joint MLE: b_hat = n_off/tau = {b_joint:.1f}, s_hat = n_on - n_off/tau = {s_hat:.1f}")
for sv in (0.0, 2.5, 4.8, 11.0):
    bv = float(prof.b_hat(np.array(sv), n_on, n_off))
    print(f"  s = {sv:4.1f}: b_hat(s) = {bv:.4f}   n_on/(s + b) + n_off/b = {n_on / (sv + bv) + n_off / bv:.6f}")
    CHECK_CLOSE(n_on / (sv + bv) + n_off / bv, 6.0, 1e-12, "b_hat(s) solves the score equation 1 + tau = 6")
CHECK_CLOSE(float(prof.b_hat(np.array(s_hat), n_on, n_off)), b_joint, 1e-12, "b_hat(s_hat) is the joint MLE")
num = optimize.minimize_scalar(lambda bb: -(n_on * math.log(2.5 + bb) - 2.5 - bb + n_off * math.log(5 * bb) - 5 * bb),
                               bounds=(1e-6, 10), method="bounded", options={"xatol": 1e-10})
CHECK_CLOSE(float(prof.b_hat(np.array(2.5), n_on, n_off)), num.x, 1e-6, "b_hat(2.5) against a numerical maximum")

example("9.19", "The profile interval for the signal")
plo9, phi9 = prof.interval((n_on, n_off))
wse = math.sqrt(n_on + n_off / 25)
print(f"profile likelihood [{float(plo9):.3f}, {float(phi9):.3f}]  = {s_hat:.1f} - {s_hat - float(plo9):.1f} + "
      f"{float(phi9) - s_hat:.1f}")
print(f"Wald {s_hat:.1f} +- 1.96 x {wse:.4f} = [{s_hat - Z95 * wse:.3f}, {s_hat + Z95 * wse:.3f}]")
top = float(prof.profile(np.array(s_hat), n_on, n_off))
for sv in (float(plo9), float(phi9)):
    CHECK_CLOSE(2 * (top - float(prof.profile(np.array(sv), n_on, n_off))), CHI1, 1e-9, "2 delta l_p = 3.841 at the end")
sol = [optimize.brentq(lambda sv: 2 * (top - float(prof.profile(np.array(sv), n_on, n_off))) - CHI1, a, b, xtol=1e-13)
       for a, b in ((0.0, s_hat), (s_hat, 40.0))]
CHECK_CLOSE(float(plo9), sol[0], 1e-9, "lower end by Brent's method")
CHECK_CLOSE(float(phi9), sol[1], 1e-9, "upper end by Brent's method")
CHECK(s_hat - Z95 * wse < 0, "Wald reaches below zero")

example("9.20", "Exact coverage of the photon-counter intervals")
grid = np.arange(80.0)
g_on, g_off = (a.ravel() for a in np.meshgrid(grid, grid, indexing="ij"))
glo, ghi = prof.interval((g_on, g_off))
gsh = g_on - g_off / 5
gwh = Z95 * np.sqrt(g_on + g_off / 25)
print("   s     profile   Wald      (b = 1; sum over n_on, n_off < 80)")
cov_on = {}
for st in (1.0, 4.0, 10.0):
    pmf = stats.poisson.pmf(g_on, st + 1.0) * stats.poisson.pmf(g_off, 5.0)
    cov_on[st] = (float(np.sum(pmf * covers(glo, ghi, st))), float(np.sum(pmf * covers(gsh - gwh, gsh + gwh, st))))
    print(f"  {st:4.1f}   {cov_on[st][0]:.4f}    {cov_on[st][1]:.4f}")
CHECK(1 - np.sum(stats.poisson.pmf(g_on, 11.0) * stats.poisson.pmf(g_off, 5.0)) < 1e-12, "grid holds all but 1e-12")
CHECK(all(abs(cov_on[st][0] - 0.95) < 0.015 for st in (4.0, 10.0)), "profile within 1.5 points at s = 4, 10")
CHECK(all(cov_on[st][1] < 0.93 for st in (1.0, 4.0)), "Wald undercovers by > 2 points at s = 1, 4")
rng = np.random.default_rng(907)
mon, moff = rng.poisson(5.0, 20000), rng.poisson(5.0, 20000)
mlo, mhi = prof.interval((mon, moff))
mc4 = float(np.mean(covers(mlo, mhi, 4.0)))
CHECK_CLOSE(mc4, cov_on[4.0][0], 3 * se_prop(0.94, 20000), "s = 4 profile coverage by 20000 simulated counts (seed 907)")

example("9.21", "Intervals at the edge: fewer on-counts than expected background")
print("  n_on  n_off   s_hat (raw)   profile            Wald")
for (a, b) in ((0, 5), (1, 10), (3, 10)):
    lo_, hi_ = prof.interval((a, b))
    sr = a - b / 5
    wh_ = Z95 * math.sqrt(a + b / 25)
    print(f"  {a:3d}   {b:4d}     {sr:+5.1f}       [{float(lo_):.3f}, {float(hi_):.3f}]     [{sr - wh_:+.3f}, {sr + wh_:+.3f}]")
    CHECK(float(lo_) == 0.0, "profile lower end is 0 when s = 0 is inside")
lo0, hi0 = prof.interval((0, 5))
CHECK_CLOSE(float(hi0), CHI1 / 2, 1e-9, "n_on = 0: l_p(s) = const - s, so the upper end is 3.841/2")
CHECK(0.0 - 1 + Z95 * math.sqrt(0 + 5 / 25) < 0, "n_on = 0, n_off = 5: the whole Wald interval is negative")

example("9.22", "Chernoff's mixture at the boundary s = 0")
print("  b (true s = 0)   P(2 dl = 0)   P(2 dl > 2.706)   P(2 dl > 3.841)")
mix = {}
for bb in (1.0, 5.0, 20.0, 100.0):
    no = np.arange(0, int(bb + 12 * math.sqrt(bb) + 30), dtype=float)
    nf = np.arange(0, int(5 * bb + 12 * math.sqrt(5 * bb) + 30), dtype=float)
    A, B = (v.ravel() for v in np.meshgrid(no, nf, indexing="ij"))
    pm = stats.poisson.pmf(A, bb) * stats.poisson.pmf(B, 5 * bb)
    sh = np.maximum(A - B / 5, 0.0)
    q = 2 * (prof.profile(sh, A, B) - prof.profile(np.zeros_like(A), A, B))
    mix[bb] = (float(np.sum(pm * (q < 1e-12))), float(np.sum(pm * (q > stats.chi2.ppf(0.90, 1)))),
               float(np.sum(pm * (q > CHI1))))
    CHECK(abs(1 - pm.sum()) < 1e-10, "grid holds the probability at b = %g", bb)
    print(f"      {bb:5.0f}          {mix[bb][0]:.4f}        {mix[bb][1]:.4f}            {mix[bb][2]:.4f}")
print(f"  mixture (chi2_0 + chi2_1)/2:  0.5000        {0.5 * stats.chi2.sf(stats.chi2.ppf(0.90, 1), 1):.4f}            "
      f"{0.5 * stats.chi2.sf(CHI1, 1):.4f}")
CHECK(abs(mix[100.0][0] - 0.5) < 0.01, "b = 100: half the mass at 2 dl = 0")
CHECK(abs(mix[100.0][1] - 0.05) < 0.002, "b = 100: P(2 dl > 2.706) near 0.05")
CHECK(abs(mix[100.0][2] - 0.025) < 0.002, "b = 100: P(2 dl > 3.841) near 0.025")
CHECK(abs(mix[100.0][0] - 0.5) < abs(mix[1.0][0] - 0.5), "the mixture is approached as b grows")

# =============================================================================
# 9.4 The bootstrap
# =============================================================================

example("9.23", "The bootstrap standard error of a mean")
x0 = x901[0]
rng = np.random.default_rng(908)
bm = x0[rng.integers(0, 16, (20000, 16))].mean(axis=1)
se_boot, se_plug, se_s = float(bm.std()), float(x0.std() / 4), float(x0.std(ddof=1) / 4)
print(f"first seed-901 data set: 16 cells, xbar = {x0.mean():.4f}")
print(f"bootstrap s.e. (20000 resamples, seed 908) {se_boot:.4f}; plug-in sigma_hat/sqrt(n) {se_plug:.4f}; "
      f"s/sqrt(n) {se_s:.4f}")
print(f"distinct cells per resample: mean {np.mean([len(set(r)) for r in rng.integers(0, 16, (2000, 16))]):.2f}; "
      f"16(1 - (15/16)^16) = {16 * (1 - (15 / 16) ** 16):.2f}")
CHECK(abs(se_boot / se_plug - 1) < 0.01, "bootstrap s.e. = plug-in s.e. to 1 %")
CHECK_CLOSE(se_s / se_plug, math.sqrt(16 / 15), 1e-12, "s/sqrt(n) over plug-in = sqrt(n/(n-1))")

example("9.24", "One percentile interval against the pivot")
rng = np.random.default_rng(901)
x901b = rng.exponential(1.0, (1000, 16))
blo, bhi = statkit.BootstrapInterval(rng, 1000).interval(x901b)
print(f"data set 1 (seed 901): xbar = {xb[0]:.4f}")
print(f"  percentile bootstrap [{blo[0]:.4f}, {bhi[0]:.4f}]  = xbar x [{blo[0] / xb[0]:.4f}, {bhi[0] / xb[0]:.4f}]")
print(f"  exact pivot          [{plo[0]:.4f}, {phi[0]:.4f}]  = xbar x [{f_lo:.4f}, {f_hi:.4f}]")
r_lo, r_hi = stats.chi2.ppf(0.025, 32) / 32, stats.chi2.isf(0.025, 32) / 32
print(f"  quantiles of xbar/mu ~ chi2_32/32: r = [{r_lo:.4f}, {r_hi:.4f}], product {r_lo * r_hi:.4f}; "
      f"the pivot uses 1/r = [{1 / r_hi:.4f}, {1 / r_lo:.4f}]")
CHECK_CLOSE(1 / r_hi, f_lo, 1e-12, "pivot factors are reciprocals of the quantiles of xbar/mu")
CHECK(abs(blo[0] / xb[0] / r_lo - 1) < 0.06 and abs(bhi[0] / xb[0] / r_hi - 1) < 0.06,
      "bootstrap factors near the quantiles r of xbar/mu (6 %)")
CHECK(np.array_equal(x901b, x901), "same seed-901 data as Example 9.5")
CHECK(bhi[0] < phi[0] and blo[0] < plo[0], "bootstrap interval sits lower than the pivot")
CHECK_CLOSE(plo[0] / xb[0], f_lo, 1e-12, "pivot ends are xbar times fixed factors")

example("9.25", "Coverage of the percentile bootstrap for skewed data")
cov_b = float(np.mean(covers(blo, bhi, 1.0)))
print(f"1000 data sets (seed 901; s.e. {se_prop(0.95, 1000):.4f}):  pivot {cov_piv:.3f}, Wald {cov_wald:.3f}, "
      f"percentile bootstrap {cov_b:.3f}")
print(f"bootstrap misses: mu below the interval {np.mean(blo > 1):.3f}, above it {np.mean(bhi < 1):.3f}")
CHECK(cov_b < 0.95 - 3 * se_prop(0.95, 1000), "percentile bootstrap undercovers by more than 3 s.e.")
CHECK(np.mean(bhi < 1) > 3 * np.mean(blo > 1), "bootstrap misses mostly on the high side")
med_ratio = float(np.median((bhi - blo) / (phi - plo)))
print(f"median width, bootstrap / pivot: {med_ratio:.3f}")
CHECK(med_ratio < 0.9, "bootstrap intervals are narrower than the exact ones")

example("9.26", "Bootstrap-t and BCa on the same data")
rng = np.random.default_rng(909)
idx = rng.integers(0, 16, (1000, 1000, 16))
xs = np.take_along_axis(x901[:, None, :], idx, axis=-1)
mstar, sstar = xs.mean(axis=-1), xs.std(axis=-1, ddof=1)
se_hat = x901.std(axis=1, ddof=1) / 4
tstar = (mstar - xb[:, None]) / (sstar / 4)
t_lo = xb - np.quantile(tstar, 0.975, axis=1) * se_hat
t_hi = xb - np.quantile(tstar, 0.025, axis=1) * se_hat
z0 = stats.norm.ppf(np.mean(mstar < xb[:, None], axis=1))
jack = (x901.sum(axis=1)[:, None] - x901) / 15
dj = jack.mean(axis=1)[:, None] - jack
acc = np.sum(dj**3, axis=1) / (6 * np.sum(dj**2, axis=1) ** 1.5)
zq = stats.norm.ppf([0.025, 0.975])
adj = stats.norm.cdf(z0[:, None] + (z0[:, None] + zq) / (1 - acc[:, None] * (z0[:, None] + zq)))
bca_lo = np.array([np.quantile(mstar[i], adj[i, 0]) for i in range(1000)])
bca_hi = np.array([np.quantile(mstar[i], adj[i, 1]) for i in range(1000)])
p_lo2, p_hi2 = np.quantile(mstar, 0.025, axis=1), np.quantile(mstar, 0.975, axis=1)
print("1000 seed-901 data sets, 1000 resamples each (seed 909)")
print("                 coverage   miss low   miss high")
res = {}
for name, (a, b) in (("percentile", (p_lo2, p_hi2)), ("BCa", (bca_lo, bca_hi)), ("bootstrap-t", (t_lo, t_hi)),
                     ("exact pivot", (plo, phi))):
    res[name] = (float(np.mean(covers(a, b, 1.0))), float(np.mean(a > 1)), float(np.mean(b < 1)))
    print(f"  {name:12s}     {res[name][0]:.3f}      {res[name][1]:.3f}      {res[name][2]:.3f}")
g1 = np.mean((x901 - xb[:, None]) ** 3, axis=1) / np.mean((x901 - xb[:, None]) ** 2, axis=1) ** 1.5
print(f"BCa acceleration a = g1/(6 sqrt n): median a = {np.median(acc):.4f}, median sample skewness g1 = {np.median(g1):.3f}; "
      f"population g1 = 2 gives {2 / 24:.4f}")
CHECK_CLOSE(res["bootstrap-t"][0], 0.95, 3 * se_prop(0.95, 1000), "bootstrap-t coverage within 3 s.e. of 0.95")
CHECK(abs(res["percentile"][0] - cov_b) < 3 * math.sqrt(2) * se_prop(0.91, 1000), "percentile reproduced with new resamples")
CHECK(res["BCa"][2] / res["BCa"][1] < res["percentile"][2] / max(res["percentile"][1], 1e-9), "BCa balances the misses")
CHECK(res["BCa"][0] < 0.95 - 3 * se_prop(0.95, 1000), "BCa still undercovers at n = 16")
jk_check = (x901[0].sum() - x901[0][3]) / 15
CHECK_CLOSE(jack[0, 3], jk_check, 1e-12, "jackknife mean leaves one cell out")
CHECK(np.allclose(acc, g1 / 24, rtol=1e-10, atol=0), "jackknife acceleration = sample skewness/(6 sqrt n)")
CHECK(np.median(g1) < 2, "sample skewness of 16 cells is biased low")

example("9.27", "The bootstrap atom at the sample maximum")
rng = np.random.default_rng(904)
u = rng.uniform(0, 1, 50)
bmax = u[rng.integers(0, 50, (20000, 50))].max(axis=1)
p_atom = 1 - (1 - 1 / 50) ** 50
frac = float(np.mean(bmax == u.max()))
print(f"50 Uniform(0, 1) draws (seed 904), sample max {u.max():.4f}")
print(f"P(bootstrap max = sample max): {frac:.4f} over 20000 resamples; 1 - (1 - 1/n)^n = {p_atom:.4f}; "
      f"1 - 1/e = {1 - math.exp(-1):.4f}")
print(f"true law: P(max of 50 within 0.001 of the top) = 1 - 0.999^50 = {1 - 0.999 ** 50:.4f}")
CHECK_CLOSE(frac, p_atom, 3 * se_prop(p_atom, 20000), "atom (3 s.e.)")
CHECK_CLOSE(p_atom, -math.expm1(50 * math.log1p(-1 / 50)), 1e-14, "1 - (1 - 1/n)^n by log1p")

example("9.28", "Zero coverage, and the exact pivot")
uu = rng.uniform(0, 1, (2000, 50))
mx = uu.max(axis=1)
b_lo, b_hi = statkit.BootstrapInterval(rng, 500, np.max).interval(uu)
pv_lo, pv_hi = mx / 0.975 ** (1 / 50), mx / 0.025 ** (1 / 50)
cov_pv = float(np.mean(covers(pv_lo, pv_hi, 1.0)))
cov_bt = float(np.mean(covers(b_lo, b_hi, 1.0)))
print(f"2000 data sets of 50, theta = 1: percentile bootstrap coverage {cov_bt:.3f}; "
      f"pivot [M/0.975^(1/n), M/0.025^(1/n)] {cov_pv:.3f}")
print(f"pivot factors for n = 50: [{1 / 0.975 ** (1 / 50):.5f}, {1 / 0.025 ** (1 / 50):.5f}]")
CHECK(not np.any(covers(b_lo, b_hi, 1.0)), "bootstrap interval never contains theta")
CHECK(np.all(b_hi <= mx) and np.all(mx < 1), "both ends <= sample max < theta")
CHECK_CLOSE(cov_pv, 0.95, 3 * se_prop(0.95, 2000), "pivot coverage (3 s.e.)")
CHECK_CLOSE(stats.beta.cdf(0.975 ** (1 / 50), 50, 1), 0.975, 1e-12, "M/theta ~ Beta(n, 1) quantile")

# =============================================================================
# Exercise answers
# =============================================================================

print("\n--- Exercise answers")
print(f"9.2  n = 25, sigma = 1/sqrt(2): half-width {Z95 * sig / 5:.4f}; for half-width 0.1: n = "
      f"{math.ceil((Z95 * sig / 0.1) ** 2)}")
CHECK_CLOSE(Z95 * sig / 5, 0.2772, 1e-4, "ex 9.2 half-width")
CHECK(math.ceil((Z95 * sig / 0.1) ** 2) == 193, "ex 9.2 n")
print(f"9.3  mu = 1: P(k = 0) = {math.exp(-1):.4f}, P(k >= 6) = {stats.poisson.sf(5, 1):.4f}")
CHECK_CLOSE(math.exp(-1) + stats.poisson.sf(5, 1) + pois_cov[1.0], 1.0, 1e-12, "ex 9.3 partition")
n_db = next(nn for nn in range(16, 2000) if 2 * nn / stats.chi2.ppf(0.025, 2 * nn) <= 10 ** 0.1)
lo_db = 10 * math.log10(2 * n_db / stats.chi2.isf(0.025, 2 * n_db))
print(f"9.4  N for an upper factor within +1 dB: {n_db}; lower factor {lo_db:+.2f} dB")
CHECK(n_db == 82 and 2 * 81 / stats.chi2.ppf(0.025, 162) > 10 ** 0.1, "ex 9.4 N = 82, 81 not enough")
CHECK_CLOSE(lo_db, -0.89, 0.005, "ex 9.4 lower dB")
c9, c29 = 1 - 2 * stats.t.sf(Z95, 9), 1 - 2 * stats.t.sf(Z95, 29)
print(f"9.6  n = 10: P(|T_9| <= 1.96) = {c9:.4f}; t_9 quantile {stats.t.isf(0.025, 9):.4f}; n = 30: {c29:.4f}")
CHECK_CLOSE(c9, 0.9184, 1e-4, "ex 9.6")
CHECK_CLOSE(c29, 0.9403, 1e-4, "ex 9.6 n = 30")
print(f"9.7  k = 0, two-sided 95%: [0, {stats.chi2.ppf(0.975, 2) / 2:.4f}]; k = 1: "
      f"[{stats.chi2.ppf(0.025, 2) / 2:.4f}, {stats.chi2.ppf(0.975, 4) / 2:.4f}]")
mu1 = stats.chi2.ppf(0.975, 4) / 2
CHECK_CLOSE(math.exp(-mu1) * (1 + mu1), 0.025, 1e-12, "ex 9.7 k = 1 upper: e^-mu (1 + mu) = 0.025")
CHECK_CLOSE(stats.chi2.ppf(0.025, 2) / 2, -math.log(0.975), 1e-12, "ex 9.7 k = 1 lower = -ln 0.975")
fine = np.linspace(1e-5, 0.01, 10000)
cfine = statkit.binomial_coverage(wilson, 50, fine)
w1lo = float(wilson.interval((1, 50))[0])
print(f"9.10 Wilson upper for k = 0 of 50: {Z95**2 / (50 + Z95**2):.4f}; fine-grid minimum {cfine.min():.4f} at "
      f"p = {fine[cfine.argmin()]:.5f}; P(k = 0) there {(1 - fine[cfine.argmin()]) ** 50:.4f}; "
      f"Wilson lower end for k = 1: {w1lo:.5f}")
CHECK_CLOSE(float(wilson.interval((0, 50))[1]), Z95**2 / (50 + Z95**2), 1e-14, "ex 9.10")
CHECK(cfine.min() < 0.84 and fine[cfine.argmin()] < w1lo, "ex 9.10 dip below 0.84, just below the k = 1 lower end")
l50, h50 = wald.interval((np.arange(5), 50))
print(f"9.12 Wald at p = 0.001, n = 50: P(k = 0) = {0.999 ** 50:.3f}; intervals k = 1: [{float(l50[1]):.3f}, {float(h50[1]):.3f}], "
      f"k = 2: [{float(l50[2]):.3f}, {float(h50[2]):.3f}], k = 3: [{float(l50[3]):.3f}, {float(h50[3]):.3f}], "
      f"k = 4 lower end {float(l50[4]):.4f}; P(1 <= k <= 3) = {w001:.4f}, P(k = 1) = {stats.binom.pmf(1, 50, 0.001):.4f}")
CHECK(l50[3] <= 0.001 <= h50[3] and l50[4] > 0.001, "ex 9.12 k = 3 still covers 0.001, k = 4 does not")
CHECK_CLOSE(w001, 0.0488, 1e-4, "ex 9.12")
k_n = np.arange(45)
l99, h99 = wald.interval((k_n, 44), 0.99)
c99 = {nn: float(statkit.binomial_coverage(wald, nn, P_X, 0.99)[0]) for nn in (43, 44, 53, 54)}
print(f"9.13 Wald at level 0.99: n = 43 {c99[43]:.4f}, n = 44 {c99[44]:.4f} (k = 43 interval "
      f"[{float(l99[43]):.4f}, {float(h99[43]):.4f}]); n = 53 {c99[53]:.4f}, n = 54 {c99[54]:.4f}")
CHECK(l99[43] <= P_X <= h99[43], "ex 9.13 k = 43 of 44 covered at 99%")
CHECK(c99[53] - c99[54] > 0.08 and max(c99.values()) < 0.99, "ex 9.13 the drop moves to 53 -> 54")
n3 = math.ceil(math.log(0.05) / math.log1p(-1e-6))
print(f"9.14 alarm-free cells to show P_fa < 1e-6 at 95% (one-sided): ln(0.05)/ln(1 - 1e-6) = {math.log(0.05) / math.log1p(-1e-6):.1f}, so {n3}")
CHECK_CLOSE(math.log(0.05) / math.log1p(-1e-6), 2995730.8, 0.05, "ex 9.14 ratio")
CHECK(n3 == 2995731 and (1 - 1e-6) ** n3 <= 0.05 < (1 - 1e-6) ** (n3 - 1), "ex 9.14")
print(f"9.15 one-sided 99% zero-event limit: -ln(0.01)/n = {-math.log(0.01):.4f}/n")
CHECK_CLOSE(-math.log(0.01), 4.6052, 1e-4, "ex 9.15")
print(f"9.17 likelihood ratio for k = 0: [0, 3.841/2] = [0, {CHI1 / 2:.4f}]")
CHECK_CLOSE(float(pin.interval((0, 0))[1]), CHI1 / 2, 1e-6, "ex 9.17 by the profile interval with b pinned")
cut_b = stats.chi2.ppf(0.90, 1)
print(f"9.20 boundary cut chi2_1(0.90) = {cut_b:.3f} = 1.645^2")
CHECK_CLOSE(0.5 * stats.chi2.sf(cut_b, 1), 0.05, 1e-12, "ex 9.20")
CHECK_CLOSE(cut_b, stats.norm.isf(0.05) ** 2, 1e-12, "ex 9.20 one-sided z squared")
print(f"9.23 expected distinct values in a resample of 16: {16 * (1 - (15 / 16) ** 16):.3f}; of n -> n(1 - 1/e) = "
      f"{1 - math.exp(-1):.4f} n")
CHECK_CLOSE(16 * (1 - (15 / 16) ** 16), 10.303, 5e-4, "ex 9.23")
print(f"9.26 1 - (1 - 1/n)^n at n = 10, 50, 1e6: {1 - 0.9 ** 10:.4f}, {p_atom:.4f}, {1 - (1 - 1e-6) ** 10**6:.4f}")
CHECK_CLOSE(1 - (1 - 1e-6) ** 10**6, 1 - math.exp(-1), 1e-6, "ex 9.26 limit")
print(f"9.27 pivot factors for n = 50: {1 / 0.975 ** (1 / 50):.5f}, {1 / 0.025 ** (1 / 50):.5f}")
rng = np.random.default_rng(910)
uu2 = rng.uniform(0, 1, (2000, 50))
mlo2, mhi2 = statkit.BootstrapInterval(rng, 500, np.median).interval(uu2)
cmed = float(np.mean(covers(mlo2, mhi2, 0.5)))
print(f"9.28 percentile bootstrap of the median, 2000 sets of 50 (seed 910): coverage of theta/2 {cmed:.3f}")
CHECK(abs(cmed - 0.95) < 3 * se_prop(0.95, 2000) + 0.01, "ex 9.28 median bootstrap close to nominal")

sys.exit(book_finish(9))
