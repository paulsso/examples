"""ch08.py - the worked examples of Chapter 8, Hypothesis Testing and Detection.

Prints the output quoted in book/08-detection.md and checks every number the
chapter states against an independent value: a hand formula, an exact
binomial sum, a quadrature, a numerical optimization or a seeded Monte Carlo.
The seeds 801-804 reproduce THEORY.md's Chapter 8 runs draw for draw.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit

from scipy import integrate, optimize, special, stats

PFA = 1e-6
N_SHOTS = 50
P0, P1 = 0.5, 0.7                      # P(up along z): H0 the prepared +x state, H1 a tilted state


def mc_tol(p, n, k=3.0):
    """k standard errors of a Monte Carlo probability p from n trials."""
    return k * math.sqrt(p * (1.0 - p) / n)


def binom_tail(c, n, p):
    """P(K >= c) for K ~ Binomial(n, p), summed term by term with math.comb."""
    return math.fsum(math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(max(c, 0), n + 1))


def binom_pmf(k, n, p):
    return math.comb(n, k) * p**k * (1 - p) ** (n - k)


# =============================================================================
# 8.1 Tests, errors and the Neyman-Pearson lemma
# =============================================================================

example("8.1", "Size and power of a shot-count test")
r0 = np.array([1.0, 0.0, 0.0])                       # the prepared state +x
r1 = np.array([math.sqrt(1 - 0.4**2), 0.0, 0.4])     # tilted toward +z
zax = np.array([0.0, 0.0, 1.0])
p0 = statkit.born_probability(r0, zax)
p1 = statkit.born_probability(r1, zax)
size = float(statkit.Binomial(N_SHOTS, p0).sf(31))
power = float(statkit.Binomial(N_SHOTS, p1).sf(31))
print(f"P(up along z): H0 (Bloch vector +x) {p0:.4f}, H1 (r_z = 0.4) {p1:.4f}")
print(f"n = {N_SHOTS} shots, reject H0 when k >= 32:")
print(f"  size  alpha = P0(K >= 32) = {size:.5f}")
print(f"  power       = P1(K >= 32) = {power:.5f}   (miss probability {1 - power:.5f})")
b0, b1 = statkit.Binomial(N_SHOTS, p0), statkit.Binomial(N_SHOTS, p1)
print(f"  K under H0: mean {b0.mean():.1f}, sd {b0.std():.2f};  under H1: mean {b1.mean():.1f}, sd {b1.std():.2f}")
CHECK_CLOSE(b0.std(), math.sqrt(50 * 0.25), 1e-12, "sd sqrt(n p q) under H0")
CHECK_CLOSE(b1.std(), math.sqrt(50 * 0.21), 1e-12, "sd sqrt(n p q) under H1")
CHECK_CLOSE(p0, 0.5, 1e-15, "Born rule: (1 + r.z)/2 = 1/2 for +x")
CHECK_CLOSE(p1, 0.7, 1e-15, "Born rule: (1 + 0.4)/2 = 0.7")
CHECK_CLOSE(size, binom_tail(32, N_SHOTS, 0.5), 1e-13, "size by a direct binomial sum")
CHECK_CLOSE(power, binom_tail(32, N_SHOTS, 0.7), 1e-13, "power by a direct binomial sum")

example("8.2", "The radar cell as a test")
det = statkit.SquareLawDetector()
print("square-law cell, unit noise power: P_fa = P0(|z|^2 > T) = exp(-T)")
print("   P_fa      T = threshold(P_fa)   T in dB over the noise   envelope sqrt(T)")
for pf in (1e-2, 1e-3, 1e-6, 1e-9):
    t = det.threshold(pf)
    print(f"   {pf:.0e}   {t:12.4f}           {10 * math.log10(t):8.2f}              {math.sqrt(t):.4f}")
    CHECK_CLOSE(statkit.Exponential(1.0).sf(t), pf, 1e-12 * pf, "Exponential(1) tail at the threshold")
rng = np.random.default_rng(810)
m = 1_000_000
z = statkit.complex_noise(rng, m)
pfa_mc = float(np.mean(det.statistic(z) > det.threshold(1e-3)))
print(f"Monte Carlo, {m} noise cells (seed 810): P(|z|^2 > {det.threshold(1e-3):.4f}) = {pfa_mc:.6f} (design 1e-3)")
CHECK_CLOSE(pfa_mc, 1e-3, mc_tol(1e-3, m), "measured P_fa at 1e-3 (3 s.e.)")
se3 = math.sqrt(1e-3 * (1 - 1e-3) / m)
print(f"  standard error {se3:.2e}; deviation {(pfa_mc - 1e-3) / se3:+.1f} s.e.")
CHECK_CLOSE(det.threshold(1e-6), 6 * math.log(10), 1e-12, "T(1e-6) = 6 ln 10")

example("8.3", "The ROC of the shot-count test")
print(" reject if k >=    size alpha     power P_d")
roc_pts = []
for c in range(28, 37):
    a, b = binom_tail(c, N_SHOTS, P0), binom_tail(c, N_SHOTS, P1)
    roc_pts.append((a, b))
    print(f"      {c:2d}          {a:.5f}       {b:.5f}")
    CHECK_CLOSE(a, stats.binom.sf(c - 1, N_SHOTS, P0), 1e-13, "size vs scipy.stats.binom")
    CHECK_CLOSE(b, stats.binom.sf(c - 1, N_SHOTS, P1), 1e-13, "power vs scipy.stats.binom")
CHECK(all(b > a for a, b in roc_pts), "every point lies above the diagonal P_d = P_fa")
CHECK(all(roc_pts[i][0] > roc_pts[i + 1][0] and roc_pts[i][1] > roc_pts[i + 1][1] for i in range(len(roc_pts) - 1)),
      "raising the threshold lowers both size and power")

example("8.4", "The likelihood ratio of the shot counts")
lr_slope = math.log((P1 / P0) / ((1 - P1) / (1 - P0)))
print(f"Lambda(k) = (p1/p0)^k ((1-p1)/(1-p0))^(n-k) = 1.4^k 0.6^(50-k); ln Lambda rises by {lr_slope:.4f} per up count")
for k in (20, 25, 30, 31, 32, 35, 40):
    lam = (P1 / P0) ** k * ((1 - P1) / (1 - P0)) ** (N_SHOTS - k)
    ratio = binom_pmf(k, N_SHOTS, P1) / binom_pmf(k, N_SHOTS, P0)
    print(f"  k = {k:2d}   Lambda = {lam:.6g}")
    CHECK_CLOSE(lam, ratio, 1e-12, "Lambda = ratio of the two binomial pmfs")
k_one = N_SHOTS * math.log((1 - P0) / (1 - P1)) / lr_slope
print(f"Lambda = 1 at k = {k_one:.4f}")
CHECK_CLOSE(lr_slope, math.log(7 / 3), 1e-14, "slope ln(1.4/0.6) = ln(7/3)")
CHECK_CLOSE(1.4**k_one * 0.6 ** (N_SHOTS - k_one), 1.0, 1e-12, "Lambda(k*) = 1")

example("8.5", "The Neyman-Pearson test against two rivals")
snr_req = statkit.required_snr_db(0.9, PFA)
s_lin = 10 ** (snr_req / 10)
amp = math.sqrt(s_lin)
t_6 = det.threshold(PFA)
c_i = stats.norm.isf(PFA / 2) / math.sqrt(2)                  # |Re z| > c_i: size 1e-6
q1 = -math.expm1(0.5 * math.log1p(-PFA))                       # per-quadrature size of the max test
c_m = stats.norm.isf(q1 / 2) / math.sqrt(2)
th = (np.arange(4096) + 0.5) * 2 * np.pi / 4096                # the unknown phase, averaged by quadrature
s2 = math.sqrt(2)
mi, mq = amp * np.cos(th), amp * np.sin(th)
pd_i = float(np.mean(stats.norm.sf((c_i - mi) * s2) + stats.norm.cdf((-c_i - mi) * s2)))
in_i = stats.norm.cdf((c_m - mi) * s2) - stats.norm.cdf((-c_m - mi) * s2)
in_q = stats.norm.cdf((c_m - mq) * s2) - stats.norm.cdf((-c_m - mq) * s2)
pd_m = float(np.mean(1 - in_i * in_q))
pd_np = float(statkit.marcum_q(math.sqrt(2 * s_lin), math.sqrt(2 * t_6)))
print(f"steady target, SNR = {snr_req:.3f} dB, unknown phase; every test has size 1e-6")
print(f"  Neyman-Pearson  |z|^2 > {t_6:.4f}                P_d = {pd_np:.4f}")
print(f"  max(|I|, |Q|) > {c_m:.4f} (sqrt(noise power) units)  P_d = {pd_m:.4f}")
print(f"  in-phase only |I| > {c_i:.4f}                     P_d = {pd_i:.4f}")
sz_i = 2 * stats.norm.sf(c_i * s2)
sz_m = 1 - (1 - 2 * stats.norm.sf(c_m * s2)) ** 2
CHECK_CLOSE(sz_i, PFA, 1e-15, "size of the in-phase test")
CHECK_CLOSE(sz_m, PFA, 1e-15, "size of the max test")
rng = np.random.default_rng(811)
m = 200_000
zt = amp * np.exp(2j * np.pi * rng.random(m)) + statkit.complex_noise(rng, m)
mc_i = float(np.mean(np.abs(zt.real) > c_i))
mc_m = float(np.mean(np.maximum(np.abs(zt.real), np.abs(zt.imag)) > c_m))
mc_np = float(np.mean(det.statistic(zt) > t_6))
print(f"Monte Carlo, {m} targets of random phase (seed 811): NP {mc_np:.4f}, max {mc_m:.4f}, in-phase {mc_i:.4f}")
CHECK_CLOSE(mc_i, pd_i, mc_tol(pd_i, m), "in-phase test: Monte Carlo = phase quadrature (3 s.e.)")
CHECK_CLOSE(mc_m, pd_m, mc_tol(pd_m, m), "max test: Monte Carlo = phase quadrature (3 s.e.)")
CHECK_CLOSE(mc_np, 0.9, mc_tol(0.9, m), "NP test: Monte Carlo = 0.9 (3 s.e.)")
CHECK(pd_np > pd_m > pd_i, "the Neyman-Pearson test is the most powerful of the three")

example("8.6", "The radar's likelihood ratio")
eta = math.exp(-s_lin) * special.i0(2 * math.sqrt(s_lin * t_6))
print(f"SNR = {snr_req:.3f} dB: Lambda(z) = exp(-SNR) I0(2 sqrt(SNR) |z|)")
print("  |z|^2      closed form      phase average (4096 phases, arg z = 0.7)")
phi = np.arange(4096) * 2 * np.pi / 4096
for z2 in (1.0, 5.0, t_6, 30.0):
    zz = math.sqrt(z2) * np.exp(0.7j)
    closed = math.exp(-s_lin) * special.i0(2 * math.sqrt(s_lin * z2))
    avg = float(np.mean(np.exp(-np.abs(zz - amp * np.exp(1j * phi)) ** 2 + abs(zz) ** 2)))
    print(f"  {z2:7.4f}   {closed:.6e}     {avg:.6e}")
    CHECK_CLOSE(avg, closed, 1e-10, "phase-averaged p1/p0 = exp(-SNR) I0(2 sqrt(SNR)|z|)")
print(f"at the threshold |z|^2 = T = {t_6:.4f}: eta = Lambda(T) = {eta:.5g}")
CHECK(eta > 1e4, "the threshold demands odds above 10^4")

example("8.7", "A randomized test of exact size 0.05")
c_star = next(c for c in range(N_SHOTS + 1) if binom_tail(c, N_SHOTS, P0) <= 0.05)
a_hi = binom_tail(c_star, N_SHOTS, P0)
p_at = binom_pmf(c_star - 1, N_SHOTS, P0)
gamma = (0.05 - a_hi) / p_at
pow_r = binom_tail(c_star, N_SHOTS, P1) + gamma * binom_pmf(c_star - 1, N_SHOTS, P1)
print(f"reject if k >= {c_star}: size {a_hi:.5f};  k >= {c_star - 1}: size {binom_tail(c_star - 1, N_SHOTS, P0):.5f}")
print(f"randomize at k = {c_star - 1}: reject with probability gamma = {gamma:.4f}")
print(f"  size = {a_hi:.5f} + {gamma:.4f} x {p_at:.5f} = {a_hi + gamma * p_at:.5f}")
print(f"  power = {binom_tail(c_star, N_SHOTS, P1):.5f} + {gamma:.4f} x {binom_pmf(c_star - 1, N_SHOTS, P1):.5f} = {pow_r:.5f}")
CHECK(c_star == 32, "the smallest threshold with size <= 0.05 is 32")
CHECK_CLOSE(a_hi + gamma * p_at, 0.05, 1e-14, "the randomized test has size exactly 0.05")
rng = np.random.default_rng(812)
m = 400_000
k0 = rng.binomial(N_SHOTS, P0, m)
rej = (k0 >= c_star) | ((k0 == c_star - 1) & (rng.random(m) < gamma))
print(f"Monte Carlo, {m} experiments under H0 (seed 812): rejection rate {rej.mean():.5f}")
CHECK_CLOSE(float(rej.mean()), 0.05, mc_tol(0.05, m), "randomized size by Monte Carlo (3 s.e.)")

example("8.8", "One threshold for every SNR")
print(f"threshold T = ln(1e6) = {t_6:.4f} (noise power 1), whatever the SNR")
q_quad = integrate.quad(lambda r: 2 * r * math.exp(-(r * r + 4.5)) * special.i0(2 * r * 3 / math.sqrt(2)),
                        4 / math.sqrt(2), 20, epsabs=1e-13)[0]
q34 = float(statkit.marcum_q(3.0, 4.0))
print(f"Marcum Q1(3, 4) = {q34:.8f}; quadrature of the Rice density above the threshold = {q_quad:.8f}")
alb = statkit.albersheim_snr_db(0.9, PFA)
print(f"P_d = 0.9 needs SNR = {snr_req:.3f} dB (Marcum, required_snr_db); Albersheim {alb:.3f} dB")
print("  SNR (dB)    P_d = Q1(sqrt(2 SNR), sqrt(2T))")
for sdb in (8.0, 10.0, 12.0, snr_req, 14.0, 16.0):
    pdv = statkit.Swerling(0, 10 ** (sdb / 10)).detection_probability(PFA)
    print(f"   {sdb:6.3f}      {pdv:.4f}")
    CHECK_CLOSE(pdv, float(stats.ncx2.sf(2 * t_6, 2, 2 * 10 ** (sdb / 10))), 1e-12, "P_d as a noncentral chi-square tail")
CHECK_CLOSE(q34, q_quad, 1e-10, "Marcum Q1(3, 4) = integral of the Rice pdf")
CHECK_CLOSE(float(statkit.marcum_q(math.sqrt(2 * s_lin), math.sqrt(2 * t_6))), 0.9, 1e-10, "Q1 = 0.9 at the required SNR")
CHECK_CLOSE(snr_req, 13.183, 1e-3 / 13.183, "required SNR 13.183 dB")
CHECK(abs(alb - snr_req) < 0.2, "Albersheim within its stated 0.2 dB")

example("8.9", "Steady and fluctuating targets")
rng = np.random.default_rng(801)
m = 20000
noise = (rng.standard_normal(m) + 1j * rng.standard_normal(m)) / math.sqrt(2)
phase = np.exp(2j * np.pi * rng.random(m))
pd0_mc = float(np.mean(det.statistic(math.sqrt(s_lin) * phase + noise) > t_6))
sw1_amp = (rng.standard_normal(m) + 1j * rng.standard_normal(m)) * math.sqrt(s_lin / 2)
noise = (rng.standard_normal(m) + 1j * rng.standard_normal(m)) / math.sqrt(2)
pd1_mc = float(np.mean(det.statistic(sw1_amp + noise) > t_6))
pd1 = PFA ** (1 / (1 + s_lin))
print(f"Monte Carlo, {m} trials at {snr_req:.2f} dB (seed 801): steady P_d = {pd0_mc:.4f}; "
      f"Swerling 1 P_d = {pd1_mc:.4f} (closed form P_fa^(1/(1+SNR)) = {pd1:.4f})")
s1_req = math.log(PFA) / math.log(0.9) - 1
pd_avg = integrate.quad(lambda s: statkit.marcum_q(math.sqrt(2 * s), math.sqrt(2 * t_6)) * math.exp(-s / s1_req) / s1_req,
                        0, 60 * s1_req, epsabs=1e-12, limit=200)[0]
print(f"Swerling 1 needs 1 + SNR = ln P_fa / ln 0.9 = {1 + s1_req:.4f}: {10 * math.log10(s1_req):.2f} dB; "
      f"fluctuation loss {10 * math.log10(s1_req) - snr_req:.2f} dB")
print(f"check: Marcum P_d averaged over the exponential SNR at {10 * math.log10(s1_req):.2f} dB = {pd_avg:.8f}")
CHECK_CLOSE(pd0_mc, 0.9, 3 * math.sqrt(0.09 / m), "steady: Monte Carlo P_d = 0.9 (3 s.e.)")
CHECK_CLOSE(pd1_mc, pd1, mc_tol(pd1, m), "Swerling 1: Monte Carlo = P_fa^(1/(1+SNR)) (3 s.e.)")
CHECK_CLOSE(pd_avg, 0.9, 1e-8, "averaging the Marcum P_d over an exponential SNR gives 0.9")
CHECK_CLOSE(statkit.required_snr_db(0.9, PFA, case=1), 10 * math.log10(s1_req), 1e-9, "required_snr_db(case=1)")
CHECK_CLOSE(10 * math.log10(s1_req) - snr_req, 7.96, 0.005 / 7.96, "fluctuation loss 7.96 dB")

example("8.10", "No uniformly most powerful two-sided test")
c_two = 8                                                       # reject if |k - 25| >= 8
print(f"n = {N_SHOTS}: one-sided test k >= 32 (size {binom_tail(32, N_SHOTS, 0.5):.4f}); "
      f"two-sided |k - 25| >= {c_two} (size {binom_tail(25 + c_two, N_SHOTS, 0.5) * 2:.4f})")
print("   p = P(up)   power, one-sided   power, two-sided")
one_side, two_side = {}, {}
for p in (0.3, 0.4, 0.5, 0.6, 0.7):
    a1 = binom_tail(32, N_SHOTS, p)
    a2 = binom_tail(25 + c_two, N_SHOTS, p) + (1 - binom_tail(25 - c_two + 1, N_SHOTS, p))
    one_side[p], two_side[p] = a1, a2
    print(f"     {p:.1f}         {a1:.5f}            {a2:.5f}")
CHECK_CLOSE(two_side[0.5], stats.binom.cdf(17, 50, 0.5) + stats.binom.sf(32, 50, 0.5), 1e-13, "two-sided size")
CHECK(one_side[0.3] < one_side[0.5] and one_side[0.7] > two_side[0.7], "one-sided: best for p > 1/2, useless below")
CHECK(two_side[0.3] > one_side[0.3], "two-sided beats one-sided for p < 1/2")

# =============================================================================
# 8.2 p-values, ROC areas and base rates
# =============================================================================

example("8.11", "p-values of noise-only and target cells")
rng = np.random.default_rng(813)
m = 100_000
pv0 = statkit.Exponential(1.0).sf(det.statistic(statkit.complex_noise(rng, m)))
z1 = math.sqrt(s_lin) * np.exp(2j * np.pi * rng.random(m)) + statkit.complex_noise(rng, m)
pv1 = statkit.Exponential(1.0).sf(det.statistic(z1))
ks = statkit.ks_statistic(pv0, lambda u: np.clip(u, 0, 1))
print(f"{m} noise-only cells (seed 813): p = exp(-|z|^2)")
for u in (0.01, 0.05, 0.5):
    f0 = float(np.mean(pv0 <= u))
    print(f"  fraction with p <= {u:<4}: {f0:.5f}")
    CHECK_CLOSE(f0, u, mc_tol(u, m), "p-value uniform under H0 (3 s.e.)")
print(f"  Kolmogorov distance to the uniform law: {ks:.5f} (DKW 95% band {statkit.dkw_epsilon(m):.5f})")
f1 = float(np.mean(pv1 <= PFA))
print(f"{m} steady-target cells at {snr_req:.2f} dB: median p = {np.median(pv1):.2e}, fraction with p <= 1e-6: {f1:.4f}")
CHECK(ks < statkit.dkw_epsilon(m), "KS distance inside the DKW band")
CHECK_CLOSE(f1, 0.9, mc_tol(0.9, m), "P(p <= 1e-6 | target) = P_d = 0.9 (3 s.e.)")

example("8.12", "A p-value is not the probability of H0")
k_obs = 33
pval = binom_tail(k_obs, N_SHOTS, 0.5)
size_05 = binom_tail(32, N_SHOTS, 0.5)
lam7 = binom_pmf(k_obs, N_SHOTS, 0.7) / binom_pmf(k_obs, N_SHOTS, 0.5)
lam9 = binom_pmf(k_obs, N_SHOTS, 0.9) / binom_pmf(k_obs, N_SHOTS, 0.5)
print(f"k = {k_obs} up of {N_SHOTS}: p-value P0(K >= {k_obs}) = {pval:.5f}")
print(f"P0(p-value <= 0.05) = P0(K >= 32) = {size_05:.5f}  (a discrete p-value is conservative)")
print(f"equal priors, H1: p = 0.7: Lambda = {lam7:.4f}, P(H0 | k) = {1 / (1 + lam7):.4f}")
print(f"equal priors, H1: p = 0.9: Lambda = {lam9:.3e}, P(H0 | k) = {1 / (1 + lam9):.6f}")
CHECK_CLOSE(pval, stats.binom.sf(k_obs - 1, N_SHOTS, 0.5), 1e-13, "p-value vs scipy")
CHECK_CLOSE(lam7, 1.4**33 * 0.6**17, 1e-12, "Lambda(33) for p1 = 0.7")
CHECK_CLOSE(lam9, 1.8**33 * 0.2**17, 1e-12, "Lambda(33) for p1 = 0.9")
CHECK(size_05 < 0.05, "discrete p-value: P(p <= 0.05) < 0.05")

example("8.13", "The area under the ROC curve")
auc0 = 1 - 0.5 * math.exp(-s_lin / 2)
auc1 = (1 + s_lin) / (2 + s_lin)
auc0_int = integrate.quad(lambda t: statkit.marcum_q(math.sqrt(2 * s_lin), math.sqrt(2 * t)) * math.exp(-t),
                          0, 80, epsabs=1e-13, limit=200)[0]
rng = np.random.default_rng(802)
m = 200000
x0 = rng.exponential(1.0, m)
zz1 = math.sqrt(s_lin) + (rng.standard_normal(m) + 1j * rng.standard_normal(m)) / math.sqrt(2)
x1 = rng.exponential(1 + s_lin, m)
mw1 = float(np.mean(x1 > x0))
mw0 = float(np.mean(np.abs(zz1) ** 2 > x0))
print(f"SNR = {snr_req:.2f} dB")
print(f"  steady:     AUC = 1 - exp(-SNR/2)/2 = {auc0:.6f}   P_d at 1e-6 = 0.9000")
print(f"  Swerling 1: AUC = (1+SNR)/(2+SNR)   = {auc1:.4f}     P_d at 1e-6 = {pd1:.4f}")
print(f"  quadrature of P_d dP_fa, steady: {auc0_int:.6f}")
print(f"  Mann-Whitney P(X1 > X0), {m} pairs (seed 802): steady {mw0:.5f}, Swerling 1 {mw1:.4f}")
CHECK_CLOSE(auc0_int, auc0, 1e-9, "steady AUC: quadrature = closed form")
CHECK_CLOSE(mw1, auc1, mc_tol(auc1, m), "Swerling 1 AUC: Mann-Whitney (3 s.e.)")
CHECK_CLOSE(mw0, auc0, mc_tol(auc0, m) + 1e-6, "steady AUC: Mann-Whitney (3 s.e.)")

example("8.14", "Where the area is decided")
print(f"SNR = {snr_req:.2f} dB      P_d steady    P_d Swerling 1")
for pf in (1e-1, 1e-2, 1e-3, 1e-6, 1e-9):
    a = statkit.Swerling(0, s_lin).detection_probability(pf)
    b = statkit.Swerling(1, s_lin).detection_probability(pf)
    print(f"  P_fa = {pf:.0e}      {a:.4f}        {b:.4f}")
    CHECK_CLOSE(b, pf ** (1 / (1 + s_lin)), 1e-14, "Swerling 1 P_d = P_fa^(1/(1+S))")
lo = 1e-3
gap0 = integrate.quad(lambda f: 1 - float(statkit.marcum_q(math.sqrt(2 * s_lin), math.sqrt(-2 * math.log(f)))),
                      0, lo, limit=200, points=[1e-6, 1e-5, 1e-4], epsabs=1e-15)[0]
gap1 = lo - lo ** (1 + 1 / (1 + s_lin)) / (1 + 1 / (1 + s_lin))
gap1_q = integrate.quad(lambda f: 1 - f ** (1 / (1 + s_lin)), 0, lo, epsabs=1e-15)[0]
print(f"1 - AUC: steady {1 - auc0:.4e}, of which P_fa < 1e-3 gives {gap0:.4e} ({100 * gap0 / (1 - auc0):.1f} %)")
print(f"         Swerling 1 {1 - auc1:.4e}, of which P_fa < 1e-3 gives {gap1:.4e} ({100 * gap1 / (1 - auc1):.2f} %)")
CHECK_CLOSE(gap1, gap1_q, 1e-12, "Swerling 1 partial gap: closed form = quadrature")
CHECK(gap1 / (1 - auc1) < 0.01, "the Swerling 1 AUC is decided above P_fa = 1e-3")

example("8.15", "What an alarm means")
prior = 1e-6
post = statkit.bayes_posterior(prior, 0.9, PFA)
print(f"P_d = 0.9, P_fa = 1e-6, prior {prior:g} per cell: P(target | alarm) = {post:.4f}")
CHECK_CLOSE(post, 0.9 / (0.9 + 1 - prior), 1e-12, "Bayes: 0.9/(0.9 + (1 - pi)) with pi = P_fa")

example("8.16", "Posterior odds are likelihood ratio times prior odds")
lr_alarm = 0.9 / PFA
print(f"likelihood ratio of an alarm P_d/P_fa = {lr_alarm:.0f}")
print("   prior      prior odds     posterior odds   P(target | alarm)")
for pr in (1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3):
    po = statkit.bayes_posterior(pr, 0.9, PFA)
    odds = lr_alarm * pr / (1 - pr)
    print(f"   {pr:.0e}    {pr / (1 - pr):.3e}      {odds:9.4f}        {po:.6f}")
    CHECK_CLOSE(po, odds / (1 + odds), 1e-12, "posterior from the odds form")

# =============================================================================
# 8.3 Composite hypotheses: the GLRT and CFAR
# =============================================================================

example("8.17", "A fixed threshold under an unknown noise power")
print(f"threshold fixed at T = {t_6:.4f} (set for noise power 1, P_fa = 1e-6)")
print("   true noise power       P_fa = exp(-T/sigma^2)")
for db in (-3.0103, -1.0, 0.0, 1.0, 3.0103, 10.0):
    s2n = 10 ** (db / 10)
    pf = math.exp(-t_6 / s2n)
    print(f"   {s2n:7.4f} ({db:+6.2f} dB)       {pf:.3e}")
    CHECK_CLOSE(float(statkit.Exponential(s2n).sf(t_6)), pf, 1e-12 * max(pf, 1e-300), "Exponential(sigma^2) tail")
CHECK_CLOSE(math.exp(-t_6 / 2), 1e-3, 1e-15, "doubling the noise power turns 1e-6 into its square root, 1e-3")

example("8.18", "The generalized likelihood ratio of a CFAR window")
nref = 16
rng = np.random.default_rng(814)
sig2 = 3.7
y = sig2 * rng.exponential(1.0, nref)
x = sig2 * 4.0 * rng.exponential(1.0)
zsum = float(y.sum())
r = x / zsum


def negll0(v):                       # H0: one noise power for all 17 cells (log parameter)
    s = math.exp(v[0])
    return (nref + 1) * math.log(s) + (x + zsum) / s


def negll1(v):                       # H1: noise power s, cell mean s (1 + S) with S = exp(w) >= 0
    s, ss = math.exp(v[0]), math.exp(v[0]) * (1 + math.exp(v[1]))
    return nref * math.log(s) + zsum / s + math.log(ss) + x / ss


o0 = optimize.minimize(negll0, [0.0], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-14})
o1 = optimize.minimize(negll1, [0.0, 0.0], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 20000})
glr_num = math.exp(o0.fun - o1.fun)
glr_cf = nref**nref / (nref + 1) ** (nref + 1) * (1 + r) ** (nref + 1) / r
print(f"seeded window (seed 814): noise power {sig2}, target S = 3, N = {nref}")
print(f"  cut x = {x:.4f}, sum of references Z = {zsum:.4f}")
print(f"  r = x/Z = {r:.5f}  (N r = {nref * r:.4f} > 1, so S_hat > 0)")
print(f"  MLEs: H0 sigma^2 = (x + Z)/(N + 1) = {(x + zsum) / (nref + 1):.4f} (numerical {math.exp(o0.x[0]):.4f});"
      f" H1 sigma^2 = Z/N = {zsum / nref:.4f} (numerical {math.exp(o1.x[0]):.4f})")
print(f"  GLR: numerical maximization {glr_num:.6f}; closed form N^N/(N+1)^(N+1) (1+r)^(N+1)/r = {glr_cf:.6f}")
CHECK(nref * r > 1, "the window has N r > 1")
CHECK_CLOSE(glr_num, glr_cf, 1e-7, "GLR: numerical maxima = closed form")
CHECK_CLOSE(math.exp(o0.x[0]), (x + zsum) / (nref + 1), 1e-6, "H0 MLE of the noise power")
CHECK_CLOSE(math.exp(o1.x[0]), zsum / nref, 1e-6, "H1 MLE of the noise power")
rr = np.linspace(1.0 / nref, 2.0, 2001)
g = (nref + 1) * np.log1p(rr) - np.log(rr)
CHECK(bool(np.all(np.diff(g) > 0)), "ln GLR increases with r above r = 1/N")
CHECK_CLOSE(nref**nref / (nref + 1) ** (nref + 1) * (1 + 1 / nref) ** (nref + 1) * nref, 1.0, 1e-12, "GLR = 1 at r = 1/N")

example("8.19", "Wilks's theorem and where it fails")
c95 = stats.chi2.isf(0.05, 1)
print(f"Wilks: 2 ln GLR ~ chi^2_1 under H0, so 2 ln GLR > {c95:.4f} should have size 0.05")
for n in (50, 1000):
    kk = np.arange(n + 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ll = np.where(kk > 0, kk * np.log(kk / (n * 0.5)), 0.0) + np.where(kk < n, (n - kk) * np.log((n - kk) / (n * 0.5)), 0.0)
    ex = float(stats.binom.pmf(kk[2 * ll > c95], n, 0.5).sum())
    print(f"  qubit, H0: p = 1/2, {n:4d} shots: exact size {ex:.4f}")
    CHECK(abs(ex - 0.05) < 0.016, "qubit size near 0.05")


def two_ln_glr(rv, nn):
    return 2 * (nn * math.log(nn) - (nn + 1) * math.log(nn + 1) + (nn + 1) * math.log1p(rv) - math.log(rv))


print("  CFAR window, H0: S = 0 (one cell under test):")
for nn in (4, 16, 64):
    rc = optimize.brentq(lambda v: two_ln_glr(v, nn) - c95, 1.0 / nn, 1e6, xtol=1e-15)
    ex = (1 + rc) ** -nn
    print(f"    N = {nn:4d}: P(2 ln GLR = 0) = {1 - (1 + 1 / nn) ** -nn:.4f}, exact size {ex:.4f}")
    if nn == 16:
        ex16, rc16 = ex, rc
uc = optimize.brentq(lambda u: 2 * (u - 1 - math.log(u)) - c95, 1.0, 50.0, xtol=1e-14)
print(f"    N -> infinity: size exp(-u_c) = {math.exp(-uc):.4f}; chi^2_1 says 0.05, a 50:50 chi^2 mixture 0.025")
rng = np.random.default_rng(815)
m = 400_000
xs = rng.exponential(1.0, m)
zs = rng.gamma(16, 1.0, m)
rs = xs / zs
stat = np.where(16 * rs > 1, 2 * (16 * math.log(16) - 17 * math.log(17) + 17 * np.log1p(rs) - np.log(rs)), 0.0)
mc16 = float(np.mean(stat > c95))
print(f"    Monte Carlo, N = 16, {m} windows (seed 815): size {mc16:.4f}")
CHECK_CLOSE(mc16, ex16, mc_tol(ex16, m), "CFAR GLR size: Monte Carlo = exact (3 s.e.)")
ex16_q = integrate.quad(lambda zv: math.exp(-rc16 * zv) * stats.gamma.pdf(zv, 16), 0, 200, epsabs=1e-14)[0]
CHECK_CLOSE(ex16, ex16_q, 1e-10, "size (1 + r_c)^-N = E[exp(-r_c Z)] by quadrature over the gamma law")
CHECK(ex16 < 0.025, "the CFAR GLR is far from chi^2_1 (and from the mixture)")

example("8.20", "CA-CFAR holds its false-alarm rate")
cfar = statkit.CACFAR(16)
alpha6 = cfar.threshold(PFA)
print(f"alpha(1e-6) = 16 (P_fa^(-1/16) - 1) = {alpha6:.4f}  (known noise: ln 1e6 = {t_6:.4f})")
CHECK_CLOSE((1 + alpha6 / 16) ** -16, 1e-6, 1e-18, "(1 + alpha/N)^(-N) = 1e-6")
rng = np.random.default_rng(803)
m = 200000
sigma2 = 10 ** (rng.uniform(-2, 2, m))
cut = sigma2 * rng.exponential(1.0, m)
refs = sigma2[:, None] * rng.exponential(1.0, (m, 16))
alarms = cfar.statistic((cut, refs)) > cfar.threshold(1e-3)
pfa3 = float(np.mean(alarms))
zg = rng.gamma(16, 1.0, 100000)
pfa6 = np.exp(-alpha6 * zg / 16)
fixed = cut > det.threshold(1e-3)
low, high = sigma2 < 0.1, sigma2 > 10
print(f"direct Monte Carlo, {m} cells with noise power spread over 40 dB (seed 803): P_fa = {pfa3:.5f} (design 1e-3)")
print(f"  cells below -10 dB: CA-CFAR {np.mean(alarms[low]):.5f}, fixed threshold ln 1e3 {np.mean(fixed[low]):.5f}")
print(f"  cells above +10 dB: CA-CFAR {np.mean(alarms[high]):.5f}, fixed threshold ln 1e3 {np.mean(fixed[high]):.5f}")
print(f"conditional Monte Carlo E[exp(-alpha Z/N)], 1e5 gamma draws: P_fa = {pfa6.mean():.3e} (design 1e-6)")
CHECK_CLOSE(pfa3, 1e-3, 3 * math.sqrt(1e-3 / m), "CA-CFAR P_fa = 1e-3 whatever the noise power (3 s.e.)")
CHECK_CLOSE(float(pfa6.mean()), 1e-6, 3 * float(pfa6.std()) / math.sqrt(len(pfa6)), "conditional MC P_fa = 1e-6 (3 s.e.)")
CHECK_CLOSE(float(np.mean(alarms[low])), 1e-3, mc_tol(1e-3, int(low.sum())), "CA-CFAR in the quiet cells (3 s.e.)")
CHECK_CLOSE(float(np.mean(alarms[high])), 1e-3, mc_tol(1e-3, int(high.sum())), "CA-CFAR in the loud cells (3 s.e.)")
CHECK(np.mean(fixed[high]) > 0.5 and np.mean(fixed[low]) == 0.0, "the fixed threshold fails at both ends")

example("8.21", "The price of not knowing the noise power")
s_cfar = (PFA ** (-1 / 16) - 1) / (0.9 ** (-1 / 16) - 1) - 1
print(f"Swerling 1, P_d = 0.9, P_fa = 1e-6: known noise {10 * math.log10(s1_req):.2f} dB")
print("     N    alpha      required SNR (dB)   CFAR loss (dB)")
for nn in (8, 16, 32, 64):
    sn = (PFA ** (-1 / nn) - 1) / (0.9 ** (-1 / nn) - 1) - 1
    an = statkit.ca_cfar_alpha(nn, PFA)
    root = optimize.brentq(lambda s: (1 + an / (nn * (1 + s))) ** -nn - 0.9, 1.0, 1e5, xtol=1e-12)
    print(f"    {nn:2d}   {an:8.4f}        {10 * math.log10(sn):6.2f}             {10 * math.log10(sn / s1_req):5.2f}")
    CHECK_CLOSE(root, sn, 1e-8, "required SNR: closed form = root of (1 + alpha/(N(1+S)))^-N = 0.9")
CHECK_CLOSE((1 + alpha6 / (16 * (1 + s_cfar))) ** -16, 0.9, 1e-12, "CA-CFAR P_d = 0.9 at 23.15 dB")
rng = np.random.default_rng(816)
m = 200_000
cut1 = rng.exponential(1 + s_cfar, m)
ref1 = rng.exponential(1.0, (m, 16))
pd_mc = float(np.mean(cfar.statistic((cut1, ref1)) > alpha6))
print(f"Monte Carlo at {10 * math.log10(s_cfar):.2f} dB, N = 16, {m} windows (seed 816): P_d = {pd_mc:.4f}")
CHECK_CLOSE(pd_mc, 0.9, mc_tol(0.9, m), "CA-CFAR P_d by Monte Carlo (3 s.e.)")
CHECK_CLOSE(10 * math.log10(s_cfar / s1_req), 2.01, 0.005 / 2.01, "CFAR loss 2.01 dB")

example("8.22", "One window at a time")
print(f"CACFAR(16).threshold(1e-6) = {cfar.threshold(1e-6):.4f}")
for cutv, lvl in ((30.0, 1.0), (20.0, 1.0), (30.0, 2.0), (60.0, 2.0)):
    win = (cutv, lvl * np.ones(16))
    print(f"  cut {cutv:4.1f}, reference level {lvl:.1f}: statistic {float(cfar.statistic(win)):6.2f}, "
          f"decide -> {cfar.decide(win, 1e-6)}")
    CHECK(cfar.decide(win, 1e-6) == (cutv / lvl > alpha6), "decide = (cut/mean(ref) > alpha)")
CHECK(cfar.decide((30.0, np.ones(16)), 1e-6) and not cfar.decide((20.0, np.ones(16)), 1e-6), "test-sketch windows")
rng = np.random.default_rng(5)
yy = rng.exponential(1.0, (100_000, 17)) * 10 ** rng.uniform(-2, 2, (100_000, 1))
pfa2 = float(np.mean(cfar.statistic((yy[:, 0], yy[:, 1:])) > cfar.threshold(1e-2)))
print(f"100000 windows, noise spread over 40 dB (seed 5): P_fa at design 1e-2 = {pfa2:.5f}")
CHECK_CLOSE(pfa2, 1e-2, 3 * math.sqrt(1e-2 / 100_000), "P_fa 1e-2 over 40 dB (3 s.e.)")
CHECK(all(cfar.decide((30.0 * c, c * np.ones(16)), 1e-6) for c in (1e-3, 1.0, 1e3)), "scale invariance of decide")

# =============================================================================
# 8.4 Significance in physics: Bell tests and looking elsewhere
# =============================================================================

vis, n_t = 0.9, 1000
e_true = vis / math.sqrt(2)
s_true = 4 * e_true


def chsh_run(rng, n):
    pair = rng.integers(0, 4, n)
    prod = np.where(rng.random(n) < (1 + statkit.CHSHTest.SIGNS[pair] * e_true) / 2, 1.0, -1.0)
    return pair, prod


example("8.23", "The naive analysis of a CHSH run")
rng = np.random.default_rng(804)
data = chsh_run(rng, n_t)
s_hat, se_hat = statkit.chsh_estimate(data)
z_naive = (s_hat - 2) / se_hat
pair, prod = data
nk = np.array([(pair == k).sum() for k in range(4)])
ek = np.array([prod[pair == k].mean() for k in range(4)])
print(f"singlet, visibility V = {vis}: each |E| = V/sqrt2 = {e_true:.4f}, S = 2 sqrt2 V = {s_true:.4f}")
print(f"{n_t} trials, settings drawn at random (seed 804)")
for k, nm in enumerate(("(a, b) ", "(a, b')", "(a', b)", "(a',b')")):
    print(f"  {nm}: n = {nk[k]:3d}, E_hat = {ek[k]:+.4f}")
print(f"S_hat = {s_hat:.3f} +- {se_hat:.3f}; naive z = {z_naive:.2f}, Gaussian p = {stats.norm.sf(z_naive):.1e}")
CHECK_CLOSE(s_hat, ek[0] - ek[1] + ek[2] + ek[3], 1e-12, "S_hat = E_ab - E_ab' + E_a'b + E_a'b'")
CHECK_CLOSE(se_hat, math.sqrt(np.sum((1 - ek**2) / nk)), 1e-12, "naive standard error")
CHECK(nk.sum() == n_t, "the four settings share the trials")

example("8.24", "The naive standard error is right")
reps = np.array([statkit.chsh_estimate(chsh_run(rng, n_t))[0] for _ in range(2000)])
se_formula = math.sqrt(16 * (1 - e_true**2) / n_t)
print(f"2000 repeated experiments: mean S_hat = {reps.mean():.3f}, sd = {reps.std():.4f} "
      f"(sqrt(16 (1 - V^2/2)/n) = {se_formula:.4f})")
print(f"fraction of experiments with S_hat > 2: {np.mean(reps > 2):.4f}")
CHECK_CLOSE(float(reps.mean()), s_true, 3 * se_formula / math.sqrt(2000), "mean S_hat = 2 sqrt2 V (3 s.e.)")
CHECK_CLOSE(float(reps.std()), se_formula, 3 * se_formula / math.sqrt(4000) + 0.01 * se_formula, "sd of S_hat (3 s.e. + 1%)")
CHECK_CLOSE(se_formula, 0.0976, 5e-5, "sd formula 0.0976")

example("8.25", "Every local strategy averages at most 2 per trial")
import itertools
vals = []
for aa, aa2, bb, bb2 in itertools.product((1, -1), repeat=4):
    prods = np.array([aa * bb, aa * bb2, aa2 * bb, aa2 * bb2], float)
    ex_x = float(np.mean(4 * statkit.CHSHTest.SIGNS * prods))           # uniform over the four setting pairs
    vals.append(ex_x)
vals = np.array(vals)
print(f"16 deterministic local strategies (A, A', B, B'): E[X] over random settings takes the values "
      f"{sorted(set(vals.tolist()))}, {int(np.sum(vals == 2))} of each")
qx = float(np.mean(4 * statkit.CHSHTest.SIGNS * statkit.CHSHTest.SIGNS * e_true))
print(f"quantum (V = 0.9): E[X] = sum_ij c_ij E_ij = {qx:.4f}")
print("X_k = 4 c_ij A_k B_k lies in [-4, 4]: range 8")
CHECK(bool(np.all(np.abs(vals) == 2)), "every deterministic strategy gives E[X] = +-2")
CHECK_CLOSE(qx, s_true, 1e-14, "quantum E[X] = S = 2 sqrt2 V")

example("8.26", "Hoeffding's test on the same run")
test = statkit.CHSHTest(n_t)
xbar = test.statistic(data)
pv_h = test.p_value(data)
print(f"memory-robust statistic X_bar = {xbar:.3f}; Hoeffding p <= {pv_h:.1e}")
print(f"thresholds 2 + sqrt(32 ln(1/p)/n): p = 1e-3 -> {test.threshold(1e-3):.3f}; 5 sigma (2.87e-7) -> {test.threshold(2.87e-7):.3f}")
print(f"decide(p_fa = 1e-3): {test.decide(data, 1e-3)}; decide(p_fa = 2.87e-7): {test.decide(data, 2.87e-7)}")
print(f"ratio of the Hoeffding to the Gaussian p-value: {pv_h / stats.norm.sf(z_naive):.0f}")
k_max = math.floor(n_t * (1 - test.threshold(1e-3) / 4) / 2)
p_local = stats.binom.cdf(k_max, n_t, 0.25)
print(f"local strategy A = B = +1 (S = 2): exact P(X_bar > {test.threshold(1e-3):.3f}) = {p_local:.1e} <= 1e-3")
CHECK_CLOSE(xbar, float(np.mean(4 * statkit.CHSHTest.SIGNS[data[0]] * data[1])), 1e-14, "X_bar by hand")
CHECK_CLOSE(pv_h, math.exp(-n_t * (xbar - 2) ** 2 / 32), 1e-15, "p = exp(-n t^2/32)")
CHECK_CLOSE(test.threshold(1e-3), 2 + math.sqrt(32 * math.log(1e3) / 1000), 1e-12, "threshold at 1e-3")
CHECK(test.decide(data, 1e-3) and not test.decide(data, 2.87e-7), "rejects at 1e-3, not at 5 sigma")
CHECK(pv_h > 1000 * stats.norm.sf(z_naive), "Hoeffding p-value over 1000 times the Gaussian one")
CHECK(p_local <= 1e-3, "Hoeffding threshold valid for the local strategy (exact binomial)")
CHECK_CLOSE(p_local, binom_tail(n_t - k_max, n_t, 0.75), 1e-12, "same tail counted from the +4 side")

example("8.27", "The price of robustness")
print("trials needed to reject local realism at p = 1e-3 if S = 2 sqrt2 V exactly")
print("    V       S      naive (z = 3.09)   Hoeffding")
z3 = stats.norm.isf(1e-3)
for vv in (0.8, 0.9, 1.0):
    st = 2 * math.sqrt(2) * vv
    nn_naive = math.ceil((z3 * math.sqrt(16 * (1 - vv * vv / 2)) / (st - 2)) ** 2)
    nn_h = math.ceil(32 * math.log(1e3) / (st - 2) ** 2)
    print(f"   {vv:.1f}   {st:.4f}      {nn_naive:5d}            {nn_h:5d}")
    CHECK(math.exp(-nn_h * (st - 2) ** 2 / 32) <= 1e-3 < math.exp(-(nn_h - 1) * (st - 2) ** 2 / 32), "Hoeffding n is minimal")
    CHECK((st - 2) / math.sqrt(16 * (1 - vv * vv / 2) / nn_naive) >= z3 > (st - 2) / math.sqrt(16 * (1 - vv * vv / 2) / (nn_naive - 1)),
          "naive n is minimal")

example("8.28", "Many cells, one threshold")
m_cells = 32000
p_any = statkit.look_elsewhere(PFA, m_cells)
print(f"32 Doppler x 1000 range cells = {m_cells} tests per dwell, P_fa = 1e-6 per cell")
print(f"P(at least one false alarm per dwell) = 1 - (1 - P_fa)^m = {p_any:.4f}; Poisson 1 - exp(-m P_fa) = {-math.expm1(-m_cells * PFA):.4f}; "
      f"Bonferroni m P_fa = {m_cells * PFA:.4f}")
rng = np.random.default_rng(808)
dwells = 2000
hit = np.zeros(dwells, bool)
for i in range(0, dwells, 200):
    hit[i:i + 200] = (rng.exponential(1.0, (200, m_cells)) > det.threshold(PFA)).any(axis=1)
print(f"simulation of {dwells} noise-only dwells (seed 808): {hit.mean():.4f}")
CHECK_CLOSE(p_any, -math.expm1(-m_cells * PFA), 1e-6, "1 - (1 - p)^m vs Poisson (to O(p))")
CHECK_CLOSE(p_any, 1 - (1 - PFA) ** m_cells, 1e-10, "look_elsewhere = 1 - (1 - p)^m")
CHECK_CLOSE(float(hit.mean()), p_any, mc_tol(p_any, dwells), "simulated dwells (3 s.e.)")

example("8.29", "Local and global significance")
p5 = stats.norm.sf(5)
print(f"a local 5-sigma excess, p = {p5:.3e}")
print("        m      global p     Bonferroni m p   global sigma")
for mm in (1, 100, 1000, 32000, 1_000_000):
    gg = statkit.look_elsewhere(p5, mm)
    print(f"  {mm:8d}    {gg:.4e}      {min(mm * p5, 1.0):.4e}       {stats.norm.isf(gg):.2f}")
    CHECK(gg <= mm * p5, "Bonferroni bounds the global p from above")
g5 = statkit.look_elsewhere(p5, m_cells)
print(f"over the 32000-cell map: global p = {g5:.4f} = {stats.norm.isf(g5):.2f} sigma")
CHECK_CLOSE(g5, 1 - (1 - p5) ** m_cells, 1e-9, "global p = 1 - (1 - p)^m")
CHECK_CLOSE(stats.norm.isf(g5), 2.36, 0.005, "2.36 sigma")

# =============================================================================
# Exercise answers
# =============================================================================
print("\n--- Exercise answers")
# 8.1
a30, b30 = binom_tail(30, 50, 0.5), binom_tail(30, 50, 0.7)
print(f"8.1  k >= 30: size {a30:.4f}, power {b30:.4f}")
CHECK_CLOSE(a30, 0.1013, 5e-5, "Ex 8.1 size")
CHECK_CLOSE(b30, 0.9522, 5e-5, "Ex 8.1 power")
# 8.2
t4 = det.threshold(1e-4)
t4low = t4 * 10 ** (-0.1)
print(f"8.2  T(1e-4) = {t4:.4f}; 1 dB low: T = {t4low:.4f}, P_fa = {math.exp(-t4low):.3e}")
CHECK_CLOSE(t4, 4 * math.log(10), 1e-12, "Ex 8.2 threshold")
CHECK_CLOSE(math.exp(-t4low), 1e-4 ** (10 ** -0.1), 1e-15, "Ex 8.2 P_fa = P_fa^(10^-0.1)")
# 8.4
pa, pb = float(statkit.Poisson(2.0).sf(5)), float(statkit.Poisson(6.0).sf(5))
print(f"8.4  Poisson counts, k >= 6: size P(Poisson(2) >= 6) = {pa:.4f}, power P(Poisson(6) >= 6) = {pb:.4f}")
CHECK_CLOSE(pa, 1 - sum(math.exp(-2) * 2**j / math.factorial(j) for j in range(6)), 1e-12, "Ex 8.4 size")
CHECK_CLOSE(pb, 1 - sum(math.exp(-6) * 6**j / math.factorial(j) for j in range(6)), 1e-12, "Ex 8.4 power")
# 8.5
c01 = next(c for c in range(51) if binom_tail(c, 50, 0.5) <= 0.01)
g01 = (0.01 - binom_tail(c01, 50, 0.5)) / binom_pmf(c01 - 1, 50, 0.5)
pw01 = binom_tail(c01, 50, 0.7) + g01 * binom_pmf(c01 - 1, 50, 0.7)
print(f"8.5  size 0.01: reject if k >= {c01}, randomize at k = {c01 - 1} with gamma = {g01:.4f}; power {pw01:.4f}")
CHECK_CLOSE(binom_tail(c01, 50, 0.5) + g01 * binom_pmf(c01 - 1, 50, 0.5), 0.01, 1e-14, "Ex 8.5 size")
# 8.7 (THEORY ex 2)
d = stats.norm.isf(1e-6) + stats.norm.isf(0.1)
snr_coh = 10 * math.log10(d * d / 2)
print(f"8.7  known phase: d = Q^-1(1e-6) + Q^-1(0.1) = {d:.4f}, SNR = d^2/2 = {snr_coh:.2f} dB; "
      f"unknown phase costs {snr_req - snr_coh:.2f} dB")
CHECK_CLOSE(stats.norm.sf(stats.norm.isf(1e-6) - math.sqrt(2 * 10 ** (snr_coh / 10))), 0.9, 1e-12, "Ex 8.7 P_d")
# 8.8
s3 = statkit.required_snr_db(0.9, PFA, case=3)
print(f"8.8  Swerling 3: {s3:.2f} dB for P_d = 0.9; loss {s3 - snr_req:.2f} dB (Swerling 1: {10 * math.log10(s1_req) - snr_req:.2f} dB)")
CHECK_CLOSE(statkit.Swerling(3, 10 ** (s3 / 10)).detection_probability(PFA), 0.9, 1e-9, "Ex 8.8")
h3 = 10 ** (s3 / 10) / 2
CHECK_CLOSE(math.exp(-t_6 / (1 + h3)) * (1 + t_6 * h3 / (1 + h3) ** 2), 0.9, 1e-9, "Ex 8.8 closed form")
# 8.11
print(f"8.11 p-value of |z|^2 = 20: {math.exp(-20):.3e}; of k = 35 of 50: {binom_tail(35, 50, 0.5):.4f}")
CHECK_CLOSE(binom_tail(35, 50, 0.5), 0.0033, 5e-5, "Ex 8.11")
# 8.13
pm0 = stats.binom.pmf(np.arange(51), 50, 0.5)
pm1 = stats.binom.pmf(np.arange(51), 50, 0.7)
cdf0 = np.cumsum(pm0)
auc_q = float(np.sum(pm1[1:] * cdf0[:-1]) + 0.5 * np.sum(pm1 * pm0))
rng = np.random.default_rng(817)
kq0, kq1 = rng.binomial(50, 0.5, 400_000), rng.binomial(50, 0.7, 400_000)
auc_mc = float(np.mean(kq1 > kq0) + 0.5 * np.mean(kq1 == kq0))
print(f"8.13 qubit test AUC = P(K1 > K0) + P(K1 = K0)/2 = {auc_q:.4f} (Monte Carlo {auc_mc:.4f})")
CHECK_CLOSE(auc_mc, auc_q, mc_tol(auc_q, 400_000), "Ex 8.13 AUC")
# 8.14 (THEORY ex 4)
post4 = statkit.bayes_posterior(1e-5, 0.9, PFA)
print(f"8.14 prior 1e-5 per cell: P(target | alarm) = {post4:.4f}")
CHECK_CLOSE(post4, 0.9 / (0.9 + 0.1 * (1 - 1e-5)), 1e-12, "Ex 8.14")
# 8.15
pd2, pf2 = 0.9**2, PFA**2
post15 = statkit.bayes_posterior(1e-6, pd2, pf2)
print(f"8.15 two independent looks: P_d = {pd2:.2f}, P_fa = {pf2:.0e}; prior 1e-6: P(target | two alarms) = {post15:.7f}")
CHECK_CLOSE(post15, 0.81 / (0.81 + 1e-6 * (1 - 1e-6)), 1e-12, "Ex 8.15")
# 8.17
pf17 = math.exp(-t_6 / 10 ** 0.1)
print(f"8.17 noise 1 dB high under a fixed 1e-6 threshold: P_fa = {pf17:.3e} ({pf17 / PFA:.1f} times the design)")
CHECK_CLOSE(pf17, PFA ** (10 ** -0.1), 1e-15, "Ex 8.17")
# 8.18
a32 = statkit.ca_cfar_alpha(32, PFA)
s32 = (PFA ** (-1 / 32) - 1) / (0.9 ** (-1 / 32) - 1) - 1
print(f"8.18 N = 32: alpha = {a32:.3f}; Swerling 1 needs {10 * math.log10(s32):.2f} dB, CFAR loss {10 * math.log10(s32 / s1_req):.2f} dB")
CHECK_CLOSE((1 + a32 / 32) ** -32, PFA, 1e-17, "Ex 8.18 alpha")
# 8.19
pf19 = (1 + alpha6 / 32) ** -16
print(f"8.19 reference cells 3 dB quieter than the cut (clutter edge): P_fa = (1 + alpha/(2N))^-N = {pf19:.3e}")
rng = np.random.default_rng(818)
zz = rng.gamma(16, 0.5, 200_000)
cm = np.exp(-alpha6 * zz / 16)
CHECK_CLOSE(float(cm.mean()), pf19, 3 * float(cm.std()) / math.sqrt(len(cm)), "Ex 8.19 conditional MC")
# 8.21
print(f"8.21 S > 2 needs V > 1/sqrt2 = {1 / math.sqrt(2):.4f}")
# 8.22 (THEORY ex 3)
n_need = math.ceil(32 * math.log(1 / 2.87e-7) / (s_true - 2) ** 2)
n_naive = math.ceil((5 * math.sqrt(16 * (1 - e_true**2)) / (s_true - 2)) ** 2)
print(f"8.22 trials for a Hoeffding p <= 2.87e-7 at S = {s_true:.3f}: n >= {n_need}; naive z reaches 5 at n = {n_naive}")
CHECK(math.exp(-n_need * (s_true - 2) ** 2 / 32) <= 2.87e-7 < math.exp(-(n_need - 1) * (s_true - 2) ** 2 / 32), "Ex 8.22 Hoeffding")
CHECK((s_true - 2) / math.sqrt(16 * (1 - e_true**2) / (n_naive - 1)) < 5 <= (s_true - 2) / math.sqrt(16 * (1 - e_true**2) / n_naive),
      "Ex 8.22 naive")
# 8.23
thr5 = test.threshold(2.87e-7)
k5 = math.floor(n_t * (1 - thr5 / 4) / 2)
p23 = stats.binom.cdf(k5, n_t, 0.25)
print(f"8.23 local strategy A = B = +1: X_bar > {thr5:.3f} needs K <= {k5}; exact P = {p23:.1e} (Hoeffding allows 2.87e-7)")
CHECK(p23 < 2.87e-7, "Ex 8.23")
CHECK_CLOSE(p23, binom_tail(n_t - k5, n_t, 0.75), 1e-15, "Ex 8.23 two ways")
# 8.24 (THEORY ex 5)
p_cell = -math.expm1(math.log1p(-0.01) / m_cells)
print(f"8.24 P(any false alarm per dwell) = 0.01 over 32000 cells: P_fa = {p_cell:.3e}, threshold "
      f"{-math.log(p_cell):.2f} (+{10 * math.log10(-math.log(p_cell) / t_6):.2f} dB over ln 1e6)")
CHECK_CLOSE(statkit.look_elsewhere(p_cell, m_cells), 0.01, 1e-12, "Ex 8.24")
# 8.25
rate = m_cells * 10 * PFA * 3600
g3 = statkit.look_elsewhere(stats.norm.sf(3), m_cells)
print(f"8.25 10 dwells/s at P_fa = 1e-6: {rate:.0f} false alarms per hour; local 3-sigma cells expected per map: "
      f"{m_cells * stats.norm.sf(3):.1f} (local p = {stats.norm.sf(3):.3e}), global p of the best = {g3:.6f}")
CHECK_CLOSE(rate, 1152, 1e-12, "Ex 8.25 rate")

sys.exit(book_finish(8))
