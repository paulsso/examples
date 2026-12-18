"""ch06.py - the worked examples of Chapter 6, Point Estimation and Maximum Likelihood.

Prints the output quoted in book/06-maximum-likelihood.md and checks every
number the chapter states against an independent value: an exact
distribution (chi-square, gamma, binomial, Poisson), a quadrature, a closed
form, a second optimizer, or a seeded Monte Carlo within its standard error.
Seeds 601-608 are THEORY.md's; 610 and above are this chapter's own.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit

from scipy import integrate, optimize, special, stats

SIG2 = 0.5                       # variance of one quadrature of the receiver noise
SIG = 1 / math.sqrt(2)           # Rayleigh scale of the noise envelope


def se_mean(x):
    """Standard error of the mean of the samples x."""
    x = np.asarray(x, float)
    return float(x.std(ddof=1) / math.sqrt(len(x)))


def sd_tol(sd, x, k=3.0):
    """k standard errors of a sample standard deviation, from the sample kurtosis."""
    x = np.asarray(x, float)
    kurt = np.mean((x - x.mean()) ** 4) / x.var() ** 2
    return k * sd * math.sqrt((kurt - 1) / (4 * len(x)))


def var_tol(v, x, k=3.0):
    """k standard errors of a sample variance."""
    x = np.asarray(x, float)
    m4 = np.mean((x - x.mean()) ** 4)
    return k * math.sqrt((m4 - x.var() ** 2) / len(x))


def binom_tol(p, n, k=3.0):
    return k * math.sqrt(p * (1 - p) / n)


# =============================================================================
# 6.1 Estimators are random variables
# =============================================================================

n16 = 16
iq = np.random.default_rng(601).normal(0, math.sqrt(SIG2), (100_000, n16))
ss = np.sum((iq - iq.mean(axis=1, keepdims=True)) ** 2, axis=1)


def mse_exact(d, n=n16, s2=SIG2):
    return s2**2 * (2 * (n - 1) / d**2 + ((n - 1) / d - 1) ** 2)


example("6.1", "Three estimates from the same sixteen samples")
print("data set   x_bar      SS/15      SS/16      SS/17     (true sigma^2 = 0.5)")
for j in range(4):
    x = iq[j]
    print(f"   {j + 1}     {x.mean():+.5f}   {ss[j] / 15:.5f}    {ss[j] / 16:.5f}    {ss[j] / 17:.5f}")
    CHECK_CLOSE(ss[j] / 15, np.var(x, ddof=1), 1e-12, "SS/15 = np.var(ddof=1)")
    CHECK_CLOSE(ss[j] / 16, np.var(x), 1e-12, "SS/16 = np.var(ddof=0)")
    CHECK(ss[j] / 17 < ss[j] / 16 < ss[j] / 15, "divisor order")
print(f"spread of SS/15 over the 100000 data sets: sd {np.std(ss / 15, ddof=1):.4f}"
      f" (exact sigma^2 sqrt(2/(n-1)) = {SIG2 * math.sqrt(2 / 15):.4f})")
CHECK_CLOSE(np.std(ss / 15, ddof=1), SIG2 * math.sqrt(2 / 15), sd_tol(SIG2 * math.sqrt(2 / 15), ss / 15),
            "sd of s^2 vs chi^2_15 result")

example("6.2", "Mean squared error = variance + bias squared, divisor 16")
est = ss / 16
mc_var, mc_bias = est.var(), est.mean() - SIG2
mc_mse = np.mean((est - SIG2) ** 2)
ex_var, ex_bias = 2 * SIG2**2 * 15 / 16**2, SIG2 * (15 / 16 - 1)
print(f"Monte Carlo (1e5 data sets): variance {mc_var:.6f}  bias {mc_bias:+.6f}  bias^2 {mc_bias ** 2:.6f}"
      f"  MSE {mc_mse:.6f}")
print(f"exact (chi^2_15):            variance {ex_var:.6f}  bias {ex_bias:+.6f}  bias^2 {ex_bias ** 2:.6f}"
      f"  MSE {ex_var + ex_bias ** 2:.6f}")
CHECK_CLOSE(mc_var + mc_bias**2, mc_mse, 1e-12, "MSE = Var + bias^2 holds exactly for the sample moments")
CHECK_CLOSE(mc_var, ex_var, var_tol(ex_var, est), "variance vs 2 sigma^4 (n-1)/d^2")
CHECK_CLOSE(mc_bias, ex_bias, 3 * se_mean(est), "bias vs -sigma^2/n")
CHECK_CLOSE(ex_var + ex_bias**2, mse_exact(16), 1e-15, "exact split adds to the MSE formula")

example("6.3", "Which divisor? The MSE of SS/d for d = n - 1, n, n + 1")
print("divisor   bias (exact)   MSE (exact)   MSE (Monte Carlo, 1e5 data sets)")
for d in (15, 16, 17):
    err2 = (ss / d - SIG2) ** 2
    bias = SIG2 * (15 / d - 1)
    print(f"  {d}       {bias:+.5f}      {mse_exact(d):.6f}      {err2.mean():.6f}")
    CHECK_CLOSE(err2.mean(), mse_exact(d), 3 * se_mean(err2), f"divisor {d}: MC MSE vs closed form")
CHECK_CLOSE(mse_exact(17), 2 * SIG2**2 / 17, 1e-15, "MSE(n+1) = 2 sigma^4/(n+1)")
CHECK_CLOSE(mse_exact(15), 2 * SIG2**2 / 15, 1e-15, "MSE(n-1) = 2 sigma^4/(n-1)")
dd = np.linspace(10, 30, 20001)
d_best = float(dd[np.argmin(mse_exact(dd))])
print(f"minimum of MSE(d) on a fine grid: d = {d_best:.3f}")
CHECK_CLOSE(d_best, 17.0, 1e-3, "grid minimum at n + 1")

example("6.4", "The divisor-n estimator is consistent")
print("   n     bias      sd       P(|err| > 0.1): exact   Monte Carlo (2000 data sets)")
rng = np.random.default_rng(610)
for n in (16, 64, 256, 1024):
    x = rng.normal(0, math.sqrt(SIG2), (2000, n))
    est_n = x.var(axis=1)
    lo, hi = (SIG2 - 0.1) * n / SIG2, (SIG2 + 0.1) * n / SIG2
    p_ex = float(stats.chi2.cdf(lo, n - 1) + stats.chi2.sf(hi, n - 1))
    p_mc = float(np.mean(np.abs(est_n - SIG2) > 0.1))
    sd_ex = SIG2 * math.sqrt(2 * (n - 1)) / n
    print(f"{n:5d}   {-SIG2 / n:+.5f}   {sd_ex:.5f}        {p_ex:.4f}             {p_mc:.4f}")
    CHECK_CLOSE(p_mc, p_ex, binom_tol(max(p_ex, 1e-3), 2000) + 1e-9, f"n = {n}: P(|err| > 0.1)")
    CHECK_CLOSE(np.std(est_n, ddof=1), sd_ex, sd_tol(sd_ex, est_n), f"n = {n}: sd vs sigma^2 sqrt(2(n-1))/n")

example("6.5", "An unbiased estimator nobody should use: (-1)^X for exp(-2 lambda)")
lam = 1.0
kk = np.arange(0, 80)
pmf = stats.poisson.pmf(kk, lam)
target = math.exp(-2 * lam)
alt = (-1.0) ** kk
mle = np.exp(-2.0 * kk)
e_alt, e_mle = float(pmf @ alt), float(pmf @ mle)
mse_alt, mse_mle = float(pmf @ (alt - target) ** 2), float(pmf @ (mle - target) ** 2)
print(f"lambda = 1: target exp(-2) = {target:.6f}")
print(f"(-1)^X : mean {e_alt:.6f}  MSE {mse_alt:.6f}  values only +1 and -1")
print(f"exp(-2X): mean {e_mle:.6f}  MSE {mse_mle:.6f}  values in (0, 1]")
CHECK_CLOSE(e_alt, target, 1e-14, "E(-1)^X = exp(-2 lambda)")
CHECK_CLOSE(mse_alt, 1 - math.exp(-4 * lam), 1e-14, "Var (-1)^X = 1 - exp(-4 lambda)")
CHECK_CLOSE(e_mle, math.exp(lam * (math.exp(-2) - 1)), 1e-14, "E exp(-2X) = exp(lambda(e^-2 - 1))")
mse_mle_cf = (math.exp(lam * (math.exp(-4) - 1)) - 2 * target * math.exp(lam * (math.exp(-2) - 1)) + target**2)
CHECK_CLOSE(mse_mle, mse_mle_cf, 1e-14, "MSE of exp(-2X) from the generating function")
print(f"ratio of MSEs: {mse_alt / mse_mle:.2f}")

# =============================================================================
# 6.2 Sufficiency and Rao-Blackwell
# =============================================================================

example("6.6", "Given the count, the order of the shots carries no information")
seq = np.array([1, 1, 0, 1, 1, 1, 0, 1, 0, 1])
k7 = int(seq.sum())
print(f"sequence {''.join(str(v) for v in seq)}  (k = {k7} up out of 10)")
for p in (0.75, 0.5, 0.9):
    p_seq = p**k7 * (1 - p) ** (10 - k7)
    p_k = stats.binom.pmf(k7, 10, p)
    print(f"  p = {p:.2f}: P(sequence) = {p_seq:.6e}  P(k = 7) = {p_k:.6f}  P(sequence | k) = {p_seq / p_k:.6f}")
    CHECK_CLOSE(p_seq / p_k, 1 / math.comb(10, 7), 1e-14, f"P(seq | k) = 1/C(10,7) at p = {p}")
print(f"1/C(10, 7) = 1/{math.comb(10, 7)} = {1 / math.comb(10, 7):.6f}")

example("6.7", "Two Rayleigh data sets with the same sum of squares")
rng = np.random.default_rng(612)
a1 = statkit.Rayleigh(SIG).sample(rng, 100)
a2 = statkit.Rayleigh(SIG).sample(rng, 100)
a2 = a2 * math.sqrt(np.sum(a1**2) / np.sum(a2**2))


def ll_rayleigh(a, s):
    return float(np.sum(statkit.Rayleigh(s).logpdf(a)))


grid = np.array([0.55, 0.65, 0.7071, 0.75, 0.85])
diff = np.array([ll_rayleigh(a1, s) - ll_rayleigh(a2, s) for s in grid])
print(f"sum a^2: {np.sum(a1 ** 2):.6f} and {np.sum(a2 ** 2):.6f};  sum ln a: {np.sum(np.log(a1)):.4f} and"
      f" {np.sum(np.log(a2)):.4f}")
print("sigma      l1(sigma)     l2(sigma)     l1 - l2")
for s, dl in zip(grid, diff):
    print(f"{s:.4f}   {ll_rayleigh(a1, s):10.4f}   {ll_rayleigh(a2, s):10.4f}   {dl:.6f}")
CHECK(np.ptp(diff) < 1e-9, "l1 - l2 is the same at every sigma")
CHECK_CLOSE(diff[0], np.sum(np.log(a1)) - np.sum(np.log(a2)), 1e-9, "the constant is sum ln a1 - sum ln a2 (the h(x) factor)")
m1, m2 = statkit.RayleighMLE().fit(a1), statkit.RayleighMLE().fit(a2)
print(f"MLE of sigma: {m1:.6f} and {m2:.6f}")
CHECK_CLOSE(m1, m2, 1e-14, "same sufficient statistic, same MLE")

example("6.8", "Rao-Blackwellizing one shot")
p_up = 0.75
rng = np.random.default_rng(614)
shots = rng.random((20_000, 1000)) < p_up
x1 = shots[:, 0].astype(float)
kz = shots.sum(axis=1)
rb = kz / 1000
print(f"p = {p_up}, N = 1000, 20000 experiments")
print(f"first shot X1:      mean {x1.mean():.4f}  variance {x1.var(ddof=1):.6f}  (exact p(1-p) = {p_up * (1 - p_up):.6f})")
print(f"E[X1 | k] = k/N:    mean {rb.mean():.4f}  variance {rb.var(ddof=1):.8f}  (exact p(1-p)/N = {p_up * (1 - p_up) / 1000:.8f})")
sel = kz == 750
print(f"experiments with k = 750: {sel.sum()}, fraction with X1 = 1: {x1[sel].mean():.4f}")
CHECK_CLOSE(x1.mean(), p_up, binom_tol(p_up, 20_000), "X1 unbiased")
CHECK_CLOSE(rb.mean(), p_up, 3 * math.sqrt(p_up * (1 - p_up) / 1000 / 20_000), "k/N unbiased")
CHECK_CLOSE(x1.var(ddof=1), p_up * (1 - p_up), var_tol(0.1875, x1), "Var X1")
CHECK_CLOSE(rb.var(ddof=1), p_up * (1 - p_up) / 1000, var_tol(1.875e-4, rb), "Var k/N")
CHECK_CLOSE(x1[sel].mean(), 0.75, binom_tol(0.75, int(sel.sum())), "P(X1 = 1 | k = 750) = 750/1000")

T_TAIL, N_TAIL = 3.0, 16
P_TAIL = math.exp(-T_TAIL)
g16 = stats.gamma(N_TAIL)


def quad_s(f, lo=0.0):
    return integrate.quad(lambda s: f(s) * g16.pdf(s), lo, np.inf, limit=200)[0]


e_umvue = quad_s(lambda s: (1 - T_TAIL / s) ** (N_TAIL - 1), T_TAIL)
v_umvue = quad_s(lambda s: (1 - T_TAIL / s) ** (2 * N_TAIL - 2), T_TAIL) - P_TAIL**2
e_plug = quad_s(lambda s: math.exp(-T_TAIL * N_TAIL / s))
m2_plug = quad_s(lambda s: math.exp(-2 * T_TAIL * N_TAIL / s))
v_frac = P_TAIL * (1 - P_TAIL) / N_TAIL

example("6.9", "Three estimators of a tail probability from 16 exponential cells")
cells = np.random.default_rng(615).exponential(1.0, (200_000, N_TAIL))
s_tot = cells.sum(axis=1)
frac = np.mean(cells > T_TAIL, axis=1)
umv = np.where(s_tot > T_TAIL, (1 - T_TAIL / np.maximum(s_tot, T_TAIL)) ** (N_TAIL - 1), 0.0)
plug = np.exp(-T_TAIL * N_TAIL / s_tot)
print(f"p = P(X > 3) = e^-3 = {P_TAIL:.6f}")
print("estimator                   mean (exact)   variance (exact)   Monte Carlo mean   variance   (2e5 data sets)")
print(f"fraction above 3            {P_TAIL:.6f}       {v_frac:.6f}           {frac.mean():.6f}       {frac.var(ddof=1):.6f}")
print(f"Rao-Blackwell (1 - 3/S)^15  {e_umvue:.6f}       {v_umvue:.6f}           {umv.mean():.6f}       {umv.var(ddof=1):.6f}")
print(f"plug-in MLE exp(-3/x_bar)   {e_plug:.6f}       {m2_plug - e_plug ** 2:.6f}           {plug.mean():.6f}       {plug.var(ddof=1):.6f}")
CHECK_CLOSE(e_umvue, P_TAIL, 1e-10, "UMVUE unbiased (quadrature over S ~ Gamma(16))")
CHECK_CLOSE(frac.mean(), P_TAIL, 3 * se_mean(frac), "fraction unbiased (MC)")
CHECK_CLOSE(umv.mean(), P_TAIL, 3 * se_mean(umv), "UMVUE unbiased (MC)")
CHECK_CLOSE(plug.mean(), e_plug, 3 * se_mean(plug), "plug-in mean (MC vs quadrature)")
CHECK_CLOSE(frac.var(ddof=1), v_frac, var_tol(v_frac, frac), "fraction variance p(1-p)/n")
CHECK_CLOSE(umv.var(ddof=1), v_umvue, var_tol(v_umvue, umv), "UMVUE variance")
CHECK_CLOSE(plug.var(ddof=1), m2_plug - e_plug**2, var_tol(m2_plug - e_plug**2, plug), "plug-in variance")
CHECK(v_umvue < v_frac, "UMVUE variance below the fraction's")
print(f"variance ratio fraction/Rao-Blackwell: {v_frac / v_umvue:.2f}")

example("6.10", "The biased plug-in has the smaller mean squared error")
mse_plug = m2_plug - 2 * P_TAIL * e_plug + P_TAIL**2
mc_mse_plug = float(np.mean((plug - P_TAIL) ** 2))
mc_mse_umv = float(np.mean((umv - P_TAIL) ** 2))
print(f"MSE: fraction {v_frac:.6f}, Rao-Blackwell {v_umvue:.6f}, plug-in {mse_plug:.6f}"
      f" (bias^2 {(e_plug - P_TAIL) ** 2:.2e})")
print(f"Monte Carlo MSE: Rao-Blackwell {mc_mse_umv:.6f}, plug-in {mc_mse_plug:.6f}")
CHECK_CLOSE(mc_mse_plug, mse_plug, 3 * se_mean((plug - P_TAIL) ** 2), "plug-in MSE (MC vs quadrature)")
d_mse = (umv - P_TAIL) ** 2 - (plug - P_TAIL) ** 2
CHECK(d_mse.mean() > 3 * se_mean(d_mse), "plug-in beats the UMVUE on the same data (paired, 3 s.e.)")
CHECK(mse_plug < v_umvue, "plug-in MSE below the UMVUE variance (quadrature)")

# =============================================================================
# 6.3 Moments and likelihood
# =============================================================================

a602 = np.random.default_rng(602).rayleigh(SIG, (20_000, 100))

example("6.11", "Matching the first and the second moment of one envelope data set")
a = a602[0]
s_m1 = float(np.mean(a) * math.sqrt(2 / math.pi))
s_m2 = float(math.sqrt(np.mean(a**2) / 2))
print(f"100 envelopes: mean a = {a.mean():.5f}, mean a^2 = {np.mean(a ** 2):.5f}")
print(f"first moment  E a = sigma sqrt(pi/2):  sigma_hat = {s_m1:.5f}   (RayleighMoM {float(statkit.RayleighMoM().fit(a)):.5f})")
print(f"second moment E a^2 = 2 sigma^2:       sigma_hat = {s_m2:.5f}   (RayleighMLE {float(statkit.RayleighMLE().fit(a)):.5f})")
res = optimize.minimize_scalar(lambda s: -ll_rayleigh(a, s), bounds=(0.3, 1.5), method="bounded", options={"xatol": 1e-10})
print(f"numerical maximum of the log-likelihood: sigma = {res.x:.5f}")
CHECK_CLOSE(s_m1, statkit.RayleighMoM().fit(a), 1e-14, "MoM by hand = RayleighMoM")
CHECK_CLOSE(res.x, s_m2, 1e-7, "MLE (numerical) = second-moment estimator")
CHECK_CLOSE(statkit.RayleighMLE().fit(a), res.x, 1e-7, "RayleighMLE = numerical maximum")

example("6.12", "The delta method for sqrt(m2/2), against the exact chi-square law")
n = 100
var_a2 = 4 * SIG**4                     # Var a^2: a^2 = 2 sigma^2 Exp(1)
hprime = 1 / (4 * SIG)                  # d/dm sqrt(m/2) at m = 2 sigma^2
delta_nvar = hprime**2 * var_a2
kfac = math.exp(special.gammaln(n + 0.5) - special.gammaln(n)) / math.sqrt(n)
exact_nvar = n * SIG**2 * (1 - kfac**2)
print(f"delta method: n Var = (1/(4 sigma))^2 x 4 sigma^4 = sigma^2/4 = {delta_nvar:.5f}")
print(f"exact at n = 100 (chi^2 with 200 d.o.f.): n Var = {exact_nvar:.5f}")
mle602 = statkit.RayleighMLE().fit(a602)
print(f"Monte Carlo, 20000 data sets: n Var = {n * mle602.var(ddof=1):.5f}")
CHECK_CLOSE(delta_nvar, SIG**2 / 4, 1e-15, "delta method = sigma^2/4")
CHECK_CLOSE(var_a2, float(statkit.Exponential(2 * SIG**2).var()), 1e-15, "Var a^2 = Var of Exp(2 sigma^2)")
num_h = (math.sqrt((1 + 1e-6) / 2) - math.sqrt((1 - 1e-6) / 2)) / 2e-6
CHECK_CLOSE(hprime, num_h, 1e-8, "h'(2 sigma^2) numerically")
CHECK_CLOSE(exact_nvar, delta_nvar, delta_nvar / n, "exact within 1/n of the delta method")
CHECK_CLOSE(n * mle602.var(ddof=1), exact_nvar, n * var_tol(exact_nvar / n, mle602), "MC vs exact")

example("6.13", "The likelihood of the z-axis shots")
k_up607 = np.random.default_rng(607).binomial(1000, (1 + np.array([math.sin(math.pi / 3), 0.0, 0.5])) / 2)
kz7, N = int(k_up607[2]), 1000
p_hat = kz7 / N


def ll_bin(p):
    return kz7 * math.log(p) + (N - kz7) * math.log(1 - p)


print(f"k = {kz7} up out of N = {N} along z; MLE p_hat = k/N = {p_hat:.3f}")
print("   p      l(p) - l(p_hat)   quadratic -(p - p_hat)^2 N/(2 p_hat(1 - p_hat))")
for p in (0.70, 0.73, 0.75, 0.769, 0.79, 0.82):
    quad = -(p - p_hat) ** 2 * N / (2 * p_hat * (1 - p_hat)) + 0.0
    print(f"  {p:.3f}     {ll_bin(p) - ll_bin(p_hat):8.4f}          {quad:8.4f}")
curv = N / (p_hat * (1 - p_hat))
h = 1e-5
num_curv = -(ll_bin(p_hat + h) - 2 * ll_bin(p_hat) + ll_bin(p_hat - h)) / h**2
print(f"curvature -l''(p_hat) = N/(p_hat(1 - p_hat)) = {curv:.1f}; width 1/sqrt(curvature) = {1 / math.sqrt(curv):.5f}")
res = optimize.minimize_scalar(lambda p: -ll_bin(p), bounds=(0.01, 0.99), method="bounded", options={"xatol": 1e-10})
CHECK_CLOSE(res.x, p_hat, 1e-7, "numerical maximum = k/N")
CHECK_CLOSE(num_curv, curv, 1e-4, "curvature: finite difference vs N/(p(1-p))")
CHECK_CLOSE(1 / math.sqrt(curv), math.sqrt(p_hat * (1 - p_hat) / N), 1e-15, "width = binomial standard error")
q75 = -(0.75 - p_hat) ** 2 * N / (2 * p_hat * (1 - p_hat))
CHECK(abs((ll_bin(0.75) - ll_bin(p_hat)) / q75 - 1) < 0.05, "quadratic approximation within 5 % at p = 0.75")
CHECK(abs((ll_bin(0.70) - ll_bin(p_hat)) / (-(0.70 - p_hat) ** 2 * N / (2 * p_hat * (1 - p_hat))) - 1) > 0.1, "and worse than 10 % at p = 0.70")

example("6.14", "Invariance: one envelope data set, three parametrizations")
a = a602[0]
res_s = optimize.minimize_scalar(lambda s: -ll_rayleigh(a, s), bounds=(0.3, 1.5), method="bounded", options={"xatol": 1e-11})
res_v = optimize.minimize_scalar(lambda v: -ll_rayleigh(a, math.sqrt(v)), bounds=(0.1, 2), method="bounded", options={"xatol": 1e-11})
res_p = optimize.minimize_scalar(lambda P: -ll_rayleigh(a, math.sqrt(P / 2)), bounds=(0.2, 4), method="bounded", options={"xatol": 1e-11})
print(f"maximize over sigma:            sigma_hat   = {res_s.x:.6f}")
print(f"maximize over sigma^2:          sigma^2_hat = {res_v.x:.6f}   (sigma_hat^2 = {res_s.x ** 2:.6f})")
print(f"maximize over power 2 sigma^2:  P_hat       = {res_p.x:.6f}   (2 sigma_hat^2 = {2 * res_s.x ** 2:.6f})")
CHECK_CLOSE(res_v.x, res_s.x**2, 1e-7, "invariance: sigma^2")
CHECK_CLOSE(res_p.x, 2 * res_s.x**2, 1e-7, "invariance: power")
CHECK_CLOSE(res_p.x, np.mean(a**2), 1e-7, "power MLE = mean a^2")

example("6.15", "The score of the Rayleigh law: mean zero, variance 4/sigma^2")
ray = statkit.Rayleigh(SIG)
score = lambda r: -2 / SIG + r**2 / SIG**3
d2 = lambda r: 2 / SIG**2 - 3 * r**2 / SIG**4
e_score = integrate.quad(lambda r: score(r) * ray.pdf(r), 0, np.inf)[0]
e_score2 = integrate.quad(lambda r: score(r) ** 2 * ray.pdf(r), 0, np.inf)[0]
e_negd2 = integrate.quad(lambda r: -d2(r) * ray.pdf(r), 0, np.inf)[0]
print(f"sigma = 1/sqrt(2): |E score| < 1e-12: {abs(e_score) < 1e-12}, E score^2 = {e_score2:.6f}, -E d2 ln p = {e_negd2:.6f},"
      f" 4/sigma^2 = {4 / SIG ** 2:.6f}")
CHECK(abs(e_score) < 1e-10, "E score = 0")
CHECK_CLOSE(e_score2, 4 / SIG**2, 1e-8, "E score^2 = 4/sigma^2")
CHECK_CLOSE(e_negd2, 4 / SIG**2, 1e-8, "-E l'' = 4/sigma^2")
CHECK_CLOSE(statkit.RayleighMLE().fisher(SIG, 1), e_score2, 1e-8, "RayleighMLE.fisher(sigma, 1)")
el = lambda s: integrate.quad(lambda r: float(ray.pdf(r)) * (math.log(r) - 2 * math.log(s) - r * r / (2 * s * s)),
                              0, np.inf, limit=200)[0]
print("expected log-likelihood per envelope E ln p(a | s):")
for s in (0.6, 0.65, SIG, 0.75, 0.8):
    gap = el(s) - el(SIG)
    gap = 0.0 if abs(gap) < 5e-7 else gap
    print(f"  s = {s:.4f}: {el(s):.6f}   (minus the K-L divergence from the truth: {gap:+.6f})")
best = optimize.minimize_scalar(lambda s: -el(s), bounds=(0.5, 1.0), method="bounded", options={"xatol": 1e-8})
CHECK_CLOSE(best.x, SIG, 1e-6, "expected log-likelihood peaks at the true sigma")
kl = lambda s: 2 * math.log(s / SIG) + SIG**2 / s**2 - 1
CHECK_CLOSE(el(SIG) - el(0.6), kl(0.6), 1e-9, "gap = KL divergence (closed form)")

example("6.16", "Rayleigh envelopes: method of moments against maximum likelihood, n = 100")
mom602 = statkit.RayleighMoM().fit(a602)
v_mle = SIG**2 * (1 - kfac**2)
v_mom = SIG**2 * (4 / math.pi - 1) / n
print(f"20000 data sets of 100 envelopes (seed 602)")
print(f"n Var: MLE {n * mle602.var(ddof=1):.5f} (exact {n * v_mle:.5f}, CRB sigma^2/4 = {SIG ** 2 / 4:.5f}),"
      f" MoM {n * mom602.var(ddof=1):.5f} (exact {n * v_mom:.5f})")
print(f"bias:  MLE {mle602.mean() - SIG:+.5f} (exact {SIG * (kfac - 1):+.5f}), MoM {mom602.mean() - SIG:+.5f} (exact 0)")
eff = 1 / (4 * (4 / math.pi - 1))
print(f"asymptotic efficiency of MoM: 1/(4(4/pi - 1)) = {eff:.4f}")
CHECK_CLOSE(n * mle602.var(ddof=1), n * v_mle, n * var_tol(v_mle, mle602), "MLE variance vs exact")
CHECK_CLOSE(n * mom602.var(ddof=1), n * v_mom, n * var_tol(v_mom, mom602), "MoM variance vs exact")
CHECK_CLOSE(mle602.mean() - SIG, SIG * (kfac - 1), 3 * se_mean(mle602), "MLE bias vs exact")
CHECK_CLOSE(mom602.mean() - SIG, 0.0, 3 * se_mean(mom602), "MoM unbiased")
CHECK(n * v_mle < SIG**2 / 4, "exact MLE variance below sigma^2/(4n)")
CHECK_CLOSE(SIG**2 * (4 / math.pi - 1), (2 / math.pi) * statkit.Rayleigh(SIG).var(), 1e-15, "MoM n Var = (2/pi) Var a")
r_corr = float(np.corrcoef(mle602, mom602)[0, 1])
print(f"correlation of the two estimates over the data sets: {r_corr:.4f} (asymptotic sqrt(efficiency) = {math.sqrt(eff):.4f})")
CHECK_CLOSE(r_corr, math.sqrt(eff), 0.01, "corr -> sqrt(efficiency) for an efficient estimator")

example("6.17", "What the moment estimator's lost 8.5 % costs in envelopes")
v_m = lambda m: SIG**2 * (4 / math.pi - 1) / m
need = next(m for m in range(100, 200) if v_m(m) <= v_mle)
print(f"MLE at n = 100: Var = {v_mle:.7f}; MoM at n = 109: {v_m(109):.7f}, at n = 110: {v_m(110):.7f}")
print(f"MoM needs {need} envelopes to match the MLE's 100 (n/efficiency = {100 / eff:.1f})")
CHECK(need == 110, "110 envelopes")
CHECK(v_m(109) > v_mle >= v_m(110), "109 not enough, 110 enough")

# =============================================================================
# 6.4 Clutter and qubits
# =============================================================================

C0, NW, REPS = 1.5, 500, 400
B0 = 1 / math.sqrt(special.gamma(1 + 2 / C0))
w603 = B0 * np.random.default_rng(603).weibull(C0, (REPS, NW))

example("6.18", "Fitting one Weibull data set of 500 cells")
xw = w603[0]
c_ml, b_ml = statkit.WeibullMLE().fit(xw)
c_mm, b_mm = statkit.WeibullMoM().fit(xw)
c_sp, _, b_sp = stats.weibull_min.fit(xw, floc=0)
lx = np.log(xw)
prof = lambda c: (xw**c @ lx) / np.sum(xw**c) - 1 / c - lx.mean()
print(f"true (c, b) = (1.5, {B0:.4f})")
print(f"MLE (WeibullMLE):            c = {c_ml:.4f}, b = {b_ml:.4f}")
print(f"MLE (scipy weibull_min.fit): c = {c_sp:.4f}, b = {b_sp:.4f}")
print(f"MoM (WeibullMoM):            c = {c_mm:.4f}, b = {b_mm:.4f}")
print("profile equation g(c) = sum x^c ln x/sum x^c - 1/c - mean ln x:")
print("  " + "  ".join(f"g({c:.1f}) = {prof(c):+.4f}" for c in (1.0, 1.3, 1.6, 2.0)))
CHECK(abs(prof(c_ml)) < 1e-10, "profile equation is zero at the MLE")
CHECK_CLOSE(c_ml, c_sp, 1e-4, "shape: statkit vs scipy")
CHECK_CLOSE(b_ml, b_sp, 1e-4, "scale: statkit vs scipy")
CHECK_CLOSE(b_ml, np.mean(xw**c_ml) ** (1 / c_ml), 1e-12, "b^c = mean x^c")
CHECK_CLOSE(statkit.weibull_moment_ratio(c_mm), np.mean(xw**2) / np.mean(xw) ** 2, 1e-10, "MoM ratio equation")
CHECK(all(prof(c1) < prof(c2) for c1, c2 in [(1.0, 1.3), (1.3, 1.6), (1.6, 2.0)]), "g increasing")

fits = np.array([[*statkit.WeibullMLE().fit(xx), *statkit.WeibullMoM().fit(xx)] for xx in w603])
c_mle_all, c_mom_all = fits[:, 0], fits[:, 2]
F1 = statkit.WeibullMLE().fisher((C0, B0), 1)
v_cf = np.linalg.inv(F1)[0, 0]


def wb_score(x):
    z = (x / B0) ** C0
    return np.array([1 / C0 + np.log(x / B0) * (1 - z), (C0 / B0) * (z - 1)])


wpdf = lambda x: float(statkit.Weibull(C0, B0).pdf(x))
fi_quad = np.array([[integrate.quad(lambda x: wb_score(x)[i] * wb_score(x)[j] * wpdf(x), 0, np.inf, limit=200)[0]
                     for j in range(2)] for i in range(2)])
mw = [B0**k * special.gamma(1 + k / C0) for k in range(5)]
cov_m = np.array([[mw[2] - mw[1] ** 2, mw[3] - mw[1] * mw[2]], [mw[3] - mw[1] * mw[2], mw[4] - mw[2] ** 2]])
grad_r = np.array([-2 * mw[2] / mw[1] ** 3, 1 / mw[1] ** 2])
dR = (statkit.weibull_moment_ratio(C0 + 1e-5) - statkit.weibull_moment_ratio(C0 - 1e-5)) / 2e-5
v_mom_c = grad_r @ cov_m @ grad_r / dR**2

example("6.19", "Weibull clutter, c = 1.5: 400 data sets of 500 cells")
print(f"Fisher matrix per cell (closed form):  I_cc = {F1[0, 0]:.5f}  I_cb = {F1[0, 1]:+.5f}  I_bb = {F1[1, 1]:.5f}")
print(f"Fisher matrix per cell (quadrature):   I_cc = {fi_quad[0, 0]:.5f}  I_cb = {fi_quad[0, 1]:+.5f}  I_bb = {fi_quad[1, 1]:.5f}")
print(f"n Var c_hat: inverse Fisher {v_cf:.5f} = 6c^2/pi^2 = {6 * C0 ** 2 / math.pi ** 2:.5f}; MoM (delta method) {v_mom_c:.5f}")
print(f"sd of c_hat: MLE {c_mle_all.std(ddof=1):.4f} (asymptotic {math.sqrt(v_cf / NW):.4f}),"
      f" MoM {c_mom_all.std(ddof=1):.4f} (delta method {math.sqrt(v_mom_c / NW):.4f})")
print(f"mean c_hat: MLE {c_mle_all.mean():.4f}, MoM {c_mom_all.mean():.4f}; asymptotic efficiency of MoM {v_cf / v_mom_c:.3f}")
CHECK_CLOSE(v_cf, 6 * C0**2 / math.pi**2, 1e-12, "inverse Fisher = 6c^2/pi^2")
CHECK(np.max(np.abs(F1 - fi_quad)) < 1e-7, "Fisher matrix: closed form vs quadrature")
CHECK_CLOSE(c_mle_all.std(ddof=1), math.sqrt(v_cf / NW), sd_tol(math.sqrt(v_cf / NW), c_mle_all), "MLE sd")
CHECK_CLOSE(c_mom_all.std(ddof=1), math.sqrt(v_mom_c / NW), sd_tol(math.sqrt(v_mom_c / NW), c_mom_all), "MoM sd")
CHECK_CLOSE(c_mle_all.mean(), C0, 3 * se_mean(c_mle_all), "MLE mean")
CHECK_CLOSE(c_mom_all.mean(), C0, 3 * se_mean(c_mom_all), "MoM mean")
CHECK(round((c_mle_all.mean() - C0) / se_mean(c_mle_all), 1) == 2.2
      and round((c_mom_all.mean() - C0) / se_mean(c_mom_all), 1) == 2.6, "means 2.2 and 2.6 s.e. above c (prose)")
dRa = -(2 / C0**2) * statkit.weibull_moment_ratio(C0) * (special.digamma(1 + 2 / C0) - special.digamma(1 + 1 / C0))
CHECK_CLOSE(dR, dRa, 1e-6, "dR/dc: finite difference vs digamma formula")

example("6.20", "What the unknown scale costs the shape estimate")
v_known = 1 / F1[0, 0]
print(f"n Var c_hat: scale known 1/I_cc = c^2/((1 - gamma)^2 + pi^2/6) = {v_known:.5f};"
      f" scale unknown [I^-1]_cc = {v_cf:.5f}")
print(f"ratio {v_cf / v_known:.4f}: not knowing b costs {100 * (v_cf / v_known - 1):.1f} % in variance;"
      f" asymptotic correlation of (c_hat, b_hat) {-F1[0, 1] / math.sqrt(F1[0, 0] * F1[1, 1]):+.4f}")
CHECK_CLOSE(v_known, C0**2 / ((1 - np.euler_gamma) ** 2 + math.pi**2 / 6), 1e-12, "1/I_cc")
CHECK_CLOSE(1 / fi_quad[0, 0], v_known, 1e-6, "1/I_cc from quadrature")
inv = np.linalg.inv(F1)
CHECK_CLOSE(inv[0, 1] / math.sqrt(inv[0, 0] * inv[1, 1]), -F1[0, 1] / math.sqrt(F1[0, 0] * F1[1, 1]), 1e-12,
            "corr from the inverse = -I_cb/sqrt(I_cc I_bb)")
CHECK_CLOSE(v_cf / v_known, 1 / (1 - F1[0, 1] ** 2 / (F1[0, 0] * F1[1, 1])), 1e-12, "ratio = 1/(1 - rho^2)")
g1_ = 1 - np.euler_gamma
CHECK_CLOSE(F1[0, 1] ** 2 / (F1[0, 0] * F1[1, 1]), g1_**2 / (g1_**2 + math.pi**2 / 6), 1e-12, "rho^2 independent of c and b")
F2 = statkit.WeibullMLE().fisher((0.7, 3.0), 1)
CHECK_CLOSE(np.linalg.inv(F2)[0, 0] * F2[0, 0], v_cf / v_known, 1e-12, "same 10.9 % at c = 0.7, b = 3")
rho_cb = float(np.corrcoef(fits[:, 0], fits[:, 1])[0, 1])
print(f"sample correlation of (c_hat, b_hat) over the 400 MLE fits: {rho_cb:+.3f}")
rho_th = inv[0, 1] / math.sqrt(inv[0, 0] * inv[1, 1])
CHECK_CLOSE(rho_cb, rho_th, 3 * (1 - rho_th**2) / math.sqrt(REPS), "sample correlation vs inverse Fisher")

KD = statkit.KClutter(1.0, 1.0)
KN = 1000
k604 = KD.sample(np.random.default_rng(604), KN)

example("6.21", "The K law at nu = 1: density and moments")


def kquad(f):
    return sum(integrate.quad(lambda t: f(t) * float(KD.pdf(t)), lo, hi, limit=200)[0] for lo, hi in ((0, 1), (1, np.inf)))


big = KD.sample(np.random.default_rng(616), 2_000_000)
print("k   E I^k formula   quadrature     sample mean (2e6 draws)")
for k in range(1, 5):
    q = kquad(lambda t: t**k)
    print(f"{k}   {KD.moment(k):10.1f}   {q:12.5f}   {np.mean(big ** k):12.3f}")
    CHECK_CLOSE(q, KD.moment(k), 1e-7, f"E I^{k}: quadrature vs formula")
    CHECK_CLOSE(KD.moment(k), math.factorial(k) ** 2, 1e-12, f"E I^{k} = (k!)^2 at nu = mu = 1")
CHECK_CLOSE(np.mean(big), 1.0, 3 * math.sqrt(3 / len(big)), "sample mean")
CHECK_CLOSE(np.mean(big**2), 4.0, 3 * math.sqrt((576 - 16) / len(big)), "sample E I^2")
sd4 = math.sqrt((math.factorial(8) ** 2 - 576.0**2) / len(big))
print(f"standard error of the sample fourth moment: sqrt(((8!)^2 - 576^2)/2e6) = {sd4:.1f}")
CHECK_CLOSE(np.mean(big**4), 576.0, 3 * sd4 / 576, "sample E I^4 within 3 s.e.")
norm = kquad(lambda t: 1.0)
print(f"integral of the density: {norm:.10f}; P(I > 10) = {float(KD.sf(10.0)):.6f} (exponential: {math.exp(-10):.6f})")
CHECK_CLOSE(norm, 1.0, 1e-9, "density integrates to 1")
CHECK_CLOSE(float(KD.sf(10.0)), 2 * math.sqrt(10) * special.k1(2 * math.sqrt(10)), 1e-14, "sf at nu = 1: 2 sqrt(t) K1(2 sqrt t)")
CHECK_CLOSE(float(KD.sf(10.0)), np.mean(big > 10), binom_tol(float(KD.sf(10.0)), len(big)), "sf vs sample")

# Fisher information of K clutter by quadrature, two ways
hh = 1e-4


def lpk(nu, mu, i):
    return statkit.KClutter(nu, mu).logpdf(i)


def k_score(i):
    return np.array([(lpk(1 + hh, 1, i) - lpk(1 - hh, 1, i)) / (2 * hh), (lpk(1, 1 + hh, i) - lpk(1, 1 - hh, i)) / (2 * hh)])


def k_neg_hess(i):
    h2 = 1e-3
    f = lambda dn, dm: lpk(1 + dn, 1 + dm, i)
    return -np.array([[(f(h2, 0) - 2 * f(0, 0) + f(-h2, 0)) / h2**2,
                       (f(h2, h2) - f(h2, -h2) - f(-h2, h2) + f(-h2, -h2)) / (4 * h2**2)],
                      [0, (f(0, h2) - 2 * f(0, 0) + f(0, -h2)) / h2**2]])


def quad_mat(fn):
    out = np.zeros((2, 2))
    for (i, j) in ((0, 0), (0, 1), (1, 1)):
        out[i, j] = out[j, i] = sum(integrate.quad(lambda t: fn(t)[i, j] * float(KD.pdf(t)), lo, hi, limit=200)[0]
                                    for lo, hi in ((0, 1e-6), (1e-6, 1), (1, 60)))
    return out


fi_k = quad_mat(lambda t: np.outer(k_score(t), k_score(t)))
fi_k2 = quad_mat(k_neg_hess)
v_nu_mle = float(np.linalg.inv(fi_k)[0, 0])
mk = [KD.moment(k) for k in range(5)]
cov_k = np.array([[mk[2] - mk[1] ** 2, mk[3] - mk[1] * mk[2]], [mk[3] - mk[1] * mk[2], mk[4] - mk[2] ** 2]])
grad_k = np.array([4.0, -0.5])
v_nu_mom = float(grad_k @ cov_k @ grad_k)

example("6.22", "K clutter, nu = 1: sixty against five")
nu_mom, mu_mom = statkit.KMoM().fit(k604)
nu_mle, mu_mle = statkit.KMLE().fit(k604)
print(f"Fisher per cell, E[score score^T]: I_nn = {fi_k[0, 0]:.5f}  I_nm = {fi_k[0, 1]:.5f}  I_mm = {fi_k[1, 1]:.5f}")
print(f"Fisher per cell, -E[Hessian]:      I_nn = {fi_k2[0, 0]:.5f}  I_nm = {fi_k2[0, 1]:.5f}  I_mm = {fi_k2[1, 1]:.5f}")
print(f"n Var nu_hat: MLE {v_nu_mle:.3f} (inverse Fisher); MoM {v_nu_mom:.3f} = 16(3) - 4(32) + 560/4 = 48 - 128 + 140")
print(f"efficiency of MoM {v_nu_mle / v_nu_mom:.3f} = 1/{v_nu_mom / v_nu_mle:.1f}")
print(f"one data set of {KN} cells (seed 604): MoM (nu, mu) = ({nu_mom:.3f}, {mu_mom:.3f}),"
      f" MLE (nu, mu) = ({nu_mle:.3f}, {mu_mle:.3f})")
z_mle = (nu_mle - 1) / math.sqrt(v_nu_mle / KN)
z_mom = (nu_mom - 1) / math.sqrt(v_nu_mom / KN)
print(f"asymptotic sd at n = 1000: MLE {math.sqrt(v_nu_mle / KN):.4f}, MoM {math.sqrt(v_nu_mom / KN):.4f};"
      f" errors in those sd: MLE {z_mle:+.2f}, MoM {z_mom:+.2f}")
CHECK_CLOSE(fi_k[0, 0], fi_k2[0, 0], 1e-4, "I_nn two ways")
CHECK_CLOSE(fi_k[0, 1], fi_k2[0, 1], 1e-4, "I_nm two ways")
CHECK_CLOSE(fi_k[1, 1], fi_k2[1, 1], 1e-4, "I_mm two ways")
nu_of = lambda m1, m2: 1 / (m2 / (2 * m1 * m1) - 1)
dd6 = 1e-6
grad_num = np.array([(nu_of(1 + dd6, 4) - nu_of(1 - dd6, 4)) / (2 * dd6), (nu_of(1, 4 + dd6) - nu_of(1, 4 - dd6)) / (2 * dd6)])
CHECK_CLOSE(v_nu_mom, 60.0, 1e-9, "MoM n Var = 60")
CHECK_CLOSE(grad_num @ cov_k @ grad_num, 60.0, 1e-6, "delta method with a numerical gradient")
CHECK_CLOSE(nu_mle, 1.0, 3 * math.sqrt(v_nu_mle / KN), "MLE within 3 sd")
CHECK_CLOSE(nu_mom, 1.0, 3 * math.sqrt(v_nu_mom / KN), "MoM within 3 sd")
CHECK_CLOSE(mu_mom, np.mean(k604), 1e-15, "MoM mean = sample mean")
ll_k = lambda nu, mu: float(np.sum(statkit.KClutter(nu, mu).logpdf(k604)))
CHECK(all(ll_k(nu_mle, mu_mle) >= ll_k(nu_mle + dn, mu_mle + dm) for dn, dm in
          ((0.01, 0), (-0.01, 0), (0, 0.01), (0, -0.01), (0.01, 0.01), (-0.01, -0.01))), "KMLE is a local maximum")
print(f"log-likelihood: at the MLE {ll_k(nu_mle, mu_mle):.3f}, at the MoM estimate {ll_k(nu_mom, mu_mom):.3f},"
      f" at the truth {ll_k(1.0, 1.0):.3f}")
CHECK(ll_k(nu_mle, mu_mle) > ll_k(1.0, 1.0) > ll_k(nu_mom, mu_mom), "likelihood order MLE > truth > MoM")

example("6.23", "Short windows: where the moment estimator breaks")
fails = []
for seed, windows in ((605, 20_000), (606, 200_000)):
    r_ = np.random.default_rng(seed)
    w = KD.sample(r_, 32 * windows).reshape(windows, 32)
    nu32 = statkit.KMoM().fit(w)[0]
    fails.append(float(np.mean(~(nu32 > 0))))
    if seed == 605:
        w605, nu605 = w, nu32
print(f"32-cell windows with m2 <= 2 m1^2 (nu_hat < 0 or infinite): {fails[0]:.4f} of 20000 (seed 605),"
      f" {fails[1]:.4f} of 200000 (seed 606)")
CHECK_CLOSE(fails[0], fails[1], 3 * math.sqrt(fails[1] * (1 - fails[1]) * (1 / 20_000 + 1 / 200_000)), "two runs agree")
bad = np.where(~(nu605 > 0))[0]
xb = w605[bad[0]]
print(f"first failing window: m1 = {xb.mean():.4f}, m2/(2 m1^2) = {np.mean(xb ** 2) / (2 * xb.mean() ** 2):.4f},"
      f" nu_hat = {nu605[bad[0]]:.2f}")
print("profile log-likelihood max over mu of l(nu, mu):")
prof_k = []
for v in (0.5, 1, 2, 5, 10, 20, 50):
    r = optimize.minimize_scalar(lambda lm: -float(np.sum(statkit.KClutter(v, math.exp(lm)).logpdf(xb))),
                                 bounds=(-3, 3), method="bounded", options={"xatol": 1e-10})
    prof_k.append(-r.fun)
print("  " + "  ".join(f"nu = {v:g}: {p:.3f}" for v, p in zip((0.5, 1, 2, 5, 10, 20, 50), prof_k)))
m_b = xb.mean()
l_exp = float(np.sum(-np.log(m_b) - xb / m_b))
print(f"  exponential limit (nu -> infinity): {l_exp:.3f}")
CHECK(all(p1 < p2 for p1, p2 in zip(prof_k, prof_k[1:])), "profile rises monotonically in nu")
CHECK(prof_k[-1] < l_exp and l_exp - prof_k[-1] < 0.1, "approaches the exponential limit from below")

example("6.24", "One tomography experiment: linear inversion")
SHOTS = 1000
R_TRUE = np.array([math.sin(math.pi / 3), 0.0, math.cos(math.pi / 3)])
P_UP = (1 + R_TRUE) / 2
r_li = statkit.linear_inversion_bloch(k_up607, SHOTS)
ev = np.linalg.eigvalsh(statkit.density_matrix(r_li))
se_r = np.sqrt((1 - R_TRUE**2) / SHOTS)
zs = (r_li - R_TRUE) / se_r
print(f"true Bloch vector (sin 60, 0, cos 60) = ({R_TRUE[0]:.4f}, {R_TRUE[1]:.4f}, {R_TRUE[2]:.4f})")
print(f"up counts (x, y, z) = ({k_up607[0]}, {k_up607[1]}, {k_up607[2]}) of {SHOTS} each")
print(f"linear inversion r = ({r_li[0]:.3f}, {r_li[1]:.3f}, {r_li[2]:.3f}), |r| = {np.linalg.norm(r_li):.4f}")
print(f"errors in standard deviations sqrt((1 - r_i^2)/N): ({zs[0]:+.2f}, {zs[1]:+.2f}, {zs[2]:+.2f})")
print(f"density matrix eigenvalues: {ev[0]:+.4f}, {ev[1]:+.4f}")
CHECK_CLOSE(ev[0], (1 - np.linalg.norm(r_li)) / 2, 1e-14, "eigenvalues (1 -+ |r|)/2")
CHECK_CLOSE(ev[0] + ev[1], 1.0, 1e-14, "trace 1")
CHECK(np.all(np.abs(zs) < 3), "each axis within 3 sd")
CHECK_CLOSE(r_li[0], 2 * 930 / 1000 - 1, 1e-15, "r_x = 2k/N - 1")

example("6.25", "The maximum on the sphere is not the radial projection")
r_ml = statkit.bloch_mle(k_up607, SHOTS)
r_proj = r_li / np.linalg.norm(r_li)
loglik = lambda v: float(k_up607 @ np.log1p(v) + (SHOTS - k_up607) @ np.log1p(-v))
w_ax = SHOTS / (1 - r_li**2)
res_w = optimize.minimize(lambda a_: 0.5 * float(w_ax @ (np.array([math.sin(a_[0]) * math.cos(a_[1]),
                                                                      math.sin(a_[0]) * math.sin(a_[1]),
                                                                      math.cos(a_[0])]) - r_li) ** 2),
                          [math.acos(r_proj[2]), math.atan2(r_proj[1], r_proj[0])], method="Nelder-Mead",
                          options={"xatol": 1e-10, "fatol": 1e-12})
th, ph = res_w.x
r_wls = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
print(f"MLE (bloch_mle)              r = ({r_ml[0]:.4f}, {r_ml[1]:.4f}, {r_ml[2]:.4f}), |r| = {np.linalg.norm(r_ml):.4f},"
      f" l - l_MLE = {0.0:+.5f}")
print(f"radial projection r/|r|      r = ({r_proj[0]:.4f}, {r_proj[1]:.4f}, {r_proj[2]:.4f}),"
      f" l - l_MLE = {loglik(r_proj) - loglik(r_ml):+.5f}")
print(f"weighted nearest point       r = ({r_wls[0]:.4f}, {r_wls[1]:.4f}, {r_wls[2]:.4f}),"
      f" l - l_MLE = {loglik(r_wls) - loglik(r_ml):+.5f}")
print(f"curvature weights N/(1 - r_i^2): ({w_ax[0]:.0f}, {w_ax[1]:.0f}, {w_ax[2]:.0f})")
print(f"moves from linear inversion: MLE ({r_ml[0] - r_li[0]:+.4f}, {r_ml[1] - r_li[1]:+.4f}, {r_ml[2] - r_li[2]:+.4f}),"
      f" projection ({r_proj[0] - r_li[0]:+.4f}, {r_proj[1] - r_li[1]:+.4f}, {r_proj[2] - r_li[2]:+.4f})")
CHECK_CLOSE(np.linalg.norm(r_ml), 1.0, 1e-12, "MLE on the sphere")
CHECK(loglik(r_ml) > loglik(r_proj), "MLE beats the radial projection")
CHECK(np.max(np.abs(r_wls - r_ml)) < 4e-4, "weighted-distance point ~ MLE to 3e-4 (quadratic approximation)")
# second optimizer for the constrained MLE: a fine grid on the sphere around it
thg = np.linspace(math.acos(r_ml[2]) - 0.01, math.acos(r_ml[2]) + 0.01, 201)
phg = np.linspace(math.atan2(r_ml[1], r_ml[0]) - 0.01, math.atan2(r_ml[1], r_ml[0]) + 0.01, 201)
TH, PH = np.meshgrid(thg, phg)
LLg = statkit.bloch_log_likelihood(TH, PH, k_up607, [SHOTS] * 3)
CHECK(loglik(r_ml) >= LLg.max() - 1e-6, "no grid point on the sphere beats bloch_mle")
CHECK(abs(r_ml[0] - r_li[0]) < abs(r_proj[0] - r_li[0]), "MLE moves x (best-measured axis) less than the projection")

example("6.26", "Five hundred experiments: unbiased, unphysical and worse")
kk = np.arange(SHOTS + 1)
px, pz = stats.binom.pmf(kk, SHOTS, P_UP[0]), stats.binom.pmf(kk, SHOTS, P_UP[2])
rest = 1 - (2 * kk[:, None] / SHOTS - 1) ** 2 - (2 * kk[None, :] / SHOTS - 1) ** 2
lim = np.sqrt(np.clip(rest, 0, None))
lo_, hi_ = np.ceil(SHOTS * (1 - lim) / 2 - 1e-9) - 1, np.floor(SHOTS * (1 + lim) / 2 + 1e-9)
p_in = stats.binom.cdf(hi_, SHOTS, 0.5) - stats.binom.cdf(lo_, SHOTS, 0.5)
p_unphys = float(px @ np.where(rest < 0, 1.0, 1 - p_in) @ pz)
rng = np.random.default_rng(608)
ks = rng.binomial(SHOTS, P_UP, (500, 3))
lis = statkit.linear_inversion_bloch(ks, SHOTS)
outside = np.sum(lis**2, axis=1) > 1
mls = np.array([statkit.bloch_mle(k, SHOTS) for k in ks])
mse_li = SHOTS * np.sum((lis - R_TRUE) ** 2, axis=1)
mse_ml = SHOTS * np.sum((mls - R_TRUE) ** 2, axis=1)
print(f"P(|r_LI| > 1): exact {p_unphys:.4f}, Monte Carlo {outside.mean():.3f} (500 experiments, seed 608)")
print(f"N x mean squared error: linear inversion {mse_li.mean():.3f} (exact sum(1 - r_i^2) = 2), MLE {mse_ml.mean():.3f}")
mean_ml = mls.mean(axis=0)
print(f"mean of the 500 MLEs: ({mean_ml[0]:.4f}, {mean_ml[1]:.4f}, {mean_ml[2]:.4f}), length {np.linalg.norm(mean_ml):.4f};"
      f" mean of linear inversion: length {np.linalg.norm(lis.mean(axis=0)):.4f}")
CHECK_CLOSE(outside.mean(), p_unphys, binom_tol(p_unphys, 500), "P(unphysical): MC vs exact")
CHECK_CLOSE(mse_li.mean(), 2.0, 3 * se_mean(mse_li), "LI N MSE = 2")
CHECK(np.mean(mse_li - mse_ml) > 3 * se_mean(mse_li - mse_ml), "MLE MSE below LI (paired)")
se_li = lis.std(axis=0, ddof=1) / math.sqrt(500)
CHECK(np.all(np.abs(lis.mean(axis=0) - R_TRUE) < 3 * se_li + 1e-12), "LI mean within 3 s.e. of the truth, each axis")
proj = mls @ R_TRUE
CHECK(1 - proj.mean() > 3 * se_mean(proj), "MLE biased inward: mean projection on the true state below 1 by > 3 s.e.")
# exact check of the unphysical probability by brute force over a coarser lattice: direct simulation, 2e5 experiments
kb = np.random.default_rng(617).binomial(SHOTS, P_UP, (200_000, 3))
pb = float(np.mean(np.sum(statkit.linear_inversion_bloch(kb, SHOTS) ** 2, axis=1) > 1))
CHECK_CLOSE(pb, p_unphys, binom_tol(p_unphys, 200_000), "exact sum vs 2e5 simulated experiments")
print(f"check: 200000 simulated experiments (seed 617) give {pb:.4f}")

# =============================================================================
print("\n--- Exercise answers")
# 6.1-6.3
print(f"6.3  MSE(n-1)/MSE(n+1) at n = 16: {mse_exact(15) / mse_exact(17):.4f} = 17/15")
CHECK_CLOSE(mse_exact(15) / mse_exact(17), 17 / 15, 1e-14, "ratio (n+1)/(n-1)")
pool_u = mse_exact(15) / 100
pool_b = (2 * SIG2**2 * 15 / 17**2) / 100 + (SIG2 * (15 / 17 - 1)) ** 2
print(f"6.2  average of 100 estimates: divisor 15 MSE {pool_u:.6f}, divisor 17 MSE {pool_b:.6f} (bias^2 {(SIG2 * 2 / 17) ** 2:.6f})")
CHECK_CLOSE(pool_b, 0.0037197, 1e-6, "pooled biased MSE")
CHECK_CLOSE(pool_b / pool_u, 11.16, 0.01, "pooled ratio")
print(f"     ratio {pool_b / pool_u:.2f}")
# 6.5 Chebyshev
n = 256
cheb = (SIG2**2 * (2 * (n - 1) / n**2 + 1 / n**2)) / 0.01
p_ex256 = float(stats.chi2.cdf((SIG2 - 0.1) * n / SIG2, n - 1) + stats.chi2.sf((SIG2 + 0.1) * n / SIG2, n - 1))
print(f"6.5  n = 256: Chebyshev bound MSE/eps^2 = {cheb:.4f}; exact {p_ex256:.4f}")
CHECK(cheb > p_ex256, "Chebyshev is a bound")
CHECK_CLOSE(cheb, 0.25 * 511 / 65536 / 0.01, 1e-12, "Chebyshev value sigma^4 (2n - 1)/n^2/eps^2")
# 6.6 c4
c4 = math.sqrt(2 / 15) * math.exp(special.gammaln(8) - special.gammaln(7.5))
s_samp = np.sqrt(ss / 15)
print(f"6.6  E s for n = 16: c4 sigma, c4 = {c4:.5f}; Monte Carlo E s/sigma = {s_samp.mean() / math.sqrt(SIG2):.5f}")
CHECK_CLOSE(s_samp.mean() / math.sqrt(SIG2), c4, 3 * se_mean(s_samp) / math.sqrt(SIG2), "c4 by MC")
# 6.9 the binomial likelihood integrates to 1/(N+1)
intL = integrate.quad(lambda p: stats.binom.pmf(kz7, N, p), 0, 1, points=[p_hat], limit=200)[0]
print(f"6.19 integral of L(p) = C(1000, {kz7}) p^k (1 - p)^(N - k) over p: {intL:.8f} = 1/1001 = {1 / 1001:.8f}")
CHECK_CLOSE(intL, 1 / 1001, 1e-10, "integral of the likelihood")
v11 = 0.75 * 0.25 * (1 - 1 / 1000)
print(f"6.11 Var X1 - Var(k/N) = E[(k/N)(1 - k/N)] = p(1 - p)(1 - 1/N) = {v11:.7f}")
CHECK_CLOSE(v11, 0.1875 - 0.1875 / 1000, 1e-15, "law of total variance")
kb_ = np.arange(1001)
CHECK_CLOSE(float(stats.binom.pmf(kb_, 1000, 0.75) @ (kb_ / 1000 * (1 - kb_ / 1000))), v11, 1e-12, "E[(k/N)(1-k/N)] by summation")
# 6.15: second-moment estimator of the exponential mean
print(f"6.15 exponential mean from sqrt(m2/2): n Var = 20 mu^2/16 = {20 / 16:.2f} mu^2; efficiency {16 / 20:.2f}")
xx = np.random.default_rng(618).exponential(1.0, (20_000, 400))
est2 = np.sqrt(np.mean(xx**2, axis=1) / 2)
CHECK_CLOSE(400 * est2.var(ddof=1), 1.25, 400 * var_tol(1.25 / 400, est2) + 1.25 / 400 * 5, "n Var = 1.25 (MC, n = 400)")
CHECK_CLOSE(stats.expon.moment(4) - stats.expon.moment(2) ** 2, 20.0, 1e-12, "Var X^2 = 20")
# 6.20 efficiency
print(f"6.20 Rayleigh MoM efficiency (sigma^2/4)/(sigma^2(4/pi - 1)) = {eff:.4f}")
CHECK_CLOSE(eff, (SIG**2 / 4) / (SIG**2 * (4 / math.pi - 1)), 1e-15, "efficiency")
# 6.21 biased CRB
k100 = kfac
print(f"6.21 E sigma_hat = k sigma, k = {k100:.7f}; biased bound n k^2 sigma^2/(4n) = {k100 ** 2 * SIG ** 2 / 4:.6f}"
      f" <= exact {n * 0 + 100 * v_mle:.6f}")
CHECK(k100**2 * SIG**2 / 4 <= 100 * v_mle, "biased CRB below the exact variance")
CHECK_CLOSE(k100, 1 - 1 / 800, 2e-6, "k ~ 1 - 1/(8n)")
unb = 100 * v_mle / k100**2
print(f"     unbiased sigma_hat/k: n Var = {unb:.6f} > sigma^2/4 = {SIG ** 2 / 4:.6f}")
CHECK(unb > SIG**2 / 4, "unbiased version above the CRB")
# 6.23 Weibull cells
n_c = math.ceil(v_cf / 0.05**2)
n_cm = math.ceil(v_mom_c / 0.05**2)
print(f"6.23 Weibull shape to +-0.05: MLE {n_c} cells, MoM {n_cm} cells")
CHECK(math.sqrt(v_cf / n_c) <= 0.05 < math.sqrt(v_cf / (n_c - 1)), "548 cells")
CHECK(n_c == 548, "548")
CHECK(math.sqrt(v_mom_c / n_cm) <= 0.05 < math.sqrt(v_mom_c / (n_cm - 1)), "MoM cells")
rho2 = F1[0, 1] ** 2 / (F1[0, 0] * F1[1, 1])
print(f"6.25 rho^2 = (1 - gamma)^2/((1 - gamma)^2 + pi^2/6) = {rho2:.5f}; 1/(1 - rho^2) = {1 / (1 - rho2):.5f}")
CHECK_CLOSE(1 / (1 - rho2), v_cf / v_known, 1e-12, "1/(1 - rho^2) = variance ratio")
# 6.27 K cells
n_kmle, n_kmom = math.ceil(v_nu_mle / 0.01 - 1e-9), math.ceil(v_nu_mom / 0.01 - 1e-9)
print(f"6.27 K clutter nu = 1 to +-0.1: MLE {n_kmle} cells, MoM {n_kmom} cells")
CHECK(n_kmom == 6000 and n_kmle == 497, "MoM 6000 cells, MLE 497")
# 6.29 pure state along z
p500 = stats.binom.pmf(500, 1000, 0.5)
print(f"6.29 pure state along z: P(unphysical) = 1 - P(k = 500)^2 = {1 - p500 ** 2:.5f}; P(k = 500) = {p500:.5f}"
      f" (Stirling sqrt(2/(pi N)) = {math.sqrt(2 / (math.pi * 1000)):.5f})")
CHECK_CLOSE(p500, math.sqrt(2 / (math.pi * 1000)), 2e-5, "Stirling")
kz_ = np.random.default_rng(619).binomial(1000, [0.5, 0.5, 1.0], (100_000, 3))
p_mc = float(np.mean(np.sum(statkit.linear_inversion_bloch(kz_, 1000) ** 2, axis=1) > 1))
CHECK_CLOSE(p_mc, 1 - p500**2, binom_tol(1 - p500**2, 100_000), "pure z: MC")
# 6.30 Gaussian approximation
vv = (1 - R_TRUE**2) / SHOTS
sd_rd = math.sqrt(np.sum(R_TRUE**2 * vv))
p_gauss = float(stats.norm.cdf(np.sum(vv) / 2 / sd_rd))
print(f"6.30 Gaussian approximation: sd(r.delta) = {sd_rd:.5f}, E|delta|^2 = {np.sum(vv):.4f},"
      f" P = Phi({np.sum(vv) / 2 / sd_rd:.4f}) = {p_gauss:.4f} (exact {p_unphys:.4f})")
CHECK(abs(p_gauss - p_unphys) < 0.005, "Gaussian approximation within 0.005")

sys.exit(book_finish(6))
