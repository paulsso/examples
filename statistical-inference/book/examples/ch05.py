"""ch05.py - the worked examples of Chapter 5, Descriptive Statistics, Order
Statistics and the Empirical Distribution.

Prints the output quoted in book/05-order-statistics.md and checks every
number the chapter states against an independent value: a hand formula, a
quadrature, a second method or a seeded Monte Carlo within a stated number
of standard errors.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit

from scipy import integrate, optimize, special, stats

N = 1000                                  # cells in the noise sample
T6 = math.log(1e6)                        # the 1e-6 power threshold of unit-mean noise
LN2 = math.log(2)
D_MAD = math.asinh(0.5)                   # MAD of Exp(1)
expcdf = lambda t: -np.expm1(-np.asarray(t, float))     # noqa: E731
exppdf = lambda t: np.exp(-np.asarray(t, float))         # noqa: E731


def sd_tol(sd, r, k=3.0):
    """k standard errors of a sample standard deviation from r replicates."""
    return k * sd / math.sqrt(2 * (r - 1))


def mad_rows(a):
    """The MAD of every row of a 2-D array."""
    return np.median(np.abs(a - np.median(a, axis=1, keepdims=True)), axis=1)


def os_surv_with_interferer(t, k, n_clean, mean_i):
    """P(X_(k) > t) for n_clean unit exponentials plus one exponential of mean
    mean_i: binomial in the clean cells, weighted by whether the interferer
    lies below t."""
    f, g = -math.expm1(-t), -math.expm1(-t / mean_i)
    return (1 - g) * stats.binom.cdf(k - 1, n_clean, f) + g * stats.binom.cdf(k - 2, n_clean, f)


def os_mean_with_interferer(k, n_clean, mean_i):
    """E X_(k) = integral of P(X_(k) > t) dt."""
    return integrate.quad(lambda t: os_surv_with_interferer(t, k, n_clean, mean_i), 0, np.inf,
                          limit=200, epsabs=1e-12)[0]


# The running radar data set of the chapter: 1000 noise powers (seed 501),
# 2000 replicate samples of 1000 (seed 502), 1e5 reference windows of 16 (seed 503).
x = np.random.default_rng(501).exponential(1.0, N)
reps = np.random.default_rng(502).exponential(1.0, (2000, N))
R = reps.shape[0]
w = np.random.default_rng(503).exponential(1.0, (100_000, 16))
ws = np.sort(w, axis=1)
NW = w.shape[0]

# =============================================================================
# 5.1 Moments and their errors
# =============================================================================

example("5.1", "Summaries of the noise sample")
xbar, s2 = x.mean(), x.var(ddof=1)
print(f"n = {N} noise powers (seed 501), Exp(1): mean 1, variance 1")
print(f"sample mean {xbar:.4f}, sample variance {s2:.4f}, sample sd {math.sqrt(s2):.4f}")
print(f"smallest {x.min():.5f}, largest {x.max():.4f}")
print(f"standard error of the mean: s/sqrt(n) = {math.sqrt(s2 / N):.4f}, sigma/sqrt(n) = {1 / math.sqrt(N):.4f}")
CHECK_CLOSE(xbar, 1.0, 3 / math.sqrt(N), "mean = 1 within 3 s.e.")
CHECK_CLOSE(s2, 1.0, 3 * math.sqrt(8 / N), "variance = 1 within 3 s.e. sqrt(8/n)")
CHECK_CLOSE(xbar, np.sum(x) / N, 1e-12, "mean by the explicit sum")
CHECK_CLOSE(s2, np.sum((x - xbar) ** 2) / (N - 1), 1e-12, "s^2 by the explicit sum")
CHECK(abs(xbar - 0.9948) < 5e-5 and abs(s2 - 0.8893) < 5e-5, "quoted mean and variance")

example("5.2", "Why the divisor is n - 1")
v1 = w.var(axis=1, ddof=1)
v0 = w.var(axis=1, ddof=0)
print("1e5 windows of 16 noise cells (seed 503):")
print(f"  average of s^2 with divisor n - 1: {v1.mean():.4f}  (exact 1)")
print(f"  average with divisor n:            {v0.mean():.4f}  (exact (n - 1)/n = {15 / 16:.4f})")
se_v1 = v1.std(ddof=1) / math.sqrt(NW)
CHECK_CLOSE(v1.mean(), 1.0, 3 * se_v1, "E s^2 = sigma^2 (3 s.e.)")
CHECK_CLOSE(v0.mean(), 15 / 16, 3 * se_v1 * 15 / 16, "E of the divisor-n variance = (n-1)/n (3 s.e.)")
var_s2_16 = 9 / 16 - (16 - 3) / (16 * 15)
print(f"  sd of s^2 over the windows: {v1.std(ddof=1):.4f}  (exact sqrt(mu4/n - (n-3)/(n(n-1))) = {math.sqrt(var_s2_16):.4f})")
CHECK_CLOSE(v1.std(ddof=1), math.sqrt(var_s2_16), sd_tol(math.sqrt(var_s2_16), NW, 4) * 3, "sd of s^2 for n = 16 (loose: s^2 is heavy-tailed)")

example("5.3", "The standard errors of the mean and the variance")
m_reps, v_reps = reps.mean(axis=1), reps.var(axis=1, ddof=1)
se_var_lead = math.sqrt(8 / N)
se_var_exact = math.sqrt(9 / N - (N - 3) / (N * (N - 1)))
print(f"2000 replicate samples of n = {N} (seed 502)")
print(f"  sd of the sample mean:     {m_reps.std(ddof=1):.4f}   theory 1/sqrt(n) = {1 / math.sqrt(N):.4f}")
print(f"  sd of the sample variance: {v_reps.std(ddof=1):.4f}   theory sqrt((mu4 - sigma^4)/n) = sqrt(8/n) = {se_var_lead:.4f}"
      f" (exact {se_var_exact:.4f})")
print(f"  ratio {v_reps.std(ddof=1) / m_reps.std(ddof=1):.3f}   theory sqrt(8) = {math.sqrt(8):.3f}")
CHECK_CLOSE(m_reps.std(ddof=1), 1 / math.sqrt(N), sd_tol(1 / math.sqrt(N), R), "sd of the mean (3 s.e.)")
# s^2 of exponentials has heavy tails: the sd of a sample sd is wider than the Gaussian sd_tol; use the kurtosis of s^2
kurt_v = float(np.mean((v_reps - v_reps.mean()) ** 4) / v_reps.var() ** 2)
CHECK_CLOSE(v_reps.std(ddof=1), se_var_exact, 3 * se_var_exact * math.sqrt((kurt_v - 1) / (4 * R)),
            "sd of s^2 (3 s.e., from the kurtosis of the replicates)")
mu4_exp = integrate.quad(lambda t: (t - 1) ** 4 * math.exp(-t), 0, np.inf)[0]
CHECK_CLOSE(mu4_exp, 9.0, 1e-10, "mu4 of Exp(1) = 9 by quadrature")
CHECK_CLOSE(se_var_lead / (1 / math.sqrt(N)), math.sqrt(8), 1e-12, "ratio sqrt(8)")

example("5.4", "The noise level in decibels")
db_reps = 10 * np.log10(m_reps)
se_db = 10 / (math.log(10) * math.sqrt(N))
print(f"L = 10 log10(xbar), n = {N}: delta method s.e. = 10/(ln 10 sqrt(n)) = {se_db:.4f} dB")
print(f"  2000 replicates (seed 502): mean of L {db_reps.mean():+.4f} dB, sd {db_reps.std(ddof=1):.4f} dB")
print(f"  second-order bias -(10/ln 10)/(2n) = {-(10 / math.log(10)) / (2 * N):+.4f} dB")
CHECK_CLOSE(db_reps.std(ddof=1), se_db, sd_tol(se_db, R), "sd of L in dB (3 s.e.)")
CHECK_CLOSE(db_reps.mean(), -(10 / math.log(10)) / (2 * N), 3 * se_db / math.sqrt(R), "mean of L (3 s.e.)")
CHECK_CLOSE(se_db, 4.342944819 / math.sqrt(N), 1e-9, "10/ln 10 = 4.3429")

example("5.5", "The Fano factor of coherent and thermal light")
rng = np.random.default_rng(504)
mu = 4.0
coh = rng.poisson(mu, N)
th = rng.geometric(1 / (1 + mu), N) - 1                 # Bose-Einstein(4), as statkit.BoseEinstein.sample
k2, k3, k4 = mu * (1 + mu), mu * (1 + mu) * (1 + 2 * mu), mu * (1 + mu) * (1 + 6 * mu + 6 * mu * mu)
mu4_th = k4 + 3 * k2 * k2


def fano_nvar(m, s2_, m3, m4):
    """n Var F-hat by the delta method for F = s^2/xbar."""
    return (m4 - s2_ * s2_ - 2 * (s2_ / m) * m3 + (s2_ / m) ** 2 * s2_) / (m * m)


nv_coh = fano_nvar(mu, mu, mu, mu + 3 * mu * mu)
nv_th = fano_nvar(mu, k2, k3, mu4_th)
se_coh, se_th = math.sqrt(nv_coh / N), math.sqrt(nv_th / N)
f_coh, f_th = statkit.fano_factor(coh), statkit.fano_factor(th)
print(f"1000 counting windows of mean 4 photons (seed 504)")
print(f"  coherent: mean {coh.mean():.3f}, var {coh.var(ddof=1):.3f}, Fano {f_coh:.3f} +- {se_coh:.4f} (exact 1)")
print(f"  thermal:  mean {th.mean():.3f}, var {th.var(ddof=1):.3f}, Fano {f_th:.3f} +- {se_th:.4f} (exact 1 + mu = 5)")
print(f"  n Var F: coherent {nv_coh:.0f}, thermal {nv_th:.0f}; s.e. ratio sqrt(60) = {se_th / se_coh:.3f}")
CHECK_CLOSE(f_coh, 1.0, 3 * se_coh, "coherent Fano = 1 (3 s.e.)")
CHECK_CLOSE(f_th, 5.0, 3 * se_th, "thermal Fano = 5 (3 s.e.)")
CHECK_CLOSE(nv_coh, 2.0, 1e-12, "Poisson: n Var F = 2")
CHECK_CLOSE(nv_th, 120.0, 1e-12, "thermal: n Var F = 120")
CHECK_CLOSE(se_th / se_coh, math.sqrt(60), 1e-12, "s.e. ratio sqrt(60)")
CHECK_CLOSE(f_coh, coh.var(ddof=1) / coh.mean(), 1e-14, "fano_factor = s^2/xbar")
CHECK_CLOSE(statkit.BoseEinstein(mu).var() / mu, 5.0, 1e-12, "BoseEinstein(4): Var/mean = 1 + mu")

example("5.6", "Thermal light: cumulants and replicate experiments")
kk = np.arange(400)                                      # tail (4/5)^400 ~ 1e-39
pmf = statkit.BoseEinstein(mu).pdf(kk)
mu3_sum = float(np.sum((kk - mu) ** 3 * pmf))
mu4_sum = float(np.sum((kk - mu) ** 4 * pmf))
print(f"Bose-Einstein, mean 4: k2 = {k2:.0f}, k3 = {k3:.0f}, k4 = {k4:.0f}")
print(f"  mu3 = k3 = {k3:.0f} (direct sum over the pmf {mu3_sum:.6f})")
print(f"  mu4 = k4 + 3 k2^2 = {mu4_th:.0f} (direct sum {mu4_sum:.6f})")
CHECK_CLOSE(mu3_sum, k3, 1e-9, "mu3 = kappa3 by direct sum")
CHECK_CLOSE(mu4_sum, mu4_th, 1e-9, "mu4 = kappa4 + 3 kappa2^2 by direct sum")
rng = np.random.default_rng(509)
fc = np.array([statkit.fano_factor(rng.poisson(mu, N)) for _ in range(2000)])
ft = np.array([statkit.fano_factor(rng.geometric(1 / (1 + mu), N) - 1) for _ in range(2000)])
print(f"2000 experiments of 1000 windows each (seed 509):")
print(f"  coherent: mean Fano {fc.mean():.4f}, sd {fc.std(ddof=1):.4f} (sqrt(2/n) = {se_coh:.4f})")
print(f"  thermal:  mean Fano {ft.mean():.4f}, sd {ft.std(ddof=1):.4f} (sqrt(120/n) = {se_th:.4f})")
CHECK_CLOSE(fc.std(ddof=1), se_coh, sd_tol(se_coh, 2000), "coherent Fano sd (3 s.e.)")
CHECK(abs(fc.std(ddof=1) / se_coh - 1) < 0.003, "coherent Fano scatter within 0.3 % (prose)")
kurt_t = float(np.mean((ft - ft.mean()) ** 4) / ft.var() ** 2)
CHECK_CLOSE(ft.std(ddof=1), se_th, 3 * se_th * math.sqrt((kurt_t - 1) / (4 * 2000)), "thermal Fano sd (3 s.e.)")
CHECK_CLOSE(fc.mean(), 1.0, 3 * se_coh / math.sqrt(2000) + 2 / N, "coherent mean Fano near 1")
CHECK_CLOSE(ft.mean(), 5.0, 3 * se_th / math.sqrt(2000) + 30 / N, "thermal mean Fano near 5 (O(1/n) bias)")

# =============================================================================
# 5.2 Robust statistics
# =============================================================================

example("5.7", "Breakdown: moving cells to 1e6")
print(" cells moved     mean          median")
for m in (0, 1, 10, 100, 499, 500, 501):
    y = np.sort(x).copy()
    if m:
        y[-m:] = 1e6                                  # the m largest cells become 1e6
    print(f"  {m:4d}    {y.mean():12.4f}   {np.median(y):12.4f}")
    if m == 0:
        CHECK_CLOSE(np.median(y), np.median(x), 1e-15, "median unchanged by sorting")
    if 0 < m < 500:
        CHECK(np.median(y) < 2.0, "median stays bounded with %d of 1000 moved", m)
    if m >= 1:
        CHECK_CLOSE(y.mean(), (np.sum(np.sort(x)[:-m]) + m * 1e6) / N, 1e-12, "mean by hand")
    if m == 501:
        CHECK(np.median(y) == 1e6, "median breaks down at more than half")
med1 = np.sort(x)
CHECK_CLOSE(np.median(np.where(np.arange(N) >= N - 1, 1e6, med1)), np.median(x), 1e-15,
            "one wild cell does not move the median of an even sample")

example("5.8", "The standard error of the median")
med = float(np.median(x))
med_reps = np.median(reps, axis=1)
print(f"seed 501 sample: median {med:.4f}, population median ln 2 = {LN2:.4f}")
print(f"s.e. 1/(2 f(m) sqrt(n)) with f(ln 2) = 1/2: {1 / math.sqrt(N):.4f}")
print(f"2000 replicates (seed 502): mean of the median {med_reps.mean():.4f}, sd {med_reps.std(ddof=1):.4f}")
CHECK_CLOSE(med, LN2, 3 / math.sqrt(N), "median = ln 2 (3 s.e.)")
CHECK_CLOSE(med_reps.std(ddof=1), 1 / math.sqrt(N), sd_tol(1 / math.sqrt(N), R), "sd of the median (3 s.e.)")
CHECK_CLOSE(med_reps.std(ddof=1), 1 / math.sqrt(N), sd_tol(1 / math.sqrt(N), R, 2.0), "sd of the median within 2 s.e. (prose)")
CHECK_CLOSE(med_reps.mean(), LN2, 3 / math.sqrt(N * R) + 1 / N, "mean of the median near ln 2")
CHECK_CLOSE(float(statkit.Exponential(1).pdf(LN2)), 0.5, 1e-15, "f(ln 2) = 1/2")

example("5.9", "The MAD of Gaussian noise")
c_gauss = 1 / stats.norm.ppf(0.75)
d_root = optimize.brentq(lambda d: stats.norm.cdf(d) - stats.norm.cdf(-d) - 0.5, 0.1, 2, xtol=1e-14)
zq = statkit.complex_noise(np.random.default_rng(507), N)
i_q = zq.real
print(f"Gaussian consistency factor 1/Phi^-1(3/4) = {c_gauss:.4f} (root of Phi(d) - Phi(-d) = 1/2: d = {d_root:.4f})")
print(f"in-phase samples of 1000 noise cells (seed 507), sigma = 1/sqrt 2 = {1 / math.sqrt(2):.4f}:")
print(f"  sample sd {i_q.std(ddof=1):.4f}; 1.4826 MAD {c_gauss * statkit.mad(i_q):.4f}")
i_bad = i_q.copy()
i_bad[:10] = 30.0
print(f"  with 10 samples replaced by 30: sd {i_bad.std(ddof=1):.4f}; 1.4826 MAD {c_gauss * statkit.mad(i_bad):.4f}")
CHECK_CLOSE(c_gauss, 1 / d_root, 1e-12, "1/Phi^-1(3/4) by root finding")
CHECK_CLOSE(c_gauss, 1.4826, 5e-5, "1.4826")
CHECK_CLOSE(i_q.std(ddof=1), 1 / math.sqrt(2), 3 / math.sqrt(2 * N) / math.sqrt(2), "sd = 1/sqrt 2 (3 s.e.)")
# asymptotic sd of the MAD of a symmetric law: 1/(4 f(m + d) sqrt n); here sigma = 1/sqrt 2
se_madg = c_gauss / (4 * stats.norm.pdf(stats.norm.ppf(0.75)) * math.sqrt(N)) / math.sqrt(2)
CHECK_CLOSE(c_gauss * statkit.mad(i_q), 1 / math.sqrt(2), 3 * se_madg, "1.4826 MAD = 1/sqrt 2 (3 s.e.)")
CHECK(c_gauss * statkit.mad(i_bad) - c_gauss * statkit.mad(i_q) < 0.02, "MAD barely moves with 10 wild samples")
CHECK_CLOSE(i_bad.std(ddof=1), math.sqrt((np.sum(i_bad ** 2) - N * i_bad.mean() ** 2) / (N - 1)), 1e-12, "sd by hand")

example("5.10", "The MAD of the noise power")
mad_x = statkit.mad(x)
mad_reps = mad_rows(reps)
nvar_mad = 2 * (math.sqrt(5) - 1) / 5
d_root_e = optimize.brentq(lambda d: math.exp(-(LN2 - d)) - math.exp(-(LN2 + d)) - 0.5, 0, LN2)
print(f"MAD of Exp(1): sinh d = 1/2, d = asinh(1/2) = ln((1 + sqrt 5)/2) = {D_MAD:.4f}")
print(f"seed 501 sample: MAD {mad_x:.4f}")
print(f"asymptotic s.e. sqrt(2(sqrt 5 - 1)/(5n)) = {math.sqrt(nvar_mad / N):.4f}; 2000 replicates (seed 502): sd {mad_reps.std(ddof=1):.4f}")
CHECK_CLOSE(D_MAD, d_root_e, 1e-12, "asinh(1/2) solves F(ln2 + d) - F(ln2 - d) = 1/2")
CHECK_CLOSE(D_MAD, math.log((1 + math.sqrt(5)) / 2), 1e-15, "asinh(1/2) = ln(golden ratio)")
CHECK_CLOSE(mad_x, D_MAD, 3 * math.sqrt(nvar_mad / N), "sample MAD = asinh(1/2) (3 s.e.)")
CHECK_CLOSE(mad_reps.std(ddof=1), math.sqrt(nvar_mad / N), sd_tol(math.sqrt(nvar_mad / N), R), "sd of the MAD (3 s.e.)")
cd = math.cosh(D_MAD)
CHECK_CLOSE((cd - 0.5) / cd ** 2, nvar_mad, 1e-14, "(cosh d - 1/2)/cosh^2 d = 2(sqrt5 - 1)/5")

example("5.11", "Three estimates of the noise power")
est = {"mean": m_reps, "median / ln 2": med_reps / LN2, "MAD / asinh(1/2)": mad_reps / D_MAD}
nvar = {"mean": 1.0, "median / ln 2": 1 / LN2 ** 2, "MAD / asinh(1/2)": nvar_mad / D_MAD ** 2}
print("estimator          on seed 501   replicate sd   theory sd   efficiency")
one = {"mean": xbar, "median / ln 2": med / LN2, "MAD / asinh(1/2)": mad_x / D_MAD}
for name, v in est.items():
    th_sd = math.sqrt(nvar[name] / N)
    print(f"{name:17s}    {one[name]:.4f}       {v.std(ddof=1):.4f}        {th_sd:.4f}     {1 / nvar[name]:.3f}")
    CHECK_CLOSE(v.std(ddof=1), th_sd, sd_tol(th_sd, R), f"{name}: replicate sd (3 s.e.)")
    CHECK_CLOSE(one[name], 1.0, 3 * th_sd, f"{name}: seed-501 estimate = 1 (3 s.e.)")
CHECK_CLOSE(LN2 ** 2, 0.480453, 1e-6, "(ln 2)^2 = 0.480")
CHECK_CLOSE(D_MAD ** 2 / nvar_mad, 0.468, 5e-4, "MAD efficiency 0.468")

# =============================================================================
# 5.3 Order statistics
# =============================================================================

example("5.12", "Order-statistic densities of 16 noise cells")
print("  k   integral of f_(k)   E x_(k): quadrature   Renyi sum   Monte Carlo (seed 503)")
for k in (1, 4, 8, 12, 16):
    fk = lambda t, k=k: statkit.order_stat_pdf(t, k, 16, exppdf, expcdf)
    norm = integrate.quad(fk, 0, np.inf, epsabs=1e-13)[0]
    eq = integrate.quad(lambda t: t * fk(t), 0, np.inf, epsabs=1e-13)[0]
    er = statkit.exp_order_stat_mean(k, 16)
    mc = ws[:, k - 1].mean()
    print(f" {k:2d}      {norm:.10f}        {eq:.6f}        {er:.6f}    {mc:.4f}")
    CHECK_CLOSE(norm, 1.0, 1e-9, f"f_({k}) integrates to 1")
    CHECK_CLOSE(eq, er, 1e-9, f"E x_({k}): quadrature vs Renyi")
    CHECK_CLOSE(mc, er, 3 * ws[:, k - 1].std(ddof=1) / math.sqrt(NW), f"E x_({k}): MC (3 s.e.)")

example("5.13", "F(x_(k)) is Beta(k, n - k + 1)")
print("  k   mean of F(x_(k))   k/(n+1)   var of F(x_(k))   Beta variance")
for k in (4, 12):
    u = -np.expm1(-ws[:, k - 1])
    a_, b_ = k, 16 - k + 1
    bm, bv = a_ / (a_ + b_), a_ * b_ / ((a_ + b_) ** 2 * (a_ + b_ + 1))
    print(f" {k:2d}      {u.mean():.4f}          {bm:.4f}      {u.var(ddof=1):.5f}          {bv:.5f}")
    CHECK_CLOSE(u.mean(), bm, 3 * math.sqrt(bv / NW), f"Beta({a_}, {b_}) mean (3 s.e.)")
    CHECK_CLOSE(u.var(ddof=1), bv, 0.03 * bv, f"Beta({a_}, {b_}) variance (3 %)")
    CHECK_CLOSE(stats.beta.mean(a_, b_), bm, 1e-14, "scipy beta mean")
ks_beta = stats.kstest(-np.expm1(-ws[:20000, 11]), stats.beta(12, 5).cdf).pvalue
print(f"KS test of F(x_(12)) against Beta(12, 5), first 20000 windows: p = {ks_beta:.2f}")
CHECK(ks_beta > 0.01, "F(x_(12)) consistent with Beta(12, 5)")

example("5.14", "The extremes: first click and loudest cell")
h1000 = float(np.sum(1 / np.arange(1, 1001)))
reps_max = reps.max(axis=1)
reps_min = reps.min(axis=1)
p_max = -math.expm1(1000 * math.log1p(-1e-6))
print(f"minimum of n = 1000 unit exponentials: Exp with mean 1/n = {1 / N:.4f}; replicates (seed 502) {reps_min.mean():.5f}")
print(f"maximum: E = H_1000 = {h1000:.4f} (ln n + 0.5772 = {math.log(N) + np.euler_gamma:.4f}); replicates {reps_max.mean():.4f}")
print(f"P(max of 1000 cells > ln 1e6) = 1 - (1 - 1e-6)^1000 = {p_max:.6e}")
CHECK_CLOSE(reps_min.mean(), 1 / N, 3 * (1 / N) / math.sqrt(R), "E min = 1/n (3 s.e.)")
CHECK_CLOSE(reps_max.mean(), h1000, 3 * math.sqrt(sum(1 / j ** 2 for j in range(1, 1001)) / R), "E max = H_n (3 s.e.)")
CHECK_CLOSE(h1000, statkit.exp_order_stat_mean(1000, 1000), 1e-12, "H_1000 = Renyi sum for k = n")
CHECK_CLOSE(p_max, 1e-3, 6e-7, "P(max > T) ~ n p")
CHECK_CLOSE(h1000, math.log(N) + np.euler_gamma + 1 / (2 * N), 1e-7, "H_n asymptotic")

example("5.15", "Normalized spacings are independent unit exponentials")
sp = np.diff(np.concatenate([np.zeros((NW, 1)), ws], axis=1), axis=1) * (16 - np.arange(16))
print("normalized spacings (n - k + 1)(x_(k) - x_(k-1)) of the seed-503 windows:")
print("  k      mean     variance")
for k in (1, 2, 8, 12, 16):
    print(f" {k:2d}    {sp[:, k - 1].mean():.4f}    {sp[:, k - 1].var(ddof=1):.4f}")
    CHECK_CLOSE(sp[:, k - 1].mean(), 1.0, 3 / math.sqrt(NW), f"spacing {k}: mean 1 (3 s.e.)")
    CHECK_CLOSE(sp[:, k - 1].var(ddof=1), 1.0, 3 * math.sqrt(8 / NW), f"spacing {k}: variance 1 (3 s.e.)")
c_adj = float(np.mean([np.corrcoef(sp[:, k], sp[:, k + 1])[0, 1] for k in range(15)]))
c_max = float(np.max([abs(np.corrcoef(sp[:, k], sp[:, k + 1])[0, 1]) for k in range(15)]))
print(f"correlation of neighbouring spacings: average {c_adj:+.4f}, largest |r| {c_max:.4f} (s.e. 1/sqrt(1e5) = {1 / math.sqrt(NW):.4f})")
CHECK(c_max < 4 / math.sqrt(NW), "neighbouring spacings uncorrelated (4 s.e.)")
ks_sp = stats.kstest(sp[:, 11], "expon").pvalue
print(f"KS test of the 12th spacing against Exp(1): p = {ks_sp:.2f}")
CHECK(ks_sp > 0.01, "12th normalized spacing is Exp(1)")

example("5.16", "Mean and variance of x_(12) of 16")
e12 = statkit.exp_order_stat_mean(12, 16)
v12 = sum(1 / (16 - i) ** 2 for i in range(12))
f12 = lambda t: statkit.order_stat_pdf(t, 12, 16, exppdf, expcdf)
e12_q = integrate.quad(lambda t: t * f12(t), 0, np.inf, epsabs=1e-13)[0]
v12_q = integrate.quad(lambda t: t * t * f12(t), 0, np.inf, epsabs=1e-13)[0] - e12_q ** 2
h16, h4 = sum(1 / j for j in range(1, 17)), sum(1 / j for j in range(1, 5))
print(f"E x_(12) = H_16 - H_4 = {h16:.6f} - {h4:.6f} = {e12:.6f}; quadrature {e12_q:.6f}; Monte Carlo {ws[:, 11].mean():.4f}")
print(f"Var x_(12) = sum 1/(16 - i)^2 = {v12:.6f}; quadrature {v12_q:.6f}; Monte Carlo {ws[:, 11].var(ddof=1):.4f}")
print(f"relative spread sd/mean: x_(12) {math.sqrt(v12) / e12:.4f}, cell average 1/sqrt(16) = {0.25:.4f}")
CHECK_CLOSE(e12, h16 - h4, 1e-14, "E x_(12) = H16 - H4")
CHECK_CLOSE(e12, 1.297396, 5e-7, "1.297396")
CHECK_CLOSE(e12_q, e12, 1e-10, "E by quadrature")
CHECK_CLOSE(v12_q, v12, 1e-10, "Var by quadrature")
s4 = float(np.mean((ws[:, 11] - ws[:, 11].mean()) ** 4))
CHECK_CLOSE(ws[:, 11].var(ddof=1), v12, 3 * math.sqrt((s4 - v12 ** 2) / NW), "Var by MC (3 s.e.)")

example("5.17", "The OS-CFAR multiplier for k = 12 of 16")
os_cfar = statkit.OSCFAR(16, 12)
alpha = os_cfar.threshold(1e-6)
mgf = integrate.quad(lambda t: np.exp(-alpha * t) * f12(t), 0, np.inf, epsabs=1e-17, epsrel=1e-12)[0]
alpha_ca = 16 * (1e-6 ** (-1 / 16) - 1)
cut = np.random.default_rng(510).exponential(1.0, NW)
p_cond = np.exp(-alpha * ws[:, 11])                      # P(x_CUT > alpha x_(12) | x_(12))
print(f"alpha(P_fa = 1e-6) = {alpha:.4f} = {10 * math.log10(alpha):.2f} dB (CA-CFAR: {alpha_ca:.4f} = {10 * math.log10(alpha_ca):.2f} dB)")
print(f"  product formula at alpha: {os_cfar.pfa(alpha):.6e}")
print(f"  integral of e^(-alpha x) f_(12)(x) dx: {mgf:.6e}")
print(f"  conditional Monte Carlo, mean of e^(-alpha x_(12)) over 1e5 windows: {p_cond.mean():.4e} +- {p_cond.std(ddof=1) / math.sqrt(NW):.1e}")
print(f"mean threshold alpha E x_(12) = {alpha * e12:.2f}; CA-CFAR alpha E mean = {alpha_ca:.2f}")
CHECK_CLOSE(mgf, 1e-6, 1e-15, "MGF integral = 1e-6")
CHECK_CLOSE(os_cfar.pfa(alpha), 1e-6, 1e-15, "product = 1e-6")
CHECK_CLOSE(alpha, 20.9542, 5e-5 / 20.9542, "alpha = 20.9542 (radar-engineering Ch 9)")
CHECK_CLOSE((1 + alpha_ca / 16) ** -16, 1e-6, 1e-18, "CA alpha gives 1e-6")
CHECK_CLOSE(p_cond.mean(), 1e-6, 3 * p_cond.std(ddof=1) / math.sqrt(NW), "conditional MC (3 s.e.)")
CHECK_CLOSE(alpha * e12, 27.19, 0.005 / 27.19, "27.19")

example("5.18", "OS-CFAR and CA-CFAR as tests, simulated")
stat_os = os_cfar.statistic((cut, w))                    # vectorized over the windows
stat_ca = cut / w.mean(axis=1)
print("alpha    OS: formula   simulated     CA: formula   simulated   (1e5 windows, seeds 503, 510)")
for a in (2.0, 5.0, 10.0):
    po, pc = os_cfar.pfa(a), (1 + a / 16) ** -16
    so, sc = float(np.mean(stat_os > a)), float(np.mean(stat_ca > a))
    print(f" {a:4.1f}     {po:.4e}    {so:.4e}      {pc:.4e}    {sc:.4e}")
    CHECK_CLOSE(so, po, 3 * math.sqrt(po * (1 - po) / NW), f"OS P_fa at alpha {a} (3 s.e.)")
    CHECK_CLOSE(sc, pc, 3 * math.sqrt(pc * (1 - pc) / NW), f"CA P_fa at alpha {a} (3 s.e.)")
win = w[0]
print(f"one window (seed 503, first row): x_(12) = {np.sort(win)[11]:.4f}; threshold alpha x_(12) = {alpha * np.sort(win)[11]:.3f}")
for c in (20.0, 40.0):
    d = os_cfar.decide((c, win), 1e-6)
    print(f"  cell under test {c:5.1f}: statistic {float(os_cfar.statistic((c, win))):.3f}, decide {d}")
    CHECK(d == (c > alpha * np.sort(win)[11]), "decide = (cut > alpha x_(12))")
CHECK_CLOSE(float(os_cfar.statistic((cut[:1], w[:1]))[0]), cut[0] / np.sort(w[0])[11], 1e-14, "vectorized statistic")

example("5.19", "One 25 dB interferer in a 16-cell window")
big = 10 ** 2.5
w_int = w.copy()
w_int[:, 0] *= 1 + big                                   # Swerling 1 interferer plus noise: exponential, mean 1 + 316.2
wis = np.sort(w_int, axis=1)
rows = [
    ("mean", lambda s: s.mean(axis=1), 1.0, 1 + big / 16),
    ("median", lambda s: 0.5 * (s[:, 7] + s[:, 8]),
     0.5 * (statkit.exp_order_stat_mean(8, 16) + statkit.exp_order_stat_mean(9, 16)),
     0.5 * (os_mean_with_interferer(8, 15, 1 + big) + os_mean_with_interferer(9, 15, 1 + big))),
    ("x_(12)", lambda s: s[:, 11], statkit.exp_order_stat_mean(12, 16), os_mean_with_interferer(12, 15, 1 + big)),
]
print("estimator   E[clean]  E[with interferer]  ratio   Monte Carlo (1e5 windows, seed 503)")
for name, f, e0, e1 in rows:
    a0, a1 = f(ws), f(wis)
    print(f"{name:9s}  {e0:8.4f}  {e1:12.4f}       {e1 / e0:6.3f}   {a0.mean():.4f} / {a1.mean():.4f}")
    CHECK_CLOSE(a0.mean(), e0, 3 * a0.std(ddof=1) / math.sqrt(NW), f"{name}: clean, MC vs exact")
    CHECK_CLOSE(a1.mean(), e1, 3 * a1.std(ddof=1) / math.sqrt(NW), f"{name}: interferer, MC vs exact")
rise = 10 * math.log10(rows[0][3])
print(f"a CA-CFAR threshold (alpha x mean) rises by {rise:.2f} dB")
CHECK_CLOSE(rise, 10 * math.log10(1 + 10 ** 2.5 / 16), 1e-12, "rise = 10 log10(1 + 10^2.5/16)")
CHECK_CLOSE(rows[0][3], 20.764, 5e-5, "mean factor 20.764")

example("5.20", "Exact expectations and the strong-interferer limit")
print(" interferer SNR   E median   E x_(12)")
lim_med = 0.5 * (statkit.exp_order_stat_mean(8, 15) + statkit.exp_order_stat_mean(9, 15))
lim_12 = statkit.exp_order_stat_mean(12, 15)
for snr_db in (0, 10, 20, 25, 30, 40):
    mi = 1 + 10 ** (snr_db / 10)
    em = 0.5 * (os_mean_with_interferer(8, 15, mi) + os_mean_with_interferer(9, 15, mi))
    e12i = os_mean_with_interferer(12, 15, mi)
    print(f"   {snr_db:4d} dB       {em:.4f}     {e12i:.4f}")
    if snr_db == 0:
        CHECK(em > rows[1][2] and e12i > rows[2][2], "a weak interferer still raises both a little")
    if snr_db == 25:
        CHECK_CLOSE(e12i, rows[2][3], 1e-12, "25 dB row = Example 5.19")
print(f"   limit           {lim_med:.4f}     {lim_12:.4f}   (order statistics of the 15 clean cells)")
CHECK_CLOSE(os_mean_with_interferer(12, 15, 1.0), statkit.exp_order_stat_mean(12, 16), 1e-9,
            "interferer of mean 1 = a 16th noise cell: integral = Renyi sum")
CHECK_CLOSE(os_mean_with_interferer(8, 15, 1 + 1e8), statkit.exp_order_stat_mean(8, 15), 1e-6, "strong limit, k = 8")
CHECK_CLOSE(rows[1][3], lim_med, 2e-3, "25 dB median within 0.002 of the strong limit")
CHECK_CLOSE(lim_12, sum(1 / j for j in range(4, 16)), 1e-12, "E x_(12) of 15 = H_15 - H_3")

example("5.21", "Robustness and its price, in false alarms")
nI = 1 + big
pfa_os_strong = float(np.prod([(15 - i) / (15 - i + alpha) for i in range(12)]))
pfa_ca_int = (1 + alpha_ca / 16) ** -15 * (1 + alpha_ca * nI / 16) ** -1
c_os = np.exp(-alpha * wis[:, 11])
# exact: E e^{-a X} = 1 - a * integral of e^{-a t} P(X > t) dt
pfa_os_exact = 1 - alpha * integrate.quad(lambda t: math.exp(-alpha * t) * os_surv_with_interferer(t, 12, 15, nI),
                                          0, np.inf, limit=200, epsabs=1e-16, epsrel=1e-12)[0]                       # conditional P_fa of each interferer window
se_os = c_os.std(ddof=1) / math.sqrt(NW)
lap = integrate.quad(lambda t: math.exp(-alpha_ca * t) * stats.gamma.pdf(t, 15, scale=1 / 16), 0, np.inf, epsabs=1e-20)[0]
pfa_ca_quad = lap / (1 + alpha_ca * nI / 16)              # quadrature over the 15 clean cells' gamma law
# exact relative variance of one conditional-MC term exp(-a Z/16) for CA: second moment over squared mean, minus 1
relvar_ca = ((1 + alpha_ca / 16) ** 2 / (1 + 2 * alpha_ca / 16)) ** 15 * (1 + alpha_ca * nI / 16) ** 2 / (1 + 2 * alpha_ca * nI / 16) - 1
print(f"noise-only cell under test, one 25 dB interferer in the 16-cell window, design P_fa = 1e-6:")
print(f"  OS-CFAR: exact {pfa_os_exact:.3e}; strong-interferer limit {pfa_os_strong:.3e} (the 12th of 15 clean cells);"
      f" conditional Monte Carlo {c_os.mean():.3e} +- {se_os:.1e}")
print(f"  CA-CFAR: (1 + a/16)^-15 (1 + a(1 + I)/16)^-1 = {pfa_ca_int:.3e}; quadrature over the 15 clean cells {pfa_ca_quad:.3e}")
print(f"  OS tolerates N - k = 4 interferers; a 5th becomes x_(12)")
CHECK_CLOSE(pfa_os_strong, statkit.OSCFAR(15, 12).pfa(alpha), 1e-15, "15-cell product = OSCFAR(15, 12).pfa")
CHECK_CLOSE(pfa_ca_int, pfa_ca_quad, 1e-12, "CA with interferer: gamma integral")
CHECK(pfa_os_strong < 1e-6 and pfa_ca_int < 1e-6, "an interferer lowers P_fa (masking)")
CHECK(pfa_os_strong > 0.3e-6, "OS P_fa stays within a factor of about 3 of the design")
CHECK_CLOSE(c_os.mean(), pfa_os_exact, 3 * c_os.std(ddof=1) / math.sqrt(NW), "OS conditional MC (3 s.e.)")
CHECK(pfa_os_strong < pfa_os_exact < 1.01 * pfa_os_strong, "exact OS P_fa within 1 % above the strong limit")
pfa_os_check = 1 - alpha * integrate.quad(lambda t: math.exp(-alpha * t) * os_surv_with_interferer(t, 12, 15, 1.0),
                                          0, np.inf, limit=200, epsabs=1e-16, epsrel=1e-12)[0]
CHECK_CLOSE(pfa_os_check, 1e-6, 1e-12, "survival-integral route gives 1e-6 for a 16th noise cell")
CHECK(0.5 < math.sqrt(relvar_ca / NW) < 2, "CA conditional MC over the windows: exact s.e. about the value itself")
CHECK(abs(c_os.mean() - pfa_os_exact) < se_os, "OS conditional MC within one s.e. of the exact value")

# =============================================================================
# 5.4 The empirical distribution function and density estimates
# =============================================================================

example("5.22", "The empirical distribution at four points")
xs, Fn = statkit.ecdf(x)
print("   x       F_n(x)    F(x)     binomial s.e. sqrt(F(1-F)/n)")
for t in (0.1, LN2, 1.0, 3.0):
    fn_t = float(np.searchsorted(xs, t, side="right") / N)
    f_t = float(expcdf(t))
    se = math.sqrt(f_t * (1 - f_t) / N)
    print(f" {t:6.4f}   {fn_t:.4f}    {f_t:.4f}    {se:.4f}")
    CHECK_CLOSE(fn_t, float(np.mean(x <= t)), 1e-15, "F_n by counting")
    CHECK_CLOSE(fn_t, f_t, 3 * se, f"F_n({t:.4f}) = F within 3 s.e.")
CHECK(np.all(np.diff(xs) >= 0) and Fn[0] == 1 / N and Fn[-1] == 1.0, "ecdf: sorted, steps 1/n up to 1")

example("5.23", "The Kolmogorov-Smirnov distance of the noise sample")
d_n = statkit.ks_statistic(x, expcdf)
fx = expcdf(xs)
i_up = int(np.argmax(Fn - fx))
i_dn = int(np.argmax(fx - (Fn - 1 / N)))
ks = stats.kstest(x, "expon")
print(f"D_n = {d_n:.4f}; D+ = {np.max(Fn - fx):.4f} at x = {xs[i_up]:.4f}, D- = {np.max(fx - (Fn - 1 / N)):.4f} at x = {xs[i_dn]:.4f}")
print(f"scipy.stats.kstest: D = {ks.statistic:.4f}, p-value {ks.pvalue:.2f}")
CHECK_CLOSE(d_n, ks.statistic, 1e-12, "ks_statistic vs scipy")
grid = np.sort(np.concatenate([xs, xs - 1e-12]))
fn_grid = np.searchsorted(xs, grid, side="right") / N
CHECK_CLOSE(d_n, np.max(np.abs(fn_grid - expcdf(grid))), 1e-9, "D by brute force on both sides of the jumps")

example("5.24", "The DKW band and its coverage")
eps = statkit.dkw_epsilon(N, 0.95)
cov_exact = float(stats.kstwo.cdf(eps, N))
reps5 = np.sort(np.random.default_rng(505).exponential(1.0, (2000, N)), axis=1)
fr = expcdf(reps5)
ii = np.arange(1, N + 1)
d_reps = np.maximum(np.max(ii / N - fr, axis=1), np.max(fr - (ii - 1) / N, axis=1))
cov_mc = float(np.mean(d_reps <= eps))
asym = float(stats.kstwobign.cdf(eps * math.sqrt(N)))
pw = stats.norm.ppf(0.975) * 0.5 / math.sqrt(N)
print(f"n = {N}: eps = sqrt(ln(2/0.05)/(2n)) = {eps:.6f}; noise sample D = {d_n:.4f} < eps")
print(f"coverage of the band: exact (finite-n Kolmogorov) {cov_exact:.4f}, asymptotic {asym:.4f}, Monte Carlo {cov_mc:.4f} (2000 samples, seed 505)")
print(f"pointwise 95 % half-width at F = 1/2: 1.96 x 0.5/sqrt(n) = {pw:.4f}")
CHECK_CLOSE(eps, math.sqrt(math.log(40) / (2 * N)), 1e-15, "eps formula")
CHECK_CLOSE(eps, 0.042947, 5e-7, "0.042947")
CHECK(d_n < eps, "noise sample inside the band")
CHECK(cov_exact >= 0.95, "DKW band conservative")
CHECK_CLOSE(cov_mc, cov_exact, 3 * math.sqrt(cov_exact * (1 - cov_exact) / 2000), "MC coverage (3 s.e.)")
CHECK_CLOSE(2 * math.exp(-2 * N * eps * eps), 0.05, 1e-12, "2 e^{-2 n eps^2} = 0.05")

example("5.25", "A contaminated background passes the test")
mix_cdf = lambda t: 1 - 0.99 * np.exp(-t) - 0.01 * np.exp(-t / 10)   # noqa: E731
x_star = math.log(10) / 0.9
sup_exact = 0.01 * (math.exp(-x_star / 10) - math.exp(-x_star))
g = np.linspace(0, 50, 500_001)
sup_grid = float(np.max(np.abs(mix_cdf(g) - expcdf(g))))
rng = np.random.default_rng(506)
ymix_flag = rng.random(N) < 0.01
ymix = np.where(ymix_flag, 10.0, 1.0) * rng.exponential(1.0, N)
d_mix = statkit.ks_statistic(ymix, expcdf)
p_mix = stats.kstest(ymix, "expon").pvalue
print(f"background: 99 % noise, 1 % clutter 10 dB up (mean power 10)")
print(f"sup |F_mix - F_exp| = 0.01 (e^(-x/10) - e^(-x)) at x = ln 10/0.9 = {x_star:.4f}: {sup_exact:.6f}")
print(f"1000 cells (seed 506), {int(np.sum(ymix_flag))} of them clutter: KS distance D = {d_mix:.4f} < eps = {eps:.4f}; p-value {p_mix:.2f}")
CHECK_CLOSE(sup_exact, sup_grid, 1e-9, "sup by grid search")
CHECK(d_mix < eps, "contaminated sample inside the band")
CHECK(p_mix > 0.05, "KS test does not reject")
CHECK_CLOSE(sup_exact, 0.01 * 0.9 * 10 ** (-1 / 9), 1e-15, "sup = 0.009 x 10^(-1/9)")

example("5.26", "The tail where the threshold lives")
pfa_mix = 0.99e-6 + 0.01 * math.exp(-T6 / 10)
n_band = math.log(40) / (2 * 1e-14)
cnt = int(np.sum(ymix > T6))
print(f"threshold T = ln 1e6 = {T6:.4f}, set for clean noise")
print(f"P(X > T): clean 1.0000e-06, contaminated {pfa_mix:.4e} = {pfa_mix / 1e-6:.0f} times the design")
print(f"cells of the seed-506 sample above T: {cnt} (expected {N * pfa_mix:.2f})")
print(f"a 95 % DKW band of half-width 1e-7 needs n = ln 40/(2 x 1e-14) = {n_band:.3g} cells")
CHECK_CLOSE(pfa_mix, 1 - mix_cdf(T6), 1e-15, "P_fa by the cdf")
CHECK_CLOSE(pfa_mix, 2.5129e-3, 1e-7, "2.5129e-3")
CHECK(round(pfa_mix / 1e-6) == 2513, "2513 times")
CHECK(statkit.dkw_epsilon(math.ceil(n_band)) <= 1e-7 < statkit.dkw_epsilon(math.ceil(n_band) // 2), "n for 1e-7")

example("5.27", "A kernel density estimate integrates to one")
z = np.random.default_rng(508).standard_normal(N)
gz = np.linspace(-6, 6, 2001)
hz = statkit.silverman_bandwidth(z)
fz = statkit.kde(z, gz, hz)
area = float(np.trapezoid(fz, gz))
counts, edges = np.histogram(z, bins=np.arange(-4, 4.01, 0.5))
print(f"1000 standard normals (seed 508): Silverman h = {hz:.4f}")
print(f"  integral of the KDE over [-6, 6]: {area:.8f}")
print(f"  KDE at 0: {statkit.kde(z, [0.0], hz)[0]:.4f}; histogram (bin 0.5) at [0, 0.5): {counts[8] / (N * 0.5):.4f}; phi(0) = {stats.norm.pdf(0):.4f}")
CHECK_CLOSE(area, 1.0, 1e-6, "KDE integrates to 1")
CHECK_CLOSE(hz, 1.06 * z.std(ddof=1) * N ** -0.2, 1e-14, "Silverman formula")
eh0 = stats.norm.pdf(0, scale=math.sqrt(1 + hz * hz))
CHECK_CLOSE(statkit.kde(z, [0.0], hz)[0], eh0, 3 * math.sqrt(stats.norm.pdf(0) / (2 * math.sqrt(math.pi)) / (N * hz)),
            "KDE at 0 vs its expectation N(0, 1 + h^2) (3 s.e.)")
CHECK_CLOSE(statkit.kde(z, [0.3], hz)[0], np.mean(stats.norm.pdf((0.3 - z) / hz)) / hz, 1e-14, "kde by hand")

example("5.28", "The bandwidth: Silverman's rule and the noise power")
h = statkit.silverman_bandwidth(x)
rk = 1 / (2 * math.sqrt(math.pi))
rf2 = integrate.quad(lambda t: (stats.norm.pdf(t) * (t * t - 1)) ** 2, -np.inf, np.inf)[0]
c_opt = optimize.minimize_scalar(lambda c: rk / c + c ** 4 / 4 * rf2, bounds=(0.1, 3), method="bounded",
                                 options={"xatol": 1e-12}).x
mean_kde = lambda t: math.exp(h * h / 2 - t) * stats.norm.cdf(t / h - h)  # noqa: E731
fhat = statkit.kde(x, [0.0, 1.0], h)
print(f"Gaussian reference: R(K) = 1/(2 sqrt pi) = {rk:.6f}, R(phi'') = 3/(8 sqrt pi) = {rf2:.6f}")
print(f"  AMISE optimum h = c sigma n^(-1/5): numerical c = {c_opt:.4f}, (4/3)^(1/5) = {(4 / 3) ** 0.2:.4f}")
print(f"noise sample (seed 501): Silverman h = 1.06 s n^(-1/5) = {h:.4f}")
print(f"at x = 1: f = {math.exp(-1):.4f}, E f_hat = {mean_kde(1.0):.4f} (f(1)(1 + h^2/2) = {math.exp(-1) * (1 + h * h / 2):.4f}), KDE {fhat[1]:.4f}")
print(f"  s.e. sqrt(f R(K)/(n h)) = {math.sqrt(math.exp(-1) * rk / (N * h)):.4f}")
CHECK_CLOSE(rf2, 3 / (8 * math.sqrt(math.pi)), 1e-10, "R(phi'') = 3/(8 sqrt pi)")
CHECK_CLOSE(c_opt, (4 / 3) ** 0.2, 1e-6, "AMISE constant")
CHECK_CLOSE(h, 0.2511, 5e-5, "h = 0.2511")
CHECK_CLOSE(mean_kde(1.0), integrate.quad(lambda t: stats.norm.pdf((1 - t) / h) / h * math.exp(-t), 0, np.inf)[0],
            1e-10, "E f_hat(1) closed form vs quadrature")
CHECK_CLOSE(fhat[1], mean_kde(1.0), 3 * math.sqrt(math.exp(-1) * rk / (N * h)), "KDE at 1 (3 s.e.)")
CHECK_CLOSE(mean_kde(1.0), math.exp(-1) * (1 + h * h / 2), 2e-4, "leading bias h^2 f''/2")

example("5.29", "The boundary at zero")
e0 = mean_kde(0.0)
e0q = integrate.quad(lambda t: stats.norm.pdf(t / h) / h * math.exp(-t), 0, np.inf)[0]
ek2 = integrate.quad(lambda t: (stats.norm.pdf(t / h) / h) ** 2 * math.exp(-t), 0, np.inf)[0]
se0 = math.sqrt((ek2 - e0 ** 2) / N)
print(f"f(0) = 1; E f_hat(0) = e^(h^2/2) Q(h) = {e0:.4f} (quadrature {e0q:.4f}); KDE {fhat[0]:.4f} +- {se0:.4f}")
print(f"reflected about 0: 2 f_hat(0) = {2 * fhat[0]:.4f}; its expectation {2 * e0:.4f}; 1 - h sqrt(2/pi) = {1 - h * math.sqrt(2 / math.pi):.4f}")
for hh in (0.05, 0.1, 0.2511, 0.5):
    print(f"  h = {hh:6.4f}: E f_hat(0) = {math.exp(hh * hh / 2) * stats.norm.sf(hh):.4f}, reflected {2 * math.exp(hh * hh / 2) * stats.norm.sf(hh):.4f}")
CHECK_CLOSE(e0, e0q, 1e-10, "E f_hat(0) closed form vs quadrature")
CHECK_CLOSE(fhat[0], e0, 3 * se0, "KDE at 0 (3 s.e.)")
CHECK_CLOSE(2 * e0, 1 - h * math.sqrt(2 / math.pi), 0.035, "reflected: 1 - h sqrt(2/pi) to O(h^2)")
CHECK_CLOSE(math.exp(1e-6 / 2) * stats.norm.sf(1e-3), 0.5, 1e-3, "h -> 0: E f_hat(0) -> 1/2")

# =============================================================================
# Exercise answers
# =============================================================================
# =============================================================================
# Numbers the chapter's prose states about the examples (checked, not printed)
# =============================================================================
r1 = lambda v, d: round(v, d)                            # noqa: E731
CHECK(r1((1 - xbar) / (1 / math.sqrt(N)), 2) == 0.17, "5.1: mean 0.17 s.e. low")
CHECK(r1(1 - s2, 2) == 0.11 and r1((1 - s2) / math.sqrt(8 / N), 1) == 1.2, "5.1: variance 0.11 low, 1.2 s.e.")
CHECK(r1(1 - v0.mean() / v1.mean(), 2) == 0.06 and r1(v1.std(ddof=1), 2) == 0.71, "5.2: 6 % low; 71 %")
CHECK(r1(1 / math.sqrt(2 * (R - 1)), 3) == 0.016, "replicate s.e. of an sd: 1.6 %")
CHECK(r1(3 / math.sqrt(N) * 1, 2) == 0.09 and r1(1 / math.sqrt(N), 2) == 0.03, "5.3: +-3 % and +-9 % (s.e. of s^2 0.0894)")
CHECK(r1(math.sqrt(8), 2) == 2.83, "sqrt 8 = 2.83")
mu12 = round(math.factorial(12) * sum((-1) ** j / math.factorial(j) for j in range(13)))
CHECK_CLOSE(integrate.quad(lambda t: (t - 1) ** 12 * math.exp(-t), 0, np.inf, epsabs=1e-6)[0], mu12, 1e-9, "mu12 of Exp(1)")
CHECK(1e8 < mu12 < 1e9, "mu12 in the hundreds of millions")
CHECK(r1(se_db / math.sqrt(R), 3) == 0.003 and r1(abs(-(10 / math.log(10)) / (2 * N)), 3) == 0.002, "5.4: 0.003 and 0.002 dB")
CHECK(r1(10 / math.log(10) / 4, 1) == 1.1, "16 cells: +-1.1 dB")
CHECK(r1(math.sqrt(2 / N), 3) == 0.045, "laser Fano +-0.045")
CHECK_CLOSE(3 * math.sqrt(2 / 1800), 0.1, 1e-12, "1800 windows for 3 s.e. at 0.1")
CHECK(r1(ft.std(ddof=1) / se_th - 1, 2) == 0.02, "thermal sd 2 % above")
CHECK(r1((med - LN2) / (1 / math.sqrt(N)), 2) == 0.71 and r1(1 - med_reps.std(ddof=1) * math.sqrt(N), 2) == 0.02, "5.8")
CHECK(abs(i_q.std(ddof=1) - 1 / math.sqrt(2)) < 1 / math.sqrt(2) / math.sqrt(2 * N), "5.9: sd within 1 s.e.")
CHECK(abs(c_gauss * statkit.mad(i_q) - 1 / math.sqrt(2)) < se_madg, "5.9: MAD within 1 s.e.")
CHECK(i_bad.std(ddof=1) / i_q.std(ddof=1) > 4 and r1(statkit.mad(i_bad) / statkit.mad(i_q) - 1, 3) == 0.005, "5.9: x4, 0.5 %")
CHECK(r1(abs(mad_x - D_MAD) / math.sqrt(nvar_mad / N), 2) == 0.06, "5.10: 0.06 s.e.")
print_mad_gap = 1 - mad_reps.std(ddof=1) / math.sqrt(nvar_mad / N)
CHECK(abs(print_mad_gap - 0.017) < 6e-4, "5.10: 1.7 %% below (%.4f)", print_mad_gap)
CHECK(r1(1 / LN2 ** 2, 3) == 2.081 and r1(nvar_mad / D_MAD ** 2, 3) == 2.135, "5.11: 2.081, 2.135")
CHECK(r1(med / LN2 - xbar, 3) == 0.038 and r1(1 / math.sqrt(LN2 ** 2), 2) == 1.44, "5.11: 0.038, 1.44")
CHECK(all(abs(v.std(ddof=1) / math.sqrt(nvar[k] / N) - 1) < 0.03 for k, v in est.items()), "5.11: within 3 %")
CHECK(r1(2 / math.pi, 3) == 0.637, "2/pi")
CHECK(r1(float(np.sum(1 / np.arange(1, 10 ** 6 + 1))), 0) == 14, "H_1e6 ~ 14")
CHECK(r1(math.pi / math.sqrt(6), 2) == 1.28 and r1((h1000 - x.max()) / math.sqrt(sum(1 / j ** 2 for j in range(1, 1001))), 1) == 1.3,
      "5.14: pi/sqrt6, 1.3 sd")
CHECK(r1(c_max * math.sqrt(NW), 1) == 1.8, "5.15: 1.8 s.e.")
CHECK(r1(e12, 2) == 1.30 and r1(math.sqrt(v12) / e12, 2) == 0.31, "5.16: 1.30, 31 %")
CHECK(r1(10 * math.log10(alpha * e12 / alpha_ca), 2) == 0.93, "5.17: 0.93 dB")
for a_, po_, so_ in ((2.0, os_cfar.pfa(2.0), float(np.mean(stat_os > 2.0))),):
    CHECK(2.4 < (po_ - so_) / math.sqrt(po_ * (1 - po_) / NW) < 2.6, "5.18: about 2.5 s.e. low (OS)")
pc2 = (1 + 2 / 16) ** -16
CHECK(2.4 < (pc2 - float(np.mean(stat_ca > 2.0))) / math.sqrt(pc2 * (1 - pc2) / NW) < 2.7, "5.18: about 2.5 s.e. low (CA)")
CHECK(r1(1 + big, 1) == 317.2, "317.2")
CHECK(r1(1e-6 / pfa_ca_int, 0) == 184 and r1(1e-6 / pfa_os_exact, 1) == 2.7, "5.21: 184 and 2.7")
CHECK(r1((expcdf(0.1) - 0.079) / math.sqrt(expcdf(0.1) * (1 - expcdf(0.1)) / N), 1) == 1.7, "5.22: 1.7 s.e.")
CHECK(r1(eps / pw, 2) == 1.39 and r1(cov_exact - 0.95, 4) == 0.0014, "5.24: 1.39, 0.0014")
CHECK(r1(eps / sup_exact, 0) == 6, "5.25: six times")
CHECK(r1(eh0, 4) == 0.3856, "5.27: 0.3856")
se_z0 = math.sqrt(stats.norm.pdf(0) / (2 * math.sqrt(math.pi)) / (N * hz))
CHECK(r1((statkit.kde(z, [0.0], hz)[0] - eh0) / se_z0, 1) == 0.9, "5.27: 0.9 s.e.")
CHECK(r1(mean_kde(1.0) / math.exp(-1) - 1, 2) == 0.03 and r1((fhat[1] - mean_kde(1.0)) / math.sqrt(math.exp(-1) * rk / (N * h)), 1) == 0.7,
      "5.28: 3 %, 0.7 s.e.")

print("\n--- Exercise answers")
# 5.1 the identity behind Bessel's correction, on the noise sample
lhs = np.sum((x - xbar) ** 2)
print("5.1  sum (x - xbar)^2 = sum (x - mu)^2 - n (xbar - mu)^2, so E = n sigma^2 - sigma^2")
CHECK_CLOSE(lhs, np.sum((x - 1) ** 2) - N * (xbar - 1) ** 2, 1e-10, "Ex 5.1 identity")
# 5.2
raw = [math.factorial(j) for j in range(5)]
mu4_mom = raw[4] - 4 * raw[3] * 1 + 6 * raw[2] * 1 - 4 * raw[1] * 1 + 1
print(f"5.2  mu4 of Exp(1) = 24 - 4*6 + 6*2 - 4 + 1 = {mu4_mom}; s.e. of s^2 at n = 1000: sqrt(8/n) = {math.sqrt(8 / N):.4f}")
CHECK(mu4_mom == 9, "Ex 5.2 mu4 = 9")
# 5.3
n_mean = math.ceil(1 / 0.01 ** 2)
n_var = math.ceil(8 / 0.01 ** 2)
n_gauss = math.ceil(2 / 0.01 ** 2 + 1)
print(f"5.3  1 % s.e. on the noise power: mean of powers n = {n_mean}, s^2 of powers n = {n_var}, s^2 of I samples n = {n_gauss}")
CHECK(n_var == 8 * n_mean and n_gauss == 20001, "Ex 5.3")
# 5.4
n_db = math.ceil((10 / math.log(10) / 0.1) ** 2)
print(f"5.4  0.1 dB s.e.: n = (4.343/0.1)^2 -> {n_db} cells")
CHECK(n_db == 1887 and 10 / math.log(10) / math.sqrt(n_db) <= 0.1, "Ex 5.4")
CHECK(round((10 / math.log(10) / 0.1) ** 2, 1) == 1886.1 and round(10 / math.log(10) * 10, 3) == 43.429, "Ex 5.4: (43.429)^2 = 1886.1")
# 5.5
print(f"5.5  thermal Fano to +-0.1: n = 120/0.01 = {120 / 0.1 ** 2:.0f} windows; coherent: {2 / 0.1 ** 2:.0f}")
CHECK_CLOSE(120 / 0.1 ** 2, 12000, 1e-12, "Ex 5.5")
# 5.6 number state |8> detected with efficiency 1/2: Binomial(8, 1/2)
b3 = 8 * 0.5 * 0.5 * (1 - 2 * 0.5)
b4 = 8 * 0.25 * (1 + 3 * (8 - 2) * 0.25)
nv_bin = fano_nvar(4.0, 2.0, b3, b4)
pk = stats.binom.pmf(np.arange(9), 8, 0.5)
rng = np.random.default_rng(511)
fb = np.array([statkit.fano_factor(rng.binomial(8, 0.5, N)) for _ in range(2000)])
print(f"5.6  Binomial(8, 1/2): F = 1/2, mu3 = {b3:.0f}, mu4 = {b4:.0f}, n Var F = {nv_bin:.5f}; s.e. at n = 1000 {math.sqrt(nv_bin / N):.4f};"
      f" (1 - 1/2)/s.e. = {0.5 / math.sqrt(nv_bin / N):.0f}")
CHECK_CLOSE(b4, float(np.sum((np.arange(9) - 4) ** 4 * pk)), 1e-12, "Ex 5.6 mu4 by direct sum")
CHECK_CLOSE(b3, float(np.sum((np.arange(9) - 4) ** 3 * pk)), 1e-12, "Ex 5.6 mu3 by direct sum")
CHECK_CLOSE(nv_bin, 15 / 32, 1e-14, "Ex 5.6 n Var F = 15/32")
CHECK_CLOSE(fb.std(ddof=1), math.sqrt(nv_bin / N), sd_tol(math.sqrt(nv_bin / N), 2000), "Ex 5.6 Monte Carlo sd (seed 511)")
# 5.7 breakdown points
print("5.7  finite-sample breakdown: mean 1/n, median 500/1000 = 1/2, x_(12) of 16 upward 5/16, 10 % trimmed mean ~0.1")
y5 = np.sort(w[0]).copy(); y5[-4:] = 1e9
y6 = np.sort(w[0]).copy(); y6[-5:] = 1e9
CHECK(np.sort(y5)[11] < 10 and np.sort(y6)[11] == 1e9, "Ex 5.7 x_(12): 4 survive, 5 break")
# 5.8
print(f"5.8  Gaussian: median efficiency 2/pi = {2 / math.pi:.4f}; Cauchy median s.e. pi/(2 sqrt n) = {math.pi / (2 * math.sqrt(N)):.4f} at n = 1000")
CHECK_CLOSE(4 * stats.norm.pdf(0) ** 2, 2 / math.pi, 1e-14, "Ex 5.8 Gaussian")
CHECK_CLOSE(1 / (2 * stats.cauchy.pdf(0)), math.pi / 2, 1e-14, "Ex 5.8 Cauchy")
# 5.9 the 0.9 quantile
q90 = np.quantile(reps, 0.9, axis=1)
se_q = math.sqrt(0.9 * 0.1 / 0.1 ** 2 / N)
print(f"5.9  0.9-quantile of Exp(1): ln 10 = {math.log(10):.4f}, n Var = p(1-p)/f^2 = 9, s.e. {se_q:.4f}; replicates (seed 502) sd {q90.std(ddof=1):.4f}")
CHECK_CLOSE(q90.std(ddof=1), se_q, sd_tol(se_q, R), "Ex 5.9 quantile sd (3 s.e.)")
CHECK_CLOSE(0.9 * 0.1 / math.exp(-math.log(10)) ** 2, 9.0, 1e-12, "Ex 5.9 n Var")
# 5.10
print(f"5.10 asinh(1/2) = ln((1 + sqrt 5)/2) = {D_MAD:.10f}; sigma^2 = MAD/{D_MAD:.4f}")
CHECK_CLOSE(D_MAD, math.log((1 + math.sqrt(5)) / 2), 1e-15, "Ex 5.10")
# 5.11 Gaussian MAD efficiency
dg = stats.norm.ppf(0.75)
nv_g = c_gauss ** 2 / (16 * stats.norm.pdf(dg) ** 2)
print(f"5.11 N(0, 1): MAD = {dg:.4f}; n Var(1.4826 MAD) = {nv_g:.4f}; efficiency vs s (n Var s = 1/2): {0.5 / nv_g:.4f}")
zz = np.random.default_rng(512).standard_normal((2000, N))
madz = c_gauss * mad_rows(zz)
CHECK_CLOSE(madz.std(ddof=1), math.sqrt(nv_g / N), sd_tol(math.sqrt(nv_g / N), 2000), "Ex 5.11 Monte Carlo (seed 512)")
CHECK_CLOSE(nv_g, 1.3605, 5e-5, "Ex 5.11 1.3605")
# 5.12 median of a contaminated window
eps_c = 0.1
m_c = math.log(2 * (1 - eps_c) / (1 - 2 * eps_c))
m_root = optimize.brentq(lambda t: (1 - eps_c) * (-math.expm1(-t)) - 0.5, 0, 5)
print(f"5.12 10 % of cells at +infinity: median -> ln(2(1-e)/(1-2e)) = {m_c:.4f}; median/ln 2 = {m_c / LN2:.4f} ({10 * math.log10(m_c / LN2):.2f} dB)")
CHECK_CLOSE(m_c, m_root, 1e-12, "Ex 5.12 root")
CHECK_CLOSE(m_c, math.log(2.25), 1e-14, "Ex 5.12 ln 2.25")
# 5.13
print(f"5.13 uniform order statistics: E U_(k) = k/(n + 1); 12 of 16: {12 / 17:.4f}")
CHECK_CLOSE(integrate.quad(lambda u: u * stats.beta.pdf(u, 12, 5), 0, 1)[0], 12 / 17, 1e-12, "Ex 5.13")
# 5.14
print(f"5.14 20 atoms: first click Exp(mean tau/20); P(none before tau/10) = e^-2 = {math.exp(-2):.4f}")
CHECK_CLOSE((math.exp(-0.1)) ** 20, math.exp(-2), 1e-15, "Ex 5.14")
# 5.15
p_scan = -math.expm1(1e6 * math.log1p(-1e-6))
print(f"5.15 1e6 cells at 1e-6: expected false alarms 1, P(at least one) = {p_scan:.4f} (1 - 1/e = {1 - math.exp(-1):.4f})")
CHECK_CLOSE(p_scan, 1 - math.exp(-1), 1e-6, "Ex 5.15")
# 5.16
m16 = statkit.exp_order_stat_mean(8, 16) + 1 / 16
v16 = sum(1 / j ** 2 for j in range(9, 17)) + 1 / 256
eff16 = (1 / 16) / (v16 / m16 ** 2)
med16 = 0.5 * (ws[:, 7] + ws[:, 8])
print(f"5.16 16-cell median: E = {m16:.4f}, Var = {v16:.5f}; efficiency vs the mean {eff16:.3f} (large n: {LN2 ** 2:.3f})")
CHECK_CLOSE(med16.mean(), m16, 3 * math.sqrt(v16 / NW), "Ex 5.16 mean (MC)")
s4m = float(np.mean((med16 - med16.mean()) ** 4))
CHECK_CLOSE(med16.var(ddof=1), v16, 3 * math.sqrt((s4m - v16 ** 2) / NW), "Ex 5.16 var (MC)")
CHECK_CLOSE(m16, rows[1][2], 1e-14, "Ex 5.16 mean = Example 5.19's clean median")
# 5.17
v_max = sum(1 / j ** 2 for j in range(1, 17))
print(f"5.17 max of 16: E = H_16 = {h16:.4f}, Var = sum 1/j^2 = {v_max:.4f}; Monte Carlo {ws[:, 15].mean():.4f}, {ws[:, 15].var(ddof=1):.4f}")
CHECK_CLOSE(h16, statkit.exp_order_stat_mean(16, 16), 1e-14, "Ex 5.17 mean")
CHECK_CLOSE(ws[:, 15].var(ddof=1), v_max, 0.03 * v_max, "Ex 5.17 var (3 %)")
# 5.18
print(f"5.18 k/n -> 3/4: -ln(1 - 3/4) = ln 4 = {math.log(4):.4f} vs 1.2974 at n = 16; n = 1600, k = 1200: {statkit.exp_order_stat_mean(1200, 1600):.4f}")
CHECK_CLOSE(statkit.exp_order_stat_mean(1200, 1600), math.log(4), 1e-3, "Ex 5.18")
# 5.19
a8 = statkit.OSCFAR(16, 8).threshold(1e-6)
a14 = statkit.OSCFAR(16, 14).threshold(1e-6)
print(f"5.19 k = 8: alpha = {a8:.3f}, mean threshold {a8 * statkit.exp_order_stat_mean(8, 16):.2f};"
      f" k = 14: alpha = {a14:.3f}, mean threshold {a14 * statkit.exp_order_stat_mean(14, 16):.2f}")
CHECK_CLOSE(statkit.OSCFAR(16, 8).pfa(a8), 1e-6, 1e-15, "Ex 5.19 k = 8")
CHECK_CLOSE(statkit.OSCFAR(16, 14).pfa(a14), 1e-6, 1e-15, "Ex 5.19 k = 14")
# 5.20
gate16 = statkit.OSCFAR(16, 8).pfa(16.0)
print(f"5.20 median gate |X|^2 > 16 x_(8) of 16: P_fa = {gate16:.4e}; N -> inf: 2^-16 = {2 ** -16:.4e} ({gate16 / 2 ** -16:.0f} times more)")
CHECK_CLOSE(gate16, 1.2236e-3, 1e-7, "Ex 5.20 (radar-engineering Example 9.22)")
# 5.21 two strong interferers
rise2 = 10 * math.log10(1 + 2 * big / 16)
e12_two = statkit.exp_order_stat_mean(12, 14)
print(f"5.21 two 25 dB interferers: CA threshold rise {rise2:.2f} dB; x_(12) -> 12th of 14 clean: H_14 - H_2 = {e12_two:.4f} ({e12_two / e12:.3f} x clean)")
CHECK_CLOSE(e12_two, sum(1 / j for j in range(3, 15)), 1e-14, "Ex 5.21 H14 - H2")
ww2 = w.copy(); ww2[:, :2] *= 1 + big
CHECK_CLOSE(np.sort(ww2, axis=1)[:, 11].mean(), e12_two, 3 * np.sort(ww2, axis=1)[:, 11].std(ddof=1) / math.sqrt(NW) + 0.003,
            "Ex 5.21 Monte Carlo (25 dB is near the strong limit)")
# 5.22
print(f"5.22 rank test: P(CUT is the largest of 17) = 1/17 = {1 / 17:.4f}")
CHECK_CLOSE(np.mean(cut > w.max(axis=1)), 1 / 17, 3 * math.sqrt((1 / 17) * (16 / 17) / NW), "Ex 5.22 MC")
# 5.23
n_dkw = math.ceil(math.log(40) / (2 * 0.01 ** 2))
print(f"5.23 DKW half-width 0.01 at 95 %: n = {n_dkw}")
CHECK(statkit.dkw_epsilon(n_dkw) <= 0.01 < statkit.dkw_epsilon(n_dkw - 1), "Ex 5.23")
# 5.25
c_det = statkit.dkw_epsilon(N) / (sup_exact / 0.01)
print(f"5.25 clutter fraction whose sup distance reaches eps at n = 1000: c = {c_det:.4f}")
CHECK_CLOSE(c_det * 0.9 * 10 ** (-1 / 9), statkit.dkw_epsilon(N), 1e-12, "Ex 5.25")
# 5.26
t_new = optimize.brentq(lambda t: 0.99 * math.exp(-t) + 0.01 * math.exp(-t / 10) - 1e-6, 10, 200)
print(f"5.26 threshold for 1e-6 in the mixture: T = {t_new:.4f} (10 ln 1e4 = {10 * math.log(1e4):.4f}), {10 * math.log10(t_new / T6):.2f} dB above ln 1e6")
CHECK_CLOSE(t_new, 10 * math.log(1e4), 1e-6, "Ex 5.26")
# 5.27
print(f"5.27 bias at x = 1: h^2 f(1)/2 = {math.exp(-1) * h * h / 2:.4f}; exact {mean_kde(1.0) - math.exp(-1):.4f}; s.e. {math.sqrt(math.exp(-1) * rk / (N * h)):.4f}")
CHECK_CLOSE(mean_kde(1.0) - math.exp(-1), math.exp(-1) * h * h / 2, 2e-4, "Ex 5.27")
# 5.28
print(f"5.28 reflected boundary: E 2 f_hat(0) = 1 - h sqrt(2/pi) + O(h^2); sqrt(2/pi) = {math.sqrt(2 / math.pi):.4f}")
hs = 1e-3
CHECK_CLOSE((1 - 2 * math.exp(hs * hs / 2) * stats.norm.sf(hs)) / hs, math.sqrt(2 / math.pi), 1e-3, "Ex 5.28 slope")
# 5.29
h_exp = (rk / (0.5 * N)) ** 0.2
print(f"5.29 interior AMISE for Exp(1), R(f'') = 1/2: h = (R(K)/(R(f'') n))^(1/5) = {h_exp:.4f} vs Silverman {h:.4f}")
CHECK_CLOSE(integrate.quad(lambda t: math.exp(-2 * t), 0, np.inf)[0], 0.5, 1e-12, "Ex 5.29 R(f'')")

sys.exit(book_finish(5))
