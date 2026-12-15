"""ch07.py - the worked examples of Chapter 7, Fisher Information and the
Cramér-Rao Bound.

Prints the output quoted in book/07-cramer-rao.md and checks every number the
chapter states against an independent value: a closed form, a numerical
derivative, a quadrature, an exact sum over a binomial law, a second
construction of the same matrix, or a seeded Monte Carlo run.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, BELOW, ABOVE, book_finish
import statkit

from scipy import integrate, stats

C_LIGHT = 3e8                    # m/s, the value the course uses for c
TH = math.pi / 3                 # the running qubit's polar angle
N_SHOTS = 1000
FS, TAU, BW, NFFT = 4e6, 10e-6, 1e6, 255      # the running pulses
N_P, T_P, F_D = 32, 1e-3, 230.0               # the running Doppler dwell


def central(f, x, h):
    """First derivative by a central difference."""
    return (f(x + h) - f(x - h)) / (2 * h)


def second(f, x, h):
    """Second derivative by a central difference."""
    return (f(x + h) - 2 * f(x) + f(x - h)) / (h * h)


def bernoulli_fisher(p_of, theta, h=1e-6):
    """(dp/dθ)²/(p(1 − p)) with a numerical derivative."""
    p, dp = p_of(theta), central(p_of, theta, h)
    return dp * dp / (p * (1 - p))


def p_up(theta, axis=(0.0, 0.0, 1.0)):
    """Born probability of "up" along axis for a pure state at polar angle theta (azimuth 0)."""
    return statkit.born_probability([math.sin(theta), 0.0, math.cos(theta)], axis)


def binom_pmf(n, p):
    k = np.arange(n + 1)
    return k, stats.binom.pmf(k, n, p)


def theta_score(k, n, th):
    """Score of k ups in n z-basis shots about θ: d/dθ [k ln cos²(θ/2) + (n−k) ln sin²(θ/2)]."""
    return -k * math.tan(th / 2) + (n - k) / math.tan(th / 2)


def shift(s_pad, tau, fs):
    """Circular, band-limited delay of s_pad by tau seconds on its FFT grid."""
    f = np.fft.fftfreq(len(s_pad), 1 / fs)
    return np.fft.ifft(np.fft.fft(s_pad) * np.exp(-2j * np.pi * f * tau))


def pad(s, n=NFFT):
    out = np.zeros(n, dtype=complex)
    out[: len(s)] = s
    return out


def beta_sinc(s, fs):
    """rms bandwidth of the sinc interpolant of s, from -R''(m) of the sinc kernel:
    pi²/3 at m = 0 and 2(-1)^m/m² elsewhere (time domain, a second method)."""
    m = np.subtract.outer(np.arange(len(s)), np.arange(len(s)))
    kern = np.where(m == 0, math.pi**2 / 3, 2.0 * (-1.0) ** m / np.where(m == 0, 1, m) ** 2)
    return fs / (2 * math.pi) * math.sqrt(np.real(np.conj(s) @ kern @ s) / np.vdot(s, s).real)


def fisher_matrix(mu_of, theta, steps, sigma2=1.0):
    """(2/σ²) Re Σ ∂μ*/∂θ_i ∂μ/∂θ_j with central-difference derivatives of μ(θ)."""
    theta = np.asarray(theta, float)
    d = []
    for i, h in enumerate(steps):
        e = np.zeros_like(theta)
        e[i] = h
        d.append((mu_of(theta + e) - mu_of(theta - e)) / (2 * h))
    d = np.array(d)
    return 2 / sigma2 * np.real(np.conj(d) @ d.T)


def schur_first(m):
    """[M⁻¹]_00 through the Schur complement M_00 − M_0r M_rr⁻¹ M_r0 (a second route to the inverse)."""
    return 1.0 / (m[0, 0] - m[0, 1:] @ np.linalg.solve(m[1:, 1:], m[1:, 0]))


# =============================================================================
# 7.1 Score and Fisher information
# =============================================================================

example("7.1", "The score of the noise power has mean zero")
print("exponential power x with mean mu: score u = -1/mu + x/mu^2")
rng = np.random.default_rng(711)
n_mc = 400_000
for mu in (1.0, 2.0):
    x = statkit.Exponential(mu).sample(rng, n_mc)
    u = -1 / mu + x / mu**2
    e_u = integrate.quad(lambda t: (-1 / mu + t / mu**2) * math.exp(-t / mu) / mu, 0, np.inf)[0]
    e_u2 = integrate.quad(lambda t: (-1 / mu + t / mu**2) ** 2 * math.exp(-t / mu) / mu, 0, np.inf)[0]
    print(f"  mu = {mu:.0f}: quadrature |E u| {BELOW(e_u, 1e-10, 'E u = 0 by quadrature')}, E u^2 = {e_u2:.6f} (1/mu^2 = {1 / mu**2:.6f}); "
          f"Monte Carlo ({n_mc} draws) mean {u.mean():+.5f}, var {u.var():.5f}")
    CHECK_CLOSE(e_u, 0.0, 1e-10, "E u = 0 by quadrature")
    CHECK_CLOSE(e_u2, 1 / mu**2, 1e-9, "E u^2 = 1/mu^2 by quadrature")
    CHECK(abs(u.mean()) < 4 / mu / math.sqrt(n_mc), "MC mean of the score within 4 s.e. of 0")
    CHECK(abs(u.var() * mu**2 - 1) < 4 * math.sqrt(8 / n_mc), "MC variance of the score within 4 s.e. of 1/mu^2")

example("7.2", "The likelihood landscape of 1000 shots")
rng = np.random.default_rng(712)
k_obs = int(rng.binomial(N_SHOTS, 0.75))
est = statkit.BornAngleMLE()
th_hat = float(est.fit((k_obs, N_SHOTS)))
ell = lambda t: k_obs * math.log(math.cos(t / 2) ** 2) + (N_SHOTS - k_obs) * math.log(math.sin(t / 2) ** 2)
obs_info = -second(ell, th_hat, 1e-4)
w = 1 / math.sqrt(N_SHOTS)
drops = (ell(th_hat - w) - ell(th_hat), ell(th_hat + w) - ell(th_hat))
print(f"seed 712: k = {k_obs} ups in N = {N_SHOTS} shots; theta_hat = {th_hat:.5f} rad (true {TH:.5f})")
print(f"  |slope of l at theta_hat| {BELOW(central(ell, th_hat, 1e-6), 1e-5, 'score zero at the MLE')}")
print(f"  curvature -l''(theta_hat) = {obs_info:.3f}   (N I = {est.fisher(th_hat, N_SHOTS):.0f})")
print(f"  l(theta_hat -+ 1/sqrt(N)) - l(theta_hat) = {drops[0]:.4f}, {drops[1]:.4f}")
CHECK(abs(central(ell, th_hat, 1e-6)) < 1e-4, "the MLE is a stationary point of l")
CHECK_CLOSE(obs_info, N_SHOTS, 1e-5, "observed information at theta_hat equals N exactly")
CHECK(all(abs(d + 0.5) < 0.01 for d in drops), "l drops by 1/2 one CRB standard deviation from its peak")

# =============================================================================
# 7.1.2 Additivity and reparametrization
# =============================================================================

example("7.3", "Information adds over shots")
for n in (1, 10, 1000):
    k, pmf = binom_pmf(n, 0.75)
    i_p = float(np.sum(pmf * (k / 0.75 - (n - k) / 0.25) ** 2))
    i_t = float(np.sum(pmf * theta_score(k, n, TH) ** 2))
    print(f"  N = {n:4d}: E[u_p^2] = {i_p:10.4f} (N/(p(1-p)) = {n / 0.1875:10.4f});  E[u_theta^2] = {i_t:9.4f}")
    CHECK_CLOSE(i_p, n / 0.1875, 1e-10, "binomial information about p is N/(p(1-p))")
    CHECK_CLOSE(i_t, n, 1e-10, "binomial information about theta is N")

print("noise power in decibels, L = 10 log10 mu (exponential power, one cell)")
lnp_L = lambda x, L: -L * math.log(10) / 10 - x * 10 ** (-L / 10)     # ln p of Exp(mean 10^(L/10))
i_db = (math.log(10) / 10) ** 2
print(f"  I_L = I_mu (dmu/dL)^2 = (ln 10/10)^2 = {i_db:.8f} per cell, for every mu")
for L in (0.0, 10.0, 30.0):
    mu = 10 ** (L / 10)
    q = integrate.quad(lambda x: central(lambda l: lnp_L(x, l), L, 1e-5) ** 2 * math.exp(-x / mu) / mu,
                       0, np.inf, limit=200)[0]
    print(f"  mu = {mu:7.1f} ({L:4.1f} dB): quadrature E[(d ln p/dL)^2] = {q:.8f}")
    CHECK_CLOSE(q, i_db, 1e-7, "information about the power in dB does not depend on mu")
sd16 = 1 / math.sqrt(16 * i_db)
print(f"  16 reference cells: sd of any unbiased dB estimate >= {sd16:.3f} dB (= 10/(ln 10 sqrt 16))")
CHECK_CLOSE(sd16, 10 / math.log(10) / 4, 1e-12, "16-cell bound in dB")

example("7.4", "One shot, one unit of information")
print("theta       p = cos^2(theta/2)   I_p = 1/(p(1-p))   (dp/dtheta)^2   I_theta (numerical)")
for t in (math.pi / 12, math.pi / 6, math.pi / 3, math.pi / 2, 2 * math.pi / 3, 11 * math.pi / 12):
    p = p_up(t)
    dp = central(p_up, t, 1e-6)
    i_num = bernoulli_fisher(p_up, t)
    print(f"  {t:7.4f}   {p:10.6f}          {1 / (p * (1 - p)):10.4f}       {dp * dp:9.6f}     {i_num:.8f}")
    CHECK_CLOSE(i_num, 1.0, 1e-7, "I(theta) = 1 per shot")
    CHECK_CLOSE(p, math.cos(t / 2) ** 2, 1e-15, "born_probability gives cos^2(theta/2)")
CHECK(est.fisher(TH, N_SHOTS) == N_SHOTS, "BornAngleMLE.fisher(theta, N) = N")
print(f"BornAngleMLE().fisher(pi/3, 1000) = {est.fisher(TH, N_SHOTS):.0f}")
p_t = lambda t: math.cos(t / 2) ** 2
lp = {+1: lambda t: math.log(p_t(t)), -1: lambda t: math.log(1 - p_t(t))}
prob = {+1: p_t(TH), -1: 1 - p_t(TH)}
sc = {s_: central(lp[s_], TH, 1e-5) for s_ in (+1, -1)}
e_u2 = sum(prob[s_] * sc[s_] ** 2 for s_ in (+1, -1))
e_curv = -sum(prob[s_] * second(lp[s_], TH, 1e-4) for s_ in (+1, -1))
print(f"at theta = pi/3: score of up {sc[1]:+.6f}, of down {sc[-1]:+.6f}; mean {round(prob[1] * sc[1] + prob[-1] * sc[-1], 6) + 0.0:.6f}")
print(f"  E[u^2] = {e_u2:.8f}, -E[d^2 ln p/dtheta^2] = {e_curv:.8f}")
CHECK_CLOSE(e_u2, 1.0, 1e-8, "E u^2 = 1 for the qubit shot")
CHECK_CLOSE(e_curv, 1.0, 1e-6, "-E[curvature] = 1 for the qubit shot")
CHECK_CLOSE(sc[1], -math.tan(TH / 2), 1e-9, "score of 'up' = -tan(theta/2)")
CHECK_CLOSE(sc[-1], 1 / math.tan(TH / 2), 1e-9, "score of 'down' = cot(theta/2)")
CHECK_CLOSE(prob[1] * sc[1] + prob[-1] * sc[-1], 0.0, 1e-9, "mean score is zero")

# =============================================================================
# 7.2 The Cramér-Rao bound
# =============================================================================

# cov(T, u) = psi' (stated in the text, checked here)
k, pmf = binom_pmf(N_SHOTS, 0.75)
u_t = theta_score(k, N_SHOTS, TH)
T = k / N_SHOTS
cov_T = float(np.sum(pmf * (T - 0.75) * u_t))
th_k = est.fit((k, N_SHOTS))
mean_th = lambda t: float(np.sum(stats.binom.pmf(k, N_SHOTS, math.cos(t / 2) ** 2) * th_k))
cov_th = float(np.sum(pmf * (th_k - mean_th(TH)) * u_t))
dmean = central(mean_th, TH, 1e-4)
CHECK_CLOSE(cov_T, -math.sin(TH) / 2, 1e-10, "cov(k/N, u) = psi'")
CHECK_CLOSE(cov_th, dmean, 1e-6, "cov(theta_hat, u) = d E theta_hat / d theta")

example("7.5", "Four estimators of the noise power from 16 cells")
n_ref = 16


def os_moments(ks, n):
    """Mean and variance of the average of order statistics ks (1-based) of n unit
    exponentials, from Renyi's representation X_(k) = sum_{j<k} E_j/(n - j)."""
    coef = np.zeros(n)
    for kk in ks:
        coef[:kk] += 1.0 / (n - np.arange(kk)) / len(ks)
    return float(coef.sum()), float(np.sum(coef**2))


rows = [("sample mean", list(range(1, 17))), ("median (8th, 9th)", [8, 9]),
        ("12th of 16 (OS-CFAR)", [12]), ("largest (16th)", [16])]
rng = np.random.default_rng(713)
windows = statkit.Exponential(1.0).sample(rng, 200_000 * n_ref).reshape(200_000, n_ref)
srt = np.sort(windows, axis=1)
print(f"unit noise power, n = {n_ref} cells; each estimator divided by its mean to make it unbiased")
print("estimator                 variance   CRB 1/n    efficiency   Monte Carlo variance (seed 713)")
eff = {}
for name, ks in rows:
    m, v = os_moments(ks, n_ref)
    var_u = v / m**2
    eff[name] = (1 / n_ref) / var_u
    mc = srt[:, np.array(ks) - 1].mean(axis=1) / m
    print(f"  {name:22s}  {var_u:8.5f}   {1 / n_ref:7.5f}     {eff[name]:6.4f}       {mc.var():.5f}")
    CHECK(abs(mc.var() / var_u - 1) < 0.01, "MC variance within 1 % of the exact one")
    CHECK(var_u >= 1 / n_ref - 1e-15, "no unbiased estimator beats the CRB")
CHECK_CLOSE(os_moments([12], 16)[0], statkit.exp_order_stat_mean(12, 16), 1e-14, "Renyi mean = exp_order_stat_mean")
CHECK_CLOSE(eff["sample mean"], 1.0, 1e-12, "the sample mean is efficient")

example("7.6", "A biased estimator can beat the unbiased bound")
print("T = c x_bar from n = 16 cells, mu = 1: bias (c - 1), variance c^2/16, biased bound psi'^2/(n I) = c^2/16")
print("    c        variance   bound psi'^2/(nI)   MSE        1/(nI)")
for c in (1.0, 16 / 17, 0.9, 0.8):
    var_c = stats.gamma(16, scale=c / 16).var()
    mse = var_c + (c - 1) ** 2
    print(f"  {c:.4f}     {var_c:.5f}     {c * c / 16:.5f}        {mse:.5f}    {1 / 16:.5f}")
    CHECK_CLOSE(var_c, c * c / 16, 1e-14, "c x_bar attains the biased bound")
CHECK_CLOSE(stats.gamma(16, scale=1 / 17).var() + (1 / 17) ** 2, 1 / 17, 1e-14, "minimum MSE is mu^2/(n+1)")
print(f"minimum MSE at c = n/(n+1): {1 / 17:.5f} = mu^2/(n+1), {100 * (1 - 16 / 17):.1f} % below the unbiased bound")

# =============================================================================
# 7.2.2 Efficiency
# =============================================================================

example("7.7", "k/N attains the bound; theta_hat cannot")
var_p = float(np.sum(pmf * (k / N_SHOTS - 0.75) ** 2))
print(f"Var(k/N) = {var_p:.10f}   1/(N I_p) = p(1-p)/N = {0.1875 / N_SHOTS:.10f}")
CHECK_CLOSE(var_p, 0.1875 / N_SHOTS, 1e-15, "k/N is efficient for p")
u_p = k / 0.75 - (N_SHOTS - k) / 0.25
lin = np.polyfit(k / N_SHOTS, u_p, 1)
res_p = float(np.max(np.abs(np.polyval(lin, k / N_SHOTS) - u_p)))
sel = pmf > 1e-12
lin_t = np.polyfit(th_k[sel], u_t[sel], 1)
res_t = float(np.max(np.abs(np.polyval(lin_t, th_k[sel]) - u_t[sel])))
print(f"score u_p as a straight line in k/N: slope {lin[0]:.4f} = N/(p(1-p)), largest residual {BELOW(res_p, 1e-9, 'u_p linear in k/N')}")
print(f"score u_theta as a straight line in theta_hat: largest residual {res_t:.2f} (over k with pmf > 1e-12)")
CHECK_CLOSE(lin[0], N_SHOTS / 0.1875, 1e-8, "slope N/(p(1-p))")
CHECK(res_p < 1e-6, "u_p is affine in k/N")
CHECK(res_t > 1.0, "u_theta is not affine in theta_hat")

example("7.8", "The polar-angle estimator against its bound")
mse_t = float(np.sum(pmf * (th_k - TH) ** 2))
bias_t = float(np.sum(pmf * th_k)) - TH
print(f"theta = pi/3, N = {N_SHOTS}: CRB sd 1/sqrt(N) = {1 / math.sqrt(N_SHOTS):.5f} rad")
print(f"  exact rms error {math.sqrt(mse_t):.5f} rad, bias {bias_t:+.1e} rad, MSE/CRB = {mse_t * N_SHOTS:.4f}")
print(f"  exact sd {math.sqrt(mse_t - bias_t**2):.5f} rad; bias^2 is {100 * bias_t**2 / mse_t:.2f} % of the MSE")
CHECK(abs(mse_t * N_SHOTS - 1) < 0.01, "MSE within 1 % of the CRB")
CHECK_CLOSE(mse_t * N_SHOTS, 1.0016, 6e-5, "MSE/CRB = 1.0016")
CHECK_CLOSE(bias_t, -2.9e-4, 0.05e-4, "bias -2.9e-4 rad")
# delta method second-order bias: E theta_hat - theta ~ (1/2) g''(p) p(1-p)/N, g(p) = 2 arccos sqrt p
g = lambda p: 2 * math.acos(math.sqrt(p))
bias_delta = 0.5 * second(g, 0.75, 1e-4) * 0.1875 / N_SHOTS
print(f"  second-order delta method: bias = g''(p) p(1-p)/(2N) = {bias_delta:+.1e} rad")
CHECK_CLOSE(bias_t, bias_delta, 0.1e-4, "exact bias agrees with the delta method")

example("7.9", "Efficient only as N grows")
print("    N      MSE/CRB    bias (rad)     bias^2 / MSE")
ratio_n = {}
for n in (10, 30, 100, 300, 1000, 3000, 10000):
    kk, pm = binom_pmf(n, 0.75)
    e = est.fit((kk, n))
    mse = float(np.sum(pm * (e - TH) ** 2))
    b = float(np.sum(pm * e)) - TH
    ratio_n[n] = mse * n
    print(f"  {n:6d}    {mse * n:7.4f}    {b:+.2e}      {b * b / mse:.2e}")
CHECK(ratio_n[10] > 1.4, "at N = 10 the MSE is more than 40 % above 1/N")
CHECK(all(ratio_n[n] < 1.02 or n < 100 for n in ratio_n), "within 2 % from N = 100")
CHECK(all(abs(ratio_n[n] - 1) < 0.02 for n in (300, 1000, 3000, 10000)), "within 2 % of the bound from N = 300")
CHECK(abs(ratio_n[10000] - 1) < abs(ratio_n[300] - 1), "approaches 1 as N grows")

# =============================================================================
# 7.2.3 Many parameters
# =============================================================================

example("7.10", "The Fisher matrix of Weibull clutter")
cw, bw_ = 1.5, 1.0


def weib_scores(x, c, b):
    z = (x / b) ** c
    lz = math.log(x / b)
    return np.array([1 / c + lz - z * lz, (-c + c * z) / b])


def weib_pdf(x, c, b):
    return (c / b) * (x / b) ** (c - 1) * math.exp(-(x / b) ** c)


i_quad = np.zeros((2, 2))
for i in range(2):
    for j in range(2):
        i_quad[i, j] = integrate.quad(lambda x: weib_scores(x, cw, bw_)[i] * weib_scores(x, cw, bw_)[j]
                                      * weib_pdf(x, cw, bw_), 0, np.inf, limit=200)[0]
i_cf = statkit.WeibullMLE().fisher((cw, bw_), 1)
print(f"shape c = {cw}, scale b = {bw_}: per-observation Fisher matrix (c, b)")
print(f"  quadrature  [[{i_quad[0, 0]:.6f}, {i_quad[0, 1]:+.6f}], [{i_quad[1, 0]:+.6f}, {i_quad[1, 1]:.6f}]]")
print(f"  closed form [[{i_cf[0, 0]:.6f}, {i_cf[0, 1]:+.6f}], [{i_cf[1, 0]:+.6f}, {i_cf[1, 1]:.6f}]]")
CHECK(np.max(np.abs(i_quad - i_cf)) < 1e-7, "WeibullMLE.fisher agrees with quadrature")
CHECK_CLOSE(i_cf[0, 0], ((1 - np.euler_gamma) ** 2 + math.pi**2 / 6) / cw**2, 1e-12, "I_cc closed form")

example("7.11", "What an unknown scale costs")
inv = np.linalg.inv(i_cf)
cost = inv[0, 0] * i_cf[0, 0]
print(f"  scale known:   n Var c_hat >= 1/I_cc     = {1 / i_cf[0, 0]:.5f}")
print(f"  scale unknown: n Var c_hat >= [I^-1]_cc  = {inv[0, 0]:.5f}  (6c^2/pi^2 = {6 * cw**2 / math.pi**2:.5f})")
print(f"  ratio {cost:.5f} = 6((1-gamma)^2 + pi^2/6)/pi^2, the same for every c")
CHECK_CLOSE(inv[0, 0], 6 * cw**2 / math.pi**2, 1e-12, "[I^-1]_cc = 6c^2/pi^2")
CHECK_CLOSE(schur_first(i_cf), inv[0, 0], 1e-12, "Schur complement gives the same")
CHECK_CLOSE(cost, 6 * ((1 - np.euler_gamma) ** 2 + math.pi**2 / 6) / math.pi**2, 1e-12, "cost ratio")
rng = np.random.default_rng(714)
n_obs, reps = 500, 2000
draws = statkit.Weibull(cw, bw_).sample(rng, n_obs * reps).reshape(reps, n_obs)
c_hat = np.array([statkit.WeibullMLE().fit(row)[0] for row in draws])
nvar = n_obs * c_hat.var()
print(f"  WeibullMLE on {reps} samples of n = {n_obs} (seed 714): n Var c_hat = {nvar:.4f}, mean c_hat = {c_hat.mean():.4f}")
CHECK(abs(nvar / inv[0, 0] - 1) < 3 * math.sqrt(2 / reps), "MC n Var c_hat within 3 s.e. of [I^-1]_cc")
CHECK(nvar > 1 / i_cf[0, 0], "MC variance exceeds the known-scale bound")

# =============================================================================
# 7.3 Delay and Doppler
# =============================================================================

rect, chirp = statkit.rect_pulse(TAU, FS), statkit.lfm_chirp(BW, TAU, FS)
b_rect, b_chirp = statkit.rms_bandwidth(rect, FS, NFFT), statkit.rms_bandwidth(chirp, FS, NFFT)
tau0 = 0.3 / FS

example("7.12", "The 3 x 3 matrix of delay, phase and amplitude")


def echo(s_pad_, fs=FS):
    return lambda p: p[2] * np.exp(1j * p[1]) * shift(s_pad_, p[0], fs)


snr = 100.0
for name, s in (("chirp", chirp), ("chirp shifted +500 kHz", chirp * np.exp(2j * np.pi * 5e5 * np.arange(40) / FS))):
    sp = pad(s)
    a0 = math.sqrt(snr / np.vdot(sp, sp).real)
    m = fisher_matrix(echo(sp), [tau0, 0.4, a0], [1e-3 / FS, 1e-4, 1e-4 * a0])
    w_ = np.abs(np.fft.fft(sp)) ** 2
    f_ = np.fft.fftfreq(NFFT, 1 / FS)
    fbar = float(np.sum(f_ * w_) / np.sum(w_))
    beta = statkit.rms_bandwidth(sp, FS, NFFT)
    sd_unknown = math.sqrt(np.linalg.inv(m)[0, 0])
    sd_known = math.sqrt(np.linalg.inv(m[np.ix_([0, 2], [0, 2])])[0, 0])
    print(f"{name}: centroid {round(fbar / 1e3, 2) + 0.0:+.2f} kHz, beta {beta / 1e3:.2f} kHz, SNR 20 dB")
    print(f"  I_tau,tau = {m[0, 0]:.4e} s^-2   I_phi,phi = {m[1, 1]:.2f}   "
          f"I_tau,phi / sqrt(I_tau,tau I_phi,phi) = {round(m[0, 1] / math.sqrt(m[0, 0] * m[1, 1]), 4) + 0.0:+.4f}")
    print(f"  I_tau,a / sqrt(I_tau,tau I_a,a) {BELOW(m[0, 2] / math.sqrt(m[0, 0] * m[2, 2]), 1e-10, 'delay-amplitude decoupled')}   "
          f"I_phi,a / sqrt(I_phi,phi I_a,a) {BELOW(m[1, 2] / math.sqrt(m[1, 1] * m[2, 2]), 1e-10, 'phase-amplitude decoupled')}")
    print(f"  delay sd, phase unknown: {sd_unknown * 1e9:.2f} ns  (crb_time_delay: "
          f"{math.sqrt(statkit.crb_time_delay(beta, snr)) * 1e9:.2f} ns)")
    print(f"  delay sd, phase known:   {sd_known * 1e9:.2f} ns  (1/(2 pi sqrt(2 SNR (beta^2 + fbar^2))): "
          f"{1 / (2 * math.pi * math.sqrt(2 * snr * (beta**2 + fbar**2))) * 1e9:.2f} ns)")
    CHECK_CLOSE(sd_unknown, math.sqrt(statkit.crb_time_delay(beta, snr)), 1e-6 * sd_unknown, "Schur = 1/(8 pi^2 beta^2 SNR)")
    CHECK_CLOSE(schur_first(m), np.linalg.inv(m)[0, 0], 1e-6 * np.linalg.inv(m)[0, 0], "Schur complement = inverse")
    CHECK_CLOSE(sd_known, 1 / (2 * math.pi * math.sqrt(2 * snr * (beta**2 + fbar**2))), 1e-6 * sd_known,
                "known phase: beta^2 + fbar^2")
    CHECK_CLOSE(m[1, 1], 2 * snr, 1e-6, "I_phi,phi = 2 SNR")
    CHECK_CLOSE(m[0, 1], -2 * snr * 2 * math.pi * fbar, 1e-5 * max(1.0, abs(m[0, 1])), "I_tau,phi = -4 pi fbar SNR")
    CHECK(abs(m[0, 2]) / math.sqrt(m[0, 0] * m[2, 2]) < 1e-6, "amplitude decouples from delay")

example("7.13", "The rms bandwidths of the two pulses")
b_rect8 = statkit.rms_bandwidth(statkit.rect_pulse(TAU, 2 * FS), 2 * FS, 2 * NFFT + 1)
b_edge = math.sqrt(FS * math.log(2) / (math.pi**2 * TAU))
print(f"tau = 10 us, fs = 4 MHz, {NFFT}-point FFT; B = 1 MHz for the chirp")
print(f"  rectangular: beta = {b_rect / 1e3:.2f} kHz (sinc interpolant {beta_sinc(rect, FS) / 1e3:.2f} kHz; "
      f"edge formula sqrt(fs ln2/(pi^2 tau)) = {b_edge / 1e3:.2f} kHz)")
print(f"  rectangular at fs = 8 MHz: beta = {b_rect8 / 1e3:.2f} kHz, ratio {b_rect8 / b_rect:.4f} (sqrt 2 = {math.sqrt(2):.4f})")
print(f"  chirp:       beta = {b_chirp / 1e3:.2f} kHz (sinc interpolant {beta_sinc(chirp, FS) / 1e3:.2f} kHz)")
print(f"  sqrt(beta_chirp^2 - beta_rect^2) = {math.sqrt(b_chirp**2 - b_rect**2) / 1e3:.2f} kHz;  "
      f"B/sqrt(12) = {BW / math.sqrt(12) / 1e3:.2f} kHz")
CHECK_CLOSE(b_rect / beta_sinc(rect, FS), 1.0, 1e-5, "rect: FFT grid = sinc interpolant")
CHECK_CLOSE(b_chirp / beta_sinc(chirp, FS), 1.0, 1e-5, "chirp: FFT grid = sinc interpolant")
CHECK(abs(b_rect / b_edge - 1) < 1e-3, "rect beta within 0.1 % of the edge formula")
CHECK(abs(b_rect8 / b_rect / math.sqrt(2) - 1) < 1e-3, "rect beta grows as sqrt(fs)")
CHECK(abs(math.sqrt(b_chirp**2 - b_rect**2) / (BW / math.sqrt(12)) - 1) < 0.03, "FM term B^2/12 within 3 %")
CHECK_CLOSE(b_rect / 1e3, 167.59, 0.005, "167.59 kHz")
CHECK_CLOSE(b_chirp / 1e3, 328.87, 0.005, "328.87 kHz")

example("7.14", "The edges set the rectangular pulse's bandwidth")
print("  fs (MHz)   samples   beta (kHz)   edge formula (kHz)   ratio")
bet = {}
for fs_ in (2e6, 4e6, 8e6, 16e6):
    nf = int(round(NFFT * fs_ / FS)) | 1
    r_ = statkit.rect_pulse(TAU, fs_)
    bet[fs_] = statkit.rms_bandwidth(r_, fs_, nf)
    be = math.sqrt(fs_ * math.log(2) / (math.pi**2 * TAU))
    print(f"  {fs_ / 1e6:6.0f}     {len(r_):5d}     {bet[fs_] / 1e3:8.2f}       {be / 1e3:8.2f}          {bet[fs_] / be:.5f}")
    CHECK(abs(bet[fs_] / be - 1) < 5e-3, "edge formula within 0.5 %")
    CHECK_CLOSE(bet[fs_] / beta_sinc(r_, fs_), 1.0, 1e-4, "grid beta = sinc-interpolant beta")
# where the derivative energy is: each sample's share s_m (K s)_m of s^H K s, at 4 MHz (40 samples)
mm = np.subtract.outer(np.arange(40), np.arange(40))
kern = np.where(mm == 0, math.pi**2 / 3, 2.0 * (-1.0) ** mm / np.where(mm == 0, 1, mm) ** 2)
row_sum = kern @ np.ones(40)
print("  4 MHz, share of s^H K s by sample, from the first sample inward: "
      + ", ".join(f"{v:+.4f}" for v in row_sum[:5]) + f", ...; centre {row_sum[20]:+.4f}")
print(f"  sum over the first half {row_sum[:20].sum():.5f} (2 ln 2 = {2 * math.log(2):.5f}); "
      f"s^H K s = {row_sum.sum():.5f} (4 ln 2 = {4 * math.log(2):.5f})")
CHECK_CLOSE(row_sum[0], math.pi**2 / 3 - 2 * sum(1 / d**2 * (-1) ** (d + 1) for d in range(1, 40)), 1e-12, "edge row sum")
CHECK(abs(row_sum[0] - math.pi**2 / 6) < 1e-3, "edge sample carries about pi^2/6")
CHECK(abs(row_sum[20]) < 0.01, "a central sample carries almost nothing")
CHECK(abs(row_sum.sum() / (4 * math.log(2)) - 1) < 0.001, "s^H K s near 4 ln 2")

example("7.15", "A chirp's sweep adds energy-bearing bandwidth")
print("  B (MHz)   beta_chirp (kHz)   sqrt(beta_c^2 - beta_r^2) (kHz)   B/sqrt(12) (kHz)   ratio")
sweep_ratio = {}
for b_ in (0.5e6, 1e6, 2e6):
    bc = statkit.rms_bandwidth(statkit.lfm_chirp(b_, TAU, FS), FS, NFFT)
    extra = math.sqrt(bc**2 - b_rect**2)
    sweep_ratio[b_] = extra / (b_ / math.sqrt(12))
    print(f"  {b_ / 1e6:5.1f}      {bc / 1e3:8.2f}            {extra / 1e3:8.2f}                    "
          f"{b_ / math.sqrt(12) / 1e3:8.2f}       {sweep_ratio[b_]:.4f}")
CHECK(all(abs(r - 1) < 0.04 for r in sweep_ratio.values()), "FM term within 4 % of B^2/12")
print("  B = 1 MHz at higher sample rates:")
short = {}
for fs_ in (4e6, 8e6, 16e6, 32e6):
    nf = int(round(NFFT * fs_ / FS)) | 1
    br_ = statkit.rms_bandwidth(statkit.rect_pulse(TAU, fs_), fs_, nf)
    bc_ = statkit.rms_bandwidth(statkit.lfm_chirp(BW, TAU, fs_), fs_, nf)
    short[fs_] = 1 - math.sqrt(bc_**2 - br_**2) / (BW / math.sqrt(12))
    print(f"    fs = {fs_ / 1e6:4.0f} MHz: sqrt(beta_c^2 - beta_r^2)/(B/sqrt 12) = {1 - short[fs_]:.4f}")
CHECK(all(1.8 < short[a] / short[2 * a] < 2.2 for a in (4e6, 8e6, 16e6)), "the shortfall halves as fs doubles")
CHECK(short[32e6] < 0.003, "and vanishes for the continuous pulse")

example("7.16", "Accuracy is not resolution")
print("  SNR (dB)   rect: sigma_tau   range sd     chirp: sigma_tau   range sd")
for sdb in (13.18, 20.0, 30.0):
    sn = 10 ** (sdb / 10)
    sr, sc = math.sqrt(statkit.crb_time_delay(b_rect, sn)), math.sqrt(statkit.crb_time_delay(b_chirp, sn))
    print(f"  {sdb:6.2f}      {sr * 1e9:8.1f} ns    {C_LIGHT / 2 * sr:7.2f} m      {sc * 1e9:8.1f} ns       "
          f"{C_LIGHT / 2 * sc:7.2f} m")
    CHECK_CLOSE(C_LIGHT / 2 * sc, 1.5e8 / (2 * math.pi * b_chirp * math.sqrt(2 * sn)), 1e-9, "range sd formula")
print(f"  resolution: rect c tau/2 = {C_LIGHT * TAU / 2:.0f} m, chirp c/(2B) = {C_LIGHT / (2 * BW):.0f} m")
sig_r20 = C_LIGHT / 2 * math.sqrt(statkit.crb_time_delay(b_chirp, 100.0))
CHECK_CLOSE(sig_r20, 5.13, 0.005, "5.13 m at 20 dB")

# =============================================================================
# 7.3.3 Doppler
# =============================================================================

example("7.17", "The Rife-Boorstyn bound for 32 pulses")
crb_f = statkit.crb_frequency(N_P, 1.0, T_P)
kk = np.arange(N_P)
t_rms2 = float(np.mean((kk - kk.mean()) ** 2)) * T_P**2
tone_mu = lambda p: p[2] * np.exp(1j * (2 * math.pi * p[0] * kk * T_P + p[1]))
m_tone = fisher_matrix(tone_mu, [F_D, 0.3, 1.0], [1e-4, 1e-5, 1e-5])
print(f"N = {N_P} pulses, T = 1 ms, SNR 0 dB per pulse (total {10 * math.log10(N_P):.1f} dB)")
print(f"  T_rms^2 = {t_rms2:.6e} s^2 by direct sum; T^2 (N^2 - 1)/12 = {T_P**2 * (N_P**2 - 1) / 12:.6e} s^2")
print(f"  crb_frequency = {crb_f:.9f} Hz^2, sd {math.sqrt(crb_f):.3f} Hz")
print(f"  [I^-1]_ff of the 3 x 3 (f, phase, amplitude) matrix = {np.linalg.inv(m_tone)[0, 0]:.9f} Hz^2")
print(f"  ToneFrequencyMLE(1e-3, 1).fisher(230, 32) = {statkit.ToneFrequencyMLE(T_P, 1.0).fisher(F_D, N_P):.8f} Hz^-2")
f_fit = statkit.ToneFrequencyMLE(T_P, 1.0).fit(np.exp(2j * np.pi * F_D * kk * T_P))
print(f"  noiseless record: fit returns {f_fit:.9f} Hz")
CHECK_CLOSE(t_rms2, T_P**2 * (N_P**2 - 1) / 12, 1e-18, "T_rms^2 = T^2 (N^2-1)/12")
CHECK_CLOSE(crb_f, 1 / (8 * math.pi**2 * t_rms2 * N_P), 1e-12, "crb_frequency = 1/(8 pi^2 T_rms^2 N SNR)")
CHECK_CLOSE(np.linalg.inv(m_tone)[0, 0], crb_f, 1e-7, "numerical Fisher matrix gives Rife-Boorstyn")
CHECK_CLOSE(crb_f, 4.642649544, 1e-9, "4.642649544 Hz^2")
CHECK(abs(f_fit - F_D) < 1e-9, "noiseless fit returns 230 Hz")

example("7.18", "Longer dwells: N to the power -3/2")
print("     N    CRB sd (Hz)   bin 1/(NT) (Hz)   bin / sd    sd N^1.5")
sds = {}
for n in (8, 16, 32, 64, 128):
    sds[n] = math.sqrt(statkit.crb_frequency(n, 1.0, T_P))
    print(f"  {n:5d}    {sds[n]:9.4f}     {1 / (n * T_P):9.3f}        {1 / (n * T_P) / sds[n]:6.2f}     {sds[n] * n**1.5:8.2f}")
lim = math.sqrt(3 / (2 * math.pi**2 * T_P**2))
print(f"  large-N limit of sd N^1.5: sqrt(3/(2 pi^2 T^2 SNR1)) = {lim:.2f} Hz")
CHECK(abs(sds[128] * 128**1.5 / lim - 1) < 1e-4, "sd N^1.5 approaches its limit")
CHECK_CLOSE(sds[64] / sds[32], math.sqrt(32 * 1023 / (64 * 4095)), 1e-12, "doubling N: sd ratio")
CHECK(abs(sds[128] / sds[64] - 2 ** -1.5) < 0.01 * 2 ** -1.5, "approaches N^-1.5")
CHECK_CLOSE(1 / (N_P * T_P) / sds[32], 14.50, 0.005, "32 pulses: bin 14.5 sd")

# =============================================================================
# 7.4 Threshold and quantum limits
# =============================================================================

example("7.19", "The delay estimator below and above threshold")
rng = np.random.default_rng(701)
trials = 2000
f_grid = np.fft.fftfreq(NFFT, 1 / FS)
se_ratio = math.sqrt(2 / trials)
print(f"global delay MLE, {trials} echoes per cell (seed 701), unknown phase, true delay 0.3 samples")
print("    SNR (dB)    rect: CRB sd    MSE/CRB     chirp: CRB sd    MSE/CRB")
ratios = {}
for snr_db in (13.18, 20.0, 30.0):
    sn = 10 ** (snr_db / 10)
    row = []
    for name, s in (("rect", rect), ("chirp", chirp)):
        sp = pad(s)
        shifted = np.fft.ifft(np.fft.fft(sp) * np.exp(-2j * np.pi * f_grid * tau0))
        amp = math.sqrt(sn / np.vdot(sp, sp).real) * np.exp(2j * np.pi * rng.random(trials))
        noise = (rng.standard_normal((trials, NFFT)) + 1j * rng.standard_normal((trials, NFFT))) / math.sqrt(2)
        err = statkit.time_delay_mle(amp[:, None] * shifted[None, :] + noise, sp, FS) - tau0
        crb = statkit.crb_time_delay(statkit.rms_bandwidth(sp, FS, NFFT), sn)
        ratios[name, snr_db] = float(np.mean(err**2) / crb)
        row.append(f"{math.sqrt(crb) * 1e9:8.1f} ns  {ratios[name, snr_db]:9.2f}")
    print(f"    {snr_db:7.2f}     {row[0]}        {row[1]}")
print(f"  3 standard errors of MSE/CRB: {3 * se_ratio:.3f}")
CHECK(ratios["rect", 13.18] > 10 and ratios["chirp", 13.18] > 10, "13.18 dB: both far above the bound")
CHECK(ratios["rect", 20.0] > 1.5, "20 dB: rect still above its bound")
CHECK_CLOSE(ratios["chirp", 20.0], 1.0, 3 * se_ratio, "20 dB: chirp at its bound")
CHECK_CLOSE(ratios["rect", 30.0], 1.0, 3 * se_ratio, "30 dB: rect at its bound")
CHECK_CLOSE(ratios["chirp", 30.0], 1.0, 3 * se_ratio, "30 dB: chirp at its bound")
s_pad = pad(chirp)
CHECK(abs(statkit.time_delay_mle(s_pad[None, :], s_pad, FS)[0]) < 1e-12, "noiseless replica at lag 0")

example("7.20", "Doppler outliers")
rng = np.random.default_rng(702)
trials = 3000
se_ratio = math.sqrt(2 / trials)
tone = np.exp(2j * np.pi * F_D * kk * T_P)
print(f"{N_P} pulses, PRF 1 kHz, f_d = 230 Hz, {trials} records per row (seed 702)")
print("    SNR/pulse  total SNR   CRB sd     rms error   MSE/CRB   errors > 1 bin (31.25 Hz)")
mse_ratio, outl, rms_err, errs, crbs = {}, {}, {}, {}, {}
snr_rows = (-20.0, -15.0, -10.0, -5.0, -2.5, 0.0, 5.0)
for snr_db in snr_rows:
    sn = 10 ** (snr_db / 10)
    amp = math.sqrt(sn) * np.exp(2j * np.pi * rng.random(trials))
    noise = (rng.standard_normal((trials, N_P)) + 1j * rng.standard_normal((trials, N_P))) / math.sqrt(2)
    err = (statkit.tone_frequency_mle(amp[:, None] * tone + noise, T_P) - F_D + 500.0) % 1000.0 - 500.0
    crb = statkit.crb_frequency(N_P, sn, T_P)
    errs[snr_db], crbs[snr_db] = err, crb
    mse_ratio[snr_db] = float(np.mean(err**2) / crb)
    rms_err[snr_db] = float(np.sqrt(np.mean(err**2)))
    outl[snr_db] = float(np.mean(np.abs(err) > 1 / (N_P * T_P)))
    print(f"    {snr_db:6.1f} dB  {snr_db + 10 * math.log10(N_P):6.1f} dB  {math.sqrt(crb):6.2f} Hz  "
          f"{rms_err[snr_db]:7.1f} Hz  {mse_ratio[snr_db]:8.1f}   {100 * outl[snr_db]:5.1f} %")
print(f"  a uniform guess over the 1 kHz band: rms error PRF/sqrt(12) = {1 / T_P / math.sqrt(12):.1f} Hz")
CHECK(abs(rms_err[-20.0] * math.sqrt(12) * T_P - 1) < 0.05, "-20 dB: rms near PRF/sqrt 12")
CHECK_CLOSE(mse_ratio[0.0], 1.0, 3 * se_ratio, "0 dB/pulse at the bound")
CHECK_CLOSE(mse_ratio[5.0], 1.0, 3 * se_ratio, "5 dB/pulse at the bound")
CHECK(all(mse_ratio[s] > 100 and outl[s] > 0.5 for s in (-20.0, -15.0, -10.0)), "below threshold")
CHECK(outl[0.0] == 0.0 and outl[5.0] == 0.0, "no outliers at 0 and 5 dB")

example("7.21", "Two populations of errors")
print("  SNR/pulse   outliers   inlier MSE/CRB   inlier rms   outlier rms   (1-q) CRB + q PRF^2/12 vs MSE")
mix = {}
for snr_db in (-20.0, -15.0, -10.0, -5.0):
    err, crb = errs[snr_db], crbs[snr_db]
    big = np.abs(err) > 1 / (N_P * T_P)
    q = big.mean()
    in_ratio = float(np.mean(err[~big] ** 2) / crb)
    out_rms = float(np.sqrt(np.mean(err[big] ** 2)))
    pred = (1 - q) * crb + q * (1 / T_P) ** 2 / 12
    mix[snr_db] = (in_ratio, out_rms, pred / np.mean(err**2))
    print(f"   {snr_db:6.1f} dB    {100 * q:5.1f} %       {in_ratio:6.2f}         {math.sqrt(in_ratio * crb):5.1f} Hz     "
          f"{out_rms:6.1f} Hz        {pred / np.mean(err**2):.3f}")
q2 = 12 * crbs[0.0] / (1 / T_P) ** 2
print(f"  at 0 dB/pulse an outlier rate of 12 CRB/PRF^2 = {q2:.2e} (1 in {1 / q2:.0f}) doubles the MSE")
CHECK(all(abs(mix[s][2] - 1) < 0.08 for s in mix), "two-population model within 8 % of the MSE")
CHECK(all(abs(mix[s][1] * math.sqrt(12) * T_P - 1) < 0.05 for s in mix), "outliers roughly uniform over the band")
CHECK(all(1.0 < mix[s][0] < 1.2 for s in (-15.0, -10.0, -5.0)), "inliers near the bound")
CHECK_CLOSE(q2 * (1 / T_P) ** 2 / 12, crbs[0.0], 1e-12, "q W^2/12 = CRB at that rate")

example("7.22", "Product states: the standard quantum limit")
nq, nu, phi = 10, 100, 0.05
k_p, pmf_pp = binom_pmf(nq * nu, (1 - math.sin(phi)) / 2)
e_p = np.arcsin(1 - 2 * k_p / (nq * nu))
rmse_p = math.sqrt(np.sum(pmf_pp * (e_p - phi) ** 2))
crb_p = 1 / math.sqrt(nu * statkit.phase_fisher(nq, "product"))
i_prod = bernoulli_fisher(lambda f: (1 - math.sin(f)) / 2, phi)
print(f"N = {nq} qubits, nu = {nu} repetitions, phi = {phi} rad, p = (1 - sin phi)/2 per qubit")
print(f"  Fisher information per qubit (numerical): {i_prod:.8f}")
print(f"  CRB 1/sqrt(N nu) = {crb_p:.5f} rad; exact rms error of the MLE {rmse_p:.5f} rad")
CHECK_CLOSE(i_prod, 1.0, 1e-7, "one unit per qubit")
CHECK(abs(rmse_p / crb_p - 1) < 0.02, "product MLE within 2 % of its CRB")
CHECK_CLOSE(crb_p, 1 / math.sqrt(1000), 1e-15, "CRB 0.03162")

example("7.23", "GHZ states: the Heisenberg limit")
k_g, pmf_g = binom_pmf(nu, (1 - math.sin(nq * phi)) / 2)
e_g = np.arcsin(1 - 2 * k_g / nu) / nq
rmse_g = math.sqrt(np.sum(pmf_g * (e_g - phi) ** 2))
crb_g = 1 / math.sqrt(nu * statkit.phase_fisher(nq, "ghz"))
i_ghz = bernoulli_fisher(lambda f: (1 - math.sin(nq * f)) / 2, phi)
print(f"GHZ state of N = {nq}, nu = {nu} parity measurements, p = (1 - sin N phi)/2")
print(f"  Fisher information per repetition (numerical): {i_ghz:.6f} (N^2 = {nq**2})")
print(f"  CRB 1/(N sqrt nu) = {crb_g:.5f} rad; exact rms error of the MLE {rmse_g:.5f} rad")
print(f"  gain over the product state: {rmse_p / rmse_g:.3f} (sqrt N = {math.sqrt(nq):.3f})")
CHECK_CLOSE(i_ghz, nq**2, 1e-5, "N^2 per repetition")
CHECK(abs(rmse_g / crb_g - 1) < 0.02, "GHZ MLE within 2 % of its CRB")
CHECK(abs(rmse_p / rmse_g / math.sqrt(nq) - 1) < 0.01, "gain within 1 % of sqrt N")

example("7.24", "The quantum Fisher information 4 Var G")
print("  N    product: 4 Var G   fidelity   GHZ: 4 Var G   fidelity   phase_fisher (product, ghz)")
dphi = 1e-4
for n in (1, 2, 5, 10):
    dim = 2**n
    gdiag = np.array([sum(0.5 if (j >> b) & 1 == 0 else -0.5 for b in range(n)) for j in range(dim)])
    prod = np.ones(dim) / math.sqrt(dim)
    ghz = np.zeros(dim)
    ghz[0] = ghz[-1] = 1 / math.sqrt(2)
    out = []
    for psi in (prod, ghz):
        p2 = np.abs(psi) ** 2
        varg = float(p2 @ gdiag**2 - (p2 @ gdiag) ** 2)
        fid = abs(np.vdot(psi, np.exp(-1j * dphi * gdiag) * psi)) ** 2
        out += [4 * varg, 4 * (1 - fid) / dphi**2]
    print(f"  {n:2d}      {out[0]:8.4f}       {out[1]:8.4f}     {out[2]:8.4f}     {out[3]:8.4f}     "
          f"{statkit.phase_fisher(n, 'product'):5.0f}, {statkit.phase_fisher(n, 'ghz'):5.0f}")
    CHECK_CLOSE(out[0], statkit.phase_fisher(n, "product"), 1e-12, "4 Var G = N for the product state")
    CHECK_CLOSE(out[2], statkit.phase_fisher(n, "ghz"), 1e-12, "4 Var G = N^2 for GHZ")
    CHECK_CLOSE(out[1], out[0], 1e-6, "fidelity curvature = 4 Var G (product)")
    CHECK_CLOSE(out[3], out[2], 1e-6, "fidelity curvature = 4 Var G (GHZ)")

example("7.25", "A confident wrong answer")
phi_far = 0.2
p_far = (1 - math.sin(nq * phi_far)) / 2
wrapped = math.asin(1 - 2 * p_far) / nq
print(f"GHZ, N = {nq}: true phi = {phi_far} rad, N phi = {nq * phi_far:.1f} rad > pi/2")
print(f"  noiseless parity probability p = {p_far:.6f}; estimate arcsin(1 - 2p)/N = {wrapped:.4f} rad")
print(f"  (pi - N phi)/N = {(math.pi - nq * phi_far) / nq:.4f} rad; the CRB sd is {crb_g:.4f} rad")
print(f"  error {phi_far - wrapped:.4f} rad = {(phi_far - wrapped) / crb_g:.1f} CRB standard deviations")
CHECK_CLOSE(wrapped, (math.pi - nq * phi_far) / nq, 1e-12, "folds to (pi - N phi)/N")

example("7.26", "How well the phase must be known beforehand")
print(f"noiseless estimates, N = {nq}; GHZ is unambiguous only for |phi| <= pi/(2N) = {math.pi / (2 * nq):.4f} rad")
print("  true phi    product estimate    GHZ estimate")
for ph in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40):
    ep = math.asin(1 - 2 * (1 - math.sin(ph)) / 2)
    eg = math.asin(1 - 2 * (1 - math.sin(nq * ph)) / 2) / nq
    print(f"   {ph:5.2f}        {ep:8.4f}           {eg:8.4f}")
    CHECK_CLOSE(ep, ph, 1e-12, "product estimate is right for |phi| < pi/2")
    CHECK((abs(eg - ph) < 1e-12) == (ph <= math.pi / (2 * nq)), "GHZ right iff N phi <= pi/2")

# =============================================================================
# Exercise answers
# =============================================================================
print("\n--- Exercise answers")
# 7.4  Poisson mean
mu_c = 5.0
kpo = np.arange(200)
pmf_po = stats.poisson.pmf(kpo, mu_c)
i_po = float(np.sum(pmf_po * (kpo / mu_c - 1) ** 2))
print(f"7.4  Poisson mu = 5: E[u^2] = {i_po:.10f} = 1/mu")
CHECK_CLOSE(i_po, 1 / mu_c, 1e-12, "Poisson I = 1/mu")
# 7.1  Gaussian mean and variance
s2 = 0.5
i_mu = integrate.quad(lambda x: (x / s2) ** 2 * stats.norm.pdf(x, scale=math.sqrt(s2)), -np.inf, np.inf)[0]
i_v = integrate.quad(lambda x: (-0.5 / s2 + x * x / (2 * s2**2)) ** 2 * stats.norm.pdf(x, scale=math.sqrt(s2)),
                     -np.inf, np.inf)[0]
print(f"7.1  Gaussian, sigma^2 = 1/2: I_mu = {i_mu:.8f} (1/sigma^2), I_sigma2 = {i_v:.8f} (1/(2 sigma^4))")
CHECK_CLOSE(i_mu, 1 / s2, 1e-9, "I_mu = 1/sigma^2")
CHECK_CLOSE(i_v, 1 / (2 * s2**2), 1e-9, "I_sigma2 = 1/(2 sigma^4)")
# 7.2  Rayleigh
sg = 1 / math.sqrt(2)
ray = statkit.Rayleigh(sg)
i_ray = integrate.quad(lambda a: (-2 / sg + a * a / sg**3) ** 2 * float(ray.pdf(a)), 0, np.inf)[0]
print(f"7.2  Rayleigh sigma = 1/sqrt 2: I = {i_ray:.8f}; RayleighMLE.fisher(sigma, 1) = {statkit.RayleighMLE().fisher(sg, 1):.8f}")
CHECK_CLOSE(i_ray, 4 / sg**2, 1e-8, "Rayleigh I = 4/sigma^2")
CHECK_CLOSE(statkit.RayleighMLE().fisher(sg, 1), 8.0, 1e-12, "RayleighMLE.fisher = 8")
# 7.3  axes in the xz plane
i_x = bernoulli_fisher(lambda t: p_up(t, (1.0, 0.0, 0.0)), TH)
i_45 = bernoulli_fisher(lambda t: p_up(t, (1.0, 0.0, 1.0)), TH)
dpy = central(lambda t: p_up(t, (0.0, 1.0, 0.0)), TH, 1e-6)
print(f"7.3  I per shot: x axis {i_x:.6f}, 45 deg in xz {i_45:.6f}; y axis dp/dtheta = {dpy:.1e} so I = 0")
CHECK_CLOSE(i_x, 1.0, 1e-7, "x axis I = 1")
CHECK_CLOSE(i_45, 1.0, 1e-7, "45 degree axis I = 1")
CHECK(abs(dpy) < 1e-12, "y axis carries no information")
# 7.4  Poisson in sqrt(mu)
for mu_c in (0.5, 5.0, 50.0):
    kpo = np.arange(400)
    pm_ = stats.poisson.pmf(kpo, mu_c)
    i_s = float(np.sum(pm_ * (kpo / mu_c - 1) ** 2)) * (2 * math.sqrt(mu_c)) ** 2
    CHECK_CLOSE(i_s, 4.0, 1e-10, "Poisson information about sqrt(mu) is 4")
print("7.4  Poisson information about sqrt(mu): 4 at mu = 0.5, 5, 50")
# 7.5  OS estimators: efficiency of every k
effs = [(kq, (1 / 16) / (os_moments([kq], 16)[1] / os_moments([kq], 16)[0] ** 2)) for kq in range(1, 17)]
best = max(effs, key=lambda e: e[1])
print(f"7.5  single order statistic of 16: efficiency k=1 {effs[0][1]:.4f}, k=8 {effs[7][1]:.4f}, "
      f"k=12 {effs[11][1]:.4f}, k=16 {effs[15][1]:.4f}; best k = {best[0]} ({best[1]:.4f})")
CHECK_CLOSE(effs[0][1], 1 / 16, 1e-12, "the smallest: efficiency 1/n")
CHECK(best[0] == 13, "the best single order statistic is the 13th")
# 7.7  CFAR 16 cells
var16 = stats.gamma(16, scale=1 / 16).var()
print(f"7.7  16 cells: I = 1/mu^2, relative sd bound 1/sqrt(16) = {0.25:.2f}; Var of the mean (Gamma(16, 1/16)) = {var16:.4f}")
CHECK_CLOSE(var16, 1 / 16, 1e-15, "the 16-cell mean attains mu^2/16")
# 7.8  Rayleigh moment estimator
var_mom = (2 / math.pi) * statkit.Rayleigh(1.0).var()
eff_mom = 0.25 / var_mom
print(f"7.8  Rayleigh MoM: n Var = (2/pi) Var a = {var_mom:.6f} sigma^2 = (4/pi - 1) sigma^2; efficiency {eff_mom:.4f}")
CHECK_CLOSE(var_mom, 4 / math.pi - 1, 1e-14, "n Var = 4/pi - 1")
CHECK_CLOSE(eff_mom, 0.915, 0.0005, "efficiency 0.915")
# 7.10 tomography at the running state
r = np.array([math.sin(TH), 0.0, math.cos(TH)])
i_diag = 1 / (1 - r**2 + 0.0)
i_diag[1] = 1.0
print(f"7.10 tomography Fisher per shot per axis: {i_diag[0]:.4f}, {i_diag[1]:.4f}, {i_diag[2]:.4f}; "
      f"N tr I^-1 = {np.sum(1 / i_diag):.4f} = sum(1 - r_i^2)")
CHECK_CLOSE(np.sum(1 / i_diag), np.sum(1 - r**2), 1e-12, "trace of inverse = sum(1 - r_i^2)")
CHECK_CLOSE(np.sum(1 / i_diag), 2.0, 1e-12, "= 2 for a pure state")
# 7.12 Gaussian pulse
tg = 2e-6
tt = (np.arange(NFFT) - NFFT // 2) / FS
gp = np.exp(-tt**2 / (2 * tg**2)).astype(complex)
b_g = statkit.rms_bandwidth(gp, FS, NFFT)
print(f"7.12 Gaussian pulse T = 2 us: beta = {b_g / 1e3:.3f} kHz, 1/(2 sqrt2 pi T) = {1 / (2 * math.sqrt(2) * math.pi * tg) / 1e3:.3f} kHz; "
      f"sigma_tau at 20 dB = {math.sqrt(statkit.crb_time_delay(b_g, 100.0)) * 1e9:.1f} ns = T/sqrt(SNR)")
CHECK_CLOSE(b_g, 1 / (2 * math.sqrt(2) * math.pi * tg), 1e-6 * b_g, "Gaussian beta")
CHECK_CLOSE(math.sqrt(statkit.crb_time_delay(b_g, 100.0)), tg / 10, 1e-6 * tg, "sigma_tau = T/sqrt(SNR)")
# 7.13 rect at 16 MHz from the edge formula; chirp range sd at 30 dB
be16 = math.sqrt(16e6 * math.log(2) / (math.pi**2 * TAU))
print(f"7.13 edge formula at 16 MHz: {be16 / 1e3:.1f} kHz (computed {bet[16e6] / 1e3:.1f} kHz)")
CHECK(abs(bet[16e6] / be16 - 1) < 5e-3, "16 MHz prediction")
# 7.15 velocity accuracy
sig_f = math.sqrt(crb_f)
sig_v = 0.1 * sig_f / 2
print(f"7.15 32 pulses at 0 dB: sigma_f = {sig_f:.3f} Hz, sigma_v = lambda sigma_f/2 = {sig_v:.4f} m/s")
CHECK_CLOSE(sig_v, 0.05 * math.sqrt(6 / (4 * math.pi**2 * 1e-6 * 32 * 1023)), 1e-12, "sigma_v")
# 7.16 fixed total energy, twice the pulses
ratio_e = math.sqrt(statkit.crb_frequency(64, 0.5, T_P) / statkit.crb_frequency(32, 1.0, T_P))
print(f"7.16 64 pulses at half the per-pulse SNR: sd ratio {ratio_e:.4f} (about 1/2)")
CHECK_CLOSE(ratio_e, math.sqrt(32 * 1023 / (64 * 0.5 * 4095)), 1e-12, "sd ratio")
# 7.17 SNR gap and the rect MLE there
gap_db = 20 * math.log10(b_chirp / b_rect)
print(f"7.17 the rect pulse needs {gap_db:.2f} dB more: {20 + gap_db:.2f} dB")
CHECK_CLOSE(20 + gap_db, 10 * math.log10(statkit.crb_time_delay(b_rect, 1) / statkit.crb_time_delay(b_chirp, 100)), 1e-9,
            "gap from the CRB ratio")
rng = np.random.default_rng(704)
trials = 3000
snr_x = 10 ** ((20 + gap_db) / 10)
sp = pad(rect)
shifted = np.fft.ifft(np.fft.fft(sp) * np.exp(-2j * np.pi * f_grid * tau0))
amp = math.sqrt(snr_x / np.vdot(sp, sp).real) * np.exp(2j * np.pi * rng.random(trials))
noise = (rng.standard_normal((trials, NFFT)) + 1j * rng.standard_normal((trials, NFFT))) / math.sqrt(2)
err = statkit.time_delay_mle(amp[:, None] * shifted[None, :] + noise, sp, FS) - tau0
ratio_x = float(np.mean(err**2) / statkit.crb_time_delay(b_rect, snr_x))
print(f"     rect MLE at {20 + gap_db:.2f} dB, {trials} trials (seed 704): MSE/CRB = {ratio_x:.2f}")
CHECK(1.0 <= ratio_x < 1.2, "rect nearly efficient there")
# 7.18 uniform guess
print(f"7.18 uniform error over a band W: rms W/sqrt(12) = {1000 / math.sqrt(12):.1f} Hz for W = 1 kHz")
CHECK_CLOSE(math.sqrt(integrate.quad(lambda e: e * e / 1000, -500, 500)[0]), 1000 / math.sqrt(12), 1e-9, "W/sqrt 12")
b_ = 1000 / 32
rms_out = math.sqrt((500**2 + 500 * b_ + b_**2) / 3)
print(f"     uniform outside the central bin (|e| > 31.25 Hz): rms {rms_out:.1f} Hz")
CHECK_CLOSE(rms_out, math.sqrt(integrate.quad(lambda e: e * e, b_, 500)[0] / (500 - b_)), 1e-9, "outlier rms")
# 7.19 GHZ of 100
ratio_q = statkit.phase_fisher(100, "ghz") / statkit.phase_fisher(100, "product")
print(f"7.19 100-qubit GHZ = {ratio_q:.0f} repetitions of 100 independent qubits; with nu = 100: "
      f"sd {1 / math.sqrt(100 * statkit.phase_fisher(100, 'product')):.4f} vs {1 / math.sqrt(100 * statkit.phase_fisher(100, 'ghz')):.4f} rad")
CHECK_CLOSE(ratio_q, 100.0, 0, "N^2/N = N")
# 7.20 dephasing: information about omega per unit time, maximized over the accumulation time t
from scipy import optimize
gam = 1.0
best_p = -optimize.minimize_scalar(lambda t: -nq * t * math.exp(-2 * gam * t), bounds=(1e-6, 10), method="bounded").fun
best_g = -optimize.minimize_scalar(lambda t: -nq**2 * t * math.exp(-2 * nq * gam * t), bounds=(1e-6, 10),
                                   method="bounded").fun
print(f"7.20 dephasing, N = {nq}, gamma = 1: best information rate product {best_p:.6f}, GHZ {best_g:.6f}, "
      f"N/(2 e gamma) = {nq / (2 * math.e):.6f}")
CHECK_CLOSE(best_p, nq / (2 * math.e), 1e-8, "product optimum N/(2e gamma)")
CHECK_CLOSE(best_g, nq / (2 * math.e), 1e-8, "GHZ optimum N/(2e gamma)")
# 7.21 window for N = 100
print(f"7.21 N = 100: unambiguous window |phi| < pi/(2N) = {math.pi / 200:.5f} rad; CRB sd with nu = 100: 0.001 rad")
shots = (3 / (math.pi / 200)) ** 2
print(f"     a product-state pre-measurement with 3 sd inside the window needs sd {math.pi / 600:.5f} rad: {shots:.0f} shots")
CHECK_CLOSE(1 / math.sqrt(shots), math.pi / 600, 1e-15, "pre-measurement shots")
CHECK_CLOSE(math.pi / 200, 0.015708, 1e-6, "pi/200")

sys.exit(book_finish(7))
