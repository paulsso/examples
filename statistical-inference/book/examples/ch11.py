"""ch11.py - the worked examples of Chapter 11, Least Squares, Model Fitting
and Spectral Estimation.

Prints the output quoted in book/11-least-squares-spectra.md and checks every
number the chapter states against an independent value: a hand formula, a
closed form, a second method (the normal equations, a direct maximization of
the likelihood, scipy.signal.welch) or a seeded Monte Carlo held to a stated
number of standard errors. The seeds 1101-1107 are THEORY.md's; 1111-1121 are
this chapter's own.
"""

import math, sys
import warnings
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, BELOW, ABOVE, book_finish
import statkit

from scipy import optimize, signal, stats

sk = statkit
HM = 10 * math.log10(2)                    # 3.0103 dB: the half-power level


def se_var(v, reps):
    """Standard error of a sample variance v of Gaussian data from reps draws."""
    return v * math.sqrt(2 / reps)


def bin_se(p, n):
    """Binomial standard error of a Monte Carlo fraction."""
    return math.sqrt(p * (1 - p) / n)


def beamwidth(c):
    """3 dB beamwidth of the parabola c0 + c1 u + c2 u^2 (in dB)."""
    return 2 * np.sqrt(HM / -np.asarray(c)[..., 2])


# The antenna-pattern design of THEORY.md: 25 points u = -0.6 .. 0.6
U = np.round(np.arange(-12, 13) * 0.05, 10)
X = np.column_stack([np.ones_like(U), U, U * U])
ND, NP = X.shape
SIG = 0.2

# =============================================================================
# 11.1 The linear model and least squares
# =============================================================================

example("11.1", "An exact fit recovers the coefficients")
beta_true = np.array([1.0, 2.0, -3.0])
b, cov, chi2 = sk.linear_fit(X, X @ beta_true, SIG)
su2 = float(np.sum(U * U))
print(f"design X: {ND} x {NP}, columns 1, u, u^2 at u = -0.60, -0.55, ..., 0.60")
print(f"noise-free y = 1 + 2u - 3u^2: beta = [{b[0]:.12f}, {b[1]:.12f}, {b[2]:.12f}], chi2_min {BELOW(chi2, 1e-20, 'exact data: chi2_min = 0')}")
print(f"sigma = 0.2: sd(beta) = [{math.sqrt(cov[0, 0]):.5f}, {math.sqrt(cov[1, 1]):.5f}, {math.sqrt(cov[2, 2]):.5f}]")
print(f"sum u^2 = {su2:.4f}, so sd(slope) = sigma/sqrt(sum u^2) = {SIG / math.sqrt(su2):.5f}")
CHECK(np.max(np.abs(b - beta_true)) < 1e-12, "exact data: beta recovered to 1e-12")
CHECK(chi2 < 1e-20, "exact data: chi2_min = 0")
CHECK(np.allclose(cov, SIG**2 * np.linalg.inv(X.T @ X), rtol=1e-12), "cov = sigma^2 (X^T X)^-1")
CHECK_CLOSE(su2, 0.0025 * 2 * (12 * 13 * 25 / 6), 1e-12, "sum u^2 = 0.0025 x 2 x sum k^2 = 3.25")
CHECK_CLOSE(math.sqrt(cov[1, 1]), SIG / math.sqrt(3.25), 1e-12, "slope sd: symmetric design decouples the slope")

y1101 = 20 * np.log10(np.abs(np.sinc(U - 0.05))) + SIG * np.random.default_rng(1101).standard_normal(ND)
H = X @ np.linalg.solve(X.T @ X, X.T)
ev = np.linalg.eigvalsh(H)
bq, _, _ = sk.linear_fit(X, y1101, SIG)
r = y1101 - X @ bq
print(f"hat matrix H: max |H^2 - H| {BELOW(np.max(np.abs(H @ H - H)), 1e-13, 'H idempotent')}, trace {np.trace(H):.6f}, "
      f"eigenvalues {np.sum(ev > 0.5)} x 1 and {np.sum(ev < 0.5)} x 0")
print(f"noisy data (seed 1101): max |X^T r| {BELOW(np.max(np.abs(X.T @ r)), 1e-11, 'X^T r = 0')}, the residual is normal to the columns")
CHECK(np.max(np.abs(H @ H - H)) < 1e-13 and np.max(np.abs(H - H.T)) < 1e-13, "H symmetric and idempotent")
CHECK_CLOSE(np.trace(H), 3.0, 1e-12, "trace H = p = 3")
CHECK(np.sum(ev > 0.5) == 3 and np.sum(ev < 0.5) == 22, "eigenvalues: three 1s and twenty-two 0s")
CHECK(np.max(np.abs(X.T @ r)) < 1e-11, "normal equations X^T (y - X beta) = 0")
CHECK(np.allclose(H @ y1101, X @ bq, atol=1e-12), "H y = fitted values")

example("11.2", "The normal equations square the condition number")
print("design                      kappa(X)     kappa(X^T X)   error, normal eqs   error, QR")
bounds = (("< 1e-13", "< 1e-13"), ("> 1e-6", "< 1e-8"))  # what the errors are checked against
rows = []
for name, deg, lo, hi in (("quadratic, u in [-0.6, 0.6]", 2, -0.6, 0.6), ("quintic, u in [0.4, 0.6]", 5, 0.4, 0.6)):
    uu = np.linspace(lo, hi, 25)
    Xc = np.vander(uu, deg + 1, increasing=True)
    bt = np.ones(deg + 1)
    yc = Xc @ bt
    e_ne = float(np.max(np.abs(np.linalg.solve(Xc.T @ Xc, Xc.T @ yc) - bt)))
    e_qr = float(np.max(np.abs(sk.linear_fit(Xc, yc, 1.0)[0] - bt)))
    k1, k2 = np.linalg.cond(Xc), np.linalg.cond(Xc.T @ Xc)
    rows.append((k1, k2, e_ne, e_qr))
    # the errors are rounding: their digits depend on the LAPACK build, so print only checked bounds
    t_ne, t_qr = bounds[len(rows) - 1]
    f_ne = (ABOVE if t_ne[0] == ">" else BELOW)(e_ne, float(t_ne[2:]), f"{name}: normal-equation error")
    f_qr = BELOW(e_qr, float(t_qr[2:]), f"{name}: QR error")
    print(f"{name:27s} {k1:9.2e}    {k2:9.2e}        {f_ne:7s}          {f_qr}")
CHECK_CLOSE(rows[0][1], rows[0][0] ** 2, 1e-6, "kappa(X^T X) = kappa(X)^2 (quadratic)")
CHECK_CLOSE(rows[1][1], rows[1][0] ** 2, 1e-2, "kappa(X^T X) = kappa(X)^2 (quintic, to 1 %)")
CHECK(rows[1][0] > 5e6 and rows[1][0] < 2e7, "quintic on [0.4, 0.6]: kappa about 1e7")
CHECK(rows[1][2] > 1e3 * rows[1][3], "normal equations lose about log10 kappa more digits than QR")
CHECK(rows[1][3] < 1e2 * rows[1][0] * 2.2e-16, "QR error within a small multiple of kappa eps")

example("11.3", "Unbiased, with covariance sigma^2 (X^T X)^-1")
reps = 4000
c_true = np.array([0.0, 1.7, -16.5])
ym = (X @ c_true)[None, :] + SIG * np.random.default_rng(1111).standard_normal((reps, ND))
bm = np.linalg.solve(X.T @ X, X.T @ ym.T).T
cgm = SIG**2 * np.linalg.inv(X.T @ X)
cmc = np.cov(bm.T)
corr_gm = cgm[0, 2] / math.sqrt(cgm[0, 0] * cgm[2, 2])
corr_mc = cmc[0, 2] / math.sqrt(cmc[0, 0] * cmc[2, 2])
print(f"{reps} replicas of a correct quadratic model (seed 1111), true c = [0, 1.7, -16.5], sigma = 0.2 dB")
print(f"mean c = [{bm[:, 0].mean():.4f}, {bm[:, 1].mean():.4f}, {bm[:, 2].mean():.4f}]")
print("        var over replicas   sigma^2 (X^T X)^-1")
for i in range(3):
    print(f"  c{i}     {cmc[i, i]:.6f}            {cgm[i, i]:.6f}")
print(f"corr(c0, c2): replicas {corr_mc:.3f}, formula {corr_gm:.3f}")
for i in range(3):
    CHECK_CLOSE(bm[:, i].mean(), c_true[i], 4 * math.sqrt(cgm[i, i] / reps), f"mean c{i} unbiased (4 s.e.)")
    CHECK_CLOSE(cmc[i, i], cgm[i, i], 4 * se_var(cgm[i, i], reps), f"var c{i} vs Gauss-Markov (4 s.e.)")
CHECK_CLOSE(corr_mc, corr_gm, 4 * (1 - corr_gm**2) / math.sqrt(reps), "corr(c0, c2) (4 s.e.)")
s2u2 = float(np.sum(U**2)); s4u = float(np.sum(U**4))
CHECK_CLOSE(corr_gm, -s2u2 / math.sqrt(ND * s4u), 1e-12, "corr(c0, c2) = -sum u^2 / sqrt(n sum u^4)")

example("11.4", "A rival linear unbiased estimator")
idx = [0, 12, 24]                          # u = -0.6, 0, 0.6: a three-point interpolation
A = np.linalg.solve(X.T @ X, X.T)
B3 = np.zeros((3, ND))
B3[:, idx] = np.linalg.inv(X[idx])
C = B3 - A
cov_rival = SIG**2 * B3 @ B3.T
diff = cov_rival - cgm
print("three-point estimator: the parabola through u = -0.6, 0, 0.6 (unbiased: B X = 1)")
print(f"max |B X - 1| {BELOW(np.max(np.abs(B3 @ X - np.eye(3))), 1e-12, 'B X = 1')}, max |C X| {BELOW(np.max(np.abs(C @ X)), 1e-12, 'C X = 0')}")
print("        var, three-point   var, least squares   ratio")
for i in range(3):
    print(f"  c{i}     {cov_rival[i, i]:.6f}           {cgm[i, i]:.6f}          {cov_rival[i, i] / cgm[i, i]:.2f}")
print(f"Cov(rival) - Cov(LS) = sigma^2 C C^T (max deviation {BELOW(np.max(np.abs(diff - SIG**2 * C @ C.T)), 1e-14, 'sigma^2 C C^T')}); "
      f"its eigenvalues {', '.join(f'{v:.5f}' for v in np.linalg.eigvalsh(diff))}")
CHECK(np.max(np.abs(C @ X)) < 1e-12, "CX = 0")
CHECK(np.max(np.abs(diff - SIG**2 * C @ C.T)) < 1e-15, "difference of covariances = sigma^2 C C^T")
CHECK(np.linalg.eigvalsh(diff).min() > -1e-15, "difference is positive semidefinite")
CHECK_CLOSE(cov_rival[1, 1], 2 * SIG**2 / 1.2**2, 1e-12, "three-point slope variance 2 sigma^2/1.2^2")

example("11.5", "Least squares is the Gaussian maximum likelihood")


def nll_gauss(v):
    c, ls = v[:3], v[3]
    return ND * ls + 0.5 * float(np.sum((y1101 - X @ c) ** 2)) * math.exp(-2 * ls)


v_ml = optimize.minimize(nll_gauss, [0.0, 1.0, -10.0, math.log(0.3)], method="BFGS",
                         options={"gtol": 1e-10}).x
rss = float(np.sum(r * r))
print("antenna data (seed 1101), sigma treated as unknown:")
print(f"  maximum likelihood (BFGS): c = [{v_ml[0]:.4f}, {v_ml[1]:.4f}, {v_ml[2]:.4f}], sigma_ML = {math.exp(v_ml[3]):.4f}")
print(f"  least squares (QR):        c = [{bq[0]:.4f}, {bq[1]:.4f}, {bq[2]:.4f}], sqrt(RSS/n) = {math.sqrt(rss / ND):.4f}, "
      f"sqrt(RSS/(n - p)) = {math.sqrt(rss / (ND - NP)):.4f}")
print(f"Fisher information X^T X / sigma^2 inverted: equals cov of linear_fit (max deviation "
      f"{BELOW(np.max(np.abs(np.linalg.inv(X.T @ X / SIG**2) - sk.linear_fit(X, y1101, SIG)[1])), 1e-14, 'inverse Fisher = cov')})")
CHECK(np.max(np.abs(v_ml[:3] - bq)) < 1e-5, "Gaussian MLE of c = least squares")
CHECK_CLOSE(math.exp(v_ml[3]), math.sqrt(rss / ND), 1e-6, "sigma_ML^2 = RSS/n")
CHECK(np.allclose(np.linalg.inv(X.T @ X / SIG**2), sk.linear_fit(X, y1101, SIG)[1], rtol=1e-10),
      "inverse Fisher information = least-squares covariance (efficient)")

example("11.6", "Whitening unequal errors")
sig_i = SIG * (1 + np.abs(U))
yw = X @ c_true + sig_i * np.random.default_rng(1112).standard_normal(ND)
bw_, cw_, chw = sk.linear_fit(X, yw, sig_i)
W = np.diag(1 / sig_i**2)
b_exp = np.linalg.solve(X.T @ W @ X, X.T @ W @ yw)
print("sigma_i = 0.2 (1 + |u_i|): 0.20 dB at boresight, 0.32 dB at the edges (seed 1112)")
print(f"linear_fit with sigma per point: c = [{bw_[0]:.4f}, {bw_[1]:.4f}, {bw_[2]:.4f}] "
      f"+- [{math.sqrt(cw_[0, 0]):.4f}, {math.sqrt(cw_[1, 1]):.4f}, {math.sqrt(cw_[2, 2]):.4f}]")
print(f"explicit (X^T W X)^-1 X^T W y, W = diag(1/sigma_i^2): max difference {BELOW(np.max(np.abs(bw_ - b_exp)), 1e-10, 'whitened QR = weighted normal equations')}")
print(f"chi2_min = {chw:.2f} on 22 dof, p = {stats.chi2.sf(chw, 22):.3f}")
CHECK(np.max(np.abs(bw_ - b_exp)) < 1e-10, "QR of whitened design = weighted normal equations")
CHECK(np.allclose(cw_, np.linalg.inv(X.T @ W @ X), rtol=1e-10), "cov = (X^T W X)^-1")
CHECK_CLOSE(chw, float(np.sum(((yw - X @ b_exp) / sig_i) ** 2)), 1e-10, "chi2_min = sum of whitened residuals^2")

example("11.7", "The price of ignoring the weights")
XtXi = np.linalg.inv(X.T @ X)
V = np.diag(sig_i**2)
c_sand = XtXi @ X.T @ V @ X @ XtXi
c_gls = np.linalg.inv(X.T @ W @ X)
c_naive = float(np.mean(sig_i**2)) * XtXi
ymr = (X @ c_true)[None, :] + sig_i[None, :] * np.random.default_rng(1113).standard_normal((reps, ND))
b_ols = np.linalg.solve(X.T @ X, X.T @ ymr.T).T
b_gls = np.array([sk.linear_fit(X, yy, sig_i)[0] for yy in ymr])
print(f"{reps} replicas (seed 1113); variances of the curvature c2:")
print(f"  weighted (GLS):   formula {c_gls[2, 2]:.5f}   replicas {b_gls[:, 2].var(ddof=1):.5f}")
print(f"  unweighted (OLS): sandwich {c_sand[2, 2]:.5f}  replicas {b_ols[:, 2].var(ddof=1):.5f}  "
      f"(naive mean(sigma^2) (X^T X)^-1: {c_naive[2, 2]:.5f})")
print(f"efficiency of OLS: c0 {c_gls[0, 0] / c_sand[0, 0]:.3f}, c1 {c_gls[1, 1] / c_sand[1, 1]:.3f}, "
      f"c2 {c_gls[2, 2] / c_sand[2, 2]:.3f}; min eigenvalue of sandwich - GLS {np.linalg.eigvalsh(c_sand - c_gls).min():.1e}")
CHECK_CLOSE(b_gls[:, 2].var(ddof=1), c_gls[2, 2], 4 * se_var(c_gls[2, 2], reps), "GLS var c2 (4 s.e.)")
CHECK_CLOSE(b_ols[:, 2].var(ddof=1), c_sand[2, 2], 4 * se_var(c_sand[2, 2], reps), "OLS var c2 = sandwich (4 s.e.)")
CHECK(abs(b_ols[:, 2].var(ddof=1) - c_naive[2, 2]) > 4 * se_var(c_naive[2, 2], reps), "naive OLS formula is wrong")
CHECK(np.linalg.eigvalsh(c_sand - c_gls).min() > -1e-14, "sandwich - GLS is positive semidefinite")

# =============================================================================
# 11.2 chi^2 and checking the model
# =============================================================================

example("11.8", "chi2_min of a correct model is chi2(n - p)")
chi_c = np.sum((ym - bm @ X.T) ** 2, axis=1) / SIG**2
crit = stats.chi2.ppf(0.95, 22)
rej_c = float(np.mean(chi_c > crit))
print(f"the {reps} correct-model replicas of Example 11.3: chi2_min mean {chi_c.mean():.3f}, "
      f"variance {chi_c.var(ddof=1):.2f}")
print(f"chi2(22): mean 22, variance 44; 95 % point {crit:.3f}, exceeded in {rej_c:.4f} of replicas")
print(f"trace(1 - H) = {np.trace(np.eye(ND) - H):.6f}")
CHECK_CLOSE(chi_c.mean(), 22, 4 * math.sqrt(44 / reps), "mean chi2 = n - p (4 s.e.)")
CHECK_CLOSE(chi_c.var(ddof=1), 44, 4 * math.sqrt((2 * 44**2 + 48 * 22) / reps), "var chi2 = 2(n - p) (4 s.e.)")
CHECK_CLOSE(rej_c, 0.05, 4 * bin_se(0.05, reps), "size of the 5 % test (4 s.e.)")
CHECK_CLOSE(np.trace(np.eye(ND) - H), 22, 1e-12, "tr(1 - H) = n - p")
CHECK_CLOSE(crit, 33.924, 1e-3, "chi2(22) 95 % point (table value 33.924)")

example("11.9", "Estimating sigma from the residuals")
rss_c = chi_c * SIG**2
s2_unb, s2_ml = rss_c / (ND - NP), rss_c / ND
sd_from_s = np.sqrt(s2_unb * XtXi[1, 1])
tq = stats.t.ppf(0.975, 22)
cov_t = float(np.mean(np.abs(bm[:, 1] - c_true[1]) <= tq * sd_from_s))
cov_z = float(np.mean(np.abs(bm[:, 1] - c_true[1]) <= 1.959964 * sd_from_s))
print(f"true sigma^2 = 0.04; over the {reps} replicas: mean RSS/(n - p) = {s2_unb.mean():.5f}, mean RSS/n = {s2_ml.mean():.5f}")
print(f"RSS/n is low by the factor (n - p)/n = {22 / 25:.2f}")
print(f"slope interval c1 +- q sd_hat with sigma estimated: coverage {cov_t:.4f} with Student t(22) q = {tq:.4f}, "
      f"{cov_z:.4f} with q = 1.96")
CHECK_CLOSE(s2_unb.mean(), 0.04, 4 * 0.04 * math.sqrt(2 / 22 / reps), "RSS/(n-p) unbiased (4 s.e.)")
CHECK_CLOSE(s2_ml.mean(), 0.04 * 22 / 25, 4 * 0.04 * math.sqrt(2 * 22) / 25 / math.sqrt(reps), "RSS/n mean (n-p)/n sigma^2")
CHECK_CLOSE(cov_t, 0.95, 4 * bin_se(0.95, reps), "t interval coverage 0.95 (4 s.e.)")
CHECK_CLOSE(cov_z, 2 * stats.t.cdf(1.959964, 22) - 1, 4 * bin_se(0.94, reps), "1.96 interval coverage = t(22) prob")

example("11.10", "The Gaussian-beam fit to a sinc^2 pattern")
g = 20 * np.log10(np.abs(np.sinc(U - 0.05)))
beta, cov, chi2 = sk.linear_fit(X, y1101, SIG)
xi = optimize.brentq(lambda v: np.sinc(v) ** 2 - 0.5, 0.3, 0.6)
pval = stats.chi2.sf(chi2, 22)
print("antenna pattern: uniform aperture sinc^2(u - 0.05) in dB, 25 points u = -0.6..0.6, noise 0.2 dB (seed 1101)")
print(f"quadratic fit: c = [{beta[0]:.4f}, {beta[1]:.4f}, {beta[2]:.4f}] +- "
      f"[{math.sqrt(cov[0, 0]):.4f}, {math.sqrt(cov[1, 1]):.4f}, {math.sqrt(cov[2, 2]):.4f}]")
print(f"chi2_min = {chi2:.2f} on 25 - 3 = 22 dof, p = {pval:.3f}")
print(f"boresight -c1/(2 c2) = {-beta[1] / (2 * beta[2]):.4f}, 3 dB beamwidth 2 sqrt(3.0103/-c2) = {beamwidth(beta):.4f}")
print(f"truth: boresight 0.05, beamwidth 2 x {xi:.6f} = {2 * xi:.4f}")
CHECK(np.max(np.abs(beta - np.linalg.solve(X.T @ X, X.T @ y1101))) < 1e-9, "QR = normal equations")
CHECK_CLOSE(chi2, 24.46, 0.005, "chi2_min = 24.46 (THEORY)")
CHECK_CLOSE(pval, 0.324, 0.0005, "p = 0.324 (THEORY)")
CHECK_CLOSE(xi, 0.442946, 1e-6, "half-power half-width of sinc^2")
CHECK_CLOSE(float(np.sinc(xi) ** 2), 0.5, 1e-12, "sinc^2 at the root = 1/2")

example("11.11", "The misfit is a noncentrality")
lam = float(np.sum(((np.eye(ND) - H) @ g) ** 2) / SIG**2)
b0 = np.linalg.solve(X.T @ X, X.T @ g)
ymm = g[None, :] + SIG * np.random.default_rng(1102).standard_normal((reps, ND))
bmm = np.linalg.solve(X.T @ X, X.T @ ymm.T).T
chim = np.sum((ymm - bmm @ X.T) ** 2, axis=1) / SIG**2
vc = bmm.var(axis=0, ddof=1)
print(f"noise-free fit (the estimator's limit): c = [{b0[0]:.4f}, {b0[1]:.4f}, {b0[2]:.4f}], "
      f"boresight {-b0[1] / (2 * b0[2]):.4f}, beamwidth {beamwidth(b0):.4f}")
print(f"misfit noncentrality lambda = |(1 - H) g|^2 / sigma^2 = {lam:.3f}")
rmis = (np.eye(ND) - H) @ g
print("noise-free residual (dB) at u = -0.6, -0.4, 0.05, 0.4, 0.6: "
      + ", ".join(f"{rmis[i]:+.3f}" for i in (0, 4, 13, 20, 24)))
CHECK(rmis[0] < 0 and rmis[4] > 0 and rmis[13] < 0 and rmis[20] > 0 and rmis[24] < 0,
      "misfit residual is M-shaped: - at the edges, + on the shoulders, - at the peak")
print(f"{reps} noisy replicas (seed 1102):")
print(f"  mean c = [{bmm[:, 0].mean():.4f}, {bmm[:, 1].mean():.4f}, {bmm[:, 2].mean():.4f}]")
print(f"  var(c1) = {vc[1]:.6f} (Gauss-Markov {cov[1, 1]:.6f}), var(c2) = {vc[2]:.5f} ({cov[2, 2]:.5f})")
print(f"  mean chi2_min = {chim.mean():.3f} (22 + lambda = {22 + lam:.3f})")
CHECK_CLOSE(lam, 6.232, 0.0005, "lambda = 6.232 (THEORY)")
for i in range(3):
    CHECK_CLOSE(vc[i], cov[i, i], 4 * se_var(cov[i, i], reps), f"var(c{i}) vs Gauss-Markov (4 s.e.)")
    CHECK_CLOSE(bmm[:, i].mean(), b0[i], 4 * math.sqrt(cov[i, i] / reps), f"mean c{i} = noise-free fit (4 s.e.)")
CHECK_CLOSE(chim.mean(), 22 + lam, 3 * math.sqrt(2 * (22 + 2 * lam) / reps), "mean chi2 = 22 + lambda (3 s.e.)")

example("11.12", "A test with little power and a biased beamwidth")
bws = beamwidth(bmm)
pr = float(np.mean(chim > crit))
pw = float(stats.ncx2.sf(crit, 22, lam))
bias_sd = (bws.mean() - 2 * xi) / bws.std(ddof=1)
print(f"beamwidth over replicas: mean {bws.mean():.4f}, sd {bws.std(ddof=1):.4f}; "
      f"bias vs truth {bws.mean() - 2 * xi:+.4f} = {bias_sd:.1f} sd")
print(f"chi2 test rejects at 5 % in {pr:.3f} of replicas (noncentral chi2(22, lambda): {pw:.3f})")
print("noise sigma (dB)   lambda    power of the 5 % test   bias / sd(beamwidth)")
tab = []
for s_ in (0.4, 0.2, 0.1, 0.05):
    lam_s = lam * (SIG / s_) ** 2
    pw_s = float(stats.ncx2.sf(crit, 22, lam_s))
    sd_bw = bws.std(ddof=1) * s_ / SIG
    tab.append((s_, lam_s, pw_s))
    print(f"      {s_:4.2f}         {lam_s:7.2f}         {pw_s:.3f}                {(beamwidth(b0) - 2 * xi) / sd_bw:6.1f}")
CHECK_CLOSE(pr, pw, 3 * bin_se(pw, reps), "power vs noncentral chi2 (3 s.e.)")
CHECK(abs(bws.mean() - 2 * xi) > 3 * bws.std(ddof=1) and pr < 0.5, "bias > 3 sd, yet the test passes in most replicas")
CHECK_CLOSE(bws.mean(), beamwidth(b0), 4 * bws.std(ddof=1) / math.sqrt(reps), "beamwidth -> noise-free fit's (4 s.e.)")
CHECK(tab[3][2] > 0.99 and tab[0][2] < 0.1, "power rises from <0.1 at 0.4 dB to >0.99 at 0.05 dB")
CHECK_CLOSE(tab[2][1], 4 * lam, 1e-12, "lambda scales as 1/sigma^2")

example("11.13", "Pearson's X^2 for batches of shots")
m_b, n_b, p_z = 10, 200, 0.8                       # Bloch z-component 0.6: P(up) = 0.8
rng = np.random.default_rng(1115)
kb = rng.binomial(n_b, p_z, m_b)
p_pool = kb.sum() / (m_b * n_b)
x2_one = sk.pearson_chi2(kb, n_b, np.full(m_b, p_pool))
print(f"qubit with r_z = 0.6, so P(up along z) = 0.8; {m_b} batches of {n_b} shots (seed 1115)")
print(f"up-counts: {' '.join(str(int(k)) for k in kb)}")
print(f"pooled p_hat = {p_pool:.4f}; Pearson X^2 = {x2_one:.2f} on {m_b} - 1 = {m_b - 1} dof, p = {stats.chi2.sf(x2_one, m_b - 1):.3f}")
x2_rep = np.empty(reps)
for i in range(reps):
    kk = rng.binomial(n_b, p_z, m_b)
    x2_rep[i] = sk.pearson_chi2(kk, n_b, np.full(m_b, kk.sum() / (m_b * n_b)))
rej9 = float(np.mean(x2_rep > stats.chi2.ppf(0.95, 9)))
print(f"{reps} further experiments: mean X^2 = {x2_rep.mean():.3f} (chi2(9): 9), variance {x2_rep.var(ddof=1):.2f} (18); "
      f"5 % test rejects {rej9:.4f}")
CHECK_CLOSE(x2_rep.mean(), 9, 4 * math.sqrt(18 / reps), "mean X^2 = m - 1 (4 s.e.)")
CHECK_CLOSE(x2_rep.var(ddof=1), 18, 4 * math.sqrt((2 * 18**2 + 48 * 9) / reps), "var X^2 = 2(m - 1) (4 s.e.)")
CHECK_CLOSE(rej9, 0.05, 4 * bin_se(0.05, reps), "size of the test with dof m - 1 (4 s.e.)")
CHECK_CLOSE(x2_one, float(np.sum((kb - n_b * p_pool) ** 2) / (n_b * p_pool * (1 - p_pool))), 1e-10, "X^2 by hand")

example("11.14", "Fisher's correction of the degrees of freedom")
crit10 = stats.chi2.ppf(0.95, 10)
rej10 = float(np.mean(x2_rep > crit10))
size10 = float(stats.chi2.sf(crit10, 9))
crit25 = stats.chi2.ppf(0.95, 25)
size25 = float(stats.chi2.sf(crit25, 22))
print(f"Pearson's count (dof = m = 10): critical value {crit10:.3f} instead of {stats.chi2.ppf(0.95, 9):.3f}")
print(f"  rejection rate of a correct model: {rej10:.4f} over the {reps} experiments; exact P(chi2(9) > {crit10:.3f}) = {size10:.4f}")
print(f"antenna fit with dof 25 instead of 22: critical value {crit25:.3f}, true size {size25:.4f}; "
      f"replicas of Example 11.3: {np.mean(chi_c > crit25):.4f}")
CHECK_CLOSE(rej10, size10, 4 * bin_se(size10, reps), "rejection with wrong dof = chi2(9) tail (4 s.e.)")
CHECK_CLOSE(float(np.mean(chi_c > crit25)), size25, 4 * bin_se(size25, reps), "antenna: wrong dof size (4 s.e.)")
CHECK(size10 < 0.035 and size25 < 0.025, "too many dof make the test conservative")

# =============================================================================
# 11.3 Nonlinear fits and weights
# =============================================================================

example("11.15", "Three ways to fit a constant to photon counts")
mu, nw = 4.0, 20000
kc = np.random.default_rng(1103).poisson(mu, nw).astype(float)
m_mle = kc.mean()
m_pear = math.sqrt(np.mean(kc * kc))
wn = 1 / np.maximum(kc, 1)
m_ney = float(np.sum(wn * kc) / np.sum(wn))
kk = np.arange(200)
pk = stats.poisson.pmf(kk, mu)
ney_lim = float(np.sum(pk * (kk >= 1)) / np.sum(pk / np.maximum(kk, 1)))
m2, m4 = mu + mu**2, mu**4 + 6 * mu**3 + 7 * mu**2 + mu
se_pear = math.sqrt((m4 - m2**2) / nw) / (2 * math.sqrt(m2))
se_ney = float(np.std((kc >= 1) - m_ney * wn, ddof=1) / np.mean(wn) / math.sqrt(nw))
# a direct minimization of each criterion, as a second method
f_pear = optimize.minimize_scalar(lambda m: float(np.sum((kc - m) ** 2) / m), bounds=(1, 10), method="bounded",
                                  options={"xatol": 1e-10}).x
f_ney = optimize.minimize_scalar(lambda m: float(np.sum((kc - m) ** 2 * wn)), bounds=(1, 10), method="bounded",
                                 options={"xatol": 1e-10}).x
f_mle = optimize.minimize_scalar(lambda m: float(np.sum(m - kc * math.log(m))), bounds=(1, 10), method="bounded",
                                 options={"xatol": 1e-10}).x
print(f"constant fitted to {nw} Poisson(4) counts (seed 1103):")
print(f"  Poisson MLE (mean)               {m_mle:.4f}   limit 4")
print(f"  Pearson chi2 (sigma^2 = mu)       {m_pear:.4f}   limit sqrt(mu^2 + mu) = {math.sqrt(m2):.4f}")
print(f"  Neyman chi2 (sigma^2 = max(k,1))  {m_ney:.4f}   limit {ney_lim:.4f}")
print(f"direct minimization of each criterion agrees (max difference {BELOW(max(abs(f_pear - m_pear), abs(f_ney - m_ney), abs(f_mle - m_mle)), 1e-6, 'closed forms = direct minimization')})")
CHECK_CLOSE(m_mle, mu, 3 * math.sqrt(mu / nw), "MLE vs 4 (3 s.e.)")
CHECK_CLOSE(m_pear, math.sqrt(m2), 3 * se_pear, "Pearson vs sqrt(mu^2 + mu) (3 s.e.)")
CHECK_CLOSE(m_ney, ney_lim, 3 * se_ney, "Neyman vs its limit (3 s.e.)")
CHECK(max(abs(f_pear - m_pear), abs(f_ney - m_ney), abs(f_mle - m_mle)) < 1e-6, "closed forms = direct minimization")

example("11.16", "The limits of the three fits")
print("  mu    Pearson limit - mu   1/2 - 1/(8 mu)   Neyman limit - mu")
ney_tab = {}
for m_ in (1, 2, 4, 10, 30, 100, 1000):
    kk = np.arange(int(5 * m_ + 200))
    pk = stats.poisson.pmf(kk, m_)
    nl = float(np.sum(pk * (kk >= 1)) / np.sum(pk / np.maximum(kk, 1)))
    ney_tab[m_] = nl - m_
    pl = math.sqrt(m_ * m_ + m_) - m_
    print(f"{m_:5d}      {pl:.4f}              {0.5 - 1 / (8 * m_):.4f}          {nl - m_:+.4f}")
    if m_ >= 30:
        CHECK_CLOSE(pl, 0.5 - 1 / (8 * m_), 1 / (16 * m_**2) + 1e-12, f"Pearson bias series at mu = {m_}")
# Neyman: E[1/k | k >= 1] series gives limit ~ mu - 1 - 1/mu
CHECK_CLOSE(ney_tab[1000], -1.0010, 2e-4, "Neyman bias -> -1 - 1/mu at mu = 1000")
CHECK_CLOSE(ney_tab[4], -1.1288, 1e-4, "Neyman bias at mu = 4")
CHECK(all(abs(v + 1) < 0.2 for k_, v in ney_tab.items() if k_ >= 4), "Neyman bias about one count for mu >= 4")

example("11.17", "IRLS converges to the binomial MLE")
t = np.round(np.arange(41) * 0.1, 10)
nsh, th_true = 200, np.array([0.5, 0.95, 0.02])
J = sk.rabi_jacobian(t, th_true)
hstep = 1e-6
Jfd = np.column_stack([(sk.rabi_model(t, th_true + hstep * e) - sk.rabi_model(t, th_true - hstep * e)) / (2 * hstep)
                       for e in np.eye(3)])
p_true = sk.rabi_model(t, th_true)
wts = nsh / (p_true * (1 - p_true))
print(f"rabi_jacobian vs central differences: max |difference| {BELOW(np.max(np.abs(J - Jfd)), 1e-8, 'analytic Jacobian')}")
print(f"weights n/(p(1 - p)) at the truth: {wts.min():.1f} at mid-swing, {wts.max():.1f} at the nodes, ratio {wts.max() / wts.min():.2f}")
CHECK(np.max(np.abs(J - Jfd)) < 1e-8, "analytic Jacobian = central differences")
CHECK_CLOSE(J[5, 0], 0.95 * math.pi * 0.5, 1e-12, "dP/df at t = 0.5")
CHECK_CLOSE(wts.max(), 200 / (0.02 * 0.98), 1e-9, "node weight 200/(0.02 x 0.98)")
CHECK_CLOSE(wts.min(), 200 / (0.495 * 0.505), 1e-9, "mid-swing weight 200/(0.495 x 0.505)")

kr = np.random.default_rng(1104).binomial(nsh, p_true)
th_n, _ = sk.fit_rabi(t, nsh * p_true, nsh, [0.49, 0.9, 0.05])
print(f"noise-free counts k = n P(t): fit_rabi returns ({th_n[0]:.10f}, {th_n[1]:.10f}, {th_n[2]:.10f})")
th = np.array([0.49, 0.9, 0.05])
y = kr / nsh
print("scan of seed 1104, IRLS from (0.49, 0.9, 0.05):")
print(" iter    f (MHz)      A         B        largest step")
steps = []
for it in range(1, 9):
    pp = sk.rabi_model(t, th)
    jj = sk.rabi_jacobian(t, th)
    ww = nsh / (pp * (1 - pp))
    st = np.linalg.solve(jj.T @ (ww[:, None] * jj), jj.T @ (ww * (y - pp)))
    th = th + st
    steps.append(float(np.max(np.abs(st))))
    if it <= 5:
        print(f"  {it}    {th[0]:.7f}   {th[1]:.5f}   {th[2]:.5f}     {steps[-1]:.1e}")
ratios = [steps[i + 1] / steps[i] for i in range(3, 7)]
print(f"step ratios, iterations 4 to 8: {', '.join(f'{q:.3f}' for q in ratios)} (linear convergence)")
it_n = 8
while steps[-1] >= 1e-13:
    pp = sk.rabi_model(t, th)
    jj = sk.rabi_jacobian(t, th)
    ww = nsh / (pp * (1 - pp))
    st = np.linalg.solve(jj.T @ (ww[:, None] * jj), jj.T @ (ww * (y - pp)))
    th = th + st
    steps.append(float(np.max(np.abs(st))))
    it_n += 1
print(f"the 1e-13 stopping rule of fit_rabi is met at iteration {it_n}")
CHECK(13 <= it_n <= 15, "about fourteen iterations to 1e-13")
CHECK(np.max(np.abs(th_n - th_true)) < 1e-10, "noise-free data: true parameters recovered")
CHECK(all(0.08 < q < 0.16 for q in ratios), "linear convergence, ratio about 0.12")
CHECK(steps[-1] < 1e-7, "steps shrink below 1e-7 by iteration 8")

example("11.18", "The Rabi scan fitted by maximum likelihood")
th, cf = sk.fit_rabi(t, kr, nsh, [0.49, 0.9, 0.05])


def nll_rabi(v):
    p = sk.rabi_model(t, v)
    if np.any(p <= 0) or np.any(p >= 1):
        return 1e300
    return -float(np.sum(kr * np.log(p) + (nsh - kr) * np.log1p(-p)))


th_nm = optimize.minimize(nll_rabi, [0.49, 0.9, 0.05], method="Nelder-Mead",
                          options={"xatol": 1e-11, "fatol": 1e-12, "maxiter": 20000, "maxfev": 40000}).x
p_hat = sk.rabi_model(t, th)
x2 = sk.pearson_chi2(kr, nsh, p_hat)
se = np.sqrt(np.diag(cf))
print(f"Rabi scan (seed 1104), binomial MLE by IRLS: f = {th[0]:.5f} +- {se[0]:.5f} MHz, "
      f"A = {th[1]:.4f} +- {se[1]:.4f}, B = {th[2]:.4f} +- {se[2]:.4f}")
print(f"Nelder-Mead on the log-likelihood: f = {th_nm[0]:.5f}, A = {th_nm[1]:.4f}, B = {th_nm[2]:.4f} "
      f"(max difference {BELOW(np.max(np.abs(th - th_nm)), 1e-6, 'IRLS = Nelder-Mead')})")
print(f"Pearson X^2 = {x2:.2f} on 41 - 3 = 38 dof, p = {stats.chi2.sf(x2, 38):.3f}")
CHECK(np.max(np.abs(th - th_nm)) < 1e-6, "IRLS = direct maximization (1e-6)")
CHECK_CLOSE(th[0], 0.50053, 5e-6, "f = 0.50053 (THEORY)")
CHECK_CLOSE(se[0], 0.00093, 5e-6, "sd(f) = 0.00093 (THEORY)")
CHECK_CLOSE(x2, 55.19, 0.005, "X^2 = 55.19 (THEORY)")
# the inverse-Fisher covariance against the observed information (numerical Hessian of the NLL)
hs = np.array([1e-6, 1e-5, 1e-5])
Hn = np.zeros((3, 3))
for a in range(3):
    for c in range(3):
        ea, ec = np.eye(3)[a] * hs[a], np.eye(3)[c] * hs[c]
        Hn[a, c] = (nll_rabi(th + ea + ec) - nll_rabi(th + ea - ec) - nll_rabi(th - ea + ec) + nll_rabi(th - ea - ec)) / (4 * hs[a] * hs[c])
se_obs = np.sqrt(np.diag(np.linalg.inv(Hn)))
print(f"observed-information errors (numerical Hessian): {se_obs[0]:.5f}, {se_obs[1]:.4f}, {se_obs[2]:.4f}")
CHECK(np.max(np.abs(se_obs / se - 1)) < 0.1, "expected and observed information agree to 10 %")

example("11.19", "What the unweighted fit throws away")
j = sk.rabi_jacobian(t, th)
v_mle = np.diag(p_hat * (1 - p_hat) / nsh)
jji = np.linalg.inv(j.T @ j)
c_ols = jji @ j.T @ v_mle @ j @ jji
th_ols = np.array([0.49, 0.9, 0.05])        # unweighted Gauss-Newton: each step is a linear_fit of the residual
for _ in range(60):
    th_ols = th_ols + sk.linear_fit(sk.rabi_jacobian(t, th_ols), y - sk.rabi_model(t, th_ols), 1.0)[0]
print(f"unweighted least squares on the same scan: f = {th_ols[0]:.5f}, A = {th_ols[1]:.4f}, B = {th_ols[2]:.4f}")
print(f"sandwich covariance: sd(f) = {math.sqrt(c_ols[0, 0]):.5f} MHz, sd(A) = {math.sqrt(c_ols[1, 1]):.4f}, "
      f"sd(B) = {math.sqrt(c_ols[2, 2]):.4f}")
eff = np.diag(cf) / np.diag(c_ols)
print(f"efficiency (Fisher variance / OLS variance): f {eff[0]:.3f}, A {eff[1]:.3f}, B {eff[2]:.3f}")
print(f"min eigenvalue of Cov(OLS) - Cov(MLE): {np.linalg.eigvalsh(c_ols - cf).min():.1e}")
CHECK(np.linalg.eigvalsh(c_ols - cf).min() > -1e-15, "Gauss-Markov: Cov(OLS) - Cov(weighted) PSD")
CHECK_CLOSE(eff[0], 0.817, 0.0005, "efficiency of f 0.817 (THEORY)")
CHECK_CLOSE(eff[2], 0.394, 0.0005, "efficiency of B 0.394 (THEORY)")
jo = sk.rabi_jacobian(t, th_ols)
CHECK(np.max(np.abs(jo.T @ (sk.rabi_model(t, th_ols) - y))) < 1e-10, "OLS solves the unweighted normal equations")

example("11.20", "Four hundred simulated scans")
reps_r = 400
rng = np.random.default_rng(1105)
fits, x2s = [], []
for _ in range(reps_r):
    kk_ = rng.binomial(nsh, sk.rabi_model(t, th_true))
    tt, _ = sk.fit_rabi(t, kk_, nsh, th_true)
    fits.append(tt)
    x2s.append(sk.pearson_chi2(kk_, nsh, sk.rabi_model(t, tt)))
fits, x2s = np.array(fits), np.array(x2s)
_, cf_true = sk.fit_rabi(t, nsh * p_true, nsh, th_true, iters=0)
rej = float(np.mean(stats.chi2.sf(x2s, 38) < 0.05))
print(f"{reps_r} simulated scans (seed 1105): sd(f) = {fits[:, 0].std(ddof=1):.5f} MHz "
      f"(Fisher {math.sqrt(cf_true[0, 0]):.5f}); mean f = {fits[:, 0].mean():.5f}")
print(f"mean Pearson X^2 = {x2s.mean():.2f} (dof 38); p < 0.05 in {rej:.4f} of scans")
print(f"this scan's X^2 = {x2:.2f} is exceeded by {np.mean(x2s >= x2):.4f} of the simulated scans")
CHECK_CLOSE(fits[:, 0].var(ddof=1), cf_true[0, 0], 3 * se_var(cf_true[0, 0], reps_r), "var(f) vs Fisher (3 s.e.)")
CHECK_CLOSE(fits[:, 0].mean(), 0.5, 4 * math.sqrt(cf_true[0, 0] / reps_r), "f unbiased (4 s.e.)")
CHECK_CLOSE(x2s.mean(), 38, 3 * math.sqrt(76 / reps_r), "mean X^2 = 38 (3 s.e.)")
CHECK_CLOSE(rej, 0.05, 3 * bin_se(0.05, reps_r), "5 % of correct scans fail the 5 % test (3 s.e.)")
CHECK_CLOSE(float(np.mean(x2s >= x2)), stats.chi2.sf(x2, 38), 4 * bin_se(0.035, reps_r), "tail fraction vs p = 0.035")

# =============================================================================
# 11.4 Spectral estimation
# =============================================================================

# a tone in noise and Parseval (checked, not quoted)
nn = 256
rng = np.random.default_rng(1116)
n_ = np.arange(nn)
xt = np.exp(2j * np.pi * 32 * n_ / nn) + sk.complex_noise(rng, nn)
f_, I_ = sk.periodogram(xt)
pk_bin = int(np.argmax(I_))
noise_bins = np.delete(I_, pk_bin)
CHECK(pk_bin == 32, "the tone is in bin 32")
CHECK_CLOSE(I_.mean(), np.mean(np.abs(xt) ** 2), 1e-12, "Parseval: mean periodogram = mean power")
CHECK_CLOSE(I_[pk_bin], nn + 1, 4 * math.sqrt(2 * nn), "peak = N A^2 + S within 4 sd of the noise cross term")
CHECK_CLOSE(noise_bins.mean(), 1, 4 / math.sqrt(nn - 1), "noise bins mean 1 (4 s.e.)")
_, I2 = sk.periodogram(xt, fs=1000.0)
CHECK(np.allclose(I2 * 1000.0, I_), "density scaling: I(fs) = I(1)/fs")

example("11.21", "The periodogram does not converge")
rng = np.random.default_rng(1106)
cn = lambda shape: (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / math.sqrt(2)
for nn_, rr in ((32, 2000), (1024, 64)):
    _, pp = sk.periodogram(cn((rr, nn_)))
    m_, v_ = float(pp.mean()), float(pp.var(ddof=1))
    tail3 = float(np.mean(pp > 3))
    print(f"complex unit noise, N = {nn_:4d}: periodogram mean {m_:.4f}, variance {v_:.4f} "
          f"({pp.size} ordinates); P(I > 3) = {tail3:.4f}")
    CHECK_CLOSE(v_, 1.0, 3 * math.sqrt(8 / pp.size), f"N = {nn_}: variance 1 (3 s.e.)")
    CHECK_CLOSE(m_, 1.0, 3 / math.sqrt(pp.size), f"N = {nn_}: mean 1 (3 s.e.)")
    CHECK_CLOSE(tail3, math.exp(-3), 4 * bin_se(math.exp(-3), pp.size), f"N = {nn_}: Exp(1) tail e^-3 (4 s.e.)")
print(f"Exp(1): mean 1, variance 1, P(I > 3) = e^-3 = {math.exp(-3):.4f}")

example("11.22", "Leakage: the Fejer kernel and the Hann window")
nn = 32
on_bin = np.exp(2j * np.pi * 8 * np.arange(nn) / nn)
pk_r = sk.expected_periodogram(np.outer(on_bin, on_bin.conj()))[8]
pk_h = sk.expected_periodogram(np.outer(on_bin, on_bin.conj()), sk.hann(nn))[8]
print(f"N = 32, unit tone on bin 8: peak of the expected periodogram {pk_r:.4f} = N (rectangular), "
      f"{pk_h:.4f} = 2N/3 (Hann, {10 * math.log10(pk_r / pk_h):.2f} dB lower)")
print("tone between bins 8 and 9 (8.5 cycles per record), dB re the same window's on-bin peak:")
print("  bin    rectangular   Fejer closed form   Hann")
a_tone = np.exp(2j * np.pi * 8.5 * np.arange(nn) / nn)
cov_tone = np.outer(a_tone, a_tone.conj())
e_rect = sk.expected_periodogram(cov_tone)
e_hann = sk.expected_periodogram(cov_tone, sk.hann(nn))
fej = lambda d: (math.sin(math.pi * d) / (nn * math.sin(math.pi * d / nn))) ** 2 * nn
for kbin in (8, 9, 10, 12, 16, 24):
    d = 8.5 - kbin
    if kbin in (8, 12, 24):
        print(f"  {kbin:3d}     {10 * np.log10(e_rect[kbin] / pk_r):7.2f}        {10 * math.log10(fej(d) / nn):7.2f}"
              f"         {10 * np.log10(e_hann[kbin] / pk_h):7.2f}")
    CHECK_CLOSE(e_rect[kbin], fej(d), 1e-9, f"expected periodogram = Fejer kernel at bin {kbin}")
print(f"scalloping at half a bin: rectangular {10 * math.log10(fej(0.5) / nn):.2f} dB "
      f"(1/(N sin(pi/2N)) squared; 2/pi gives {20 * math.log10(2 / math.pi):.2f} dB), Hann {10 * np.log10(e_hann[8] / pk_h):.2f} dB")
ewn = sk.expected_periodogram(np.eye(nn), sk.hann(nn))
ewr = sk.expected_periodogram(np.eye(nn))
print(f"white noise S = 1 through either window: expected periodogram 1 in every bin "
      f"(max deviation {BELOW(max(np.max(np.abs(ewn - 1)), np.max(np.abs(ewr - 1))), 1e-12, 'white noise flat')})")
CHECK_CLOSE(pk_r, nn, 1e-10, "on-bin peak N")
CHECK_CLOSE(pk_h, 2 * nn / 3, 1e-10, "Hann on-bin peak (sum w)^2/sum w^2 = 2N/3")
CHECK(max(np.max(np.abs(ewn - 1)), np.max(np.abs(ewr - 1))) < 1e-12, "white noise gives S in every bin")
CHECK(e_hann[16] / pk_h < 1e-3 * e_rect[16] / pk_r, "Hann leakage 7.5 bins away > 30 dB below rectangular")
CHECK_CLOSE(10 * math.log10(fej(0.5) / nn), 20 * math.log10(1 / (nn * math.sin(math.pi / (2 * nn)))), 1e-12,
            "scalloping 1/(N sin(pi/2N))")
CHECK_CLOSE(10 * np.log10(e_hann[8] / pk_h), -1.42, 0.005, "Hann scalloping 1.42 dB")

# Bartlett = mean of disjoint periodograms (THEORY test sketch; checked, not quoted)
x2r = np.random.default_rng(2).standard_normal(4096) + 0j
_, s_b = sk.welch_psd(x2r, 256, fs=1.0, window=None, overlap=0.0)
s_hand = np.mean([sk.periodogram(x2r[i:i + 256])[1] for i in range(0, 4096, 256)], axis=0)
rec4 = np.random.default_rng(1117).standard_normal((200, 4096)) / math.sqrt(2) \
    + 1j * np.random.default_rng(1118).standard_normal((200, 4096)) / math.sqrt(2)
_, sb4 = sk.welch_psd(rec4, 256, window=None, overlap=0.0)
_, sp4 = sk.periodogram(rec4)
CHECK(np.max(np.abs(s_b - s_hand)) < 1e-12, "Bartlett = mean of disjoint periodograms")
CHECK_CLOSE(sb4.var(ddof=1), 1 / 16, 4 / 16 * math.sqrt((2 + 6 / 16) / sb4.size), "Bartlett variance 1/K (4 s.e.)")
CHECK_CLOSE(sp4.var(ddof=1), 1.0, 4 * math.sqrt(8 / sp4.size), "raw periodogram variance 1 (4 s.e.)")
CHECK_CLOSE(abs(np.mean(sk.welch_psd(x2r, 256)[1]) - 1), 0.0, 0.05, "Hann 50 %: unit noise level (THEORY sketch)")

example("11.23", "Welch: tapered, overlapping segments")
rec = cn((100, 8192))
_, pb = sk.welch_psd(rec, 256, window=None, overlap=0.0)
_, pw_ = sk.welch_psd(rec, 256, window="hann", overlap=0.5)
hw = sk.hann(256)
rho1 = float(np.sum(hw[:128] * hw[128:]) ** 2 / np.sum(hw * hw) ** 2)
kseg = (8192 - 256) // 128 + 1
vw = (1 + 2 * (1 - 1 / kseg) * rho1) / kseg
vb_ = float(pb.var(ddof=1))
vw_ = float(pw_[:, ::4].var(ddof=1))
print(f"Hann 256: sum w_n w_(n+128) = {np.sum(hw[:128] * hw[128:]):.4f} = L/16, sum w^2 = {np.sum(hw * hw):.4f} = 3L/8; "
      f"rho(1) = {rho1:.6f} = 1/36")
print(f"100 records of 8192 samples (seed 1106), 256-sample segments:")
print(f"  Bartlett, 32 segments:          variance {vb_:.5f} (1/32 = {1 / 32:.5f})")
print(f"  Welch, Hann 50 %, {kseg} segments: variance {vw_:.5f} (theory {vw:.5f})")
fs_, ps_ = signal.welch(rec[0], fs=1.0, window="hann", nperseg=256, noverlap=128, detrend=False,
                        return_onesided=False, scaling="density")
print(f"welch_psd vs scipy.signal.welch (Hann, 50 %, two-sided): max difference {BELOW(np.max(np.abs(ps_ - pw_[0])), 1e-12, 'welch_psd = scipy')}; "
      f"Bartlett = mean of 16 disjoint periodograms (max difference {BELOW(np.max(np.abs(s_b - s_hand)), 1e-12, 'Bartlett = mean of periodograms')})")
CHECK_CLOSE(np.sum(hw[:128] * hw[128:]), 256 / 16, 1e-10, "sum w_n w_n+L/2 = L/16")
CHECK_CLOSE(np.sum(hw * hw), 3 * 256 / 8, 1e-10, "sum w^2 = 3L/8")
CHECK_CLOSE(rho1, 1 / 36, 1e-12, "rho(1) = 1/36")
CHECK_CLOSE(vb_, 1 / 32, 3 / 32 * math.sqrt((2 + 6 / 32) / pb.size), "Bartlett 1/32 (3 s.e.)")
CHECK_CLOSE(vw_, vw, 3 * vw * math.sqrt((2 + 6 / kseg) / pw_[:, ::4].size), "Welch variance (3 s.e.)")
CHECK(np.max(np.abs(ps_ - pw_[0])) < 1e-12, "welch_psd = scipy.signal.welch")
CHECK_CLOSE(vw_, 0.01670, 0.000005, "Welch 0.01670 (THEORY)")
CHECK_CLOSE(vb_, 0.03155, 0.000005, "Bartlett 0.03155 (THEORY)")


def welch_var_theory(L, hop, nrec, w):
    """(1/K)[1 + 2 sum_j (1 - j/K) rho(j)] for K segments of length L at hop."""
    K = (nrec - L) // hop + 1
    s = 0.0
    for jj_ in range(1, K):
        sh = jj_ * hop
        if sh >= L:
            break
        rho = (np.sum(w[:L - sh] * w[sh:]) / np.sum(w * w)) ** 2
        s += (1 - jj_ / K) * rho
    return K, (1 + 2 * s) / K


example("11.24", "Resolution, overlap and diminishing returns")
enbw_h = 256 * np.sum(hw**2) / np.sum(hw) ** 2
print(f"equivalent noise bandwidth L sum w^2/(sum w)^2: rectangular 1.0000 bins, Hann {enbw_h:.4f} bins")
print("Hann segments of 256 in 8192 samples:")
print(" overlap   hop    K     variance (theory)   variance (100 records)   K x variance")
rec_o = cn((100, 8192))
res_o = []
for ov in (0.0, 0.5, 0.75, 0.875):
    hop = int(round(256 * (1 - ov)))
    K_, vt = welch_var_theory(256, hop, 8192, hw)
    _, po = sk.welch_psd(rec_o, 256, window="hann", overlap=ov)
    vm = float(po[:, ::4].var(ddof=1))
    res_o.append((ov, K_, vt, vm))
    print(f"  {100 * ov:4.1f} %   {hop:3d}   {K_:3d}      {vt:.5f}              {vm:.5f}              {K_ * vt:.3f}")
    CHECK_CLOSE(vm, vt, 4 * vt * math.sqrt((2 + 6 / K_) / po[:, ::4].size), f"Welch variance at {ov:.3f} overlap (4 s.e.)")
CHECK_CLOSE(enbw_h, 1.5, 1e-12, "Hann ENBW 1.5 bins")
CHECK_CLOSE(res_o[0][2], 1 / 32, 1e-12, "no overlap: Hann segments independent, 1/32")
CHECK(res_o[3][2] > 0.9 * res_o[2][2], "beyond 75 % overlap the variance hardly falls")
CHECK_CLOSE(res_o[2][2] / res_o[1][2], 0.9, 0.05, "75 % overlap gains only about 10 % over 50 %")

# the clutter covariance (checked; summarized in the next example)
npul, prf, sf, cnr = 32, 1000.0, 10.0, 1e4
cov_c = sk.gaussian_clutter_cov(npul, prf, sf, cnr)
for lag in (1, 2, 5, 10, 22):
    rho = math.exp(-2 * math.pi**2 * sf**2 * (lag / prf) ** 2)
    CHECK_CLOSE(cov_c[lag, 0] / cnr, rho, 1e-12, f"clutter correlation at {lag} ms")
ep_c = sk.expected_periodogram(cov_c - np.eye(npul))
CHECK_CLOSE(ep_c.mean(), cnr, 1e-8, "mean expected periodogram = trace/N = CNR")
CHECK_CLOSE(cov_c[0, 0], cnr + 1, 1e-12, "lag-0 covariance = CNR + noise")

example("11.25", "Clutter leakage into the 250 Hz bin")
lc = np.linalg.cholesky(cov_c)
gates = 4000
rng = np.random.default_rng(1107)
zc = ((rng.standard_normal((gates, npul)) + 1j * rng.standard_normal((gates, npul))) / math.sqrt(2)) @ lc.T
leak, pk_db, one_gate = {}, {}, {}
print(f"sigma_f = 10 Hz, CNR 40 dB, 32 pulses at 1 kHz: bins of {prf / npul:.2f} Hz; bin 8 = 250 Hz = {250 * 0.1 / 2:.1f} m/s "
      f"at lambda = 0.1 m")
print(f"gaussian_clutter_cov: correlation {cov_c[1, 0] / cnr:.6f} at 1 ms, {cov_c[22, 0] / cnr:.4f} at 22 ms; "
      f"mean expected clutter periodogram {ep_c.mean():.1f} = CNR")
print(f"{gates} range gates (seed 1107); dB re the noise level:")
for name, win in (("rectangular", None), ("Hann", sk.hann(npul))):
    ex = sk.expected_periodogram(cov_c, win) / prf
    fq, pg = sk.periodogram(zc, prf, win)
    av = pg.mean(axis=0)
    z = np.max(np.abs(av / ex - 1)) * math.sqrt(gates)
    leak[name] = 10 * np.log10(sk.expected_periodogram(cov_c - np.eye(npul), win)[8])
    pk_db[name] = 10 * np.log10(ex[0] * prf)
    one_gate[name] = pg[:, 8] / ex[8]
    print(f"  {name:11s}: one gate {10 * np.log10(pg[0, 8] * prf):6.1f}; average of {gates} gates "
          f"{10 * np.log10(av[8] * prf):6.1f}; expected {10 * np.log10(ex[8] * prf):6.1f}; peak bin {pk_db[name]:5.1f}")
    CHECK(z < 4.5, f"{name}: gate average = expected periodogram in all 32 bins (4.5 s.e.)")
print(f"  clutter leakage alone at 250 Hz: rectangular {leak['rectangular']:.1f} dB, Hann {leak['Hann']:.1f} dB")
print(f"  Hann costs {pk_db['rectangular'] - pk_db['Hann']:.1f} dB in the peak bin")
env8 = 10 * math.log10(1 / (2 * npul**2 * math.sin(math.pi * 8 / npul) ** 2))
print(f"  Fejer envelope 8 bins out, averaged over a sidelobe, 1/(2 N^2 sin^2(8 pi/N)): {env8:.1f} dB re the peak; "
      f"peak {pk_db['rectangular']:.1f} dB {env8:+.1f} dB = {pk_db['rectangular'] + env8:.1f} dB")
CHECK(abs(pk_db["rectangular"] + env8 - leak["rectangular"]) < 1.0, "envelope estimate within 1 dB of the leakage")
CHECK(leak["rectangular"] > 20, "rectangular: clutter-limited at 250 Hz")
CHECK(leak["Hann"] < -10, "Hann: noise-limited at 250 Hz")
CHECK_CLOSE(leak["rectangular"], 24.4, 0.05, "rectangular leakage 24.4 dB (THEORY)")
CHECK_CLOSE(leak["Hann"], -14.3, 0.05, "Hann leakage -14.3 dB (THEORY)")
CHECK_CLOSE(pk_db["rectangular"] - pk_db["Hann"], 1.1, 0.05, "Hann peak cost 1.1 dB (THEORY)")

example("11.26", "One range gate is one exponential draw")
og = one_gate["rectangular"]
print("250 Hz bin, rectangular window, each gate divided by the expected value:")
print(f"  mean {og.mean():.4f}, sd {og.std(ddof=1):.4f}; fraction above 2: {np.mean(og > 2):.4f} (e^-2 = {math.exp(-2):.4f}); "
      f"below 0.1: {np.mean(og < 0.1):.4f} (1 - e^-0.1 = {1 - math.exp(-0.1):.4f})")
print(f"  10 % to 90 % range of one gate: {10 * np.log10(np.quantile(og, 0.1)):.1f} dB to {10 * np.log10(np.quantile(og, 0.9)):+.1f} dB "
      f"(Exp(1): {10 * math.log10(-math.log(0.9)):.1f} to {10 * math.log10(-math.log(0.1)):+.1f} dB)")
print(f"  averaging K gates: sd of the mean in dB about 4.34/sqrt(K): {4.34 / math.sqrt(16):.2f} dB for K = 16, "
      f"{4.34 / math.sqrt(gates):.3f} dB for K = {gates}")
CHECK_CLOSE(og.mean(), 1, 4 / math.sqrt(gates), "mean 1 (4 s.e.)")
CHECK_CLOSE(og.std(ddof=1), 1, 4 * math.sqrt(8 / gates) / 2, "sd 1 (4 s.e.)")
CHECK_CLOSE(float(np.mean(og > 2)), math.exp(-2), 4 * bin_se(math.exp(-2), gates), "tail e^-2 (4 s.e.)")
CHECK_CLOSE(float(np.mean(og < 0.1)), 1 - math.exp(-0.1), 4 * bin_se(0.095, gates), "lower tail (4 s.e.)")
CHECK_CLOSE(10 / math.log(10), 4.343, 1e-3, "10 log10 e = 4.34 dB per unit relative sd")

# =============================================================================
# Exercise answers
# =============================================================================

print("\n--- Exercise answers")
# 11.2: conditioning of uncentred quadratic designs
kap = {}
for sh in (0.0, 0.6, 2.0):
    Xu = np.column_stack([np.ones(25), U + sh, (U + sh) ** 2])
    kap[sh] = np.linalg.cond(Xu)
print(f"11.2: kappa of the quadratic design: u in [-0.6, 0.6] {kap[0.0]:.2f}; [0, 1.2] {kap[0.6]:.1f}; "
      f"[1.4, 2.6] {kap[2.0]:.0f}")
CHECK(kap[0.6] > 2 * kap[0.0] and kap[2.0] > 25 * kap[0.0], "Ex 11.2: uncentred designs are worse conditioned")
# 11.3: slope variance sigma^2 / sum u^2
print(f"11.3: var(slope) = sigma^2/sum u^2 = {SIG**2 / su2:.6f}; with n = 100 points over the same span: "
      f"{SIG**2 / float(np.sum(np.linspace(-0.6, 0.6, 100) ** 2)):.6f}")
CHECK_CLOSE(SIG**2 / su2, 0.012308, 1e-6, "Ex 11.3: slope variance")
CHECK_CLOSE(SIG**2 / float(np.sum(np.linspace(-0.6, 0.6, 100) ** 2)), 0.003267, 1e-6, "Ex 11.3: 100 points")
r113 = float(np.sum(np.linspace(-0.6, 0.6, 100) ** 2)) / su2
print(f"11.3: four times the points cut the slope variance by {r113:.2f} (the span is fixed)")
CHECK_CLOSE(r113, 3.77, 0.005, "Ex 11.3: ratio 3.77, not 4")
# 11.4: Laplace errors, mean against median
lap = np.random.default_rng(1119).laplace(0.0, 1.0, (4000, 201))
r_lap = float(lap.mean(axis=1).var(ddof=1) / np.median(lap, axis=1).var(ddof=1))
print(f"11.4: Laplace errors (b = 1, n = 201, seed 1119): var(mean)/var(median) = {r_lap:.3f} (asymptotically 2)")
CHECK(1.7 < r_lap < 2.2, "Ex 11.4: the median beats least squares by about 2 for Laplace errors")
# 11.8: Stern-Gerlach calibration with sigma estimated
q10 = stats.t.ppf(0.975, 10)
print(f"11.8: sigma_hat = {math.sqrt(0.033):.3f} mm; t(10) 97.5 % point {q10:.3f}; "
      f"coverage of +-1.96 with 10 dof {2 * stats.t.cdf(1.959964, 10) - 1:.3f}")
CHECK_CLOSE(q10, 2.228, 5e-4, "Ex 11.8: t(10) quantile")
CHECK_CLOSE(2 * stats.t.cdf(1.959964, 10) - 1, 0.92, 0.005, "Ex 11.8: 1.96 covers 92 % at 10 dof")
# 11.9: noise level for power 0.9
s90 = optimize.brentq(lambda s_: stats.ncx2.sf(crit, 22, lam * (SIG / s_) ** 2) - 0.9, 0.02, 0.4)
print(f"11.9: power 0.9 needs lambda = {lam * (SIG / s90) ** 2:.2f}, i.e. sigma = {s90:.4f} dB; "
      f"bias there {(beamwidth(b0) - 2 * xi) / (bws.std(ddof=1) * s90 / SIG):.1f} sd")
CHECK_CLOSE(stats.ncx2.sf(crit, 22, lam * (SIG / s90) ** 2), 0.9, 1e-9, "Ex 11.9: power 0.9")
CHECK_CLOSE(lam * (SIG / s90) ** 2, 27.06, 0.005, "Ex 11.9: lambda 27.06")
# 11.10: quartic fit to the antenna pattern
X5 = np.column_stack([U**k for k in range(5)])
b5 = np.linalg.solve(X5.T @ X5, X5.T @ g)
H5 = X5 @ np.linalg.solve(X5.T @ X5, X5.T)
lam5 = float(np.sum(((np.eye(ND) - H5) @ g) ** 2) / SIG**2)
uu = np.linspace(-0.7, 0.7, 140001)


def quartic_bw(cc):
    """3 dB width of a quartic in dB: its peak, then the two half-power points by brentq."""
    vv = np.polyval(cc[::-1], uu)
    up_, pv = uu[np.argmax(vv)], vv.max()
    ff = lambda v: np.polyval(cc[::-1], v) - (pv - HM)
    return optimize.brentq(ff, up_, 0.7) - optimize.brentq(ff, -0.7, up_)


bw5 = quartic_bw(b5)
bm5 = np.linalg.solve(X5.T @ X5, X5.T @ ymm.T).T
bws5 = np.array([quartic_bw(cc) for cc in bm5[:400]])
mse2 = (bws.mean() - 2 * xi) ** 2 + bws.var(ddof=1)
mse4 = (bws5.mean() - 2 * xi) ** 2 + bws5.var(ddof=1)
print(f"11.10: quartic in dB: lambda = {lam5:.4f}; noise-free beamwidth {bw5:.4f} (true {2 * xi:.4f}); "
      f"sd over 400 replicas {bws5.std(ddof=1):.4f} (quadratic {bws.std(ddof=1):.4f})")
print(f"11.10: mean squared error of the beamwidth: quadratic {mse2:.5f}, quartic {mse4:.5f}")
CHECK(abs(bw5 - 2 * xi) < 0.5 * bws5.std(ddof=1), "Ex 11.10: quartic beamwidth bias below half an sd")
CHECK(bws5.std(ddof=1) > bws.std(ddof=1), "Ex 11.10: the quartic pays in variance")
CHECK(lam5 < 0.1, "Ex 11.10: quartic misfit negligible")
CHECK(mse4 < 0.5 * mse2, "Ex 11.10: the quartic has the smaller mean squared error")
# 11.11: 1 % point of chi2(9), and one drifted batch
pp_ = 0.795
dev = (150 - 200 * pp_) / math.sqrt(200 * pp_ * (1 - pp_))
print(f"11.11: P(chi2(9) > 21.67) = {stats.chi2.sf(21.67, 9):.4f}; one drifted batch: deviation {dev:.2f} sd, "
      f"X^2 contribution {dev * dev:.2f}")
CHECK_CLOSE(stats.chi2.sf(21.67, 9), 0.01, 2e-4, "Ex 11.11: 21.67 is the 1 % point of chi2(9)")
CHECK_CLOSE(dev * dev, 2.49, 0.005, "Ex 11.11: contribution 2.49")
CHECK_CLOSE((9 * 0.8 + 0.75) / 10, pp_, 1e-12, "Ex 11.11: pooled p with one drifted batch")
lam11 = (dev * dev) + 9 * (160 - 200 * pp_) ** 2 / (200 * pp_ * (1 - pp_))
print(f"11.11: with the nine others' shift of one count each, the expected increase is {lam11:.2f}")
CHECK_CLOSE(lam11, 2.76, 0.005, "Ex 11.11: noncentrality 2.76 in all")
# text: the Monte Carlo agreements of Examples 11.3, 11.11 and 11.14, in standard errors
zm3 = max(abs(bm[:, i].mean() - c_true[i]) / math.sqrt(cgm[i, i] / reps) for i in range(3))
zv3 = max(abs(cmc[i, i] - cgm[i, i]) / se_var(cgm[i, i], reps) for i in range(3))
zc11 = (chim.mean() - 22 - lam) / math.sqrt(2 * (22 + 2 * lam) / reps)
z14a = (rej10 - size10) / bin_se(size10, reps)
z14b = (float(np.mean(chi_c > crit25)) - size25) / bin_se(size25, reps)
print(f"text: Example 11.3 means within {zm3:.1f} s.e., variances within {zv3:.1f} s.e. ({100 * se_var(1.0, reps):.1f} % each); "
      f"Example 11.11 mean chi2_min {zc11:+.1f} s.e.; Example 11.14 rejection rates {z14a:+.1f} and {z14b:+.1f} s.e.")
CHECK(zm3 < 2 and zv3 < 2 and abs(zc11) < 2, "Examples 11.3 and 11.11 within two standard errors")
CHECK(abs(z14a - 0.6) < 0.05 and abs(z14b - 2.0) < 0.05, "Example 11.14: 0.6 and 2.0 standard errors")
# 11.13: Pearson bias (THEORY exercise 2)
for m_ in (4.0, 100.0):
    print(f"11.13: mu = {m_:5.1f}: Pearson limit - mu = {math.sqrt(m_ * m_ + m_) - m_:.4f}")
CHECK_CLOSE(math.sqrt(1e4 + 100) - 100, 0.5 - 1 / 800, 1e-5, "Ex 11.13: series at mu = 100")
CHECK_CLOSE(math.sqrt(16 + 4) - 4, 0.4721, 5e-5, "Ex 11.13: mu = 4")
# 11.14: Baker-Cousins: the Poisson likelihood chi2 is minimized by the mean
f_bc = optimize.minimize_scalar(lambda m: float(2 * np.sum(m - kc + np.where(kc > 0, kc * np.log(np.maximum(kc, 1) / m), 0))),
                                bounds=(1, 10), method="bounded", options={"xatol": 1e-10}).x
print(f"11.14: Baker-Cousins chi2 minimized at {f_bc:.6f}; sample mean {m_mle:.6f}")
CHECK_CLOSE(f_bc, m_mle, 1e-6, "Ex 11.14: likelihood chi2 minimum = mean")
# 11.16: capture range of IRLS, and the aliases
ok = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for f0 in np.round(np.arange(0.30, 0.705, 0.01), 2):
        try:
            th0, _ = sk.fit_rabi(t, kr, nsh, [f0, 0.9, 0.05])
            ok.append((f0, abs(th0[0] - th[0]) < 1e-6, th0))
        except np.linalg.LinAlgError:
            ok.append((f0, False, None))
good = [f0 for f0, o, _ in ok if o]
print(f"11.16: IRLS from f0 = 0.30..0.70 (A = 0.9, B = 0.05) reaches f = 0.50053 for f0 = {min(good):.2f}..{max(good):.2f}")
alias = [th0 for f0, o, th0 in ok if th0 is not None and not o and abs(th0[1] - th[1]) < 1e-6]
for th0 in alias:
    print(f"       an equivalent solution: f = {th0[0]:.5f} (A, B unchanged)")
CHECK(min(good) == 0.41 and max(good) == 0.60 and len(good) == 20, "Ex 11.16: capture range 0.41-0.60")
CHECK(len(alias) == 2, "Ex 11.16: two equivalent solutions")
CHECK(all(abs(((a[0] + 5) % 10) - 5 - th[0]) < 1e-6 or abs(((a[0] + 5) % 10) - 5 + th[0]) < 1e-6 for a in alias),
      "Ex 11.16: other optima are f -> -f and f + 10 MHz aliases")
# 11.20: photon-count noise spectra, coherent (Poisson) and thermal (Bose-Einstein), mean 4
rng_ph = np.random.default_rng(1121)
kp = rng_ph.poisson(4.0, (64, 1024)).astype(float)
kbe = sk.BoseEinstein(4.0).sample(rng_ph, 64 * 1024).reshape(64, 1024).astype(float)
lev = []
for kk_ in (kp, kbe):
    _, ip = sk.periodogram(kk_ - kk_.mean(axis=1, keepdims=True))
    lev.append(float(ip[:, 1:].mean()))
print(f"11.20: periodogram level of mean-subtracted counts (seed 1121): coherent {lev[0]:.3f} (variance 4), "
      f"thermal {lev[1]:.2f} (variance 20)")
CHECK_CLOSE(lev[0], 4.0, 4 * 4.0 / math.sqrt(64 * 1023 / 2), "Ex 11.20: shot-noise level = variance 4 (4 s.e.)")
CHECK_CLOSE(lev[1], 20.0, 4 * 20.0 * 2.5 / math.sqrt(64 * 1023 / 2), "Ex 11.20: thermal level mu + mu^2 (generous s.e.)")
# 11.21: Bartlett at equal resolution
print(f"11.21: Hann ENBW {enbw_h:.4f} bins; Bartlett with 48 segments: variance {1 / 48:.4f} (Welch {vw:.4f})")
CHECK(1 / 48 > vw, "Ex 11.21: Welch beats Bartlett at equal resolution")
# 11.22: 75 % overlap correlations, and the continuous-limit closed form
hop4 = 64
r1 = (np.sum(hw[:256 - hop4] * hw[hop4:]) / np.sum(hw * hw)) ** 2
r3 = (np.sum(hw[:256 - 3 * hop4] * hw[3 * hop4:]) / np.sum(hw * hw)) ** 2
print(f"11.22: Hann, hop L/4: rho(1) = {r1:.4f}, rho(2) = {1 / 36:.4f}, rho(3) = {r3:.5f}")
for s_ in (64, 128, 192):
    a_ = np.sum(hw[:256 - s_] * hw[s_:]) / np.sum(hw * hw)
    cf_ = ((1 - s_ / 256) * (2 + math.cos(2 * math.pi * s_ / 256)) + 3 * math.sin(2 * math.pi * s_ / 256) / (2 * math.pi)) / 3
    CHECK_CLOSE(a_, cf_, 1e-9, f"Ex 11.22: Hann overlap closed form at shift {s_}")
CHECK_CLOSE(r1, 0.4345, 5e-5, "Ex 11.22: rho(1) at 75 % overlap")
# 11.23 and 11.24: bins, speeds and gates
print(f"11.23: bin width {prf / 32:.2f} Hz = {prf / 32 * 0.1 / 2:.4f} m/s; sigma_f = 10 Hz = {10 * 0.1 / 2:.2f} m/s; "
      f"100 pulses for 10 Hz bins")
print(f"11.24: K for 0.5 dB sd: {(10 / math.log(10) / 0.5) ** 2:.0f} gates")
CHECK_CLOSE((10 / math.log(10) / 0.5) ** 2, 75.4, 0.1, "Ex 11.24: 75 gates")
# numbers stated in the text
print(f"text: t(5) 97.5 % point {stats.t.ppf(0.975, 5):.2f}; one-bin threshold at p_fa = 1e-6: "
      f"ln(1e6) = {math.log(1e6):.1f} S = {10 * math.log10(math.log(1e6)):.1f} dB")
CHECK_CLOSE(stats.t.ppf(0.975, 5), 2.57, 0.005, "t(5) quantile 2.57")
CHECK_CLOSE(10 * math.log10(math.log(1e6)), 11.4, 0.05, "exponential threshold margin 11.4 dB")
CHECK_CLOSE(250 / sf, 25, 1e-12, "250 Hz is 25 sigma_f from the clutter centre")

sys.exit(book_finish(11))
