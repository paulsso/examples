"""ch09.py - the worked examples of Chapter 9 (CFAR Detection and Clutter),
each checked against an independent value: a closed form, a second method
(quadrature, root-finding, a hand computation), or a seeded Monte Carlo
estimate within three standard errors.

Conventions: square-law samples x = |r|^2 in units of the noise power
(the exponential mean), SNRs are linear power ratios of the cell under
test's mean (Swerling 1: averaged over the fluctuation), dB = 10 log10 of a
power ratio. The Monte Carlo draws of THEORY.md's worked example are made
first, in the same order and from the same seed (9), so that the chapter
quotes the same estimates as THEORY.md.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar
from scipy import integrate, optimize, special, stats

PFA, PD, N = 1e-6, 0.9, 16
ETA = math.log(1 / PFA)                                   # ln 10^6, the known-noise threshold
A16 = float(radar.ca_cfar_alpha(N, PFA))
K_OS = 12
A_OS = radar.os_cfar_alpha(N, K_OS, PFA)
S25 = float(radar.from_db10(25.0))
TRIALS = 200_000


def db(x):
    return float(radar.db10(x))


# ============================================================================
#  THEORY.md's Monte Carlo draws, in THEORY.md's order (seed 9)
# ============================================================================
rng9 = np.random.default_rng(9)
T = {}
zbar = rng9.gamma(N, 1.0, 1_000_000) / N                  # CA noise estimates, unit noise
cond = np.exp(-A16 * zbar)
T["pfa_mc"], T["pfa_se"] = cond.mean(), cond.std() / math.sqrt(len(cond))
A3 = float(radar.ca_cfar_alpha(N, 1e-3))
line = np.abs(radar.complex_noise(1 << 21, 1.0, rng9)) ** 2
thr = radar.cfar_threshold(line, N, 2, A3)
tested = np.isfinite(thr)
T["hits"], T["m"] = int(np.sum(line[tested] > thr[tested])), int(tested.sum())
T["n_line"] = len(line)
S16 = float(radar.cfar_swerling1_required_snr(PFA, PD, N))
tgt = rng9.exponential(1 + S16, TRIALS)
ref = rng9.exponential(1.0, (TRIALS, N))
T["pd_mc16"] = np.mean(tgt > A16 * ref.mean(axis=1))
xk = np.partition(rng9.exponential(1.0, (400_000, N)), K_OS - 1, axis=1)[:, K_OS - 1]
cond = np.exp(-A_OS * xk)
T["os_pfa_mc"], T["os_pfa_se"] = cond.mean(), cond.std() / math.sqrt(len(cond))
tgt = rng9.exponential(1 + S25, TRIALS)
ref = rng9.exponential(1.0, (TRIALS, N))
ref[:, 0] = rng9.exponential(1 + S25, TRIALS)             # the interferer
T["ca_int_mc"] = np.mean(tgt > A16 * ref.mean(axis=1))
T["os_int_mc"] = np.mean(tgt > A_OS * np.partition(ref, K_OS - 1, axis=1)[:, K_OS - 1])
ref0 = rng9.exponential(1.0, (TRIALS, N))
T["os_alone_mc"] = np.mean(rng9.exponential(1 + S25, TRIALS) > A_OS * np.partition(ref0, K_OS - 1, axis=1)[:, K_OS - 1])
w_samples = radar.weibull_clutter(1.0, 1_000_000, rng9)
k_samples = radar.k_clutter(1.0, 1_000_000, rng9)
xk_leak = np.abs(radar.k_clutter(1.0, 1_000_000, rng9)) ** 2
del zbar, cond, line, thr, tested, tgt, ref, ref0, xk


# ============================================================================
#  The notebook's scene: 2000 cells, clutter edge at 1200, five targets
# ============================================================================
def scene():
    rng = np.random.default_rng(9)
    n_cells, edge = 2000, 1200
    background = np.where(np.arange(n_cells) < edge, 1.0, float(radar.from_db10(13.0)))
    x = background * np.abs(radar.complex_noise(n_cells, 1.0, rng)) ** 2
    targets = {300: 20.0, 600: 20.0, 606: 20.0, 1194: 20.0, 1500: 30.0}
    for cell, snr_db in targets.items():
        x[cell] = np.abs(np.sqrt(radar.from_db10(snr_db))
                         + np.sqrt(background[cell]) * radar.complex_noise(1, 1.0, rng)[0]) ** 2
    return x, targets, edge


X_SCENE, TARGETS, EDGE = scene()
THR_SCENE = {
    "fixed": np.full(len(X_SCENE), ETA),
    "CA-CFAR": radar.cfar_threshold(X_SCENE, N, 2, A16),
    "OS-CFAR": radar.cfar_threshold(X_SCENE, N, 2, A_OS, k=K_OS),
}
HITS = {name: np.flatnonzero(np.nan_to_num(X_SCENE > t, nan=False)) for name, t in THR_SCENE.items()}


# ============================================================================
#  9.1 Why a fixed threshold fails
# ============================================================================

example("9.1", "The square-law threshold for P_fa = 1e-6")
rng = np.random.default_rng(91)
x = np.abs(radar.complex_noise(1_000_000, 1.0, rng)) ** 2
t6, t3 = ETA, math.log(1e3)
f3 = np.mean(x > t3)
print(f"threshold for P_fa = 1e-6: T = ln(1e6) sigma^2 = {t6:.4f} sigma^2 = {db(t6):.2f} dB above the mean")
print(f"10^6 complex noise samples: mean |n|^2 = {x.mean():.4f}, "
      f"fraction above ln(1e3) = {t3:.4f}: {f3:.3e} (theory 1.000e-03)")
CHECK_CLOSE(t6, 6 * math.log(10), 1e-14, "ln 1e6 = 6 ln 10")
CHECK_CLOSE(math.exp(-t6), PFA, 1e-18, "exp(-T) = P_fa")
CHECK_CLOSE(x.mean(), 1.0, 3 / math.sqrt(1e6), "mean of |n|^2 = 1 (3 s.e.)")
CHECK_CLOSE(f3, 1e-3, 3 * math.sqrt(1e-3 / 1e6), "exceedance of ln 1e3 = 1e-3 (3 s.e.)")
CHECK_CLOSE(float(radar.envelope_threshold(PFA, 1 / math.sqrt(2))) ** 2, t6, 1e-12,
            "envelope threshold squared (sigma^2 = 1/2 per quadrature) = power threshold")

example("9.2", "A fixed threshold when the noise power drifts")
print(" noise change   P_fa       times the design value")
for d in (-1.0, 0.5, 1.0, 2.0, 3.0):
    p = math.exp(-ETA / 10 ** (d / 10))
    print(f"   {d:+.1f} dB     {p:.3e}   {p / PFA:10.3g}")
    CHECK_CLOSE(p, PFA ** (10 ** (-d / 10)), 1e-12 * p, "exp(-T/sigma'^2) = P_fa^(sigma^2/sigma'^2)")
p1 = math.exp(-ETA / 10 ** 0.1)
CHECK_CLOSE(float(radar.weibull_exceedance(ETA / 10 ** 0.1, 2.0)), PFA ** (10 ** -0.1), 1e-15,
            "1 dB rise: Rayleigh (Weibull c = 2) tail = (1e-6)^(10^-0.1)")
CHECK_CLOSE(p1, 1.714078e-5, 1e-6 * p1, "1 dB rise: 1.714e-5")

example("9.3", "False alarms per second for a surveillance radar")
gates, prf = 1000, 1000.0
tests = gates * prf
print(f"{gates} range gates x PRF {prf:.0f} Hz = {tests:.0e} threshold tests per second")
for name, p in (("design, P_fa = 1e-6", PFA), ("noise 1 dB high", p1)):
    print(f"  {name:20s}: {tests * p:6.2f} false alarms per second, {tests * p * 3600:8.0f} per hour")
CHECK_CLOSE(tests * PFA, 1.0, 1e-12, "1e6 tests/s x 1e-6 = 1 false alarm per second")
CHECK_CLOSE(tests * p1 * 3600, 61707, 1e-4, "17.1 per second = 61707 per hour")


example("9.4", "A fixed threshold over a 13 dB clutter region")
c13 = float(radar.from_db10(13.0))
p_clut = math.exp(-ETA / c13)
h = HITS["fixed"]
clear = int(np.sum(h < EDGE))
clut_fa = int(np.sum((h >= EDGE) & (h != 1500)))
n_clut = len(X_SCENE) - EDGE - 1
print(f"clutter 13 dB = {c13:.3f} x noise; threshold ln(1e6) = {ETA:.4f}: P_fa in clutter = exp(-{ETA:.4f}/{c13:.3f}) = {p_clut:.4f}")
print(f"scene of 2000 cells, edge at {EDGE}: {clear - 4} false alarms in the {EDGE - 4} clear noise cells, "
      f"{clut_fa} in the {n_clut} clutter cells (expected {p_clut * n_clut:.1f} +- {math.sqrt(n_clut * p_clut * (1 - p_clut)):.1f})")
print(f"all five targets cross: {sorted(int(c) for c in TARGETS if c in h)}")
CHECK_CLOSE(p_clut, 0.5003658, 1e-6, "exp(-ln 1e6 / 10^1.3)")
CHECK(clear - 4 == 0, "no false alarm in the clear region")
CHECK_CLOSE(clut_fa, p_clut * n_clut, 3 * math.sqrt(n_clut * 0.25), "clutter false alarms (3 binomial s.e.)")
CHECK(all(c in h for c in TARGETS), "fixed threshold detects all five targets")

example("9.5", "How well N cells estimate the noise power")
rng = np.random.default_rng(95)
print("   N   rel. std 1/sqrt(N)   5 % and 95 % points (dB re true)   Monte Carlo (10^5)")
for n in (4, 16, 64):
    est = (np.abs(radar.complex_noise((100_000, n), 1.0, rng)) ** 2).mean(axis=1)
    lo, hi = stats.gamma.ppf([0.05, 0.95], n, scale=1 / n)
    mlo, mhi = np.quantile(est, [0.05, 0.95])
    print(f"  {n:2d}        {1 / math.sqrt(n):.3f}            {db(lo):+6.2f}  {db(hi):+6.2f}"
          f"                  {db(mlo):+6.2f}  {db(mhi):+6.2f}")
    CHECK_CLOSE(est.std(), 1 / math.sqrt(n), 0.02 / math.sqrt(n), "std of the N-cell mean = 1/sqrt(N)")
    CHECK_CLOSE(db(mlo), db(lo), 0.05, "Monte Carlo 5 % point vs gamma quantile (dB)")
    CHECK_CLOSE(db(mhi), db(hi), 0.05, "Monte Carlo 95 % point vs gamma quantile (dB)")


# ============================================================================
#  9.2 Cell-averaging CFAR
# ============================================================================

example("9.6", "One cell under test, by hand")
xw = np.array([2.0] * 8 + [30.0, 30.0, 50.0, 30.0, 30.0] + [1.0] * 8)
thr_w = radar.cfar_threshold(xw, N, 2, A16)
lead, lag = xw[:8], xw[13:]
z_hand = (sum(lead) + sum(lag)) / 16
print("cells 0-7 (leading reference): 2.0 each; 8-9 guard: 30; 10 CUT: 50; 11-12 guard: 30; 13-20 (lagging): 1.0 each")
print(f"reference mean (8 x 2 + 8 x 1)/16 = {z_hand:.4f}; alpha = {A16:.4f}; threshold = {A16 * z_hand:.4f}")
print(f"cfar_threshold at the CUT: {thr_w[10]:.4f}; the other 20 cells: {int(np.isnan(thr_w).sum())} NaN")
print(f"CUT 50 > {thr_w[10]:.2f}: detection = {bool(xw[10] > thr_w[10])}")
CHECK_CLOSE(thr_w[10], A16 * 1.5, 1e-12, "cfar_threshold = alpha x hand mean")
CHECK(int(np.isnan(thr_w).sum()) == 20, "only the centre cell has a full window")

example("9.7", "A straddled target raises its own threshold")
n_line = 41
xs = np.ones(n_line)
c = 20
xs[c], xs[c - 1], xs[c + 1] = 100.0, 25.0, 25.0
print("noise-free line at the mean noise level 1, target 100 (20 dB) with neighbours 25 (-6.02 dB)")
for g in (0, 1, 2):
    t = radar.cfar_threshold(xs, N, g, A16)[c]
    z = (14 + 2 * 25) / 16 if g == 0 else 1.0
    print(f"  guard cells {g} per side: reference mean {t / A16:.4f}, threshold {t:7.3f} = {db(t):5.2f} dB, "
          f"margin {db(100 / t):+5.2f} dB")
    CHECK_CLOSE(t, A16 * z, 1e-12, "threshold = alpha x hand mean")
CHECK_CLOSE(db(25 / 100), -6.0206, 1e-4, "neighbour power 1/4 = -6.02 dB")


example("9.8", "The reference sum is gamma distributed")
rng = np.random.default_rng(98)
s = A16 / N
mgf_quad = integrate.quad(lambda z: stats.gamma.pdf(z, N) * math.exp(-s * z), 0, np.inf, epsabs=1e-16)[0]
z = (np.abs(radar.complex_noise((100_000, N), 1.0, rng)) ** 2).sum(axis=1)
print(f"Z = sum of {N} unit exponentials, 10^5 samples: mean {z.mean():.4f} (N = {N}), variance {z.var():.3f} (N = {N})")
print(f"E[exp(-sZ)] at s = alpha/N = {s:.6f}: quadrature {mgf_quad:.6e}, (1 + s)^-N = {(1 + s) ** -N:.6e}")
CHECK_CLOSE(z.mean(), N, 3 * 4 / math.sqrt(1e5) / N, "mean of Z = N (3 s.e., relative)")
CHECK_CLOSE(z.var(), N, 0.03, "variance of Z = N (relative 3 %)")
CHECK_CLOSE(mgf_quad, (1 + s) ** -N, 1e-9 * PFA, "MGF by quadrature = (1 + s)^-N")
CHECK_CLOSE(mgf_quad, PFA, 1e-12 * 1e3 * PFA, "and it equals P_fa = 1e-6")

example("9.9", "The CA-CFAR multiplier for N = 16")
print(f"alpha = N(P_fa^(-1/N) - 1) = {A16:.4f} = {db(A16):.2f} dB; known noise: ln(1/P_fa) = {ETA:.4f} = {db(ETA):.2f} dB")
print(f"ca_cfar_pfa(alpha, 16) = {float(radar.ca_cfar_pfa(A16, N)):.6e}")
print(f"conditional Monte Carlo, 10^6 noise estimates: P_fa = {T['pfa_mc']:.3e} +- {T['pfa_se']:.1e}")
rng = np.random.default_rng(99)
nt9 = 400_000
print(f"direct count, {nt9} trials, alpha = {A3:.4f} (P_fa = 1e-3), versus a fixed threshold ln(1e3) set for unit noise:")
for s2 in (1.0, 100.0):
    cells9 = rng.exponential(s2, (nt9, N + 1))
    pf = np.mean(cells9[:, 0] > A3 * cells9[:, 1:].mean(axis=1))
    pfix = np.mean(cells9[:, 0] > math.log(1e3))
    print(f"  noise power {s2:5.1f} ({db(s2):2.0f} dB): CA-CFAR P_fa = {pf:.3e}, fixed threshold P_fa = {pfix:.3e}")
    CHECK_CLOSE(pf, 1e-3, 3 * math.sqrt(1e-3 / nt9), "CA P_fa = 1e-3 at any noise power (3 s.e.)")
    p_fix = math.exp(-math.log(1e3) / s2)
    CHECK_CLOSE(pfix, p_fix, 3 * math.sqrt(p_fix * (1 - p_fix) / nt9), "fixed: exp(-T/sigma^2) (3 s.e.)")
del cells9
CHECK_CLOSE(A16, 16 * (10 ** (6 / 16) - 1), 1e-12, "alpha = 16(10^(6/16) - 1)")
CHECK_CLOSE(float(radar.ca_cfar_pfa(A16, N)), PFA, 1e-15, "(1 + alpha/N)^-N = 1e-6")
CHECK_CLOSE(T["pfa_mc"], PFA, 3 * T["pfa_se"], "conditional Monte Carlo P_fa = 1e-6 (3 s.e.)")
CHECK_CLOSE(db(A16) - db(ETA), 2.009, 1e-3, "threshold excess 2.01 dB")

example("9.10", "The multiplier approaches ln(1/P_fa) as N grows")
print("        N     alpha      dB     excess over ln(1e6) (dB)")
for n in (4, 8, 16, 64, 256, 10 ** 7):
    a = float(radar.ca_cfar_alpha(n, PFA))
    print(f"  {n:8d}  {a:8.4f}  {db(a):6.2f}        {db(a / ETA):5.2f}")
    CHECK_CLOSE(float(radar.ca_cfar_pfa(a, n)), PFA, 1e-9 * PFA, "alpha(N) gives P_fa = 1e-6")
CHECK_CLOSE(float(radar.ca_cfar_alpha(10 ** 7, PFA)), ETA, 1e-5, "alpha(1e7) -> ln 1e6")
CHECK_CLOSE(float(radar.ca_cfar_alpha(4, PFA)), 4 * (10 ** 1.5 - 1), 1e-12, "alpha(4) = 4(10^1.5 - 1)")


example("9.11", "A sliding CA-CFAR on two million noise cells")
m, hits = T["m"], T["hits"]
print(f"{T['n_line']} cells, 8 + 8 reference and 2 + 2 guard cells: {m} cells tested ({T['n_line'] - m} at the ends)")
print(f"alpha = {A3:.4f} for P_fa = 1e-3: {hits} false alarms, P_fa = {hits / m:.4e} "
      f"(expected {1e-3 * m:.0f} +- {math.sqrt(1e-3 * m):.0f})")
CHECK(T["n_line"] - m == 20, "10 untested cells at each end")
CHECK_CLOSE(A3, 16 * (10 ** (3 / 16) - 1), 1e-12, "alpha(16, 1e-3)")
CHECK_CLOSE(hits / m, 1e-3, 3 * math.sqrt(1e-3 / m), "sliding-window P_fa = 1e-3 (3 Poisson s.e.)")

example("9.12", "Fixed threshold and CA-CFAR on the clutter-edge scene")
print(" cell  target   |x|^2 (dB)   fixed (dB)   CA-CFAR (dB)")
for cell, snr_db in TARGETS.items():
    print(f" {cell:4d}  {snr_db:4.0f} dB    {db(X_SCENE[cell]):6.2f}       {db(ETA):6.2f}        {db(THR_SCENE['CA-CFAR'][cell]):6.2f}")
for name in ("fixed", "CA-CFAR"):
    hh = HITS[name]
    real = [c for c in TARGETS if c in hh]
    print(f"{name:8s}: {len(hh):3d} crossings, targets found {real}, false alarms {len(hh) - len(real)}")
ca = HITS["CA-CFAR"]
CHECK(list(ca) == [300, 1500], "CA-CFAR finds 300 and 1500 only, with no false alarm")
# Independent: the threshold at 600 by hand from its reference cells (603-610 hold the 606 target).
ref600 = np.r_[X_SCENE[600 - 10:600 - 2], X_SCENE[603:611]]
CHECK_CLOSE(THR_SCENE["CA-CFAR"][600], A16 * ref600.mean(), 1e-12, "CA threshold at 600 by hand")
CHECK(603 <= 606 <= 610, "606 lies in 600's lagging reference window")
ref1194 = np.r_[X_SCENE[1184:1192], X_SCENE[1197:1205]]
CHECK(int(np.sum(np.r_[np.arange(1184, 1192), np.arange(1197, 1205)] >= EDGE)) == 5,
      "five of 1194's reference cells are in the clutter")
CHECK_CLOSE(THR_SCENE["CA-CFAR"][1194], A16 * ref1194.mean(), 1e-12, "CA threshold at 1194 by hand")


# ============================================================================
#  9.3 CFAR loss, masking and order statistics
# ============================================================================

example("9.13", "A Swerling 1 target with a known noise level")
s_known = float(radar.cfar_swerling1_required_snr(PFA, PD))
s_steady = radar.required_snr_db(PD, PFA)
print(f"P_d = 0.9, P_fa = 1e-6: 1 + S = ln P_fa / ln P_d = {1 + s_known:.4f}, S = {s_known:.4f} = {db(s_known):.2f} dB")
print(f"steady (Swerling 0) target: {s_steady:.2f} dB; fluctuation costs {db(s_known) - s_steady:.2f} dB")
CHECK_CLOSE(float(stats.expon.sf(ETA, scale=1 + s_known)), PD, 1e-12, "exp(-T/(1+S)) = 0.9")
CHECK_CLOSE(float(radar.swerling_detection_probability(s_known, PFA, 1)), PD, 1e-12, "module Swerling 1 P_d")
CHECK_CLOSE(s_steady, float(radar.db10(optimize.brentq(
    lambda q: float(stats.ncx2.sf(2 * ETA, 2, 2 * q)) - PD, 1, 1e3))), 1e-8, "steady-target SNR by ncx2 root")

example("9.14", "CFAR loss against the number of reference cells")
print("     N   required SNR (dB)   CFAR loss (dB)")
for n in (4, 8, 16, 32, 64):
    s_n = float(radar.cfar_swerling1_required_snr(PFA, PD, n))
    loss = float(radar.ca_cfar_loss_db(n, PFA, PD))
    print(f"  {n:4d}       {db(s_n):7.2f}           {loss:6.2f}")
    a = float(radar.ca_cfar_alpha(n, PFA))
    root = optimize.brentq(lambda q: float(radar.ca_cfar_pd_swerling1(q, a, n)) - PD, 1.0, 1e6, xtol=1e-12)
    CHECK_CLOSE(s_n, root, 1e-9, "required SNR = root of the CA P_d formula")
print(f"Monte Carlo, {TRIALS} trials at {db(S16):.2f} dB (N = 16): P_d = {T['pd_mc16']:.4f}")
CHECK_CLOSE(T["pd_mc16"], PD, 3 * math.sqrt(PD * (1 - PD) / TRIALS), "Monte Carlo P_d = 0.9 (3 s.e.)")

example("9.15", "The CFAR loss is almost the threshold excess")
print("     N   exact loss   alpha/ln(1/P_fa)   30/N   (dB)")
for n in (4, 8, 16, 32, 64, 256):
    loss = float(radar.ca_cfar_loss_db(n, PFA, PD))
    exc = db(float(radar.ca_cfar_alpha(n, PFA)) / ETA)
    lin = 10 * math.log10(math.e) * ETA / (2 * n)
    print(f"  {n:4d}     {loss:5.2f}         {exc:5.2f}          {lin:5.2f}")
    CHECK(abs(loss - exc) < 0.05, "loss within 0.05 dB of the threshold excess (N = %d)", n)
CHECK_CLOSE(10 * math.log10(math.e) * ETA / 2, 30.0, 0.01, "10 log10(e) ln(1e6)/2 = 30.0 dB")


example("9.16", "Few reference cells: the estimate's bad draws")
rng = np.random.default_rng(916)
print("   N   P(estimate < half the noise)   P(estimate > twice)   alpha (dB)   Monte Carlo P(< half)")
for n in (4, 16, 64):
    lo, hi = stats.gamma.cdf(0.5, n, scale=1 / n), stats.gamma.sf(2.0, n, scale=1 / n)
    est = (np.abs(radar.complex_noise((200_000, n), 1.0, rng)) ** 2).mean(axis=1)
    mc = np.mean(est < 0.5)
    print(f"  {n:2d}           {lo:.3e}                {hi:.3e}         {db(float(radar.ca_cfar_alpha(n, PFA))):5.2f}         {mc:.3e}")
    CHECK_CLOSE(mc, lo, 3 * math.sqrt(lo / 2e5) + 1e-6, "Monte Carlo vs gamma cdf (3 s.e.)")
CHECK_CLOSE(stats.gamma.cdf(0.5, 4, scale=0.25), 1 - math.exp(-2) * (1 + 2 + 2 + 4 / 3), 1e-12,
            "N = 4: P(sum of 4 Exp(1) < 2) = 1 - e^-2 (1 + 2 + 2 + 4/3)")

example("9.17", "Two Swerling 1 targets in one window")
ca_alone = float(radar.ca_cfar_pd_swerling1(S25, A16, N))
ca_int = float(radar.ca_cfar_pd_swerling1(S25, A16, N, interferer_snr=S25))
print(f"both targets 25 dB (mean SNR {S25:.1f}), N = 16, P_fa = 1e-6:")
print(f"  CA-CFAR P_d alone {ca_alone:.4f}, with the other in its window {ca_int:.4f} (Monte Carlo {T['ca_int_mc']:.4f})")
# Independent: condition on the interferer cell's power y ~ Exp(mean 1 + I); the other 15 cells give a gamma MGF.
pd_quad = integrate.quad(lambda y: stats.expon.pdf(y, scale=1 + S25)
                         * math.exp(-A16 * y / (N * (1 + S25))), 0, np.inf)[0] \
    * (1 + A16 / (N * (1 + S25))) ** -(N - 1)
CHECK_CLOSE(ca_int, pd_quad, 1e-9, "interferer P_d by quadrature over the interferer cell")
CHECK_CLOSE(ca_alone, (1 + A16 / (N * (1 + S25))) ** -N, 1e-12, "alone: (1 + alpha/(N(1+S)))^-N")
CHECK_CLOSE(T["ca_int_mc"], ca_int, 3 * math.sqrt(0.25 / TRIALS), "Monte Carlo vs closed form (3 s.e.)")

example("9.18", "A target beside a clutter edge")
rng = np.random.default_rng(918)
s20 = 100.0
pd_clear = float(radar.ca_cfar_pd_swerling1(s20, A16, N))
pd_edge = (1 + A16 / (N * (1 + s20))) ** (-N / 2) * (1 + A16 * c13 / (N * (1 + s20))) ** (-N / 2)
pfa_edge = (1 + A16 / (N * c13)) ** (-N / 2) * (1 + A16 / N) ** (-N / 2)
nt = 400_000
tgt = rng.exponential(1 + s20, nt)
ref = rng.exponential(1.0, (nt, N))
ref[:, N // 2:] *= c13
pd_mc = np.mean(tgt > A16 * ref.mean(axis=1))
ref = rng.exponential(1.0, (nt, N))
ref[:, N // 2:] *= c13
pfa_mc = np.mean(np.exp(-A16 * ref.mean(axis=1) / c13))   # CUT in the clutter: conditional tail
print(f"Swerling 1 target of 20 dB, clutter 13 dB above noise in half the window:")
print(f"  P_d in homogeneous noise {pd_clear:.4f}; beside the edge {pd_edge:.4f} (Monte Carlo {pd_mc:.4f})")
print(f"  clutter cell whose window is half clear: P_fa = {pfa_edge:.3e} (conditional Monte Carlo {pfa_mc:.3e}), "
      f"{pfa_edge / PFA:.0f} times the design value")
CHECK_CLOSE(pd_mc, pd_edge, 3 * math.sqrt(0.25 / nt), "edge P_d: Monte Carlo (3 s.e.)")
CHECK_CLOSE(pfa_mc, pfa_edge, 0.02 * pfa_edge, "edge P_fa: conditional Monte Carlo (2 %)")
CHECK_CLOSE(float(radar.ca_cfar_pd_swerling1(s20, A16, N, interferer_snr=c13 - 1)),
            (1 + A16 / (N * (1 + s20))) ** -(N - 1) * (1 + A16 * c13 / (N * (1 + s20))) ** -1, 1e-12,
            "one clutter cell = one interferer of power C: module formula")


example("9.19", "The order-statistic multiplier for k = 12 of 16")
rng = np.random.default_rng(919)
e = rng.exponential(1.0, (200_000, N))
renyi = np.cumsum(e[:, :K_OS] / (N - np.arange(K_OS)), axis=1)[:, -1]
direct = np.partition(rng.exponential(1.0, (200_000, N)), K_OS - 1, axis=1)[:, K_OS - 1]
mean_k = sum(1 / (N - i) for i in range(K_OS))
print(f"alpha = {A_OS:.4f} = {db(A_OS):.2f} dB (CA-CFAR: {A16:.4f} = {db(A16):.2f} dB)")
print(f"product formula: P_fa = {float(radar.os_cfar_pfa(A_OS, N, K_OS)):.6e}")
print(f"conditional Monte Carlo over x_(12): P_fa = {T['os_pfa_mc']:.4e} +- {T['os_pfa_se']:.1e}")
print(f"mean of x_(12): sum 1/(N - i) = {mean_k:.4f}; Renyi sums {renyi.mean():.4f}, sorted samples {direct.mean():.4f}")
CHECK_CLOSE(T["os_pfa_mc"], PFA, 3 * T["os_pfa_se"], "OS P_fa by conditional Monte Carlo (3 s.e.)")
CHECK_CLOSE(float(radar.os_cfar_pfa(A_OS, N, K_OS)), PFA, 1e-12 * PFA * 1e3, "product formula at alpha = 1e-6")
CHECK_CLOSE(direct.mean(), mean_k, 3 * direct.std() / math.sqrt(2e5), "E x_(k) = sum 1/(N-i) (3 s.e.)")
CHECK_CLOSE(renyi.mean(), mean_k, 3 * renyi.std() / math.sqrt(2e5), "Renyi representation mean (3 s.e.)")
CHECK(stats.ks_2samp(renyi[:20000], direct[:20000]).pvalue > 0.01, "Renyi sums and sorted samples agree (KS)")

example("9.20", "OS-CFAR against an interferer, and its price")
os_alone = float(radar.os_cfar_pd_swerling1(S25, A_OS, N, K_OS))
os_limit = float(radar.os_cfar_pfa(A_OS / (1 + S25), N - 1, K_OS))
s_os = optimize.brentq(lambda q: float(radar.os_cfar_pd_swerling1(q, A_OS, N, K_OS)) - PD, 1, 1e6, xtol=1e-12)
loss_os = db(s_os / s_known)
print(f"25 dB Swerling 1 targets, N = 16, k = 12:")
print(f"  OS-CFAR P_d alone {os_alone:.4f} (Monte Carlo {T['os_alone_mc']:.4f}), "
      f"with interferer {T['os_int_mc']:.4f} (Monte Carlo; strong-interferer limit {os_limit:.4f})")
print(f"  CA-CFAR P_d alone {ca_alone:.4f}, with interferer {ca_int:.4f}")
print(f"homogeneous CFAR loss at P_d = 0.9: OS {loss_os:.2f} dB, CA {float(radar.ca_cfar_loss_db(N, PFA, PD)):.2f} dB")
se = math.sqrt(0.25 / TRIALS)
CHECK_CLOSE(T["os_alone_mc"], os_alone, 3 * se, "OS alone: Monte Carlo vs closed form (3 s.e.)")
CHECK_CLOSE(T["os_int_mc"], os_limit, 3 * se + 0.01, "OS with interferer vs k-th of N - 1 cells (3 s.e. + 0.01)")
CHECK_CLOSE(loss_os, 2.93, 0.005, "OS homogeneous loss 2.93 dB")
CHECK_CLOSE(float(radar.os_cfar_pd_swerling1(s_os, A_OS, N, K_OS)), PD, 1e-9, "P_d at the OS required SNR")

example("9.21", "OS-CFAR on the clutter-edge scene")
print(" cell   |x|^2 (dB)   CA-CFAR (dB)   OS-CFAR (dB)")
for cell in TARGETS:
    print(f" {cell:4d}    {db(X_SCENE[cell]):6.2f}        {db(THR_SCENE['CA-CFAR'][cell]):6.2f}         {db(THR_SCENE['OS-CFAR'][cell]):6.2f}")
for name in ("fixed", "CA-CFAR", "OS-CFAR"):
    hh = HITS[name]
    real = [c for c in TARGETS if c in hh]
    print(f"{name:8s}: targets found {real}, false alarms {len(hh) - len(real)}")
CHECK(list(HITS["OS-CFAR"]) == sorted(TARGETS), "OS-CFAR finds all five targets, no false alarm")
win600 = np.r_[X_SCENE[590:598], X_SCENE[603:611]]
CHECK_CLOSE(THR_SCENE["OS-CFAR"][600], A_OS * np.sort(win600)[K_OS - 1], 1e-12, "OS threshold at 600 by hand")

example("9.22", "The 4 x median gate as an OS-CFAR")
print("gate |X| > 4 median|X|  <=>  |X|^2 > 16 x (median of |X|^2): OS-CFAR, k = N/2, alpha = 16")
print("       N     P_fa")
for n in (16, 64, 256, 1024, 4096):
    print(f"  {n:6d}   {float(radar.os_cfar_pfa(16.0, n, n // 2)):.4e}")
print(f"  N -> inf: exp(-16 ln 2) = 2^-16 = {2 ** -16:.4e}")
rng = np.random.default_rng(922)
xg = np.abs(radar.complex_noise((400_000, 16), 1.0, rng)) ** 2
med8 = np.partition(xg, 7, axis=1)[:, 7]
mc = np.mean(np.exp(-16 * med8))
CHECK_CLOSE(mc, float(radar.os_cfar_pfa(16.0, 16, 8)), 0.02 * mc, "N = 16: conditional Monte Carlo (2 %)")
CHECK_CLOSE(float(radar.os_cfar_pfa(16.0, 1 << 20, 1 << 19)), 2 ** -16, 0.01 * 2 ** -16, "N = 2^20 -> 2^-16")
CHECK_CLOSE(stats.expon.median(), math.log(2), 1e-15, "median of Exp(1) = ln 2")
med_mean = sum(1 / (16 - i) for i in range(8))
med_var = sum(1 / (16 - i) ** 2 for i in range(8))
med_rel = math.sqrt(med_var) / med_mean
print(f"relative spread of the 16-cell median (Renyi sums): {med_rel:.2f}; of the 16-cell mean: {1 / math.sqrt(16):.2f}")
CHECK_CLOSE(med_rel, 0.36, 0.005, "16-cell median: relative spread 0.36")
CHECK_CLOSE(med8.std() / med8.mean(), med_rel, 0.01, "Monte Carlo relative spread of the median")
CHECK(med_rel > 0.25, "the median is noisier than the mean (0.25)")


# ============================================================================
#  9.4 Clutter
# ============================================================================

example("9.23", "Surface clutter in one resolution cell")
sig0, rr, th, tau = 0.01, 10e3, math.radians(1.5), 1e-6
sc = float(radar.area_clutter_rcs(sig0, rr, th, tau))
dr = radar.C_LIGHT * tau / 2
sector = 0.5 * th * ((rr + dr) ** 2 - rr ** 2)
print(f"sigma0 = -20 dB, R = 10 km, 1.5 deg beam, 1 us pulse (c tau/2 = {dr:.3f} m)")
print(f"cell area R theta c tau/2 = {sc / sig0:.0f} m^2 (annular sector {sector:.0f} m^2)")
print(f"sigma_c = {sc:.1f} m^2 = {db(sc):.2f} dBsm; SCR of a 1 m^2 target = {db(1 / sc):.2f} dB")
CHECK_CLOSE(sc / sig0, sector, 0.01, "cell area vs annular sector (relative 1 %)")
CHECK_CLOSE(sc, 0.01 * 1e4 * th * dr, 1e-12, "sigma_c by hand")
sc30 = float(radar.area_clutter_rcs(sig0, rr, th, tau, math.radians(30.0)))
CHECK_CLOSE(sc30 / sc, 1 / math.cos(math.radians(30.0)), 1e-12, "sec(psi) factor")

example("9.24", "Rain at S band and at X band")
thr_el = th
V = math.pi / 4 * (20e3) ** 2 * th * thr_el * dr
print(f"beam 1.5 x 1.5 deg, 1 us pulse, R = 20 km: V_c = (pi/4) R^2 theta_az theta_el (c tau/2) = {V:.4e} m^3")
print(" rain (mm/h)   Z (dBZ)    eta at 3 GHz    sigma_c (dBsm)   eta at 10 GHz   sigma_c (dBsm)")
rain = {}
for rate in (1.0, 4.0, 16.0):
    z_mm6 = 200 * rate ** 1.6
    row = []
    for f in (3e9, 10e9):
        lam = float(radar.wavelength(f))
        eta = math.pi ** 5 * 0.93 * z_mm6 * 1e-18 / lam ** 4
        row += [eta, db(eta * V)]
    rain[rate] = row
    print(f"   {rate:5.1f}       {db(z_mm6):5.2f}     {row[0]:.3e}        {row[1]:6.2f}       {row[2]:.3e}       {row[3]:6.2f}")
CHECK_CLOSE(V, math.pi * (20e3 * th / 2) ** 2 * dr, 1e-12, "ellipse area x depth")
CHECK_CLOSE(rain[4.0][3] - rain[4.0][1], 40 * math.log10(10 / 3), 1e-9, "X over S band = 40 log10(10/3) dB")
CHECK_CLOSE(db(200 * 4 ** 1.6), 10 * math.log10(200) + 16 * math.log10(4), 1e-12, "dBZ of 4 mm/h")

example("9.25", "Signal-to-clutter ratio does not depend on power")
print("S-band radar of Chapter 1: 1 MW, 40 dBi, 3 GHz, 1 MHz, F = 3 dB, L = 6 dB; sigma0 = -20 dB, 1.5 deg, 1 us")
print("  R (km)   SNR 1 m^2 (dB)   CNR (dB)   SCR (dB)")
prev = None
for rk in (5, 10, 20, 40, 80):
    r = rk * 1e3
    snr = float(radar.radar_equation_snr(1e6, 40, 3e9, 1.0, r, 1e6, 3, 6))
    scr_cell = float(radar.area_clutter_rcs(sig0, r, th, tau))
    cnr = float(radar.radar_equation_snr(1e6, 40, 3e9, scr_cell, r, 1e6, 3, 6))
    print(f"  {rk:5d}       {db(snr):6.2f}        {db(cnr):6.2f}    {db(snr / cnr):6.2f}")
    CHECK_CLOSE(db(snr / cnr), -db(scr_cell), 1e-9, "SCR = sigma/sigma_c, no radar terms")
    if prev is not None:
        CHECK_CLOSE(prev[0] - db(snr), 40 * math.log10(2), 1e-9, "SNR falls 12.04 dB per doubling")
        CHECK_CLOSE(prev[1] - db(snr / cnr), 10 * math.log10(2), 1e-9, "SCR falls 3.01 dB per doubling")
    prev = (db(snr), db(snr / cnr))
snr10 = float(radar.radar_equation_snr(10e6, 40, 3e9, 1.0, 10e3, 1e6, 3, 6))
cnr10 = float(radar.radar_equation_snr(10e6, 40, 3e9, sc, 10e3, 1e6, 3, 6))
print(f"10 MW at 10 km: SNR {db(snr10):.2f} dB, SCR {db(snr10 / cnr10):.2f} dB (unchanged)")
CHECK_CLOSE(db(snr10 / cnr10), db(1 / sc), 1e-9, "10x power leaves the SCR unchanged")
sig_f = 2 * 0.15 / (3e8 / 3e9)
i2 = db(radar.mti_improvement_factor(2, sig_f, 1e3))
i3 = db(radar.mti_improvement_factor(3, sig_f, 1e3))
print(f"cancellers at 3 GHz, 1 kHz PRF: 0.15 m/s spread = sigma_f {sig_f:.1f} Hz; I_2 = {i2:.1f} dB, I_3 = {i3:.0f} dB")
CHECK_CLOSE(sig_f, 3.0, 0.01, "0.15 m/s at 3 GHz is sigma_f = 3.0 Hz")
CHECK_CLOSE(i2, 37.5, 0.05, "two-pulse canceller 37.5 dB")
CHECK_CLOSE(i3, 72, 0.5, "three-pulse canceller about 72 dB")


example("9.26", "Weibull clutter needs a higher threshold")
t_ray = float(radar.weibull_threshold_ratio(PFA, 2.0))
t_wei = float(radar.weibull_threshold_ratio(PFA, 1.0))
print("threshold / mean power for P_fa = 1e-6 on |x|^2:")
print(f"  Rayleigh (Weibull c = 2)   {t_ray:8.3f} = {db(t_ray):.2f} dB")
print(f"  Weibull c = 1              {t_wei:8.3f} = {db(t_wei):.2f} dB   (+{db(t_wei / t_ray):.2f} dB)")
t3w = float(radar.weibull_threshold_ratio(1e-3, 1.0))
fw = np.mean(np.abs(w_samples) ** 2 > t3w)
print(f"10^6 samples of weibull_clutter(c = 1): mean power {np.mean(np.abs(w_samples) ** 2):.4f}, "
      f"exceedance of the 1e-3 threshold {t3w:.3f}: {fw:.6f}")
CHECK_CLOSE(t_ray, ETA, 1e-12, "Rayleigh threshold = ln 1e6")
CHECK_CLOSE(t_wei, ETA ** 2 / 2, 1e-12, "Weibull c = 1: (ln 1e6)^2 / Gamma(3)")
CHECK_CLOSE(float(radar.weibull_exceedance(t_wei, 1.0)), PFA, 1e-15, "Weibull tail at its own threshold")
CHECK_CLOSE(fw, 1e-3, 3 * math.sqrt(1e-3 / 1e6), "Weibull samples exceed the 1e-3 threshold (3 s.e.)")

example("9.27", "K-distributed clutter")
t_k = radar.k_clutter_threshold_ratio(PFA, 1.0)
quad = integrate.quad(lambda u: math.exp(-t_k / u) * math.exp(-u), 0, np.inf)[0]
t3k = radar.k_clutter_threshold_ratio(1e-3, 1.0)
fk = np.mean(np.abs(k_samples) ** 2 > t3k)
print(f"K, nu = 1: threshold {t_k:.3f} = {db(t_k):.2f} dB (+{db(t_k / t_ray):.2f} dB over Rayleigh)")
print(f"  compound integral of exp(-t/u) over the Exp(1) texture at that t: {quad:.6e}")
print(f"  10^6 samples of k_clutter(1): exceedance of the 1e-3 threshold {t3k:.3f}: {fk:.6f}")
print("  nu      threshold (dB re mean)   compound quadrature")
for nu in (0.5, 1.0, 2.0, 5.0, 20.0, 100.0):
    t = radar.k_clutter_threshold_ratio(PFA, nu)
    f = lambda u: math.exp(-t / u) * stats.gamma.pdf(u, nu, scale=1 / nu)
    q = sum(integrate.quad(f, lo, hi, epsabs=0, epsrel=1e-10, limit=400)[0] for lo, hi in ((0, 1), (1, np.inf)))
    print(f"  {nu:5.1f}         {db(t):6.2f}                {q:.4e}")
    CHECK_CLOSE(q, PFA, 1e-6 * PFA, "compound integral = 1e-6")
CHECK_CLOSE(quad, PFA, 1e-12, "K nu = 1 compound integral = 1e-6")
CHECK_CLOSE(fk, 1e-3, 3 * math.sqrt(1e-3 / 1e6), "K samples exceed the 1e-3 threshold (3 s.e.)")
CHECK(abs(db(radar.k_clutter_threshold_ratio(PFA, 100.0)) - db(ETA)) < 0.25, "nu = 100 is within 0.25 dB of Rayleigh")

example("9.28", "Rayleigh designs in spiky clutter")
leak = float(radar.k_clutter_exceedance(t_ray, 1.0))
leak_mc = np.mean(xk_leak > t_ray)
print(f"fixed Rayleigh 1e-6 threshold in K (nu = 1) clutter: P_fa = {leak:.3e} "
      f"(Monte Carlo {leak_mc:.3e}), {leak / PFA:.0f} times too many")
CHECK_CLOSE(leak_mc, leak, 3 * math.sqrt(leak / 1e6), "Monte Carlo vs K tail (3 s.e.)")
CHECK_CLOSE(leak, integrate.quad(lambda u: math.exp(-t_ray / u - u), 0, np.inf)[0], 1e-12,
            "K tail = compound integral")


def ca_pfa_iid_k(alpha, n):
    """P_fa of CA-CFAR in K (nu = 1) clutter whose texture is independent from cell
    to cell: E over the CUT texture u0 of [E_u (1 + alpha u/(n u0))^-1]^n."""
    def inner(u0):
        a = alpha / (n * u0)
        return integrate.quad(lambda u: math.exp(-u) / (1 + a * u), 0, np.inf, epsabs=0, epsrel=1e-11)[0]
    return integrate.quad(lambda u0: math.exp(-u0) * inner(u0) ** n, 0, np.inf, epsabs=0, epsrel=1e-9,
                          limit=200)[0]


p_iid = ca_pfa_iid_k(A16, N)
rng = np.random.default_rng(928)
ntr = 1_000_000
cells = np.abs(radar.k_clutter(1.0, (ntr, N + 1), rng)) ** 2
p_iid_mc = np.mean(cells[:, 0] > A16 * cells[:, 1:].mean(axis=1))
del cells
print(f"CA-CFAR (N = 16, alpha = {A16:.4f}) in K clutter, texture independent from cell to cell: "
      f"P_fa = {p_iid:.3e} (Monte Carlo {p_iid_mc:.3e})")
print(f"CA-CFAR in K clutter, texture constant over the window: P_fa = {float(radar.ca_cfar_pfa(A16, N)):.1e}")
CHECK_CLOSE(p_iid_mc, p_iid, 3 * math.sqrt(p_iid / ntr), "iid-texture CA P_fa: Monte Carlo (3 s.e.)")
# Closed-form inner integral: int e^-u/(1+a u) du = (1/a) e^(1/a) E1(1/a)
a_t = A16 / N
CHECK_CLOSE(integrate.quad(lambda u: math.exp(-u) / (1 + a_t * u), 0, np.inf)[0],
            math.exp(1 / a_t) * special.exp1(1 / a_t) / a_t, 1e-10, "inner integral = e^(1/a) E1(1/a)/a")


# ============================================================================
#  Exercise answers
# ============================================================================
print("\n--- Exercise answers")
# 9.1 envelope threshold
te = float(radar.envelope_threshold(PFA))
print(f"9.1: envelope threshold {te:.4f} sigma; squared / 2 = {te ** 2 / 2:.4f}")
CHECK_CLOSE(te ** 2 / 2, ETA, 1e-12, "ex9.1 T_env^2/(2 sigma^2) = ln 1e6")
CHECK_CLOSE(te, 5.257, 1e-3, "ex9.1 5.257 sigma")
# 9.2 noise 1 dB lower
p_low = PFA ** (10 ** 0.1)
print(f"9.2: noise 1 dB low: P_fa = {p_low:.3e}")
CHECK_CLOSE(p_low, 2.795e-8, 1e-3 * 2.795e-8, "ex9.2 P_fa = 2.795e-8")
# 9.3 automotive
cells_s = 256 * 128 * 20                                  # range x Doppler bins x frames per second
p_auto = 1 / cells_s
print(f"9.3: {cells_s} cells per second; P_fa for one per second {p_auto:.3e}; "
      f"threshold {math.log(1 / p_auto):.3f} = {db(math.log(1 / p_auto)):.2f} dB")
CHECK(cells_s == 655360, "ex9.3 cells per second")
CHECK_CLOSE(db(math.log(1 / p_auto)), 11.27, 0.005, "ex9.3 threshold 11.27 dB")
# 9.4 cells for a 0.5 dB standard deviation
n05 = (1 / (10 ** 0.05 - 1)) ** 2
print(f"9.4: 1/sqrt(N) = 10^0.05 - 1 = {10 ** 0.05 - 1:.4f} -> N = {n05:.1f}")
CHECK(math.ceil(n05) == 68, "ex9.4 N = 68")
# 9.6 clutter level that gives P_fa = 1e-3 at the 1e-6 threshold
cc = ETA / math.log(1e3)
print(f"9.6: C = ln 1e6 / ln 1e3 = {cc:.1f} = {db(cc):.2f} dB")
CHECK_CLOSE(math.exp(-ETA / cc), 1e-3, 1e-15, "ex9.6 exp(-T/C) = 1e-3")
# 9.7 untested cells
thr_line = radar.cfar_threshold(np.ones(2000), N, 2, A16)
print(f"9.7: untested cells per end {(2000 - int(np.isfinite(thr_line).sum())) // 2}; tested {int(np.isfinite(thr_line).sum())}")
CHECK(int(np.isfinite(thr_line).sum()) == 1980, "ex9.7 1980 tested")
# 9.8 N = 8, no guard
a8 = float(radar.ca_cfar_alpha(8, PFA))
t8 = float(radar.cfar_threshold(xs, 8, 0, a8)[c])
print(f"9.8: N = 8, no guard: mean {t8 / a8:.3f}, alpha {a8:.3f}, threshold {t8:.1f} = {db(t8):.2f} dB")
CHECK_CLOSE(t8, a8 * (6 + 50) / 8, 1e-12, "ex9.8 threshold by hand")
# 9.10 alpha(32)
a32 = float(radar.ca_cfar_alpha(32, PFA))
print(f"9.10: N = 32: alpha = {a32:.3f} = {db(a32):.2f} dB; N -> inf: {ETA:.3f}")
CHECK_CLOSE(a32, 32 * (10 ** (6 / 32) - 1), 1e-12, "ex9.10 alpha(32)")
# 9.11 alpha for 16 used with 8 cells
p8 = float(radar.ca_cfar_pfa(A16, 8))
print(f"9.11: alpha(16) with 8 cells: P_fa = {p8:.3e}")
CHECK_CLOSE(p8, (1 + A16 / 8) ** -8, 1e-15, "ex9.11")
# 9.12 expected count
print(f"9.12: expected {1e-3 * T['m']:.1f} +- {math.sqrt(1e-3 * T['m']):.1f}; "
      f"observed {T['hits']} is {(T['hits'] - 1e-3 * T['m']) / math.sqrt(1e-3 * T['m']):.2f} s.e. high")
CHECK_CLOSE((T["hits"] - 1e-3 * T["m"]) / math.sqrt(1e-3 * T["m"]), 1.24, 0.005, "ex9.12 1.24 s.e.")
# 9.13 threshold at 600 from the 606 target
p606 = X_SCENE[606]
est600 = (15 + p606) / 16
print(f"9.13: (15 + {p606:.1f})/16 = {est600:.3f}; alpha x that = {A16 * est600:.1f} = {db(A16 * est600):.2f} dB "
      f"(actual {db(THR_SCENE['CA-CFAR'][600]):.2f} dB)")
CHECK(abs(db(A16 * est600) - db(THR_SCENE["CA-CFAR"][600])) < 0.5, "ex9.13 estimate within 0.5 dB")
# 9.14 smallest N with loss < 1 dB
nmin = next(nn for nn in range(2, 200) if radar.ca_cfar_loss_db(nn, PFA, PD) < 1.0)
print(f"9.14: smallest N with CFAR loss < 1 dB: {nmin} (loss {float(radar.ca_cfar_loss_db(nmin, PFA, PD)):.3f} dB; "
      f"N = {nmin - 1}: {float(radar.ca_cfar_loss_db(nmin - 1, PFA, PD)):.3f} dB)")
CHECK(nmin == 32, "ex9.14 N = 32")
# 9.15 loss at P_d = 0.5
l05 = float(radar.ca_cfar_loss_db(N, PFA, 0.5))
print(f"9.15: N = 16, P_d = 0.5: loss {l05:.2f} dB (P_d = 0.9: {float(radar.ca_cfar_loss_db(N, PFA, PD)):.2f} dB)")
s05 = optimize.brentq(lambda q: float(radar.ca_cfar_pd_swerling1(q, A16, N)) - 0.5, 0.1, 1e6)
CHECK_CLOSE(l05, db(s05 / (ETA / math.log(2) - 1)), 1e-9, "ex9.15 loss by root")
# 9.16 two interferers
pd2 = (1 + A16 / (N * (1 + S25))) ** -(N - 2) * (1 + A16 * (1 + S25) / (N * (1 + S25))) ** -2
rng = np.random.default_rng(9181)
tg = rng.exponential(1 + S25, TRIALS)
rf = rng.exponential(1.0, (TRIALS, N))
rf[:, :2] = rng.exponential(1 + S25, (TRIALS, 2))
pd2_mc = np.mean(tg > A16 * rf.mean(axis=1))
print(f"9.16: two 25 dB interferers: CA P_d = {pd2:.4f} (Monte Carlo {pd2_mc:.4f})")
CHECK_CLOSE(pd2_mc, pd2, 3 * math.sqrt(0.25 / TRIALS), "ex9.16 Monte Carlo")
# 9.18 weak interferer
pdw = float(radar.ca_cfar_pd_swerling1(S25, A16, N, interferer_snr=10.0))
print(f"9.18: 10 dB interferer: CA P_d = {pdw:.4f}")
pdw_quad = integrate.quad(lambda y: stats.expon.pdf(y, scale=11.0) * math.exp(-A16 * y / (N * (1 + S25))), 0, np.inf)[0] \
    * (1 + A16 / (N * (1 + S25))) ** -(N - 1)
CHECK_CLOSE(pdw, pdw_quad, 1e-9, "ex9.18 by quadrature over the interferer cell")
CHECK_CLOSE(pdw, 0.8948, 1e-4, "ex9.18 0.8948")
# 9.19 k = 1 and k = N
a_k1 = radar.os_cfar_alpha(N, 1, PFA)
a_kn = radar.os_cfar_alpha(N, N, PFA)
print(f"9.19: k = 1: alpha = {a_k1:.4e} = {db(a_k1):.1f} dB; k = 16: alpha = {a_kn:.3f} = {db(a_kn):.2f} dB")
CHECK_CLOSE(a_k1, N * (1 / PFA - 1), 1e-9, "ex9.19 k = 1 closed form")
pfa_max = integrate.quad(lambda x: math.exp(-a_kn * x) * N * (1 - math.exp(-x)) ** (N - 1) * math.exp(-x),
                         0, np.inf, epsabs=0, epsrel=1e-11)[0]
CHECK_CLOSE(pfa_max, PFA, 1e-8 * PFA, "ex9.19 k = 16: P_fa by quadrature over the density of the maximum")
lo_kn = optimize.brentq(lambda q: float(radar.os_cfar_pd_swerling1(q, a_kn, N, N)) - PD, 1, 1e6)
l_kn = db(lo_kn / s_known)
print(f"      CFAR losses at P_d = 0.9: k = 16 {l_kn:.2f} dB, k = 12 {loss_os:.2f} dB")
CHECK_CLOSE(l_kn, 3.06, 0.005, "ex9.19 k = 16 loss 3.06 dB")
# 9.20 median gate at N = 64
a64 = radar.os_cfar_alpha(64, 32, 2 ** -16)
print(f"9.20: N = 64, k = 32: alpha for 2^-16 = {a64:.2f}, i.e. |X| > {math.sqrt(a64):.3f} x median")
CHECK_CLOSE(float(radar.os_cfar_pfa(a64, 64, 32)), 2 ** -16, 1e-9 * 2 ** -16, "ex9.20 alpha")
# 9.21 range where SCR = -20 dB
r20 = 10e3 * 10 ** ((db(1 / sc) + 20) / 10)
print(f"9.21: SCR = -20 dB at R = {r20 / 1e3:.2f} km")
CHECK_CLOSE(db(1 / float(radar.area_clutter_rcs(sig0, r20, th, tau))), -20.0, 1e-9, "ex9.21")
# 9.22 resolution and rain
print(f"9.22: tau 1 us -> 0.1 us: SCR +{db(10):.2f} dB; doubling range in rain: SCR {-db(4):.2f} dB")
CHECK_CLOSE(db(float(radar.area_clutter_rcs(sig0, rr, th, tau)) / float(radar.area_clutter_rcs(sig0, rr, th, tau / 10))),
            10.0, 1e-9, "ex9.22 surface clutter falls 10 dB with tau/10")
CHECK_CLOSE(db((math.pi / 4 * (40e3) ** 2 * th * th * dr) / V), 6.0206, 1e-4, "ex9.22 V_c(2R)/V_c(R) = 6.02 dB")
# 9.23 K nu = 1/2 = Weibull c = 1
t_k05 = radar.k_clutter_threshold_ratio(PFA, 0.5)
print(f"9.23: K, nu = 1/2: threshold {t_k05:.3f} = {db(t_k05):.2f} dB; Weibull c = 1: {t_wei:.3f}")
CHECK_CLOSE(t_k05, ETA ** 2 / 2, 1e-8, "ex9.23 (ln 1e6)^2/2")
tt = np.array([1.0, 10.0, 100.0])
CHECK(np.allclose(radar.k_clutter_exceedance(tt, 0.5), radar.weibull_exceedance(tt, 1.0), rtol=1e-12, atol=0),
      "ex9.23 tails coincide")
# 9.24 Rayleigh threshold in Weibull c = 1
lw = float(radar.weibull_exceedance(t_ray, 1.0))
print(f"9.24: Rayleigh 1e-6 threshold in Weibull c = 1 clutter: P_fa = exp(-sqrt(2 ln 1e6)) = {lw:.3e}")
CHECK_CLOSE(lw, math.exp(-math.sqrt(2 * ETA)), 1e-15, "ex9.24")
# 9.25 alpha that restores 1e-6 in iid K clutter
a_fix = optimize.brentq(lambda a: math.log(ca_pfa_iid_k(a, N)) - math.log(PFA), 30, 3000, xtol=1e-6)
print(f"9.25: iid K (nu = 1), N = 16: alpha for 1e-6 = {a_fix:.1f} = {db(a_fix):.2f} dB "
      f"(+{db(a_fix / A16):.2f} dB over the Gaussian design)")
CHECK_CLOSE(ca_pfa_iid_k(a_fix, N), PFA, 1e-6 * PFA, "ex9.25 root")

sys.exit(book_finish(9))
