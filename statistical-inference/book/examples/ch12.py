"""ch12.py - the worked examples of Chapter 12, Sequential Inference: The Kalman
Filter and Sequential Tests.

Prints the output quoted in book/12-kalman-sequential.md and checks every
number the chapter states against an independent value: a closed form, a
second method (batch conditioning, quadrature, a grid, a martingale
identity) or a seeded Monte Carlo. Seeds 1201-1208 are THEORY.md's; 1220-1222
are this chapter's own.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit

from scipy import integrate, linalg, stats


def mc_tol(p, n, k=3.0):
    """k binomial standard errors of a Monte Carlo probability p from n trials."""
    return k * math.sqrt(p * (1.0 - p) / n)


# =============================================================================
# 12.1 Recursive Bayes
# =============================================================================

example("12.1", "Shot-by-shot Beta updates")
stream = np.random.default_rng(1206).random(1000) < 0.75     # the qubit stream of Section 12.4
a, b = 1.0, 1.0                                               # uniform prior Beta(1, 1)
print("uniform prior Beta(1, 1) on p_z; shots of the seed-1206 stream, one at a time")
print("  shots  ups   posterior          mean     sd")
for n, x in enumerate(stream[:60], 1):
    a, b = statkit.beta_binomial_update(a, b, int(x), 1)
    if n in (1, 10, 30, 55, 60):
        post = statkit.Beta(a, b)
        print(f"  {n:5d}  {int(stream[:n].sum()):3d}   Beta({a:3.0f}, {b:3.0f})   {post.mean():.4f}   {post.std():.4f}")
k60 = int(stream[:60].sum())
CHECK(a == 1 + k60 and b == 1 + 60 - k60, "60 one-shot updates = one batch update Beta(1 + k, 1 + n - k)")
ar, br = 1.0, 1.0
for x in stream[:60][::-1]:
    ar, br = statkit.beta_binomial_update(ar, br, int(x), 1)
print(f"same 60 shots in reverse order: Beta({ar:.0f}, {br:.0f})")
CHECK(ar == a and br == b, "order of the shots is irrelevant")
CHECK_CLOSE(statkit.Beta(a, b).mean(), (1 + k60) / 62, 1e-15, "posterior mean (1 + k)/(n + 2)")

example("12.2", "A grid filter for a wandering state")
# scalar random walk x_k = x_{k-1} + w, w ~ N(0, q); z_k = x_k + v, v ~ N(0, r)
qg, rg, K20 = 4.0, 25.0, 20
g = np.random.default_rng(1220)
xt, zs20 = 0.0, []
for _ in range(K20):
    xt += math.sqrt(qg) * g.standard_normal()
    zs20.append(xt + math.sqrt(rg) * g.standard_normal())
grid = np.linspace(-150, 150, 3001)
dxg = grid[1] - grid[0]
dens = stats.norm.pdf(grid, 0.0, 10.0)                         # prior N(0, 10^2)
kern = stats.norm.pdf(np.arange(-400, 401) * dxg, 0.0, math.sqrt(qg)) * dxg
kf_s = statkit.KalmanFilter1D([[1.0]], [[1.0]], [[qg]], [[rg]], [0.0], [[100.0]])
print(f"random walk q = {qg:g}, measurement variance r = {rg:g}, prior N(0, 10^2), {K20} steps (seed 1220)")
print(f"grid: {grid.size} points of {dxg:g} on [-150, 150]")
print("  step   grid mean   Kalman mean    grid var   Kalman var")
for k, z in enumerate(zs20, 1):
    dens = np.convolve(dens, kern, mode="same")                # predict: integrate the transition
    dens *= stats.norm.pdf(z, grid, math.sqrt(rg))             # update: multiply by the likelihood
    dens /= dens.sum() * dxg
    kf_s.predict()
    kf_s.update(z)
    gm = float(np.sum(grid * dens) * dxg)
    gv = float(np.sum((grid - gm) ** 2 * dens) * dxg)
    if k in (1, 2, 5, 20):
        print(f"  {k:4d}   {gm:9.4f}   {kf_s.x[0]:11.4f}   {gv:9.4f}   {kf_s.P[0, 0]:10.4f}")
CHECK_CLOSE(gm, kf_s.x[0], 1e-4, "grid mean = Kalman mean at step 20")
CHECK_CLOSE(gv, kf_s.P[0, 0], 1e-4, "grid variance = Kalman variance at step 20")
p_ss = (qg + math.sqrt(qg * qg + 4 * qg * rg)) / 2             # steady predicted variance: P- = P + q, P = P- r/(P- + r)
print(f"steady state: predicted variance {p_ss:.4f}, filtered {p_ss * rg / (p_ss + rg):.4f}")
CHECK_CLOSE(kf_s.P[0, 0], p_ss * rg / (p_ss + rg), 1e-6, "Kalman variance has reached the scalar Riccati fixed point")

example("12.3", "A 500 m cue meets a 50 m measurement")
F, H, Q, R = statkit.cv_model(1.0, 1.0, 50.0)
P0 = np.diag([500.0**2, 50.0**2])
k1 = statkit.KalmanFilter1D(np.eye(2), H, np.zeros((2, 2)), R, [0.0, 0.0], P0)
nu1, S1 = k1.update(10.0)
w_meas = 500.0**2 / (500.0**2 + 50.0**2)
print("prior sd 500 m, measurement sd 50 m, prior mean 0, measurement z = 10 m")
print(f"S = {S1[0, 0]:.0f} m^2, gain K = {w_meas:.6f}; posterior mean {k1.x[0]:.4f} m, sd {math.sqrt(k1.P[0, 0]):.3f} m")
print(f"posterior sd / measurement sd = {math.sqrt(k1.P[0, 0]) / 50:.5f}")
CHECK_CLOSE(k1.P[0, 0], 1 / (1 / 500.0**2 + 1 / 50.0**2), 1e-9, "precisions add: P = 1/(1/500^2 + 1/50^2)")
CHECK_CLOSE(k1.x[0], w_meas * 10.0, 1e-12, "posterior mean = precision-weighted average")
CHECK_CLOSE(math.sqrt(k1.P[0, 0]), 49.752, 5e-4, "posterior sd 49.752 m")

example("12.4", "One range measurement of a two-component state")
Pm = F @ P0 @ F.T + Q                                            # prior after one prediction
k2 = statkit.KalmanFilter1D(F, H, Q, R, [50_000.0, -150.0], P0)
k2.predict()
nu2, S2 = k2.update(49_700.0)
Kg = Pm @ H.T / (Pm[0, 0] + R[0, 0])
print("predicted covariance P- = F P0 F^T + Q:")
print(f"  [[{Pm[0, 0]:.2f}, {Pm[0, 1]:.2f}], [{Pm[1, 0]:.2f}, {Pm[1, 1]:.2f}]]  correlation {Pm[0, 1] / math.sqrt(Pm[0, 0] * Pm[1, 1]):.4f}")
print(f"gain K = ({Kg[0, 0]:.6f}, {Kg[1, 0]:.6f} /s); innovation {nu2[0]:.1f} m")
print(f"posterior mean ({k2.x[0]:.2f} m, {k2.x[1]:.3f} m/s); sd ({math.sqrt(k2.P[0, 0]):.3f} m, {math.sqrt(k2.P[1, 1]):.3f} m/s)")
short = (np.eye(2) - Kg @ H) @ Pm
info = np.linalg.inv(np.linalg.inv(Pm) + H.T @ np.linalg.inv(R) @ H)
d_short = np.max(np.abs(k2.P - short) / np.abs(short))
d_info = np.max(np.abs(k2.P - info) / np.abs(info))
print(f"Joseph form vs (1 - KH)P- and vs information form ((P-)^-1 + H^T R^-1 H)^-1: "
      f"max relative difference {'below' if max(d_short, d_info) < 1e-12 else 'ABOVE'} 1e-12")
CHECK(np.max(np.abs(k2.P - short) / np.abs(short)) < 1e-10, "Joseph = (1 - KH)P- at the optimal gain")
CHECK(np.max(np.abs(k2.P - info) / np.abs(info)) < 1e-10, "Joseph = information form ((P-)^-1 + H^T R^-1 H)^-1")
CHECK_CLOSE(k2.x[1], -150.0 + Kg[1, 0] * (49_700.0 - (50_000.0 - 150.0)), 1e-9, "velocity corrected through the cross-covariance")

example("12.5", "A deliberately wrong gain")
Kbad = 0.5 * Kg
ikh = np.eye(2) - Kbad @ H
joseph_bad = ikh @ Pm @ ikh.T + Kbad @ R @ Kbad.T
short_bad = ikh @ Pm
g = np.random.default_rng(1221)
nmc = 200_000
xpri = g.standard_normal((nmc, 2)) @ np.linalg.cholesky(Pm).T     # prior errors x - x^-
vv = 50.0 * g.standard_normal(nmc)
epost = xpri - np.outer(xpri[:, 0] + vv, Kbad[:, 0])           # e+ = e- - K (H e- + v)
emp = np.cov(epost.T)
print(f"gain halved: K' = ({Kbad[0, 0]:.6f}, {Kbad[1, 0]:.6f} /s)")
print(f"  Joseph form        P[0,0] = {joseph_bad[0, 0]:9.2f} m^2   (sd {math.sqrt(joseph_bad[0, 0]):.2f} m)")
print(f"  short form (1-K'H)P- [0,0] = {short_bad[0, 0]:9.2f} m^2   (sd {math.sqrt(short_bad[0, 0]):.2f} m)")
print(f"  Monte Carlo, {nmc} draws (seed 1221): {emp[0, 0]:9.2f} m^2   (sd {math.sqrt(emp[0, 0]):.2f} m)")
CHECK_CLOSE(emp[0, 0], joseph_bad[0, 0], 3 * math.sqrt(2 / nmc), "Joseph form = Monte Carlo error variance (3 s.e.)")
CHECK(abs(emp[0, 0] - short_bad[0, 0]) > 50 * math.sqrt(2 / nmc) * emp[0, 0], "short form is far from the Monte Carlo")
CHECK(joseph_bad[0, 0] > k2.P[0, 0], "any other gain does worse than the Kalman gain")

example("12.6", "Nine hundred shots, one at a time and all at once")
pr = {"x": (1 + math.sin(math.pi / 3)) / 2, "y": 0.5, "z": (1 + math.cos(math.pi / 3)) / 2}
g = np.random.default_rng(1208)
order = ["x", "y", "z"] * 300
outs = [bool(g.random() < pr[ax]) for ax in order]
counts = [sum(o for ax, o in zip(order, outs) if ax == c) for c in "xyz"]
tc = (np.arange(60) + 0.5) * np.pi / 60
pc = (np.arange(120) + 0.5) * 2 * np.pi / 120
TT, PP = np.meshgrid(tc, pc, indexing="ij")
rv = {"x": np.sin(TT) * np.cos(PP), "y": np.sin(TT) * np.sin(PP), "z": np.cos(TT)}
post = np.sin(TT).copy()                                         # uniform prior on the sphere: density sin(theta)
post /= post.sum()
for ax, o in zip(order, outs):
    post *= (1 + rv[ax]) / 2 if o else (1 - rv[ax]) / 2
    post /= post.sum()
lb = statkit.bloch_log_likelihood(TT, PP, counts, [300] * 3) + np.log(np.sin(TT))
batch = np.exp(lb - lb.max())
batch /= batch.sum()
print("true state theta = pi/3, phi = 0: P(up) along x, y, z = "
      f"{pr['x']:.4f}, {pr['y']:.4f}, {pr['z']:.4f}")
print(f"seed 1208, 300 shots each along x, y, z in turn: k = (x {counts[0]}, y {counts[1]}, z {counts[2]})")
print(f"60 x 120 grid: 900 one-shot updates vs one update from the counts: "
      f"max difference {'below' if np.max(np.abs(post - batch)) < 1e-12 else 'ABOVE'} 1e-12")
CHECK(np.max(np.abs(post - batch)) < 1e-12, "sequential = batch on the grid (1e-12)")
CHECK(counts == [280, 141, 223], "THEORY's counts")

example("12.7", "Posterior mean against linear inversion")
tf = (np.arange(900) + 0.5) * np.pi / 900
pf = (np.arange(1800) + 0.5) * 2 * np.pi / 1800 - np.pi
TF, PF = np.meshgrid(tf, pf, indexing="ij")
lf = statkit.bloch_log_likelihood(TF, PF, counts, [300] * 3) + np.log(np.sin(TF))
w = np.exp(lf - lf.max())
w /= w.sum()
rm = np.array([np.sum(w * np.sin(TF) * np.cos(PF)), np.sum(w * np.sin(TF) * np.sin(PF)), np.sum(w * np.cos(TF))])
r_li = np.array([2 * c / 300 - 1 for c in counts])
r_true = np.array([math.sin(math.pi / 3), 0.0, math.cos(math.pi / 3)])
print(f"posterior mean Bloch vector ({rm[0]:.4f}, {rm[1]:.4f}, {rm[2]:.4f}), |r| = {np.linalg.norm(rm):.4f}")
print(f"linear inversion r_i = 2k_i/n - 1: ({r_li[0]:.4f}, {r_li[1]:.4f}, {r_li[2]:.4f}), |r| = {np.linalg.norm(r_li):.4f}")
print(f"true ({r_true[0]:.4f}, {r_true[1]:.4f}, {r_true[2]:.4f})")
kv = np.arange(301)
bx, by, bz = (stats.binom.pmf(kv, 300, pr[c]) for c in "xyz")
r2 = (2 * kv / 300 - 1) ** 2
p_unphys = float(sum(bx[i] * np.sum(np.outer(by, bz)[r2[i] + r2[:, None] + r2[None, :] > 1.0]) for i in range(301)))
e_r2 = float(sum(np.sum(bb * r2) for bb in (bx, by, bz)))
p_norm = float(stats.norm.sf(-(2 / 300) / (2 * math.sqrt(0.375 / 300))))
print(f"over all experiments: E|r_LI|^2 = {e_r2:.6f} (1 + 2/300 = {1 + 2 / 300:.6f}); "
      f"P(|r_LI| > 1) = {p_unphys:.4f} exact, {p_norm:.4f} Gaussian")
CHECK(np.linalg.norm(rm) <= 1.0, "posterior mean is inside the Bloch ball")
CHECK_CLOSE(e_r2, 1 + 2 / 300, 1e-12, "E|r_LI|^2 = 1 + sum(1 - r_i^2)/n")
CHECK_CLOSE(p_unphys, p_norm, 0.02, "P(|r_LI| > 1): exact vs Gaussian approximation")
CHECK(p_unphys > 0.5, "linear inversion leaves the ball in more than half of all experiments")

example("12.8", "Posterior widths against the Fisher information")
th_m, ph_m = float(np.sum(w * TF)), float(np.sum(w * PF))
sd_t = math.sqrt(float(np.sum(w * (TF - th_m) ** 2)))
sd_p = math.sqrt(float(np.sum(w * (PF - ph_m) ** 2)))


def bern_info(dp, p):
    """Fisher information of one Bernoulli shot whose probability p has derivative dp."""
    return dp * dp / (p * (1 - p))


th0 = math.pi / 3
i_th = 300 * (bern_info(math.cos(th0) / 2, pr["x"]) + bern_info(-math.sin(th0) / 2, pr["z"]))
i_ph = 300 * bern_info(math.sin(th0) / 2, pr["y"])
print(f"posterior mean angles theta {th_m:.4f} rad (true {th0:.4f}), phi {ph_m:.4f} rad (true 0)")
print(f"total Fisher information: I_n(theta) = {i_th:.1f} (x and z shots, 1 each), I_n(phi) = {i_ph:.1f} (y shots, sin^2 theta = 0.75 each)")
print(f"posterior sd: theta {sd_t:.4f} rad (1/sqrt(I_theta) = {1 / math.sqrt(i_th):.4f}), "
      f"phi {sd_p:.4f} rad (1/sqrt(I_phi) = {1 / math.sqrt(i_ph):.4f})")
CHECK_CLOSE(i_th, 600.0, 1e-9, "I_theta = 600")
CHECK_CLOSE(i_ph, 225.0, 1e-9, "I_phi = 300 sin^2(theta) = 225")
CHECK_CLOSE(sd_t, 1 / math.sqrt(600), 0.1 / math.sqrt(600), "sd(theta) vs Fisher (10 %)")
CHECK_CLOSE(sd_p, 1 / 15, 0.1 / 15, "sd(phi) vs Fisher (10 %)")
CHECK(abs(sd_t * math.sqrt(600) - 1) < 0.015 and abs(sd_p * 15 - 1) < 0.015, "both widths within 1.5 % of Fisher")
CHECK(abs(th_m - th0) < 2 * sd_t and abs(ph_m) < 2 * sd_p, "truth within 2 posterior sd")
# =============================================================================
# 12.2 Tracking the aircraft
# =============================================================================

example("12.9", "Building Q by integration")
T, q, sr, K = 1.0, 1.0, 50.0, 100
F, H, Q, R = statkit.cv_model(T, q, sr)
print(f"cv_model(T = {T:g} s, q = {q:g} m^2/s^3, sigma_r = {sr:g} m):")
print(f"  F = {F.tolist()}, H = {H.tolist()}, R = {R.tolist()}")
print(f"  Q = [[{Q[0, 0]:.6f}, {Q[0, 1]:.6f}], [{Q[1, 0]:.6f}, {Q[1, 1]:.6f}]]")
# Q = integral_0^T Phi(s) G q G^T Phi(s)^T ds, Phi(s) = [[1, s], [0, 1]], G = [0, 1]^T
qint = np.array([[integrate.quad(lambda s, i=i, j=j: q * np.array([s, 1.0])[i] * np.array([s, 1.0])[j], 0, T)[0]
                  for j in range(2)] for i in range(2)])
print(f"  quadrature of q Phi(s) G G^T Phi(s)^T over [0, T]: [[{qint[0, 0]:.6f}, {qint[0, 1]:.6f}], [{qint[1, 0]:.6f}, {qint[1, 1]:.6f}]]")
print(f"  det Q = {np.linalg.det(Q):.6f} (q^2 T^4/12 = {q * q * T**4 / 12:.6f})")
CHECK(np.allclose(Q, qint, rtol=1e-12, atol=1e-14), "cv_model Q = integral of the white acceleration")
CHECK_CLOSE(np.linalg.det(Q), q * q * T**4 / 12, 1e-12, "det Q = q^2 T^4/12 > 0")
_, _, Q5, _ = statkit.cv_model(5.0, q, sr)
print(f"  T = 5 s: Q = [[{Q5[0, 0]:.4f}, {Q5[0, 1]:.4f}], [{Q5[1, 0]:.4f}, {Q5[1, 1]:.4f}]]")
CHECK_CLOSE(Q5[0, 0], 125 / 3, 1e-12, "Q_11 = q T^3/3 at T = 5 s")


def steady(Fm, Hm, Qm, Rm):
    """Steady predicted covariance (DARE), gain and filtered covariance."""
    pinf = linalg.solve_discrete_are(Fm.T, Hm.T, Qm, Rm)
    kinf = pinf @ Hm.T / (Hm @ pinf @ Hm.T + Rm)
    return pinf, kinf, (np.eye(2) - kinf @ Hm) @ pinf


example("12.10", "The discrete and continuous models side by side")
gam = np.array([[T * T / 2], [T]])
print("same velocity variance per scan: sigma_w^2 T^2 = q T")
print("  model                       Q_11      Q_12     Q_22     alpha    beta   filtered sd")
rows = []
for name, Qm in (("continuous, q = 1", Q), ("discrete, sigma_w^2 = q/T", (q / T) * gam @ gam.T)):
    _, kinf, pupd = steady(F, H, Qm, R)
    rows.append((kinf[0, 0], kinf[1, 0] * T))
    print(f"  {name:26s} {Qm[0, 0]:8.4f}  {Qm[0, 1]:8.4f}  {Qm[1, 1]:7.4f}   {kinf[0, 0]:.4f}  {kinf[1, 0] * T:.4f}   {math.sqrt(pupd[0, 0]):6.2f} m")
lam = math.sqrt(q / T) * T * T / sr
u = ((4 + lam) - math.sqrt(lam * lam + 8 * lam)) / 4
print(f"Kalata's closed form for the discrete model, Lambda = sigma_w T^2/sigma_r = {lam:.4f}: "
      f"alpha = {1 - u * u:.4f}, beta = {lam * u:.4f}")
CHECK_CLOSE(rows[1][0], 1 - u * u, 1e-9, "discrete model: DARE alpha = Kalata")
CHECK_CLOSE(rows[1][1], lam * u, 1e-9, "discrete model: DARE beta = Kalata")
CHECK(rows[1][0] < rows[0][0], "the discrete model's smaller position noise gives a smaller alpha")
CHECK(abs(rows[0][0] - rows[1][0]) / rows[0][0] < 5e-4, "the two models' alphas differ by less than 1 part in 2000")

example("12.11", "One hundred scans of the aircraft")
rng = np.random.default_rng(1201)
P0 = np.diag([500.0**2, 50.0**2])
x_true = np.array([50_000.0, -150.0])
m0 = x_true + np.linalg.cholesky(P0) @ rng.standard_normal(2)
lq = np.linalg.cholesky(Q)
xs_true, zs = [], []
x = x_true.copy()
for _ in range(K):
    x = F @ x + lq @ rng.standard_normal(2)
    xs_true.append(x)
    zs.append(x[0] + sr * rng.standard_normal())
xs_true, zs = np.array(xs_true), np.array(zs)
kf = statkit.KalmanFilter1D(F, H, Q, R, m0, P0)
xh, ph, nis = kf.fit(zs)
print("aircraft: x0 = (50 km, -150 m/s), T = 1 s, sigma_r = 50 m, q = 1 m^2/s^3, 100 scans (seed 1201)")
print(f"cue (prior mean) ({m0[0]:.1f} m, {m0[1]:.2f} m/s), sd (500 m, 50 m/s)")
print("  scan   measurement   estimate     truth       error   filter sd")
for k in (1, 2, 5, 10, 50, 100):
    i = k - 1
    print(f"  {k:4d}   {zs[i]:10.1f}  {xh[i, 0]:10.1f}  {xs_true[i, 0]:10.1f}  {xh[i, 0] - xs_true[i, 0]:8.1f}  {math.sqrt(ph[i, 0, 0]):7.2f} m")
print(f"velocity at scan 100: estimate {xh[-1, 1]:.2f} m/s, truth {xs_true[-1, 1]:.2f} m/s, filter sd {math.sqrt(ph[-1, 1, 1]):.3f} m/s")
z_err = xh[:, 0] - xs_true[:, 0]
fc1 = (F @ m0)[0]
print(f"cue's forecast for scan 1: {fc1:.1f} m; first innovation {zs[0] - fc1:.1f} m; "
      f"errors in filter sd at scans 2 and 100: {z_err[1] / math.sqrt(ph[1, 0, 0]):.2f}, {z_err[-1] / math.sqrt(ph[-1, 0, 0]):.2f}")
CHECK_CLOSE(zs[0] - fc1, zs[0] - m0[0] - T * m0[1], 1e-9, "first innovation by hand")
CHECK(np.all(np.abs(z_err) < 4 * np.sqrt(ph[:, 0, 0])), "every position error within 4 filter sd")
CHECK(abs(xh[-1, 1] - xs_true[-1, 1]) < 3 * math.sqrt(ph[-1, 1, 1]), "velocity error within 3 sd")
CHECK_CLOSE(xh[-1, 0], 35673.4073748, 1e-7, "THEORY's estimate at scan 100")

example("12.12", "Kalman filter against batch conditioning")
covs, means = [], []
mm, Pp = m0.copy(), P0.copy()
for _ in range(K):
    mm, Pp = F @ mm, F @ Pp @ F.T + Q                          # prior moments of x_k (no data)
    means.append(mm)
    covs.append(Pp)
fp = [np.eye(2)]
for _ in range(K):
    fp.append(F @ fp[-1])
czz = np.empty((K, K))
cxz = np.empty((2, K))
for i in range(K):
    for j in range(i, K):
        czz[i, j] = czz[j, i] = (fp[j - i] @ covs[i])[0, 0]  # Cov(x_j, x_i)[0, 0], j >= i
    cxz[:, i] = (fp[K - 1 - i] @ covs[i])[:, 0]              # Cov(x_K, x_i) H^T
czz += sr**2 * np.eye(K)
zm = np.array([v[0] for v in means])
gain = np.linalg.solve(czz, cxz.T).T
xb = means[-1] + gain @ (zs - zm)
pb = covs[-1] - gain @ cxz.T
print(f"joint Gaussian of (x_100, z_1..z_100): dimension {2 + K}")
print(f"  prior sd of z_1 {math.sqrt(czz[0, 0]):.1f} m, of z_100 {math.sqrt(czz[-1, -1]):.1f} m; "
      f"correlation of z_1 and z_100 {czz[0, -1] / math.sqrt(czz[0, 0] * czz[-1, -1]):.4f}")
print(f"  batch: E[x_100 | z_1..z_100] = ({xb[0]:.4f} m, {xb[1]:.5f} m/s)")
print(f"  Kalman filter at scan 100      ({xh[-1, 0]:.4f} m, {xh[-1, 1]:.5f} m/s)")
dmax = max(abs(xh[-1, 0] - xb[0]), abs(xh[-1, 1] - xb[1]))
print(f"  largest difference {'below' if dmax < 1e-6 else 'ABOVE'} 1e-6")
print(f"  posterior sd: batch ({math.sqrt(pb[0, 0]):.4f} m, {math.sqrt(pb[1, 1]):.5f} m/s), "
      f"Kalman ({math.sqrt(ph[-1, 0, 0]):.4f} m, {math.sqrt(ph[-1, 1, 1]):.5f} m/s)")
CHECK_CLOSE(xh[-1, 0], xb[0], 1e-6, "Kalman position = batch posterior mean (1e-6 m)")
CHECK_CLOSE(xh[-1, 1], xb[1], 1e-8, "Kalman velocity = batch posterior mean (1e-8 m/s)")
CHECK(np.max(np.abs(ph[-1] - pb) / np.abs(pb)) < 1e-9, "Kalman P = batch covariance (1e-9 relative)")

example("12.13", "The covariance forgets the cue")
pinf, kinf, pupd = steady(F, H, Q, R)
print("  scan   pos sd (m)   vel sd (m/s)   gain alpha_k   beta_k = T K2")
for k in (1, 2, 3, 5, 10, 20, 30, 50, 100):
    i = k - 1
    a_k = ph[i, 0, 0] / sr**2                                   # alpha_k = P_k[0,0]/sigma_r^2
    b_k = T * ph[i, 1, 0] / sr**2
    print(f"  {k:4d}   {math.sqrt(ph[i, 0, 0]):9.2f}   {math.sqrt(ph[i, 1, 1]):11.3f}   {a_k:12.4f}   {b_k:12.4f}")
rel = [float(np.max(np.abs(ph[i] - pupd) / np.abs(pupd))) for i in range(K)]
first = next(i + 1 for i in range(K) if rel[i] < 1e-3)
print(f"P_k within 0.1 % of the steady state from scan {first}")
kf_b = statkit.KalmanFilter1D(F, H, Q, R, [0.0, 0.0], np.diag([5000.0**2, 500.0**2]))
_, ph_b, _ = kf_b.fit(np.zeros(K))
print(f"a cue ten times vaguer: P at scan 100 within {'1e-6' if np.max(np.abs(ph_b[-1] - pupd) / np.abs(pupd)) < 1e-6 else 'ABOVE 1e-6'} (relative) of the same steady state")
CHECK(rel[-1] < 1e-6, "P after 100 scans = DARE steady state (1e-6 relative)")
CHECK(np.max(np.abs(ph_b[-1] - pupd) / np.abs(pupd)) < 1e-6, "a vaguer cue reaches the same steady state")
pm11 = P0[0, 0] + T * T * P0[1, 1] + Q[0, 0]                     # first predicted position variance
CHECK_CLOSE(ph[0, 0, 0] / sr**2, pm11 / (pm11 + sr**2), 1e-12, "alpha_1 = P-_11/(P-_11 + sigma_r^2)")

example("12.14", "The steady gains")
# second method: iterate the Riccati map from P = 0 until it stops changing
Pi = np.zeros((2, 2))
for _ in range(5000):
    Pm_ = F @ Pi @ F.T + Q
    Kk = Pm_ @ H.T / (Pm_[0, 0] + sr**2)
    Pi = (np.eye(2) - Kk @ H) @ Pm_
alpha, beta = kinf[0, 0], T * kinf[1, 0]
print(f"DARE (scipy.linalg.solve_discrete_are): predicted P- = [[{pinf[0, 0]:.3f}, {pinf[0, 1]:.3f}], [{pinf[1, 0]:.3f}, {pinf[1, 1]:.3f}]]")
print(f"gains alpha = K1 = {alpha:.4f}, beta = T K2 = {beta:.4f}")
print(f"filtered sd {math.sqrt(pupd[0, 0]):.2f} m, {math.sqrt(pupd[1, 1]):.3f} m/s; predicted sd {math.sqrt(pinf[0, 0]):.2f} m; "
      f"innovation sd sqrt(S) = {math.sqrt(pinf[0, 0] + sr**2):.2f} m")
print(f"alpha sigma_r^2 = {alpha * sr**2:.4f} m^2 = filtered position variance {pupd[0, 0]:.4f} m^2")
print(f"iterating the Riccati map 5000 times from P = 0: alpha = {Pi[0, 0] / sr**2:.4f}")
CHECK_CLOSE(Pi[0, 0], pupd[0, 0], 1e-9, "DARE = fixed point of the iterated Riccati map")
CHECK_CLOSE(pupd[0, 0], alpha * sr**2, 1e-9, "steady filtered position variance = alpha sigma_r^2")
print(f"track worth (50/{math.sqrt(pupd[0, 0]):.2f})^2 = 1/alpha = {1 / alpha:.2f} independent measurements")
CHECK_CLOSE(sr**2 / pupd[0, 0], 1 / alpha, 1e-9, "(sigma_r/sd)^2 = 1/alpha")

# =============================================================================
# 12.3 Is the filter honest?
# =============================================================================

example("12.15", "NEES and NIS on the aircraft run")
e100 = xs_true[-1] - xh[-1]
nees100 = float(e100 @ np.linalg.solve(ph[-1], e100))
lo1, hi1 = (v / K for v in statkit.chi2_band(K, 1))
print(f"scan 100: error ({e100[0]:.1f} m, {e100[1]:.2f} m/s); NEES = e^T P^-1 e = {nees100:.3f} "
      f"(chi2(2): P(NEES > this) = {stats.chi2.sf(nees100, 2):.3f})")
print(f"NIS: first five {', '.join(f'{v:.3f}' for v in nis[:5])}")
print(f"time-averaged NIS over 100 scans {nis.mean():.4f}; 95 % band [{lo1:.3f}, {hi1:.3f}]: "
      f"{'pass' if lo1 <= nis.mean() <= hi1 else 'FAIL'}")
nees_all = np.array([(xs_true[i] - xh[i]) @ np.linalg.solve(ph[i], xs_true[i] - xh[i]) for i in range(K)])
print(f"time-averaged NEES over 100 scans {nees_all.mean():.3f} (the truth is known only in simulation)")
CHECK(lo1 <= nis.mean() <= hi1, "the matched filter passes its single-run NIS test")
nu_chk = zs[0] - (F @ m0)[0]
CHECK_CLOSE(nis[0], nu_chk**2 / (pm11 + sr**2), 1e-12, "NIS_1 = nu_1^2/S_1 by hand")

example("12.16", "Acceptance bands")
lo2, hi2 = statkit.chi2_band(2, 500)
l1n, h1n = statkit.chi2_band(2, 1)
print("  statistic                              95 % band            normal approximation")
for name, (lo, hi), dof, runs in (("one NEES (2 dof)", (l1n, h1n), 2, 1),
                                   ("500-run average NEES (2 dof)", (lo2, hi2), 2, 500),
                                   ("100-scan average NIS (1 dof)", (lo1, hi1), 1, 100)):
    half = 1.96 * math.sqrt(2 * dof / runs)
    print(f"  {name:36s}  [{lo:6.3f}, {hi:6.3f}]     [{dof - half:6.3f}, {dof + half:6.3f}]")
CHECK_CLOSE(lo2, stats.chi2.ppf(0.025, 1000) / 500, 1e-12, "band = chi2(1000) quantiles / 500")
CHECK_CLOSE(lo2, 1.829, 5e-4, "NEES band lower edge 1.829")
CHECK_CLOSE(hi2, 2.179, 5e-4, "NEES band upper edge 2.179")
CHECK_CLOSE(lo1, 0.742, 5e-4, "NIS band lower edge 0.742")
CHECK_CLOSE(hi1, 1.296, 5e-4, "NIS band upper edge 1.296")
CHECK_CLOSE(h1n, -2 * math.log(0.025), 1e-12, "chi2(2) upper quantile = -2 ln(0.025)")

example("12.17", "Claimed and true accuracy of three filters")


def claimed_and_true(qf):
    """Filter covariance P_f (filter's Q) and true error covariance (true Q, the filter's gains)."""
    _, _, Qf, _ = statkit.cv_model(T, qf, sr)
    Pf, Pt = P0.copy(), P0.copy()
    for _ in range(K):
        Pf, Pt = F @ Pf @ F.T + Qf, F @ Pt @ F.T + Q
        Kf = Pf[:, :1] / (Pf[0, 0] + sr**2)
        ikh_ = np.eye(2) - Kf @ H
        Pf = ikh_ @ Pf @ ikh_.T + sr**2 * Kf @ Kf.T
        Pt = ikh_ @ Pt @ ikh_.T + sr**2 * Kf @ Kf.T
    return Pf, Pt


print("truth q = 1; Joseph recursion with each filter's gains and the true Q, 100 scans")
print("  filter q   claimed sd(pos)   true sd(pos)   claimed sd(vel)   true sd(vel)   tr(P_f^-1 P_true)")
expect = {}
for qf in (1.0, 0.01, 100.0):
    Pf, Pt = claimed_and_true(qf)
    expect[qf] = float(np.trace(np.linalg.solve(Pf, Pt)))
    print(f"  {qf:8.2f}   {math.sqrt(Pf[0, 0]):12.2f} m   {math.sqrt(Pt[0, 0]):10.2f} m   {math.sqrt(Pf[1, 1]):11.3f} m/s"
          f"   {math.sqrt(Pt[1, 1]):9.3f} m/s   {expect[qf]:12.3f}")
CHECK_CLOSE(expect[1.0], 2.0, 1e-9, "matched filter: tr(P^-1 P) = 2")
Pf01, Pt01 = claimed_and_true(0.01)
CHECK(math.sqrt(Pt01[0, 0]) > 4.5 * math.sqrt(Pf01[0, 0]), "overconfident filter: true sd more than 4.5 x claimed")
CHECK(math.sqrt(claimed_and_true(100.0)[1][0, 0]) > math.sqrt(pupd[0, 0]), "any mistuned filter is less accurate than the matched one")

example("12.18", "Five hundred runs of three filters")
M = 500


def monte_carlo(qf, seed):
    """M runs at once: NEES at scan 100 and each run's time-averaged NIS (the same
    Joseph recursion as KalmanFilter1D, vectorized over runs)."""
    _, _, Qf, _ = statkit.cv_model(T, qf, sr)
    gg = np.random.default_rng(seed)
    xt = np.tile(x_true, (M, 1))
    xe = xt + gg.standard_normal((M, 2)) @ np.linalg.cholesky(P0).T
    x0_run0 = xe[0].copy()
    Pf = P0.copy()
    nis_sum, z0 = np.zeros(M), []
    for _ in range(K):
        xt = xt @ F.T + gg.standard_normal((M, 2)) @ lq.T
        z = xt[:, 0] + sr * gg.standard_normal(M)
        z0.append(z[0])
        xe, Pf = xe @ F.T, F @ Pf @ F.T + Qf
        S = Pf[0, 0] + sr**2
        Kv = Pf[:, 0] / S
        nu = z - xe[:, 0]
        nis_sum += nu**2 / S
        xe = xe + np.outer(nu, Kv)
        ikh_ = np.eye(2) - np.outer(Kv, [1.0, 0.0])
        Pf = ikh_ @ Pf @ ikh_.T + sr**2 * np.outer(Kv, Kv)
    e = xt - xe
    nees_ = np.einsum("ri,ij,rj->r", e, np.linalg.inv(Pf), e)
    one = statkit.KalmanFilter1D(F, H, Qf, R, x0_run0, P0).fit(np.array(z0))[0][-1]
    return nees_, nis_sum / K, float(np.max(np.abs(one - xe[0])))


print(f"{M} runs per filter; truth q = 1; 95 % band for the run-averaged NEES [{lo2:.3f}, {hi2:.3f}], "
      f"for one run's NIS [{lo1:.3f}, {hi1:.3f}]")
print("  filter q  seed   mean NEES  expected  verdict   NIS rejected   mean NIS")
mc = {}
for qf, seed in ((1.0, 1202), (0.01, 1203), (100.0, 1204)):
    nees_, nisr, dev = monte_carlo(qf, seed)
    rej = float(np.mean((nisr < lo1) | (nisr > hi1)))
    verdict = "pass" if lo2 <= nees_.mean() <= hi2 else "FAIL"
    mc[qf] = (nees_, nisr, rej, verdict)
    print(f"  {qf:8.2f}  {seed}  {nees_.mean():9.3f}  {expect[qf]:8.3f}   {verdict:7s}  {rej:11.3f}   {nisr.mean():8.4f}")
    CHECK(dev < 1e-6, f"q_f = {qf}: vectorized run 0 = KalmanFilter1D on the same data")
    se = float(nees_.std(ddof=1) / math.sqrt(M))
    CHECK_CLOSE(nees_.mean(), expect[qf], 3 * se, f"q_f = {qf}: mean NEES vs tr(P_f^-1 P_true) (3 s.e.)")
CHECK(mc[1.0][3] == "pass" and mc[0.01][3] == "FAIL" and mc[100.0][3] == "FAIL", "only the matched filter passes")
CHECK_CLOSE(mc[1.0][2], 0.05, mc_tol(0.05, M), "matched filter: NIS rejects 5 % (3 binomial s.e.)")

example("12.19", "The exact law of the time-averaged NIS")


def nis_law(qf):
    """Covariance C of the normalized innovations u_k = nu_k/sqrt(S_f,k) of a filter with
    process noise qf on truth q, as a linear map of all the noises (e_0, w_1..w_K, v_1..v_K)."""
    _, _, Qf, _ = statkit.cv_model(T, qf, sr)
    nn = 2 + 3 * K
    D = np.zeros(nn)
    D[0:2] = np.diag(P0)                                       # P0 is diagonal
    A = np.zeros((2, nn))
    A[0, 0] = A[1, 1] = 1.0                                     # e_0 = x_0 - m_0
    Pf = P0.copy()
    rows_u = []
    lw = np.linalg.cholesky(Q)
    for k in range(K):
        iw, iv = 2 + 2 * k, 2 + 2 * K + k
        D[iw:iw + 2] = 1.0
        D[iv] = sr**2
        A = F @ A
        A[:, iw:iw + 2] += lw                                     # w_k = L xi, xi ~ N(0, 1)
        Pf = F @ Pf @ F.T + Qf
        S = Pf[0, 0] + sr**2
        nu_row = A[0].copy()
        nu_row[iv] += 1.0
        rows_u.append(nu_row / math.sqrt(S))
        Kv = Pf[:, :1] / S
        A = A - Kv @ nu_row[None, :]                              # e = e^- - K nu
        ikh_ = np.eye(2) - Kv @ H
        Pf = ikh_ @ Pf @ ikh_.T + sr**2 * Kv @ Kv.T
    U = np.array(rows_u)
    return (U * D) @ U.T


def gil_pelaez_sf(lam, x):
    """P(sum lam_j chi2_1 > x) by inverting the characteristic function."""
    def integrand(t):
        phi = np.exp(-0.5 * np.sum(np.log(1 - 2j * lam * t)))
        return float(np.imag(np.exp(-1j * t * x) * phi) / t)
    val, _ = integrate.quad(integrand, 0, np.inf, limit=2000)
    return 0.5 + val / math.pi


print("u = nu/sqrt(S_f) is Gaussian with covariance C; K NIS-bar = u^T u = sum of lambda_j chi2(1)")
print("  filter q   E[NIS-bar]   sd[NIS-bar]   P(outside band) exact   Monte Carlo (500 runs)")
for qf in (1.0, 0.01, 100.0):
    C = nis_law(qf)
    lam = np.linalg.eigvalsh(C)
    mean_ = float(np.trace(C) / K)
    sd_ = math.sqrt(2 * float(np.sum(C * C))) / K
    p_out = gil_pelaez_sf(lam, K * hi1) + 1 - gil_pelaez_sf(lam, K * lo1)
    print(f"  {qf:8.2f}   {mean_:10.4f}   {sd_:11.4f}   {p_out:21.3f}   {mc[qf][2]:10.3f}")
    CHECK_CLOSE(mc[qf][1].mean(), mean_, 3 * mc[qf][1].std(ddof=1) / math.sqrt(M), f"q_f = {qf}: mean NIS vs exact (3 s.e.)")
    CHECK_CLOSE(mc[qf][2], p_out, mc_tol(p_out, M), f"q_f = {qf}: rejection rate vs exact (3 binomial s.e.)")
    if qf == 1.0:
        CHECK(np.allclose(C, np.eye(K), atol=1e-9), "matched filter: innovations white with unit variance")
        CHECK_CLOSE(p_out, 0.05, 1e-6, "matched filter: exact rejection 0.05")
# =============================================================================
# 12.4 Sequential tests
# =============================================================================

example("12.20", "The qubit SPRT and its random walk")
sp = statkit.SPRT(0.5, 0.75, 0.01, 0.01)
print(f"H0: p = 0.5 (failed preparation), H1: p = 0.75 (prepared state), nominal alpha = beta = 0.01")
print(f"steps: up +{sp.up:.4f} = ln 1.5, down {sp.down:.4f} = ln 0.5; thresholds b = {sp.lower:.4f}, a = {sp.upper:.4f} (ln 99 = {math.log(99):.4f})")
print(f"12 ups: S = {sp.statistic([1] * 12):.4f}, run -> {sp.run([1] * 12)}; 11 ups: S = {sp.statistic([1] * 11):.4f}, run -> {sp.run([1] * 11)}")
print(f"7 downs: S = {sp.statistic([0] * 7):.4f}, run -> {sp.run([0] * 7)}")
dec_q, n_q = sp.run(stream)
path = np.cumsum(np.where(stream[:n_q], sp.up, sp.down))
print(f"seed-1206 stream: decision {'H1' if dec_q == 1 else 'H0'} after {n_q} shots ({int(stream[:n_q].sum())} ups); "
      f"S at shots 10, 30, 50, {n_q}: {path[9]:.3f}, {path[29]:.3f}, {path[49]:.3f}, {path[-1]:.3f}")
CHECK_CLOSE(sp.upper, math.log(99), 1e-12, "a = ln((1 - beta)/alpha) = ln 99")
CHECK(sp.run([1] * 12) == (1, 12) and sp.run([1] * 11) == (None, 11), "12 ups cross a, 11 do not")
CHECK(sp.run([0] * 7) == (0, 7), "7 downs cross b")
CHECK(dec_q == 1 and n_q == 55, "seed 1206: H1 after 55 shots")
CHECK(path[-1] >= sp.upper and np.all((path[:-1] < sp.upper) & (path[:-1] > sp.lower)), "first exit at the last shot")


def absorbed(p, nmax=3000):
    """Own propagation of the up-count: P(accept H1), E[S_N], E[exp(S_N)], E[S_N | H1], E[S_N | H0]."""
    prob = np.array([1.0])
    tot = {"h1": 0.0, "s": 0.0, "es": 0.0, "s1": 0.0, "s0": 0.0, "p0": 0.0}
    for n in range(1, nmax + 1):
        new = np.zeros(n + 1)
        new[:-1] += prob * (1 - p)
        new[1:] += prob * p
        s = np.arange(n + 1) * math.log(1.5) + (n - np.arange(n + 1)) * math.log(0.5)
        hi, lo = s >= math.log(99), s <= -math.log(99)
        tot["h1"] += new[hi].sum()
        tot["p0"] += new[lo].sum()
        tot["s"] += np.sum(new[hi | lo] * s[hi | lo])
        tot["es"] += np.sum(new[hi | lo] * np.exp(np.minimum(s[hi | lo], 700.0)))   # unreachable states carry 0
        tot["s1"] += np.sum(new[hi] * s[hi])
        tot["s0"] += np.sum(new[lo] * s[lo])
        new[hi | lo] = 0.0
        prob = new
    return tot


example("12.21", "Exact error rates")
pa0, en0, left0 = sp.exact(0.5)
pa1, en1, left1 = sp.exact(0.75)
ab0, ab1 = absorbed(0.5), absorbed(0.75)
alpha_p, beta_p = pa0, 1 - pa1
print(f"exact (SPRT.exact, nmax = 3000): alpha' = P0(accept H1) = {alpha_p:.5f}, beta' = P1(accept H0) = {beta_p:.5f}")
print(f"undecided after 3000 shots: {'below 1e-15' if max(left0, left1) < 1e-15 else 'ABOVE 1e-15'}")
print(f"Wald's bounds: alpha/(1 - beta) = {0.01 / 0.99:.5f}, alpha + beta = 0.02; alpha' + beta' = {alpha_p + beta_p:.5f}")
print(f"overshoot: E[S_N | accept H1] = {ab1['s1'] / pa1:.4f} under H1 (a = {sp.upper:.4f}), "
      f"E[S_N | accept H0] = {ab0['s0'] / ab0['p0']:.4f} under H0 (b = {sp.lower:.4f})")
print(f"martingale check: E0[exp(S_N)] = {ab0['es']:.10f}")
CHECK_CLOSE(alpha_p, 0.00821, 5e-6, "alpha' = 0.00821")
CHECK_CLOSE(beta_p, 0.00767, 5e-6, "beta' = 0.00767")
CHECK(alpha_p <= 0.01 / 0.99 and alpha_p + beta_p <= 0.02, "Wald's inequalities")
CHECK(alpha_p < 0.01 and beta_p < 0.01, "both below nominal (overshoot)")
CHECK(left0 < 1e-15 and left1 < 1e-15, "truncation leaves < 1e-15")
CHECK_CLOSE(ab0["h1"], alpha_p, 1e-12, "own propagation reproduces alpha'")
CHECK_CLOSE(ab0["es"], 1.0, 1e-10, "likelihood ratio is a mean-one martingale under H0")
CHECK_CLOSE(math.exp(ab1["s1"] / pa1 - sp.upper), 1.23, 0.005, "mean overshoot = a likelihood ratio 23 % above e^a")

example("12.22", "Expected sample sizes, exact and Wald")
ez0 = 0.5 * sp.up + 0.5 * sp.down
ez1 = 0.75 * sp.up + 0.25 * sp.down
pam, enm, _ = sp.exact(0.625)
print(f"E0[z] = {ez0:.4f} (= -KL(f0||f1)), E1[z] = {ez1:.4f} (= KL(f1||f0))")
print(f"E0[N] = {en0:.2f} exact, {sp.wald_asn(0.5):.2f} Wald; E1[N] = {en1:.2f} exact, {sp.wald_asn(0.75):.2f} Wald")
print(f"Wald's identity E[S_N] = E[N] E[z]: H0 {ab0['s']:.4f} = {en0 * ez0:.4f}; H1 {ab1['s']:.4f} = {en1 * ez1:.4f}")
print(f"E[N] at p = 0.625: {enm:.2f}")
CHECK_CLOSE(ab0["s"], en0 * ez0, 1e-9, "Wald's identity under H0")
CHECK_CLOSE(ab1["s"], en1 * ez1, 1e-9, "Wald's identity under H1")
CHECK_CLOSE(sp.wald_asn(0.5), ((1 - 0.01) * sp.lower + 0.01 * sp.upper) / ez0, 1e-12, "Wald E0[N] formula")
CHECK(en0 > sp.wald_asn(0.5) and en1 > sp.wald_asn(0.75), "Wald's approximation underestimates")
CHECK(enm > max(en0, en1), "E[N] is largest between the hypotheses")

example("12.23", "The best fixed-sample test")


def fixed_test(n):
    """Smallest critical count c with P0(k >= c) <= 0.01, and its (alpha, beta), or None."""
    c = int(stats.binom.isf(0.01, n, 0.5)) + 1                    # P0(k >= c) <= 0.01
    while stats.binom.sf(c - 2, n, 0.5) <= 0.01:
        c -= 1
    return c, float(stats.binom.sf(c - 1, n, 0.5)), float(stats.binom.cdf(c - 1, n, 0.75))


print("reject H0 when the up-count k >= c, with P0(k >= c) <= 0.01; need P1(k < c) <= 0.01")
print("    n    c    alpha     beta")
for n in (40, 60, 70, 78, 79, 80):
    c, al, be = fixed_test(n)
    print(f"  {n:3d}  {c:3d}  {al:.5f}  {be:.5f}")
nfix = next(n for n in range(10, 400) if fixed_test(n)[2] <= 0.01)
z_n = (stats.norm.isf(0.01) + stats.norm.isf(0.01) * math.sqrt(0.75 * 0.25) / 0.5) ** 2 * 0.25 / 0.25**2
print(f"smallest n: {nfix}; normal approximation (z_a sqrt(p0 q0) + z_b sqrt(p1 q1))^2/(p1 - p0)^2 = {z_n:.1f}")
print(f"SPRT: E0[N]/n = {en0 / nfix:.3f}, E1[N]/n = {en1 / nfix:.3f}")
CHECK(nfix == 80, "smallest fixed n = 80")
CHECK(abs(z_n - nfix) < 5, "normal approximation within 5 shots")
CHECK(max(en0, en1) < nfix / 2, "SPRT needs less than half the fixed n on average")

example("12.24", "Ten thousand SPRT runs per hypothesis")
reps, nmax = 10000, 400
g = np.random.default_rng(1205)
for p_true, en_ex, pa_ex in ((0.75, en1, pa1), (0.5, en0, pa0)):
    xx = g.random((reps, nmax)) < p_true
    kk = np.cumsum(xx, axis=1)
    nn_ = np.arange(1, nmax + 1)
    s = kk * sp.up + (nn_ - kk) * sp.down
    cross = (s >= sp.upper) | (s <= sp.lower)
    first = np.argmax(cross, axis=1)
    dec = s[np.arange(reps), first] >= sp.upper
    nst = first + 1
    se_n = nst.std(ddof=1) / math.sqrt(reps)
    print(f"p = {p_true}: mean N = {nst.mean():.2f} +- {se_n:.2f} (exact {en_ex:.2f}), median {int(np.median(nst))}, "
          f"90th percentile {int(np.percentile(nst, 90))}, max {nst.max()}; P(accept H1) = {dec.mean():.4f} (exact {pa_ex:.4f})")
    CHECK(bool(np.all(cross.any(axis=1))), f"p = {p_true}: every run stopped within {nmax}")
    CHECK_CLOSE(nst.mean(), en_ex, 3 * se_n, f"p = {p_true}: mean N vs exact (3 s.e.)")
    CHECK_CLOSE(dec.mean(), pa_ex, mc_tol(pa_ex, reps), f"p = {p_true}: P(accept H1) vs exact (3 s.e.)")
    if p_true == 0.75:
        frac_long = float(np.mean(nst > nfix))
print(f"fraction of runs at p = 0.75 that need more than {nfix} shots: {frac_long:.4f}")


def wald_oc(p, sprt):
    """Wald's approximate P(accept H1) and E[N] at p (overshoot neglected)."""
    ez = p * sprt.up + (1 - p) * sprt.down
    if abs(ez) < 1e-12:
        return 0.5, -sprt.lower * sprt.upper / (p * sprt.up**2 + (1 - p) * sprt.down**2)
    # h != 0 with E[exp(h z)] = p (p1/p0)^h + (1 - p)((1 - p1)/(1 - p0))^h = 1
    from scipy.optimize import brentq
    f = lambda h: p * math.exp(h * sprt.up) + (1 - p) * math.exp(h * sprt.down) - 1
    h = brentq(f, 1e-9, 50) if ez < 0 else brentq(f, -50, -1e-9)
    A, B = math.exp(sprt.upper), math.exp(sprt.lower)
    l_h0 = (A**h - 1) / (A**h - B**h)
    return 1 - l_h0, ((1 - l_h0) * sprt.upper + l_h0 * sprt.lower) / ez


example("12.25", "Between the hypotheses")
p_star = math.log(2) / math.log(3)
print(f"E[z] = 0 at p* = ln 2/ln 3 = {p_star:.4f}")
print("     p     P(accept H1)   Wald      E[N]     Wald")
tab = []
for p in (0.40, 0.50, 0.55, 0.60, 0.625, p_star, 0.65, 0.70, 0.75, 0.80):
    ph1, enx, _ = sp.exact(p)
    wo, wn = wald_oc(p, sp)
    tab.append((p, ph1, enx))
    print(f"  {p:.4f}   {ph1:10.4f}   {wo:7.4f}   {enx:7.2f}   {wn:6.2f}")
    CHECK(abs(ph1 - wo) < 0.015, f"p = {p:.4f}: exact OC within 0.015 of Wald's")
    CHECK(0.04 < 1 - wn / enx < 0.10, f"p = {p:.4f}: Wald's E[N] low by 4 to 10 %")
imax = int(np.argmax([t[2] for t in tab]))
CHECK(abs(tab[imax][0] - p_star) < 0.03, "E[N] peaks near p*")
CHECK_CLOSE([t for t in tab if t[0] == 0.625][0][2], 82.60, 0.005, "E[N] at 0.625 = 82.60")

example("12.26", "A 1 % test checked after every shot")
zc = stats.norm.isf(0.01)
print(f"one-sided z test, z = (k - n/2)/sqrt(n/4) > {zc:.4f}, fair-coin shots (H0 true)")
print("  checked after every shot up to   P(false alarm), exact   ratio to 0.01")
sizes = {}
for nlim in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 10000):
    sizes[nlim] = statkit.repeated_test_size(nlim, zc)
    print(f"  {nlim:28d}   {sizes[nlim]:20.4f}   {sizes[nlim] / 0.01:12.1f}")
xs_ = np.random.default_rng(1207).random((4000, 1000)) < 0.5
nn_ = np.arange(1, 1001)
zz = (np.cumsum(xs_, axis=1) - nn_ / 2) / np.sqrt(nn_ / 4)
mc_hit = float(np.mean((zz > zc).any(axis=1)))
print(f"Monte Carlo, 4000 runs of 1000 shots (seed 1207): {mc_hit:.4f}")
first_n = next(n for n in range(1, 100) if stats.binom.sf(math.floor(n / 2 + zc * math.sqrt(n / 4)), n, 0.5) > 0)
print(f"single test at one fixed n = 1000: {stats.binom.sf(math.floor(500 + zc * math.sqrt(250)), 1000, 0.5):.4f}; "
      f"first n at which rejection is possible: {first_n}")
CHECK_CLOSE(mc_hit, sizes[1000], mc_tol(sizes[1000], 4000), "Monte Carlo vs exact at 1000 (3 s.e.)")
CHECK_CLOSE(sizes[100], 0.0796, 5e-5, "P(100) = 0.0796")
CHECK_CLOSE(sizes[1000], 0.1339, 5e-5, "P(1000) = 0.1339")
CHECK(all(sizes[a] <= sizes[b] for a, b in zip(list(sizes)[:-1], list(sizes)[1:])), "nondecreasing with the horizon")
CHECK(first_n == 6 and sizes[5] == 0.0, "no rejection is possible before shot 6")

example("12.27", "The iterated logarithm and the SPRT's protection")
print("LIL envelope sqrt(2 ln ln n) against the fixed critical value 2.3263:")
for n in (10**3, 10**6, 10**9, 10**12):
    print(f"  n = 10^{int(round(math.log10(n))):2d}: sqrt(2 ln ln n) = {math.sqrt(2 * math.log(math.log(n))):.4f}")
n_cross = math.exp(math.exp(zc * zc / 2))
print(f"the envelope passes {zc:.4f} at n = exp(exp(z^2/2)) = {n_cross:.3e}")
# Ville: under H0, P(sup_n exp(S_n) >= A) <= 1/A; for the SPRT's upper barrier alone, A = 99
sup_hit = ab0["h1"]
print(f"SPRT under H0: P(accept H1) = {sup_hit:.5f} <= 1/99 = {1 / 99:.5f} for any amount of monitoring")
CHECK(math.sqrt(2 * math.log(math.log(1e6))) < zc < math.sqrt(2 * math.log(math.log(1e9))),
      "the LIL envelope passes z_c between 10^6 and 10^9")
CHECK_CLOSE(math.log(math.log(n_cross)), zc * zc / 2, 1e-12, "crossing point")
CHECK(sup_hit <= 1 / 99, "Ville's inequality bound")

# =============================================================================
# Exercise answers
# =============================================================================
print("\n--- Exercise answers")
# 12.1
p625 = float(stats.beta.sf(0.625, 40, 17))
print(f"12.1  Beta(40, 17) after 55 shots: P(p_z > 0.625) = {p625:.4f}")
CHECK_CLOSE(float(statkit.Beta(40, 17).sf(0.625)), p625, 1e-10, "Ex 12.1 Beta sf")
# 12.2
print(f"12.2  random walk q = 4, r = 25: predicted {p_ss:.4f}, filtered {p_ss * rg / (p_ss + rg):.4f}")
CHECK_CLOSE(p_ss**2 - qg * p_ss - qg * rg, 0.0, 1e-9, "Ex 12.2 quadratic")
# 12.3
pp = 1 / (1 / 500.0**2 + 1 / 50.0**2)
kf10 = statkit.KalmanFilter1D([[1.0]], [[1.0]], [[0.0]], [[2500.0]], [0.0], [[500.0**2]])
for _ in range(10):
    kf10.update(0.0)
print(f"12.3  posterior sd {math.sqrt(pp):.3f} m; ten measurements: {math.sqrt(kf10.P[0, 0]):.3f} m (50/sqrt(10) = {50 / math.sqrt(10):.3f})")
CHECK_CLOSE(math.sqrt(pp), 49.752, 5e-4, "Ex 12.3 one measurement")
CHECK_CLOSE(kf10.P[0, 0], 1 / (1 / 500.0**2 + 10 / 50.0**2), 1e-9, "Ex 12.3 precisions add")
# 12.5
print(f"12.5  E|r_LI|^2 = 1 + 2/300 = {1 + 2 / 300:.6f}")
CHECK_CLOSE(e_r2, 1 + 2 / 300, 1e-12, "Ex 12.5")
# 12.6
th, phq = math.pi / 3, math.pi / 4
px = (1 + math.sin(th) * math.cos(phq)) / 2
py = (1 + math.sin(th) * math.sin(phq)) / 2
ix = bern_info(-math.sin(th) * math.sin(phq) / 2, px)
iy = bern_info(math.sin(th) * math.cos(phq) / 2, py)
print(f"12.6  phi = pi/4: information about phi per x shot {ix:.4f}, per y shot {iy:.4f}, per x-y pair {ix + iy:.4f}")
CHECK_CLOSE(ix, 0.6, 1e-12, "Ex 12.6 x shot")
CHECK_CLOSE(ix + iy, 1.2, 1e-12, "Ex 12.6 pair")
# 12.7
Fq, _, Qq, _ = statkit.cv_model(1.0, 1.0, 50.0)
Pq = np.zeros((2, 2))
for _ in range(100):
    Pq = Fq @ Pq @ Fq.T + Qq
print(f"12.7  q = 1, t = 100 s: position sd {math.sqrt(Pq[0, 0]):.1f} m, velocity sd {math.sqrt(Pq[1, 1]):.1f} m/s; "
      f"one scan {math.sqrt(Qq[0, 0]):.2f} m")
CHECK_CLOSE(Pq[0, 0], 100**3 / 3, 1e-9, "Ex 12.7 Q accumulates to q t^3/3")
CHECK(math.sqrt(Pq[0, 0]) > 10 * sr, "Ex 12.7 more than ten measurement errors")
# 12.8
F12, H12, Q12, R12 = statkit.cv_model(1.0, 1.0, 10.0)
_, k12, _ = steady(F12, H12, Q12, R12)
print(f"12.8  continuous q = 1, sigma_r = 10 m: alpha = {k12[0, 0]:.4f}, beta = {k12[1, 0]:.4f} (discrete, Kalata: 0.36, 0.08)")
print(f"      shift of alpha between the models: {k12[0, 0] - 0.36:.4f} (Example 12.10: {rows[0][0] - rows[1][0]:.5f})")
CHECK_CLOSE(k12[0, 0] - 0.36, 0.0006, 0.00005, "Ex 12.8 shift 0.0006")
CHECK_CLOSE(rows[0][0] - rows[1][0], 0.00007, 0.000005, "Ex 12.8 shift 0.00007 in Example 12.10")
# 12.9
print(f"12.9  K = 100: K^3/3 = {100**3 / 3:.2e}; K = 10^4: {1e12 / 3:.2e}")
# 12.10
i50 = 49
cx50 = np.array([(fp[i50 - i] @ covs[i])[:, 0] if i <= i50 else (covs[i50] @ fp[i - i50].T)[:, 0] for i in range(K)]).T
g50 = np.linalg.solve(czz, cx50.T).T
ps50 = covs[i50] - g50 @ cx50.T
print(f"12.10 scan 50: filtered position sd {math.sqrt(ph[i50, 0, 0]):.2f} m, smoothed (all 100 scans) {math.sqrt(ps50[0, 0]):.2f} m; "
      f"two independent: {math.sqrt(ph[i50, 0, 0] / 2):.1f} m")
Prts = ph[-1].copy()                                             # second method: Rauch-Tung-Striebel backward pass
for k in range(K - 2, i50 - 1, -1):
    Pp = F @ ph[k] @ F.T + Q
    Cs = ph[k] @ F.T @ np.linalg.inv(Pp)
    Prts = ph[k] + Cs @ (Prts - Pp) @ Cs.T
CHECK_CLOSE(ps50[0, 0], Prts[0, 0], 1e-8, "Ex 12.10 batch smoothed variance = RTS smoother")
CHECK(ps50[0, 0] < ph[i50, 0, 0] / 2, "Ex 12.10 smoothing beats two independent estimates")
pinf12 = steady(F, H, Q, R)[0]
base12 = 1 / math.sqrt(1 / ph[i50, 0, 0] + 1 / pinf12[0, 0])
print(f"12.10 scalar baseline: filtered {math.sqrt(ph[i50, 0, 0]):.2f} m with the backward prediction {math.sqrt(pinf12[0, 0]):.2f} m: {base12:.1f} m")
CHECK_CLOSE(base12, 15.8, 0.05, "Ex 12.10 scalar baseline 15.8 m")
CHECK(ps50[0, 0] < base12**2, "Ex 12.10 smoothing beats the scalar baseline")
drift12 = math.sqrt(q / T) * T * T / 2
print(f"text: one scan's drift under the discrete model sigma_w T^2/2 = {drift12:.2f} m")
CHECK_CLOSE(drift12, 0.5, 1e-12, "Example 12.10 text: drift 0.5 m")
# 12.11
print(f"12.11 alpha sigma_r^2 = {alpha * sr**2:.2f} m^2")
# 12.12
_, k17, pu17 = steady(F, H, statkit.cv_model(T, 100.0, sr)[2], R)
print(f"12.12 q = 100: alpha = {k17[0, 0]:.4f}, beta = {k17[1, 0]:.4f}, filtered sd {math.sqrt(pu17[0, 0]):.2f} m")
CHECK_CLOSE(pu17[0, 0], k17[0, 0] * sr**2, 1e-9, "Ex 12.12 alpha sigma_r^2")
CHECK_CLOSE(math.sqrt(claimed_and_true(100.0)[1][0, 0]), 31.05, 0.005, "Ex 12.12 actual error 31.05 m")
# 12.13
print(f"12.13 NIS band [{lo1:.4f}, {hi1:.4f}]; normal [{1 - 1.96 * math.sqrt(0.02):.4f}, {1 + 1.96 * math.sqrt(0.02):.4f}]; "
      f"skewness sqrt(8/100) = {math.sqrt(0.08):.2f}")
CHECK_CLOSE(hi1, 1 + 1.96 * math.sqrt(0.02), 0.02, "Ex 12.13")
CHECK_CLOSE(float(stats.chi2.stats(100, moments="s")), math.sqrt(0.08), 1e-12, "Ex 12.13 chi2 skewness")
# 12.14
print(f"12.14 steady S = {pinf[0, 0] + sr**2:.1f} m^2, of which R = {sr**2:.0f}")
# 12.16
for qf, (m_, s_) in ((100.0, (0.8525, 0.1274)), (0.01, (1.5808, 0.6704))):
    pn = stats.norm.cdf((lo1 - m_) / s_) + stats.norm.sf((hi1 - m_) / s_)
    print(f"12.16 q_f = {qf:g}: normal approximation to P(outside band) = {pn:.3f}")
    if qf == 100.0:
        CHECK(abs(pn - 0.197) < 0.01, "Ex 12.16 normal approx good for q_f = 100")
    else:
        CHECK(pn - 0.592 > 0.1, "Ex 12.16 normal approx poor for q_f = 0.01")
CHECK_CLOSE((0.8525 - lo1) / 0.1274, 0.87, 0.005, "Section 12.3.2: mean NIS 0.87 sd above the lower edge")
# 12.17
sp3 = statkit.SPRT(0.5, 0.75, 0.001, 0.001)
print(f"12.17 alpha = beta = 0.001: a = ln 999 = {sp3.upper:.3f}; Wald E0[N] = {sp3.wald_asn(0.5):.2f}, E1[N] = {sp3.wald_asn(0.75):.2f}")
CHECK_CLOSE(sp3.wald_asn(0.5), (0.999 * math.log(0.001 / 0.999) + 0.001 * math.log(0.999 / 0.001)) / ez0, 1e-10, "Ex 12.17")
# 12.18
print(f"12.18 (1 - beta')/A = {(1 - beta_p) / 99:.6f}, alpha/(1 - beta) = {0.01 / 0.99:.6f}, alpha' = {alpha_p:.5f}; p* = {p_star:.4f}")
CHECK(alpha_p <= (1 - beta_p) / 99 < 0.01 / 0.99, "Ex 12.18 bound")
CHECK_CLOSE(p_star * sp.up + (1 - p_star) * sp.down, 0.0, 1e-15, "Ex 12.18 E[z] = 0 at p*")
# 12.19
e3 = [sp3.exact(p) for p in (0.5, 0.75)]
print(f"12.19 alpha = beta = 0.001 exact: alpha' = {e3[0][0]:.6f}, beta' = {1 - e3[1][0]:.6f}, "
      f"E0[N] = {e3[0][1]:.2f}, E1[N] = {e3[1][1]:.2f}")
CHECK(e3[0][1] > sp3.wald_asn(0.5) and e3[1][1] > sp3.wald_asn(0.75), "Ex 12.19 Wald underestimates")
CHECK_CLOSE(e3[0][1] - sp3.wald_asn(0.5), 2.1, 0.05, "Ex 12.19 excess 2.1 shots under H0")
CHECK_CLOSE(e3[1][1] - sp3.wald_asn(0.75), 1.5, 0.05, "Ex 12.19 excess 1.5 shots under H1")
# 12.20
_, _, left80 = sp.exact(0.625, nmax=80)
_, _, left80_1 = sp.exact(0.75, nmax=80)
print(f"12.20 P(N > 80): {left80:.4f} at p = 0.625, {left80_1:.4f} at p = 0.75")
CHECK_CLOSE(left80_1, frac_long, mc_tol(left80_1, reps), "Ex 12.20 vs the Monte Carlo of Example 12.24")
CHECK_CLOSE((frac_long - left80_1) / math.sqrt(left80_1 * (1 - left80_1) / reps), 1.4, 0.05, "Ex 12.20 1.4 standard errors")
# 12.21
print(f"12.21 checked up to 100 shots: {sizes[100]:.4f}")
# 12.22
zb = stats.norm.isf(0.01 / 100)
bonf = statkit.repeated_test_size(100, zb)
print(f"12.22 Bonferroni, each look at 0.0001 (z = {zb:.3f}), up to 100 looks: P(false alarm) = {bonf:.4f}")
CHECK(bonf < 0.01, "Ex 12.22 Bonferroni is conservative")


sys.exit(book_finish(12))
