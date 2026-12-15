"""Chapter 11 — Tracking: the book's self-checking example program.

Prints the output quoted in book/11-tracking.md and checks every number the
chapter states against an independent value: a hand computation, a closed
form, a second method or a Monte Carlo estimate with its standard error.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

from itertools import permutations
from scipy import linalg, optimize, stats

G0 = 9.80665  # m/s^2, standard gravity


def kalata_u(lam):
    """u = sqrt(1 - alpha), the smaller root of 2u^2 - (4 + Lambda)u + 2 = 0."""
    return ((4 + lam) - math.sqrt(lam * lam + 8 * lam)) / 4


def vrr_position(a, b):
    """Noise-only variance reduction of the filtered position (closed form)."""
    return (2 * a * a + 2 * b - 3 * a * b) / (a * (4 - 2 * a - b))


def vrr_velocity(a, b, t):
    """Noise-only variance reduction of the filtered velocity, in 1/s^2."""
    return 2 * b * b / (t * t * a * (4 - 2 * a - b))


def ab_matrices(a, b, t):
    """Closed-loop error matrix A = (I - KH)F and gain K of an alpha-beta filter."""
    f = np.array([[1.0, t], [0.0, 1.0]])
    k = np.array([[a], [b / t]])
    h = np.array([[1.0, 0.0]])
    return (np.eye(2) - k @ h) @ f, k


T, SW, SV = 1.0, 1.0, 10.0
F, H, Q, R = radar.cv_model(T, SW, SV)
LAM = radar.tracking_index(T, SW, SV)
K_SS, P_PRED, P_UPD = radar.steady_state_kalman(F, H, Q, R)
ALPHA, BETA = (float(v) for v in radar.kalata_gains(LAM))

# ---------------------------------------------------------------------------
example("11.1", "Scan geometry of a surveillance radar")
rpm, tau, bw_deg, rng_m, speed = 12.0, 1e-6, 1.4, 60e3, 250.0
t_scan = 60.0 / rpm
d_range = float(radar.pulse_range_resolution(tau))
d_cross = rng_m * math.radians(bw_deg)
move = speed * t_scan
print(f"antenna at {rpm:g} rpm: revisit time T = {t_scan:.1f} s")
print(f"range cell c tau/2 = {d_range:.1f} m (tau = 1 us)")
print(f"azimuth cell at 60 km: R theta_B = {d_cross:.0f} m (theta_B = {bw_deg} deg)")
print(f"a {speed:g} m/s airliner moves {move:.0f} m between looks "
      f"= {move / d_range:.1f} range cells or {move / d_cross:.2f} azimuth cells")
CHECK_CLOSE(t_scan, 5.0, 1e-12, "revisit time 60/12 s")
CHECK_CLOSE(d_range, 299792458.0 * 1e-6 / 2, 1e-9, "range cell c tau/2")
CHECK_CLOSE(d_cross, 60e3 * 1.4 * math.pi / 180, 1e-9, "azimuth cell R theta")
CHECK_CLOSE(move, 1250.0, 1e-12, "distance per scan")

# ---------------------------------------------------------------------------
example("11.2", "From range and azimuth errors to an x-y covariance")
sr, sth, rr, az = 15.0, 1e-3, 60e3, math.radians(30.0)
jac = np.array([[math.cos(az), -rr * math.sin(az)], [math.sin(az), rr * math.cos(az)]])
r_xy = jac @ np.diag([sr ** 2, sth ** 2]) @ jac.T
ev = np.linalg.eigvalsh(r_xy)
rho = r_xy[0, 1] / math.sqrt(r_xy[0, 0] * r_xy[1, 1])
print(f"sigma_r = {sr:g} m, sigma_theta = 1 mrad, R = 60 km, azimuth 30 deg")
print(f"R_xy = [[{r_xy[0, 0]:.2f}, {r_xy[0, 1]:.2f}], [{r_xy[1, 0]:.2f}, {r_xy[1, 1]:.2f}]] m^2")
print(f"principal std: {math.sqrt(ev[0]):.2f} m (range), {math.sqrt(ev[1]):.2f} m (cross-range); "
      f"correlation {rho:.4f}")
gen = np.random.default_rng(1102)
n_mc = 200000
rs = rr + sr * gen.standard_normal(n_mc)
ths = az + sth * gen.standard_normal(n_mc)
pts = np.column_stack([rs * np.cos(ths), rs * np.sin(ths)])
emp = np.cov(pts.T)
print(f"Monte Carlo ({n_mc} exact polar-to-Cartesian conversions): "
      f"var x {emp[0, 0]:.1f}, var y {emp[1, 1]:.1f}, cov {emp[0, 1]:.1f} m^2")
c, s_ = math.cos(az), math.sin(az)
CHECK_CLOSE(r_xy[0, 0], sr ** 2 * c * c + (rr * sth) ** 2 * s_ * s_, 1e-12, "R_xx by hand")
CHECK_CLOSE(r_xy[0, 1], (sr ** 2 - (rr * sth) ** 2) * c * s_, 1e-12, "R_xy by hand")
CHECK_CLOSE(ev[0], 225.0, 1e-9, "eigenvalue sigma_r^2")
CHECK_CLOSE(ev[1], 3600.0, 1e-9, "eigenvalue (R sigma_theta)^2")
CHECK_CLOSE(np.trace(r_xy), 3825.0, 1e-12, "trace invariant")
for (i, j) in ((0, 0), (1, 1), (0, 1)):
    se = math.sqrt((r_xy[i, i] * r_xy[j, j] + r_xy[i, j] ** 2) / n_mc)
    CHECK(abs(emp[i, j] - r_xy[i, j]) < 4 * se, "MC covariance (%d,%d) within 4 s.e.", i, j)

# ---------------------------------------------------------------------------
example("11.3", "The course's constant-velocity model")
print(f"cv_model(T = 1 s, sigma_w = 1 m/s^2, sigma_v = 10 m):")
print(f"  F = {F.tolist()},  H = {H.tolist()}")
print(f"  Q = {Q.tolist()} ,  R = {R.tolist()}")
f5, h5, q5, r5 = radar.cv_model(5.0, 1.0, 10.0)
print(f"cv_model(T = 5 s, ...): Q = {q5.tolist()}")
for tt, qq in ((1.0, Q), (5.0, q5)):
    want = np.array([[tt ** 4 / 4, tt ** 3 / 2], [tt ** 3 / 2, tt ** 2]])
    CHECK(np.allclose(qq, want, rtol=1e-14, atol=0), "Q = sigma_w^2 [[T^4/4, T^3/2], [T^3/2, T^2]] at T = %g", tt)
CHECK(abs(np.linalg.det(q5)) < 1e-9, "Q is singular (rank one)")
CHECK(np.allclose(np.linalg.matrix_power(F, 7), [[1, 7], [0, 1]]), "F^k = [[1, kT], [0, 1]]")
print(f"Q_11 at T = 5 s over Q_11 at T = 1 s: {q5[0, 0] / Q[0, 0]:.0f} (variance), {math.sqrt(q5[0, 0] / Q[0, 0]):.0f} (standard deviation)")
CHECK_CLOSE(q5[0, 0] / Q[0, 0], 625, 1e-9, "five times the interval: 625 times the position variance")
CHECK_CLOSE(math.sqrt(q5[0, 0] / Q[0, 0]), 25, 1e-9, "25 times the position standard deviation")

# ---------------------------------------------------------------------------
example("11.4", "How far a randomly accelerating target wanders")
gen = np.random.default_rng(1104)
runs, steps = 20000, 50
g_vec = np.array([T * T / 2, T])
xt = np.zeros((runs, 2))
for _ in range(steps):
    xt = xt @ F.T + np.outer(SW * gen.standard_normal(runs), g_vec)
var_v = np.var(xt[:, 1])
var_x = np.var(xt[:, 0])
k = steps
want_v = k * SW ** 2 * T ** 2
want_x = SW ** 2 * T ** 4 * (k ** 3 / 3 - k / 12)
print(f"{runs} seeded runs of {k} steps, T = 1 s, sigma_w = 1 m/s^2, starting from rest at 0:")
print(f"  velocity std {math.sqrt(var_v):6.2f} m/s  (theory sqrt(k) sigma_w T = {math.sqrt(want_v):.2f})")
print(f"  position std {math.sqrt(var_x):6.1f} m    (theory sigma_w T^2 sqrt(k^3/3 - k/12) = {math.sqrt(want_x):.1f})")
CHECK_CLOSE(var_v, want_v, 4 * math.sqrt(2 / runs), "velocity variance k sigma_w^2 T^2 (4 s.e.)")
CHECK_CLOSE(var_x, want_x, 4 * math.sqrt(2 / runs), "position variance (4 s.e.)")
CHECK_CLOSE(sum((m + 0.5) ** 2 for m in range(k)), k ** 3 / 3 - k / 12, 1e-12, "sum (m + 1/2)^2")

# ---------------------------------------------------------------------------
example("11.5", "Blending a forecast with a measurement")
xf, sf, zm, sm = 1000.0, 20.0, 1030.0, 10.0
x1, p1, nu1, s1, k1 = radar.kalman_update(np.array([xf]), np.array([[sf ** 2]]), np.array([zm]),
                                          np.array([[1.0]]), np.array([[sm ** 2]]))
print(f"forecast {xf:g} +- {sf:g} m, measurement {zm:g} +- {sm:g} m")
print(f"gain K = {k1[0, 0]:.3f}, innovation {nu1[0]:g} m, estimate {x1[0]:.1f} m, "
      f"std {math.sqrt(p1[0, 0]):.3f} m")
CHECK_CLOSE(k1[0, 0], 400 / 500, 1e-12, "K = sf^2/(sf^2 + sm^2)")
CHECK_CLOSE(x1[0], (xf / sf ** 2 + zm / sm ** 2) / (1 / sf ** 2 + 1 / sm ** 2), 1e-12, "inverse-variance mean")
CHECK_CLOSE(p1[0, 0], 1 / (1 / sf ** 2 + 1 / sm ** 2), 1e-12, "1/P = 1/sf^2 + 1/sm^2")
CHECK_CLOSE(math.sqrt(p1[0, 0]), math.sqrt(80.0), 1e-12, "std sqrt(80)")

# ---------------------------------------------------------------------------
example("11.6", "One predict-update cycle by hand")
x0 = np.array([1000.0, 50.0])
p0 = np.diag([100.0, 25.0])
xm, pm = radar.kalman_predict(x0, p0, F, Q)
z = np.array([1062.0])
xu, pu, nu, s, kk = radar.kalman_update(xm, pm, z, H, R)
print(f"x = [1000 m, 50 m/s], P = diag(100, 25), z = 1062 m")
print(f"predict: x- = [{xm[0]:.1f}, {xm[1]:.1f}], P- = [[{pm[0, 0]:.2f}, {pm[0, 1]:.2f}], "
      f"[{pm[1, 0]:.2f}, {pm[1, 1]:.2f}]]")
print(f"update:  nu = {nu[0]:.1f} m, S = {s[0, 0]:.2f} m^2, K = [{kk[0, 0]:.5f}, {kk[1, 0]:.5f} 1/s]")
print(f"         x = [{xu[0]:.4f} m, {xu[1]:.4f} m/s], P = [[{pu[0, 0]:.4f}, {pu[0, 1]:.4f}], "
      f"[{pu[1, 0]:.4f}, {pu[1, 1]:.4f}]]")
# by hand, scalar arithmetic
m11 = 100 + 25 + 0.25
m12 = 25 + 0.5
m22 = 25 + 1
sh = m11 + 100
ka, kb = m11 / sh, m12 / sh
CHECK_CLOSE(pm[0, 0], m11, 1e-12, "P-_11 = P11 + 2T P12 + T^2 P22 + T^4/4")
CHECK_CLOSE(pm[0, 1], m12, 1e-12, "P-_12")
CHECK_CLOSE(pm[1, 1], m22, 1e-12, "P-_22")
CHECK_CLOSE(s[0, 0], sh, 1e-12, "S = P-_11 + sigma_v^2")
CHECK_CLOSE(xu[0], 1050 + ka * 12, 1e-12, "x = x- + K1 nu")
CHECK_CLOSE(xu[1], 50 + kb * 12, 1e-12, "v = v- + K2 nu")
CHECK_CLOSE(pu[0, 0], (1 - ka) * m11, 1e-12, "P11 = (1 - K1) P-_11")
CHECK_CLOSE(pu[0, 1], (1 - ka) * m12, 1e-12, "P12 = (1 - K1) P-_12")
CHECK_CLOSE(pu[1, 1], m22 - kb * m12, 1e-12, "P22 = P-_22 - K2 P-_12")
CHECK_CLOSE(pu[0, 0], 100 * ka, 1e-12, "P11 = K1 sigma_v^2")

# ---------------------------------------------------------------------------
example("11.7", "The innovations of a correct and a wrong model")
def innovation_stats(sw_filter, seed, n=20000):
    g = np.random.default_rng(seed)
    f_, h_, q_, r_ = radar.cv_model(T, sw_filter, SV)
    _, pp, _ = radar.steady_state_kalman(f_, h_, q_, r_)
    xtrue = np.zeros(2)
    xe = np.zeros(2)
    pe = pp.copy()
    out = np.empty(n)
    for i in range(n):
        xtrue = F @ xtrue + g_vec * SW * g.standard_normal()
        zz = np.array([xtrue[0] + SV * g.standard_normal()])
        xe, pe = radar.kalman_predict(xe, pe, f_, q_)
        xe, pe, nn, ss, _ = radar.kalman_update(xe, pe, zz, h_, r_)
        out[i] = nn[0] / math.sqrt(ss[0, 0])
    out = out[200:]
    return np.var(out), np.corrcoef(out[:-1], out[1:])[0, 1], len(out)

v_ok, c_ok, n_ok = innovation_stats(1.0, 1107)
v_bad, c_bad, _ = innovation_stats(0.1, 1107)
print(f"truth sigma_w = 1 m/s^2; {n_ok} steady-state innovations, normalized by sqrt(S):")
print(f"  filter sigma_w = 1.0: variance {v_ok:.3f}, lag-1 correlation {c_ok:+.3f}")
print(f"  filter sigma_w = 0.1: variance {v_bad:.3f}, lag-1 correlation {c_bad:+.3f}")
CHECK(abs(v_ok - 1) < 4 * math.sqrt(2 / n_ok), "correct model: normalized innovation variance 1")
CHECK(abs(c_ok) < 4 / math.sqrt(n_ok), "correct model: innovations white")
CHECK(v_bad > 2 and c_bad > 0.3, "wrong model: innovations too large and correlated")

# ---------------------------------------------------------------------------
example("11.8", "The gain settles")
p = np.diag([1e6, 1e4])
gains = []
for step in range(1, 200):
    _, p, _, _, kg = radar.kalman_update(np.zeros(2), p, np.zeros(1), H, R)
    gains.append((kg[0, 0], T * kg[1, 0]))
    _, p = radar.kalman_predict(np.zeros(2), p, F, Q)
    if np.max(np.abs(p - P_PRED)) < 1e-9 * P_PRED[0, 0]:
        break
print("from P0 = diag(1e6, 1e4):  step   alpha_k    beta_k")
for kk_ in (1, 2, 3, 5, 10, 20, step):
    print(f"                          {kk_:4d}  {gains[kk_ - 1][0]:.6f}  {gains[kk_ - 1][1]:.6f}")
print(f"P- reaches the Riccati solution to 1e-9 in {step} steps")
CHECK(step == 51, "51 steps")
CHECK_CLOSE(gains[0][0], 1e6 / (1e6 + 100), 1e-12, "alpha_1 = P0_11/(P0_11 + sigma_v^2)")
CHECK_CLOSE(gains[-1][0], 0.36, 1e-9, "alpha_k -> 0.36")
CHECK_CLOSE(gains[-1][1], 0.08, 1e-9, "beta_k -> 0.08")

# ---------------------------------------------------------------------------
example("11.9", "The steady state in closed form")
a_, b_ = ALPHA, BETA
p_closed = SV ** 2 * np.array([[a_, b_ / T], [b_ / T, b_ * (a_ - b_ / 2) / ((1 - a_) * T * T)]])
s_ss = (H @ P_PRED @ H.T + R).item()
print(f"DARE (scipy):   P- = [[{P_PRED[0, 0]:.4f}, {P_PRED[0, 1]:.4f}], [{P_PRED[1, 0]:.4f}, {P_PRED[1, 1]:.4f}]]")
print(f"                P  = [[{P_UPD[0, 0]:.4f}, {P_UPD[0, 1]:.4f}], [{P_UPD[1, 0]:.4f}, {P_UPD[1, 1]:.4f}]]")
print(f"closed form:    P  = [[{p_closed[0, 0]:.4f}, {p_closed[0, 1]:.4f}], [{p_closed[1, 0]:.4f}, {p_closed[1, 1]:.4f}]]")
print(f"S = {s_ss:.4f} m^2 = sigma_v^2/(1 - alpha) = {SV ** 2 / (1 - a_):.4f}; "
      f"(alpha + beta/2)^2 = {(a_ + b_ / 2) ** 2:.4f} = 2 beta")
print(f"std: position {math.sqrt(P_UPD[0, 0]):.3f} m, velocity {math.sqrt(P_UPD[1, 1]):.3f} m/s, "
      f"innovation {math.sqrt(s_ss):.2f} m")
CHECK(np.allclose(P_UPD, p_closed, rtol=1e-9, atol=1e-9), "updated P matches closed form")
CHECK_CLOSE(P_PRED[0, 0], SV ** 2 * a_ / (1 - a_), 1e-9, "P-_11 = alpha sigma_v^2/(1 - alpha)")
CHECK_CLOSE(s_ss, 156.25, 1e-9, "S = 156.25")
CHECK_CLOSE((a_ + b_ / 2) ** 2, 2 * b_, 1e-12, "(alpha + beta/2)^2 = 2 beta")
CHECK_CLOSE(math.sqrt(P_UPD[0, 0]), 6.0, 1e-9, "position std 6 m")
CHECK_CLOSE(math.sqrt(P_UPD[1, 1]), 2.0, 1e-9, "velocity std 2 m/s")

# ---------------------------------------------------------------------------
example("11.10", "How fast the filter forgets")
p = np.diag([1e6, 1e4])
errs = []
for step_ in range(56):
    _, p, _, _, _ = radar.kalman_update(np.zeros(2), p, np.zeros(1), H, R)
    _, p = radar.kalman_predict(np.zeros(2), p, F, Q)
    errs.append(np.linalg.norm(p - P_PRED))
kfit = np.arange(10, 56)
rate = math.exp(np.polyfit(kfit, np.log(errs[10:56]), 1)[0])
a_cl, _ = ab_matrices(ALPHA, BETA, T)
poles = np.linalg.eigvals(a_cl)
pole = poles[np.argmax(poles.imag)]
roots = np.roots([1, -(2 - ALPHA - BETA), 1 - ALPHA])
root = roots[np.argmax(roots.imag)]
print(f"closed-loop error matrix (I - KH)F: poles {pole.real:.4f} +- {pole.imag:.4f}j, "
      f"|z| = {abs(pole):.4f}, angle {math.degrees(np.angle(pole)):.2f} deg")
print(f"z^2 - (2 - alpha - beta) z + (1 - alpha) = z^2 - {2 - ALPHA - BETA:.2f} z + {1 - ALPHA:.2f}: "
      f"roots {root.real:.4f} +- {root.imag:.4f}j")
print(f"time constant -1/ln|z| = {-1 / math.log(abs(pole)):.2f} steps")
print(f"||P-_k - P-|| at steps 10, 24, 38, 52: " + ", ".join(f"{errs[i]:.1e}" for i in (10, 24, 38, 52))
      + f"  (0.64^14 = {0.64 ** 14:.1e})")
CHECK_CLOSE(errs[52] / errs[38], 0.64 ** 14, 0.25 * 0.64 ** 14, "one oscillation period shrinks the error by 0.64^14 (25 %)")
print(f"least-squares rate of ln ||P-_k - P-|| over steps 10-55: {rate:.4f} per step; "
      f"|z|^2 = 1 - alpha = {1 - ALPHA:.2f}")
print(f"the error oscillates with period 360/(2 x {math.degrees(np.angle(pole)):.2f}) = "
      f"{360 / (2 * math.degrees(np.angle(pole))):.1f} steps")
CHECK_CLOSE(abs(pole), math.sqrt(1 - ALPHA), 1e-12, "|z| = sqrt(1 - alpha)")
CHECK_CLOSE(pole.real, root.real, 1e-12, "eigenvalues = polynomial roots (real)")
CHECK_CLOSE(pole.imag, root.imag, 1e-12, "eigenvalues = polynomial roots (imag)")
CHECK_CLOSE(abs(pole), kalata_u(LAM), 1e-12, "|z| = u of Kalata's quadratic")
CHECK_CLOSE(rate, 1 - ALPHA, 0.01, "Riccati error contracts by 1 - alpha per step")

# ---------------------------------------------------------------------------
# Monte Carlo of the worked example (THEORY.md): reused by 11.11, 11.12, 11.23
rng = np.random.default_rng(11)
runs, steps = 4000, 100
xt = np.zeros((runs, 2))
xe = np.zeros((runs, 2))
pk = np.diag([1e6, 1e4])
GATE = radar.chi2_gate(0.99, 2)
nis = []
for kq in range(steps):
    xt = xt @ F.T + rng.standard_normal((runs, 1)) * SW * np.array([T * T / 2, T])
    zq = xt[:, :1] + SV * rng.standard_normal((runs, 1))
    if kq > 0:
        xe, pk = radar.kalman_predict(xe, pk, F, Q)
    xe, pk, nuq, sq, _ = radar.kalman_update(xe, pk, zq, H, R)
    if kq >= 50:
        nis.append(nuq[:, 0] ** 2 / sq[0, 0])
err = xe - xt
emp = err.T @ err / runs
nees_mc = np.mean(np.einsum("ri,ij,rj->r", err, np.linalg.inv(pk), err))
nis = np.concatenate(nis)
nis2 = nis[: len(nis) // 2] + nis[len(nis) // 2:]
inside = np.mean(nis2 <= GATE)

example("11.11", "Does the filter's P describe its errors?")
print(f"{runs} seeded runs x {steps} steps, error covariance at the last step:")
print(f"  position var {emp[0, 0]:8.3f} m^2     (filter P: {pk[0, 0]:.3f})")
print(f"  velocity var {emp[1, 1]:8.4f} m^2/s^2 (filter P: {pk[1, 1]:.4f})")
print(f"  covariance   {emp[0, 1]:8.4f} m^2/s   (filter P: {pk[0, 1]:.4f})")
print(f"  3 standard errors of a variance: 3 sqrt(2/{runs}) = {3 * math.sqrt(2 / runs):.4f} (relative)")
for i, name in ((0, "position"), (1, "velocity")):
    CHECK_CLOSE(emp[i, i], pk[i, i], 3 * math.sqrt(2 / runs) * pk[i, i], f"{name} variance vs P (3 s.e.)")
se12 = math.sqrt((pk[0, 0] * pk[1, 1] + pk[0, 1] ** 2) / runs)
CHECK(abs(emp[0, 1] - pk[0, 1]) < 3 * se12, "covariance vs P (3 s.e.)")
CHECK_CLOSE(pk[0, 0], 36.0, 1e-9, "P11 = 36")

# ---------------------------------------------------------------------------
example("11.12", "NEES of honest and dishonest filters")
def nees_pair(sw_filter, seed, runs_=4000, steps_=100):
    """Monte Carlo mean NEES and its exact expectation tr(P^-1 C) for a filter
    with process noise sw_filter against truth with SW."""
    g = np.random.default_rng(seed)
    f_, h_, q_, r_ = radar.cv_model(T, sw_filter, SV)
    xtr = np.zeros((runs_, 2))
    xes = np.zeros((runs_, 2))
    pf = np.diag([1e6, 1e4])
    c_true = pf.copy()          # actual error covariance (filter starts at 0, truth at 0: use P0)
    for kq_ in range(steps_):
        xtr = xtr @ F.T + g.standard_normal((runs_, 1)) * SW * g_vec
        zz = xtr[:, :1] + SV * g.standard_normal((runs_, 1))
        if kq_ > 0:
            xes, pf = radar.kalman_predict(xes, pf, f_, q_)
            c_true = F @ c_true @ F.T + Q
        xes, pf_new, _, _, kg = radar.kalman_update(xes, pf, zz, h_, r_)
        a_m = np.eye(2) - kg @ h_
        c_true = a_m @ c_true @ a_m.T + kg @ R @ kg.T
        pf = pf_new
    e = xes - xtr
    mc = np.mean(np.einsum("ri,ij,rj->r", e, np.linalg.inv(pf), e))
    return mc, float(np.trace(np.linalg.solve(pf, c_true))), pf, c_true

print(f"honest filter (sigma_w = 1, as the truth): mean NEES {nees_mc:.4f}, expected 2; "
      f"3 s.e. = {3 * math.sqrt(4 / runs):.3f}")
CHECK_CLOSE(nees_mc, 2.0, 3 * math.sqrt(4 / runs), "honest NEES vs 2")
for sw_f, seed in ((0.1, 1112), (10.0, 1113)):
    mc, exact, pf, ct = nees_pair(sw_f, seed)
    print(f"filter sigma_w = {sw_f:4.1f}: mean NEES {mc:7.3f} (exact {exact:7.3f}); "
          f"claims position std {math.sqrt(pf[0, 0]):5.2f} m, actual {math.sqrt(ct[0, 0]):5.2f} m")
    # NEES of a Gaussian error with covariance C against P: mean tr(P^-1 C), var 2 tr((P^-1 C)^2)
    m_ = np.linalg.solve(pf, ct)
    se = math.sqrt(2 * np.trace(m_ @ m_) / 4000)
    CHECK(abs(mc - exact) < 4 * se, "NEES MC vs exact tr(P^-1 C) (4 s.e.) at sigma_w = %g", sw_f)
    if sw_f < 1:
        CHECK(exact > 10, "over-confident filter: NEES >> 2")
    else:
        CHECK(exact < 2, "over-cautious filter: NEES < 2")
_, exact_ok, _, ct_ok = nees_pair(1.0, 1114, runs_=10, steps_=100)
CHECK_CLOSE(exact_ok, 2.0, 1e-6, "honest filter: tr(P^-1 C) = 2 exactly")

# ---------------------------------------------------------------------------
example("11.13", "The steady-state Kalman filter is an alpha-beta filter")
gen = np.random.default_rng(1113)
n_s = 200
xtr = np.zeros(2)
zs = np.empty(n_s)
for i in range(n_s):
    xtr = F @ xtr + g_vec * SW * gen.standard_normal()
    zs[i] = xtr[0] + SV * gen.standard_normal()
xs_ab, vs_ab = radar.alpha_beta_filter(zs, T, ALPHA, BETA)
x_k, p_k = np.zeros(2), P_UPD.copy()
x_v, p_v = np.zeros(2), np.diag([1e6, 1e4])
d_ss, d_vague = [], []
for i in range(n_s):
    x_k, p_k = radar.kalman_predict(x_k, p_k, F, Q)
    x_k, p_k, _, _, _ = radar.kalman_update(x_k, p_k, zs[i:i + 1], H, R)
    if i > 0:
        x_v, p_v = radar.kalman_predict(x_v, p_v, F, Q)
    x_v, p_v, _, _, _ = radar.kalman_update(x_v, p_v, zs[i:i + 1], H, R)
    d_ss.append(abs(x_k[0] - xs_ab[i]))
    d_vague.append(abs(x_v[0] - xs_ab[i]))
print(f"{n_s} seeded measurements, alpha = {ALPHA:.2f}, beta = {BETA:.2f}:")
print(f"  Kalman started at the steady P vs alpha_beta_filter: max |dx| {'<' if max(d_ss) < 1e-12 else '>='} 1e-12 m")
print(f"  Kalman started from P0 = diag(1e6, 1e4): |dx| at step 1: {d_vague[0]:.1f} m, "
      f"step 20: {d_vague[19]:.2e} m, step 60: {d_vague[59]:.1e} m")
CHECK(max(d_ss) < 1e-12, "steady-gain Kalman = alpha-beta filter")
CHECK(d_vague[59] < 1e-3 * d_vague[0], "vague start forgets its transient")

# ---------------------------------------------------------------------------
example("11.14", "Kalata's closed form")
for lam_i, tt, sw_i, sv_i in ((0.1, 1.0, 1.0, 10.0), (1.0, 1.0, 10.0, 10.0)):
    f_, h_, q_, r_ = radar.cv_model(tt, sw_i, sv_i)
    k_i, _, _ = radar.steady_state_kalman(f_, h_, q_, r_)
    ak, bk = (float(v) for v in radar.kalata_gains(lam_i))
    u = kalata_u(lam_i)
    print(f"Lambda = {lam_i:3.1f}: Riccati alpha = {k_i[0, 0]:.6f}, beta = {tt * k_i[1, 0]:.6f};  "
          f"Kalata {ak:.6f}, {bk:.6f};  u = sqrt(1 - alpha) = {u:.4f}")
    CHECK_CLOSE(k_i[0, 0], ak, 1e-10, "alpha Riccati vs Kalata")
    CHECK_CLOSE(tt * k_i[1, 0], bk, 1e-10, "beta Riccati vs Kalata")
    CHECK_CLOSE(1 - u * u, ak, 1e-12, "alpha = 1 - u^2")
    CHECK_CLOSE(lam_i * u, bk, 1e-12, "beta = Lambda u")
    CHECK_CLOSE(2 * (1 - u) ** 2, bk, 1e-12, "beta = 2(1 - u)^2")
    CHECK_CLOSE(bk * bk / (1 - ak), lam_i ** 2, 1e-12, "Lambda^2 = beta^2/(1 - alpha)")
    CHECK_CLOSE(bk, 2 * (2 - ak) - 4 * math.sqrt(1 - ak), 1e-12, "beta = 2(2 - alpha) - 4 sqrt(1 - alpha)")
CHECK_CLOSE(kalata_u(0.1), 0.8, 1e-12, "u(0.1) = 0.8")
CHECK_CLOSE(kalata_u(1.0), 0.5, 1e-12, "u(1) = 0.5")

# ---------------------------------------------------------------------------
example("11.15", "Same index, different radars")
cases = (("S-band airport radar", 4.0, 0.5, 80.0), ("77 GHz automotive radar", 0.05, 4.0, 0.1))
for name, tt, sw_i, sv_i in cases:
    f_, h_, q_, r_ = radar.cv_model(tt, sw_i, sv_i)
    k_i, _, pu_i = radar.steady_state_kalman(f_, h_, q_, r_)
    lam_i = radar.tracking_index(tt, sw_i, sv_i)
    print(f"{name:24s} T = {tt:5.2f} s, sigma_w = {sw_i:3.1f} m/s^2, sigma_v = {sv_i:5.1f} m: "
          f"Lambda = {lam_i:.2f}")
    print(f"{'':24s} alpha = {k_i[0, 0]:.4f}, beta = {tt * k_i[1, 0]:.4f}, position std "
          f"{math.sqrt(pu_i[0, 0]):.3g} m, velocity std {math.sqrt(pu_i[1, 1]):.3g} m/s")
    CHECK_CLOSE(lam_i, 0.1, 1e-12, "Lambda = 0.1")
    CHECK_CLOSE(k_i[0, 0], 0.36, 1e-9, "alpha 0.36")
    CHECK_CLOSE(tt * k_i[1, 0], 0.08, 1e-9, "beta 0.08")
    CHECK_CLOSE(math.sqrt(pu_i[0, 0]), 0.6 * sv_i, 1e-9, "position std 0.6 sigma_v")
    CHECK_CLOSE(math.sqrt(pu_i[1, 1]), 0.2 * sv_i / tt, 1e-9, "velocity std 0.2 sigma_v/T")

# ---------------------------------------------------------------------------
example("11.16", "Benedict-Bordner against Kalman")
print(" alpha    beta Kalman     beta B-B     difference   alpha^4/32")
for al in (0.02, 0.1, 0.36, 0.75):
    bk = 2 * (2 - al) - 4 * math.sqrt(1 - al)
    bb = float(radar.benedict_bordner_beta(al))
    print(f" {al:4.2f}   {bk:.6e}  {bb:.6e}  {bk - bb:.4e}  {al ** 4 / 32:.4e}")
    CHECK_CLOSE(bb, al * al / (2 - al), 1e-15, "B-B formula")
    if al == 0.02:
        CHECK_CLOSE(bk - bb, al ** 4 / 32, 0.05 * al ** 4 / 32, "difference alpha^4/32 at small alpha (5 %)")
CHECK_CLOSE(float(radar.benedict_bordner_beta(0.36)), 0.079024, 1e-6, "B-B beta at 0.36")

# ---------------------------------------------------------------------------
example("11.17", "Poles and the stability triangle")
print(" alpha  beta   poles of z^2 - (2 - alpha - beta) z + (1 - alpha)   max |z|  inside triangle?")
tri = ((0.36, 0.08), (0.75, 0.5), (1.0, 1.0), (1.5, 0.9), (1.0, 2.5))
for al, be in tri:
    a_m, _ = ab_matrices(al, be, 1.0)
    pl = np.sort_complex(np.linalg.eigvals(a_m))
    mx = max(abs(pl))
    inside_t = 0 < al < 2 and 0 < be < 4 - 2 * al
    ps = ", ".join(f"{z_.real:+.4f}{z_.imag:+.4f}j" for z_ in pl)
    print(f" {al:4.2f}  {be:4.2f}   {ps:40s}            {mx:.4f}   {'yes' if inside_t else 'no'}")
    CHECK((mx < 1) == inside_t, "stability <=> Jury triangle at alpha=%g beta=%g", al, be)
    CHECK_CLOSE(abs(np.prod(pl)), abs(1 - al), 1e-12, "product of poles = 1 - alpha")

# ---------------------------------------------------------------------------
example("11.18", "How much measurement noise gets through")
a_m, kg = ab_matrices(ALPHA, BETA, T)
c_noise = linalg.solve_discrete_lyapunov(a_m, kg @ R @ kg.T)
ikh = np.eye(2) - kg @ H
c_proc = linalg.solve_discrete_lyapunov(a_m, ikh @ Q @ ikh.T)
vx, vv = vrr_position(ALPHA, BETA), vrr_velocity(ALPHA, BETA, T)
print(f"alpha = {ALPHA:.2f}, beta = {BETA:.2f}: filtered-position variance 36 m^2 splits into")
print(f"  measurement noise: {c_noise[0, 0]:.4f} m^2 (std {math.sqrt(c_noise[0, 0]):.3f} m), "
      f"VRR = {c_noise[0, 0] / SV ** 2:.5f}; closed form {vx:.5f}")
print(f"  random manoeuvres: {c_proc[0, 0]:.4f} m^2")
print(f"filtered-velocity variance 4 m^2/s^2: noise {c_noise[1, 1]:.4f}, manoeuvres {c_proc[1, 1]:.4f}; "
      f"closed form noise {vv * SV ** 2:.4f}")
CHECK_CLOSE(c_noise[0, 0] / SV ** 2, vx, 1e-10, "position VRR: Lyapunov vs closed form")
CHECK_CLOSE(c_noise[1, 1] / SV ** 2, vv, 1e-10, "velocity VRR: Lyapunov vs closed form")
CHECK_CLOSE(c_noise[0, 0] + c_proc[0, 0], P_UPD[0, 0], 1e-10, "noise + manoeuvre = P11")
CHECK_CLOSE(c_noise[1, 1] + c_proc[1, 1], P_UPD[1, 1], 1e-10, "noise + manoeuvre = P22")
CHECK_CLOSE(vx, 0.3328 / 1.152, 1e-12, "VRR = 0.3328/1.152")

# ---------------------------------------------------------------------------
example("11.19", "Lag behind a constant acceleration")
acc = 5.0
zz = 0.5 * acc * (np.arange(400) * T) ** 2
vtrue = acc * np.arange(400) * T
print(f"target accelerating at {acc} m/s^2, noiseless measurements, steady alpha-beta filter:")
LAGS = {}
for lam_i in (0.1, 0.01):
    a_i, b_i = (float(v) for v in radar.kalata_gains(lam_i))
    xs, vs = radar.alpha_beta_filter(zz, T, a_i, b_i)
    lag = zz[-1] - xs[-1]
    resid = zz[-1] - (xs[-2] + T * vs[-2])
    vlag = vtrue[-1] - vs[-1]
    LAGS[lam_i] = (a_i, b_i, resid, lag)
    print(f"  Lambda = {lam_i:4.2f}: alpha = {a_i:.4f}, beta = {b_i:.5f}, residual {resid:7.2f} m, "
          f"lag {lag:7.2f} m, velocity lag {vlag:6.2f} m/s")
    CHECK_CLOSE(resid, acc * T * T / b_i, 1e-6, "residual a T^2/beta")
    CHECK_CLOSE(lag, float(radar.alpha_beta_lag(acc, T, a_i, b_i)), 1e-6, "lag a T^2 (1 - alpha)/beta")
    CHECK_CLOSE(lag, acc * T * T * b_i / lam_i ** 2, 1e-6, "lag a T^2 beta/Lambda^2")
    CHECK_CLOSE(vlag, acc * T * (a_i / b_i - 0.5), 1e-6, "velocity lag a T (alpha/beta - 1/2)")
CHECK_CLOSE(LAGS[0.1][3], 40.0, 1e-6, "40 m")
CHECK_CLOSE(LAGS[0.01][3], 465.8725708, 1e-6, "465.87 m")

# ---------------------------------------------------------------------------
example("11.20", "The normalized residual is a/sigma_w")
print(f"a = 5 m/s^2; steady residual r over the innovation std sqrt(S):")
for name, tt, sw_i, sv_i in (("T = 1 s,    sigma_v = 10 m ", 1.0, 1.0, 10.0),
                             ("T = 1 s,    sigma_v = 10 m ", 1.0, 0.1, 10.0),
                             ("T = 0.05 s, sigma_v = 0.1 m", 0.05, 1.0, 0.1),
                             ("T = 4 s,    sigma_v = 80 m ", 4.0, 2.5, 80.0)):
    f_, h_, q_, r_ = radar.cv_model(tt, sw_i, sv_i)
    k_i, pp_i, _ = radar.steady_state_kalman(f_, h_, q_, r_)
    a_i, b_i = k_i[0, 0], tt * k_i[1, 0]
    n_t = 3000
    zq = 0.5 * acc * (np.arange(n_t) * tt) ** 2
    xs, vs = radar.alpha_beta_filter(zq, tt, a_i, b_i)
    resid = zq[-1] - (xs[-2] + tt * vs[-2])
    s_i = (h_ @ pp_i @ h_.T + r_).item()
    print(f"  {name}, sigma_w = {sw_i:3.1f}: Lambda = {radar.tracking_index(tt, sw_i, sv_i):6.4f}, "
          f"r = {resid:9.3f} m, sqrt(S) = {math.sqrt(s_i):7.3f} m, r/sqrt(S) = {resid / math.sqrt(s_i):6.3f}")
    CHECK_CLOSE(resid / math.sqrt(s_i), acc / sw_i, 1e-6, "r/sqrt(S) = a/sigma_w")
g1 = math.sqrt(radar.chi2_gate(0.99, 1))
print(f"1-D 99 % gate: |nu| <= {g1:.4f} sqrt(S), so the true echo stays inside only if "
      f"sigma_w >= a/{g1:.4f} = {acc / g1:.3f} m/s^2")
CHECK_CLOSE(g1, stats.norm.ppf(0.995), 1e-10, "1-D gate = z_0.995")

# ---------------------------------------------------------------------------
example("11.21", "A two-dimensional turn")
gen = np.random.default_rng(12)
n_steps, turn = 160, (50, 90)
pos, vel = np.zeros(2), np.array([200.0, 0.0])
track = []
for kq in range(n_steps):
    accv = 5.0 * np.array([-vel[1], vel[0]]) / np.linalg.norm(vel) if turn[0] <= kq < turn[1] else np.zeros(2)
    pos = pos + vel * T + 0.5 * accv * T ** 2
    vel = vel + accv * T
    track.append(pos.copy())
track = np.array(track)
meas = track + SV * gen.standard_normal(track.shape)
TURN = {}
print("200 m/s target, 5 m/s^2 turn from t = 50 s to 90 s, sigma_v = 10 m per axis, one seeded run")
print(" sigma_w  Lambda   mean error: before    in turn   last 30 s   gate exits (of 158)  max d^2")
for sw_try in (1.0, 0.1):
    f_, h_, q_, r_ = radar.cv_model(T, sw_try, SV)
    xh = np.array([[meas[1, 0], meas[1, 0] - meas[0, 0]], [meas[1, 1], meas[1, 1] - meas[0, 1]]])
    pcur = np.array([[SV ** 2, SV ** 2 / T], [SV ** 2 / T, 2 * SV ** 2 / T ** 2]])
    est, d2 = [track[0], track[1]], []
    for kq in range(2, n_steps):
        xh, pcur = radar.kalman_predict(xh, pcur, f_, q_)
        xh, pcur, nuq, sq, _ = radar.kalman_update(xh, pcur, meas[kq][:, None], h_, r_)
        d2.append(float(radar.mahalanobis2(nuq[:, 0], sq[0, 0] * np.eye(2))))
        est.append(xh[:, 0].copy())
    est, d2 = np.array(est), np.array(d2)
    e = np.linalg.norm(est - track, axis=1)
    before, during, after = np.mean(e[10:turn[0]]), np.mean(e[turn[0] + 10:turn[1]]), np.mean(e[-30:])
    exits = int(np.sum(d2 > GATE))
    TURN[sw_try] = (before, during, after, exits, d2)
    print(f"  {sw_try:4.1f}    {radar.tracking_index(T, sw_try, SV):4.2f}     {before:13.1f} {during:10.1f}"
          f" {after:11.1f}   {exits:18d}  {d2.max():9.1f}")
ray = []
for sw_try in (1.0, 0.1):
    a_i, b_i = (float(v) for v in radar.kalata_gains(radar.tracking_index(T, sw_try, SV)))
    rayleigh_mean = math.sqrt(vrr_position(a_i, b_i)) * SV * math.sqrt(math.pi / 2)
    ray.append(rayleigh_mean)
    CHECK_CLOSE(TURN[sw_try][0], rayleigh_mean, 0.25, "straight-leg error ~ Rayleigh mean of the noise-only std (25 %)")
print(f"straight-line flight, noise only: expected mean error sqrt(pi/2) sqrt(VRR) sigma_v = "
      f"{ray[0]:.2f} m (sigma_w = 1), {ray[1]:.2f} m (sigma_w = 0.1)")
CHECK(TURN[0.1][1] > 5 * TURN[1.0][1], "smooth filter falls far behind in the turn")
CHECK(TURN[0.1][3] > TURN[1.0][3] > 10, "both leave the gate in the turn, the smooth one more often")
CHECK(TURN[0.1][2] > 2 * TURN[1.0][2], "smooth filter still catching up on the last leg")

# ---------------------------------------------------------------------------
example("11.22", "Choosing the process noise for a known manoeuvre")
def rms_total(lam_i, a=5.0, t=1.0, sv=10.0):
    a_i, b_i = (float(v) for v in radar.kalata_gains(lam_i))
    noise = vrr_position(a_i, b_i) * sv ** 2
    lag = float(radar.alpha_beta_lag(a, t, a_i, b_i))
    return noise, lag, math.sqrt(noise + lag ** 2)

print(" Lambda   alpha    beta    noise std   lag (5 m/s^2)   rms")
for lam_i in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
    a_i, b_i = (float(v) for v in radar.kalata_gains(lam_i))
    nz, lg, rt = rms_total(lam_i)
    print(f" {lam_i:5.2f}   {a_i:.4f}  {b_i:.5f}   {math.sqrt(nz):6.2f} m   {lg:9.2f} m    {rt:7.2f} m")
res = optimize.minimize_scalar(lambda l: rms_total(l)[2], bounds=(0.01, 10), method="bounded",
                               options={"xatol": 1e-9})
grid = np.logspace(-2, 1, 30001)
best_grid = grid[np.argmin([rms_total(g_)[2] for g_ in grid[::10]]) * 10]
lam_opt = res.x
a_o, b_o = (float(v) for v in radar.kalata_gains(lam_opt))
nz, lg, rt = rms_total(lam_opt)
print(f"best Lambda = {lam_opt:.3f} (alpha = {a_o:.3f}, beta = {b_o:.3f}): noise std {math.sqrt(nz):.2f} m, "
      f"lag {lg:.2f} m, rms {rt:.2f} m; sigma_w = {lam_opt * 10:.2f} m/s^2")
CHECK(abs(lam_opt - best_grid) < 0.01 * lam_opt, "optimum vs grid search")
CHECK(rt < rms_total(lam_opt * 1.05)[2] and rt < rms_total(lam_opt / 1.05)[2], "is a minimum")

# ---------------------------------------------------------------------------
example("11.23", "The 99 % chi-square gate")
for dof in (1, 2, 3):
    print(f"  {dof} dof: gamma = chi2_gate(0.99, {dof}) = {radar.chi2_gate(0.99, dof):.4f}")
print(f"Monte Carlo: sums of two squared normalized innovations inside 9.2103: {inside:.5f} "
      f"({len(nis2)} samples, 3 s.e. = {3 * math.sqrt(0.0099 / len(nis2)):.5f})")
CHECK_CLOSE(radar.chi2_gate(0.99, 2), -2 * math.log(0.01), 1e-9, "2-dof gate = -2 ln 0.01")
CHECK_CLOSE(radar.chi2_gate(0.99, 1), stats.norm.ppf(0.995) ** 2, 1e-9, "1-dof gate = 2.5758^2")
CHECK_CLOSE(radar.chi2_gate(0.99, 3), 11.344867, 1e-6, "3-dof gate (tables: 11.345)")
CHECK_CLOSE(inside, 0.99, 3 * math.sqrt(0.0099 / len(nis2)), "99 % inside (3 s.e.)")

# ---------------------------------------------------------------------------
example("11.24", "Gate area and false detections")
s_g = np.diag([100.0, 4.0])
area = math.pi * GATE * math.sqrt(np.linalg.det(s_g))
gen = np.random.default_rng(1124)
n_pts = 400000
hx, hy = math.sqrt(GATE * 100), math.sqrt(GATE * 4)
u_pts = (gen.random((n_pts, 2)) * 2 - 1) * [hx, hy]
frac = np.mean(radar.mahalanobis2(u_pts, s_g) <= GATE)
area_mc = frac * 4 * hx * hy
dens = 1e-4
lam_fa = dens * area
print(f"S = diag(100, 4) m^2, gamma = {GATE:.4f}: gate area pi gamma sqrt(det S) = {area:.1f} m^2 "
      f"(Monte Carlo {area_mc:.1f})")
print(f"false-detection density 1e-4 per m^2: mean {lam_fa:.4f} in the gate, "
      f"P(at least one) = {1 - math.exp(-lam_fa):.4f}")
g999 = radar.chi2_gate(0.999, 2)
print(f"99.9 % gate: gamma = {g999:.4f}, area x {g999 / GATE:.3f}")
CHECK_CLOSE(area, math.pi * GATE * 20, 1e-12, "area by hand")
CHECK_CLOSE(area_mc, area, 4 * math.sqrt(frac * (1 - frac) / n_pts) / frac, "MC area (4 s.e.)")
CHECK_CLOSE(g999, -2 * math.log(0.001), 1e-9, "99.9 % gate = -2 ln 0.001")
CHECK_CLOSE(g999 / GATE, 1.5, 1e-12, "area ratio ln 1000/ln 100")

# ---------------------------------------------------------------------------
example("11.25", "Nearest neighbour in Mahalanobis distance")
s2 = np.diag([100.0, 4.0])
cands = np.array([[12.0, 0.0], [0.0, 5.0]])
pick = radar.nearest_neighbour(np.zeros(2), s2, cands, GATE)
d2c = radar.mahalanobis2(cands, s2)
print(f"S = diag(100, 4) m^2; candidates (12, 0) m and (0, 5) m")
print(f"  Euclidean distance: {np.hypot(*cands[0]):.0f} m and {np.hypot(*cands[1]):.0f} m")
print(f"  d^2 = nu^T S^-1 nu: {d2c[0]:.2f} and {d2c[1]:.2f} -> nearest_neighbour picks #{pick}")
far = radar.nearest_neighbour(np.zeros(2), s2, np.array([[40.0, 0.0], [0.0, 7.0]]), GATE)
print(f"  candidates (40, 0) and (0, 7): d^2 = 16.00 and 12.25, both outside the gate -> {far}")
CHECK_CLOSE(d2c[0], 144 / 100, 1e-12, "d^2 = 1.44")
CHECK_CLOSE(d2c[1], 25 / 4, 1e-12, "d^2 = 6.25")
CHECK(pick == 0, "picks (12, 0)")
CHECK(far == -1, "none inside the gate")

# ---------------------------------------------------------------------------
example("11.26", "Greedy against global nearest neighbour")
tracks = np.array([[0.0, 0.0], [10.0, 0.0]])
dets = np.array([[6.0, 0.0], [-9.0, 0.0]])
s_iso = np.diag([100.0, 100.0])
cost = np.array([[float(radar.mahalanobis2(d_ - t_, s_iso)) for d_ in dets] for t_ in tracks])
print("tracks A at (0, 0), B at (10, 0); detections 1 at (6, 0), 2 at (-9, 0); S = 100 I m^2")
print(f"  d^2 table: A: {cost[0, 0]:.2f}, {cost[0, 1]:.2f};  B: {cost[1, 0]:.2f}, {cost[1, 1]:.2f}")
for order, label in (((0, 1), "A first"), ((1, 0), "B first")):
    free, tot, pairs = [0, 1], 0.0, []
    for ti in order:
        j = min(free, key=lambda jj: cost[ti, jj])
        free.remove(j)
        tot += cost[ti, j]
        pairs.append(f"{'AB'[ti]}-{j + 1}")
    print(f"  greedy, {label}: {', '.join(pairs)}, total d^2 = {tot:.2f}")
    if label == "A first":
        greedy_a = tot
row, col = optimize.linear_sum_assignment(cost)
gnn = cost[row, col].sum()
brute = min(cost[0, p_[0]] + cost[1, p_[1]] for p_ in permutations(range(2)))
print(f"  global nearest neighbour (linear_sum_assignment): A-{col[0] + 1}, B-{col[1] + 1}, total d^2 = {gnn:.2f}")
CHECK_CLOSE(gnn, brute, 1e-12, "assignment = brute force")
CHECK_CLOSE(gnn, 0.81 + 0.16, 1e-12, "optimal total 0.97")
CHECK_CLOSE(greedy_a, 0.36 + 3.61, 1e-12, "greedy A-first total 3.97")

# ---------------------------------------------------------------------------
example("11.27", "M-of-N confirmation")
print(" rule    target P_d = 0.9   target P_d = 0.8   noise p = 1e-3")
for m_, n_ in ((2, 3), (3, 4), (3, 5), (4, 5)):
    vals = [radar.m_of_n_probability(pp, m_, n_) for pp in (0.9, 0.8, 1e-3)]
    print(f" {m_}-of-{n_}   {vals[0]:.6f}           {vals[1]:.6f}           {vals[2]:.4e}")
    for pp, vv_ in zip((0.9, 0.8, 1e-3), vals):
        want = sum(math.comb(n_, j) * pp ** j * (1 - pp) ** (n_ - j) for j in range(m_, n_ + 1))
        CHECK_CLOSE(vv_, want, 1e-13, f"{m_}-of-{n_} at p = {pp}")
CHECK_CLOSE(radar.m_of_n_probability(0.9, 2, 3), 3 * 0.81 * 0.1 + 0.729, 1e-12, "0.972")
CHECK_CLOSE(radar.m_of_n_probability(1e-3, 2, 3), 3e-6 - 2e-9, 1e-15, "2.998e-6")

# ---------------------------------------------------------------------------
example("11.28", "How long until a real track is dropped?")
def mean_scans_markov(pd, k_miss):
    """Expected scans until k_miss consecutive misses: solve the absorbing
    Markov chain (state = current run of misses) with the fundamental matrix."""
    q = 1 - pd
    mtx = np.zeros((k_miss, k_miss))
    for i in range(k_miss):
        mtx[i, 0] += pd
        if i + 1 < k_miss:
            mtx[i, i + 1] += q
    return float(np.linalg.solve(np.eye(k_miss) - mtx, np.ones(k_miss))[0])

print(" P_d   delete after K misses   mean scans (Markov chain)   closed form (1 - q^K)/(p q^K)")
for pd, k_m in ((0.9, 3), (0.8, 3), (0.9, 2), (0.5, 3)):
    qd = 1 - pd
    mk = mean_scans_markov(pd, k_m)
    cf = (1 - qd ** k_m) / (pd * qd ** k_m)
    print(f" {pd:3.1f}   {k_m:10d}            {mk:14.2f}             {cf:12.2f}")
    CHECK_CLOSE(mk, cf, 1e-10, "Markov chain vs closed form")
CHECK_CLOSE(mean_scans_markov(0.9, 3), 1110.0, 1e-10, "1110 scans")
print(f"at T = 5 s, 1110 scans = {1110 * 5 / 3600:.2f} h")

# ---------------------------------------------------------------------------
print("\n--- Exercise answers")
# 11.1
print(f"11.1  15 rpm: T = 4 s, 300 m/s moves {300 * 4} m")
CHECK_CLOSE(300 * 60 / 15, 1200, 1e-12, "ex 11.1")
# 11.2
print(f"11.2  R sigma_theta = 15 m at R = {15 / 1e-3 / 1e3:.0f} km")
# 11.4
_, _, q_t5, _ = radar.cv_model(5.0, 1.0, 10.0)
print(f"11.4  Q(T = 5 s, sigma_w = 1) = {q_t5.tolist()}")
CHECK(np.allclose(q_t5, [[156.25, 62.5], [62.5, 25.0]]), "ex 11.4")
# 11.6
print(f"11.6  position std after 10 s: {math.sqrt(1000 / 3 - 10 / 12):.2f} m")
CHECK_CLOSE(math.sqrt(sum((m + 0.5) ** 2 for m in range(10))), 18.23, 1e-3, "ex 11.6")
# 11.8
x8, p8, _, _, k8 = radar.kalman_update(np.array([0.0]), np.array([[100.0]]), np.array([0.0]),
                                       np.array([[1.0]]), np.array([[100.0]]))
print(f"11.8  equal variances: K = {k8[0, 0]:.2f}, std {math.sqrt(p8[0, 0]):.3f} m")
CHECK_CLOSE(math.sqrt(p8[0, 0]), 10 / math.sqrt(2), 1e-12, "ex 11.8")
# 11.10
print(f"11.10 sqrt(0.36) x 10 m = {math.sqrt(0.36) * 10:.1f} m")
# 11.11
f_, h_, q_, r_ = radar.cv_model(1.0, 10.0, 10.0)
_, pp1, pu1 = radar.steady_state_kalman(f_, h_, q_, r_)
s1_ = (h_ @ pp1 @ h_.T + r_).item()
print(f"11.11 Lambda = 1: S = {s1_:.2f} m^2 (sqrt {math.sqrt(s1_):.1f} m), position std "
      f"{math.sqrt(pu1[0, 0]):.3f} m, velocity std {math.sqrt(pu1[1, 1]):.3f} m/s")
CHECK_CLOSE(s1_, 100 / (1 - 0.75), 1e-9, "ex 11.11 S")
CHECK_CLOSE(pu1[1, 1], 100 * 0.5 * (0.75 - 0.25) / 0.25, 1e-9, "ex 11.11 P22")
# 11.12
n12 = math.log(1e-3) / math.log(0.64)
print(f"11.12 0.64^n = 1e-3: n = {n12:.1f} steps")
CHECK_CLOSE(0.64 ** n12, 1e-3, 1e-12, "ex 11.12")
# 11.13
print(f"11.13 3 sqrt(2/n) = 0.01: n = {2 * (3 / 0.01) ** 2:.0f} runs")
# 11.15
a15, b15 = (float(v) for v in radar.kalata_gains(1.0))
print(f"11.15 Lambda = 1: alpha = {a15:.4f}, beta = {b15:.4f}")
CHECK_CLOSE(a15, 0.75, 1e-12, "ex 11.15 alpha")
CHECK_CLOSE(b15, 0.5, 1e-12, "ex 11.15 beta")
# 11.16
a_i, b_i = (float(v) for v in radar.kalata_gains(1e-4))
print(f"11.16 Lambda = 1e-4: alpha = {a_i:.5f} (sqrt(2 Lambda) = {math.sqrt(2e-4):.5f}), beta = {b_i:.4e}")
a_i, b_i = (float(v) for v in radar.kalata_gains(1e4))
print(f"11.16 Lambda = 1e4: alpha = {a_i:.6f}, beta = {b_i:.6f}")
a_s, b_s = (float(v) for v in radar.kalata_gains(1e-4))
CHECK_CLOSE(a_s, math.sqrt(2e-4), 0.01 * math.sqrt(2e-4), "ex 11.16 small Lambda alpha ~ sqrt(2 Lambda) (1 %)")
CHECK_CLOSE(b_s, 1e-4, 0.01 * 1e-4, "ex 11.16 small Lambda beta ~ Lambda (1 %)")
CHECK_CLOSE(a_s, 0.01404, 5e-6, "ex 11.16 alpha = 0.01404")
CHECK_CLOSE(b_s, 9.93e-5, 5e-8, "ex 11.16 beta = 9.93e-5")
a_l, b_l = (float(v) for v in radar.kalata_gains(1e4))
CHECK(abs(a_l - 1) < 1e-3 and abs(b_l - 2) < 1e-3, "ex 11.16 large Lambda: alpha -> 1, beta -> 2")
# 11.17
a17, b17 = (float(v) for v in radar.kalata_gains(0.025))
print(f"11.17 T = 25 ms: Lambda = 0.025, alpha = {a17:.4f}, beta = {b17:.5f}, position std "
      f"{math.sqrt(a17) * 0.1 * 100:.2f} cm")
CHECK_CLOSE(radar.tracking_index(0.025, 4.0, 0.1), 0.025, 1e-12, "ex 11.17 Lambda")
# 11.19
u_c = 3 - 2 * math.sqrt(2)
lam_c = 2 * (1 - u_c) ** 2 / u_c
print(f"11.19 real poles for u <= 3 - 2 sqrt 2 = {u_c:.4f}, i.e. Lambda >= {lam_c:.4f}")
CHECK_CLOSE(lam_c, 8.0, 1e-12, "ex 11.19 Lambda = 8")
CHECK_CLOSE(kalata_u(8.0), u_c, 1e-12, "ex 11.19 u(8)")
a8, b8 = (float(v) for v in radar.kalata_gains(8.0))
disc = (2 - a8 - b8) ** 2 - 4 * (1 - a8)
CHECK(abs(disc) < 1e-12, "ex 11.19 double pole at Lambda = 8")
# 11.20
print(f"11.20 VRR(0.75, 0.5) = {vrr_position(0.75, 0.5):.4f}")
a_m, kg = ab_matrices(0.75, 0.5, 1.0)
CHECK_CLOSE(linalg.solve_discrete_lyapunov(a_m, kg @ kg.T)[0, 0], 2 / 3, 1e-10, "ex 11.20 Lyapunov")
# 11.21
need = optimize.brentq(lambda x: float(radar.alpha_beta_lag(5.0, 1.0, *radar.kalata_gains(x))) - 20.0, 1e-3, 10.0)
an, bn = (float(v) for v in radar.kalata_gains(need))
print(f"11.21 lag 20 m: Lambda = {need:.4f} (alpha = {an:.4f}, beta = {bn:.4f}), sigma_w >= {need * 10:.3f} m/s^2")
CHECK_CLOSE(5.0 * bn / need ** 2, 20.0, 1e-8, "ex 11.21")
# 11.22
a_i, b_i, _, _ = LAGS[0.1]
print(f"11.22 velocity lag a T (alpha/beta - 1/2) = {5 * (a_i / b_i - 0.5):.2f} m/s")
CHECK_CLOSE(5 * (a_i / b_i - 0.5), 20.0, 1e-9, "ex 11.22")
# 11.23
print(f"11.23 3 g = {3 * G0:.2f} m/s^2: sigma_w >= {3 * G0 / g1:.2f} m/s^2")
# 11.24
print(f"11.24 99.9 % gate {g999:.2f}, area ratio {g999 / GATE:.2f}; box gate 0.99^2 = {0.99 ** 2:.4f}")
# 11.26
print(f"11.26 d^2 = 9.21 at {math.sqrt(GATE * 100):.2f} m (axis 1), {math.sqrt(GATE * 4):.2f} m (axis 2)")
# 11.28
p35 = radar.m_of_n_probability(0.8, 3, 5)
print(f"11.28 3-of-5 at 0.8: {p35:.5f}")
CHECK_CLOSE(p35, 0.94208, 1e-12, "ex 11.28")
# 11.29
print(f"11.29 P_d = 0.8, K = 3: {mean_scans_markov(0.8, 3):.0f} scans")
CHECK_CLOSE(mean_scans_markov(0.8, 3), 155.0, 1e-9, "ex 11.29")
# 11.30
pf23 = radar.m_of_n_probability(1e-3, 2, 3)
print(f"11.30 1000 gates x {pf23:.4e} = {1000 * pf23:.4e} false tracks per scan; one per {1 / (1000 * pf23):.0f} scans")

# Numbers the chapter's prose derives from the outputs above (checked, not printed)
CHECK_CLOSE(math.log(1e-9 * 56.25 / 100) / math.log(0.64), 47.7, 0.1, "about 48 steps from 100 m^2 to 1e-9 of 56 m^2")
CHECK_CLOSE(emp[0, 0] / pk[0, 0] - 1, 0.018, 0.001, "MC position variance 1.8 % high")
CHECK_CLOSE(emp[1, 1] / pk[1, 1] - 1, 0.049, 0.001, "MC velocity variance 4.9 % high")
CHECK_CLOSE(emp[0, 1] / pk[0, 1] - 1, 0.05, 0.001, "MC covariance 5 % high")
CHECK_CLOSE(1 / math.sqrt(19800), 0.007, 0.0005, "s.e. of a correlation from 19800 samples")
CHECK_CLOSE(g1 * math.sqrt(156.25), 32.2, 0.05, "1-D 99 % gate half-width 32 m")
CHECK_CLOSE(TURN[0.1][4].max() / GATE, 306, 1, "smooth filter d^2 peaks at ~300 x gate")
CHECK_CLOSE(math.sqrt(125.25), 11.19, 0.005, "prediction std 11.2 m in Example 11.6")
CHECK_CLOSE(math.sqrt(55.6049), 7.457, 0.001, "updated std 7.5 m in Example 11.6")
CHECK_CLOSE(ka * 12, 6.67, 0.005, "position correction 6.67 m")
CHECK_CLOSE(kb * 12, 1.36, 0.005, "velocity correction 1.36 m/s")
CHECK_CLOSE(math.hypot(7.5, 10.0), 12.5, 1e-12, "innovation std = 7.5 and 10 in quadrature")
CHECK_CLOSE(1 - 0.079024 / 0.08, 0.012, 0.0005, "B-B beta 1.2 % lower at alpha = 0.36")
CHECK_CLOSE(5.1533e-09 / 5e-09 - 1, 0.03, 0.002, "difference alpha^4/32 to 3 % at alpha = 0.02")
CHECK_CLOSE(17.80 / 3.63, 4.9, 0.05, "over-confident filter errs five times its claim")
CHECK_CLOSE(radar.m_of_n_probability(1e-3, 2, 3) / radar.m_of_n_probability(1e-3, 3, 5), 300, 1, "3-of-5 lowers false tracks 300 x")
CHECK_CLOSE(-1 / math.log(0.8), 4.48, 0.005, "memory 4.5 updates")

sys.exit(book_finish(11))
