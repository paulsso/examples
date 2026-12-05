SLUG = "tracking"
TITLE = "Tracking"
ANCHOR = "chapter-11--tracking"
INTRO = r"""
A tracker turns detections into trajectories. This notebook watches the
constant-velocity Kalman filter's gain converge to the steady-state α–β
pair of the Riccati equation, compares Kalata's closed form with the older
Benedict–Bordner rule, and checks the filter's claimed covariance against a
seeded Monte Carlo. It then follows a target through a 5 m/s² turn with a
well-tuned and an over-smoothed filter, with the chi-square gate on the
innovations. The last cell explores the lag behind a manoeuvre and M-of-N
track confirmation.
"""

CELLS = [
    ("md", r"""
## From the Kalman gain to an α–β filter

`radar.cv_model(T, σ_w, σ_v)` builds the constant-velocity model with
`T = 1 s`, `σ_w = 1 m/s²` and `σ_v = 10 m`, a tracking index
`Λ = σ_w T²/σ_v = 0.1` (`radar.tracking_index`). Left: starting from a
vague `P₀ = diag(10⁶, 10⁴)`, `radar.kalman_predict` and
`radar.kalman_update` drive the gain to the constant pair of
`radar.steady_state_kalman`, `α = 0.36`, `β = 0.08`. The gain settles
quickly; in the worked example `P` itself reaches the Riccati solution to
10⁻⁹ in 51 steps. Right: Kalata's closed form `radar.kalata_gains(Λ)` for every
tracking index, and `β` against `α` for the Kalman relation and for
Benedict–Bordner's `α²/(2 − α)` (`radar.benedict_bordner_beta`), which
agrees closely for small `α`.
"""),
    ("code", r"""
T, sw, sv = 1.0, 1.0, 10.0
F, H, Q, R = radar.cv_model(T, sw, sv)
k_ss, p_pred_ss, p_upd_ss = radar.steady_state_kalman(F, H, Q, R)
x, P = np.zeros(2), np.diag([1e6, 1e4])
gains = []
for step in range(80):
    x, P = radar.kalman_predict(x, P, F, Q)
    x, P, nu, S, K = radar.kalman_update(x, P, np.array([0.0]), H, R)
    gains.append((K[0, 0], T * K[1, 0]))
gains = np.array(gains)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
axes[0].plot(gains[:, 0], lw=2, label="α_k = K₁")
axes[0].plot(gains[:, 1], lw=2, label="β_k = T K₂")
axes[0].axhline(k_ss[0, 0], color="C0", ls=":")
axes[0].axhline(T * k_ss[1, 0], color="C1", ls=":")
axes[0].set(xlabel="step k", ylabel="gain", ylim=(0, 1.05), title="Kalman gain → steady state (dotted)")
axes[0].legend()

lam = np.logspace(-3, 2, 300)
a, b = radar.kalata_gains(lam)
axes[1].semilogx(lam, a, lw=2, label="α(Λ)")
axes[1].semilogx(lam, b, lw=2, label="β(Λ)")
axes[1].plot(0.1, 0.36, "o", color="C0")
axes[1].plot(0.1, 0.08, "o", color="C1")
axes[1].set(xlabel="tracking index Λ = σ_w T²/σ_v", ylabel="gain", title="Kalata: the steady-state pair")
inset = axes[1].inset_axes([0.08, 0.48, 0.36, 0.42])
alpha = np.linspace(0.01, 0.99, 200)
inset.plot(alpha, 2 * (2 - alpha) - 4 * np.sqrt(1 - alpha), lw=1.5, label="Kalman")
inset.plot(alpha, radar.benedict_bordner_beta(alpha), lw=1, ls="--", label="B–B")
inset.set_xlabel("α", fontsize=8)
inset.set_ylabel("β", fontsize=8)
inset.tick_params(labelsize=7)
inset.legend(fontsize=7)
axes[1].legend(loc="lower right")
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

print(f"Lambda = {radar.tracking_index(T, sw, sv):.2f}: Riccati alpha = {k_ss[0, 0]:.6f}, beta = {T * k_ss[1, 0]:.6f}; "
      f"Kalata {tuple(round(float(v), 6) for v in radar.kalata_gains(0.1))}")
print(f"steady filtered position std = {np.sqrt(p_upd_ss[0, 0]):.3f} m = sqrt(alpha) sigma_v")
"""),
    ("md", r"""
## Is the filter honest? A Monte Carlo check

The filter's `P` is a claim about its own errors. Here 2000 seeded
trajectories with random piecewise-constant accelerations are tracked for
60 steps, all at once (`kalman_predict` and `kalman_update` take many runs
as rows). The empirical variance of the position error follows the
filter's `P₁₁` down to its steady value `α σ_v²` = 36 m² (6 m against
10 m measurements), and the normalized estimation error squared (NEES)
averages 2, the number of state components. The worked example finds
2.04 with 4000 runs.
"""),
    ("code", r"""
rng = np.random.default_rng(11)
runs, steps = 2000, 60
P = np.diag([1e6, 1e4])
xh = np.tile([0.0, 50.0], (runs, 1))                           # every run starts from the same estimate ...
truth = xh + rng.standard_normal((runs, 2)) * np.sqrt(np.diag(P))  # ... and a truth drawn from P0
var_pos, p11, nees = [], [], []
G = np.array([T * T / 2, T])
for k in range(steps):
    truth = truth @ F.T + np.outer(sw * rng.standard_normal(runs), G)
    z = truth[:, :1] + sv * rng.standard_normal((runs, 1))
    xh, P = radar.kalman_predict(xh, P, F, Q)
    xh, P, nu, S, K = radar.kalman_update(xh, P, z, H, R)
    err = truth - xh
    var_pos.append(np.mean(err[:, 0] ** 2))
    p11.append(P[0, 0])
    nees.append(np.mean(np.einsum("ri,ij,rj->r", err, np.linalg.inv(P), err)))

fig, axes = plt.subplots(1, 2, figsize=(12, 4))
axes[0].plot(var_pos, "o", ms=3, label="Monte Carlo position error variance")
axes[0].plot(p11, lw=2, label="filter P₁₁")
axes[0].axhline(36, color="0.5", ls=":", lw=1)
axes[0].set(xlabel="step", ylabel="m²", title="claimed vs actual position error")
axes[0].legend()
axes[1].plot(nees, "o-", ms=3, lw=1)
axes[1].axhline(2, color="0.3", ls="--", lw=1)
axes[1].fill_between([0, steps], 2 - 3 * np.sqrt(4 / runs), 2 + 3 * np.sqrt(4 / runs), color="0.85")
axes[1].set(xlabel="step", ylabel="mean NEES", ylim=(1.5, 2.5), title="consistency: mean NEES ≈ 2 (band: 3 s.e.)")
for ax in axes:
    ax.grid(alpha=0.3, which="both")
plt.tight_layout()
plt.show()
print(f"last step: position variance {var_pos[-1]:.2f} m^2 (P: {p11[-1]:.2f}), mean NEES {nees[-1]:.3f}")
"""),
    ("md", r"""
## A track through a manoeuvre

A target flies at 200 m/s, turns at 5 m/s² for 40 s, then flies straight
again. Each axis is measured every second with `σ_v = 10 m` and tracked by
its own constant-velocity filter. The filter tuned with `σ_w = 1 m/s²`
(`Λ = 0.1`) follows the turn with a lag of tens of metres; tuned ten times
smoother (`Λ = 0.01`) it averages the noise better on the straight legs but
falls hundreds of metres behind in the turn. The right panel shows the
squared Mahalanobis distance of each 2-D innovation (`radar.mahalanobis2`)
against the 99 % gate `radar.chi2_gate(0.99, 2)` = 9.21. The gate assumes
the model is right, so in the turn both filters' innovations leave it: the
tuned filter's by a few times the threshold, the smooth filter's by
hundreds of times, and until long after the turn has ended. A real tracker
would lose the target or grab a wrong detection.
"""),
    ("code", r"""
rng = np.random.default_rng(12)
n_steps, turn = 160, (50, 90)
pos, vel = np.zeros(2), np.array([200.0, 0.0])
track = []
for k in range(n_steps):
    acc = 5.0 * np.array([-vel[1], vel[0]]) / np.linalg.norm(vel) if turn[0] <= k < turn[1] else np.zeros(2)
    pos = pos + vel * T + 0.5 * acc * T**2
    vel = vel + acc * T
    track.append(pos.copy())
track = np.array(track)
meas = track + sv * rng.standard_normal(track.shape)
gate = radar.chi2_gate(0.99, 2)

results = {}
for sw_try in (1.0, 0.1):
    F_, H_, Q_, R_ = radar.cv_model(T, sw_try, sv)
    xh = np.array([[meas[1, 0], meas[1, 0] - meas[0, 0]], [meas[1, 1], meas[1, 1] - meas[0, 1]]])  # rows: x, y axes
    P = np.array([[sv**2, sv**2 / T], [sv**2 / T, 2 * sv**2 / T**2]])
    est, d2 = [track[0], track[1]], [np.nan, np.nan]
    for k in range(2, n_steps):
        xh, P = radar.kalman_predict(xh, P, F_, Q_)
        xh, P, nu, S, K = radar.kalman_update(xh, P, meas[k][:, None], H_, R_)
        d2.append(float(radar.mahalanobis2(nu[:, 0], S[0, 0] * np.eye(2))))
        est.append(xh[:, 0].copy())
    results[sw_try] = (np.array(est), np.array(d2))

fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
axes[0].plot(track[:, 0] / 1e3, track[:, 1] / 1e3, "k-", lw=1, label="truth")
axes[0].plot(meas[:, 0] / 1e3, meas[:, 1] / 1e3, ".", color="0.6", ms=3, label="measurements")
for i, (sw_try, (est, d2)) in enumerate(results.items()):
    lam_i = radar.tracking_index(T, sw_try, sv)
    axes[0].plot(est[:, 0] / 1e3, est[:, 1] / 1e3, color=f"C{i}", lw=1.5, label=f"Λ = {lam_i:g}")
    axes[1].plot(np.linalg.norm(est - track, axis=1), color=f"C{i}", lw=1.2, label=f"Λ = {lam_i:g}")
    axes[2].semilogy(d2, ".", color=f"C{i}", ms=4, label=f"Λ = {lam_i:g}")
axes[0].set(xlabel="x (km)", ylabel="y (km)", title="a 5 m/s² turn", aspect="equal")
axes[0].legend(fontsize=8)
for ax in axes[1:]:
    ax.axvspan(*turn, color="0.92")
axes[1].set(xlabel="time (s)", ylabel="position error (m)", title="error (grey: the turn)")
axes[1].legend()
axes[2].axhline(gate, color="C3", ls="--", lw=1, label=f"99 % gate {gate:.2f}")
axes[2].set(xlabel="time (s)", ylabel="d² = νᵀS⁻¹ν", ylim=(1e-3, 1e4), title="innovations against the gate")
axes[2].legend(fontsize=8)
plt.tight_layout()
plt.show()

for sw_try, (est, d2) in results.items():
    in_turn = slice(turn[0] + 10, turn[1])
    print(f"sigma_w = {sw_try:3.1f}: mean error in the turn {np.mean(np.linalg.norm(est - track, axis=1)[in_turn]):6.1f} m, "
          f"on the last leg {np.mean(np.linalg.norm(est - track, axis=1)[-30:]):5.1f} m; "
          f"innovations outside the gate: {int(np.sum(np.array(d2[2:]) > gate))} of {n_steps - 2}")
"""),
    ("md", r"""
## Try this: lag and confirmation

Against a constant acceleration `a`, the steady α–β filter lags by
`aT²(1 − α)/β` (`radar.alpha_beta_lag`): 40 m for `Λ = 0.1` and 465.87 m
for `Λ = 0.01` at 5 m/s². Exercise 3 asks for the process noise that
keeps the lag within 20 m: `Λ = 0.1847`. Change `accel` or the target lag.
Then try track confirmation with `radar.m_of_n_probability`: 2-of-3 logic
passes a real target at `P_d = 0.9` with probability 0.972 and a noise gate
at `10⁻³` with only `3 × 10⁻⁶`.
"""),
    ("code", r"""
from scipy.optimize import brentq

accel, max_lag = 5.0, 20.0
lam = np.logspace(-3, 1, 200)
a, b = radar.kalata_gains(lam)
lag = radar.alpha_beta_lag(accel, T, a, b)
lam_req = brentq(lambda l: radar.alpha_beta_lag(accel, T, *radar.kalata_gains(l)) - max_lag, 1e-3, 10)
plt.figure(figsize=(7, 4))
plt.loglog(lam, lag, lw=2)
plt.axhline(max_lag, color="0.5", ls=":")
plt.axvline(lam_req, color="C3", ls="--", lw=1)
plt.xlabel("tracking index Λ")
plt.ylabel(f"steady lag at {accel:g} m/s² (m)")
plt.grid(alpha=0.3, which="both")
plt.show()
print(f"lag <= {max_lag:g} m needs Lambda >= {lam_req:.4f}, sigma_w >= {lam_req * sv / T**2:.3f} m/s^2")
for lam_i in (0.1, 0.01):
    print(f"Lambda = {lam_i}: lag {float(radar.alpha_beta_lag(accel, T, *radar.kalata_gains(lam_i))):.2f} m")
for p in (0.9, 0.8, 1e-3):
    print(f"p = {p:g}: 2-of-3 {radar.m_of_n_probability(p, 2, 3):.4g}, 3-of-5 {radar.m_of_n_probability(p, 3, 5):.5g}")
"""),
]
