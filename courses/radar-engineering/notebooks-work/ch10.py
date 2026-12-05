SLUG = "phased-arrays"
TITLE = "Phased Arrays and Beamforming"
ANCHOR = "chapter-10--phased-arrays-and-beamforming"
INTRO = r"""
A phased array steers its beam with phase shifts and shapes it with
amplitude weights. This notebook plots the beam of a 16-element,
half-wavelength array steered to 0°, 30° and 60°, shows the grating lobe
that appears when the elements are too far apart, and trades sidelobes for
beamwidth with a Taylor taper. It then places a 40 dB jammer in a sidelobe
and lets MVDR (Capon) weights null it, with the exact covariance and with
32 estimated snapshots. The last cell explores monopulse angle estimation.
"""

CELLS = [
    ("md", r"""
## Steering and scan broadening

`radar.array_factor(θ, w, d/λ, θ₀)` sums the element phasors with the
steering phases of `θ₀`; for uniform weights it equals the closed form
`sin(Nψ/2)/(N sin(ψ/2))` (`radar.uniform_array_factor`). In `sin θ` the
pattern only moves as the beam is steered, but in angle it widens as
`1/cos θ₀`. `radar.array_beamwidth` root-finds the exact half-power width:
6.359° at broadside, 7.349° at 30° and 12.993° at 60°, where the
`0.886λ/(Nd cos θ₀)` rule is 2.4 % narrow. With only 16 elements the first
sidelobe is −13.15 dB rather than the large-`N` −13.26 dB.
"""),
    ("code", r"""
n, d = 16, 0.5
w_uni = np.ones(n)
theta = np.radians(np.linspace(-90, 90, 3601))
fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
for i, th0 in enumerate([0, 30, 60]):
    af = radar.array_factor(theta, w_uni, d, np.radians(th0))
    axes[0].plot(np.degrees(theta), radar.db20(np.maximum(np.abs(af), 1e-4)), color=f"C{i}", lw=1.5,
                 label=f"steered to {th0}°")
    axes[1].plot(np.sin(theta) - np.sin(np.radians(th0)), radar.db20(np.maximum(np.abs(af), 1e-4)), color=f"C{i}",
                 lw=1.5)
axes[0].set(xlabel="θ (deg)", ylabel="|AF| (dB)", ylim=(-50, 3), title="N = 16, d = λ/2: beams in angle")
axes[1].set(xlabel="sin θ − sin θ₀", ylabel="|AF| (dB)", ylim=(-50, 3), xlim=(-1, 1),
            title="the same beams in sin θ: one shape, shifted")
axes[0].legend()
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

for th0 in (0, 30, 60):
    bw = np.degrees(radar.array_beamwidth(w_uni, d, np.radians(th0)))
    rule = np.degrees(0.886 / (n * d * np.cos(np.radians(th0))))
    print(f"scan {th0:2d} deg: exact HPBW {bw:.3f} deg, 0.886 lam/(N d cos th0) = {rule:.3f} deg")
print(f"peak sidelobe, N = 16: {radar.array_peak_sidelobe_db(w_uni):.2f} dB")
"""),
    ("md", r"""
## Grating lobes and tapers

Left: with 0.7λ spacing and the beam steered to 45°, the array samples the
aperture too sparsely and a full copy of the main beam appears at
`sin θ = sin 45° − λ/d`, −46.18° (`radar.grating_lobe_directions`). The
grating-free scan limit for 0.7λ is 25.38°
(`radar.max_scan_without_grating_lobes`); half-wavelength spacing is safe
to endfire. Right: a Taylor taper (`radar.taylor_weights`, −30 dB,
`n̄ = 5`) holds the near sidelobes at −30.01 dB, for a beam 1.266 times
wider (8.049°) and a taper loss of 0.68 dB (`radar.array_taper_efficiency`).
"""),
    ("code", r"""
fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
th0 = np.radians(45)
for i, dd in enumerate([0.5, 0.7]):
    af = radar.array_factor(theta, w_uni, dd, th0)
    axes[0].plot(np.degrees(theta), radar.db20(np.maximum(np.abs(af), 1e-4)), color=f"C{i}", lw=1.5,
                 label=f"d = {dd} λ")
for g in radar.grating_lobe_directions(0.7, th0):
    axes[0].axvline(np.degrees(g), color="C3", ls=":", lw=1.2)
axes[0].set(xlabel="θ (deg)", ylabel="|AF| (dB)", ylim=(-50, 3), title="steered to 45°: the grating lobe")
axes[0].legend(loc="lower left")

w_tay = radar.taylor_weights(n, 30.0, 5)
for i, (name, w) in enumerate([("uniform", w_uni), ("Taylor −30 dB, n̄ = 5", w_tay)]):
    af = radar.array_factor(theta, w, d)
    axes[1].plot(np.degrees(theta), radar.db20(np.maximum(np.abs(af), 1e-4)), color=f"C{i}", lw=1.5, label=name)
axes[1].axhline(-30, color="0.5", ls=":", lw=1)
axes[1].set(xlabel="θ (deg)", ylabel="|AF| (dB)", ylim=(-60, 3), xlim=(-90, 90), title="broadside: uniform vs Taylor")
axes[1].legend(loc="upper right", fontsize=9)
inset = axes[1].inset_axes([0.03, 0.62, 0.25, 0.33])
inset.stem(np.arange(n), w_tay / w_tay.max(), basefmt=" ")
inset.set(xticks=[], yticks=[], title="weights", ylim=(0, 1.1))
for ax in axes:
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

print(f"grating lobe: {np.degrees(radar.grating_lobe_directions(0.7, th0)[0]):.2f} deg; "
      f"scan limit for 0.7 lam: {np.degrees(radar.max_scan_without_grating_lobes(0.7)):.2f} deg")
print(f"Taylor: peak sidelobe {radar.array_peak_sidelobe_db(w_tay):.2f} dB, HPBW "
      f"{np.degrees(radar.array_beamwidth(w_tay, d)):.3f} deg, taper loss "
      f"{-float(radar.db10(radar.array_taper_efficiency(w_tay))):.2f} dB")
"""),
    ("md", r"""
## An MVDR null on a jammer

A jammer at 20° with a jammer-to-noise ratio of 40 dB per element
(`radar.interference_covariance`). Uniform weights pointed at broadside
leave a −20.91 dB sidelobe on it, and the output SINR
(`radar.output_sinr`) collapses to −19.09 dB. The MVDR weights
`radar.mvdr_weights(R, a)` keep unit gain at broadside and put a −124.9 dB
null on the jammer, keeping 12.006 dB of SINR against 12.04 dB with no
jammer. In practice `R` is estimated from snapshots. With `K = 2N = 32`
snapshots (sample-matrix inversion) the null is shallower and the
sidelobes rise; on average such a beamformer keeps 18/33 = 0.5455 of the optimal
SINR (Reed–Mallett–Brennan: `radar.smi_mean_sinr_loss`).
"""),
    ("code", r"""
jam = np.radians(20)
cov = radar.interference_covariance(n, d, jam, 40.0)
a0 = radar.ula_steering_vector(n, d, 0.0)
w_mvdr = radar.mvdr_weights(cov, a0)

rng = np.random.default_rng(10)
k = 2 * n
chol = np.linalg.cholesky(cov)
snap = radar.complex_noise((k, n), 1.0, rng) @ chol.T          # K signal-free snapshots
r_hat = snap.T @ snap.conj() / k
w_smi = radar.mvdr_weights(r_hat, a0)

steer = radar.ula_steering_vector(n, d, theta)
fig, ax = plt.subplots(figsize=(10, 4.5))
for i, (name, w) in enumerate([("uniform", a0 / n), ("MVDR, exact R", w_mvdr), (f"MVDR, {k} snapshots (SMI)", w_smi)]):
    resp = np.abs(steer @ w.conj())
    ax.plot(np.degrees(theta), radar.db20(np.maximum(resp, 1e-7)), color=f"C{i}", lw=1.5,
            label=f"{name}: SINR {float(radar.db10(radar.output_sinr(w, a0, cov))):.2f} dB")
ax.axvline(20, color="C3", ls=":", lw=1.2)
ax.text(21, -10, "jammer, 40 dB", color="C3")
ax.set(xlabel="θ (deg)", ylabel="beam response (dB)", ylim=(-90, 5), title="16 elements, look direction broadside")
ax.legend(loc="lower left", fontsize=9)
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

a_j = radar.ula_steering_vector(n, d, jam)
for name, w in [("uniform", a0 / n), ("MVDR", w_mvdr), ("SMI", w_smi)]:
    print(f"{name:8s}: response at 20 deg {float(radar.db20(abs(np.vdot(w, a_j)))):8.2f} dB, "
          f"SINR {float(radar.db10(radar.output_sinr(w, a0, cov))):7.3f} dB")
print(f"no jammer: 10 log10 N = {10 * np.log10(n):.4f} dB; RMB mean SINR ratio for K = {k}: "
      f"{radar.smi_mean_sinr_loss(n, k):.4f}")
"""),
    ("md", r"""
## Try this: monopulse

Split the array in halves and form `Σ = R + L` and `Δ = R − L`
(`radar.monopulse_ratio`). The ratio is `i tan(Nψ/4)`: zero on boresight,
odd, and independent of the echo's amplitude, so one pulse measures the
angle. At 1° off broadside it is 0.2229i, and `radar.monopulse_angle`
inverts it back to 1° (Exercise 2). Change `n`, the spacing or the
steering angle, or add noise to the ratio and see how the angle error grows
away from boresight.
"""),
    ("code", r"""
n_mp, d_mp, th0_mp = 16, 0.5, np.radians(0.0)
off = np.radians(np.linspace(-4, 4, 401))
ratio = radar.monopulse_ratio(th0_mp + off, n_mp, d_mp, th0_mp)
plt.figure(figsize=(8, 4))
plt.plot(np.degrees(off), ratio.imag, lw=2, label="Im Δ/Σ")
plt.plot(np.degrees(off), ratio.real, lw=1, ls="--", label="Re Δ/Σ")
plt.axvspan(-np.degrees(radar.array_beamwidth(np.ones(n_mp), d_mp, th0_mp)) / 2,
            np.degrees(radar.array_beamwidth(np.ones(n_mp), d_mp, th0_mp)) / 2, color="0.9", label="half-power beam")
plt.ylim(-3, 3)
plt.xlabel("angle off the beam (deg)")
plt.ylabel("monopulse ratio")
plt.legend()
plt.show()
r1 = radar.monopulse_ratio(np.radians(1.0), n_mp, d_mp, th0_mp)
print(f"1 deg: Delta/Sigma = {r1.imag:.4f} i, recovered angle "
      f"{np.degrees(radar.monopulse_angle(r1, n_mp, d_mp, th0_mp)):.6f} deg")
"""),
]
