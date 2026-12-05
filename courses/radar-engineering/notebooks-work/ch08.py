SLUG = "doppler-processing"
TITLE = "Doppler Processing"
ANCHOR = "chapter-8--doppler-processing"
INTRO = r"""
A pulsed radar measures Doppler from pulse to pulse, as a phase rate in
slow time. This notebook builds slow-time samples from a range history
alone and shows how a low PRF aliases them, down to a blind speed. It plots
the two- and three-pulse MTI cancellers over a clutter spectrum, forms a
range–Doppler map of three targets and a strong clutter ridge with and
without a taper, and ends with staggered PRFs that unfold an aliased
Doppler shift.
"""

CELLS = [
    ("md", r"""
## Doppler as a phase rate, and its aliases

`radar.slow_time_samples` gives the echo phasor of one range gate at
`R₀ − v·m/PRF` for pulses `m = 0, 1, …`. No Doppler shift is put in by
hand: a 30 m/s target at 10 GHz advances the phase at `f_d = 2v/λ`,
2001.38 Hz (`radar.doppler_shift`). At a 20 kHz PRF the samples trace the
rotation densely. At 1 kHz the same target is within 0.02 m/s of the second
blind speed, 29.98 m/s (`radar.blind_speed`), and folds to 1.385 Hz
(`radar.fold_doppler`): to the radar it looks nearly stationary.
"""),
    ("code", r"""
f0, v = 10e9, 30.0
fd = float(radar.doppler_shift(v, f0))
t_fine = np.linspace(0, 4e-3, 4000)
fig, ax = plt.subplots(figsize=(11, 3.8))
ax.plot(t_fine * 1e3, np.cos(2 * np.pi * fd * t_fine), color="0.75", lw=1, label="continuous phase rate f_d")
for i, (prf, n) in enumerate([(20e3, 80), (1e3, 5)]):
    x = radar.slow_time_samples(1000.0, v, f0, prf, n)
    x = x / x[0]                                              # start at phase 0
    ax.plot(np.arange(n) / prf * 1e3, x.real, "o" if prf < 5e3 else ".", color=f"C{i}", ms=8 if prf < 5e3 else 5,
            label=f"PRF {prf / 1e3:g} kHz")
ax.set(xlabel="slow time (ms)", ylabel="Re (echo phasor)", title="30 m/s at 10 GHz, sampled pulse to pulse")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3)
plt.tight_layout()
plt.show()

print(f"f_d = {fd:.2f} Hz; PRF 1 kHz: blind speeds {radar.blind_speed(f0, 1e3, 1):.2f} and "
      f"{radar.blind_speed(f0, 1e3, 2):.2f} m/s; folded Doppler {float(radar.fold_doppler(fd, 1e3)):.3f} Hz")
"""),
    ("md", r"""
## MTI cancellers against moving clutter

`radar.mti_response(f, prf, n)` computes `|Σ w_j e^{−i2πfj/PRF}|` from the
binomial weights `radar.mti_weights(n)`. The two-pulse canceller is
`2|sin(πf/PRF)|`, the three-pulse its square. Both null zero Doppler and
every multiple of the PRF, the blind speeds. The grey area is a Gaussian
clutter spectrum of `σ_f = 10 Hz`. `radar.mti_improvement_factor` gives
the signal-to-clutter gain averaged over target Dopplers: 27.05 dB for two
pulses and 51.10 dB for three. On the right, the improvement falls as the
clutter widens, by about 6 dB (two pulses) and 12 dB (three pulses) per
doubling of `σ_f`.
"""),
    ("code", r"""
prf = 1e3
f = np.linspace(-1.5 * prf, 1.5 * prf, 3001)
sigma_f = 10.0
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
clutter = np.exp(-f**2 / (2 * sigma_f**2))
axes[0].fill_between(f, radar.db10(np.maximum(clutter, 1e-10)), -80, color="0.8", label="clutter spectrum, σ_f = 10 Hz")
for i, n in enumerate([2, 3]):
    axes[0].plot(f, radar.db20(np.maximum(radar.mti_response(f, prf, n), 1e-5)), color=f"C{i}", lw=2,
                 label=f"{n}-pulse canceller")
axes[0].set(xlabel="Doppler (Hz)", ylabel="|H(f)| (dB)", ylim=(-80, 15), title="PRF 1 kHz: nulls at multiples of the PRF")
axes[0].legend(loc="lower left", fontsize=9)

sig = np.logspace(0, 2, 60)
for i, n in enumerate([2, 3]):
    i_f = [radar.db10(radar.mti_improvement_factor(n, s, prf)) for s in sig]
    axes[1].semilogx(sig, i_f, color=f"C{i}", lw=2, label=f"{n}-pulse, exact")
axes[1].semilogx(sig, radar.db10(prf**2 / (2 * np.pi**2 * sig**2)), "k:", lw=1, label="PRF²/(2π²σ_f²)")
axes[1].semilogx(sig, radar.db10(prf**4 / (8 * np.pi**4 * sig**4)), "k--", lw=1, label="PRF⁴/(8π⁴σ_f⁴)")
axes[1].set(xlabel="clutter spectral width σ_f (Hz)", ylabel="improvement factor (dB)", title="MTI improvement factor")
axes[1].legend()
for ax in axes:
    ax.grid(alpha=0.3, which="both")
plt.tight_layout()
plt.show()

for n in (2, 3):
    print(f"{n}-pulse canceller, sigma_f = 10 Hz: I = {float(radar.db10(radar.mti_improvement_factor(n, 10.0, prf))):.2f} dB")
"""),
    ("md", r"""
## A range–Doppler map

The worked example's scene: 64 pulses at a 10 kHz PRF, 128 range gates,
noise power 0.01, and three targets, +30 m/s in gate 20, −50 m/s in
gate 45 and +120 m/s in gate 70. `radar.range_doppler_map` takes an FFT
over slow time in every gate, with Doppler bins 156.25 Hz (2.342 m/s)
wide and an unambiguous span of ±74.95 m/s. The 120 m/s target folds to
−29.90 m/s and appears to recede. Here a ridge of strong, slightly moving
clutter (`radar.gaussian_clutter`, 40 dB above the noise) is added at zero
Doppler in every gate. Without a taper (right) its Doppler sidelobes smear
across the whole map; the Hann taper (left) confines it.
"""),
    ("code", r"""
prf2, n_p, n_r = 10e3, 64, 128
lam = float(radar.wavelength(f0))
rng = np.random.default_rng(80)
cube = radar.complex_noise((n_p, n_r), 0.01, rng)
targets = [(20, 30.0, 1.0), (45, -50.0, 0.5), (70, 120.0, 1.0)]
for gate, vel, amp in targets:
    cube[:, gate] += radar.slow_time_samples(gate * 15.0, vel, f0, prf2, n_p, amp)
cube += radar.gaussian_clutter(n_p, n_r, 20.0, prf2, power=100.0, rng=rng).T

fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True, layout="constrained")
for ax, (win, title) in zip(axes, [("hann", "Hann taper"), (None, "no taper")]):
    freqs, rd = radar.range_doppler_map(cube, prf2, window=win)
    p = radar.db20(np.abs(rd) / np.abs(rd).max())
    im = ax.pcolormesh(np.arange(n_r), freqs * lam / 2, p, vmin=-60, vmax=0, cmap="viridis", shading="auto")
    ax.set(xlabel="range gate", title=title)
    for gate, vel, _ in targets:
        ax.plot(gate, float(radar.fold_doppler(radar.doppler_shift(vel, f0), prf2)) * lam / 2, "o",
                mfc="none", mec="w", ms=12)
axes[0].set_ylabel("radial velocity (m/s)")
fig.colorbar(im, ax=axes, label="dB re map peak")
plt.show()

freqs, rd = radar.range_doppler_map(cube, prf2)
moving = np.abs(freqs * lam / 2) > 5.0                         # skip the clutter ridge
for gate, vel, _ in targets:
    fold = float(radar.fold_doppler(radar.doppler_shift(vel, f0), prf2)) * lam / 2
    peak = freqs[moving][np.argmax(np.abs(rd[moving, gate]))] * lam / 2
    print(f"gate {gate}: true {vel:+7.2f} m/s, folded {fold:+7.2f} m/s, map peak {peak:+7.2f} m/s")
"""),
    ("md", r"""
## Try this: staggered PRFs

One PRF only knows `f_d` modulo the PRF. Measure at 7 and 8 kHz and the two
residues fix `f_d` up to 56 kHz, 839.4 m/s. `radar.resolve_doppler_ambiguity`
searches the unfoldings of the first PRF for the one that fits the others
best; `radar.chinese_remainder` does the same in integer units. In the
worked example, 600 m/s is seen at 5.0277 and 0.0277 kHz and unfolded to
600.00 m/s. Change `v`, the PRFs, or add a third PRF.
"""),
    ("code", r"""
v = 600.0
prfs = [7e3, 8e3]
fd = float(radar.doppler_shift(v, f0))
apparent = [fd % p for p in prfs]
f_res = radar.resolve_doppler_ambiguity(apparent, prfs, 56e3)
print(f"true f_d {fd / 1e3:.4f} kHz; seen as " + ", ".join(f"{a / 1e3:.4f} kHz" for a in apparent)
      + f"; unfolded {f_res / 1e3:.4f} kHz = {f_res * lam / 2:.2f} m/s")
print("CRT in 1 kHz units: x = 5 mod 7, 0 mod 8 ->", radar.chinese_remainder([5, 0], [7, 8]))
print("Exercise 4: x = 2 mod 9, 3 mod 10 ->", radar.chinese_remainder([2, 3], [9, 10]), "kHz")
"""),
]
