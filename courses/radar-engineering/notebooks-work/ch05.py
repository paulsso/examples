SLUG = "matched-filter"
TITLE = "The Matched Filter"
ANCHOR = "chapter-5--the-matched-filter"
INTRO = r"""
The matched filter's output SNR depends on the pulse's energy and nothing
else. This notebook sends four very different pulses of equal energy
through their matched filters, plots their autocorrelations, and measures
their output SNRs by Monte Carlo. It pulls an echo out of noise that hides
it sample by sample, plots the mismatch loss of an RC and an ideal low-pass
filter against `Bτ` with their optima, and measures the straddle loss of a
sampled matched-filter output. The last cell lets you build your own pulse.
"""

CELLS = [
    ("md", r"""
## Four pulses, one energy

The four pulses all have energy `E = 64` (noise power 1 per sample): a
rectangular pulse of 64 samples, a rectangular pulse of 16 samples at four
times the peak power, a linear-FM pulse with `BT = 16`, and a random-phase
code of 64 chips. Their matched-filter outputs (`radar.fft_correlate` of the
pulse with itself, the autocorrelation) have very different shapes, but
the same peak `E`. `radar.matched_filter_output_snr` measures each output
SNR over 4000 seeded noise draws, and all four land on
`10 log₁₀ 64 = 18.06 dB`. The lower panel buries the 64-sample rectangular
pulse in noise four times its power: invisible in the raw samples, a clear peak at the matched-filter
output.
"""),
    ("code", r"""
rng = np.random.default_rng(5)
_, chirp = radar.lfm_chirp(0.25, 64, 1.0)                      # B T = 0.25 x 64 = 16 at fs = 1
pulses = {
    "rectangular, 64 samples, amplitude 1": radar.rect_pulse(64, 1.0, 1.0),
    "rectangular, 16 samples, amplitude 2": radar.rect_pulse(16, 1.0, 2.0),
    "linear FM, 64 samples, BT = 16": chirp,
    "random-phase code, 64 chips": radar.phase_coded_pulse(np.exp(2j * np.pi * rng.random(64)), 1),
}
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
for i, (name, s) in enumerate(pulses.items()):
    y = radar.fft_correlate(s, s)
    lags = np.arange(len(y)) - (len(s) - 1)
    axes[0].plot(np.arange(len(s)), s.real - 5 * i, color=f"C{i}", drawstyle="steps-mid")
    axes[1].plot(lags, np.abs(y), color=f"C{i}", label=name)
axes[0].set(xlabel="sample", ylabel="Re s (offset)", title="the pulses (real parts): same energy, Σ|s|² = 64")
axes[0].set_yticks([])
axes[1].set(xlabel="lag (samples)", ylabel="|matched-filter output|", xlim=(-70, 70),
            title="matched-filter outputs: all peak at E = 64")
axes[1].legend(fontsize=8)
plt.tight_layout()
plt.show()

for name, s in pulses.items():
    snr, se = radar.matched_filter_output_snr(s, 1.0, 4000, rng)
    print(f"{name:40s} E = {radar.energy(s):5.1f}  output SNR {float(radar.db10(snr)):6.2f} dB "
          f"(+/- {float(radar.db10(1 + se / snr)):.2f})")
print(f"E/sigma^2 = 64 -> {float(radar.db10(64)):.2f} dB")

s = pulses["rectangular, 64 samples, amplitude 1"]
x = radar.complex_noise(500, 4.0, rng)                         # noise power 4: per-sample SNR -6 dB
x[200:264] += s
y = radar.fft_correlate(x, s)[len(s) - 1:]
fig, ax = plt.subplots(figsize=(12, 3))
ax.plot(np.abs(x) ** 2, color="0.6", lw=1, label="received |x|²")
ax.plot(np.abs(y) ** 2 / radar.energy(s), color="C3", lw=1.5, label="matched-filter output |y|²/E")
ax.axvline(200, color="k", ls=":", lw=1)
ax.set(xlabel="sample", ylabel="power", title="an echo at sample 200, noise power 4 per sample")
ax.legend(loc="upper right")
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Mismatch loss of a practical filter

An older receiver approximates the matched filter of a rectangular pulse by
a low-pass of 3-dB bandwidth `B`. `radar.rect_mismatch_efficiency(Bτ, kind)`
convolves the pulse with the filter on a fine grid and returns the
Cauchy–Schwarz efficiency `η`. The loss `−10 log₁₀ η` has a minimum:
`radar.optimum_mismatch` finds `Bτ = 0.400` with 0.89 dB for the RC filter,
and `Bτ = 1.371` with 0.84 dB for the brick-wall filter. A narrower filter
cannot let the output rise; a wider one admits more noise. The dashed curve
is the closed form `η_RC = 2(1 − e^{−x})²/x`, `x = πBτ`.
"""),
    ("code", r"""
bt = np.linspace(0.1, 3.0, 30)
loss_rc = [-float(radar.db10(radar.rect_mismatch_efficiency(b, "rc"))) for b in bt]
loss_id = [-float(radar.db10(radar.rect_mismatch_efficiency(b, "ideal"))) for b in bt]
fine = np.linspace(0.1, 3.0, 400)
x = np.pi * fine
closed = -radar.db10(2 * (1 - np.exp(-x)) ** 2 / x)
opt_rc, opt_id = radar.optimum_mismatch("rc"), radar.optimum_mismatch("ideal")

fig, ax = plt.subplots(figsize=(8.5, 4.5))
ax.plot(bt, loss_rc, "o", color="C0", ms=5, label="RC low-pass (simulated)")
ax.plot(fine, closed, "--", color="C0", lw=1, label="RC closed form")
ax.plot(bt, loss_id, "s-", color="C1", ms=4, lw=1, label="ideal low-pass (simulated)")
for (b, l), c in ((opt_rc, "C0"), (opt_id, "C1")):
    ax.plot(b, l, "*", color=c, ms=14, mec="k")
    ax.annotate(f"Bτ = {b:.3f}\n{l:.2f} dB", (b, l), xytext=(b + 0.08, l + 1.0), fontsize=9)
ax.set(xlabel="Bτ (two-sided 3-dB bandwidth × pulse length)", ylabel="mismatch loss (dB)", ylim=(0, 6),
       title="rectangular pulse through a non-matched filter")
ax.legend(loc="upper center")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Straddle loss

A digital receiver samples the matched-filter output every `Δ`, and the
target's peak falls between samples. For the rectangular pulse the output
is a triangle of half-width `τ`. `radar.straddle_loss_db` decimates a
finely sampled triangle at every sampling phase: the worst case is
−2.50 dB at `Δ = τ/2` and −6.02 dB at `Δ = τ`, and the averages over the
phases are −1.19 and −2.67 dB.
"""),
    ("code", r"""
tri = radar.fft_correlate(np.ones(1000), np.ones(1000))          # tau = 1000 fine samples
fig, ax = plt.subplots(figsize=(8.5, 4))
for i, frac in enumerate([0.25, 0.5, 1.0]):
    step = int(frac * 1000)
    per_phase = [float(radar.db20(np.abs(tri[p::step]).max() / np.abs(tri).max())) for p in range(step)]
    ax.plot(np.arange(step) / 1000, per_phase, color=f"C{i}", lw=2, label=f"Δ = {frac:g} τ")
    worst, mean = radar.straddle_loss_db(tri, step)
    print(f"Delta = {frac:4.2f} tau: worst {worst:6.2f} dB, mean {mean:6.2f} dB")
ax.set(xlabel="sampling phase (units of τ)", ylabel="largest sample re true peak (dB)",
       title="straddle loss of the rectangular pulse's matched output")
ax.legend()
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## Try this

Build your own pulse: any complex array works. Exercise 1 is a 13-chip
Barker code, whose matched filter gains `10 log₁₀ 13 = 11.14 dB` over a
single sample. Scale the amplitude, change the length, or give it a random
phase: only `Σ|s|²` sets the output SNR. Exercise 4 compares 1 kW for
10 μs with 10 kW for 1 μs; try them with `radar.rect_pulse`.
"""),
    ("code", r"""
my_pulse = radar.phase_coded_pulse(radar.barker_code(13), 1)
rng = np.random.default_rng(13)
snr, se = radar.matched_filter_output_snr(my_pulse, 1.0, 4000, rng)
print(f"E = {radar.energy(my_pulse):.1f}: output SNR {float(radar.db10(snr)):.2f} dB, "
      f"E/sigma^2 = {float(radar.db10(radar.energy(my_pulse))):.2f} dB")

fs = 1e6                                                       # 1 us samples
for p_w, t_s in ((1e3, 10e-6), (10e3, 1e-6)):
    s = radar.rect_pulse(t_s, fs, np.sqrt(p_w))
    print(f"{p_w / 1e3:4.0f} kW for {t_s * 1e6:4.0f} us: energy {radar.energy(s, 1 / fs) * 1e3:.0f} mJ, "
          f"range resolution {float(radar.pulse_range_resolution(t_s)):.1f} m")
"""),
]
