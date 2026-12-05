SLUG = "noise-detection"
TITLE = "Noise and Detection"
ANCHOR = "chapter-4--noise-and-detection"
INTRO = r"""
Detection is a threshold on the envelope, set by the false-alarm
probability. This notebook draws the Rayleigh and Rice densities over
histograms of simulated envelopes, with the Neyman–Pearson threshold
between them. It plots receiver operating characteristic (ROC) curves and
detection curves with Monte Carlo points, compares the exact (Marcum)
required SNR with Albersheim's formula across `P_fa`, and shows what
coherent and noncoherent integration of ten pulses gain. The last cell
reorders a receiver cascade and computes its noise figure with Friis's
formula and a simulation.
"""

CELLS = [
    ("md", r"""
## Noise, signal plus noise, and the threshold

Complex noise with variance `σ² = 1` per quadrature has a Rayleigh
envelope; add a steady phasor of amplitude `A` and the envelope is Rice
(`radar.rician_pdf`). For `P_fa = 10⁻⁶` the threshold
`radar.envelope_threshold` is 5.2565σ. The shaded areas are the two
probabilities: the Rayleigh tail beyond the threshold is `P_fa`, the Rice
tail is `P_d = Q₁(A/σ, T/σ)` (`radar.marcum_q`). With `A = 3σ` only
0.016545 of the echoes cross. Raise `A` and watch the Rice density slide
over the threshold. The histograms are 200,000 seeded samples.
"""),
    ("code", r"""
rng = np.random.default_rng(4)
sigma = 1.0
T = float(radar.envelope_threshold(1e-6, sigma))
r = np.linspace(0, 10, 1001)
fig, ax = plt.subplots(figsize=(9, 4.5))
for i, A in enumerate([0.0, 3.0, 6.0]):
    env = np.abs(A + radar.complex_noise(200_000, 2 * sigma**2, rng))
    ax.hist(env, bins=120, range=(0, 10), density=True, color=f"C{i}", alpha=0.25)
    p = radar.rician_pdf(r, A, sigma)
    ax.plot(r, p, color=f"C{i}", lw=2,
            label=f"A = {A:g}σ: P(r > T) = {float(radar.marcum_q(A / sigma, T / sigma)):.4g}")
    ax.fill_between(r[r >= T], p[r >= T], color=f"C{i}", alpha=0.5)
ax.axvline(T, color="k", ls="--", lw=1)
ax.text(T + 0.1, 0.55, f"T = {T:.4f}σ\n(P_fa = 1e-6)", fontsize=9)
ax.set(xlabel="envelope r / σ", ylabel="probability density", title="Rayleigh (A = 0) and Rice densities")
ax.legend()
plt.tight_layout()
plt.show()
"""),
    ("md", r"""
## ROC and detection curves

Left: receiver operating characteristics, `P_d` against `P_fa` for fixed
single-pulse SNRs (`radar.detection_probability`). Right: `P_d` against
SNR for fixed `P_fa`, with seeded Monte Carlo points from
`radar.monte_carlo_detection_probability`. The curves for `P_fa = 10⁻⁶`
and `10⁻¹²` are only a few dB apart: the Rayleigh tail is Gaussian in the
threshold, so rarer false alarms are cheap. The table compares the exact
required SNR for `P_d = 0.9` (`radar.required_snr_db`) with
`radar.albersheim_snr_db`: 13.18 against 13.11 dB at `10⁻⁶`, and six more
decades of `P_fa` cost only 2.55 dB.
"""),
    ("code", r"""
pfa = np.logspace(-12, -0.01, 400)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
for i, s_db in enumerate([6, 9, 12, 15]):
    axes[0].semilogx(pfa, radar.detection_probability(radar.from_db10(s_db), pfa), color=f"C{i}", lw=2,
                     label=f"SNR {s_db} dB")
axes[0].set(xlabel="P_fa", ylabel="P_d", title="receiver operating characteristics")
axes[0].legend(loc="lower right")

snr_db = np.linspace(0, 20, 201)
rng = np.random.default_rng(7)
for i, pf in enumerate([1e-3, 1e-6, 1e-12]):
    axes[1].plot(snr_db, radar.detection_probability(radar.from_db10(snr_db), pf), color=f"C{i}", lw=2,
                 label=f"P_fa = {pf:g}")
    if pf >= 1e-6:
        pts = np.arange(4, 18, 2.0)
        mc = [radar.monte_carlo_detection_probability(float(radar.from_db10(x)), pf, 20_000, rng=rng) for x in pts]
        axes[1].plot(pts, mc, "o", color=f"C{i}", ms=5)
axes[1].axhline(0.9, color="0.5", ls=":", lw=1)
axes[1].set(xlabel="single-pulse SNR (dB)", ylabel="P_d", title="steady target, one pulse (dots: Monte Carlo)")
axes[1].legend(loc="lower right")
for ax in axes:
    ax.grid(alpha=0.3, which="both")
plt.tight_layout()
plt.show()

print("   P_fa    Marcum (dB)  Albersheim (dB)  T/sigma")
for pf in (1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
    print(f"  {pf:6.0e}    {radar.required_snr_db(0.9, pf):6.2f}       {float(radar.albersheim_snr_db(0.9, pf)):6.2f}"
          f"         {float(radar.envelope_threshold(pf)):.3f}")
"""),
    ("md", r"""
## Integrating ten pulses

Coherent integration adds the complex samples, so the SNR grows by exactly
`N`: ten pulses need 3.18 dB each instead of 13.18 dB. Noncoherent
integration adds `|r|²` and gains less. `radar.detection_probability(snr,
pfa, n_pulses=10)` needs 5.27 dB per pulse, a gain of 7.92 dB and an
integration loss of 2.08 dB. Albersheim's estimate for `N = 10`, 4.99 dB,
was fitted to the linear (envelope) detector. The dots are a seeded Monte
Carlo of ten square-law pulses.
"""),
    ("code", r"""
pfa, n = 1e-6, 10
snr_db = np.linspace(-2, 16, 181)
rng = np.random.default_rng(10)
fig, ax = plt.subplots(figsize=(8.5, 4.5))
ax.plot(snr_db, radar.detection_probability(radar.from_db10(snr_db), pfa), lw=2, label="1 pulse")
ax.plot(snr_db, radar.detection_probability(radar.from_db10(snr_db + 10 * np.log10(n)), pfa), lw=2,
        label=f"{n} pulses, coherent")
ax.plot(snr_db, radar.detection_probability(radar.from_db10(snr_db), pfa, n), lw=2, label=f"{n} pulses, noncoherent")
pts = np.arange(2, 9, 1.0)
mc = [radar.monte_carlo_detection_probability(float(radar.from_db10(x)), pfa, 20_000, n_pulses=n, rng=rng) for x in pts]
ax.plot(pts, mc, "o", color="C2", ms=5, label="Monte Carlo, noncoherent")
ax.axhline(0.9, color="0.5", ls=":", lw=1)
ax.set(xlabel="SNR per pulse (dB)", ylabel="P_d", title="P_fa = 1e-6: integration gain")
ax.legend(loc="lower right")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

s1, s10 = radar.required_snr_db(0.9, pfa), radar.required_snr_db(0.9, pfa, n)
print(f"one pulse {s1:.2f} dB; coherent {s1 - 10 * np.log10(n):.2f} dB/pulse; noncoherent {s10:.2f} dB/pulse "
      f"(gain {s1 - s10:.2f} dB, loss {10 * np.log10(n) - (s1 - s10):.2f} dB); "
      f"Albersheim {float(radar.albersheim_snr_db(0.9, pfa, n)):.2f} dB")
"""),
    ("md", r"""
## Try this: the order of a receiver cascade

`radar.friis_noise_figure` applies Friis's formula, and
`radar.simulate_receiver_cascade` lets each stage add its own noise to a
seeded noise signal. With the low-noise amplifier first, the cascade of
the worked example has 2.185 dB; with the lossy mixer first, 9.591 dB.
Change the stages, their order or their gains.
"""),
    ("code", r"""
stages = {"LNA": (1.5, 20.0), "mixer": (8.0, -8.0), "IF amplifier": (6.0, 30.0)}
for order in (["LNA", "mixer", "IF amplifier"], ["mixer", "LNA", "IF amplifier"]):
    nf = [stages[s][0] for s in order]
    g = [stages[s][1] for s in order]
    f_db = radar.friis_noise_figure(nf, g)
    mc = radar.simulate_receiver_cascade(nf, g, 400_000, rng=np.random.default_rng(1))
    print(f"{' -> '.join(order):32s} Friis {f_db:.3f} dB (T_e = {float(radar.noise_temperature(f_db)):6.1f} K), "
          f"Monte Carlo {float(radar.db10(mc)):.3f} dB")
print(f"kT0 = {float(radar.watts_to_dbm(radar.thermal_noise_power(1.0))):.2f} dBm/Hz")
"""),
]
