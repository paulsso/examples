SLUG = "radar-equation"
TITLE = "Radar Fundamentals: Echoes, Range and the Radar Equation"
ANCHOR = "chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation"
INTRO = r"""
A radar measures time and turns it into range, and the radar equation says
how much signal comes back. This notebook simulates three pulse intervals of
complex baseband echoes from targets at 60 and 160 km, so you can watch the
far target fold into the first interval as a second-time-around echo. It
then plots the single-pulse SNR of Chapter 1's S-band radar against range,
with the `R⁻⁴` slope, the 13.2 dB requirement and the unambiguous range,
and draws the dB link budget as a waterfall. The last cell lets you change
the PRF and the radar's parameters.
"""

CELLS = [
    ("md", r"""
## Range profiles and the second-time-around echo

`radar.simulate_pulse_echoes` writes the received samples of each pulse
repetition interval (PRI) as one row, starting at the instant that pulse
leaves. The PRF is 1 kHz, so the unambiguous range `c/(2·PRF)` is
149.896 km. The echo amplitudes fall as `R⁻²` (power as `R⁻⁴`), and each row
is matched-filtered with `radar.fft_correlate`. In PRI 0 only the 60 km
target answers. The 160 km echo of pulse 0 arrives during PRI 1, where it
looks like a target at 10.103 km, 17.04 dB weaker than the near one.
"""),
    ("code", r"""
prf, tau, fs = 1e3, 1e-6, 10e6
ranges = np.array([60e3, 160e3])
amps = (ranges[0] / ranges) ** 2                     # echo amplitude ~ R^-2
data = radar.simulate_pulse_echoes(ranges, amps, prf, tau, fs, n_pulses=3)
pulse = np.ones(int(round(tau * fs)))
r_axis = np.arange(data.shape[1]) * radar.C_LIGHT / (2 * fs)      # range of each fast-time sample

fig, axes = plt.subplots(3, 1, figsize=(10, 6.5), sharex=True)
for m, ax in enumerate(axes):
    y = np.abs(radar.fft_correlate(data[m], pulse)[len(pulse) - 1:])
    ax.plot(r_axis / 1e3, radar.db20(np.maximum(y, 1e-3) / y.max()), lw=1)
    ax.set(ylim=(-40, 3), ylabel="|y| (dB)")
    ax.set_title(f"PRI {m}", loc="left", fontsize=10)
    ax.axvline(float(radar.apparent_range(160e3, prf)) / 1e3, color="C3", ls=":", lw=1)
axes[-1].set_xlabel("apparent range (km)")
plt.tight_layout()
plt.show()

print(f"unambiguous range c/(2 PRF) = {float(radar.unambiguous_range(prf)) / 1e3:.3f} km")
y2 = np.abs(radar.fft_correlate(data[2], pulse)[len(pulse) - 1:])
near = r_axis < 30e3
print(f"160 km - R_u = {float(radar.apparent_range(160e3, prf)) / 1e3:.3f} km (dotted line); "
      f"the simulated PRI 2 peak is at {r_axis[near][np.argmax(y2[near])] / 1e3:.3f} km (range samples every 15 m)")
print(f"echo power ratio far/near: {float(radar.db20(y2[near].max() / y2.max())):.2f} dB "
      f"= 40 log10(60/160) = {40 * np.log10(60 / 160):.2f} dB")
"""),
    ("md", r"""
## SNR against range: the R⁻⁴ law

The S-band surveillance radar of the worked example (1 MW peak, 40 dBi,
3 GHz, 1 MHz receiver, 3 dB noise figure, 6 dB losses) looks at a 1 m²
target. `radar.radar_equation_snr` gives the single-pulse SNR. On a log
range axis the line falls 40 dB per decade, so doubling the range costs
12.04 dB. The 13.2 dB requirement for `P_d = 0.9` at `P_fa = 10⁻⁶`
(Chapter 4) is met out to `radar.max_detection_range`, 165.89 km. That is
beyond the 149.90 km the 1 kHz PRF can range unambiguously: the radar
detects targets it cannot range.
"""),
    ("code", r"""
p = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6,
         noise_figure_db=3.0, losses_db=6.0)
r = np.logspace(4, np.log10(400e3), 400)
snr_db = radar.db10(radar.radar_equation_snr(target_range=r, **p))
r_max = float(radar.max_detection_range(13.2, **p))
r_u = float(radar.unambiguous_range(1e3))

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.semilogx(r / 1e3, snr_db, lw=2, label="single-pulse SNR, 1 m² target")
ax.axhline(13.2, color="0.4", ls="--", lw=1, label="required 13.2 dB")
ax.axvline(r_max / 1e3, color="C2", lw=1, label=f"R_max = {r_max / 1e3:.2f} km")
ax.axvline(r_u / 1e3, color="C3", ls=":", lw=1.5, label=f"R_u = {r_u / 1e3:.2f} km (PRF 1 kHz)")
ax.set(xlabel="range (km)", ylabel="SNR (dB)", title="the radar equation: 40 dB per decade")
ax.grid(True, which="both", alpha=0.3)
ax.legend()
plt.tight_layout()
plt.show()

s100, s200 = radar.radar_equation_snr(target_range=np.array([100e3, 200e3]), **p)
print(f"SNR at 100 km {float(radar.db10(s100)):.2f} dB, at 200 km {float(radar.db10(s200)):.2f} dB: "
      f"doubling the range costs {float(radar.db10(s100 / s200)):.2f} dB")
"""),
    ("md", r"""
## The link budget as a waterfall

`radar.radar_link_budget` returns the radar equation as a column of dB
terms. Each bar below starts where the previous one ended, so the last
level is the SNR at 100 km: 21.99 dB, the same as the linear formula. The
two giant terms are `−R⁴` (−200 dB at 100 km) and `−kT` (+203.98 dB per
hertz). Everything else is a correction of a few tens of dB.
"""),
    ("code", r"""
rows = radar.radar_link_budget(target_range=100e3, **p)
names = [n.split(" (")[0].strip() for n, _ in rows]
vals = np.array([v for _, v in rows])
level = np.concatenate([[0.0], np.cumsum(vals)])

fig, ax = plt.subplots(figsize=(10, 4.5))
for i, v in enumerate(vals):
    ax.bar(i, v, bottom=level[i], color="C0" if v >= 0 else "C1", width=0.7)
ax.bar(len(vals), level[-1], color="C2", width=0.7)
ax.set_xticks(range(len(vals) + 1), names + ["SNR"])
ax.axhline(0, color="0.3", lw=0.8)
ax.set_ylim(level.min() - 15, level.max() + 15)
ax.set(ylabel="running total (dB)", title="dB budget at 100 km (blue: gains, orange: losses)")
plt.tight_layout()
plt.show()

for n, v in rows:
    print(f"  {n:16s} {v:+8.2f}")
print(f"  {'SNR (dB)':16s} {level[-1]:+8.2f}   linear formula: "
      f"{float(radar.db10(radar.radar_equation_snr(target_range=100e3, **p))):+.2f}")
"""),
    ("md", r"""
## Try this

Change the PRF and the targets, or the radar's parameters, and run the cell.

- Lower the PRF to 499.65 Hz (Exercise 1): 160 km is now unambiguous.
- Add 6.02 dB of gain (twice the dish diameter, Exercise 2) and see `R_max`
  double, or set `bandwidth=1e5` (a 10 μs pulse, Exercise 3).
- Try a second PRF such as 1.1 kHz: the far target moves to a different
  apparent range while the near one stays put. That is how radars unmask
  ambiguous echoes ([Chapter 8](../THEORY.md#chapter-8--doppler-processing)).
"""),
    ("code", r"""
prf_try = 1.1e3
targets_km = [60, 160, 250]
print(f"PRF {prf_try:g} Hz: R_u = {float(radar.unambiguous_range(prf_try)) / 1e3:.3f} km")
for rk in targets_km:
    print(f"  target at {rk:5.1f} km appears at {float(radar.apparent_range(rk * 1e3, prf_try)) / 1e3:8.3f} km")

p_try = dict(p, gain_db=40.0, bandwidth=1e6)
print(f"R_max for 13.2 dB: {float(radar.max_detection_range(13.2, **p_try)) / 1e3:.2f} km")
"""),
]
