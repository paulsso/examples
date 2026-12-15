# Radar Engineering: From the Radar Equation to Synthetic Aperture Radar — Documentation

> Companion text: [THEORY.md](THEORY.md) — the derivations behind each stage
> of a radar, the closed forms the simulations are checked against, worked
> examples and exercises whose answers are checked by a program
> (`make theory`).

This course follows one transmitted waveform from antenna to track. The
radar equation sets the signal-to-noise budget, detection theory turns it
into probabilities, the matched filter and pulse compression trade
bandwidth for resolution, Doppler and array processing separate targets in
velocity and angle, CFAR keeps the false-alarm rate constant, and tracking
and SAR turn detections into trajectories and images.

The course has two layers. [`radar.py`](radar.py) is one module of plain
functions, grouped by chapter: the radar equation and link budgets,
aperture patterns and propagation factors, the Mie series, detection
probabilities, matched filters, chirps, ambiguity functions, MTI and
range–Doppler processing, CFAR detectors and clutter models, array factors
and adaptive beamformers, Kalman and α–β trackers, FMCW and SAR
simulators. Every stage is simulated at complex baseband and checked
against its closed form. [`theory_examples.py`](theory_examples.py)
imports the module and checks every number THEORY.md quotes. On top of
the module sit twelve Jupyter notebooks in [`notebooks/`](notebooks/), one
per chapter. They import the same functions and turn them into plots,
parameter sweeps and small simulations you can change. Any number a
notebook states in its text is one THEORY.md quotes and the theory program
checks.

```bash
make deps     # python3 -m pip install -r requirements.txt (numpy, scipy, matplotlib, jupyter)
make run      # execute all twelve notebooks into out/
make theory   # THEORY.md's worked examples and exercise answers, self-checking (no Jupyter)
```

Units: SI and dB throughout, with `10 log₁₀` for power ratios and
`20 log₁₀` for amplitudes. Gains are in dBi, RCS in m² or dBsm, noise at
the reference temperature `T₀ = 290 K`. Signals are complex baseband
NumPy arrays. Every random function takes a seeded `np.random.Generator`
(`rng`); pass your own to get independent draws, since the default
(`rng=None`) is a fresh generator seeded with 0 on every call, so two calls
without `rng` return the same noise.

---

## Table of Contents

1. [Radar Fundamentals: Echoes, Range and the Radar Equation](#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation)
2. [Antennas and Propagation](#chapter-2--antennas-and-propagation)
3. [Targets and Radar Cross Section](#chapter-3--targets-and-radar-cross-section)
4. [Noise and Detection](#chapter-4--noise-and-detection)
5. [The Matched Filter](#chapter-5--the-matched-filter)
6. [Pulse Compression with Linear FM](#chapter-6--pulse-compression-with-linear-fm)
7. [The Ambiguity Function](#chapter-7--the-ambiguity-function)
8. [Doppler Processing](#chapter-8--doppler-processing)
9. [CFAR Detection and Clutter](#chapter-9--cfar-detection-and-clutter)
10. [Phased Arrays and Beamforming](#chapter-10--phased-arrays-and-beamforming)
11. [Tracking](#chapter-11--tracking)
12. [FMCW Radar and Synthetic Aperture Radar](#chapter-12--fmcw-radar-and-synthetic-aperture-radar)
13. [The shared core](#the-shared-core)

---

## Chapter 1 — Radar Fundamentals: Echoes, Range and the Radar Equation

The notebook [notebooks/ch01-radar-equation.ipynb](notebooks/ch01-radar-equation.ipynb)
simulates three pulse intervals of echoes from targets at 60 and 160 km
with a 1 kHz PRF and matched-filters each one. The far target is missing
from the first interval and appears from the second on at 10.103 km, a
second-time-around echo 17.04 dB below the near one. It plots the
single-pulse SNR of the worked example's S-band radar against range, with
the 13.2 dB requirement, `R_max` = 165.89 km and the unambiguous
149.90 km, and draws the dB link budget at 100 km as a waterfall that ends
at 21.99 dB. The last cell changes the PRF and the radar's parameters.

The worked example's radar: 1 MW peak, 40 dBi, 3 GHz, 1 MHz bandwidth,
3 dB noise figure, 6 dB losses, a 1 m² target.

### `watts_to_dbm(power)`, `dbm_to_watts(dbm)`

Power in watts to dBm (`10 log₁₀(P/1 mW)`) and back. Vectorized.
`watts_to_dbm(thermal_noise_power(1.0))` is −173.98 dBm, the noise of 1 Hz
at 290 K.

### `range_from_delay(delay)`, `delay_from_range(target_range)`

`R = cτ/2` in metres from a two-way delay in seconds, and `τ = 2R/c` back.
A target at 100 km answers after 667.1282 μs. Vectorized.

### `unambiguous_range(prf)`

`c/(2·PRF)` in metres for a PRF in Hz: 149.896 km at 1 kHz. A PRF of
499.65 Hz gives 300 km (Exercise 1).

### `apparent_range(target_range, prf)`

Where a target at true range `R` appears: `R mod c/(2·PRF)`. A target at
160 km with a 1 kHz PRF appears at 160 − 149.896 km.

### `pulse_range_resolution(pulse_width)`

`cτ/2` in metres for an uncoded pulse of width `τ` seconds: 149.896 m for
1 μs, 1499.0 m for 10 μs.

### `radar_equation_snr(peak_power, gain_db, frequency, rcs, target_range, bandwidth, noise_figure_db=0.0, losses_db=0.0, temperature=T0)`

The single-pulse SNR, a linear power ratio, of the monostatic radar
equation `P_t G² λ² σ / ((4π)³ R⁴ k T B F L)`. Peak power in W, gain in dBi
(same antenna on transmit and receive), frequency in Hz, RCS in m², range
in m, noise bandwidth in Hz, noise figure and losses in dB, temperature in
K. Vectorized over every argument. For the worked example at 100 km it is
21.99 dB, and doubling the range costs 12.04 dB.

### `radar_link_budget(peak_power, gain_db, frequency, rcs, target_range, bandwidth, noise_figure_db=0.0, losses_db=0.0, temperature=T0)`

The same equation as a list of `(term, dB)` rows whose sum is the SNR in
dB: `P_t` (dBW), `G²`, `λ²` (dB m²), `σ` (dBsm), `−(4π)³`, `−R⁴`, `−kT`
(dBW/Hz), `−B`, `−F`, `−L`. Scalars only. At 100 km the rows are +60.00,
+80.00, −20.01, 0.00, −32.98, −200.00, +203.98, −60.00, −3.00 and −6.00 dB.

### `max_detection_range(snr_required_db, peak_power, gain_db, frequency, rcs, bandwidth, noise_figure_db=0.0, losses_db=0.0, temperature=T0)`

The range in metres at which the radar equation's SNR equals the required
SNR in dB, `[P_t G² λ² σ / ((4π)³ k T B F L SNR_min)]^{1/4}`. For 13.2 dB the
worked example reaches 165.89 km; 6.02 dB more gain doubles it to
331.78 km, and a 100 kHz bandwidth gives 295.00 km.

### `simulate_pulse_echoes(target_ranges, target_amplitudes, prf, pulse_width, sample_rate, n_pulses, noise_power=0.0, rng=None)`

Complex-baseband receive data of a pulsed radar, shape
`(n_pulses, n_fast)`, one row per pulse repetition interval, sampled at
`sample_rate` Hz from the instant each pulse is sent. Each target returns
a rectangular pulse of width `pulse_width` seconds and complex amplitude
`a`, delayed by `2R/c` rounded to the nearest sample. An echo later than
one PRI lands in a later row (second-time-around); echoes of pulses sent
before row 0 are absent. Optional circular Gaussian noise of power
`noise_power` per sample. Matched-filter each row with `fft_correlate`.

Theory: [THEORY.md, Chapter 1](THEORY.md#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation).

---

## Chapter 2 — Antennas and Propagation

The notebook [notebooks/ch02-antennas-propagation.ipynb](notebooks/ch02-antennas-propagation.ipynb)
puts the uniform, cosine and Hamming illuminations of a line aperture
beside their far-field patterns, with the circular Airy pattern, and prints
each beamwidth, null, sidelobe and taper efficiency. It follows a target
5 m above the sea through the multipath lobes and nulls of a 10 GHz radar
on a 20 m mast, as a curve against range (with the exact two-ray geometry
on top of the flat-earth formula, and the `R⁻⁸` tail beyond the last lobe)
and as a coverage diagram in range and height. The last cell adds
atmospheric attenuation to Chapter 1's detection range and tries your own
taper.

### `gain_from_aperture(effective_area, frequency)`, `effective_aperture(gain_db, frequency)`

`G = 4πA_e/λ²` (linear) from an effective area in m² and a frequency in
Hz, and `A_e = Gλ²/(4π)` in m² from a gain in dBi. Chapter 1's 40 dBi at
3 GHz needs `A_e` = 7.947 m², a uniformly lit dish 3.181 m across.

### `aperture_taper(name, x)`

Aperture illumination `w(x)`: `"uniform"`, `"cosine"` (`cos πx`),
`"hamming"` (`0.54 + 0.46 cos 2πx`) at normalized positions
`x ∈ [−½, ½]`, or `"parabolic"` (`1 − ρ²`) at radii `ρ ∈ [0, 1]` of a
circular aperture.

### `line_aperture_pattern(u, taper="uniform", n_points=2000)`

The normalized far-field amplitude `E(u)/E(0)` of a line aperture, the
Fourier integral `∫ w(ξ) e^{i2πuξ} dξ` by the midpoint rule on `n_points`
points. `u = (D/λ) sin θ` is the angle in units of `λ/D`. `taper` is a name
for `aperture_taper` or an array of `n_points` weights. Real for a
symmetric taper. Uniform illumination gives `sinc u` to 10⁻⁶.

### `circular_aperture_pattern(u, taper="uniform", n_points=200)`

The normalized far field of a circular aperture of diameter `D`, the
Hankel transform `∫₀¹ w(ρ) J₀(πuρ) ρ dρ / ∫₀¹ w(ρ) ρ dρ` by Gauss–Legendre
quadrature. Uniform illumination gives the Airy pattern `2J₁(πu)/(πu)`.

### `taper_efficiency(taper, n_points=2000)`

`|∫w|²/∫w²` of a line aperture, the gain relative to uniform illumination:
`8/π²` = 0.8106 for the cosine taper and 0.7338 (−1.344 dB) for Hamming.
`taper` is a name (sampled at `n_points` midpoints) or an array of weights
of any length; both go through `array_taper_efficiency`.

### `beam_metrics(pattern, u_max=6.0, n_grid=6001)`

Half-power beamwidth, first-null position and peak sidelobe of a symmetric
pattern `E(u)` given as a callable, all in units of `λ/D` and dB. Returns
`(hpbw, first_null, peak_sidelobe_db)`. Expect:

| aperture, taper | HPBW (λ/D) | first null | peak sidelobe |
|---|---|---|---|
| line, uniform | 0.8859 | 1.0000 | −13.26 dB |
| line, cosine | 1.1890 | 1.5000 | −23.00 dB |
| line, Hamming | 1.3030 | 2.0000 | −42.67 dB (exact −42.675, so −42.68) |
| circular, uniform | 1.0290 | 1.2197 | −17.57 dB |
| circular, parabolic | 1.2697 | 1.6347 | −24.64 dB |

### `radar_horizon(height, k_factor=4/3)`

Distance to the radar horizon `√(2kR_e h)` in metres for a height in
metres over an Earth of effective radius `kR_e`: 4.1218 √h km. A radar at
20 m and a target at 5 m see each other to 27.65 km, a 25 m mast and a
5 m target to 29.83 km.

### `flat_earth_propagation_factor(target_range, radar_height, target_height, frequency)`

The one-way pattern-propagation factor `F = 2|sin(2π h_r h_t/(λR))|`
(amplitude, relative to free space) of the two-ray model over a flat earth
with reflection coefficient −1. The echo power scales as `F⁴`. For the
10 GHz radar at 20 m and a target at 5 m: nulls at 6.671 and 3.336 km,
lobe peaks of +12.04 dB at 13.343 and 4.448 km.

### `two_ray_propagation_factor(target_range, radar_height, target_height, frequency, reflection=-1.0)`

The same factor `|1 + Γe^{ikΔ}|` from the exact path difference of the
direct and reflected rays, for any reflection coefficient `Γ`. It agrees
with the flat-earth formula to 2.7 × 10⁻⁴ over 3–30 km in the example.

### `two_way_atmospheric_loss_db(target_range, one_way_db_per_km)`

The two-way loss `2αR` in dB for a range in metres and a one-way specific
attenuation `α` in dB/km.

### `max_detection_range_attenuated(snr_required_db, one_way_db_per_km, peak_power, gain_db, frequency, rcs, bandwidth, noise_figure_db=0.0, losses_db=0.0, temperature=T0)`

The maximum range in metres with the atmospheric loss added, the root of
`SNR(R) − 2αR = SNR_req`, found with `brentq` (for constant `α` it is also
`W(cR_f)/c`, with Lambert's `W`, `c = α ln 10/20` per km and `R_f` the
free-space range). At `α = 0.01 dB/km`, Chapter
1's 165.89 km falls to 141.03 km, a two-way loss of 2.82 dB.

Theory: [THEORY.md, Chapter 2](THEORY.md#chapter-2--antennas-and-propagation).

---

## Chapter 3 — Targets and Radar Cross Section

The notebook [notebooks/ch03-radar-cross-section.ipynb](notebooks/ch03-radar-cross-section.ipynb)
plots the conducting sphere's backscatter and total scattering from the
Mie series over `ka = 0.05 … 50`, with the Rayleigh law and the three
regions marked, and a 10 cm sphere in dBsm from 30 MHz to 20 GHz. It
draws the specular flash of a tilted 1 m plate at 10 GHz against the
on-axis RCS of a trihedral, and compares the detection curves of steady,
Swerling 1 and Swerling 3 targets with a seeded Monte Carlo. The last
cell finds where fluctuation stops helping and works Exercise 1, a 1 mm
sphere at 10 cm.

### `sphere_rcs_normalized(ka)`

The monostatic RCS of a perfectly conducting sphere divided by `πa²`, from
the exact Mie series `(1/(ka)²)|Σ (−1)ⁿ(2n + 1)(a_n − b_n)|²` with
`n_max = ka + 4(ka)^{1/3} + 2` terms. Dimensionless, vectorized. Rayleigh
limit `9(ka)⁴`, optical limit 1. It peaks at 3.6550 at `ka = 1.028` and is
0.9959 at `ka = 50`.

### `sphere_scattering_efficiency(ka)`

The total scattering cross section over `πa²`,
`(2/(ka)²) Σ (2n + 1)(|a_n|² + |b_n|²)`: `(10/3)(ka)⁴` in the Rayleigh
region, tending to 2 in the optical region (2.0081 at `ka = 100`).

### `sphere_rcs(radius, frequency)`

The sphere's RCS in m² for a radius in metres and a frequency in Hz. A
10 cm sphere: −32.67 dBsm at 100 MHz, −9.42 dBsm at 477 MHz, −15.19 dBsm
at 10 GHz.

### `flat_plate_rcs(area, frequency)`

`4πA²/λ²` in m², a flat plate of area `A` (m²) at normal incidence: a 1 m²
plate at 10 GHz is 41.46 dBsm.

### `rect_plate_rcs(a, b, theta, frequency)`

The physical-optics RCS of an `a × b` plate tilted by `θ` (rad) about its
`b` edge, `(4πa²b²/λ²) cos²θ [sin(ka sin θ)/(ka sin θ)]²`. The 1 m plate
at 10 GHz falls to 35.92 dBsm at 0.5° and has its first null at 0.859°.

### `trihedral_rcs(edge, frequency)`

The peak RCS `4πa⁴/(3λ²)` of a triangular trihedral corner reflector of
edge `a` metres: 36.68 dBsm for 1 m edges at 10 GHz. A 30 dBsm reflector
needs 0.6806 m edges.

### `swerling_detection_probability(mean_snr, pfa, case=0)`

Single-pulse `P_d` for a target whose SNR fluctuates as Swerling `case`,
mean SNR linear: case 0 (or 5) steady (Marcum Q, via
`detection_probability`), cases 1 and 2 `P_fa^{1/(1 + S̄)}`, cases 3 and 4
the chi-square-4 formula. For one pulse, 1 and 2 coincide, as do 3 and 4.

### `swerling_required_snr_db(pd, pfa, case=0)`

The mean SNR in dB for `P_d` at `P_fa`, by root-finding. For `P_d = 0.9`,
`P_fa = 10⁻⁶`: 13.18 dB (Swerling 0), 21.14 dB (Swerling 1), 17.30 dB
(Swerling 3). At `P_d = 0.3`, Swerling 1 needs 10.20 dB against 10.30 dB
for the steady target; at `P_d = 0.5`, 12.77 dB.

Theory: [THEORY.md, Chapter 3](THEORY.md#chapter-3--targets-and-radar-cross-section).

---

## Chapter 4 — Noise and Detection

The notebook [notebooks/ch04-noise-detection.ipynb](notebooks/ch04-noise-detection.ipynb)
draws the Rayleigh and Rice envelope densities over histograms of
simulated samples, with the `P_fa = 10⁻⁶` threshold and the shaded
false-alarm and detection probabilities. It plots receiver operating
characteristics and detection curves with Monte Carlo points, tabulates
the exact and Albersheim SNRs for `P_d = 0.9` from `P_fa = 10⁻³` to
`10⁻¹²`, and compares one pulse with ten pulses integrated coherently and
noncoherently. The last cell reorders a three-stage receiver and computes
its noise figure with Friis's formula and a simulation.

### `noise_temperature(noise_figure_db)`

The effective input noise temperature `T₀(F − 1)` in kelvin.

### `friis_noise_figure(noise_figures_db, gains_db)`

The noise figure in dB of a cascade, `F₁ + (F₂ − 1)/G₁ + (F₃ − 1)/(G₁G₂) + …`,
from per-stage noise figures and gains in dB (lists, input first). The
worked example's LNA (1.5 dB, 20 dB), mixer (8 dB, −8 dB) and IF amplifier
(6 dB, 30 dB) give 2.185 dB (189.6 K); with the mixer first, 9.591 dB.

### `simulate_receiver_cascade(noise_figures_db, gains_db, n_samples, rng=None)`

A Monte Carlo estimate of the cascade's noise factor (linear): unit noise
enters, each stage adds its own noise `kT₀B(F_i − 1)` referred to its input
and multiplies by `G_i`. Relative standard error `1/√n_samples`.

### `rician_pdf(r, amplitude, sigma=1.0)`

The Rice density of the envelope of a phasor of amplitude `A` plus circular
Gaussian noise of variance `σ²` per quadrature; `A = 0` gives the Rayleigh
density. Vectorized in `r`.

### `envelope_threshold(pfa, sigma=1.0)`

The envelope threshold `σ√(−2 ln P_fa)`: 5.2565σ for `10⁻⁶`.

### `marcum_q(a, b)`

The Marcum Q function `Q₁(a, b)`, the probability that a Rician envelope
with `A/σ = a` exceeds `bσ`. With `A = 3σ` and the `10⁻⁶` threshold it is
0.016545.

### `detection_probability(snr, pfa, n_pulses=1)`

`P_d` of a steady target with `n_pulses` square-law samples integrated
noncoherently, threshold set for `P_fa`; `snr` is the linear per-pulse SNR.
For one pulse this is `Q₁(√(2 SNR), √(−2 ln P_fa))`.

### `required_snr_db(pd, pfa, n_pulses=1)`

The per-pulse SNR in dB for `P_d` at `P_fa`: 13.18 dB for `P_d = 0.9`,
`P_fa = 10⁻⁶` with one pulse, and 5.27 dB per pulse with ten pulses
noncoherently integrated (a gain of 7.92 dB, an integration loss of
2.08 dB against the coherent 10 dB). From `10⁻⁶` to `10⁻¹²` the single-pulse
requirement rises by only 2.55 dB.

### `albersheim_snr_db(pd, pfa, n_pulses=1)`

Albersheim's approximation for the linear detector:
`−5 log₁₀ N + (6.2 + 4.54/√(N + 0.44)) log₁₀(A + 0.12AB + 1.7B)`,
`A = ln(0.62/P_fa)`, `B = ln(P_d/(1 − P_d))`. 13.11 dB for one pulse at
`P_d = 0.9`, `P_fa = 10⁻⁶`, and 4.99 dB per pulse for ten.

### `monte_carlo_detection_probability(snr, pfa, n_trials, n_pulses=1, swerling=0, rng=None)`

The fraction of `n_trials` in which the square-law sum of `n_pulses`
signal-plus-noise samples crosses the `P_fa` threshold, for a steady
(`swerling=0`) or fluctuating (1–4) target of linear mean SNR `snr`;
`snr = 0` measures `P_fa`. Standard error `√(p(1 − p)/n_trials)`. Pass a
generator as `rng` when calling it repeatedly.

Theory: [THEORY.md, Chapter 4](THEORY.md#chapter-4--noise-and-detection).

---

## Chapter 5 — The Matched Filter

The notebook [notebooks/ch05-matched-filter.ipynb](notebooks/ch05-matched-filter.ipynb)
sends four pulses of energy 64 (two rectangular pulses of different peak
power, a chirp and a random-phase code) through their matched filters,
plots their autocorrelations and finds all four output SNRs within Monte
Carlo error of 18.06 dB. It pulls an echo out of noise four times its power, plots the
mismatch loss of an RC and an ideal low-pass filter against `Bτ` with their
optima, and measures the straddle loss of a sampled matched-filter output.
The last cell lets you put in your own pulse.

### `rect_pulse(duration, sample_rate, amplitude=1.0)`

A rectangular pulse of `round(duration·fs)` complex samples of the given
amplitude (√W, so `|s|²` is power in W).

### `matched_filter_output_snr(waveform, noise_power=1.0, n_trials=4000, rng=None)`

A Monte Carlo estimate of the output SNR (linear) of the filter matched to
`waveform`, sampled at the peak, with circular noise of `noise_power` per
sample. Returns `(snr, standard error)`. The closed form is `E/σ²`
(`E = Σ|s|²`), the discrete `E/N₀`: 64, or 18.06 dB, for every pulse of
energy 64, and `10 log₁₀ 13` = 11.14 dB for a 13-chip code.

### `filter_efficiency(pulse, impulse_response)`

The Cauchy–Schwarz efficiency `max|(s ∗ h)|² / (‖s‖² ‖h‖²) ≤ 1` of a filter
applied to a pulse on the same grid; the mismatch loss is `−10 log₁₀ η`.

### `rect_mismatch_efficiency(bandwidth_time, kind="rc", samples_per_pulse=None, span=2000.0)`

The efficiency of a rectangular pulse through a single-pole RC low-pass
(`kind="rc"`) or a brick-wall low-pass (`kind="ideal"`) whose two-sided
3-dB bandwidth gives the product `Bτ`. Computed by convolution on a fine
grid and checked against `η_RC = 2(1 − e^{−x})²/x`, `x = πBτ`: the RC loss
is 1.594 dB at `Bτ = 0.2`, 0.891 dB at 0.4, 2.345 dB at 1.0 and 4.988 dB
at 2.0.

### `optimum_mismatch(kind="rc", bracket=(0.05, 3.0))`

The `Bτ` that maximizes `rect_mismatch_efficiency` and the loss there in
dB: `Bτ = 0.400` with 0.89 dB for the RC filter, `Bτ = 1.371` with 0.84 dB
for the brick-wall filter.

### `straddle_loss_db(mf_output, step)`

The straddle loss of a finely sampled matched-filter output kept only
every `step` samples: returns `(worst, mean)` over the sampling phases, in
dB. For the rectangular pulse's triangle: −2.50 and −1.19 dB at `Δ = τ/2`,
−6.02 and −2.67 dB at `Δ = τ`.

Theory: [THEORY.md, Chapter 5](THEORY.md#chapter-5--the-matched-filter).

---

## Chapter 6 — Pulse Compression with Linear FM

The notebook [notebooks/ch06-pulse-compression.ipynb](notebooks/ch06-pulse-compression.ipynb)
draws a chirp, its straight-line instantaneous frequency and its flat
spectrum. It compresses the worked example's `BT = 1000` chirp with no
taper, Hamming and Hann, prints each width, sidelobe and SNR loss, and
shows a target 35 dB weaker than its neighbour hidden in the untapered
sidelobes and visible with Hamming. It slides the compressed peak with
Doppler to show the range–Doppler coupling, and the last cell does stretch
processing with a 250 kHz ADC.

### `lfm_chirp(bandwidth, duration, sample_rate)`

A unit-amplitude linear-FM pulse `exp(iπkt²)`, `k = B/T` in Hz/s, on
`round(T·fs)` samples centred on `t = 0`, so that the instantaneous
frequency sweeps `−B/2 … +B/2`. Returns `(t, s)`.

### `instantaneous_frequency(signal, sample_rate)`

The instantaneous frequency in Hz from the phase advance between
neighbouring samples, valid at the midpoints (`|f| < fs/2`). Its slope for
a chirp is `k = B/T`.

### `compression_taper(name, n)`

An amplitude taper of length `n`: `"rect"`, `"hamming"`
(`0.54 + 0.46 cos`) or `"hann"`, symmetric about the pulse centre.

### `pulse_compress(received, reference, window=None)`

The matched filter for `reference`, optionally with a taper (a name or an
array) on the reference, by `fft_correlate`; the zero lag is at index
`len(reference) − 1`. For a chirp a time taper is a spectral weighting.

### `window_snr_loss_db(window)`

The SNR loss in dB of a taper on a matched filter, `10 log₁₀(NΣw²/(Σw)²)`
(−10 log₁₀ of `array_taper_efficiency`):
1.34 dB for Hamming, `10 log₁₀ 1.5` = 1.76 dB for Hann.

### `compressed_pulse_metrics(output, sample_rate, upsample=16)`

The peak time (s), 3-dB width (s) and peak sidelobe (dB) of a compressed
pulse, measured after 16-fold FFT interpolation. For `B = 10 MHz`,
`T = 100 μs`, `fs = 40 MHz`: a width of 0.8857/B and a sidelobe of
−13.27 dB untapered; 130.3 ns (×1.47) and −42.66 dB with Hamming. A
50 kHz Doppler shift moves the peak by −0.5000 μs and lowers it by
0.044 dB.

### `stretch_beat_signal(delays, amplitudes, bandwidth, duration, sample_rate)`

Dechirp-on-receive: echoes of an LFM pulse at the given delays (s) and
complex amplitudes, mixed with the conjugate reference chirp and sampled
at the low ADC rate. Each echo becomes a tone at `−k·delay`. Returns
`(t, beat)`.

### `stretch_range_profile(beat, sample_rate, chirp_rate, n_fft=None)`

The range profile of a dechirped signal: FFT, then `f ↦ R = −cf/(2k)`.
Returns `(ranges in m, |FFT|)`, ranges ascending. Echoes at 200 and 600 ns
with 25 samples at 250 kHz peak at 29.979 and 89.938 m, with bins of
14.99 m.

Theory: [THEORY.md, Chapter 6](THEORY.md#chapter-6--pulse-compression-with-linear-fm).

---

## Chapter 7 — The Ambiguity Function

The notebook [notebooks/ch07-ambiguity-function.ipynb](notebooks/ch07-ambiguity-function.ipynb)
maps the ambiguity surfaces of a simple pulse, a `BT = 32` chirp, the
Barker 13 code and a train of eight pulses, and prints a volume of exactly
`E²` for each. It cuts the Barker code at zero and at half-cycle Doppler
(sidelobes from −22.28 dB to −6.92 dB), shows that its zero-delay cut is
the plain pulse's sinc, and zooms into the pulse train's range and Doppler
ambiguities. The last cell maps a code of your own.

### `BARKER_CODES`, `barker_code(length)`

The binary Barker codes of length 2, 3, 4, 5, 7, 11 and 13, as a dict of
tuples and as an array of ±1. Their aperiodic autocorrelation sidelobes are
at most 1 against a peak equal to the length: −22.28 dB for 13 chips,
−20.83 dB for 11.

### `phase_coded_pulse(code, samples_per_chip)`

A pulse of rectangular chips, each element of `code` (±1 or a complex unit
phasor) held for `samples_per_chip` samples.

### `pulse_train(pulse, n_pulses, pri_samples)`

`n_pulses` copies of `pulse` every `pri_samples` samples, zeros between.

### `ambiguity_function(signal, sample_rate, n_doppler=None)`

`χ(τ, f) = ∫ s(t) s*(t − τ) e^{i2πft} dt` on every lag `m/fs` and
`n_doppler` Doppler frequencies (fftshifted), scaled so that `|χ(0, 0)| = E`
in J at 1 Ω. Returns `(delays in s, dopplers in Hz, χ[delay, doppler])`.
`n_doppler` must be at least the signal length `N` (else `ValueError`: the
Doppler FFT would truncate each lag product). Choose `n_doppler` so that the frequencies you need fall on the grid: the
default (the next power of two ≥ 2N) generally misses multiples of a pulse
train's PRF, so make `fs/n_doppler` divide the PRF. For the pulse train of 8 pulses of
1 μs every 5 μs: `|χ(mT_r, 0)|/E = (N − |m|)/N`, and `|χ(0, n·PRF)|/E` =
0.9365 and 0.7599 for `n = 1, 2`.

### `ambiguity_volume(delays, dopplers, chi)`

`∫∫|χ|² dτ df` on the grid by the rectangle rule, in J². It equals `E²` to
twelve digits when the grid covers every lag and a full Doppler period.

### `ambiguity_delay_cut(signal, sample_rate, doppler)`

The delay cut `χ(τ, f_d)` at one Doppler frequency, by correlating the
Doppler-shifted signal with the original. Returns `(delays in s, χ)`. For
Barker 13 at `f_d = 1/(2T)` = 38.46 kHz, the peak is `2/π` (−3.92 dB) of
`E` and the highest sidelobe −6.92 dB.

Theory: [THEORY.md, Chapter 7](THEORY.md#chapter-7--the-ambiguity-function).

---

## Chapter 8 — Doppler Processing

The notebook [notebooks/ch08-doppler-processing.ipynb](notebooks/ch08-doppler-processing.ipynb)
samples a 30 m/s target's echo phase at 20 kHz and at 1 kHz, where it sits
next to a blind speed and looks stationary. It plots the two- and
three-pulse MTI cancellers over a clutter spectrum and their improvement
factors against the clutter width. It forms the range–Doppler map of the
worked example's three targets plus a strong clutter ridge, with and
without the Hann taper, showing the 120 m/s target folded to −29.90 m/s.
The last cell unfolds an aliased Doppler with staggered PRFs.

### `doppler_shift(radial_velocity, frequency)`

`f_d = 2v/λ` in Hz, `v` in m/s (positive closing): 2001.38 Hz for 30 m/s
at 10 GHz.

### `blind_speed(frequency, prf, n=1)`

The `n`-th blind speed `nλ·PRF/2` in m/s: 14.99 and 29.98 m/s at 10 GHz
with a 1 kHz PRF, and 46.12 m/s at 1.3 GHz with 400 Hz.

### `fold_doppler(doppler, prf)`

The apparent Doppler, folded into `[−PRF/2, PRF/2)`. 30 m/s at a 1 kHz PRF
folds to 1.385 Hz.

### `slow_time_samples(range_m, radial_velocity, frequency, prf, n_pulses, amplitude=1.0)`

The echo phasors `a·exp(−i4πR_m/λ)` of one range gate at
`R_m = R₀ − v·m/PRF`. The Doppler shift is not put in; it appears as the
pulse-to-pulse phase advance.

### `mti_weights(n_pulses)`, `mti_response(doppler, prf, n_pulses=2)`

The binomial canceller weights `[1, −1]`, `[1, −2, 1]`, … and the amplitude
response `|Σ w_j e^{−i2πfj/PRF}|`, equal to `(2|sin(πf/PRF)|)^{n−1}`. At the
1 kHz PRF, the 30 m/s target is suppressed by 41.2 dB (two pulses) and
82.4 dB (three).

### `gaussian_clutter_correlation(lag_time, sigma_f)`

The correlation `exp(−2π²σ_f²τ²)` of clutter with a Gaussian Doppler
spectrum of standard deviation `σ_f` Hz.

### `mti_improvement_factor(n_pulses, sigma_f, prf)`

The improvement factor `Σw²/(wᵀRw)` (linear) against Gaussian clutter. For
`σ_f = 10 Hz` at a 1 kHz PRF: 27.05 dB (two pulses) and 51.10 dB (three);
for 20 Hz, 21.04 and 39.10 dB. For narrow clutter `wᵀRw` is summed as a
series in `a = 2π²σ_f²/PRF²` (12a² − 20a³ + … for three pulses), since
the direct sum cancels below its rounding error: at `σ_f = 0.01 Hz` three
pulses give 171.08 dB.

### `gaussian_clutter(n_pulses, n_realizations, sigma_f, prf, power=1.0, rng=None)`

Seeded realizations of zero-Doppler clutter with that correlation, shape
`(n_realizations, n_pulses)`.

### `range_doppler_map(data, prf, window="hann")`

An FFT over slow time of a `(n_pulses, n_range)` cube with a periodic Hann
taper (`"hann"`, the default) or none (`None` or `"rect"`); other names
raise `ValueError`. Returns `(Doppler frequencies, fftshifted, and the
complex map)`. For 64 pulses at 10 kHz and 10 GHz the bins are 156.25 Hz,
2.342 m/s, over ±74.95 m/s.

### `chinese_remainder(residues, moduli)`, `resolve_doppler_ambiguity(apparent, prfs, max_doppler)`

The integer solution of `x ≡ r_i (mod m_i)` for coprime moduli (5 mod 7 and
0 mod 8 give 40; 2 mod 9 and 3 mod 10 give 83), and the Doppler in
`[0, max_doppler)` whose folds best match the frequencies measured at
several PRFs. A 600 m/s target at 10 GHz, seen at 5.0277 and 0.0277 kHz
with PRFs of 7 and 8 kHz, unfolds to 40.0277 kHz.

Theory: [THEORY.md, Chapter 8](THEORY.md#chapter-8--doppler-processing).

---

## Chapter 9 — CFAR Detection and Clutter

The notebook [notebooks/ch09-cfar-clutter.ipynb](notebooks/ch09-cfar-clutter.ipynb)
runs a fixed threshold, CA-CFAR and OS-CFAR along a simulated line of 2000
cells with a clutter edge and five targets: the fixed threshold floods the
clutter with false alarms, CA-CFAR loses two neighbouring targets and the
one at the edge, and OS-CFAR finds all five. It plots the CFAR loss against
`N` and the Swerling 1 detection curves with and without an interferer,
and compares Rayleigh, Weibull and K-distributed clutter tails with seeded
samples. The last cell reruns the scene with your settings.

### `ca_cfar_alpha(n_ref, pfa)`, `ca_cfar_pfa(alpha, n_ref)`

The CA-CFAR multiplier `α = N(P_fa^{−1/N} − 1)` for a square-law detector in
exponential noise, and its inverse `P_fa = (1 + α/N)^{−N}`. For `N = 16`,
`P_fa = 10⁻⁶`: `α` = 21.94 (13.41 dB), against `ln 10⁶` = 13.82 (11.40 dB)
for a known noise level; for `N = 32`, 17.28.

### `ca_cfar_pd_swerling1(snr, alpha, n_ref, interferer_snr=None)`

`P_d` of a CA-CFAR for a Swerling 1 target of linear mean SNR, optionally
with a second Swerling 1 target in one reference cell. Two 25 dB targets
in one window: 0.9333 alone, 0.3953 together.

### `cfar_swerling1_required_snr(pfa, pd, n_ref=None)`, `ca_cfar_loss_db(n_ref, pfa, pd)`

The linear mean SNR a Swerling 1 target needs with a known noise level
(`n_ref=None`) or behind an `N`-cell CA-CFAR, and the ratio of the two in
dB. At `P_d = 0.9`, `P_fa = 10⁻⁶`: losses of 9.45, 4.27, 2.01, 0.97 and
0.48 dB for `N` = 4, 8, 16, 32, 64.

### `os_cfar_pfa(alpha, n_ref, k)`, `os_cfar_alpha(n_ref, k, pfa)`, `os_cfar_pd_swerling1(snr, alpha, n_ref, k)`

The order-statistic CFAR with threshold `α x_(k)`: its false-alarm
probability `Π_{i<k} (N − i)/(N − i + α)`, the `α` for a given `P_fa`
(20.95, 13.21 dB, for `k = 12` of 16 at `10⁻⁶`), and its Swerling 1 `P_d`
(0.9182 at 25 dB). Its homogeneous loss is 2.93 dB.

### `cfar_threshold(power, n_ref, n_guard, alpha, k=None)`

A sliding-window threshold for a line of square-law samples: `n_guard`
guard cells and `n_ref/2` reference cells on each side, `α` times their
mean (CA, `k=None`) or their `k`-th smallest (OS). Cells without a full
window get NaN. On 2²¹ noise cells (2,097,132 with a full window) at `P_fa = 10⁻³` it gives
1.0271 × 10⁻³.

### `area_clutter_rcs(sigma0, range_m, az_beamwidth, pulse_width, grazing=0.0)`

The clutter RCS `σ⁰ R θ_az (cτ/2) sec ψ` in m² of one resolution cell, `σ⁰`
linear. A −20 dB surface at 10 km with a 1.5° beam and a 1 μs pulse gives
392.4 m², 25.94 dBsm.

### `weibull_clutter(shape, size, rng=None, mean_power=1.0)`, `k_clutter(nu, size, rng=None, mean_power=1.0)`

Complex clutter samples with Weibull amplitude of shape `c` (`c = 2` is
Rayleigh) or K-distributed with shape `ν` (Gaussian speckle with a gamma
texture), scaled to mean power `mean_power`.

### `weibull_threshold_ratio(pfa, shape)`, `weibull_exceedance(t_over_mean, shape)`, `k_clutter_exceedance(t_over_mean, nu)`, `k_clutter_threshold_ratio(pfa, nu)`

Threshold over mean power for a given `P_fa` in Weibull clutter and its
inverse, the Weibull tail `P(|x|² > t) = exp(−(tΓ(1 + 2/c))^{c/2})`; the K
tail `P(|x|² > t)`, and its threshold by root-finding. For `10⁻⁶`:
13.816 (11.40 dB) for Rayleigh, 95.434 (19.80 dB) for Weibull `c = 1` and
for K `ν = ½`, 59.545 (17.75 dB) for K `ν = 1`. The Rayleigh `10⁻⁶`
threshold in K `ν = 1` clutter passes `P_fa` = 2.117 × 10⁻³.

Theory: [THEORY.md, Chapter 9](THEORY.md#chapter-9--cfar-detection-and-clutter).

---

## Chapter 10 — Phased Arrays and Beamforming

The notebook [notebooks/ch10-phased-arrays.ipynb](notebooks/ch10-phased-arrays.ipynb)
steers a 16-element, half-wavelength array to 0°, 30° and 60° and shows the
same beam shifted in `sin θ`. It shows the grating lobe of a 0.7λ array
steered to 45°, compares uniform and Taylor weighting, and puts a 40 dB
jammer at 20°: uniform weights leave its sidelobe open, MVDR weights null
it, and MVDR from 32 snapshots nulls it less deeply. The last cell plots
the monopulse ratio and inverts it.

### `ula_steering_vector(n, d_over_lambda, theta)`

The steering vector `a_m = exp(i2π(d/λ)(m − (n − 1)/2) sin θ)` of an
`n`-element uniform linear array, phase-centred, `θ` in rad from
broadside. Shape `θ.shape + (n,)`.

### `uniform_array_factor(psi, n)`

The closed form `sin(Nψ/2)/(N sin(ψ/2))`, `ψ = kd(sin θ − sin θ₀)`, 1 at
`ψ = 0`.

### `array_factor(theta, weights, d_over_lambda, theta0=0.0)`

The complex array factor `Σ w_m a_m(θ₀)* a_m(θ)/Σ w_m` of a linear array
with real weights, steered to `θ₀` by phase shifts. It equals the closed
form to 10⁻¹² for uniform weights.

### `array_beamwidth(weights, d_over_lambda, theta0=0.0)`

The exact half-power width in rad: on each side of `θ₀` it steps outward
in `sin θ` to the first point below half power, then root-finds, so any
taper works (it raises `ValueError` if the beam reaches endfire first). For
16 elements at λ/2: 6.359° at broadside, 7.349° at 30° and 12.993° at
60°, against 6.346°, 7.327° and 12.691° from `0.886λ/(Nd cos θ₀)`; a
16-element Hamming taper gives 9.739° at broadside.

### `array_peak_sidelobe_db(weights, oversample=64)`

The peak sidelobe in dB from an oversampled FFT of the weights: −13.15 dB
for 16 uniform elements, −13.26 dB for 1024.

### `taylor_weights(n, sll_db=30.0, nbar=5)`, `array_taper_efficiency(weights)`

A Taylor taper (SciPy's `taylor` window with `norm=False`: unit mean, peak
1.545 for 16 elements at −30 dB) and the taper efficiency
`|Σw|²/(NΣ|w|²)`. The −30 dB, `n̄ = 5` taper on 16 elements gives
−30.01 dB sidelobes, an 8.049° beam (1.266 times uniform) and 0.68 dB of
loss.

### `grating_lobe_directions(d_over_lambda, theta0)`, `max_scan_without_grating_lobes(d_over_lambda)`

The grating-lobe directions `sin θ = sin θ₀ + mλ/d` in visible space, and
the largest grating-free scan `arcsin(λ/d − 1)` (`π/2` for `d ≤ λ/2`, NaN
for `d > λ`, where even broadside has grating lobes). A 0.7λ array steered
to 45° has a lobe at −46.18°; its scan limit is 25.38°, and 41.81° for
0.6λ.

### `scan_loss_db(theta0, exponent=1.0)`

The one-way gain change `exponent · 10 log₁₀ cos θ₀` in dB: −3.01 dB at
60° for a `cos θ` element.

### `monopulse_ratio(theta, n, d_over_lambda, theta0=0.0)`, `monopulse_angle(ratio, n, d_over_lambda, theta0=0.0)`

The ratio `Δ/Σ = i tan(Nψ/4)` of a uniform array split into halves, and its
inversion to an angle. At 1° off broadside for 16 elements at λ/2 it is
0.2229i, and the inversion returns 1°.

### `interference_covariance(n, d_over_lambda, jammer_angles, jnr_db, noise_power=1.0)`

The covariance `σ²I + Σ J_j a(θ_j)a(θ_j)ᴴ` of white noise and point
jammers with per-element jammer-to-noise ratios in dB.

### `mvdr_weights(cov, steering)`, `output_sinr(weights, steering, cov, signal_power=1.0)`

The MVDR (Capon) weights `R⁻¹a/(aᴴR⁻¹a)`, which also work with an estimated
covariance (SMI), and the output SINR `|wᴴa|²P_s/(wᴴRw)`. With a 40 dB
jammer at 20°: uniform weights respond with −20.91 dB there and reach an
SINR of −19.09 dB; MVDR responds with −124.92 dB and keeps 12.0059 dB,
against 12.0412 dB with no jammer.

### `smi_mean_sinr_loss(n, k)`

The Reed–Mallett–Brennan mean SINR ratio `(K + 2 − N)/(K + 1)` of SMI with
`K` snapshots: 0.5455 for `N = 16`, `K = 32`. `K = 72` keeps the mean loss
within 1 dB.

Theory: [THEORY.md, Chapter 10](THEORY.md#chapter-10--phased-arrays-and-beamforming).

---

## Chapter 11 — Tracking

The notebook [notebooks/ch11-tracking.ipynb](notebooks/ch11-tracking.ipynb)
watches the Kalman gain converge to `α = 0.36`, `β = 0.08`, plots Kalata's
`α(Λ)` and `β(Λ)` with the Benedict–Bordner rule, and checks the filter's
covariance and NEES against a seeded Monte Carlo of 2000 trajectories over
60 steps (THEORY.md's worked example runs 4,000 over 100 steps). It
tracks a target through a 5 m/s² turn with `Λ = 0.1` and `Λ = 0.01`, with
the 99 % chi-square gate on the innovations. The last cell plots the lag
against `Λ` and prints the M-of-N confirmation probabilities.

### `cv_model(period, accel_std, meas_std)`

The constant-velocity model of one coordinate with discrete white-noise
acceleration: returns `(F, H, Q, R)` for the state `[position (m),
velocity (m/s)]`, period in s, acceleration std in m/s², measurement std in
m.

### `kalman_predict(x, p, f, q)`, `kalman_update(x, p, z, h, r)`

The prediction `x ← Fx`, `P ← FPFᵀ + Q`, and the update, which returns
`(x, P, innovation ν, innovation covariance S, gain K)`. `x` and `z` may
hold many runs (or independent axes) as rows sharing one `P`.

### `steady_state_kalman(f, h, q, r)`

The steady-state gain and covariances from the discrete algebraic Riccati
equation: `(K, P_pred, P_upd)`. For `T = 1 s`, `σ_w = 1 m/s²`, `σ_v = 10 m`
the gain is `α = 0.36`, `β = 0.08`, and the filtered position std is 6 m.

### `tracking_index(period, accel_std, meas_std)`, `kalata_gains(lam)`, `benedict_bordner_beta(alpha)`

Kalata's tracking index `Λ = σ_w T²/σ_v` (0.1 in the example), the
steady-state α–β pair as a function of it (`α = 0.75`, `β = 0.5` at
`Λ = 1`), and the older choice `β = α²/(2 − α)` (0.079024 at `α = 0.36`).

### `alpha_beta_filter(z, period, alpha, beta, x0=0.0, v0=0.0)`

Runs an α–β filter over measurements `z` (shape `(steps,)` or
`(steps, runs)`), returning filtered positions and velocities.

### `alpha_beta_lag(accel, period, alpha, beta)`

The steady lag `aT²(1 − α)/β` in metres behind a constant acceleration:
40.00 m for `Λ = 0.1` and 465.87 m for `Λ = 0.01` at 5 m/s². A lag of
20 m needs `Λ = 0.1847`.

### `chi2_gate(prob, dof)`, `mahalanobis2(nu, s)`, `nearest_neighbour(z_pred, s, measurements, gate)`

The gate on `νᵀS⁻¹ν` that a true measurement passes with probability
`prob` (9.2103 for 99 % in two dimensions), the squared Mahalanobis
distance of innovations, and the index of the nearest measurement inside
the gate (or −1). With `S = diag(100, 4)` m², a candidate 12 m away along
the first axis beats one 5 m away along the second.

### `m_of_n_probability(p, m, n)`

The probability that at least `m` of `n` scans detect, each with
probability `p`: 0.972 for 2-of-3 at `P_d = 0.9`, 2.998 × 10⁻⁶ at
`P_fa = 10⁻³`, and 0.94208 for 3-of-5 at 0.8.

Theory: [THEORY.md, Chapter 11](THEORY.md#chapter-11--tracking).

---

## Chapter 12 — FMCW Radar and Synthetic Aperture Radar

The notebook [notebooks/ch12-fmcw-sar.ipynb](notebooks/ch12-fmcw-sar.ipynb)
simulates the dechirped signal of a 77 GHz radar sweeping 4 GHz, plots its
range profile, resolves two targets two bins apart, and forms the
range–Doppler map of a 128-chirp sequence with the worked example's two
targets. It simulates an L-band strip-map SAR pass over three point
targets, shows their migration curves in the range-compressed data, and
focuses them with and without RCMC. The last cell compares the azimuth
response of a 2 m and a 4 m antenna.

### `fmcw_beat_frequency(range_m, bandwidth, chirp_time)`

The beat frequency `2RB/(cT)` in Hz: 2.6060 MHz at 5 m for 4 GHz in
51.2 μs.

### `fmcw_range_resolution(bandwidth)`

`c/(2B)` in metres, the `pulse_range_resolution` of a compressed pulse of
width `1/B`: 3.747 cm (3.75 cm) for 4 GHz.

### `fmcw_max_velocity(carrier, bandwidth, chirp_period)`, `fmcw_velocity_resolution(carrier, bandwidth, chirp_period, n_chirps)`

The unambiguous range rate `±λ_c/(4T_r)` and the resolution `λ_c/(2NT_r)`
in m/s, with the sweep-centre wavelength `λ_c = c/(f_c + B/2)` (after the
range FFT the chirp-to-chirp phase follows the centre of the sweep):
±15.812 m/s and 0.2471 m/s for 128 chirps every 60 μs sweeping 77–81 GHz.
A 25 m/s target folds to −6.624 m/s on the map's axis.

### `fmcw_chirp_sequence(ranges, rates, carrier, bandwidth, chirp_time, n_samples, n_chirps, chirp_period, amplitudes=None)`

The complex dechirped signal of a chirp sequence, shape
`(n_chirps, n_samples)`, for point targets at ranges (m) with range rates
(m/s, positive receding), from the exact delay `2(R + vt)/c`, so range
migration and range–Doppler coupling are included.

### `fmcw_range_doppler_map(beat)`

The range–Doppler map: FFT over fast time, then over chirps with zero range
rate in the centre row; row `i` is the range rate `(i − N/2)Δv`, with `Δv`
from `fmcw_velocity_resolution`. The example's targets appear at 5.022 m,
+1.976 m/s and 12.291 m, −4.447 m/s.

### `sar_aperture_length(wavelength_m, range_m, antenna_length)`, `sar_doppler_bandwidth(speed, antenna_length)`, `sar_azimuth_resolution(antenna_length)`, `sar_range_migration(wavelength_m, range_m, antenna_length)`

The synthetic aperture `λR/D`, the Doppler bandwidth `2v/D`, the azimuth
resolution `D/2` (independent of range and wavelength) and the range
migration `√(R² + (L/2)²) − R`. At L band (λ = 0.2398 m), 100 m/s and
3 km with `D = 2 m`: 359.8 m, 100.0 Hz, 1 m and 5.388 m; with `D = 4 m`,
179.9 m, 50.0 Hz, 2 m and 1.348 m. `L` and the migration use the
small-angle beam `λ/D`; `sar_raw_data`'s flat beam (`|sin φ| ≤ λ/(2D)`)
illuminates exactly `2R tan φ`, 360.40 m with 5.407 m of migration for
`D = 2 m`. A C-band satellite (5.66 cm, 10 m,
850 km) has `L` = 4.81 km and 3.40 m of migration.

### `sar_lfm_replica(pulse_bw, pulse_width, fs)`

The baseband LFM range pulse sweeping `−B/2 … +B/2` over `pulse_width`,
sampled at `t = n/fs − τ/2`: `lfm_chirp` on a grid shifted by half a sample,
the grid `sar_raw_data` samples its echoes on.

### `sar_range_compress(raw, pulse_bw, pulse_width, fs)`

Range compression of SAR raw data (rows = pulses, or a single line): the
matched filter for `sar_lfm_replica` along the last axis, by FFT circular
correlation, so column `n` holds the echo that started at fast-time sample
`n`. Away from the wrap-around it equals `fft_correlate` to 10⁻¹³.

### `sar_raw_data(targets, carrier, speed, prf, n_pulses, antenna_length, pulse_bw, pulse_width, fs, r_near, n_range)`

Simulated strip-map echoes, shape `(n_pulses, n_range)`, for targets given
as rows `(x along track, closest slant range R₀, amplitude)` in metres.
Each echo is the LFM pulse delayed by `2R(η)/c` with phase `−4πR(η)/λ`,
received while the target is inside a flat beam of width `λ/D`.

### `sar_range_doppler_image(raw, carrier, speed, prf, pulse_bw, pulse_width, fs, r_near, rcmc=True, r_ref=None)`

The range–Doppler algorithm: range compression (`sar_range_compress`), azimuth FFT, optional
range-cell-migration correction at the reference range, the azimuth
matched filter `exp(i4πR₀(D(f_η) − 1)/λ)`, inverse FFT. Rows are azimuth on
the raw data's grid, columns slant range `r_near + n c/(2fs)`. The
example's three targets come out at their own pixels with azimuth widths
0.886–0.888 m (`0.886 D/2`) and range widths 1.338–1.339 m; without RCMC
the peak drops by 8.24 dB.

### `impulse_response_width(cut, upsample=16)`

The −3 dB width, in input samples, of the main lobe of a band-limited 1-D
response, after FFT interpolation. Multiply by the sample spacing: `v/PRF`
in azimuth, `c/(2fs)` in range. The 4 m antenna's azimuth width is
1.773 m.

Theory: [THEORY.md, Chapter 12](THEORY.md#chapter-12--fmcw-radar-and-synthetic-aperture-radar).

---

## The shared core

The top of [`radar.py`](radar.py) holds the constants and helpers every
chapter uses.

### Constants

`C_LIGHT` (299 792 458 m/s) and `K_B` (1.380649 × 10⁻²³ J/K), exact in
SI, from `scipy.constants`; `T0 = 290.0` K, the IEEE reference noise
temperature; `R_EARTH = 6371.0e3` m, the mean Earth radius.

### `db10(x)`, `db20(x)`, `from_db10(db)`, `from_db20(db)`

Power ratio in dB (`10 log₁₀ x`), amplitude ratio in dB (`20 log₁₀ |x|`),
and their inverses. Vectorized. `db10` and `db20` of zero are −∞, without
a NumPy warning; clip before plotting.

### `wavelength(frequency)`

`λ = c/f` in metres: 2.9979 cm at 10 GHz, 3.893 mm at 77 GHz.

### `thermal_noise_power(bandwidth, noise_figure_db=0.0, temperature=T0)`

Receiver noise `kTBF` in watts: `kT₀` = 4.00388 × 10⁻²¹ W/Hz, −173.98 dBm/Hz;
a 1 MHz receiver with a 3 dB noise figure has −110.98 dBm.

### `complex_noise(shape, power=1.0, rng=None)`

Circular complex Gaussian noise with `E|n|² = power` (each quadrature
`power/2`). Seed `rng` for reproducible runs.

### `energy(signal, dt=1.0)`

`Σ|s|² dt`: J at 1 Ω when `dt` is the sample spacing.

### `fft_correlate(x, h)`

The linear cross-correlation `y[n] = Σ x[k + n] h*[k]` by FFT, equal to
`np.correlate(x, h, "full")`, with the zero lag at index `len(h) − 1`.
This is the matched filter for `h`, used by Chapters 1, 5, 6, 7 and 12.
