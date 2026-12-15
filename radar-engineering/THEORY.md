# Radar Engineering: From the Radar Equation to Synthetic Aperture Radar — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`radar.py`](radar.py) computes. This
companion explains **why**: the derivations behind each stage of a radar,
from the radar equation to SAR image formation, the closed forms the
simulations are checked against, and the places where intuition or a naive
design gives the wrong answer. Each chapter keeps the course's numbering and
has four parts: *Theory*, *Worked example*, *Exercises* (with answers) and
*Test sketch*. The test sketches run as written after `import numpy as np`
and `import radar`, from this directory.

The reader is a third-year undergraduate in electrical engineering or
physics who knows signals and systems (Fourier transforms, convolution,
sampling), probability (Gaussian and Rayleigh densities), basic
electromagnetics, and Python with NumPy.

Every number below is printed and checked by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import:

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

```text
=============================================
 theory scorecard: 296 / 296 checks passed
=============================================
```

Platform for every number: x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17,
with CODATA 2022 constants from `scipy.constants`. The computations are
deterministic (seeded where random); results are printed to at most about
eight significant digits so they do not depend on the linear-algebra
library.

One transmitted waveform followed from antenna to track: the radar equation
sets the signal-to-noise budget, detection theory turns it into
probabilities, the matched filter and pulse compression trade bandwidth for
resolution, Doppler and array processing separate targets in velocity and
angle, CFAR keeps the false-alarm rate constant, and tracking and SAR turn
detections into trajectories and images. The module simulates each stage at
complex baseband and checks it against the closed form.

**Conventions.** Two signs and one symbol change meaning between chapters.
Chapter 8 counts radial velocity positive when the target closes, so an
approaching target has a positive Doppler shift `2v/λ`. Chapter 12's FMCW
code (`fmcw_chirp_sequence`, mixing `tx·rx*`) counts range rate positive
when the target recedes, so its approaching target has the rate −4.5 m/s.
In Chapter 4, `σ²` is the variance of each quadrature, and the complex
noise power is `2σ²`; in Chapters 5 and 9, as in `complex_noise`, `σ²` is
the total power of a complex noise sample.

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
13. [Further reading](#further-reading)

---

## Chapter 1 — Radar Fundamentals: Echoes, Range and the Radar Equation

### Theory

**Echoes and range.** A radar transmits a pulse at `t = 0` and listens. A
target at range `R` returns the pulse after the round-trip delay

    τ = 2R/c,     R = cτ/2,

so 1 μs of delay is 149.9 m of range, and a target at 100 km answers after
667.13 μs. The radar measures time and converts it to range. Everything else
in the course refines that measurement or decides whether an echo is there
at all.

**Unambiguous range.** A pulsed radar repeats its pulse every
`T_r = 1/PRF`. An echo that arrives at `t` after the latest pulse could also
be the echo of an earlier pulse, from a target at `R + c T_r/2`. The receiver
cannot tell them apart, so ranges are unambiguous only up to

    R_u = c T_r/2 = c/(2·PRF),

which is 149.9 km at 1 kHz. A target beyond `R_u` appears at `R mod R_u`.
This is the *second-time-around* echo, and it is missing from the first
pulse interval after the radar starts transmitting. A low PRF buys
unambiguous range but folds Doppler shifts
([Chapter 8](#chapter-8--doppler-processing)). That trade-off sets the PRF of
every pulsed radar.

**Range resolution.** Two point targets `ΔR` apart give echoes `2ΔR/c`
apart. With an uncoded rectangular pulse of width `τ`, the echoes overlap
unless `2ΔR/c ≥ τ`, so the resolution is

    ΔR = cτ/2,

150 m for 1 μs. A rectangular pulse has bandwidth `B ≈ 1/τ`, so `ΔR = c/(2B)`.
The bandwidth form is the general one: resolution is set by bandwidth, not
duration ([Chapter 5](#chapter-5--the-matched-filter)).

**The radar equation.** Follow the power from transmitter to receiver
(Skolnik 2001, ch. 2).

1. An isotropic transmitter of power `P_t` spreads it over a sphere, so the
   power density at `R` is `P_t/(4πR²)`. An antenna of gain `G` concentrates
   it by `G` along its axis.
2. The target intercepts this density and reradiates it. Its *radar cross
   section* `σ` (m²) is defined as the area that, reradiating isotropically,
   would return the observed density
   ([Chapter 3](#chapter-3--targets-and-radar-cross-section)). Back at the
   radar the density is `P_t G σ/((4π)² R⁴)`.
3. The receiving antenna collects power over its effective aperture
   `A_e = Gλ²/(4π)` ([Chapter 2](#chapter-2--antennas-and-propagation)).
4. The receiver adds thermal noise `k T₀ B F` in bandwidth `B` with noise
   figure `F` ([Chapter 4](#chapter-4--noise-and-detection)). A loss factor
   `L ≥ 1` collects the rest (radome, plumbing, processing).

Together, with the same antenna on transmit and receive,

    SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L).

In decibels the products become sums. The budget is written as a column of
terms, each 10 log₁₀ of a power ratio (G in dBi, σ in dBsm, power in dBW), and
the column adds up to the SNR. With a filter matched to the pulse,
`B ≈ 1/τ` and `P_t/B = P_t τ = E`. The SNR then depends on the pulse
energy, not on peak power alone.

**The R⁴ law and maximum range.** Two inverse-square spreadings, out and
back, give `R⁻⁴`. Solving for the range at which the SNR equals a required
`SNR_min`,

    R_max = [P_t G² λ² σ / ((4π)³ k T₀ B F L SNR_min)]^{1/4}.

The fourth root is brutal. Doubling the range costs 12.04 dB, a factor 16
in power, where a one-way link would pay 6.02 dB. Every factor in the
bracket enters as its fourth root. Doubling a dish's diameter quadruples
`G` and `G²` grows by 16, so the dish alone doubles the range.
`SNR_min` comes from detection theory. A steady target needs 13.18 dB,
rounded to 13.2 dB below, for a 90 % probability of detection at a false-alarm probability of 10⁻⁶
([Chapter 4](#chapter-4--noise-and-detection)).

**Where intuition fails.** First, the echo falls as `R⁻⁴`, not `R⁻²`, so
intuition from one-way links overestimates what more power buys. Second, a
longer pulse carries more energy, so it improves detection, but it also
coarsens the resolution `cτ/2`. A pulse can have both a long duration and a fine
resolution only if it is modulated so that `B ≫ 1/τ`, which is pulse
compression ([Chapter 6](#chapter-6--pulse-compression-with-linear-fm)).
Third, detection range and unambiguous range are set by different
parameters, so a radar can detect targets it cannot range.

### Worked example

The program checks the timing relations, then writes the radar equation as
a dB budget for an S-band surveillance radar (1 MW peak, 40 dBi, 3 GHz, 1 μs
pulse, 1 MHz receiver, 3 dB noise figure, 6 dB losses) and a 1 m² target at
100 km, against the linear formula written out. It finds the range for
13.2 dB from the closed form and by bisection. Finally it simulates three
pulse intervals of complex baseband data (`simulate_pulse_echoes`) with
targets at 60 and 160 km, echo amplitudes `∝ R⁻²`, and matched-filters each
interval (`fft_correlate`).

```text
  PRF = 1 kHz: unambiguous range c/(2 PRF) = 149.896 km
  [PASS] R_u = c/(2 PRF), c = 299792458 m/s exact: got 149896.229, expected 149896.229 (tol 1e-06)
  tau = 1 us: range resolution c tau/2 = 149.896 m; R = 100 km: delay 2R/c = 667.1282 us
  [PASS] delta R = c tau/2: got 149.896229, expected 149.896229 (tol 1e-09)
  [PASS] R = c tau/2 inverts tau = 2R/c: got 100000, expected 100000 (tol 1e-08)
  link budget: P_t = 1 MW, G = 40 dBi, f = 3 GHz, sigma = 1 m^2, R = 100 km,
               B = 1 MHz, F = 3 dB, L = 6 dB, T0 = 290 K
    P_t   (dBW)         +60.00
    G^2   (dB)          +80.00
    lam^2 (dB m^2)      -20.01
    sigma (dBsm)         +0.00
    -(4 pi)^3           -32.98
    -R^4  (dB m^4)     -200.00
    -kT   (dBW/Hz)     +203.98
    -B    (dB Hz)       -60.00
    -F    (dB)           -3.00
    -L    (dB)           -6.00
    SNR (dB)            +21.99
  [PASS] dB budget = 10 log10 of the linear radar equation (written out): got 21.99288024, expected 21.99288024 (tol 1e-09)
  [PASS] module radar_equation_snr agrees (dB): got 21.99288024, expected 21.99288024 (tol 1e-09)
  doubling the range costs 12.04 dB (R^-4); a one-way R^-2 law would cost 6.02 dB
  [PASS] SNR(R)/SNR(2R) = 40 log10 2 dB: got 12.04119983, expected 12.04119983 (tol 1e-09)
  required SNR 13.2 dB: R_max = 165.89 km (> R_u = 149.90 km)
  [PASS] R_max = R0 10^((SNR(R0) - SNR_req)/40): got 165890.6871, expected 165890.6871 (tol 1e-06)
  [PASS] R_max = root of SNR(R) = SNR_req (bisection): got 165890.6871, expected 165890.6871 (tol 0.001)
  simulated echoes, fs = 10 MHz (range bin 14.99 m), targets at 60 km and 160 km, 3 PRIs:
    PRI 0: peaks at 60.003 km (|y| = 10.000)
    PRI 1: peaks at 10.103 km (|y| = 1.406), 60.003 km (|y| = 10.000)
    PRI 2: peaks at 10.103 km (|y| = 1.406), 60.003 km (|y| = 10.000)
  [PASS] PRI 0: only the 60 km target (the 160 km echo of pulse 0 arrives in PRI 1)
  [PASS] PRI 2: near peak at 60 km (to half a range bin): got 60003.46047, expected 60000 (tol 7.5)
  [PASS] PRI 2: folded peak at 160 km - c/(2 PRF) (to half a bin): got 10103.00583, expected 10103.771 (tol 7.5)
  [PASS] apparent_range(160 km) = 160 km - R_u: got 10103.771, expected 10103.771 (tol 1e-06)
    echo power ratio -17.04 dB; read at the apparent range, a 1 m^2 target looks like -47.99 dBsm
  [PASS] echo power ratio = 40 log10(60/160) dB: got -17.03874929, expected -17.03874929 (tol 1e-09)
  [PASS] radar equation: sigma_app at R_app gives the SNR of 1 m^2 at 160 km: got 13.82808093, expected 13.82808093 (tol 1e-09)
```

The column adds to 21.99 dB, the linear formula to the same nine digits.
The 13.2 dB requirement is met out to 165.89 km, which is beyond the 1 kHz
PRF's unambiguous 149.90 km. The simulation shows what that costs. In the
first interval only the 60 km target appears. From the second interval on,
the 160 km target shows up at 10.103 km, within half a 15 m range bin of
`160 − 149.896` km, with an echo 17.04 dB below the 60 km one. A processor
that believes the apparent range would credit the 1 m² target with an RCS of
−47.99 dBsm (`(R_app/R)⁴`) and probably drop it as clutter. Real radars break
the ambiguity by changing the PRF from dwell to dwell: a folded echo moves
while a true one stays put, and the apparent ranges at staggered PRFs are
unfolded with the same residue (Chinese-remainder) arithmetic that
[Chapter 8](#chapter-8--doppler-processing) develops for Doppler.

### Exercises

1. What PRF gives an unambiguous range of 300 km?
2. Show that, at fixed aperture efficiency, `R_max ∝ D` for a dish of
   diameter `D`. Check with the budget above.
3. Keep the peak power and lengthen the pulse to 10 μs with a matched
   100 kHz receiver. Find `R_max` and the range resolution. What would pulse
   compression to 1 MHz bandwidth give?
4. Rewrite the radar equation in terms of the pulse energy `E = P_t τ`, with
   `Bτ = 1`, and explain why a long low-power pulse and a short high-power
   pulse of the same energy have the same detection range.

<details><summary>Answers</summary>

1. `PRF = c/(2R_u) = 499.65 Hz`.
2. `G = η(πD/λ)²`, so `G² ∝ D⁴`, and `R_max ∝ (G²)^{1/4} ∝ D`. Adding 6.02 dB
   of gain doubles `R_max` exactly, from 165.89 km to 331.78 km.
3. The bandwidth falls by 10 dB, so the SNR rises by 10 dB and `R_max` by
   `10^{10/40}`, to 295.00 km. The resolution coarsens to 1499.0 m.
   With pulse compression to 1 MHz the matched filter still collects the
   whole energy of the 10 μs pulse, so the detection range stays at
   295.00 km while the resolution returns to 149.9 m
   ([Chapter 6](#chapter-6--pulse-compression-with-linear-fm)).
4. `SNR = E G² λ² σ/((4π)³ R⁴ k T₀ F L)`. Only energy on target counts,
   so a long, low-power pulse (or many pulses integrated,
   [Chapter 4](#chapter-4--noise-and-detection)) is as good as a short
   powerful one, which is how solid-state radars with modest peak power
   reach long ranges.

```text
  --- exercise answers
  1. R_u = 300 km needs PRF <= 499.65 Hz
  [PASS] 1. PRF = c/(2 R_u): got 499.6540967, expected 499.6540967 (tol 1e-09)
  2. dish diameter x2 (G +6.02 dB): R_max = 331.78 km = 2.0000 x
  [PASS] 2. R_max scales with D (G^2 ~ D^4): got 2, expected 2 (tol 1e-12)
  3. tau = 10 us, B = 100 kHz: SNR +10 dB, R_max = 295.00 km, resolution 1499.0 m
  [PASS] 3. R_max x 10^(10/40): got 294999.9932, expected 294999.9932 (tol 1e-06)
  [PASS] 3. resolution c (10 us)/2: got 1498.96229, expected 1498.96229 (tol 1e-09)
```
</details>

### Test sketch

```python
assert abs(radar.unambiguous_range(1e3) - 299792458 / 2e3) < 1e-6
assert abs(radar.pulse_range_resolution(1e-6) - 149.896229) < 1e-6
p = dict(peak_power=1e6, gain_db=40, frequency=3e9, rcs=1, bandwidth=1e6,
         noise_figure_db=3, losses_db=6)
snr = radar.radar_equation_snr(target_range=np.array([1e5, 2e5]), **p)
assert abs(radar.db10(snr[0] / snr[1]) - 40 * np.log10(2)) < 1e-9
rows = radar.radar_link_budget(target_range=1e5, **p)
assert abs(sum(v for _, v in rows) - radar.db10(snr[0])) < 1e-9
rmax = radar.max_detection_range(13.2, **p)
assert abs(radar.db10(radar.radar_equation_snr(target_range=rmax, **p)) - 13.2) < 1e-9
assert abs(radar.apparent_range(160e3, 1e3) - (160e3 - radar.unambiguous_range(1e3))) < 1e-6
```

---

## Chapter 2 — Antennas and Propagation

### Theory

**Gain and effective aperture.** Gain is the radiated intensity in a
direction relative to an isotropic radiator of the same input power. By
reciprocity the same antenna, receiving, collects the power falling on an
effective area

    A_e = G λ²/(4π),     G = 4π A_e/λ².

A uniformly illuminated aperture of physical area `A` has `A_e = A`. Any
other illumination has `A_e = η A` with an aperture efficiency `η < 1`. The
40 dBi antenna of [Chapter 1](#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation)
at 3 GHz needs `A_e = 7.947 m²`, a uniformly lit dish 3.181 m across.

**The far field is a Fourier transform.** Let a line aperture of length
`D` carry the illumination `w(x)`. Far from it (beyond about `2D²/λ`), the
contributions from `x` reach the direction `θ` with phase `kx sin θ`, so

    E(u) = ∫_{−1/2}^{1/2} w(ξ) e^{i2πuξ} dξ,     u = (D/λ) sin θ,

with `ξ = x/D`. The pattern is the Fourier transform of the illumination, as a
windowed DFT is the transform of its window, with angle in the role of
frequency
([python-audio, Chapter 8](../python-audio/THEORY.md#8-the-fft-derivation-eigenstructure-windows)).
Uniform illumination gives

    E(u) = sin(πu)/(πu).

The half-power points, `sinc²(u) = ½`, lie at `u = ±0.4429`, so the
half-power beamwidth is `0.886 λ/D` radians. The first nulls are at
`u = ±1`. The first sidelobe sits where `tan(πu) = πu`, at `u = 1.4303`, and
is −13.26 dB below the peak. For a circular aperture of diameter `D` with
radial illumination `w(ρ)`, `ρ = 2r/D`, the transform is a Hankel transform:

    E(u) = ∫₀¹ w(ρ) J₀(πuρ) ρ dρ / ∫₀¹ w(ρ) ρ dρ.

Uniform illumination gives the Airy pattern `2J₁(πu)/(πu)`. Its beamwidth
is `1.029 λ/D`, its first null is at `j₁,₁/π = 1.22 λ/D` (the Rayleigh
criterion of optics), and its first sidelobe, at a zero of `J₂`, is −17.57 dB.

**Tapering.** Lowering the illumination towards the edges lowers the
sidelobes, at the price of a wider beam and less gain. The gain relative to
uniform illumination is the taper efficiency

    η_t = |∫ w|² / ∫ w²  ≤ 1

(Cauchy–Schwarz, with equality only for constant `w`). A cosine taper has
`η_t = 8/π²`, first nulls at `u = 3/2`, and sidelobes at −23.00 dB. Sidelobes,
beamwidth and efficiency cannot all be improved at once (Balanis 2016).

**The radar horizon.** The atmosphere's refractive index falls with
height, so rays bend downward. For the standard atmosphere this is
equivalent to straight rays over an Earth of radius `k R_e`, with `k = 4/3`.
The tangent from height `h` has length `√((kR_e + h)² − (kR_e)²)`, so

    d ≈ √(2 k R_e h) = 4.12 √h km   (h in metres).

A radar and a target see each other out to the sum of their horizons.

**Multipath and lobing.** Over a smooth sea, a target at height `h_t` and
ground range `R` is reached by a direct ray and a ray reflected at grazing
incidence with coefficient close to −1. The paths differ by
`Δ ≈ 2 h_r h_t/R`, so the one-way field relative to free space is

    F = |1 − e^{ikΔ}| = 2 |sin(2π h_r h_t/(λR))|.

The echo returns over the same two paths, so the received power is
multiplied by `F⁴`. It vanishes at `R_n = 2h_r h_t/(nλ)` and reaches
`F⁴ = 16` (+12.04 dB) at `R = 4h_r h_t/((2n + 1)λ)`. Beyond the last lobe,
at `R = 4h_r h_t/λ`, `F ≈ 4π h_r h_t/(λR)` and the echo power falls as
`F⁴/R⁴ ∝ R⁻⁸`. In terms of `x = 2πh_r h_t/(λR)`, the local slope of the echo
power is

    d(10 log₁₀ P)/d(log₁₀ R) = −40 (1 + x cot x)  dB/decade,

which is −40 at a lobe peak (`x = π/2`) and −80 as `x → 0`. Seen in
elevation, the lowest lobe points at `λ/(4h_r)` above the horizon.

**Atmospheric attenuation.** Oxygen, water vapour and rain absorb energy.
A one-way specific attenuation `α` (dB/km) adds a two-way loss `2αR` (dB) to
`L`. Since the loss grows with `R`, the maximum range solves
`40 log₁₀(R_f/R) = 2αR` (`R` in km), with `R_f` the free-space range. For
constant `α` the root is `R = W(cR_f)/c`, with Lambert's `W` and
`c = α ln 10/20` per km; the course finds it numerically, which also
works when `α` varies along the path (Skolnik 2001).

**Where intuition fails.** A ground-based radar does not see low targets
uniformly. A sea skimmer at constant height flies through nulls, where no
power helps, and lobes 12 dB above free space. Beyond the last lobe it fades
as `R⁻⁸`. Near the surface the free-space radar equation errs both ways.

### Worked example

The program computes the effective aperture of Chapter 1's antenna. It
evaluates five aperture patterns by quadrature of the Fourier and Hankel
integrals and compares each with its closed form: `sinc(u)`,
`cos(πu)/(1 − 4u²)` for the cosine taper, a sum of three sincs for the
Hamming taper, `2J₁(x)/x`, and `8J₂(x)/x²` for the parabolic taper `1 − ρ²`.
`beam_metrics` root-finds each beamwidth, null and sidelobe. Then come the
horizon, the lobing of a 10 GHz radar at 20 m against a target at 5 m, and
Chapter 1's range with `α = 0.01 dB/km`.

```text
  G = 40 dBi at 3 GHz: A_e = G lam^2/(4 pi) = 7.947 m^2, a uniformly lit dish of diameter 3.181 m
  [PASS] A_e = 10^4 lam^2/(4 pi): got 7.946740518, expected 7.946740518 (tol 1e-09)
  [PASS] G = (pi D/lam)^2 for that dish (dB): got 40, expected 40 (tol 1e-09)
  aperture      taper       HPBW (lam/D)  1st null (lam/D)  peak sidelobe  taper eff.
  line          uniform         0.8859        1.0000         -13.26 dB    1.0000
  [PASS] line uniform: numerical pattern = closed form to 1e-6 (max err 5.9e-07)
  line          cosine          1.1890        1.5000         -23.00 dB    0.8106
  [PASS] line cosine: numerical pattern = closed form to 1e-6 (max err 1.4e-07)
  line          hamming         1.3030        2.0000         -42.67 dB    0.7338
  [PASS] line hamming: numerical pattern = closed form to 1e-6 (max err 8.7e-08)
  circular      uniform         1.0290        1.2197         -17.57 dB       -
  [PASS] circular uniform: numerical pattern = closed form to 1e-6 (max err 2.8e-15)
  circular      parabolic       1.2697        1.6347         -24.64 dB       -
  [PASS] circular parabolic: numerical pattern = closed form to 1e-6 (max err 1.1e-15)
  Hamming line: peak sidelobe -42.6750 dB from the closed form, -42.6749 dB from the 2000-point integral
  [PASS] Hamming line: integral sidelobe vs closed form (dB): got -42.67492796, expected -42.67503104 (tol 0.0002)
  uniform line: half power at u = 0.4429, first sidelobe at u = 1.4303 (tan(pi u) = pi u)
  [PASS] uniform line: HPBW = 2u, sinc^2(u) = 1/2: got 0.885893037, expected 0.8858929414 (tol 1e-06)
  [PASS] uniform line: sidelobe at tan(pi u) = pi u, 20 log|sinc|: got -13.26145158, expected -13.26145888 (tol 2e-05)
  [PASS] uniform line: first null at u = 1: got 1.000000004, expected 1 (tol 1e-05)
  [PASS] uniform circle: HPBW from (2J1(x)/x)^2 = 1/2: got 1.02899397, expected 1.02899397 (tol 1e-06)
  [PASS] uniform circle: sidelobe 2J1(x)/x at J2(x) = 0: got -17.57014993, expected -17.57014993 (tol 1e-06)
  [PASS] uniform circle: first null j_{1,1}/pi: got 1.219669887, expected 1.219669891 (tol 1e-05)
  [PASS] parabolic circle: first null j_{2,1}/pi: got 1.634719355, expected 1.63471935 (tol 1e-05)
  [PASS] cosine line: first null at u = 3/2: got 1.499999994, expected 1.5 (tol 1e-05)
  [PASS] cosine line: efficiency 8/pi^2: got 0.8105696358, expected 0.8105694691 (tol 1e-06)
  [PASS] Hamming line: efficiency 0.54^2/(0.54^2 + 0.46^2/2): got 0.7337695018, expected 0.7337695018 (tol 1e-06)
  Hamming vs uniform line: sidelobe -29.41 dB, beamwidth x 1.471, gain x 0.7338 (-1.344 dB)
  [PASS] Hamming gain loss = SNR loss of a Hamming pulse-compression taper, Chapter 6 (dB): got 1.344403431, expected 1.344403431 (tol 1e-06)
  the 40 dBi dish: HPBW = 1.029 lam/D = 1.852 deg
  [PASS] dish beamwidth (deg) from the Airy closed form: got 1.852189146, expected 1.852189146 (tol 1e-06)
  4/3-earth horizon: d = sqrt(2 k R_e h) = 4.1218 sqrt(h) km (h in m)
  [PASS] horizon coefficient sqrt(2 (4/3) 6371 km x 1 m): got 4.121811899, expected 4.121811899 (tol 1e-12)
  radar at 20 m, target at 5 m: line of sight to 27.65 km (exact tangent geometry 27.65 km)
  [PASS] horizon: approximation vs exact tangent lengths (m): got 27649.95479, expected 27649.967 (tol 0.1)
  10 GHz, h_radar = 20 m, h_target = 5 m: last lobe peak 4 h_r h_t/lam = 13.343 km, nulls at 6.671 km/n
     R (km)   F^4 flat-earth (dB)   F^4 exact geometry (dB)
      3.336          < -60               < -60
      4.448         +12.04              +12.04
      6.671          < -60               < -60
     13.343         +12.04              +12.04
     20.000          +9.55               +9.55
     25.000          +6.89               +6.89
  [PASS] nulls (n = 1, 2): flat-earth F < 1e-9
  [PASS] lobe peaks: F^4 = 16 (+12.04 dB): got 12.04119983, expected 12.04119983 (tol 1e-09)
  max |F_exact - F_flat| over 3-30 km: 2.7e-04
  [PASS] exact geometry agrees with the flat-earth F to 1e-3 over 3-30 km
  echo power slope at R = 20.01 km: -64.18 dB/decade (-40(1 + x cot x) = -64.18; free space -40, x -> 0: -80)
  [PASS] slope at 20.01 km vs -40(1 + x cot x), x = 2 pi h_r h_t/(lam R): got -64.18397497, expected -64.18399152 (tol 0.01)
  echo power slope at R = 27.65 km: -72.03 dB/decade (-40(1 + x cot x) = -72.03; free space -40, x -> 0: -80)
  [PASS] slope at 27.65 km vs -40(1 + x cot x), x = 2 pi h_r h_t/(lam R): got -72.02881948, expected -72.02883721 (tol 0.01)
  Chapter 1 radar, alpha = 0.01 dB/km one way: R_max 165.89 km -> 141.03 km (x 0.850; two-way loss 2.82 dB)
  [PASS] attenuated R_max solves 40 log10(R_free/R) = 2 alpha R (dB): got 2.820574857, expected 2.820574857 (tol 1e-06)
```

The quadrature matches the closed forms to 10⁻⁶ and gives the classical
constants. The Hamming sidelobe is −42.675 dB in closed form, which rounds
to the −42.68 dB quoted in Chapter 6; the table prints −42.67 because the
2000-point integral lands 10⁻⁴ dB above it. The Hamming taper buys 29.41 dB of sidelobe with a beam 1.471
times wider and 1.344 dB of gain, the same loss a Hamming window costs in
pulse compression ([Chapter 6](#chapter-6--pulse-compression-with-linear-fm)).
The 3.181 m dish has a 1.852° beam. The sea skimmer is in line of sight to
27.65 km. Inside that it vanishes in nulls at 6.671 and 3.336 km, and is
12.04 dB above free space at 13.343 and 4.448 km. Beyond the last lobe the
echo falls at 64.18 dB/decade at 20.01 km and 72.03 at the horizon, on its way
to 80. The flat-earth formula agrees with the exact geometry to
2.7 × 10⁻⁴. An attenuation of 0.01 dB/km cuts 165.89 km to 141.03 km, a
factor 0.850 for 2.82 dB: range is expensive to buy and cheap to lose.

### Exercises

1. What dish diameter gives 40 dBi at 3 GHz with an aperture efficiency
   of 0.6?
2. A radar on a 25 m mast watches for a sea skimmer at 5 m. How far is
   the line of sight?
3. At what elevation does the lowest multipath lobe point, for the 20 m,
   10 GHz radar of the worked example? Check it against the range of the
   last lobe peak.
4. Show that the cosine taper `w(ξ) = cos πξ` has the pattern
   `(2/π) cos(πu)/(1 − 4u²)` (before normalization), first nulls at
   `u = ±3/2`, and taper efficiency `8/π²`.

<details><summary>Answers</summary>

1. `A_e = 7.947 m² = 0.6 · πD²/4`, so `D = 4.107 m`, against 3.181 m for
   a uniformly lit dish.
2. `4.1218 (√25 + √5) = 29.83 km`.
3. The lobes are the maxima of `sin(2π h_r h_t/(λR))`. With `h_t/R = sin ε`
   the first is at `sin ε = λ/(4h_r)`, 0.3747 mrad = 0.0215°. A target at
   5 m is at that elevation at `R = 4h_r h_t/λ`, the last lobe peak.
4. Write `cos(πξ) cos(2πuξ)` as half the sum of `cos(π(1 ± 2u)ξ)` and
   integrate over `|ξ| ≤ ½` to get
   `cos(πu)[1/(π(1 + 2u)) + 1/(π(1 − 2u))] = (2/π) cos(πu)/(1 − 4u²)`.
   The zero of `cos πu` at `u = ½` cancels against the denominator, so the
   first null is at `u = 3/2`. With `∫w = 2/π` and `∫w² = ½`,
   `η_t = 8/π²`.

```text
  --- exercise answers
  1. 40 dBi at 3 GHz with aperture efficiency 0.6: D = 4.107 m
  [PASS] 1. D = sqrt(4 A_e/(0.6 pi)) from G = 0.6 (pi D/lam)^2: got 10000, expected 10000 (tol 1e-06)
  2. mast at 25 m, sea skimmer at 5 m: 29.83 km
  [PASS] 2. 4.1218 (sqrt 25 + sqrt 5) km: got 29.82571109, expected 29.82571109 (tol 1e-09)
  3. lowest lobe at elevation lam/(4 h_r) = 0.3747 mrad = 0.0215 deg
  [PASS] 3. lowest lobe: height of the F maximum at 10 km / 10 km (rad): got 0.0003747405725, expected 0.0003747405725 (tol 1e-09)
```
</details>

### Test sketch

```python
u = np.linspace(0, 5, 501)
assert np.max(np.abs(radar.line_aperture_pattern(u) - np.sinc(u))) < 1e-6
hpbw, null, psl = radar.beam_metrics(lambda v: radar.line_aperture_pattern(v))
assert abs(hpbw - 0.8859) < 1e-4 and abs(null - 1) < 1e-5 and abs(psl + 13.26) < 0.01
hpbw, null, psl = radar.beam_metrics(lambda v: radar.circular_aperture_pattern(v))
assert abs(hpbw - 1.0290) < 1e-4 and abs(psl + 17.57) < 0.01
assert abs(radar.taper_efficiency("cosine") - 8 / np.pi**2) < 1e-6
assert abs(radar.radar_horizon(1.0) / 1e3 - 4.1218) < 1e-4
r = np.linspace(3e3, 30e3, 100)
assert np.max(np.abs(radar.two_ray_propagation_factor(r, 20, 5, 10e9)
                     - radar.flat_earth_propagation_factor(r, 20, 5, 10e9))) < 1e-3
```

---

## Chapter 3 — Targets and Radar Cross Section

### Theory

**Definition.** The radar cross section is the area that, intercepting the
incident power density and reradiating it isotropically, would produce the
observed scattered density at the radar:

    σ = lim_{R→∞} 4πR² |E_s|²/|E_i|²   (m²).

It depends on frequency, aspect and polarization, has little to do with
physical size, and is quoted in dBsm, `10 log₁₀(σ/1 m²)`. It is the `σ` of
the radar equation
([Chapter 1](#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation)).

**The conducting sphere: the Mie series.** The sphere's RCS is known
exactly at every frequency (Mie 1908). Expanding the incident wave in vector
spherical harmonics and requiring the tangential electric field to vanish on
`r = a` fixes the coefficient of each multipole `n`:

    a_n = j_n(x)/h_n(x),     b_n = [x j_n(x)]′/[x h_n(x)]′,     x = ka,

with the spherical Bessel function `j_n` and the Hankel function
`h_n = j_n + i y_n`. Summing the multipoles in the backward direction gives

    σ/πa² = (1/x²) |Σ_{n≥1} (−1)ⁿ (2n + 1)(a_n − b_n)|².

The terms decay rapidly once `n > x`, and `n_max = x + 4x^{1/3} + 2`
suffices (Wiscombe 1980). The series has three regions (Ruck et al. 1970):

- **Rayleigh, `ka ≪ 1`.** The sphere acts as an induced electric and
  magnetic dipole. Then `σ = 9πk⁴a⁶ = πa² · 9(ka)⁴`, so `σ ∝ λ⁻⁴`, and the
  total scattered power is `(10/3)(ka)⁴ πa²`.
- **Resonance, `0.5 ≲ ka ≲ 10`.** The specular echo interferes with a
  *creeping wave* that travels around the shadow side, an extra path of
  `(2 + π)a`. The RCS oscillates about `πa²`.
- **Optical, `ka ≫ 1`.** The creeping wave decays and only the specular
  point remains. Geometrical optics gives `σ = πρ₁ρ₂` for principal radii of
  curvature `ρ₁, ρ₂` there, so `σ → πa²`. The total scattered power tends to
  `2πa²`, twice the shadow (the extinction paradox: the diffracted wave that
  forms the shadow carries as much power as the reflected one).

**Flat plate and corner reflector.** A flat plate of area `A ≫ λ²` at
normal incidence acts as an aperture antenna. It collects with area `A` and
reradiates with gain `4πA/λ²`, so

    σ = 4πA²/λ².

Tilting an `a × b` plate by `θ` about its `b` edge gives the
physical-optics pattern

    σ(θ) = (4πA²/λ²) cos²θ [sin(ka sin θ)/(ka sin θ)]²,

with a first null at `sin θ = λ/(2a)`. The specular flash is narrow. A
triangular trihedral corner reflector returns the wave towards the source
by three reflections over a wide cone of angles. On its axis it behaves as a
plate of effective area `a²/√3`, so

    σ = 4πa⁴/(3λ²)

for an edge length `a` (Knott et al. 1993). Corner reflectors are the
calibration targets of radar and SAR
([Chapter 12](#chapter-12--fmcw-radar-and-synthetic-aperture-radar)).

**Fluctuating targets.** An aircraft is many scatterers whose phasors add.
A small change of aspect reshuffles the phases. If no scatterer dominates,
the sum is a circular Gaussian phasor, so its power, and the RCS, is
exponentially distributed (chi-square with 2 degrees of freedom). If one
scatterer dominates many small ones, a chi-square density with 4 degrees of
freedom fits better. Swerling (1960) named the cases:

    Swerling 1, 2:  p(σ) = (1/σ̄) e^{−σ/σ̄}
    Swerling 3, 4:  p(σ) = (4σ/σ̄²) e^{−2σ/σ̄}

Cases 1 and 3 change from scan to scan, cases 2 and 4 from pulse to pulse,
and Swerling 0 (or 5) is steady. For one pulse, averaging the steady-target
`P_d` of [Chapter 4](#chapter-4--noise-and-detection) over `p(σ)` gives
closed forms. In Swerling 1 the signal is itself circular Gaussian, so
signal plus noise has power `1 + S̄` in noise units, its square-law output is
exponential, and with the threshold `η = −ln P_fa`,

    P_d = e^{−η/(1 + S̄)} = P_fa^{1/(1 + S̄)},     S̄ = ln P_fa/ln P_d − 1.

The Laplace transform of the chi-square-4 mixture gives, for Swerling 3,

    P_d = e^{−η/(1 + S̄/2)} [1 + η (S̄/2)/(1 + S̄/2)²].

With one pulse, cases 2 and 4 coincide with 1 and 3. They differ once
several pulses are integrated, because independent pulses average out the
fades.

**Where intuition fails.** In the resonance region the sphere's RCS
oscillates around `πa²` and exceeds it by a factor of 3.65 near `ka = 1`.
Below it, small targets vanish as `λ⁻⁴`, which is why rain is nearly
invisible to long-wavelength radars. Fluctuation costs SNR at high `P_d`,
where a fade on the one pulse that matters is a miss. At low `P_d` it helps,
because an occasional strong glint is a detection.

### Worked example

The program evaluates the Mie series (`sphere_rcs_normalized`) from
`ka = 0.05` to 50 and checks it against an independent implementation that
builds the Bessel functions by recurrence, and against the Rayleigh and
optical limits. Then come a 10 cm sphere at three frequencies, the plate and
trihedral at 10 GHz (the tilt pattern checked against a numerical
physical-optics integral), and the single-pulse SNR of Swerling 0, 1 and 3
targets. The fluctuating cases are checked by integrating the Marcum `P_d`
over `p(σ)` and by a seeded Monte Carlo of 40,000 trials, accepted within 3
standard errors.

```text
  conducting sphere, sigma/(pi a^2) from the Mie series:
      ka     sigma/pi a^2    9 (ka)^4     region
     0.050     5.6224e-05    5.625e-05    Rayleigh
     0.100    0.000898337       0.0009    Rayleigh
     0.200      0.0142935       0.0144    Rayleigh
     0.500       0.529576       0.5625    resonance
     1.000        3.63757            9    resonance
     1.028        3.65495        10.05    resonance
     2.000        1.00814          144    resonance
     5.000        1.16884         5625    resonance
    10.000        0.92923        9e+04    optical
    20.000       0.966357     1.44e+06    optical
    50.000       0.995918    5.625e+07    optical
  [PASS] Mie series (scipy Bessel) = independent recurrence implementation to 1e-9 (relative)
  Rayleigh: sigma/(9 (ka)^4 pi a^2) - 1 = -4.627e-04 (ka = 0.05), -1.848e-03 (ka = 0.1); ratio 3.995
  [PASS] ka = 0.05: sigma/pi a^2 -> 9 (ka)^4 (relative): got 0.999537311, expected 1 (tol 0.001)
  [PASS] Rayleigh correction is O((ka)^2): deviation ratio for ka x 2: got 3.994530012, expected 4 (tol 0.01)
  total scattering: Q(0.05)/(10/3 (ka)^4) = 1.00060; Q(100) = 2.0081 (-> 2)
  [PASS] Rayleigh total scattering (10/3)(ka)^4 (relative): got 1.000599843, expected 1 (tol 0.001)
  [PASS] optical: total scattering -> 2 pi a^2 (extinction paradox): got 2.0081024, expected 2 (tol 0.01)
  [PASS] optical: ka = 50 backscatter -> pi a^2: got 0.9959176969, expected 1 (tol 0.01)
  resonance peak: sigma/pi a^2 = 3.6550 at ka = 1.028 (lambda = 6.111 a)
  [PASS] resonance peak value, recurrence implementation: got 3.654954173, expected 3.654954173 (tol 1e-09)
  [PASS] peak exceeds the optical value by > 5 dB
  sphere a = 10 cm:
    f =     100 MHz  ka =   0.210  sigma = 5.4111e-04 m^2 =  -32.67 dBsm
    f =     477 MHz  ka =   1.000  sigma = 1.1427e-01 m^2 =   -9.42 dBsm
    f =   10000 MHz  ka =  20.958  sigma = 3.0271e-02 m^2 =  -15.19 dBsm
    Rayleigh: sigma(100 MHz)/sigma(50 MHz) = 15.902 (lambda^-4: 16)
  [PASS] lambda^-4 law at ka ~ 0.1-0.2 (to the O((ka)^2) correction): got 15.90218894, expected 16 (tol 0.1)
  [PASS] optical: 10 GHz sphere -> pi a^2 dBsm: got -15.18979981, expected -15.02850127 (tol 0.2)
  10 GHz: 1 m x 1 m plate 41.46 dBsm; trihedral, 1 m edges 36.68 dBsm
  [PASS] plate 4 pi A^2/lam^2 (dBsm): got 41.45568458, expected 41.45568458 (tol 1e-09)
  [PASS] trihedral = plate of effective area a^2/sqrt(3): got 4660.657656, expected 4660.657656 (tol 1e-06)
  plate tilted by theta (physical optics):  0.000 deg: +41.46 dBsm, 0.500 deg: +35.92 dBsm, 1.000 deg: +24.06 dBsm, 2.000 deg: +22.84 dBsm
    first null at sin(theta) = lam/(2a): 0.859 deg
  [PASS] PO closed form = numerical surface integral (midpoint rule) to 1e-5 relative
  [PASS] null of the closed form at theta = asin(lam/2a): got 2.124187379e-29, expected 0 (tol 1e-09)
  single pulse, P_d = 0.9, P_fa = 1e-6: required mean SNR
    Swerling 0:  13.18 dB  (fluctuation loss +0.00 dB)
    Swerling 1:  21.14 dB  (fluctuation loss +7.96 dB)
    Swerling 3:  17.30 dB  (fluctuation loss +4.11 dB)
  [PASS] Swerling 1 closed form: SNR = ln P_fa/ln P_d - 1 (dB): got 21.1436432, expected 21.1436432 (tol 1e-08)
  [PASS] Swerling 1: Marcum Q averaged over the chi-square(2) SNR density: got 0.9, expected 0.9 (tol 1e-07)
  [PASS] Swerling 3: Marcum Q averaged over the chi-square(4) SNR density: got 0.9, expected 0.9 (tol 1e-07)
    Monte Carlo, Swerling 1, 40000 trials at 21.14 dB: P_d = 0.8981 (3 s.e. = 0.0045)
  [PASS] Swerling 1: Monte Carlo P_d within 3 standard errors: got 0.8981, expected 0.9 (tol 0.0045)
    Monte Carlo, Swerling 3, 40000 trials at 17.30 dB: P_d = 0.8995 (3 s.e. = 0.0045)
  [PASS] Swerling 3: Monte Carlo P_d within 3 standard errors: got 0.899475, expected 0.9 (tol 0.0045)
  at P_d = 0.3: Swerling 0 10.30 dB, Swerling 1 10.20 dB (fluctuation helps)
  [PASS] Swerling 1 at P_d = 0.3, closed form (dB): got 10.20151367, expected 10.20151367 (tol 1e-08)
  [PASS] below some P_d the fluctuating target needs less SNR
```

Up to `ka = 0.2` the RCS follows `9(ka)⁴` to better than 1 %, and the
error falls by 3.995 when `ka` halves. At `ka = 1.028`, a circumference of
about one wavelength (`λ = 6.111a`), it peaks at 3.6550 times `πa²`, then
settles towards 0.9959 at `ka = 50`, while the total scattering tends to
2.0081. The 10 cm sphere is −32.67 dBsm at 100 MHz, −9.42 dBsm at 477 MHz
and −15.19 dBsm at 10 GHz: brightest in the resonance region. The 1 m² plate
is 41.46 dBsm head-on, 35.92 dBsm at 0.5°, and has a null at 0.859°. The
trihedral gives 36.68 dBsm on its axis and, unlike the plate, keeps a large
RCS over a wide cone. Fluctuation costs 7.96 dB
(Swerling 1) or 4.11 dB (Swerling 3) at `P_d = 0.9`. At `P_d = 0.3` a
Swerling 1 target needs *less* SNR than a steady one: 10.20 dB against
10.30 dB.

### Exercises

1. Estimate the RCS of a conducting sphere of 1 mm radius at λ = 10 cm,
   and say how far the Rayleigh formula is from the exact value.
2. What mean SNR does a Swerling 1 target need for `P_d = 0.5` at
   `P_fa = 10⁻⁶`?
3. What edge length gives a 30 dBsm trihedral at 10 GHz?
4. Derive the Swerling 1 formula `P_d = P_fa^{1/(1 + S̄)}` by averaging the
   exponential density of `σ`, and show that it falls below the steady
   target's `P_d` only above a crossover probability.

<details><summary>Answers</summary>

1. `ka = 0.0628`, deep in the Rayleigh region:
   `σ = 9πk⁴a⁶ = 4.4067 × 10⁻¹⁰ m²`, −93.56 dBsm. The Mie series is
   0.07 % lower, the `O((ka)²)` correction.
2. `S̄ = ln(10⁻⁶)/ln(0.5) − 1`, i.e. 12.77 dB.
3. `a = (3σλ²/(4π))^{1/4} = 0.6806 m`.
4. Conditioned on `σ`, the in-phase and quadrature parts of signal plus
   noise are Gaussian. Averaged over an exponential `σ`, the signal phasor is
   itself circular Gaussian with power `S̄`, so the sum has power `1 + S̄` and
   `P(|z|² > η) = e^{−η/(1 + S̄)}`. At high `P_d` a fade on the single pulse
   loses the detection, so the fluctuating target needs more SNR. At low
   `P_d` the steady target almost never crosses, while the fluctuating one
   crosses on its strong glints. The worked example finds the crossover
   between `P_d = 0.3` and 0.9.

```text
  --- exercise answers
  1. 1 mm conducting sphere at lam = 10 cm, ka = 0.0628 (Rayleigh 9 pi k^4 a^6): 4.4067e-10 m^2 = -93.56 dBsm
  [PASS] 1. Rayleigh formula vs the Mie series (relative): got 1.000730955, expected 1 (tol 0.001)
  2. Swerling 1, P_d = 0.5, P_fa = 1e-6: 12.77 dB
  [PASS] 2. root of P_fa^(1/(1+S)) = 0.5: got 12.77186599, expected 12.77186599 (tol 1e-08)
  3. trihedral of 30 dBsm at 10 GHz: edge 0.6806 m
  [PASS] 3. trihedral_rcs(edge) = 30 dBsm: got 30, expected 30 (tol 1e-09)
```
</details>

### Test sketch

```python
x = np.array([0.05, 1.028, 50.0])
s = radar.sphere_rcs_normalized(x)
assert abs(s[0] / (9 * 0.05**4) - 1) < 1e-3          # Rayleigh
assert abs(s[1] - 3.655) < 1e-3                       # resonance peak
assert abs(s[2] - 1) < 0.01                           # optical
assert abs(radar.trihedral_rcs(1, 10e9) - radar.flat_plate_rcs(1 / np.sqrt(3), 10e9)) < 1e-6
assert radar.rect_plate_rcs(1, 1, np.arcsin(radar.wavelength(10e9) / 2), 10e9) < 1e-9
s1 = radar.swerling_required_snr_db(0.9, 1e-6, case=1)
assert abs(s1 - 10 * np.log10(np.log(1e-6) / np.log(0.9) - 1)) < 1e-8
assert abs(radar.swerling_detection_probability(radar.from_db10(s1), 1e-6, 1) - 0.9) < 1e-12
```

---

## Chapter 4 — Noise and Detection

### Theory

**Thermal noise.** A resistor at temperature `T` delivers the available
noise power `kTB` into a matched load in a bandwidth `B` (Johnson 1928;
Nyquist 1928). At radar frequencies `hf ≪ kT`, so the noise is white. At the
reference temperature `T₀ = 290 K`,

    k T₀ = 4.00388 × 10⁻²¹ W/Hz = −173.98 dBm/Hz.

A real receiver adds its own noise. Its noise figure `F` is the ratio of
input to output SNR when the input noise is at `T₀`. Equivalently, it adds
noise as if its input were at `T₀ + T_e`, with the effective noise
temperature `T_e = T₀(F − 1)`. Referred to the input, the noise power is
`k T₀ B F`, the denominator of the radar equation
([Chapter 1](#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation)).

**Cascades (Friis).** A stage of gain `G₁` amplifies the noise of
everything before it, so the noise a later stage adds counts `G₁` times
less when it is referred to the input. Adding the referred noise
temperatures, `T_e = T₁ + T₂/G₁ + T₃/(G₁G₂) + …`, gives

    F = F₁ + (F₂ − 1)/G₁ + (F₃ − 1)/(G₁G₂) + …

(Friis 1944). The first stage sets the noise figure if its gain is large,
which is why a low-noise amplifier comes before the lossy mixer.

**The envelope of noise and of signal plus noise.** At complex baseband the
noise is `n = n_I + i n_Q`, with independent Gaussian quadratures of variance
`σ²`, so its power is `2σ²`. The envelope `r = |n|` has the Rayleigh density.
A constant phasor of amplitude `A` added to the noise gives the Rice density
(Rice 1945):

    p₀(r) = (r/σ²) e^{−r²/(2σ²)},
    p₁(r) = (r/σ²) e^{−(r² + A²)/(2σ²)} I₀(rA/σ²),

with the single-sample SNR `A²/(2σ²)`. The square `r²/σ²` is chi-square with
2 degrees of freedom, central for noise alone and noncentral with signal.

**The Neyman–Pearson threshold.** A radar cannot assign prior
probabilities to "target" and "no target", so it fixes the false-alarm
probability and maximizes the detection probability. By the Neyman–Pearson
lemma (Neyman and Pearson 1933), the best test compares the likelihood ratio
`p₁(r)/p₀(r) = e^{−A²/(2σ²)} I₀(rA/σ²)` with a threshold. That ratio
increases with `r`, so the test is a threshold `T` on the envelope:

    P_fa = ∫_T^∞ p₀ dr = e^{−T²/(2σ²)},     T = σ √(−2 ln P_fa),
    P_d  = ∫_T^∞ p₁ dr = Q₁(A/σ, T/σ) = Q₁(√(2 SNR), √(−2 ln P_fa)).

Here `Q₁` is the Marcum Q function (Marcum 1960). For `P_fa = 10⁻⁶` the
threshold is 5.257σ, and `P_d = 0.9` then needs a single-pulse SNR of
13.18 dB. Albersheim (1981) fitted the detection curves of the linear
(envelope) detector with

    SNR_dB = −5 log₁₀ N + (6.2 + 4.54/√(N + 0.44)) log₁₀(A + 0.12AB + 1.7B),
    A = ln(0.62/P_fa),   B = ln(P_d/(1 − P_d)),

for `N` noncoherently integrated pulses. He states an accuracy of 0.2 dB for
`10⁻⁷ ≤ P_fa ≤ 10⁻³`, `0.1 ≤ P_d ≤ 0.9` and `1 ≤ N ≤ 8096`. Note that
`A + 0.12AB + 1.7B` is the argument of the logarithm, not the SNR itself.

**Integration.** `N` pulses that hit the same target can be combined.
*Coherent* integration adds the complex samples with their phases aligned
(the target must be stationary, or Doppler-compensated,
[Chapter 8](#chapter-8--doppler-processing)). The signal amplitude grows by
`N` and the noise power by `N`, so the SNR grows by `N` exactly.
*Noncoherent* integration adds the detected `|r|²` and discards the phase.
For a steady target, `Σ|r_i|²/σ²` is chi-square with `2N` degrees of
freedom, central under noise and with noncentrality `2N·SNR` under signal.
The threshold comes from the inverse incomplete gamma function. The
detector's noise-times-noise and signal-times-noise products cost SNR when
the per-pulse SNR is small, so noncoherent integration gains less than `N`. The difference
is the integration loss.

**Where intuition fails.** False alarms seem to call for large SNR margins.
But the Rayleigh tail is Gaussian in `T`, so the threshold grows only as
`√(ln 1/P_fa)`, and the Rice density near the threshold is narrow. Lowering
`P_fa` by six orders of magnitude, from 10⁻⁶ to 10⁻¹², costs only 2.55 dB.
What matters operationally is the false-alarm *rate*, `P_fa` times the number
of range–Doppler cells tested per second.

### Worked example

The program computes `kT₀`, then the noise figure of a three-stage receiver
two ways: Friis's formula, and a seeded Monte Carlo of 400,000 complex
samples in which each stage adds its own noise and gain
(`simulate_receiver_cascade`). The Monte Carlo is accepted within 3 standard
errors, 0.47 % of `F`. It checks the threshold and the Marcum Q function by
integrating the Rayleigh and Rice densities, then the false-alarm and
detection probabilities by Monte Carlo
(`monte_carlo_detection_probability`). It solves for the required SNR across
`P_fa` with the exact `P_d` and with Albersheim's formula. Last, it compares
coherent and noncoherent integration of 10 pulses. The linear detector, for
which Albersheim's formula was made, is computed by convolving 10 Rice
densities numerically.

```text
  k T0 = 4.00388e-21 W/Hz = -173.98 dBm/Hz (T0 = 290 K)
  [PASS] kT0 in dBm/Hz from k = 1.380649e-23 J/K (exact): got -173.9751872, expected -173.9751872 (tol 1e-09)
  receiver cascade (NF dB / gain dB): LNA 1.5/20, mixer 8/-8, IF amplifier 6/30; Monte Carlo 400000 samples
    LNA, mixer, IF amp: Friis F = 2.185 dB (T_e = 189.6 K); Monte Carlo 2.186 dB
  [PASS] LNA, mixer, IF amp: Monte Carlo F = Friis F, 3 s.e. (0.47%): got 1.654069258, expected 1.653726188 (tol 0.0078)
    mixer, LNA, IF amp: Friis F = 9.591 dB (T_e = 2349.2 K); Monte Carlo 9.596 dB
  [PASS] mixer, LNA, IF amp: Monte Carlo F = Friis F, 3 s.e. (0.47%): got 9.111763946, expected 9.10060229 (tol 0.043)
  [PASS] F = 1 + (T1 + T2/G1 + T3/(G1 G2))/T0 (noise temperatures): got 2.184636038, expected 2.184636038 (tol 1e-09)
  P_fa = 1e-6: envelope threshold T = sigma sqrt(-2 ln P_fa) = 5.2565 sigma
  [PASS] integral of the Rayleigh pdf above T = P_fa (relative): got 1.000000003, expected 1 (tol 1e-06)
  A = 3 sigma: Q1(A/sigma, T/sigma) = 0.016545
  [PASS] Marcum Q (noncentral chi-square) = integral of the Rice pdf: got 0.01654477413, expected 0.01654477413 (tol 1e-09)
  Monte Carlo, noise only, 1000000 samples, P_fa = 1e-3: measured 0.00093 (3 s.e. = 0.00009)
  [PASS] Monte Carlo P_fa within 3 standard errors: got 0.000929, expected 0.001 (tol 9.5e-05)
  P_d = 0.9, P_fa = 1e-6: Marcum SNR = 13.183 dB; Albersheim 13.115 dB (A = 13.3375, B = 2.1972)
  [PASS] Marcum: Q1(sqrt(2 SNR), T/sigma) = 0.9 at that SNR: got 0.9, expected 0.9 (tol 1e-10)
  [PASS] Albersheim written out, n = 1: got 13.11454449, expected 13.11454449 (tol 1e-12)
  [PASS] Albersheim within its stated 0.2 dB
  Monte Carlo, 100000 trials at 13.183 dB: P_d = 0.9010 (3 s.e. = 0.0028)
  [PASS] Monte Carlo P_d within 3 standard errors: got 0.90103, expected 0.9 (tol 0.0028)
  required SNR at P_d = 0.9 against P_fa:
      P_fa     Marcum (dB)   Albersheim (dB)   T/sigma
     1e-3         10.76          10.72         3.717
  [PASS] P_fa = 1e-3: Marcum P_d at required SNR: got 0.9, expected 0.9 (tol 1e-10)
     1e-4         11.75          11.67         4.292
  [PASS] P_fa = 1e-4: Marcum P_d at required SNR: got 0.9, expected 0.9 (tol 1e-10)
     1e-6         13.18          13.11         5.257
  [PASS] P_fa = 1e-6: Marcum P_d at required SNR: got 0.9, expected 0.9 (tol 1e-10)
     1e-8         14.23          14.19         6.070
  [PASS] P_fa = 1e-8: Marcum P_d at required SNR: got 0.9, expected 0.9 (tol 1e-10)
     1e-10        15.05          15.06         6.786
  [PASS] P_fa = 1e-10: Marcum P_d at required SNR: got 0.9, expected 0.9 (tol 1e-10)
     1e-12        15.73          15.78         7.434
  [PASS] P_fa = 1e-12: Marcum P_d at required SNR: got 0.9, expected 0.9 (tol 1e-10)
  from 1e-6 to 1e-12 (six decades): +2.55 dB; Albersheim within 0.075 dB of Marcum in every row
  [PASS] Albersheim within 0.1 dB of the exact single-pulse SNR for 1e-12 <= P_fa <= 1e-3
  N = 10 pulses: coherent 3.18 dB/pulse (gain 10.00 dB); noncoherent 5.27 dB/pulse (gain 7.92 dB, loss 2.08 dB); Albersheim 4.99 dB
  [PASS] coherent: SNR_1 - 10 log10 N: got 13.18349006, expected 13.18349006 (tol 1e-12)
  [PASS] noncoherent: Monte Carlo of 10 square-law pulses gives P_d = 0.9 (3 s.e.): got 0.899975, expected 0.9 (tol 0.0045)
  [PASS] convolution method, N = 1, reproduces the Marcum value (dB): got 13.1834892, expected 13.18349006 (tol 0.01)
  linear (envelope) detector, N = 10, by numerical convolution of Rice densities: 5.09 dB/pulse
  Albersheim - square law = -0.28 dB; Albersheim - linear = -0.10 dB
  [PASS] Albersheim (N = 10) within its 0.2 dB of the linear detector it was fitted to
  [PASS] ... but 0.2-0.4 dB below the square-law detector
  [PASS] noncoherent gain lies between sqrt(N) and N (5 and 10 dB)
```

With the low-noise amplifier first the cascade has a 2.185 dB noise figure,
and the mixer's 8 dB is suppressed by the amplifier's 20 dB gain. With the
mixer first it is 9.591 dB, worse than the mixer alone because its 8 dB loss
raises the following stages' noise, referred to the input, by a factor `1/G₁`. The Monte Carlo agrees in both cases.
The Marcum SNR for `P_d = 0.9`, `P_fa = 10⁻⁶` is 13.183 dB, and Albersheim's
formula gives 13.115 dB. The Monte Carlo finds `P_d = 0.9010` there. The
table shows how little rarer false alarms cost: each further factor of 100
in `P_fa` costs less SNR than the one before. Albersheim's formula stays
within 0.075 dB of the exact values (the worst row is `P_fa = 10⁻⁴`), even
outside its stated range. Coherent integration of
10 pulses gains exactly 10 dB. Noncoherent square-law integration gains
7.92 dB, an integration loss of 2.08 dB. At `N = 10` Albersheim's 4.99 dB is
0.28 dB below the square-law value but only 0.10 dB below the linear
detector's 5.09 dB, the detector it was fitted to.

### Exercises

1. What is the noise power, in dBm, of a receiver with a 1 MHz bandwidth
   and a 3 dB noise figure?
2. What is the effective noise temperature of the receiver cascade with
   the low-noise amplifier first?
3. A radar tests 10⁶ range cells per second. How often does it raise a
   false alarm at `P_fa = 10⁻⁶`? What does one false alarm per 100 s cost in
   SNR at `P_d = 0.9`?
4. Show that, for a signal of unknown, uniformly distributed phase, the
   likelihood ratio of the complex sample `z` depends only on `|z|`, and is
   the `I₀` expression above.

<details><summary>Answers</summary>

1. `−173.98 + 60 + 3 = −110.98 dBm`. This is the noise term of the
   Chapter 1 budget.
2. `T_e = T₀(F − 1) = 189.6 K`, which equals `T₁ + T₂/G₁ + T₃/(G₁G₂)`.
3. Once a second at `10⁻⁶`. One per 100 s needs `10⁻⁸`, which costs
   1.04 dB (Albersheim's estimate is within 0.1 dB of it).
4. `p₁(z | φ) ∝ exp(−|z − Ae^{iφ}|²/(2σ²))`. Expanding the square and
   averaging over `φ` leaves
   `e^{−(|z|² + A²)/(2σ²)} (1/2π)∫ e^{A|z| cos(φ − arg z)/σ²} dφ`, and the
   integral is `I₀(A|z|/σ²)`, independent of `arg z`.

```text
  --- exercise answers
  1. noise power, B = 1 MHz, F = 3 dB: -110.98 dBm
  [PASS] 1. -173.98 + 60 + 3 dBm: got -110.9751872, expected -110.9751872 (tol 1e-09)
  2. cascade noise temperature T0 (F - 1) = 189.6 K
  [PASS] 2. T_e = T1 + T2/G1 + T3/(G1 G2): got 189.5805945, expected 189.5805945 (tol 1e-06)
  3. 1e6 cells/s: one false alarm every 1 s at 1e-6, every 100 s at 1e-8, for +1.04 dB
  [PASS] 3. SNR step 1e-6 -> 1e-8 (Albersheim estimate): got 1.043861281, expected 1.079247877 (tol 0.1)
```
</details>

### Test sketch

```python
assert abs(radar.watts_to_dbm(radar.thermal_noise_power(1.0)) + 173.975) < 1e-3
assert abs(radar.friis_noise_figure([1.5, 8, 6], [20, -8, 30]) - 2.1846) < 1e-4
t = radar.envelope_threshold(1e-6)
assert abs(np.exp(-t**2 / 2) - 1e-6) < 1e-18
s = radar.required_snr_db(0.9, 1e-6)
assert abs(s - 13.183) < 1e-3 and abs(radar.albersheim_snr_db(0.9, 1e-6) - s) < 0.2
assert abs(radar.marcum_q(np.sqrt(2 * radar.from_db10(s)), t) - 0.9) < 1e-10
rng = np.random.default_rng(5)
pd = radar.monte_carlo_detection_probability(radar.from_db10(s), 1e-6, 100_000, rng=rng)
assert abs(pd - 0.9) < 3 * np.sqrt(0.09 / 100_000)
assert 7.5 < s - radar.required_snr_db(0.9, 1e-6, n_pulses=10) < 8.5
```

---

## Chapter 5 — The Matched Filter

### Theory

**The optimum linear filter.** A receiver sees `x(t) = s(t − t₀) + n(t)`,
with `n` white noise of two-sided power spectral density `N₀/2`. It passes
`x` through a linear filter `h` and samples the output at `t₀`. The signal
part of that sample is `∫ h(u) s(−u) du` (taking `t₀ = 0`), and the noise
part has variance `(N₀/2) ∫|h|² du`, so

    SNR = |∫ h(u) s(−u) du|² / ((N₀/2) ∫ |h(u)|² du).

The Cauchy–Schwarz inequality, `|∫ f g|² ≤ ∫|f|² ∫|g|²`, with equality only
for `f ∝ g*`, bounds the numerator by `∫|h|² · E`, where `E = ∫|s|² dt`.
Hence

    SNR ≤ 2E/N₀,   with equality iff h(t) = K s*(t₀ − t).

This is North's matched filter (North 1963, a reprint of his 1943 report).
At complex baseband, with noise power `σ²` per sample, the same argument
gives `SNR ≤ E/σ²` with `E = Σ|s|²`; the factor 2 belongs to the
real-signal convention.

The bound contains the pulse only through its energy. Shape, peak power,
duration and modulation do not appear. Two pulses of equal energy are
equally detectable. This is where intuition fails:
a radar's detection range depends on joules on target, not on watts. A
transmitter's peak power is fixed by hardware, so the way to more energy is
a longer pulse.

**The output is the autocorrelation.** With `h(t) = s*(−t)`, the filter
output is

    y(t) = ∫ x(u) s*(u − t) du,

a correlation of the input with the transmitted replica. For a noise-free
echo it is the autocorrelation `R_s(t)`, which peaks at `R_s(0) = E`. Its
Fourier transform is `|S(f)|²`, so its width is about `1/B`, where `B` is
the signal bandwidth. Two echoes are resolved when their autocorrelation
peaks separate, so the **range resolution is `c/(2B)`, set by bandwidth**.
For the simple pulse of [Chapter 1](#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation),
`B ≈ 1/τ`, which is why `cτ/2` looked like a statement about pulse length.
A long pulse with a wide bandwidth gets both the energy and the resolution.
That is pulse compression ([Chapter 6](#chapter-6--pulse-compression-with-linear-fm)).
The module computes `y` with `fft_correlate`, the same FFT correlation that
[algorithms §10](../algorithms/THEORY.md#10-rabin-karp) uses for wildcard
string matching.

**Mismatch loss.** Older receivers approximate the matched filter by an IF
filter of bandwidth `B`. Any filter has efficiency

    η = max_t |(s ∗ h)(t)|² / (‖s‖² ‖h‖²) ≤ 1,

and the mismatch loss is `−10 log₁₀ η`. Take a rectangular pulse of length
`τ` and a single-pole RC low-pass. Here `B` is the two-sided (bandpass)
3-dB width, so the baseband cutoff is `B/2` and `RC = 1/(πB)`. The output
peaks at the end of the pulse at `1 − e^{−x}`, with `x = τ/RC = πBτ`, while
`∫h² = 1/(2RC)` for the unit-gain `h = e^{−t/RC}/RC` (the module drops the
`1/RC`, which cancels in `η`). This gives

    η_RC = 2(1 − e^{−x})²/x,   maximal where 2x e^{−x} = 1 − e^{−x}.

The root is `x = 1.2564`, so `Bτ = 0.400` and the loss is 0.89 dB. A
narrower filter never lets the output rise to the pulse's full height. A
wider one admits more noise. A brick-wall low-pass of cutoff `B/2` gives
`η = (2/π)² Si(πBτ/2)²/(Bτ)`, with `Si` the sine integral. This is the
output at the pulse centre, which is the maximum only for `Bτ < 2.86`;
wider filters overshoot near the pulse edges. Its optimum is
`Bτ = 1.371`, with a loss of 0.84 dB. These are the classic `Bτ ≈ 0.4` and
`Bτ ≈ 1.37` rules for choosing an IF bandwidth (Skolnik 2001).

**Straddle loss.** A digital receiver samples `y` every `Δ`, and a target
generally falls between samples. The matched output of the rectangular
pulse is a triangle of half-width `τ`. A peak offset by `u` loses
`20 log₁₀(1 − |u|/τ)`. The worst case `u = Δ/2` costs 2.50 dB for `Δ = τ/2`
and 6.02 dB for `Δ = τ`. Averaged over a uniform offset, with
`a = Δ/(2τ)`, the loss is

    L̄ = (20/ln 10) (−a − (1 − a) ln(1 − a)) / a,

that is 1.19 dB and 2.67 dB. A compressed pulse has a sinc-shaped
mainlobe. Sampled every `1/B`, its worst case is
`20 log₁₀ sinc(½) = 20 log₁₀(2/π) = −3.92 dB`. This is the same number as the
rectangular window's scalloping loss in
[python-audio §8](../python-audio/THEORY.md#8-the-fft-derivation-eigenstructure-windows),
because it is the same function sampled in the other domain.

### Worked example

Four pulses of equal energy `E = 64` go through their own matched filters,
with noise power 1 per sample. Each output SNR is a seeded Monte Carlo
average over 4000 noise draws. Its standard error is `1/√4000 ≈ 1.6 %`,
about 0.07 dB, and the check allows three standard errors:

```text
matched filter, noise power 1 per sample, 4000 noise draws per pulse:
  pulse                                   E    peak |s|^2   output SNR (MC)
  rectangular, 64 samples, amplitude 1     64    1.00        18.14 dB (+/- 0.07)
  [PASS] rectangular, 64 samples, amplitude 1: SNR 65.22 within 3 standard errors of E/sigma^2 = 64
  rectangular, 16 samples, amplitude 2     64    4.00        17.97 dB (+/- 0.07)
  [PASS] rectangular, 16 samples, amplitude 2: SNR 62.59 within 3 standard errors of E/sigma^2 = 64
  linear FM, 64 samples, BT = 16           64    1.00        18.05 dB (+/- 0.07)
  [PASS] linear FM, 64 samples, BT = 16: SNR 63.82 within 3 standard errors of E/sigma^2 = 64
  random-phase code, 64 chips              64    1.00        18.05 dB (+/- 0.07)
  [PASS] random-phase code, 64 chips: SNR 63.89 within 3 standard errors of E/sigma^2 = 64
  [PASS] E/sigma^2 = 64 in dB: got 18.0618, expected 18.0618 (tol 1e-09)
```

The 16-sample pulse has four times the peak power of the others, and the
random-phase code looks nothing like the chirp. All four land on
`10 log₁₀ 64 = 18.06 dB`. The mismatch losses come from a time-domain
convolution on a fine grid, and they are checked against the closed forms
above. The brick-wall optimum is checked against the sine-integral
formula:

```text
rectangular pulse through a non-matched filter (B = two-sided 3-dB bandwidth):
  B tau    RC loss    formula
    0.2    1.594 dB   1.594 dB
  [PASS] RC loss at B tau = 0.2 vs 2(1 - e^-x)^2/x: got 1.5942431, expected 1.594244 (tol 0.002)
    0.4    0.891 dB   0.891 dB
  [PASS] RC loss at B tau = 0.4 vs 2(1 - e^-x)^2/x: got 0.89093226, expected 0.89093584 (tol 0.002)
    1.0    2.345 dB   2.345 dB
  [PASS] RC loss at B tau = 1.0 vs 2(1 - e^-x)^2/x: got 2.3448795, expected 2.3449018 (tol 0.002)
    2.0    4.988 dB   4.988 dB
  [PASS] RC loss at B tau = 2.0 vs 2(1 - e^-x)^2/x: got 4.987645, expected 4.9877343 (tol 0.002)
  RC optimum:    B tau = 0.400, loss 0.89 dB (from 2x e^-x = 1 - e^-x: x = 1.2564, B tau = 0.400)
  [PASS] RC optimum B tau vs root of 2x e^-x = 1 - e^-x: got 0.39993522, expected 0.39993448 (tol 0.001)
  [PASS] RC optimum loss (dB): got 0.89093222, expected 0.89093579 (tol 0.002)
  ideal low-pass optimum: B tau = 1.371, loss 0.84 dB (sine-integral formula: B tau = 1.371, loss 0.84 dB)
  [PASS] ideal low-pass optimum B tau vs Si formula: got 1.370782, expected 1.3709136 (tol 0.002)
  [PASS] ideal low-pass optimum loss (dB) vs Si formula: got 0.83816484, expected 0.83797515 (tol 0.001)
```

Away from the optimum, the RC loss is 1.59 dB at half the bandwidth
(`Bτ = 0.2`), 2.34 dB at `Bτ = 1` and 4.99 dB at `Bτ = 2`. A wide filter
keeps paying, because its noise grows as `B` while the signal peak saturates.
Finally, the straddle loss is found by decimating the finely sampled
triangle at every sampling phase:

```text
straddle loss of the rectangular pulse's triangle, sampled every Delta:
  Delta = 0.5 tau: worst -2.50 dB, mean -1.19 dB
  [PASS] Delta = 0.5 tau: worst = 20 log10(1 - Delta/(2 tau)): got -2.4987747, expected -2.4987747 (tol 1e-06)
  [PASS] Delta = 0.5 tau: mean over offsets (closed form): got -1.1895664, expected -1.1895654 (tol 0.005)
  Delta = 1.0 tau: worst -6.02 dB, mean -2.67 dB
  [PASS] Delta = 1.0 tau: worst = 20 log10(1 - Delta/(2 tau)): got -6.0205999, expected -6.0205999 (tol 1e-06)
  [PASS] Delta = 1.0 tau: mean over offsets (closed form): got -2.6652912, expected -2.6652897 (tol 0.005)
  sinc-shaped compressed pulse sampled every 1/B: worst -3.92 dB
  [PASS] sinc sampled at 1/B: worst = 20 log10 sinc(1/2) = 20 log10(2/pi): got -3.9223975, expected -3.9223975 (tol 1e-06)
```

Sampling at the pulse width loses up to 6 dB, the price of a 4× smaller SNR
on an unlucky target. Two samples per pulse width bring the worst case down
to 2.5 dB, at twice the data rate.

### Exercises

1. Show that the matched filter's output noise power is `σ² Σ|s|²`, and
   hence that its SNR gain over a single sample is `N` for any unit-modulus
   code of `N` chips. What is the gain of a 13-chip code in dB?
2. Derive the optimum of the RC filter, `2x e^{−x} = 1 − e^{−x}`, and solve
   it for `x = τ/RC` and `Bτ`.
3. What sample spacing `Δ` keeps the worst-case straddle loss of a
   rectangular pulse below 1 dB? What sampling rate is that for
   `τ = 1 μs`?
4. A radar can transmit either 1 kW for 10 μs or 10 kW for 1 μs, both as
   unmodulated pulses. Compare their detection performance and their range
   resolution.

<details><summary>Answers</summary>

1. The output noise is `Σ n_k s_k*`, a sum of independent terms of
   variance `σ²|s_k|²`. The signal is `Σ|s_k|² = E`, so
   `SNR = E²/(σ²E) = E/σ²`. A unit-modulus code has `E = N`, a gain of
   `N`. For 13 chips that is `10 log₁₀ 13 = 11.14 dB`, and the program's
   Monte Carlo gives 11.16 dB, within its standard error.
2. Differentiate `(1 − e^{−x})²/x`. The result vanishes where
   `2x e^{−x} = 1 − e^{−x}`. The root is `x = 1.2564`, so
   `Bτ = x/π = 0.400` and the loss is 0.89 dB.
3. `1 − Δ/(2τ) = 10^{−1/20}` gives `Δ = 0.2175 τ`. For `τ = 1 μs` that is
   one sample every 0.2175 μs, or 4.598 MHz.
4. Both carry 10 mJ, so the matched-filter SNR `2E/N₀` and the detection
   probability are the same. The range resolution `cτ/2` is 1499 m against
   149.9 m. The long pulse needs modulation (Chapter 6) to resolve as well.
</details>

### Test sketch

```python
rng = np.random.default_rng(5)
snr, se = radar.matched_filter_output_snr(radar.rect_pulse(16, 1.0, 2.0), 1.0, 4000, rng)
assert abs(snr - 64) < 3 * se                     # energy, not peak power
bt, loss = radar.optimum_mismatch("rc")
assert abs(bt - 0.400) < 1e-3 and abs(loss - 0.891) < 2e-3
tri = radar.fft_correlate(np.ones(1000), np.ones(1000))
assert abs(radar.straddle_loss_db(tri, 1000)[0] - 20 * np.log10(0.5)) < 1e-9
```

---

## Chapter 6 — Pulse Compression with Linear FM

### Theory

**The chirp.** [Chapter 5](#chapter-5--the-matched-filter) separated the
two jobs of a pulse: its energy sets the SNR, and its bandwidth sets the
resolution. A linear-FM pulse does both at once:

    s(t) = exp(iπ k t²),   |t| ≤ T/2,   k = B/T.

Its phase is `πkt²`, so its instantaneous frequency `φ′/2π = kt` sweeps
linearly from `−B/2` to `+B/2` ([python-audio §6](../python-audio/THEORY.md#6-a-synthesis-toolbox-phase-is-the-integral-of-frequency):
phase is the integral of frequency). By stationary phase, each frequency
`f` in the band is visited once, at `t* = f/k`, and spends a time `1/k` per
unit of bandwidth there. Hence `|S(f)|² ≈ 1/k = T/B` across the band
(the same argument as Carson's rule in
[python-audio §13](../python-audio/THEORY.md#13-fm-synthesis-bessel-sidebands-and-carsons-rule)).
The matched-filter output is the inverse transform of `|S|²`, a sinc of
width `1/B`. The exact zero-Doppler cut of the ambiguity function
([Chapter 7](#chapter-7--the-ambiguity-function)) is

    |y(τ)| = (T − |τ|) |sinc(kτ (T − |τ|))|,   |τ| < T,

which tends to `T |sinc(Bτ)|` when `BT ≫ 1`. Its 3-dB width is `0.886/B`.
The Rayleigh resolution (peak to first null) is `1/B`, or `c/(2B)` in range.
The first sidelobe is at `−13.26 dB`. The **compression ratio**, uncompressed
width `T` over compressed width `1/B`, is the time–bandwidth product `BT`.
The SNR is still `2E/N₀` with `E = P·T`, so a long, low-power pulse detects
like a short, high-power pulse of the same energy, and resolves like a pulse
of width `1/B`. At modest `BT`, the finite sweep adds Fresnel
ripples to the spectrum, and the sidelobes differ slightly from the sinc's.

**Weighting: no free lunch.** A −13 dB sidelobe hides a weak target about
1.4/B away from a strong one. The cure is to taper the receive filter,
`H(f) = W(f) S*(f)`. For a chirp, frequency maps onto time (`f = kt`), so a
time taper on the reference does the same job. The Hamming taper
`0.54 + 0.46 cos(2πx)` has the continuous transform

    W(ν) = 0.54 sinc ν + 0.23 [sinc(ν − 1) + sinc(ν + 1)],

whose highest sidelobe is `−42.68 dB`. The price is twofold. First, the
mainlobe widens, from `0.886/B` to `1.303/B` (×1.47), so the resolution is
worse. Second, the filter is no longer matched, so Chapter 5's
Cauchy–Schwarz bound guarantees an SNR loss:

    L = N Σw² / (Σw)² → 1 + 2(0.23/0.54)²  →  1.34 dB,

the taper's equivalent noise bandwidth (1.363 bins in
[python-audio §8](../python-audio/THEORY.md#8-the-fft-derivation-eigenstructure-windows)).
Hann gives `10 log₁₀ 1.5 = 1.76 dB`. This is where intuition fails:
sidelobes cannot be lowered for free. Every taper trades SNR and
resolution for dynamic range. Nonlinear FM shapes `|S(f)|²` by the sweep
rate instead and avoids the SNR loss, at the cost of Doppler tolerance
(Levanon and Mozeson 2004).

**Range–Doppler coupling.** An echo with Doppler shift `f_d` has
instantaneous frequency `kt + f_d = k(t + f_d/k)`. That is the chirp
*advanced* by `f_d/k`, so the compressed peak moves by

    Δt = −f_d/k

(earlier for a closing target on an up-chirp). Its height falls to
`1 − |f_d|/B`, because only that fraction of the band overlaps. The chirp is
Doppler tolerant, since the pulse still compresses, but it puts the target
at the wrong range. Radars correct this from the measured Doppler, or pair
an up-chirp with a down-chirp, whose shifts are opposite.

**Stretch processing.** A 1 GHz sweep needs an ADC faster than 1 GHz for the
matched filter. If the targets lie in a short window `ΔR`, the receiver can
instead mix the echo with a replica of the chirp (dechirp on receive):

    s(t − τ) s*(t) = exp(−i2πkτ t + iπkτ²),

a tone at `−kτ`. Range has become frequency, and an FFT gives the range
profile. A tone lasting `T` is resolved to `1/T`, which is `c/(2kT) = c/(2B)`
in range: the full resolution. The beats span only `k·2ΔR/c`. With the
reference at the window's near edge (delays measured from it), every beat
is negative, from 0 to `−k·2ΔR/c`, so a complex ADC at that rate needs a
filter or oscillator offset centred on the beats, or else twice the rate;
a reference timed to the window centre puts the beats within
`±kΔR/c`. The `iπkτ²` term is the residual video phase, and the echo's
partial overlap with the reference shortens the tones at the window edges.
FMCW radar ([Chapter 12](#chapter-12--fmcw-radar-and-synthetic-aperture-radar))
is this idea run continuously.

### Worked example

A chirp with `B = 10 MHz` and `T = 100 μs` (`BT = 1000`) is sampled at
40 MHz and compressed by FFT correlation (`pulse_compress`).
`compressed_pulse_metrics` interpolates the output 16× by zero-padding its
spectrum, which is exact for a band-limited signal. It then measures the
peak, the 3-dB width and the highest sidelobe:

```text
LFM pulse: B = 10 MHz, T = 100 us, BT = 1000, k = 1e+11 Hz/s, fs = 40 MHz (4000 samples)
  instantaneous frequency -4.997 ... +4.997 MHz, slope 1e+11 Hz/s
  [PASS] slope of the instantaneous frequency = k = B/T: got 1e+11, expected 1e+11 (tol 1e+08)
  compressed: peak 1.000000 x T, 3-dB width 88.57 ns = 0.8857/B; Rayleigh resolution c/(2B) = 14.99 m
  compression ratio T/(1/B) = 1000; peak sidelobe -13.27 dB (exact |chi(tau,0)| for BT = 1000: -13.27 dB; sinc limit -13.26 dB)
  [PASS] 3-dB width x B vs sinc 0.8859: got 0.88566317, expected 0.88589294 (tol 0.002)
  [PASS] peak sidelobe (dB) vs exact (T - |tau|) sinc(k tau (T - |tau|)): got -13.274856, expected -13.27391 (tol 0.01)
  [PASS] BT = 1000 sidelobe is within 0.02 dB of the sinc limit: got -13.27391, expected -13.261459 (tol 0.02)
```

The width is the sinc's `0.886/B` to 0.03 %. The sidelobe agrees with the
exact finite-`BT` cut to 0.001 dB, and `BT = 1000` is within 0.02 dB of the
sinc limit. The Hamming taper and a Doppler-shifted echo:

```text
  Hamming: 3-dB width 130.3 ns (x1.47), peak sidelobe -42.66 dB (continuous Hamming -42.68 dB), SNR loss 1.34 dB
  [PASS] Hamming peak sidelobe vs continuous transform: got -42.660776, expected -42.675031 (tol 0.05)
  [PASS] Hamming SNR loss vs 10 log10((0.54^2 + 2 0.23^2)/0.54^2): got 1.3444034, expected 1.3444034 (tol 0.001)
  [PASS] Hamming SNR loss vs peak^2/(noise gain E): got 1.3444034, expected 1.3444034 (tol 1e-09)
  [PASS] Hamming mainlobe widening vs continuous 1.3030/0.8859: got 1.4712919, expected 1.4708121 (tol 0.003)
  Doppler 50 kHz: peak moves -0.5000 us (-74.94 m), changes -0.044 dB; f_d/k = 0.5000 us, 20 log10(1 - f_d/B) = -0.044 dB
  [PASS] Doppler shift of the peak = -f_d/k (us): got -0.49996828, expected -0.5 (tol 0.0001)
  [PASS] Doppler peak loss (dB) = 20 log10(1 - f_d/B): got -0.043538385, expected -0.043538385 (tol 0.002)
```

The taper buys 29 dB of sidelobe suppression for 1.34 dB of SNR and a 47 %
wider mainlobe. The 1.34 dB is computed twice: from the window's ENBW, and
from the filter's actual peak response and noise gain. A 50 kHz Doppler
shift (a fast jet at X-band) moves the peak by half a microsecond, or 75 m
in range. The peak itself hardly changes (−0.044 dB). Last, stretch
processing of two echoes with only 25 ADC samples:

```text
stretch processing: echoes at 200 and 600 ns, beats 20 and 60 kHz, ADC 250 kHz (25 samples)
  range peaks 29.979 m and 89.938 m; c tau/2 = 29.979 m and 89.938 m; resolution c/(2B) = 14.99 m
  [PASS] stretch range peak = c tau/2 (m): got 29.979246, expected 29.979246 (tol 1e-06)
  [PASS] stretch range peak = c tau/2 (m): got 89.937737, expected 89.937737 (tol 1e-06)
  beat resolution 1/T = 10 kHz <-> c/(2kT) = 14.99 m; ADC rate 250 kHz instead of > 10 MHz
```

The beat tones fall exactly on FFT bins, so the range peaks match `cτ/2` to
the micrometre. The bin spacing equals the matched filter's `c/(2B)`,
although the ADC runs at 1/40 of the chirp bandwidth.

### Exercises

1. A pulse of 100 μs sweeps 50 MHz. Give its compression ratio, its range
   resolution and the resolution of an unmodulated pulse of the same length.
2. A chirp of 10 MHz in 20 μs (`k = 5×10¹¹ Hz/s`) at 10 GHz sees a target
   closing at 600 m/s. Find the Doppler shift, the delay error and the range
   error.
3. Stretch processing with `k = 5×10¹¹ Hz/s` covers a 300 m range window.
   What beat bandwidth must the ADC handle?
4. Compare the SNR loss of Hann and Hamming tapers. Why does the one with
   the lower first sidelobe lose less?

<details><summary>Answers</summary>

1. `BT = 5000`. The compressed resolution is `c/(2B) = 2.998 m`, against
   `cT/2 = 14.99 km` uncompressed. The program compresses this chirp and
   measures a 3-dB width of `0.8857/B`.
2. `f_d = 2v/λ = 40.03 kHz`. The delay error is `f_d/k = 80.06 ns`, a range
   error of 12.00 m. The simulated compression of this `BT = 200` chirp puts
   the peak 79.92 ns early (11.98 m). The 0.2 % gap is the finite-`BT`
   shape of the ridge: the `T − |τ|` factor pulls the peak back toward zero
   delay by about `3/(π²B²T)`.
3. `k·2ΔR/c = 1.0007 MHz`. The program's dechirped echo from 300 m has
   exactly this frequency. With the reference at the near edge the beats
   run from 0 to −1.0007 MHz, so a complex ADC at about 1 MHz needs its
   filter centred on −0.5 MHz (or an offset oscillator); behind a symmetric
   low-pass it must sample at 2 MHz.
4. Hann loses `10 log₁₀ 1.5 = 1.76 dB` and Hamming 1.34 dB. Hamming keeps a
   pedestal of 0.08 at its ends. It is closer to the uniform (matched)
   weighting, so it loses less. Its first sidelobe is cancelled by design,
   but its far sidelobes decay only as `1/ν`.
</details>

### Test sketch

```python
t, s = radar.lfm_chirp(10e6, 100e-6, 40e6)
_, w, psl = radar.compressed_pulse_metrics(radar.pulse_compress(s, s), 40e6)
assert abs(w * 10e6 - 0.886) < 2e-3 and abs(psl + 13.27) < 0.02
_, _, psl_h = radar.compressed_pulse_metrics(radar.pulse_compress(s, s, "hamming"), 40e6)
assert abs(psl_h + 42.68) < 0.05
assert abs(radar.window_snr_loss_db(radar.compression_taper("hamming", 4000)) - 1.344) < 1e-3
```

---

## Chapter 7 — The Ambiguity Function

### Theory

**Definition.** A matched filter is built for a zero-Doppler echo, but a
moving target returns `s(t) e^{i2πf_d t}`. The filter output at delay `τ`
for an echo with Doppler `f` is the **ambiguity function** (Woodward 1953)

    χ(τ, f) = ∫ s(t) s*(t − τ) e^{i2πft} dt.

`|χ(τ, f)|` is the response of the filter matched to `(0, 0)` to a target
displaced by `τ` in delay and `f` in Doppler. Its shape answers every
resolution and ambiguity question for the waveform. Conventions differ
(`s*(t + τ)` is common, as in Levanon and Mozeson 2004), which only flips
the sign of the shear below.

**Four properties.**

1. *Peak.* Cauchy–Schwarz applied to `s(t) e^{i2πft}` and `s(t − τ)` gives
   `|χ(τ, f)| ≤ |χ(0, 0)| = E`.
2. *Volume.* For fixed `τ`, `χ(τ, ·)` is the Fourier transform of
   `p_τ(t) = s(t) s*(t − τ)`. By Parseval,
   `∫|χ(τ, f)|² df = ∫|s(t)|²|s(t − τ)|² dt`, and integrating over `τ`
   gives

       ∫∫ |χ(τ, f)|² dτ df = E².

   The total volume under `|χ|²` is the same for every waveform of energy
   `E`. The sampled version holds exactly, by the DFT's Parseval relation,
   when the Doppler grid has at least as many points as the signal.
3. *Doppler cut.* `χ(0, f) = ∫|s|² e^{i2πft} dt` depends only on the
   envelope. Every constant-amplitude pulse of length `T`, coded or not, has
   the simple pulse's Doppler cut `E sinc(fT)`, with nulls at `f = n/T`.
4. *Shear.* Multiplying `s` by `e^{iπkt²}` multiplies `s(t) s*(t − τ)` by
   `e^{iπk(2tτ − τ²)}`, a tone at `kτ`. So `|χ(τ, f)|` becomes
   `|χ(τ, f + kτ)|`: linear FM shears the surface without changing its
   volume.

**The catalogue.** For the simple pulse of length `T`,

    |χ(τ, f)| = (T − |τ|) |sinc(f (T − |τ|))|,   |τ| < T,

a triangle in delay and a sinc in Doppler. It resolves `T` in delay
(`cT/2` in range) and `1/T` in Doppler, and both cannot be fine at once. By
property 4, the chirp's surface is the same ridge sheared along `f = −kτ`:

    |χ(τ, f)| = (T − |τ|) |sinc((f + kτ)(T − |τ|))|.

Its zero-Doppler cut is narrow (`1/B`, [Chapter 6](#chapter-6--pulse-compression-with-linear-fm)).
A Doppler-shifted echo slides along the ridge, which is the range–Doppler
coupling `Δτ = −f_d/k`: the ridge position at a fixed delay. Along a fixed
Doppler the `T − |τ|` factor pulls the output peak toward zero delay by
about `3/(π²B²T)`. **Phase codes** cut the pulse into chips of
length `t_c` with phases `φ_n`. The binary Barker codes have aperiodic
autocorrelation sidelobes of magnitude at most 1 against a peak of `N`, so
the 13-chip code reaches `20 log₁₀(1/13) = −22.28 dB` with a compression
ratio of 13. No binary Barker code longer than 13 is known. Its Doppler
tolerance is poor. Half a cycle of Doppler across the code (`f = 1/(2T)`)
already scrambles the chip phases enough to raise the sidelobes to within
3 dB of the mainlobe. A **pulse train** of `N` pulses at interval `T_r` has
a "bed of nails". There are spikes at `τ = mT_r`, of height
`(N − |m|)E/N`: the range ambiguities, at multiples of the unambiguous range
`cT_r/2` of [Chapter 1](#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation).
There are spikes at `f = n/T_r`, weighted by the single pulse's
`sinc(nτ_p/T_r)`: the Doppler ambiguities of
[Chapter 8](#chapter-8--doppler-processing). Each spike is `1/(N T_r)`
wide in Doppler, and the train's first Doppler null is there.

**Where intuition fails.** It seems a clever enough waveform should give a
single sharp spike, a "thumbtack", narrow in delay and in Doppler with
nothing elsewhere. The volume theorem forbids it. Sharpening the central
peak moves volume somewhere else. A noise-like code spreads it as a low
pedestal over the whole plane, the chirp piles it on a ridge, and a pulse
train stacks it into ambiguous spikes. The designer chooses where the volume
goes, so that it lands where no targets or clutter are expected. This is
the radar form of Gabor's time–frequency uncertainty
([python-audio §9](../python-audio/THEORY.md#9-the-stft-cola-uncertainty-detection-wiener)).

### Worked example

`ambiguity_function` forms `s[n] s*[n − m]` for every lag and Fourier
transforms each row over `n`. It returns the complex surface on a
(delay × Doppler) grid, scaled so that `|χ(0, 0)| = E`. First the simple
pulse and the chirp, against their closed forms:

```text
simple pulse, T = 1 us, fs = 128 MHz: |chi(0,0)| = 1.000000 us = E; Doppler grid 6.25e+04 Hz
  max | |chi| - (T - |tau|)|sinc(f (T - |tau|))| | / T over |f| <= 3/T: 9.6e-05
  [PASS] |chi(0,0)| = E: got 1e-06, expected 1e-06 (tol 1e-15)
  [PASS] zero-Doppler cut is the triangle T - |tau| (max error < 1e-12 T)
  [PASS] whole surface matches the closed form to 9.6e-05 T (< 1e-3: sampling, (pi f dt)^2/6)
linear FM, B = 10 MHz, T = 3.2 us (BT = 32): max error vs (T - |tau|)|sinc((f + k tau)(T - |tau|))| over |f| <= 2 MHz: 1.3e-03 T
  at tau = T/4 = 0.80 us the Doppler peak is at -2.5000 MHz (ridge -k tau = -2.5000 MHz), height 0.7500 T (1 - |tau|/T = 0.75)
  [PASS] LFM surface matches the closed form to 1.3e-03 T (< 2e-3)
  [PASS] ridge position at tau = T/4 (MHz) within half a Doppler bin: got -2.5, expected -2.5 (tol 0.02)
  [PASS] ridge height at tau = T/4 over T: got 0.75, expected 0.75 (tol 0.002)
```

The residual differences are the sampling of a continuous pulse. The
sampled pulse's Doppler kernel is `sin(πf N dt)/sin(πf dt)` rather than a
sinc, which differs by about `(πf dt)²/6`. The chirp's ridge sits exactly at
`f = −kτ`, with height `T − |τ|`. Next the Barker code, at zero Doppler and
at half a cycle of Doppler. The grid column is checked against a direct
Doppler-mismatched correlation (`ambiguity_delay_cut`):

```text
Barker 13 (1 us chips, 8 samples/chip): zero-Doppler peak sidelobe -22.28 dB (20 log10(1/13) = -22.28 dB)
  [PASS] Barker 13 peak sidelobe (dB) = 20 log10(1/13): got -22.278867, expected -22.278867 (tol 1e-09)
  at f_d = 1/(2T) = 38.46 kHz: |chi(0, f_d)|/E = 0.6366 (sinc(1/2) = 2/pi = 0.6366, -3.92 dB); highest sidelobe -6.92 dB re E, -2.99 dB re the peak
  [PASS] the grid column at f_d = 1/(2T) equals the Doppler-shifted correlation (max diff < 1e-12)
  [PASS] |chi(0, 1/(2T))|/E vs 2/pi (rectangular chips, 8 samples/chip): got 0.63664398, expected 0.63661977 (tol 0.002)
```

At `f_d = 1/(2T)`, only 38 kHz for a 13 μs code, the peak drops by 3.92 dB,
exactly as property 3 says for any code. Meanwhile the sidelobes jump from
−22.3 dB to −6.9 dB, only 3 dB below the shrunken peak. A pulse train and
the volume theorem for all four waveforms:

```text
pulse train: 8 pulses of 1 us, PRI 5 us (PRF 200 kHz)
  range ambiguities |chi(m PRI, 0)|/E: m=0: 1.0000, m=1: 0.8750, m=2: 0.7500, m=3: 0.6250
  [PASS] |chi(1 PRI, 0)|/E = (N - m)/N: got 0.875, expected 0.875 (tol 1e-12)
  [PASS] |chi(2 PRI, 0)|/E = (N - m)/N: got 0.75, expected 0.75 (tol 1e-12)
  [PASS] |chi(3 PRI, 0)|/E = (N - m)/N: got 0.625, expected 0.625 (tol 1e-12)
  Doppler ambiguities |chi(0, n PRF)|/E: n=0: 1.0000, n=1: 0.9365, n=2: 0.7599; continuous sinc(n/5): 0.9355, 0.7568
  [PASS] |chi(0, 1 PRF)|/E vs the sampled pulse's Dirichlet kernel: got 0.93645174, expected 0.93645174 (tol 1e-12)
  [PASS] |chi(0, 1 PRF)|/E vs continuous sinc(n tau_p/T_r): got 0.93645174, expected 0.93548928 (tol 0.005)
  [PASS] |chi(0, 2 PRF)|/E vs the sampled pulse's Dirichlet kernel: got 0.75994804, expected 0.75994804 (tol 1e-12)
  [PASS] |chi(0, 2 PRF)|/E vs continuous sinc(n tau_p/T_r): got 0.75994804, expected 0.75682673 (tol 0.005)
  first Doppler null at 1/(N PRI) = 25 kHz: |chi|/E < 1e-12: True
  [PASS] Doppler null of the train at 1/(N PRI)
volume theorem: integral of |chi|^2 over delay and Doppler / E^2
  simple pulse             1.000000000000
  [PASS] simple pulse: volume / E^2: got 1, expected 1 (tol 1e-09)
  linear FM, BT = 32       1.000000000000
  [PASS] linear FM, BT = 32: volume / E^2: got 1, expected 1 (tol 1e-09)
  Barker 13                1.000000000000
  [PASS] Barker 13: volume / E^2: got 1, expected 1 (tol 1e-09)
  pulse train, 8 pulses    1.000000000000
  [PASS] pulse train, 8 pulses: volume / E^2: got 1, expected 1 (tol 1e-09)
```

The four waveforms have very different surfaces, yet each volume is `E²` to
twelve digits. The pulse train's Doppler spikes follow the sampled 8-sample
pulse's spectrum exactly, and the continuous `sinc(n/5)` to within 0.5 %.

### Exercises

1. Show from property 3 that a 13-chip Barker code of 1 μs chips has its
   first Doppler null at the same frequency as an unmodulated 13 μs pulse.
   What is that frequency?
2. A chirp sweeps 1 MHz in 100 μs. Where does the ridge put an echo with a
   10 kHz Doppler shift, in delay and in range?
3. Find the peak sidelobe level of the 11-chip Barker code.
4. A train of 32 pulses at PRF 1 kHz has 0.2 ms pulses. Find its first
   Doppler null, the relative height of the first Doppler ambiguity, and
   the spacing of its range ambiguities.

<details><summary>Answers</summary>

1. `χ(0, f)` sees only `|s|²`, which is the same for both, so both cuts are
   `E sinc(fT)`, with the first null at `1/T = 76.92 kHz`. The program
   finds `|χ(0, 1/T)| = 0` for the code, and equal values for the code and
   the plain pulse at `1/(2T)`.
2. `k = 10¹⁰ Hz/s`, so `Δτ = −f_d/k = −1 μs`, or 149.9 m nearer for a
   closing target. The simulated delay cut peaks at −1.00 μs.
3. `20 log₁₀(1/11) = −20.83 dB`, confirmed from the code's autocorrelation.
4. The first null is at `1/(N T_r) = 31.25 Hz`. The first Doppler ambiguity
   at 1 kHz has relative height `sinc(0.2) = 0.9355` (the sampled train in
   the program gives 0.9365). The range ambiguities are spaced
   `c/(2 PRF) = 149.9 km`.
</details>

### Test sketch

```python
s = radar.phase_coded_pulse(radar.barker_code(13), 8)
d, f, chi = radar.ambiguity_function(s, 8e6, 416)
e = radar.energy(s, 1 / 8e6)
assert abs(radar.ambiguity_volume(d, f, chi) / e**2 - 1) < 1e-9
cut = np.abs(chi[:, len(f) // 2]) / e
assert abs(cut[len(d) // 2 + 16] - 1 / 13) < 1e-12   # two chips: a sidelobe of 1/13
assert cut[len(d) // 2 + 8] < 1e-12                  # one chip: odd lags of Barker 13 vanish
```

---

## Chapter 8 — Doppler Processing

### Theory

**Doppler is a phase rate.** A target at range `R(t) = R₀ − vt` (with
`v > 0` closing) returns an echo whose carrier phase is `−4πR(t)/λ`. Its
time derivative divided by `2π` is the Doppler shift

    f_d = 2v/λ,

which is 2001.4 Hz, about 2.0 kHz, for 30 m/s at 10 GHz. In a pulsed radar this frequency is
not measured within one pulse: a 1 μs pulse holds 0.002 of a Doppler cycle.
It is measured from pulse to pulse. Each pulse samples the echo phase of
every range gate once, so the samples of one gate along the pulses ("slow
time") form a sequence sampled at the PRF. Its phase advances by
`2πf_d/PRF` per pulse.

**Slow-time aliasing.** A sequence sampled at the PRF only knows `f_d`
modulo the PRF. The apparent Doppler folds into `[−PRF/2, PRF/2)`, so the
unambiguous velocity is `±λ·PRF/4`. At the **blind speeds**

    v_n = n λ PRF / 2,

the phase advances by a multiple of `2π` per pulse, and the target looks
stationary. The unambiguous range `c/(2 PRF)` and the unambiguous velocity
pull the PRF in opposite directions, and their product `cλ/8` does not
depend on the PRF. A low PRF measures range unambiguously but folds
velocity. A high PRF does the reverse.

**MTI cancellers.** Ground clutter has nearly zero Doppler. A two-pulse
canceller `y_n = x_n − x_{n−1}` has

    H(f) = 1 − e^{−i2πf/PRF},   |H(f)| = 2|sin(πf/PRF)|,

and the three-pulse canceller `x_n − 2x_{n−1} + x_{n−2}` squares it. Both
are FIR comb filters: the feed-forward comb of
[python-audio §10](../python-audio/THEORY.md#10-effects-combs-waveshaping-modulation)
with gain −1, and its square. Their nulls sit at every multiple of the PRF, which are the
blind speeds. Real clutter moves: wind sways trees, and the antenna scans.
A Gaussian clutter spectrum of standard deviation `σ_f` has the
pulse-to-pulse correlation `ρ(τ) = exp(−2π²σ_f²τ²)`. The **improvement
factor**, the signal power gain averaged over all target Dopplers divided
by the clutter power gain, is, for weights `w`,

    I = Σ w_j² / (wᵀ R w),   R_jl = ρ((j − l)/PRF).

Expanding `ρ` for `σ_f ≪ PRF` gives

    I₂ ≈ PRF² / (2π² σ_f²),   I₃ ≈ PRF⁴ / (8π⁴ σ_f⁴).

Each extra canceller stage multiplies `I` by another factor of order
`(PRF/σ_f)²`. Doubling the clutter width costs 6 dB for the two-pulse
canceller and 12 dB for the three-pulse (Skolnik 2001).

**Pulse-Doppler processing.** A coherent processing interval of `N` pulses
fills a data cube of `N` slow-time samples × range gates. An FFT along slow
time in each gate is a bank of `N` Doppler filters. Each filter is matched
to one phase progression, so the noise-limited SNR gain is `N` (coherent
integration, [Chapter 4](#chapter-4--noise-and-detection)). The result is a
**range–Doppler map** with bins `PRF/N` wide, a velocity resolution of
`λ PRF/(2N)`. A taper (Hann here) lowers the Doppler sidelobes that would
otherwise let strong clutter leak into the target bins, with the same trade
as in [Chapter 6](#chapter-6--pulse-compression-with-linear-fm). The map is
a cut of the pulse train's ambiguity function
([Chapter 7](#chapter-7--the-ambiguity-function)), whose spikes at multiples
of the PRF are exactly the folding described above.

**Resolving ambiguities.** Measure the same target at several PRFs. Each
PRF gives a residue of `f_d`, and the residues agree on one value up to the
least common multiple of the PRFs. With PRFs of `p_i` units (pairwise
coprime integers), the Chinese remainder theorem reconstructs `f_d` modulo
`Π p_i` from the residues. The same staggering moves the first common blind
speed out to that least common multiple. With noise, a residue that is off
by one bin gives a completely wrong answer. Practical radars therefore
search for the unfolding that best fits all PRFs, and use three or more
PRFs.

**Where intuition fails.** A fast target is not guaranteed to show up as
fast. At 10 GHz with a 1 kHz PRF, a car at 30 m/s is within 0.021 m/s of the
second blind speed, and an MTI canceller suppresses it by 41 dB. With a
10 kHz PRF, a 120 m/s aircraft folds to −29.9 m/s and appears to recede.

### Worked example

The slow-time samples are generated from the range history `R₀ − vt`
alone, so the Doppler shift appears as a phase rate without being put in by
hand. The canceller responses are computed from the weights and checked
against `2|sin(πf/PRF)|`, and against the cancellers applied directly to
the samples:

```text
10 GHz (lambda = 2.9979 cm), v = 30 m/s: f_d = 2v/lambda = 2001.38 Hz; phase advance over 64 pulses at 20 kHz PRF: 2001.38 Hz
  [PASS] f_d from the pulse-to-pulse phase of R(t) = R0 - v t: got 2001.3846, expected 2001.3846 (tol 1e-06)
  Doppler cycles within a 1 us pulse: 0.0020
PRF 1 kHz: blind speeds 14.99 and 29.98 m/s; the 30 m/s target, 0.021 m/s above the second, folds to 1.385 Hz
  two-pulse canceller: |H| = -41.2 dB (direct |x1 - x0| = -41.2 dB); three-pulse: -82.4 dB (direct -82.4 dB)
  [PASS] first blind speed lambda PRF/2 (m/s): got 14.989623, expected 14.989623 (tol 1e-09)
  [PASS] folded Doppler = f_d - 2 PRF (Hz): got 1.3845712, expected 1.3845712 (tol 1e-06)
  [PASS] two-pulse |H| = 2|sin(pi f/PRF)|: got 0.0086994899, expected 0.0086994899 (tol 1e-09)
  [PASS] two-pulse |H| from the slow-time samples: got 0.0086994899, expected 0.0086994899 (tol 1e-09)
  [PASS] three-pulse |H| = (2|sin(pi f/PRF)|)^2: got 7.5681125e-05, expected 7.5681125e-05 (tol 1e-09)
  [PASS] three-pulse |H| from the slow-time samples: got 7.5681125e-05, expected 7.5681125e-05 (tol 1e-09)
```

The improvement factor comes from three routes: the exact quadratic form,
the small-`σ_f` formula, and a Monte Carlo over 200 000 seeded clutter
vectors with the Gaussian correlation. Each Monte Carlo power estimate has a
relative standard error of `1/√200000 ≈ 0.22 %`. The check allows three
standard errors of the ratio, `3√2/√M`:

```text
Gaussian clutter spectrum, sigma_f = 10 Hz (sigma_v = 0.150 m/s), PRF 1 kHz, 200000 seeded realizations:
  2-pulse: I = 27.05 dB (exact), 27.05 dB (small-sigma formula), 27.05 dB (Monte Carlo)
  [PASS] 2-pulse I vs small-sigma formula (relative): got 1.0009873, expected 1 (tol 0.01)
  [PASS] 2-pulse I: Monte Carlo 507 within 3 standard errors of 507
  3-pulse: I = 51.10 dB (exact), 51.08 dB (small-sigma formula), 51.11 dB (Monte Carlo)
  [PASS] 3-pulse I vs small-sigma formula (relative): got 1.0032939, expected 1 (tol 0.01)
  [PASS] 3-pulse I: Monte Carlo 129021 within 3 standard errors of 128747
```

Clutter with a velocity spread of 0.15 m/s is suppressed by 27 dB by the
two-pulse canceller and by 51 dB by the three-pulse. Next comes a
range–Doppler map: 64 pulses at 10 kHz, 128 range gates, noise power 0.01
(20 dB below a unit-amplitude target in one pulse), and three targets:

```text
range-Doppler map: PRF 10 kHz, N = 64 pulses: Doppler bin 156.25 Hz = 2.342 m/s, unambiguous +/- 74.95 m/s
  gate  20: true  +30.00 m/s, folded  +30.00 m/s, map peak  +30.45 m/s
  [PASS] gate 20: map peak within half a bin of the folded velocity: got 30.447672, expected 30 (tol 1.2)
  gate  45: true  -50.00 m/s, folded  -50.00 m/s, map peak  -49.18 m/s
  [PASS] gate 45: map peak within half a bin of the folded velocity: got -49.1847, expected -50 (tol 1.2)
  gate  70: true +120.00 m/s, folded  -29.90 m/s, map peak  -30.45 m/s
  [PASS] gate 70: map peak within half a bin of the folded velocity: got -30.447672, expected -29.896229 (tol 1.2)
  [PASS] unambiguous velocity lambda PRF/4: its Doppler shift is PRF/2 (Hz): got 5000, expected 5000 (tol 1e-06)
```

Every peak is within half a 2.34 m/s bin of the folded velocity. The
120 m/s target lands at −30.45 m/s, the mirror bin of the genuine +30 m/s
target in gate 20. Its sign and its speed are both wrong. Staggering
the PRF recovers it:

```text
staggered PRFs 7 and 8 kHz, v = 600 m/s: f_d = 40.0277 kHz, seen as 5.0277 and 0.0277 kHz; unfolded 40.0277 kHz = 600.00 m/s
  [PASS] unfolded Doppler (Hz): got 40027.691, expected 40027.691 (tol 1e-06)
  in 1 kHz units: x = 5 mod 7, 0 mod 8 -> x = 40 (brute force 40); unambiguous to 56 kHz = 839.4 m/s
  [PASS] CRT matches brute force
  first common blind Doppler 56 kHz = 839.4 m/s (single PRFs: 104.9 and 119.9 m/s)
  [PASS] first common blind Doppler = lcm(7, 8) kHz: got 56000, expected 56000 (tol 0.5)
```

With PRFs of 7 and 8 kHz, each one alone has its first blind speed at
104.9 or 119.9 m/s. Together they are unambiguous up to 56 kHz, or
839.4 m/s, for a closing target (the residues taken in `[0, PRF)`), and
they have no common blind speed below that.

### Exercises

1. An L-band surveillance radar works at 1.3 GHz with a PRF of 400 Hz.
   What is its first blind speed?
2. The clutter spectrum widens to `σ_f = 20 Hz` at a PRF of 1 kHz. Use the
   small-`σ_f` formulas to estimate `I₂` and `I₃`, and compare them with the
   exact values.
3. What are the Doppler bin width, velocity resolution and coherent
   processing interval of 64 pulses at a 10 kHz PRF and 10 GHz?
4. A target's Doppler, in kHz, leaves residues 2 at a 9 kHz PRF and 3 at a
   10 kHz PRF. Find its Doppler shift and its speed at 10 GHz.

<details><summary>Answers</summary>

1. `λ PRF/2 = 0.2306 m × 400/2 = 46.12 m/s`. A target at that speed folds
   to exactly zero Doppler and is cancelled like clutter.
2. `I₂ ≈ 21.03 dB` (exact 21.04 dB) and `I₃ ≈ 39.04 dB` (exact 39.10 dB).
   Doubling `σ_f` costs 6.01 dB and 12.00 dB. The approximations drift as
   `σ_f/PRF` grows, by 0.06 dB for the three-pulse canceller here.
3. `PRF/N = 156.25 Hz`, which is `2.342 m/s`, over a CPI of 6.4 ms.
4. `x ≡ 2 (mod 9)` and `x ≡ 3 (mod 10)` give `x = 83`, so `f_d = 83 kHz`,
   or 1244.1 m/s. The program's brute-force check and the unfolding search
   agree.
</details>

### Test sketch

```python
assert abs(radar.doppler_shift(30, 10e9) - 2001.38) < 0.01
f = np.linspace(-500, 500, 101)
assert np.allclose(radar.mti_response(f, 1e3, 3), (2 * np.sin(np.pi * f / 1e3)) ** 2)
i2 = radar.mti_improvement_factor(2, 10.0, 1e3)
assert abs(i2 / (1e6 / (2 * np.pi**2 * 100)) - 1) < 0.01
assert radar.chinese_remainder([5, 0], [7, 8]) == 40
assert abs(radar.resolve_doppler_ambiguity([5e3, 0.0], [7e3, 8e3], 56e3) - 40e3) < 1e-9
```

---

## Chapter 9 — CFAR Detection and Clutter

### Theory

**Why a fixed threshold fails.** The threshold of
[Chapter 4](#chapter-4--noise-and-detection) assumes the noise power `σ²` is
known. For a square-law detector the noise sample `x = |n|²` is exponential,
so a threshold `T` gives `P_fa = exp(−T/σ²)`. The exponent is what makes it
fragile. Set `T = σ² ln 10⁶` for `P_fa = 10⁻⁶`, and let the noise rise by
1 dB (a warmer receiver, a jammer, rain). Then
`P_fa = (10⁻⁶)^{10^{−0.1}} = 1.7 × 10⁻⁵`, 17 times the design rate. Clutter
moves the background by tens of dB from one range cell to the next. The
threshold has to be estimated where it is used.

**Cell-averaging CFAR.** Estimate the local background from `N` reference
cells around the cell under test (CUT), skipping a few guard cells on each
side so that the target's own energy (straddle, compressed-pulse sidelobes
from [Chapter 6](#chapter-6--pulse-compression-with-linear-fm)) stays out of
the estimate. Declare a detection when

    x > α Z/N,       Z = Σᵢ yᵢ.

In homogeneous noise the `yᵢ` are independent exponentials of mean `σ²`, so
`Z` is gamma distributed with shape `N`, and its moment generating function
gives

    P_fa = E[exp(−αZ/(Nσ²))] = (1 + α/N)^{−N},     α = N(P_fa^{−1/N} − 1).

The noise power has cancelled, so the false-alarm rate is constant: CFAR
(Finn and Johnson 1968). For `N = 16` and `P_fa = 10⁻⁶`, `α = 21.94`
(13.41 dB). With a known `σ²` the factor would be `ln 10⁶ = 13.82`
(11.40 dB). As `N → ∞`, `(1 + α/N)^{−N} → e^{−α}` and the two agree.

**CFAR loss.** The threshold is 2 dB higher than with known noise, and it costs SNR. For a
Swerling 1 target ([Chapter 3](#chapter-3--targets-and-radar-cross-section))
the CUT is exponential with mean `σ²(1 + S)`, and the same integral gives
closed forms for both detectors:

    known noise:  P_d = P_fa^{1/(1+S)}
    CA-CFAR:      P_d = (1 + α/(N(1 + S)))^{−N}
    ⇒ 1 + S = ln P_fa / ln P_d   or   (P_fa^{−1/N} − 1)/(P_d^{−1/N} − 1).

The CFAR loss is the ratio of the two SNRs. Doubling `N` roughly halves it.

**Where intuition fails: few cells and neighbouring targets.** An average
of four cells is a poor estimate of `σ²`, and the threshold must sit high
enough to cover its bad draws. At `P_d = 0.9`, `P_fa = 10⁻⁶`, the loss is
9.4 dB, more than the gain of most integration schemes. Long windows fail in
another way. A second target inside the reference window inflates `Z`. If it
has mean power `σ²(1 + I)`, the conditional expectation of the exponential
gives

    P_d = (1 + α/(N(1 + S)))^{−(N−1)} · (1 + α(1 + I)/(N(1 + S)))^{−1},

and two equal targets a few cells apart mask each other. A clutter edge does
the same to targets on its clear side. Order-statistic CFAR (Rohling 1983)
sets the threshold `α x_(k)` on the `k`-th smallest reference cell instead.
Order statistics of exponentials give

    P_fa = Π_{i=0}^{k−1} (N − i)/(N − i + α).

Up to `N − k` interferers fall above `x_(k)` and barely move it. The price
is a slightly larger loss in homogeneous noise. The `4 × median` spectral gate
of [python-audio, Chapter 9](../python-audio/THEORY.md#9-the-stft-cola-uncertainty-detection-wiener)
is an OS-CFAR with `k = N/2`.

**Clutter.** Echoes from the ground, sea or rain are signals, not noise, so
they obey the radar equation. Surface clutter is described by `σ⁰`, the RCS
per unit area (m²/m², quoted in dB). At low grazing angle `ψ` the
illuminated cell is a beamwidth wide and a range cell deep:

    σ_c = σ⁰ R θ_az (cτ/2) sec ψ.

Volume clutter (rain, chaff) has reflectivity `η` per m³, and
`σ_c = η V_c` with `V_c ≈ (π/4) R² θ_az θ_el (cτ/2)`. The target echo falls
as `R⁻⁴` but surface clutter only as `R⁻³`, so the signal-to-clutter ratio
`σ/σ_c ∝ 1/R` does not depend on transmitted power. More power does not
help against clutter. Doppler (MTI, [Chapter 8](#chapter-8--doppler-processing))
and resolution do. High-resolution sea clutter is also not Rayleigh. Its
amplitude is better modelled as Weibull, `P(A > a) = exp(−(a/b)^c)` with
`c < 2`, or as K-distributed: Gaussian speckle whose local power (the
texture) is gamma distributed with shape `ν`. Then

    P(|x|² > t) = (2/Γ(ν)) (νt/μ)^{ν/2} K_ν(2√(νt/μ)),

with `μ` the mean power. The heavier tail moves the threshold for a given
`P_fa` up by several dB, and a threshold designed for Rayleigh clutter leaks
false alarms by orders of magnitude.

### Worked example

The program verifies `α` twice by Monte Carlo. The first estimate averages
the conditional probability `exp(−αZ/N)` over 10⁶ simulated noise
estimates, which reaches 10⁻⁶ without needing 10⁸ trials. The second runs a
sliding CA-CFAR (`cfar_threshold`) over 2²¹ noise cells at `P_fa = 10⁻³` and
counts crossings. Tolerances are three standard errors. The loss table uses
the closed forms. The `N = 16` entry is checked against a root of the
`P_d` formula and by 2 × 10⁵ simulated Swerling 1 targets.

```text
  CA-CFAR, N = 16, P_fa = 1e-6: alpha = 21.9420 = 13.41 dB (known noise: ln(1/P_fa) = 13.8155 = 11.40 dB)
  fixed threshold set for P_fa = 1e-6, noise power 1 dB higher: P_fa = 1.714e-05 (17.1 times)
  [PASS] 1 dB noise rise: exponential tail exp(-T/1.259) = (1e-6)^(10^-0.1): got 1.714078043e-05, expected 1.714078043e-05 (tol 1e-15)
  conditional Monte Carlo, 10^6 noise estimates: P_fa = 9.920e-07 +- 2.2e-08
  [PASS] P_fa(alpha) by conditional Monte Carlo = 1e-6 (3 standard errors): got 9.919918959e-07, expected 1e-06 (tol 6.6e-08)
  sliding CA-CFAR (8 + 8 reference, 2 + 2 guard cells) on 2097132 noise cells, alpha = 8.6388 for P_fa = 1e-3: 2154 false alarms, P_fa = 1.0271e-03
  [PASS] sliding-window P_fa = 1e-3 (3 Poisson standard errors): got 0.001027117034, expected 0.001 (tol 6.6e-05)
  Swerling 1, P_d = 0.9, P_fa = 1e-6, known noise: SNR = 21.14 dB
  [PASS] known noise: exponential tail exp(-T/(1+S)) at T = ln(1/P_fa) gives P_d: got 0.9, expected 0.9 (tol 1e-12)
     N   required SNR (dB)   CFAR loss (dB)
     4         30.59             9.45
     8         25.41             4.27
    16         23.15             2.01
    32         22.11             0.97
    64         21.62             0.48
  [PASS] N = 16: required SNR vs root of the P_d formula: got 206.5712531, expected 206.5712531 (tol 0.00021)
  Monte Carlo, 200000 trials at 23.15 dB: P_d = 0.9013
  [PASS] N = 16: Monte Carlo P_d at the required SNR (3 standard errors): got 0.90127, expected 0.9 (tol 0.002)
```

Both Monte Carlo estimates fall within their error bars. The interference
case is the one to remember. Two 25 dB targets in one CA window cut each
other's `P_d` from 0.93 to 0.40. OS-CFAR with `k = 12` keeps 0.91, which is
close to the limit for a very strong interferer: the `k`-th of the
`N − 1` clean cells. Its homogeneous loss is 2.93 dB, against 2.01 dB for CA.

```text
  OS-CFAR, k = 12 of N = 16: alpha = 20.9542 = 13.21 dB, CFAR loss = 2.93 dB
  [PASS] OS-CFAR P_fa(alpha) by conditional Monte Carlo over x_(k) = 1e-6 (3 s.e.): got 1.042095693e-06, expected 1e-06 (tol 2.1e-07)
  two Swerling 1 targets of 25 dB, one in the other's reference window:
    CA-CFAR: P_d alone 0.9333, with interferer 0.3953 (Monte Carlo 0.3945)
    OS-CFAR: P_d alone 0.9182, with interferer 0.9058 (Monte Carlo; strong-interferer limit 0.9070)
  [PASS] OS-CFAR alone: Monte Carlo P_d 0.9180 vs closed form (3 s.e.): got 0.917955, expected 0.9181911762 (tol 0.0034)
  [PASS] CA-CFAR with interferer: Monte Carlo vs closed form (3 s.e.): got 0.394475, expected 0.3952746025 (tol 0.0034)
  [PASS] OS-CFAR with interferer: Monte Carlo vs k-th of N - 1 cells (3 s.e. + 0.01): got 0.905785, expected 0.9070040046 (tol 0.013)
  area clutter: sigma0 = -20 dB, R = 10 km, 1.5 deg beam, 1 us pulse: cell 39243 m^2, sigma_c = 392.4 m^2 = 25.94 dBsm, SCR of a 1 m^2 target = -25.94 dB
  [PASS] cell area R theta c tau/2 vs annular sector (theta/2)((R + dR)^2 - R^2) (dR/2R = 0.75 %): got 39242.74099, expected 39536.85793 (tol 4e+02)
  threshold / mean power for P_fa = 1e-6 on |x|^2:
    Rayleigh (Weibull c = 2)     13.816 = 11.40 dB
    Weibull c = 1                95.434 = 19.80 dB
    K, nu = 1                    59.545 = 17.75 dB
    over Rayleigh: Weibull c = 1 +8.39 dB, K nu = 1 +6.34 dB
  [PASS] Rayleigh threshold = ln 1e6 = 6 ln 10: got 13.81551056, expected 13.81551056 (tol 1e-12)
  [PASS] Weibull c = 1: exceedance of its own threshold = 1e-6: got 1e-06, expected 1e-06 (tol 1e-15)
  [PASS] K, nu = 1: compound integral of exp(-t/x) over Exp(1) texture = 1e-6: got 1e-06, expected 1e-06 (tol 1e-12)
  [PASS] Weibull c = 1 samples: exceedance of the 1e-3 threshold (3 s.e.): got 0.001001, expected 0.001 (tol 9.5e-05)
  [PASS] K nu = 1 samples: exceedance of the 1e-3 threshold (3 s.e.): got 0.000959, expected 0.001 (tol 9.5e-05)
  Rayleigh 1e-6 threshold in K (nu = 1) clutter: P_fa = 2.117e-03 (Monte Carlo 2.084e-03), 2117 times too many
  [PASS] K clutter over the Rayleigh threshold: Monte Carlo (3 s.e.): got 0.002084, expected 0.002117251556 (tol 0.00014)
```

At 10 km a −20 dB surface fills a 1.5° by 150 m cell with 392 m² of RCS. A
1 m² target sits 26 dB below it before any Doppler processing. Against
`P_fa = 10⁻⁶`, the threshold must sit 8.39 dB higher in Weibull (`c = 1`) clutter
and 6.34 dB higher in K (`ν = 1`) clutter than in Rayleigh. A threshold set
for Rayleigh clutter passes about 2,100 times too many false alarms in K clutter.

### Exercises

1. Derive `P_fa = (1 + α/N)^{−N}` from the gamma density of `Z`, and show that
   it tends to `e^{−α}` as `N → ∞`.
2. Compute `α` for `N = 32` at `P_fa = 10⁻⁶`, in linear units and dB, and its
   limit for large `N`.
3. What is the smallest `N` that keeps the CA-CFAR loss for a Swerling 1
   target below 1 dB at `P_d = 0.9`, `P_fa = 10⁻⁶`?
4. Show that K-distributed clutter with `ν = 1/2` has the same intensity tail
   as Weibull clutter with `c = 1`, and give the threshold for `P_fa = 10⁻⁶`.

<details><summary>Answers</summary>

1. `E[e^{−sZ}] = (1 + sσ²)^{−N}` for a gamma variable of shape `N` and scale
   `σ²`. Put `s = α/(Nσ²)`. Then `ln(1 + α/N)^{−N} = −N(α/N − α²/2N² + …) → −α`.
2. `α = 32(10^{6/32} − 1) = 17.28` (12.37 dB), which tends to
   `ln 10⁶ = 13.82`.
3. `N = 32` (0.971 dB). `N = 31` gives 1.003 dB.
4. `K_{1/2}(z) = √(π/2z) e^{−z}` turns the K tail into `exp(−√(2t/μ))`. For
   Weibull with `c = 1` and `μ = 2b²`, the intensity tail is also
   `exp(−√(t/b²)) = exp(−√(2t/μ))`. The threshold is
   `(ln 10⁶)²/2 = 95.43μ` (19.80 dB).

```text
  --- exercise answers
  2. N = 32: alpha = 17.278 = 12.37 dB; N -> inf: 13.816
  [PASS] 2. alpha(32) vs 32(10^(6/32) - 1): got 17.27764883, expected 17.27764883 (tol 1e-12)
  [PASS] 2. alpha(N) -> ln(1/P_fa) at N = 10^7: got 13.8155201, expected 13.81551056 (tol 0.0001)
  3. smallest N with CFAR loss < 1 dB: 32 (loss 0.971 dB; N = 31: 1.003 dB)
  [PASS] 3. loss falls through 1 dB between N = 31 and N = 32
  [PASS] 3. N = 32 loss vs root of the P_d formula over ln P_fa/ln P_d - 1: got 0.9706641544, expected 0.9706641544 (tol 1e-09)
  4. K, nu = 1/2: threshold 95.434 = 19.80 dB, Weibull c = 1: 95.434
  [PASS] 4. K(nu = 1/2) threshold = Weibull(c = 1) threshold = (ln 1e6)^2/2: got 95.43416599, expected 95.43416599 (tol 1e-08)
```
</details>

### Test sketch

```python
a = radar.ca_cfar_alpha(16, 1e-6)
assert abs(a - 21.942) < 1e-3 and abs(radar.ca_cfar_pfa(a, 16) - 1e-6) < 1e-15
assert abs(radar.ca_cfar_loss_db(16, 1e-6, 0.9) - 2.007) < 1e-3
x = np.abs(radar.complex_noise(1 << 20, 1.0, np.random.default_rng(1))) ** 2
thr = radar.cfar_threshold(x, 16, 2, radar.ca_cfar_alpha(16, 1e-3))
ok = np.isfinite(thr)
assert abs(np.mean(x[ok] > thr[ok]) - 1e-3) < 1e-4
assert abs(radar.k_clutter_exceedance(radar.k_clutter_threshold_ratio(1e-6, 1.0), 1.0) - 1e-6) < 1e-12
```

---

## Chapter 10 — Phased Arrays and Beamforming

### Theory

**The array factor.** Place `N` elements on a line with spacing `d`, at
`x_m = (m − (N − 1)/2)d`. A plane wave from angle `θ` (measured from
broadside) reaches element `m` with phase `k x_m sin θ`, `k = 2π/λ`. Steer
the beam by giving each element the phase shift `−k x_m sin θ₀` and summing.
The output is a geometric series:

    AF(θ) = (1/N) Σ_m e^{i(m − (N−1)/2)ψ} = sin(Nψ/2) / (N sin(ψ/2)),
    ψ = kd(sin θ − sin θ₀).

This is the discrete counterpart of the aperture's Fourier transform in
[Chapter 2](#chapter-2--antennas-and-propagation), and amplitude weights
`w_m` turn it into the transform of a window. Everything in
[python-audio, Chapter 8](../python-audio/THEORY.md#8-the-fft-derivation-eigenstructure-windows)
about windows and leakage carries over, with `sin θ` in place of frequency.
Steering by phase is exact only at one frequency. Over a wide band, time
delays are needed.

**Beamwidth and scan.** In `u = sin θ` the pattern only translates with
scan. Its half-power width is `Δu = 0.886 λ/(Nd)` (the 0.886 is twice the
root of `sin x/x = 1/√2`, divided by π). Because `dθ = du/cos θ`, the beam
widens away from broadside:

    θ_3dB ≈ 0.886 λ / (N d cos θ₀).

The exact width, `arcsin(sin θ₀ + Δu/2) − arcsin(sin θ₀ − Δu/2)`, is wider
still and asymmetric at large scan. The projected aperture shrinks by the
same factor, so an ideal element has power pattern `cos θ` and the gain falls
by `10 log₁₀ cos θ₀`. That is 3.01 dB one way at 60°. Real elements are
often closer to `cos^{1.5} θ`.

**Where intuition fails: grating lobes.** The pattern is periodic in `ψ`
with period 2π, because the array samples the aperture every `d`. Wherever
`ψ = 2πm` the array factor has magnitude 1 (with the module's centred phase
reference it is −1 at odd `m` for even `N`), and a full copy of the main beam
appears at

    sin θ_g = sin θ₀ + mλ/d,   m = ±1, ±2, …

Nothing about the elements looks wrong. The beam is simply aliased. To
keep every `θ_g` out of visible space (`|sin θ| ≤ 1`) at scan angles up to
`θ₀`, the spacing must satisfy

    d ≤ λ / (1 + |sin θ₀|).

Half-wavelength spacing keeps grating lobes out for every scan short of
endfire, and it is the spatial Nyquist rate. A wider spacing saves elements but limits the scan.

**Sidelobes and tapers.** The uniform array has a first sidelobe of
−13.26 dB as `N → ∞`. A Taylor taper (Taylor 1955) holds the first `n̄ − 1`
sidelobes near a design level and lets the rest decay. It costs a wider beam
and the taper efficiency `η = |Σw|²/(N Σw²)`, the SNR the taper gives up
against uniform weighting, exactly as for the windows of
[Chapter 6](#chapter-6--pulse-compression-with-linear-fm).

**Monopulse.** Split the array into halves and form the sum `Σ = R + L` and
the difference `Δ = R − L`. Each half is a phase-shifted copy of the other
pattern, so

    Δ/Σ = i tan(Nψ/4).

The ratio is purely imaginary, zero on boresight, odd in
the offset, and independent of the echo amplitude. One pulse therefore gives
the angle to a fraction of a beamwidth, even for a fluctuating target.

**Adaptive beamforming.** Let `R` be the interference-plus-noise covariance
across the elements. Minimize the output power `wᴴRw` subject to unit gain
`wᴴa = 1` toward the look direction `a`. A Lagrange multiplier gives the
minimum-variance distortionless response (MVDR, Capon 1969):

    w = R⁻¹a / (aᴴR⁻¹a),     SINR = P_s aᴴR⁻¹a.

For white noise `σ²` and one jammer of per-element power `Jσ²` from
direction `v`, Sherman–Morrison gives
`R⁻¹ = (I − J vvᴴ/(1 + JN))/σ²`, so

    SINR = (P_s/σ²) [N − J |aᴴv|² / (1 + JN)].

A jammer in a sidelobe (`|aᴴv|² ≪ N²`) costs almost nothing. The response
toward it, `aᴴv / (σ²(1 + JN) aᴴR⁻¹a)`, is a null whose depth grows with the
jammer's power. In practice `R` is estimated from `K` signal-free snapshots.
With sample-matrix inversion (SMI), the ratio `ρ` of the achieved to the
optimal SINR is Beta distributed with mean

    E ρ = (K + 2 − N)/(K + 1)

(Reed, Mallett and Brennan 1974). `K = 2N` snapshots lose about 3 dB.

### Worked example

A 16-element, half-wavelength array. The program checks the summed array
factor against the closed form. It finds the exact half-power width by root
finding and compares it with the arcsine mapping and with the
`0.886λ/(Nd cos θ₀)` rule. It measures peak sidelobes from an oversampled
FFT of the weights.

```text
  N = 16, d = lambda/2, steered to 30 deg: max |sum - sin(N psi/2)/(N sin(psi/2))| = 1.1e-15
  [PASS] array factor by summation = closed form (2001 angles, 1e-12)
  scan   exact HPBW    0.886 lambda/(N d cos th0)
    0    6.359 deg     6.346 deg
  [PASS] HPBW at 0 deg vs arcsin(sin th0 + du/2) - arcsin(sin th0 - du/2): got 0.1109807011, expected 0.1109807011 (tol 1e-09)
   30    7.349 deg     7.327 deg
  [PASS] HPBW at 30 deg vs arcsin(sin th0 + du/2) - arcsin(sin th0 - du/2): got 0.1282597417, expected 0.1282597417 (tol 1e-09)
   60   12.993 deg    12.691 deg
  [PASS] HPBW at 60 deg vs arcsin(sin th0 + du/2) - arcsin(sin th0 - du/2): got 0.2267787268, expected 0.2267787268 (tol 1e-09)
  [PASS] 0.886 lambda/(N d cos th0) within 0.5 % at 0 and 30 deg, 2.3-2.5 % low at 60 deg
  large-N constant: 2 x (root of sinc x = 1/sqrt2)/pi = 0.8859
  [PASS] 0.886 = 2 x 1.39156/pi: got 0.8858929414, expected 0.8859 (tol 0.0001)
  uniform peak sidelobe: N = 16 -13.15 dB, N = 1024 -13.26 dB, sinc limit -13.26 dB
  [PASS] N = 16 peak sidelobe vs maximum of sin(N psi/2)/(N sin(psi/2)) in (2pi/N, 4pi/N): got -13.14803891, expected -13.14683056 (tol 0.005)
  [PASS] N = 1024 peak sidelobe vs sinc limit (tan x = x): got -13.26364758, expected -13.26145888 (tol 0.005)
  Taylor (-30 dB, nbar = 5): peak sidelobe -30.01 dB, HPBW 8.049 deg (1.266 x uniform), taper loss 0.68 dB
  [PASS] Taylor peak sidelobe vs design -30 dB (0.5 dB): got -30.0074507, expected -30 (tol 0.5)
  [PASS] taper efficiency = output SNR of the tapered beam / N (white noise): got 0.855255713, expected 0.855255713 (tol 1e-12)
  [PASS] tapering widens the beam and loses SNR
```

The rule is good to 0.3 % at 30° and 2.3 % narrow at 60° (the exact beam
is 2.4 % wider than the rule), where the beam
has become asymmetric. The −13.26 dB sidelobe is a large-`N` limit. Sixteen
elements give −13.15 dB. The Taylor taper meets its −30 dB design for a
26.6 % wider beam and 0.68 dB of SNR.

```text
  d = 0.7 lambda steered to 45 deg: grating lobe at -46.18 deg, |AF| there = 1.000000; grating-free scan limit 25.38 deg
  [PASS] grating lobe sin = sin 45 - 1/0.7: got -0.7214646474, expected -0.7214646474 (tol 1e-12)
  [PASS] |AF| at the grating lobe = 1 (psi = -2 pi): got 1, expected 1 (tol 1e-12)
  [PASS] scan limit for 0.7 lambda: arcsin(3/7): got 0.4429110441, expected 0.4429110441 (tol 1e-12)
  scan loss (cos element) at 60 deg: -3.01 dB one-way
  [PASS] cos 60 deg = 1/2 -> -10 log10 2: got -3.010299957, expected -3.010299957 (tol 1e-12)
  jammer at 20 deg, JNR 40 dB per element, unit signal and noise per element:
    uniform weights: response at 20 deg -20.91 dB, SINR -19.09 dB
    MVDR weights:    response at 20 deg -124.92 dB, SINR 12.0059 dB (no jammer: 10 log10 N = 12.0412 dB)
  [PASS] uniform response at 20 deg vs sin(N psi/2)/(N sin(psi/2)) (dB): got -20.91253287, expected -20.91253287 (tol 1e-09)
  [PASS] uniform-weight SINR = 1/(1/N + J AF^2): got 0.0123287349, expected 0.0123287349 (tol 1e-09)
  [PASS] MVDR SINR = a^H R^-1 a by Sherman-Morrison: got 15.87032269, expected 15.87032269 (tol 1.6e-08)
  [PASS] MVDR null depth vs a^H v / ((1 + J N) a^H R^-1 a) (dB): got -124.9243023, expected -124.9243023 (tol 1e-06)
  SMI with K = 2N = 32 snapshots, 2000 trials: mean SINR ratio 0.5463 = -2.63 dB (RMB 0.5455)
  [PASS] SMI mean SINR ratio vs (K + 2 - N)/(K + 1) (3 s.e.): got 0.5463158432, expected 0.5454545455 (tol 0.0057)
```

With 0.7λ spacing, a 45° beam has an exact copy at −46.18°. Against a
40 dB jammer at 20°, uniform weights leave a −20.91 dB sidelobe, and the
output SINR collapses to −19.09 dB. The MVDR weights put a −124.9 dB null on
the jammer and keep 12.006 dB, within 0.04 dB of the jammer-free
`10 log₁₀ 16`. With only 32 estimated snapshots, 2,000 SMI trials average
0.546 of the optimal SINR, matching the Reed–Mallett–Brennan mean 18/33
within the error bar.

### Exercises

1. Derive the grating-lobe condition. Up to what scan angle is a 0.6λ array
   free of grating lobes?
2. Show that `Δ/Σ = i tan(Nψ/4)` for a uniform array split into halves.
   Evaluate it for `N = 16`, `d = λ/2`, a target 1° off broadside, and invert
   it.
3. How many snapshots does SMI need for an average loss of at most 1 dB with
   `N = 16`?
4. With a `cos^{1.5} θ` element pattern, what is the two-way scan loss at 60°?

<details><summary>Answers</summary>

1. The nearest grating lobe, `m = −sign(θ₀)`, sits at
   `|sin θ_g| = λ/d − |sin θ₀|`. It must stay beyond 1. For `d = 0.6λ`,
   `θ₀ ≤ arcsin(2/3) = 41.81°`.
2. Each half is a uniform `N/2` array `A(ψ)` with phase centre at `±Nd/4`.
   Then `Σ = 2A cos(Nψ/4)` and `Δ = 2iA sin(Nψ/4)`. At 1°,
   `Im Δ/Σ = tan(4π sin 1°) = 0.2229`, and
   `ψ = (4/N) arctan(0.2229)` recovers 1°.
3. Solve `(K + 2 − N)/(K + 1) ≥ 10^{−0.1}`, which gives `K = 72`, or 4.5N.
4. `2 × 1.5 × 10 log₁₀ 2 = 9.03 dB`.

```text
  --- exercise answers
  1. d = 0.6 lambda: scan limit 41.81 deg
  [PASS] 1. arcsin(1/0.6 - 1) = arcsin(2/3): got 0.7297276562, expected 0.7297276562 (tol 1e-12)
  2. Delta/Sigma at 1 deg: 0.2229 i (real part 0); recovered angle 1.000000 deg
  [PASS] 2. Im Delta/Sigma = tan(N pi sin(1 deg)/4): got 0.222898606, expected 0.222898606 (tol 1e-12)
  [PASS] 2. monopulse inversion returns 1 deg: got 1, expected 1 (tol 1e-09)
  3. K for a mean SMI loss of at most 1 dB with N = 16: 72
  [PASS] 3. K = 72: the smallest integer above (N - 2 + 10^-0.1)/(1 - 10^-0.1)
  4. cos^1.5 element at 60 deg: two-way scan loss 9.03 dB
  [PASS] 4. two-way loss = 3 x 10 log10 2: got 9.03089987, expected 9.03089987 (tol 1e-12)
```
</details>

### Test sketch

```python
th = np.linspace(-np.pi / 2, np.pi / 2, 1001)
af = radar.array_factor(th, np.ones(16), 0.5, np.radians(30))
psi = np.pi * (np.sin(th) - 0.5)
assert np.allclose(af, radar.uniform_array_factor(psi, 16), atol=1e-12)
assert abs(np.degrees(radar.array_beamwidth(np.ones(16), 0.5)) - 6.359) < 1e-3
assert abs(np.degrees(radar.grating_lobe_directions(0.7, np.radians(45))[0]) + 46.18) < 0.01
r = radar.interference_covariance(16, 0.5, np.radians(20), 40.0)
w = radar.mvdr_weights(r, radar.ula_steering_vector(16, 0.5, 0.0))
assert abs(np.vdot(w, radar.ula_steering_vector(16, 0.5, np.radians(20)))) < 1e-5
```

---

## Chapter 11 — Tracking

### Theory

**From detections to tracks.** Each scan delivers the detections of the
CFAR of [Chapter 9](#chapter-9--cfar-detection-and-clutter): positions with
errors of a fraction of a range or angle cell, some of them false alarms. A
tracker has three jobs. It associates detections with tracks, it filters
their errors with a motion model, and it starts and ends tracks. Take one
coordinate, sampled every `T`, with state `x = [position, velocity]ᵀ`. In the
constant-velocity model with discrete white-noise acceleration, the
acceleration `w_k` of standard deviation `σ_w` is constant over each
interval:

    x_{k+1} = F x_k + Γ w_k,   F = [[1, T], [0, 1]],   Γ = [T²/2, T]ᵀ,
    z_k = H x_k + v_k,         H = [1, 0],             Q = σ_w² ΓΓᵀ,  R = σ_v².

**The Kalman filter.** The filter (Kalman 1960) predicts, then corrects:

    predict:  x̂⁻ = F x̂,   P⁻ = F P Fᵀ + Q,
    update:   ν = z − H x̂⁻,   S = H P⁻ Hᵀ + R,   K = P⁻ Hᵀ S⁻¹,
              x̂ = x̂⁻ + K ν,   P = (I − KH) P⁻.

The innovation `ν` has covariance `S`. For a correct model it is white and
Gaussian, which is what the gate below relies on. Because `P` does not
depend on the data, it converges to the solution of the discrete algebraic
Riccati equation

    P⁻ = F [P⁻ − P⁻Hᵀ(HP⁻Hᵀ + R)⁻¹HP⁻] Fᵀ + Q,

and the gain converges to a constant `K = [α, β/T]ᵀ`. The steady-state
filter is an **α–β filter**. Kalata (1984) showed that the pair depends on a
single number, the tracking index `Λ = σ_w T²/σ_v` (the process-noise displacement
`σ_w T²` over the measurement noise `σ_v`, both in metres, so `Λ` is
dimensionless):

    α = (−Λ² − 8Λ + (Λ + 4)√(Λ² + 8Λ))/8,   β = (Λ² + 4Λ − Λ√(Λ² + 8Λ))/4,
    β = 2(2 − α) − 4√(1 − α),               Λ² = β²/(1 − α).

The older Benedict–Bordner (1962) choice `β = α²/(2 − α)` agrees with the
Kalman relation to third order in `α` and differs by `α⁴/32` at small `α`.
At every step the filtered position variance is `P₁₁ = K₁σ_v²`, with `K₁`
the position gain, so in the steady state `P₁₁ = α σ_v²`.

**Gating and association.** A detection `z` is a candidate for a track if its
squared Mahalanobis distance `d² = νᵀS⁻¹ν` lies inside a gate. For the true
detection `d²` is chi-square with `m` degrees of freedom, where `m` is the
measurement dimension. A 99 % gate in two dimensions is therefore
`d² ≤ −2 ln 0.01 = 9.21`. Nearest-neighbour association takes the candidate
with the smallest `d²`, which is not always the one nearest in metres. Track
initiation uses M-of-N logic: confirm a tentative track if `M` of the next
`N` scans put a detection in its gate. For detection probability `p` per
scan ([Chapter 4](#chapter-4--noise-and-detection)), this happens with probability `Σ_{j≥M} C(N, j) pʲ(1 − p)^{N−j}`.
2-of-3 logic passes a real target at `P_d = 0.9` with probability 0.972. A
noise gate with `P_fa = 10⁻³` per scan passes with probability `3 × 10⁻⁶`.

**Where intuition fails: tuning.** `Q` is not a property of the target. It
is a statement of how much the model is allowed to be wrong, and both
mistakes are costly. Against a constant acceleration `a`, the residual
settles where the velocity correction keeps up, at `r = aT²/β`. The filtered
position lags by

    b = aT²(1 − α)/β = aT² β/Λ².

A filter tuned for a smooth target (small `Λ`) has small `α, β`: it averages
noise well, ignores the measurements, and lags a manoeuvre by hundreds of
metres. A large `Q` follows manoeuvres but passes the noise through. Making
`Q` too small also makes `P` claim an accuracy the filter lacks, so the
gate shrinks around the wrong place and the track is lost. Interacting
multiple-model filters (Bar-Shalom et al. 2001) switch between a quiet and a
manoeuvring model to escape the trade.

### Worked example

Take `T = 1 s`, `σ_w = 1 m/s²` and `σ_v = 10 m`, so `Λ = 0.1`. The program
solves the Riccati equation with SciPy, compares the gain with Kalata's
closed form, and iterates the predict/update recursion until it reaches
the same `P`. It then runs 4,000 seeded trajectories for 100 steps. It
compares the empirical error covariance with the filter's `P`, at three
standard errors of a variance (`3√(2/n)` relative). To test the 99 % gate
it adds the squared normalized innovations of two different steps of each
run (independent, since the innovations are white) to form χ²(2) samples.

```text
  T = 1 s, sigma_w = 1 m/s^2, sigma_v = 10 m: tracking index Lambda = 0.10
  steady-state Kalman gain (Riccati): alpha = 0.360000, beta = T K_2 = 0.080000
  Kalata closed form:                 alpha = 0.360000, beta = 0.080000
  [PASS] alpha: Riccati vs Kalata: got 0.36, expected 0.36 (tol 1e-10)
  [PASS] beta: Riccati vs Kalata: got 0.08, expected 0.08 (tol 1e-10)
  [PASS] Kalman pair obeys beta = 2(2 - alpha) - 4 sqrt(1 - alpha): got 0.08, expected 0.08 (tol 1e-12)
  Benedict-Bordner beta = alpha^2/(2 - alpha) = 0.079024 (Kalman: 0.080000)
  [PASS] at alpha = 0.02 the two relations differ by alpha^4/32 (to 5 %): got 5.153313444e-09, expected 5e-09 (tol 2.5e-10)
  Riccati recursion from P0 = diag(1e6, 1e4) reaches the DARE solution to 1e-9 in 51 steps; filtered position std = 6.000 m = sqrt(alpha) sigma_v
  [PASS] steady filtered position variance = alpha sigma_v^2: got 36, expected 36 (tol 1e-09)
  [PASS] Riccati recursion converges to the DARE solution
  Monte Carlo, 4000 runs x 100 steps (seeded): error covariance at the last step
    position var   36.653 m^2   (filter P: 36.000)
    velocity var   4.1958 m^2/s^2 (filter P: 4.0000)
    mean NEES 2.0412 (chi-square, 2 dof: 2)
  [PASS] position error variance vs P (3 s.e. = 3 sqrt(2/runs)): got 36.65303909, expected 36 (tol 2.4)
  [PASS] velocity error variance vs P (3 s.e. = 3 sqrt(2/runs)): got 4.195772304, expected 4 (tol 0.27)
  [PASS] mean NEES vs 2 (3 s.e. = 3 sqrt(4/runs)): got 2.041241125, expected 2 (tol 0.095)
  chi-square gate, 2 dof, 99 %: 9.2103; fraction of summed innovation pairs inside 0.99002 (100000 samples)
  [PASS] 2-dof 99 % gate = -2 ln 0.01: got 9.210340372, expected 9.210340372 (tol 1e-09)
  [PASS] innovations inside the gate = 0.99 (3 s.e.): got 0.99002, expected 0.99 (tol 0.00094)
  NN with S = diag(100, 4) m^2: candidates at (12, 0) and (0, 5) m -> picks #0 (d^2 = 1.44 vs 6.25)
  [PASS] nearest neighbour picks (12, 0): 144/100 < 25/4, though it is farther in metres
```

`Λ = 0.1` gives the round pair `α = 0.36`, `β = 0.08`. The filtered position
is good to 6 m against 10 m measurements. The Monte Carlo agrees with `P`,
and the mean normalized estimation error squared (NEES) is 2.04 against
the expected 2, so the filter is consistent: its `P` describes its real
errors. The gate passes 99.002 % of true detections. The nearest-neighbour
example picks the candidate 12 m away over the one at 5 m, because the
innovation variance is 25 times larger along the first axis.

```text
  target accelerating at 5.0 m/s^2, noiseless measurements, steady-state alpha-beta filter:
    Lambda =  0.10: alpha = 0.3600, beta = 0.08000, residual   62.50 m, lag   40.00 m
  [PASS] Lambda = 0.1: steady residual vs a T^2/beta: got 62.5, expected 62.5 (tol 1e-06)
  [PASS] Lambda = 0.1: simulated lag vs a T^2 (1 - alpha)/beta: got 40, expected 40 (tol 1e-06)
    Lambda =  0.01: alpha = 0.1319, beta = 0.00932, residual  536.63 m, lag  465.87 m
  [PASS] Lambda = 0.01: steady residual vs a T^2/beta: got 536.6274292, expected 536.6274292 (tol 1e-06)
  [PASS] Lambda = 0.01: simulated lag vs a T^2 (1 - alpha)/beta: got 465.8725708, expected 465.8725708 (tol 1e-06)
  2-of-3 confirmation: target (P_d = 0.9) 0.9720, noise (P_fa = 1e-3 per gate) 2.9980e-06
  [PASS] 2-of-3, p = 0.9: 3 p^2 (1 - p) + p^3: got 0.972, expected 0.972 (tol 1e-12)
  [PASS] 2-of-3, p = 1e-3: 3 p^2 - 2 p^3: got 2.998e-06, expected 2.998e-06 (tol 1e-15)
```

A 5 m/s² turn (half a g) leaves the `Λ = 0.1` filter 40 m behind, four
measurement standard deviations. Tuned ten times smoother, it falls 466 m
behind.

### Exercises

1. Show that in the steady state `P₁₁ = α σ_v²`. What position accuracy does
   the `Λ = 0.1` filter reach?
2. Find `α` and `β` for `Λ = 1`.
3. What process noise keeps the lag behind a 5 m/s² target within 20 m
   (`T = 1 s`, `σ_v = 10 m`)?
4. What is the probability that 3-of-5 logic confirms a target with
   `P_d = 0.8`?

<details><summary>Answers</summary>

1. `α = P⁻₁₁/(P⁻₁₁ + σ_v²)` and `P₁₁ = (1 − α)P⁻₁₁ = α σ_v²`. This gives
   `√0.36 × 10 m = 6.0 m`, as printed above.
2. `√(1 + 8) = 3`, so `α = (−9 + 15)/8 = 0.75` and `β = (5 − 3)/4 = 0.5`.
3. Solve `aT²β(Λ)/Λ² = 20 m`. This gives `Λ = 0.1847` (`α = 0.4542`,
   `β = 0.1365`), so `σ_w ≥ 1.847 m/s²`.
4. `C(5,3)·0.8³·0.2² + C(5,4)·0.8⁴·0.2 + 0.8⁵ = 0.94208`.

```text
  --- exercise answers
  2. Lambda = 1: alpha = 0.7500, beta = 0.5000
  [PASS] 2. alpha(1) = 3/4: got 0.75, expected 0.75 (tol 1e-12)
  [PASS] 2. beta(1) = 1/2: got 0.5, expected 0.5 (tol 1e-12)
  3. lag <= 20 m at 5 m/s^2: Lambda >= 0.1847 (alpha = 0.4542, beta = 0.1365), sigma_w >= 1.847 m/s^2
  [PASS] 3. lag = a T^2 beta/Lambda^2 = 20 m: got 20, expected 20 (tol 1e-08)
  4. 3-of-5 at P_d = 0.8: 0.94208
  [PASS] 4. sum_{k>=3} C(5,k) 0.8^k 0.2^(5-k): got 0.94208, expected 0.94208 (tol 1e-12)
```
</details>

### Test sketch

```python
f, h, q, r = radar.cv_model(1.0, 1.0, 10.0)
k, p_pred, p_upd = radar.steady_state_kalman(f, h, q, r)
a, b = radar.kalata_gains(radar.tracking_index(1.0, 1.0, 10.0))
assert abs(k[0, 0] - a) < 1e-10 and abs(k[1, 0] - b) < 1e-10 and abs(a - 0.36) < 1e-12
assert abs(radar.chi2_gate(0.99, 2) - 9.2103404) < 1e-6
z = 2.5 * np.arange(400.0) ** 2
xs, _ = radar.alpha_beta_filter(z, 1.0, a, b)
assert abs(z[-1] - xs[-1] - radar.alpha_beta_lag(5.0, 1.0, a, b)) < 1e-6
assert abs(radar.m_of_n_probability(0.9, 2, 3) - 0.972) < 1e-12
```

---

## Chapter 12 — FMCW Radar and Synthetic Aperture Radar

### Theory

**FMCW: range becomes frequency.** A frequency-modulated continuous-wave
radar transmits a chirp `f(t) = f_c + kt` that sweeps a bandwidth `B` in
time `T` (`k = B/T`), and mixes the echo with the transmitted signal. An echo
delayed by `τ = 2R/c` leaves a tone, the beat:

    phase of tx·rx* = 2π(f_c τ + kτ t − kτ²/2),     f_b = kτ = 2RB/(cT).

An FFT over the chirp resolves frequencies `1/T` apart, that is, ranges

    ΔR = c/(2B)

apart. That is 3.75 cm for an automotive radar sweeping 4 GHz at 77 GHz. The
receiver, however, only needs the bandwidth of the beat tones, a few MHz.
This is the stretch processing of
[Chapter 6](#chapter-6--pulse-compression-with-linear-fm), and it is why a
cheap ADC can deliver centimetre resolution.

**Chirp sequences.** Repeat the chirp every `T_r` and stack `N` of them. A
target with range rate `v` (positive receding) advances the phase `2π f_c τ` by `4πvT_r/λ` per
chirp. A second FFT, across chirps, therefore measures Doppler exactly as
the slow-time FFT of
[Chapter 8](#chapter-8--doppler-processing). The range–Doppler map has

    |v| < v_max = λ_c/(4T_r),     Δv = λ_c/(2N T_r),

with `λ_c = c/(f_c + B/2)` the wavelength at the centre of the sweep: the
phase advance at fast time `t` is `4πvT_r(f_c + kt)/c`, and after the range
FFT the chirp-to-chirp phase follows its mean over the chirp, not its value
at the start.

Faster targets fold back into the interval. The beat also carries the
Doppler shift `2v/λ` (range–Doppler coupling). Against range bins `1/T` =
19.5 kHz wide, the 1–2 kHz of the example targets shifts them by about a
tenth of a bin, but near `v_max` the shift approaches half a bin. The target also moves `vNT_r` during the frame,
which must stay below `ΔR` or the peak smears across range cells: range
migration, in miniature.

**SAR: a long antenna synthesized in time.** A side-looking radar with an
antenna of length `D` has a beam `λ/D` wide. At range `R` its azimuth
resolution is the footprint `λR/D`, 360 m for a 2 m L-band antenna at 3 km.
Synthetic aperture radar (SAR) keeps the phase of every echo as the platform
flies past at speed `v`. A point at closest range `R₀` stays in the beam
along a synthetic aperture

    L = λR₀/D.

Its range history `R(η) = √(R₀² + v²η²) ≈ R₀ + v²η²/(2R₀)` puts a phase
`−4πR(η)/λ` on the echoes. This is a linear FM in slow time `η`, with
Doppler `f_η = −2v²η/(λR₀)`. Over the dwell `L/v` the Doppler bandwidth is

    B_d = (2v²/(λR₀)) · (L/v) = 2v/D.

Compressing this chirp, as in
[Chapter 6](#chapter-6--pulse-compression-with-linear-fm), resolves times
`1/B_d`, that is, along-track distances

    δ_az = v/B_d = D/2,

with a −3 dB width of `0.886 D/2`.

**Where intuition fails: a smaller antenna gives a sharper image.** `R₀`
and `λ` have cancelled. A distant target stays in the beam longer, which
exactly makes up for the coarser angle. A shorter antenna widens the beam
and lengthens the synthetic aperture, so the image gets sharper. The bill
comes elsewhere. The PRF must sample the Doppler band (`PRF ≥ 2v/D`, at most
`D/2` of travel per pulse), while an unambiguous swath demands a low PRF
([Chapter 1](#chapter-1--radar-fundamentals-echoes-range-and-the-radar-equation)).
Together they bound the antenna area from below.

**Range migration and the range–Doppler algorithm.** Across the aperture
the range changes by `√(R₀² + (L/2)²) − R₀ ≈ L²/(8R₀)`. That is 5.4 m in
the L-band example, 4.3 range samples of 1.25 m, or 3.6 resolution cells
of `c/(2B)` = 1.5 m. The echo of one
point therefore follows a curve through the data. The range–Doppler
algorithm (Cumming and Wong 2005) exploits the fact that, after an FFT over
slow time, every target at the same `R₀` follows the same curve:

    R(f_η) = R₀ / D(f_η),     D(f_η) = √(1 − (λ f_η / 2v)²).

The algorithm compresses each echo in range with the matched filter of
[Chapter 5](#chapter-5--the-matched-filter), then takes an FFT over slow
time. Range-cell migration correction (RCMC) shifts each Doppler row back
by `R₀(1/D − 1)`, as a phase ramp over range frequency, evaluated at a
reference range (bulk RCMC; here 3 km, ample for targets spread over 50 m). Each range bin is
then multiplied by `exp(i4πR₀(D(f_η) − 1)/λ)`, the azimuth matched filter
given by stationary phase, and an inverse FFT returns the image.

### Worked example

The FMCW part simulates the exact dechirped phase of two targets, with
their motion during the frame, and forms the range–Doppler map. The SAR part
simulates an L-band strip map (λ = 0.24 m, `v = 100 m/s`, PRF 200 Hz,
100 MHz chirps of 2 μs, `R₀ ≈ 3 km`). The beam is modelled as flat out to
`|sin φ| = λ/2D`, so that the Doppler bandwidth is exactly `2v/D`. The image
is formed with the range–Doppler algorithm. The program measures the −3 dB
impulse-response widths (IRW) by FFT interpolation and compares them with
`0.886 D/2` and `0.886 c/(2B)`, allowing 2 % for the finite chirps.

```text
  FMCW 77 GHz (lambda = 3.893 mm), B = 4 GHz in 51.2 us, 512 complex samples at 10 MHz, 128 chirps every 60 us
    range resolution c/(2B) = 3.747 cm; beat frequency at 5 m = 2.6060 MHz
    max range rate lambda_c/(4 T_r) = +-15.812 m/s, resolution lambda_c/(2 N T_r) = 0.2471 m/s (sweep-centre lambda_c = c/(f_c + B/2) = 3.795 mm)
  [PASS] range bin from sampling, c fs/(2 k N_s), = c/(2B): got 0.03747405725, expected 0.03747405725 (tol 1e-15)
  [PASS] c/(2B) at 4 GHz = 3.75 cm (to 0.01 cm): got 0.03747405725, expected 0.0375 (tol 0.0001)
  [PASS] lambda = 299792458/77e9 m: got 0.003893408545, expected 0.003893408545 (tol 1e-15)
  [PASS] beat frequency at 5 m vs phase slope of the simulated beat signal: got 2605969.494, expected 2605969.494 (tol 0.001)
  [PASS] chirp-to-chirp phase at v_max: 4 pi v_max T_r/lambda_c = pi: got 3.141592654, expected 3.141592654 (tol 1e-12)
  [PASS] Doppler bin of the slow-time FFT, 1/(N T_r), = 2 dv/lambda_c: got 130.2083333, expected 130.2083333 (tol 1e-09)
    range-Doppler coupling: range bin 1/T = 19.53 kHz; Doppler 2v/lambda 1.03 kHz = 0.05 bin, 2.31 kHz = 0.12 bin, 8.12 kHz = 0.42 bin (v = 2, 4.5 m/s, v_max)
  [PASS] beat shift at v_max, simulated = Doppler 2v/lambda + range walk in the chirp 2vB/c (0.1 %): got 8543.204781, expected 8544.303797 (tol 8.5)
    range-Doppler map peaks:  range (m)   range rate (m/s)    truth (mid-frame)
                                5.022       +1.976          5.008 m, +2.0 m/s
  [PASS] target at 5.0 m, +2.0 m/s found within one range and one Doppler bin
                               12.291       -4.447          12.283 m, -4.5 m/s
  [PASS] target at 12.3 m, -4.5 m/s found within one range and one Doppler bin
```

Both FMCW targets land within a bin of their mid-frame range and range
rate. The bins are 3.75 cm and 0.25 m/s, and the ±15.8 m/s Doppler span,
`λ_c/(4T_r)`, is set by the sweep-centre wavelength and the 60 μs chirp
period; the bandwidth enters only through `λ_c`. The range–Doppler coupling moves the example
targets by 0.05 and 0.12 of a range bin, and a target at `v_max` by 0.42;
the simulated beat of that target also carries `2vB/c` of range walk within
the chirp.

```text
  SAR, L band (lambda = 0.2398 m), v = 100 m/s, PRF = 200 Hz, B = 100 MHz, R0 = 3 km
     D     L = lambda R/D   B_d = 2v/D   D/2     0.886 D/2   migration
     2 m       359.8 m       100.0 Hz   1.0 m   0.886 m     5.388 m
  [PASS] D = 2: migration vs L^2/(8R): got 5.387693199, expected 5.392531072 (tol 0.011)
  [PASS] D = 2: v/B_d = D/2: got 1, expected 1 (tol 1e-12)
           flat beam |sin phi| <= lambda/2D: 2R tan(phi) = 360.40 m, migration 5.407 m
  [PASS] D = 2: L vs illuminated pulses x v/PRF in the simulation (1 m): got 359.7509496, expected 360.5 (tol 1)
     4 m       179.9 m        50.0 Hz   2.0 m   1.772 m     1.348 m
  [PASS] D = 4: migration vs L^2/(8R): got 1.347829994, expected 1.348132768 (tol 0.0027)
  [PASS] D = 4: v/B_d = D/2: got 2, expected 2 (tol 1e-12)
           flat beam |sin phi| <= lambda/2D: 2R tan(phi) = 179.96 m, migration 1.349 m
  [PASS] D = 4: L vs illuminated pulses x v/PRF in the simulation (1 m): got 179.8754748, expected 179.5 (tol 1)
  [PASS] sar_range_compress of one line = fft_correlate (first 300 lags): got 2.966207603e-14, expected 0 (tol 1e-09)
  image (D = 2 m):  target         peak pixel (x, R)        azimuth IRW   range IRW
    ( +0.0, 2999.93) m   ( +0.0, 2999.93) m     0.886 m      1.338 m
  [PASS] target (+0 m, 3000 m) imaged at its own pixel
  [PASS]   azimuth IRW vs 0.886 D/2 = 0.886 m (2 %): got 0.8856902772, expected 0.886 (tol 0.018)
  [PASS]   range IRW vs 0.886 c/(2B) = 1.328 m (2 %): got 1.338252431, expected 1.328080589 (tol 0.027)
    (+25.0, 2979.94) m   (+25.0, 2979.94) m     0.888 m      1.339 m
  [PASS] target (+25 m, 2980 m) imaged at its own pixel
  [PASS]   azimuth IRW vs 0.886 D/2 = 0.886 m (2 %): got 0.8877017694, expected 0.886 (tol 0.018)
  [PASS]   range IRW vs 0.886 c/(2B) = 1.328 m (2 %): got 1.338780991, expected 1.328080589 (tol 0.027)
    (-20.0, 3029.91) m   (-20.0, 3029.91) m     0.887 m      1.339 m
  [PASS] target (-20 m, 3030 m) imaged at its own pixel
  [PASS]   azimuth IRW vs 0.886 D/2 = 0.886 m (2 %): got 0.8870767903, expected 0.886 (tol 0.018)
  [PASS]   range IRW vs 0.886 c/(2B) = 1.328 m (2 %): got 1.338597981, expected 1.328080589 (tol 0.027)
  D = 4 m: azimuth IRW 1.773 m (0.886 D/2 = 1.772 m): the larger antenna blurs
  [PASS] D = 4 m azimuth IRW vs 0.886 D/2 (2 %): got 1.773093449, expected 1.772 (tol 0.035)
  without RCMC (D = 2 m, migration 4.3 range samples): peak -8.24 dB, azimuth IRW 1.197 m
  [PASS] skipping RCMC loses more than 3 dB of peak and widens the azimuth response
```

All three SAR targets come out at their own pixels. At three ranges they
have the same azimuth width, 0.886 to 0.888 m: azimuth resolution does not
depend on range.
Doubling the antenna to 4 m doubles the width to 1.773 m. Skipping RCMC
leaves the energy spread over 4.3 range samples (3.6 resolution cells), and the peak falls by
8.24 dB. The formulas `L = λR₀/D` and `L²/(8R₀)` take the beam's small-angle
width; the simulation's beam, flat out to `|sin φ| = λ/(2D)`, illuminates
exactly `2R₀ tan φ`, so its aperture and migration are 360.40 m and
5.407 m instead of 359.8 m and 5.388 m.

### Exercises

1. In the chirp sequence above, where does a target with range rate
   25 m/s appear?
2. A C-band satellite SAR has λ = 5.66 cm, `D = 10 m` and `R₀ = 850 km`. Find
   the synthetic aperture, the azimuth resolution and the range migration.
3. What is the largest range the FMCW example can measure with complex
   sampling at 10 MHz?
4. Derive `δ_az = D/2` from the Doppler bandwidth. Then show that the PRF
   must be at least `2v/D`.

<details><summary>Answers</summary>

1. The phase per chirp at the target's range bin, `4πvT_r/λ_c`, folds
   modulo 2π, so on the map's axis the target appears at
   `25 − 2 × 15.812 = −6.624 m/s`. The simulated map puts the peak at
   −6.763 m/s, within a bin; the rest is the tilt from 19 cm of range walk.
2. `L = 4.81 km`, `δ_az = 5 m` and `L²/(8R₀) = 3.40 m`. The migration is
   comparable to a range cell of a few metres, so RCMC is needed.
3. The beat must stay below the sampling rate:
   `R_max = f_s cT/(2B) = N_s ΔR = 19.19 m`.
4. See the theory: `B_d = 2v/D` and `δ_az = v/B_d`. The azimuth signal is
   complex with bandwidth `B_d`, so Nyquist requires `PRF ≥ B_d = 2v/D`.

```text
  --- exercise answers
  1. 25 m/s with v_max = 15.812 m/s appears at -6.624 m/s; simulated map peak -6.763 m/s
  [PASS] 1. folded rate from the chirp-to-chirp phase 4 pi v T_r/lambda_c (mod 2 pi): got -6.623677004, expected -6.623677004 (tol 1e-09)
  [PASS] 1. simulated map peak within one bin of the fold: got -6.763266859, expected -6.623677004 (tol 0.25)
  2. lambda = 5.66 cm, D = 10 m, R = 850 km: L = 4.81 km, resolution 5 m, migration 3.40 m
  [PASS] 2. migration vs L^2/(8R): got 3.403775685, expected 3.4037825 (tol 0.001)
  3. max range with 10 MHz complex sampling: 19.187 m
  [PASS] 3. beat frequency at R_max = the sampling rate (Hz): got 10000000, expected 10000000 (tol 1e-06)
```
</details>

### Test sketch

```python
assert abs(radar.fmcw_range_resolution(4e9) - 0.0374741) < 1e-7
assert abs(radar.fmcw_beat_frequency(5.0, 4e9, 51.2e-6) - 2.6060e6) < 100
assert abs(radar.sar_azimuth_resolution(2.0) - 1.0) < 1e-12
assert abs(radar.sar_range_migration(0.2398, 3000.0, 2.0) - 5.388) < 1e-2
t = np.array([[0.0, 3000.0, 1.0]])
args = (1.25e9, 100.0, 200.0, 1024, 2.0, 100e6, 2e-6, 120e6, 2900.0, 512)
img = radar.sar_range_doppler_image(radar.sar_raw_data(t, *args), 1.25e9, 100.0, 200.0,
                                    100e6, 2e-6, 120e6, 2900.0, True, 3000.0)
ia, ir = np.unravel_index(np.argmax(np.abs(img)), img.shape)
assert abs(radar.impulse_response_width(img[:, ir]) * 0.5 - 0.886) < 0.02
```

---

## Further reading

- W. J. Albersheim, "A closed-form approximation to Robertson's detection characteristics", *Proceedings of the IEEE* 69, 839 (1981).
- C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., Wiley, 2016.
- Y. Bar-Shalom, X. R. Li and T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley, 2001.
- T. R. Benedict and G. W. Bordner, "Synthesis of an optimal set of radar track-while-scan smoothing equations", *IRE Transactions on Automatic Control* AC-7, 27–32 (1962).
- J. Capon, "High-resolution frequency-wavenumber spectrum analysis", *Proceedings of the IEEE* 57, 1408–1418 (1969).
- I. G. Cumming and F. H. Wong, *Digital Processing of Synthetic Aperture Radar Data: Algorithms and Implementation*, Artech House, 2005.
- H. M. Finn and R. S. Johnson, "Adaptive detection mode with threshold control as a function of spatially sampled clutter-level estimates", *RCA Review* 29, 414–464 (1968).
- H. T. Friis, "Noise figures of radio receivers", *Proceedings of the IRE* 32, 419–422 (1944).
- J. B. Johnson, "Thermal agitation of electricity in conductors", *Physical Review* 32, 97–109 (1928).
- P. R. Kalata, "The tracking index: a generalized parameter for α-β and α-β-γ target trackers", *IEEE Transactions on Aerospace and Electronic Systems* AES-20, 174–182 (1984).
- R. E. Kalman, "A new approach to linear filtering and prediction problems", *Journal of Basic Engineering* 82, 35–45 (1960).
- E. F. Knott, J. F. Shaeffer and M. T. Tuley, *Radar Cross Section*, 2nd ed., Artech House, 1993.
- N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004.
- J. I. Marcum, "A statistical theory of target detection by pulsed radar", *IRE Transactions on Information Theory* IT-6, 59–267 (1960).
- G. Mie, "Beiträge zur Optik trüber Medien, speziell kolloidaler Metallösungen", *Annalen der Physik* 330, 377–445 (1908).
- J. Neyman and E. S. Pearson, "On the problem of the most efficient tests of statistical hypotheses", *Philosophical Transactions of the Royal Society A* 231, 289–337 (1933).
- D. O. North, "An analysis of the factors which determine signal/noise discrimination in pulsed-carrier systems", *Proceedings of the IEEE* 51, 1016–1027 (1963).
- H. Nyquist, "Thermal agitation of electric charge in conductors", *Physical Review* 32, 110–113 (1928).
- I. S. Reed, J. D. Mallett and L. E. Brennan, "Rapid convergence rate in adaptive arrays", *IEEE Transactions on Aerospace and Electronic Systems* AES-10, 853–863 (1974).
- S. O. Rice, "Mathematical analysis of random noise" (concluded), *Bell System Technical Journal* 24, 46–156 (1945). Part III; §3.10 treats a sine wave plus noise.
- H. Rohling, "Radar CFAR thresholding in clutter and multiple target situations", *IEEE Transactions on Aerospace and Electronic Systems* AES-19, 608–621 (1983).
- G. T. Ruck, D. E. Barrick, W. D. Stuart and C. K. Krichbaum, *Radar Cross Section Handbook*, Plenum Press, 1970.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- P. Swerling, "Probability of detection for fluctuating targets", *IRE Transactions on Information Theory* IT-6, 269–308 (1960).
- T. T. Taylor, "Design of line-source antennas for narrow beamwidth and low side lobes", *IRE Transactions on Antennas and Propagation* AP-3, 16–28 (1955).
- W. J. Wiscombe, "Improved Mie scattering algorithms", *Applied Optics* 19, 1505–1509 (1980).
- P. M. Woodward, *Probability and Information Theory, with Applications to Radar*, Pergamon Press, 1953.
