# Chapter 10 — Phased Arrays and Beamforming

A dish antenna points its beam by turning on its mount. A large dish needs seconds to come round. A *phased array* replaces the reflector by many small antennas, called *elements*, side by side, and points the beam electronically: each element's signal is phase-shifted or delayed by a controlled amount before all the signals are added. Change the settings and the beam jumps to a new direction in microseconds, with nothing moving. Done digitally, the same summation can also put a deep null on a jammer, which no dish can.

The picture to keep in mind is the wave a stadium crowd sends around the stands. No spectator moves sideways; each stands up a moment after the neighbour, and the timing alone makes the wave travel. A phased array's element-to-element time offsets likewise set the direction in which its wavefronts add up.

Sub chapter [10.1](#101-the-array-factor) derives the *array factor*, the pattern of a row of elements, as a geometric series, shows that it is the discrete version of the aperture Fourier transform of [Chapter 2](02-antennas-propagation.md#22-the-far-field-is-a-fourier-transform), and shows why phase steering works at one frequency only. Sub chapter [10.2](#102-beamwidth-scan-loss-and-grating-lobes) follows the beam as it is steered: it widens, loses gain, and, if the elements are too far apart, grows a full-strength copy of itself in the wrong direction, the *grating lobe*. Sub chapter [10.3](#103-sidelobes-tapers-and-monopulse) lowers the sidelobes with the tapers that tamed the range sidelobes of [Chapter 6](06-pulse-compression.md#63-weighting-no-free-lunch), and splits the array in halves to measure angle from one pulse by *monopulse*. Sub chapter [10.4](#104-adaptive-beamforming) makes the weights adaptive: a jammer 40 dB above the noise is nulled by the minimum-variance distortionless response (MVDR) beamformer, and the Reed–Mallett–Brennan rule counts the data needed to estimate it. By the end you can predict an array's beamwidth, scan loss, sidelobes and grating lobes, invert a monopulse ratio to an angle, and compute adaptive weights and the signal-to-interference-plus-noise ratio (SINR) they reach.

The tools are the Chapter 10 functions of `radar.py`, from `ula_steering_vector` to `smi_mean_sinr_loss`. The program `book/examples/ch10.py` checks every number quoted below, and the notebook `notebooks/ch10-phased-arrays.ipynb` plots the patterns described here in words. [Chapter 11](11-tracking.md) turns the detections into tracks, and [Chapter 12](12-fmcw-sar.md#123-synthetic-aperture-radar-resolution-from-motion) synthesizes a far longer array by moving one antenna.

## 10.1 The Array Factor

The pattern of an array of identical elements is the pattern of one element times the *array factor*, the pattern of isotropic points at the element positions, which carries everything the spacing, phases and weights do.

### 10.1.1 Elements, Phases and Steering

A plane wave crosses a row of elements at an angle, and each element sees it a little earlier or later than its neighbour.

#### A Row of Antennas and a Plane Wave

Place `N` elements on the `x` axis with spacing `d`, and measure positions from the middle of the array:

    x_m = (m − (N − 1)/2) d,     m = 0, 1, …, N − 1.

Angles are measured from *broadside*, the direction perpendicular to the line, with `θ` positive toward the elements of larger index. The directions along the line, `θ = ±90°`, are *endfire*.

A distant target's echo arrives as a plane wave (beyond the far-field distance `2D²/λ` of [§2.2.1](02-antennas-propagation.md#221-the-line-aperture)). The wave from direction `θ` reaches element `m` earlier than the array centre by the extra path `x_m sin θ`. At the carrier frequency `f` this is the phase advance `k x_m sin θ`, with the wavenumber `k = 2π/λ`.

The sign needs fixing. The course module writes complex baseband signals with the carrier `e^{+i2πft}`, so a delay `τ` multiplies a signal by `e^{−i2πfτ}`; that is why an echo from range `R` has the phase `−4πR/λ` in [§8.1.1](08-doppler-processing.md#811-the-doppler-shift-of-a-moving-target). An element reached *earlier* therefore sees the phase `+k x_m sin θ`, and the set of these phases is the *steering vector*

    a_m(θ) = exp(i 2π (d/λ) (m − (N − 1)/2) sin θ).

It is the array's fingerprint of a plane wave from `θ`. The module computes it in `ula_steering_vector`:

```python
def ula_steering_vector(n, d_over_lambda, theta):
    m = np.arange(n) - (n - 1) / 2.0
    return np.exp(2j * np.pi * d_over_lambda * m * np.sin(np.asarray(theta, dtype=float))[..., None])
```

The spacing enters only as `d/λ`, so the module takes `d_over_lambda` rather than metres and hertz. The phase step between neighbours is constant, `2π(d/λ) sin θ`: a plane wave across a uniform line is a linear phase ramp, just as a pure tone across a run of time samples is in the python-audio course, Chapter 8. That analogy carries the chapter: the element index plays the role of time, and `sin θ` the role of frequency.

**Example 10.1** (Phases across an S-band array). An S-band surveillance radar at 3 GHz with 16 elements at half-wavelength spacing, and a target at 30°:

```text
--- Example 10.1: Phases across an S-band array
f = 3 GHz: lambda = 9.9931 cm, d = lambda/2 = 4.9965 cm, aperture N d = 0.7994 m
wave from 30 deg: extra path per element d sin(theta) = 2.4983 cm, delay 83.33 ps, phase step 90.00 deg
element m        0        1        2        3   ...       15
phase (deg)    45.00   135.00  -135.00   -45.00   ...   -45.00
```

With `d = λ/2` and `sin 30° = 1/2`, the extra path is a quarter wavelength per element, a phase step of exactly 90°. Element 0, 7.5 steps left of centre, sits at `−675°`, which wraps to `+45°`. The delay per element, 83 ps, is a quarter of a carrier period.

#### Steering by Phase Shift: the Stadium Wave

To receive best from `θ₀`, the array undoes those phases before adding: it multiplies element `m` by `a_m(θ₀)* = e^{−i k x_m sin θ₀}` and sums. A plane wave from `θ` then gives `Σ_m exp(i k x_m (sin θ − sin θ₀))`. For `θ = θ₀` every term is 1 and the sum is `N`; the contributions add *coherently*. For other directions a residual phase ramp remains, the phasors point different ways, and the sum is smaller. Dividing by the peak gives the normalized *array factor*

    AF(θ) = (1/N) Σ_m e^{i(m − (N−1)/2)ψ},     ψ = kd(sin θ − sin θ₀).

The variable `ψ` is the phase difference between neighbours after steering.

This is the stadium wave run backwards. On transmit, each element radiates with the phase `−k x_m sin θ₀`, the elements fire in a timed sequence, and their wavefronts line up along a front heading toward `θ₀`. On receive the same phases align a wavefront arriving from `θ₀`. By reciprocity the transmit and receive patterns are the same. The hardware is a *phase shifter*, or a complex multiplication after each element's receiver in a fully digital array. Its setting depends on `θ₀` and on `λ`, a fact that returns in [§10.1.3](#1013-phase-shift-versus-time-delay).

**Example 10.2** (Steering by phase: the coherent sum). Steer the 16-element half-wavelength array to 30° and let plane waves arrive from 30°, 28°, 20° and 0°:

```text
--- Example 10.2: Steering by phase: the coherent sum
beam steered to 30 deg, plane wave from 30 deg: psi = +0.0000 pi, |sum| = 16.0000, |AF| = 1.0000 =    0.00 dB
beam steered to 30 deg, plane wave from 28 deg: psi = -0.0305 pi, |sum| = 14.4813, |AF| = 0.9051 =   -0.87 dB
beam steered to 30 deg, plane wave from 20 deg: psi = -0.1580 pi, |sum| =  3.0013, |AF| = 0.1876 =  -14.54 dB
beam steered to 30 deg, plane wave from  0 deg: psi = -0.5000 pi, |sum| =  0.0000, |AF| = 0.0000 =    a null
```

The wave from 30° sums to exactly 16. Two degrees off, the residual ramp winds through `16 × 0.0305π ≈ 0.49π` across the array and costs 0.87 dB. At 0°, `ψ = −π/2`: the 16 phasors go round the unit circle exactly four times and cancel, a *null*. The levels are field ratios, so the dB values are `20 log₁₀ |AF|`, which is `10 log₁₀` of the power ratio `|AF|²`.

#### Array Gain: Coherent Signal, Incoherent Noise

The sum treats signal and noise differently. Let each element receive `s a_m(θ₀)` plus noise `n_m`, independent between elements, each of power `σ²`, and use the weights `w = a(θ₀)/N`. The signal parts add in phase to `s`. The noise parts add with random phases, so their powers add: the output noise is `Nσ²/N² = σ²/N`. The signal-to-noise ratio (SNR) rises from `|s|²/σ²` per element to `N|s|²/σ²`, a factor `N`, the *array gain*. It is the spatial twin of coherent integration over `N` pulses in [§4.4.1](04-noise-detection.md#441-coherent-integration) and of the Doppler filter bank in [§8.3.1](08-doppler-processing.md#831-the-doppler-filter-bank): `N` samples of a signal with a known phase pattern, added after removing that pattern, gain `N` over noise. For 16 elements that is `10 log₁₀ 16 = 12.04 dB`. The module's `output_sinr(w, a, R)` evaluates `P_s |wᴴa|²/(wᴴRw)` for any weights and noise covariance `R`; white noise of unit power has `R = I`.

**Example 10.3** (Array gain: coherent signal, incoherent noise). The program draws 20,000 snapshots, each with a unit-amplitude broadside signal at a random phase and independent unit-power noise on every element, and beamforms them with `w = a/N`:

```text
--- Example 10.3: Array gain: coherent signal, incoherent noise
per element: signal power 1, noise power 0.9979, SNR 0 dB
after the beamformer (20000 snapshots): signal power 1.0000, noise power 0.06252
output SNR 15.994 = 12.04 dB; array gain N = 16 = 12.04 dB; output_sinr: 16.000
```

The signal keeps its unit power and the noise drops to `1/16`. The measured gain of 15.994 lies within three standard errors (`3 × 16/√20000 = 0.34`) of 16. [§10.2.3](#1023-grating-lobes) counts how many such elements fill the 7.947 m² aperture of a 40 dBi antenna at 3 GHz from [§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity).

#### Exercises

**Exercise 10.1.** A 77 GHz automotive radar has a receive array with half-wavelength spacing. What is the wavelength, and what is the phase step between neighbours for a target at 10°?

<details><summary>Answer</summary>

`λ = c/f = 3.8934 mm`, so `d = 1.947 mm`. The phase step is `2π(d/λ) sin θ = π sin 10°`, which is `180° × 0.17365 = 31.26°`.

</details>

**Exercise 10.2.** In Example 10.2 a wave from 0° gave an exact null. Show that a wave from −30° also lands on a null of the beam steered to 30°, and explain it as a sum of phasors.

<details><summary>Answer</summary>

`ψ = π(sin(−30°) − sin 30°) = −π`. Neighbouring elements differ by half a turn, so the 16 phasors alternate `+1, −1, …` and cancel in pairs. In closed form `sin(Nψ/2) = sin(−8π) = 0` while `sin(ψ/2) = −1`. The program finds `|AF| = 6 × 10⁻¹⁷`, which is rounding.

</details>

### 10.1.2 The Geometric Series and Its Closed Form

The array factor is a sum of `N` unit phasors with a constant phase step: a geometric series.

#### Summing the Phasors

Write `z = e^{iψ}`. Then

    AF = (1/N) z^{−(N−1)/2} (1 + z + … + z^{N−1}) = (1/N) z^{−(N−1)/2} (z^N − 1)/(z − 1).

Factor half the exponent out of numerator and denominator: `z^N − 1 = z^{N/2} · 2i sin(Nψ/2)` and `z − 1 = z^{1/2} · 2i sin(ψ/2)`. The powers of `z` in front cancel exactly, `z^{−(N−1)/2} z^{N/2} z^{−1/2} = 1`, leaving

    AF(ψ) = sin(Nψ/2) / (N sin(ψ/2)),     ψ = kd(sin θ − sin θ₀).

This is the *Dirichlet kernel*, the transform of a rectangular window of `N` samples in the python-audio course, Chapter 8. Measuring positions from the centre makes it real; numbering from one end would add a phase factor `e^{i(N−1)ψ/2}` (Exercise 10.3).

The module has both forms: `uniform_array_factor(psi, n)` evaluates the closed form, with the limit `cos(Nψ/2)/cos(ψ/2)` where `sin(ψ/2) = 0`, and `array_factor` does the sum for any real weights:

```python
def array_factor(theta, weights, d_over_lambda, theta0=0.0):
    w = np.asarray(weights, dtype=float)
    n = len(w)
    steer = w * np.conj(ula_steering_vector(n, d_over_lambda, theta0))
    return ula_steering_vector(n, d_over_lambda, theta) @ steer / w.sum()
```

The weights `w_m a_m(θ₀)*` combine amplitude and steering phase; the matrix product handles all angles at once.

**Example 10.4** (The array factor by summation and in closed form). The program evaluates the sum at 2001 angles for the array steered to 30°, and compares it with the closed form and with an element-by-element loop written independently of the module:

```text
--- Example 10.4: The array factor by summation and in closed form
N = 16, d = lambda/2, steered to 30 deg, 2001 angles:
  max |array_factor - sin(N psi/2)/(N sin(psi/2))| = 1.1e-15
  max imaginary part of the sum: 1.1e-16 (the phase-centred AF is real)
```

They agree to a few units of double-precision rounding (`2.2 × 10⁻¹⁶`, the computational-physics book, §1.1), and the sum is real, as the centred derivation promised.

#### Nulls, the Main Beam and the Aperture Transform

The numerator `sin(Nψ/2)` oscillates `N` times faster than the denominator and vanishes at `ψ = 2πq/N`. Where the denominator does not vanish too, these are the nulls, at

    sin θ − sin θ₀ = q λ/(N d),     q = ±1, ±2, …

The main beam lies between `q = ±1`, so its null-to-null width in `sin θ` is `2λ/(Nd)`, and `Nd` is the array's length, its *aperture*. A longer aperture gives a narrower beam in exact proportion, just as light through a slit of width `D` spreads into a central fringe of half-width `λ/D`.

[§2.2.1](02-antennas-propagation.md#221-the-line-aperture) found that a uniform line aperture of length `D` has the pattern `sin(πu)/(πu)` with `u = (D/λ) sin θ`, the Fourier transform of its illumination. An array is that aperture *sampled* at the element positions. For small `ψ`, `N sin(ψ/2) ≈ Nψ/2`, and

    AF ≈ sinc(N d (sin θ − sin θ₀)/λ),     sinc x = sin(πx)/(πx),

the pattern of a continuous aperture of length `Nd`. Near the main beam the two are indistinguishable; far from it they part, because the transform of a sampled aperture is periodic.

**Example 10.5** (The array against the continuous aperture). The program tabulates both patterns at the half-power point, the first null, the first sidelobe peak, two points midway between later nulls, and `u = λ/d = 2`:

```text
--- Example 10.5: The array against the continuous aperture
  sin(th) - sin(th0)   array AF     sinc(N d u)   (aperture of length N d)
     0.05546        +0.70711     +0.70621
     0.12500        +0.00000     +0.00000
     0.17902        -0.22012     -0.21723
     0.43750        -0.09852     -0.09095
     0.93750        -0.06280     -0.04244
     2.00000        -1.00000     -0.00000
```

At the half-power point they differ in the fourth decimal, and both have their first null at `λ/(Nd) = 1/8`. The array's sidelobes are higher, and increasingly so: at `u = 0.9375` its sidelobe is 48 % larger in amplitude. At `u = 2`, `ψ = 2π`, every element is again in phase with its neighbour and the array factor returns to full magnitude, where the continuous aperture has nothing. This periodic copy is the grating lobe of [§10.2.3](#1023-grating-lobes), the price of sampling. (Its sign is −1 because the phase reference, the centre of an even-length array, sits half a spacing from the nearest element; only `|AF| = 1` matters.)

#### Weights as a Window

Give element `m` a real amplitude weight `w_m` as well as its steering phase:

    AF(ψ) = Σ_m w_m e^{i(m − (N−1)/2)ψ} / Σ_m w_m.

Up to the centring phase, this is the discrete-time Fourier transform of the weights at the "frequency" `ψ`: the weights are a window and the beam is its spectrum. The python-audio course's account of windows and leakage carries over:

| Time-domain spectral analysis | Linear array |
|---|---|
| sample index `n`, interval `T` | element index `m`, spacing `d` |
| frequency `f` | `sin θ / λ` |
| window `w[n]` | amplitude taper `w_m` |
| leakage / mainlobe width | sidelobes / beamwidth |
| aliasing above `1/(2T)` | grating lobes when `d > λ/2` |
| record length `NT` | aperture `Nd` |

A window's transform is computed fastest by a zero-padded FFT. The module's `array_peak_sidelobe_db(weights, oversample=64)` takes a `64N`-point FFT of the weights, normalizes by the peak, walks down the main beam until the pattern starts to rise (the first null), and returns the largest value beyond it in dB. Walking down the beam, rather than cutting at a fixed angle, makes it work for tapers whose main beams have different widths.

**Example 10.6** (The array factor as a DFT of the weights). With 16 Hamming weights, the program compares the 1024-point FFT with `array_factor`; bin `k` is `ψ = −2πk/1024`, the minus sign coming from the FFT's `e^{−i…}` kernel:

```text
--- Example 10.6: The array factor as a DFT of the weights
Hamming weights on 16 elements, FFT zero-padded to 1024 points:
  max | |FFT_k|/sum(w) - |AF(psi_k)| | over 14 bins = 2.8e-16
  peak sidelobe from the FFT: -39.37 dB (uniform: -13.15 dB)
```

The magnitudes agree to rounding, and a dense direct scan of the weighted sum confirms the −39.37 dB to 0.01 dB. It is not the −42.68 dB that [§6.3.1](06-pulse-compression.md#631-sidelobes-and-tapers) found for the continuous Hamming taper: sixteen samples of a taper are not the taper itself, a theme that returns in Example 10.19.

#### Exercises

**Exercise 10.3.** Number the elements `m = 0, …, N − 1` from one end, so that the steering vector is `e^{i m kd sin θ}`. Show that the array factor changes only by a phase factor, and find it.

<details><summary>Answer</summary>

Each term gains the factor `e^{i(N−1)ψ/2}`, the same for all `m`, so `AF_end = e^{i(N−1)ψ/2} AF_centre`. The magnitude, and so the beam, is unchanged. The phase rotates with `ψ`, which is why a plot of `Re AF` looks erratic with end referencing.

</details>

**Exercise 10.4.** How many nulls does the unsteered 16-element half-wavelength array have in visible space (`|sin θ| ≤ 1`), and where are they?

<details><summary>Answer</summary>

With `θ₀ = 0` and `d = λ/2` the nulls are at `sin θ = q/8` for `q = ±1, …, ±8` (multiples of 16 would be peaks). All 16 are visible; `q = ±8` sits at endfire. Between them lie `N − 2 = 14` sidelobes.

</details>

### 10.1.3 Phase Shift versus Time Delay

The steering phase `−k x_m sin θ₀` contains `k = 2πf/c`. A phase shifter set for one frequency is therefore wrong at every other, and a pulse of bandwidth `B` spans `f₀ ± B/2`.

#### Beam Squint

Set the phases at `f₀`. At another frequency `f` the contributions are in phase where `k sin θ = k₀ sin θ₀`, so

    sin θ_peak = (f₀/f) sin θ₀,     Δθ ≈ −(Δf/f₀) tan θ₀,

the second form for small `Δf = f − f₀`, from `cos θ Δθ = −(Δf/f₀) sin θ₀`. The beam *squints*, toward broadside at higher frequencies and away at lower ones. At broadside there is no squint at all, since all steering phases are zero. A true time delay `τ_m = x_m sin θ₀/c` does not squint: its phase `2πfτ_m` scales with frequency automatically. Phase steering is a single-frequency imitation of a delay.

**Example 10.7** (Beam squint of a phase-steered X-band array). Sixteen half-wavelength elements at 10 GHz, phase-steered to 30° at 10 GHz. The program maximizes the element-by-element sum at ±5 % and compares with `arcsin((f₀/f) sin θ₀)` and the linear rule:

```text
--- Example 10.7: Beam squint of a phase-steered X-band array
16 elements, d = lambda/2 at 10 GHz (1.4990 cm), phase-steered to 30 deg at 10 GHz
   f (GHz)   beam peak    squint    linear rule -(df/f0) tan(th0)   |AF(30 deg)|
     9.50     31.757 deg  +1.757 deg  +1.654 deg                    0.9357
    10.00     30.000 deg  +0.000 deg  +0.000 deg                    1.0000
    10.50     28.437 deg  -1.563 deg  -1.654 deg                    0.9357
```

A ±5 % change moves the beam about ±1.6°, a fifth of the 7.35° beamwidth at 30° ([§10.2.1](#1021-beamwidth-in-sin-θ-and-in-angle)). The exact squint is larger on the low side, because `1/f` is convex. A target at 30° now sits off the peak: `|AF| = 0.9357`, −0.58 dB one way, at both band edges.

#### True Time Delay and the Bandwidth Limit

The last column of Example 10.7 is symmetric for a reason. Toward `θ₀`, the steered phase difference between neighbours at frequency `f` is exactly

    ψ(θ₀; f) = 2π (f − f₀) d sin θ₀ / c,

so the gain toward the target is the Dirichlet kernel in the variable `Δf`. It falls to half power where `Nψ/2 ≈ 1.392` (Example 10.9), which gives the half-power band

    B_3dB = 0.886 / T_fill,     T_fill = N d sin θ₀ / c,

where `T_fill` is the *aperture fill time*, the time a wavefront from `θ₀` takes to sweep across the array. A phase-steered array works while the signal hardly changes during that crossing: the compressed pulse, of width `1/B`, must be long compared with `T_fill`.

**Example 10.8** (The bandwidth limit of phase steering). The program finds the 3 dB band of the 16-element array at 30° by root-finding on the element sum, then evaluates a 2 m X-band array at 45°:

```text
--- Example 10.8: The bandwidth limit of phase steering
16 elements at 30 deg: fill time N d sin(th0)/c = 400.00 ps
  band over which |AF(30 deg)|^2 >= 1/2: 2.2185 GHz (0.886/T_fill = 2.2150 GHz)
a 2 m X-band array (133 elements) at 45 deg: fill time 4.7173 ns, 3 dB band 187.8 MHz
  a 500 MHz waveform (range resolution c/2B = 0.300 m) needs true time delay
```

The small array's band, 22 % of the carrier, agrees with `0.886/T_fill` to 0.16 % (0.886 is a large-`N` constant). The 2 m array's fill time at 45° is 4.7 ns and its band only 188 MHz; a 500 MHz waveform chosen for 0.3 m resolution, as in [Chapter 6](06-pulse-compression.md), would lose gain at its band edges. Such arrays use true time delay, at least on subarrays: phase shifters on the elements, switched delay lines on groups of them. "Band edges at half power" is generous; a designer who wants them within 1 dB keeps `B T_fill` nearer 0.5.

#### Exercises

**Exercise 10.5.** A phase-steered array points to 45° at `f₀`. Where does the beam point at `1.05 f₀`? Compare with the linear rule.

<details><summary>Answer</summary>

`sin θ = sin 45°/1.05 = 0.67344`, so `θ = 42.333°`, a squint of −2.667°. The linear rule gives `−0.05 tan 45° = −0.05 rad = −2.865°`; it overestimates the squint on the high side, by more as `tan θ₀` grows.

</details>

**Exercise 10.6.** For the 16-element X-band array steered to 30° with true time delay, what delay does the last element need relative to the first? How many carrier cycles is that, and what does a phase shifter apply instead?

<details><summary>Answer</summary>

`15 d sin 30°/c = 375.00 ps`, which is 3.75 periods at 10 GHz. A phase shifter applies only the fraction, `0.75 × 360° = 270°`; it cannot tell 3.75 cycles from 0.75 at `f₀`. At another frequency the 3 dropped whole cycles become `3f/f₀` cycles, not a whole number. That dropped part is the squint.

</details>
