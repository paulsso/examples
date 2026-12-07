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

## 10.2 Beamwidth, Scan Loss and Grating Lobes

A fixed array looks at a target at 60° through an aperture foreshortened to half its length. The beam widens and becomes lopsided, the gain falls, and if the elements are too far apart a second main beam appears.

### 10.2.1 Beamwidth in sin θ and in Angle

The array factor depends on angle only through `ψ = kd(sin θ − sin θ₀)`. In `u = sin θ` the beam has one fixed shape that slides along the axis as `θ₀` changes; the notebook's first plot shows three steered beams collapse onto one curve.

#### The Half-Power Width in sin θ

The *half-power beamwidth* (HPBW) is the width between the two points where `|AF|²` has fallen to one half, −3 dB. For the continuous aperture of [§2.2.1](02-antennas-propagation.md#221-the-line-aperture) these lie at `sinc² u = 1/2`; with `x = πu`, the root of `sin x / x = 1/√2` is `x = 1.39156`, so the width is `2x/π = 0.886` in units of `λ/D`. For the array, the root `ψ_h` of `sin(Nψ/2)/(N sin(ψ/2)) = 1/√2` tends to `2 × 1.39156/N`, and with `ψ = 2π(d/λ)Δu` the width in sine space is

    Δu = 2ψ_h / (2π d/λ) ≈ 0.886 λ/(N d),

the same constant as for the slit.

**Example 10.9** (Where 0.886 comes from). The program finds both roots by Brent's method:

```text
--- Example 10.9: Where 0.886 comes from
root of sin(x)/x = 1/sqrt(2): x = 1.39156; 2x/pi = 0.8859
N = 16 Dirichlet kernel: half power at psi = 0.174239, N psi/2 = 1.39391
  half-power width in sin(theta): du = 0.110924, against 0.886/(N d) = 0.110750
```

For 16 elements the root sits 0.17 % above the continuous value, and the exact width is 0.16 % wider than the rule.

#### Scan Broadening

Near the beam centre `du = cos θ dθ`, so a fixed `Δu` corresponds to

    θ_3dB ≈ 0.886 λ / (N d cos θ₀).

The beam broadens as `1/cos θ₀` because, seen from `θ₀`, the array of length `Nd` appears foreshortened to `Nd cos θ₀`. Tilt a torch toward a wall and its round spot stretches; the array's beam does the same. The exact edges are the directions whose sines differ from `sin θ₀` by `±Δu/2`:

    θ_3dB = arcsin(sin θ₀ + Δu/2) − arcsin(sin θ₀ − Δu/2).

The module's `array_beamwidth(weights, d_over_lambda, theta0)` assumes no formula: on each side it steps outward in `sin θ` by `0.05λ/(Nd)` until `|AF|²` drops below one half, then root-finds `|AF|² − 1/2` within that step. The stepping makes it work for any taper.

**Example 10.10** (Scan broadening of the 16-element beam). The exact width, the arcsine mapping, and the `1/cos θ₀` rule:

```text
--- Example 10.10: Scan broadening of the 16-element beam
  scan   exact HPBW    arcsin mapping   0.886 lambda/(N d cos th0)   rule/exact
    0    6.359 deg     6.359 deg         6.346 deg                  0.9979
   30    7.349 deg     7.349 deg         7.327 deg                  0.9971
   45    9.025 deg     9.025 deg         8.974 deg                  0.9943
   60   12.993 deg    12.993 deg        12.691 deg                  0.9767
```

The root-finder and the arcsine mapping agree to `10⁻⁹` rad, confirming that the pattern is a pure translation in `sin θ`. The rule is good to 0.3 % out to 30°; at 60° it is 2.3 % narrow (the exact beam is 2.4 % wider), because the arcsine curves away from its tangent across the beam. A 6.4° beam at broadside becomes 13° at 60°, halving the angular accuracy.

#### The Lopsided Beam at Large Scan

The arcsine's slope `1/√(1 − u²)` grows toward `u = 1`, so the outer half of the beam, nearer endfire, is stretched more than the inner half. If `sin θ₀ + Δu/2 > 1` the outer edge does not exist at all: the pattern never falls to half power before endfire.

**Example 10.11** (The lopsided beam at large scan). Both edges of the beam steered to 60°, checked by the independent element sum, and the scan at which the outer edge reaches 90°:

```text
--- Example 10.11: The lopsided beam at large scan
steered to 60 deg: half-power edges at 54.151 and 67.144 deg
  inner half-width 5.849 deg, outer half-width 7.144 deg
the outer edge reaches endfire at a scan of 70.83 deg
array_beamwidth at 75 deg raises ValueError: True
```

At 60° the outer half is 22 % wider than the inner, and the midpoint of the edges, 60.65°, is not the beam's peak. Beyond 70.83° there is no outer edge, and `array_beamwidth` raises a `ValueError` rather than return a meaningless number. Practical arrays limit their scan to about ±60°, for this reason and the next.

#### Exercises

**Exercise 10.7.** Compute the broadside HPBW of a 64-element half-wavelength array with `array_beamwidth` and compare it with `0.886λ/(Nd)`. Why is the agreement better than for 16 elements?

<details><summary>Answer</summary>

Both give 1.5864°, agreeing to better than 0.1 %. With more elements the main beam occupies a smaller `ψ`, where `N sin(ψ/2) ≈ Nψ/2`, so the half-power root approaches the sinc root 1.39156.

</details>

**Exercise 10.8.** At what scan does the `1/cos θ₀` rule predict a beam twice as wide as at broadside? What does the exact calculation give there?

<details><summary>Answer</summary>

`cos θ₀ = 1/2`, so 60°. The exact ratio is `12.993/6.359 = 2.043`, slightly more than double, consistent with the rule being 2.3 % narrow at 60°.

</details>

### 10.2.2 Scan Loss and the Element Pattern

The foreshortening that widens the beam also lowers its gain.

#### The Projected Aperture

[§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity) related gain to effective area, `G = 4πA_e/λ²`. Seen from `θ₀`, an array of area `A` presents the projected area `A cos θ₀`. An ideal element, one that adds nothing beyond its share of the aperture, therefore has the power pattern `cos θ`, and

    G(θ₀) = G(0) cos θ₀,     scan loss = 10 log₁₀ cos θ₀  dB (one way),

which is −3.01 dB at 60°. The loss and the broadening are two faces of one fact: in the scan plane the beam widens as `1/cos θ₀`, in the other plane it does not, so the solid angle it fills grows as `1/cos θ₀` and the directivity falls as `cos θ₀`. The product `θ_3dB cos θ₀` stays nearly constant.

Real elements are worse. Mutual coupling changes each element's impedance as the array scans, and a patch over a ground plane has its own pattern; a common model is `cos^{1.5} θ`. The module's `scan_loss_db(theta0, exponent)` returns `exponent × 10 log₁₀ cos θ₀`.

**Example 10.12** (Scan loss of the projected aperture). The one-way loss for the ideal and the `cos^{1.5}` element, and the product `θ_3dB cos θ₀`:

```text
--- Example 10.12: Scan loss of the projected aperture
  scan    cos(th0)   one-way loss, cos element   cos^1.5 element
    0    1.0000         0.00 dB                   0.00 dB
   30    0.8660        -0.62 dB                  -0.94 dB
   45    0.7071        -1.51 dB                  -2.26 dB
   60    0.5000        -3.01 dB                  -4.52 dB
   70    0.3420        -4.66 dB                  -6.99 dB
  HPBW x cos(th0): 6.359 deg at 0, 6.364 deg at 30
```

The loss stays under 1 dB to 30° and steepens beyond 45°; at 70° the `cos^{1.5}` element loses 7 dB one way. The product `θ_3dB cos θ₀` is constant to 0.1 % from 0° to 30°.

#### Scan Loss in the Radar Equation

A monostatic array transmits and receives, and the radar equation of [§1.3.1](01-radar-equation.md#131-following-the-power), `SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L)`, contains the gain squared. The one-way loss is paid twice: 6.02 dB at 60° for an ideal element. The maximum range scales as `SNR^{1/4}`, so `R_max(θ₀) = R_max(0) (cos θ₀)^{1/2}`.

**Example 10.13** (Scan loss in the radar equation). [§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range)'s S-band radar (1 MW, 40 dBi, 3 GHz, a 1 m² target, 1 MHz, 3 dB noise figure, 6 dB losses) with its required single-pulse SNR of 13.2 dB, the gain reduced by the ideal scan loss and passed to `max_detection_range`:

```text
--- Example 10.13: Scan loss in the radar equation
Chapter 1 radar (1 MW, 40 dBi, 3 GHz, 1 m^2, B = 1 MHz, F = 3 dB, L = 6 dB), SNR 13.2 dB:
  broadside: R_max = 165.89 km
  scanned to 30 deg: G = 39.38 dBi, two-way loss 1.25 dB, R_max = 154.38 km (0.9306 x)
  scanned to 45 deg: G = 38.49 dBi, two-way loss 3.01 dB, R_max = 139.50 km (0.8409 x)
  scanned to 60 deg: G = 36.99 dBi, two-way loss 6.02 dB, R_max = 117.30 km (0.7071 x)
```

At 60° the radar sees about 30 % less far, and the ratios are exactly `√cos θ₀`. A single face covers its sector unevenly, which is why ship-borne and missile-defence radars use three or four faces of about ±45° to ±60° each, or spend more pulses on beams far from broadside to win the loss back by integration ([§4.4](04-noise-detection.md#44-integrating-several-pulses)).

#### Exercises

**Exercise 10.9.** With a `cos^{1.5} θ` element pattern, what is the two-way scan loss at 60°, and by what factor does the maximum range fall?

<details><summary>Answer</summary>

`2 × 1.5 × 10 log₁₀ 2 = 9.03 dB`. The range scales as `10^{−9.03/40} = (1/2)^{0.75} = 0.5946`: the radar of Example 10.13 would see only 98.6 km at 60°.

</details>

**Exercise 10.10.** For an ideal element, at what scan has the maximum range fallen to 90 % of its broadside value?

<details><summary>Answer</summary>

`√cos θ₀ = 0.9` gives `cos θ₀ = 0.81`, `θ₀ = 35.90°`.

</details>

### 10.2.3 Grating Lobes

[§10.1.2](#1012-the-geometric-series-and-its-closed-form) found that the array factor repeats: at `ψ = 2π` every element is again in phase with its neighbour, and the full main beam reappears. Whether that copy lands in real space depends on the spacing.

#### Spatial Aliasing

The array factor is periodic in `ψ` with period `2π`, since shifting `ψ` by `2π` multiplies every term by the same factor `±1`. Wherever `ψ = 2πq`, `q ≠ 0`, a complete copy of the main beam appears, at

    sin θ_g = sin θ₀ + q λ/d,     q = ±1, ±2, …

These *grating lobes* are not sidelobes: they have the full gain of the main beam, and a target in one is detected as well as in the main beam and reported at the wrong angle.

The cause is sampling. An array samples the aperture every `d` and cannot tell phase ramps apart that differ by `2π` per element. In time this is aliasing; in slow time it is Doppler folding and the blind speeds of [§8.1.3](08-doppler-processing.md#813-slow-time-aliasing-and-blind-speeds), the strobe-lit wagon wheel that seems to stand still. In optics it is the diffraction grating, whose orders obey `d sin θ = nλ` (the quantum mechanics book, §1.3.2, uses the same equation for electron diffraction from a crystal). A widely spaced array *is* a diffraction grating, and the grating lobes are its higher orders.

**Example 10.14** (A grating lobe at 0.7 wavelength spacing). Space the 16 elements 0.7λ apart and steer to 45°. `grating_lobe_directions(d_over_lambda, theta0)` lists every `θ_g` in visible space, and the program checks the element sum there:

```text
--- Example 10.14: A grating lobe at 0.7 wavelength spacing
d = 0.7 lambda steered to 45 deg: grating lobes at -46.18 deg
  psi there = -2.000000 pi, |AF| = 1.000000
  grating-free scan limit for 0.7 lambda: 25.38 deg
```

With `q = −1`, `sin θ_g = 0.70711 − 1/0.7 = −0.72146`, or −46.18°: a target there is received with exactly the gain of one at +45°. The `q = +1` copy would need `sin θ = 2.13`. Directions with `|sin θ| > 1` form *invisible space*: the formula extends there, but no wave travels that way.

#### The Grating-Free Condition

To keep every grating lobe invisible for scans up to `|θ₀|`, the nearest one, on the opposite side (`q = −sign θ₀`), must stay beyond 1: `λ/d − |sin θ₀| ≥ 1`, or

    d ≤ λ / (1 + |sin θ₀|).

Broadside alone allows `d ≤ λ`; scanning to endfire requires `d ≤ λ/2`. Half-wavelength spacing is the *spatial Nyquist rate*, two samples per wavelength of the aperture field, as two samples per period is the Nyquist rate in time. The module's `max_scan_without_grating_lobes(d_over_lambda)` returns `arcsin(λ/d − 1)`: `π/2` for `d ≤ λ/2`, 0 at `d = λ`, and NaN for `d > λ`, where even the broadside beam has grating lobes.

**Example 10.15** (Spacing against grating-free scan). The program evaluates six spacings and confirms, for each finite limit, that no lobe is visible just inside it:

```text
--- Example 10.15: Spacing against grating-free scan
  d/lambda   largest grating-free scan
   0.50      90.00 deg
   0.55      54.90 deg
   0.70      25.38 deg
   0.80      14.48 deg
   1.00      0.00 deg
   1.20      none (lobes even at broadside)
```

The limit falls steeply. Ten per cent above λ/2 already restricts the scan to ±55°, and 0.7λ allows only ±25°: the 45° steer of Example 10.14 was outside the safe range, which is why its grating lobe appeared.

#### Elements versus Scan

Why not always use λ/2? Every element costs a transmit/receive module. A square grid of spacing `d` fills an area `A` with `A/d²` elements; with `A = Gλ²/(4π)` from [§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity) and `d = λ/(1 + sin θ_max)`,

    N_el = G (1 + sin θ_max)² / (4π),

which is `G/π` at `d = λ/2`. The scan requirement sets the element count, and the count sets the cost.

**Example 10.16** (Elements of a 40 dBi array). Chapter 1's 40 dBi gain at 3 GHz as a square-grid planar array:

```text
--- Example 10.16: Elements of a 40 dBi array
40 dBi at 3 GHz: aperture G lambda^2/(4 pi) = 7.947 m^2
  scan req.   max spacing d/lambda   elements A/d^2
  endfire     0.5000                    3183
  +-60 deg    0.5359                    2771
  +-45 deg    0.5858                    2319
  +-30 deg    0.6667                    1790
```

At half-wavelength spacing the 7.947 m² aperture of [§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity) needs 3,183 elements. A face that scans only ±60° saves 13 % of them, a ±30° face 44 %: another reason multi-face radars give each face a narrower sector.

#### Exercises

**Exercise 10.11.** Derive `d ≤ λ/(1 + |sin θ₀|)` from `sin θ_g = sin θ₀ + qλ/d`. Up to what scan is a 0.6λ array free of grating lobes?

<details><summary>Answer</summary>

The nearest grating lobe, `q = −sign(θ₀)`, sits at `|sin θ_g| = λ/d − |sin θ₀|`, which must stay beyond 1. For `d = 0.6λ`, `|sin θ₀| ≤ 1/0.6 − 1 = 2/3`, so `θ₀ ≤ arcsin(2/3) = 41.81°`.

</details>

**Exercise 10.12.** A 77 GHz automotive radar must steer over ±60° without grating lobes. What is the largest spacing, in wavelengths and in millimetres?

<details><summary>Answer</summary>

`d ≤ λ/(1 + sin 60°) = 0.5359λ`, which with `λ = 3.8934 mm` is 2.086 mm.

</details>

**Exercise 10.13.** A linear array has `d = λ`. Where are its grating lobes at broadside, and why are they a problem?

<details><summary>Answer</summary>

`sin θ_g = ±1`: the lobes sit at ±90°, at endfire, with full gain. Anything along the array's axis is received as strongly as in the main beam, and the slightest scan brings a lobe into visible space. The element pattern, weak at endfire, softens them but does not remove them.

</details>

## 10.3 Sidelobes, Tapers and Monopulse

The main beam decides where the radar looks; the sidelobes decide what else it hears. Amplitude tapers lower them, at a price [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper) has taught us to expect, and the two halves of the array measure an echo's angle within the beam from one pulse.

### 10.3.1 Sidelobes and Tapers

The Dirichlet kernel's sidelobes are too high for a radar: a large target in a sidelobe can outshine a small one in the main beam. The cure is the one used for range sidelobes and spectral leakage, weights that fall smoothly toward the ends of the array.

#### The Uniform Array's Sidelobes

Between the nulls at `ψ = 2πq/N` lie sidelobes of alternating sign; the first and highest sits roughly midway between the first and second nulls. For a long array it tends to the sinc's first sidelobe, where `d(sin x/x)/dx = 0`, that is `tan x = x`, at `x = 4.4934`. There `|sin x/x| = 0.2172`, or −13.26 dB. A finite array is slightly worse, since its sidelobes are higher than the aperture's (Example 10.5). For a radar the figure that matters is the *two-way* sidelobe: a target in a sidelobe is illuminated at the sidelobe level and heard at it again, so its echo power scales as `|AF|⁴`, twice the one-way level in dB.

**Example 10.17** (Sidelobes of the uniform array). The program measures the peak sidelobe of 16 and 1,024 uniform elements with `array_peak_sidelobe_db`, checks the first against a direct maximization of the Dirichlet kernel between its first two nulls and the second against the `tan x = x` limit, and asks how bright a 1,000 m² ship (30 dBsm) in that sidelobe appears:

```text
--- Example 10.17: Sidelobes of the uniform array
peak sidelobe: N = 16 -13.15 dB, N = 1024 -13.26 dB, sinc limit -13.26 dB
  N = 16: first sidelobe at N psi/2 = 4.4993 (continuous: tan x = x at 4.4934)
  two-way (transmit and receive) sidelobe: -26.30 dB
  a 1000 m^2 ship in that sidelobe echoes like 2.35 m^2 in the main beam
```

The −13.26 dB is a large-`N` limit; sixteen elements give −13.15 dB. Two ways the sidelobe is −26.30 dB, and the ship echoes like a 2.35 m² target, a small aircraft, in the main beam. That is why every surveillance array is tapered.

#### The Taylor Taper

A smoother window has lower sidelobes; the question is which one. Taylor (1955) answered it for line sources. He moved the first few nulls of the uniform pattern outward so that the near sidelobes sit at a prescribed level, and left the far nulls in place so that the far sidelobes keep decaying like the sinc's. Two parameters define the taper: the design sidelobe level and `n̄`, the number of sidelobes held near it. The Dolph–Chebyshev array, which holds *all* sidelobes equal, has the narrowest beam for a given peak sidelobe, but its weights rise at the very edge of the array and are sensitive to errors; Taylor gives up a little beamwidth for smooth weights. The module's `taylor_weights(n, sll_db, nbar)` samples SciPy's Taylor window with `norm=False`, which has unit mean.

**Example 10.18** (A Taylor taper on 16 elements). The −30 dB, `n̄ = 5` taper, its peak sidelobe, its beamwidth by `array_beamwidth`, and its efficiency (defined next):

```text
--- Example 10.18: A Taylor taper on 16 elements
weights (elements 0-7; 8-15 mirror them):
  0.401 0.504 0.690 0.918 1.141 1.330 1.469 1.545
  mean 1.000, peak 1.545, edge/peak 0.260
peak sidelobe -30.01 dB, HPBW 8.049 deg (1.266 x uniform), efficiency 0.8553, taper loss 0.68 dB
```

The edge elements carry a quarter of the centre amplitude. The sidelobes are down to −30.01 dB, 17 dB below uniform, so the two-way sidelobe is −60 dB. The price is a beam 26.6 % wider (8.049° against 6.359°) and 0.68 dB of SNR. The beam widens because the weak outer elements make the array behave like a shorter one.

#### Taper Efficiency as an SNR

Apply real weights `w_m` after steering. The signal, of amplitude `s` on every element, adds to `s Σw`; independent noise of power `σ²` adds in power to `σ² Σw²`. So

    SNR = |Σw|² |s|² / (σ² Σw²) = η · N|s|²/σ²,     η = |Σw|² / (N Σw²).

The *taper efficiency* `η` is the fraction of the uniform array gain the taper keeps. Cauchy–Schwarz gives `η ≤ 1`, with equality only for equal weights: uniform weights are the matched filter for a plane wave in white noise, and any taper deliberately mismatches. This is the bound of [§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound) and the window loss of [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper), now in space. It depends only on the shape of the weights, not their scale. The module computes it in `array_taper_efficiency(weights)`.

**Example 10.19** (Taper efficiency is an SNR). Four tapers on 16 elements; for each, `η` is checked against the output SNR of the tapered beam in unit white noise from `output_sinr`, divided by `N`:

```text
--- Example 10.19: Taper efficiency is an SNR
  taper            peak sidelobe   HPBW        efficiency   loss     SNR of beam / N
  uniform           -13.15 dB     6.359 deg  1.0000       0.00 dB   1.0000
  Taylor -30, 5     -30.01 dB     8.049 deg  0.8553       0.68 dB   0.8553
  Taylor -40, 5     -38.86 dB     8.937 deg  0.7689       1.14 dB   0.7689
  Hamming           -39.37 dB     9.739 deg  0.7008       1.54 dB   0.7008
  Taylor -40 dB, nbar = 5: peak sidelobe -38.86 dB on 16 elements, -40.05 dB on 32
```

Lower sidelobes cost beamwidth and SNR together, the three-way trade [Chapter 6](06-pulse-compression.md#63-weighting-no-free-lunch) found for range sidelobes. Two further lessons hide in the table. The −40 dB Taylor design reaches only −38.86 dB on 16 elements: it is designed for a continuous aperture, and 16 samples change its transform most where the design asks for very low sidelobes; on 32 elements it meets its target. And Hamming, at a similar sidelobe level, is wider and loses 0.4 dB more than the Taylor taper designed for this trade.

On transmit, identical power amplifiers usually run at full power, because tapering the transmit power wastes amplifier capacity. The taper is then applied on receive only, where it is free in a digital beamformer, and the two-way pattern is the uniform transmit pattern times the tapered receive pattern (Exercise 10.14).

#### Exercises

**Exercise 10.14.** With the −30 dB Taylor taper on transmit and receive, what is the two-way peak sidelobe, and how large does the ship of Example 10.17 appear? What if the taper is used on receive only?

<details><summary>Answer</summary>

Two ways, `2 × (−30.01) = −60.01 dB`, and the ship's 30 dBsm becomes `0.00100 m²`. Receive-only tapering is much worse than the naive sum `−13.15 − 30.01 = −43.16 dB` suggests, because the two patterns' lobes do not line up: just past the uniform beam's first null, at `sin θ = 0.1465`, the uniform pattern is near its first sidelobe while the wider Taylor beam is still on its main lobe. The program finds the two-way peak sidelobe there, at −33.16 dB, and the ship appears as 0.48 m².

</details>

**Exercise 10.15.** The continuous Hamming taper `0.54 + 0.46 cos(2πx)` on `|x| ≤ 1/2` has efficiency `0.54²/(0.54² + 0.46²/2)`. Evaluate it and compare with Chapter 6. Why does `np.hamming(16)` give 0.7008?

<details><summary>Answer</summary>

`0.2916/0.3974 = 0.7338`, a loss of 1.34 dB, as [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper) found for the chirp's Hamming weighting. `np.hamming(N)` samples the window on points that *include* both ends, where the weight is only 0.08; with 16 samples the two low end samples lower `Σw` more than `Σw²`. As `N` grows the efficiency approaches 0.7338, as the program checks at 4,001 points.

</details>

### 10.3.2 Monopulse

The beam says a target is somewhere within a few degrees; a tracking radar needs a small fraction of that. Scanning the beam from side to side and comparing echoes is fooled by a target whose echo fluctuates from pulse to pulse (the Swerling targets of [§3.4](03-radar-cross-section.md#34-fluctuating-targets-and-the-swerling-models)). *Monopulse* compares two simultaneous beams on the same pulse, so the fluctuation cancels.

#### Sum and Difference Beams

Split the array into its left half (elements `0 … N/2 − 1`) and right half, steer both to `θ₀`, and form

    Σ = R + L,     Δ = R − L.

`Σ` is the ordinary beam. `Δ` is zero on boresight, where the halves cancel, and grows with opposite signs on either side. Each half is a uniform `N/2`-element array with the same factor `A(ψ)` about its own centre, and the half-centres sit at `±Nd/4`, so `R = A e^{iNψ/4}` and `L = A e^{−iNψ/4}`. Then `Σ = 2A cos(Nψ/4)`, `Δ = 2iA sin(Nψ/4)`, and

    Δ/Σ = i tan(Nψ/4).

The ratio is purely imaginary (a real part flags a corrupted measurement), zero on boresight, odd in the offset, and independent of the echo's amplitude and phase, which cancel. One pulse is enough. The module's `monopulse_ratio(theta, n, d_over_lambda, theta0)` sums the halves explicitly, so the closed form is a check, not an assumption.

**Example 10.20** (Sum and difference beams). A target 0.5° off broadside, the same echo scaled by `0.3 e^{1.1i}`, and the mirror target at −0.5°:

```text
--- Example 10.20: Sum and difference beams
target 0.5 deg off broadside: Delta/Sigma = +0.0e+00 +0.110103 i
  i tan(N psi/4) = 0.110103 i
  echo scaled by 0.3 e^(1.1 i): Delta/Sigma = +2.6e-17 +0.110103 i
  target at -0.5 deg: Im Delta/Sigma = -0.110103
```

The weaker, phase-shifted echo gives the same ratio to rounding, and the mirror target its negative. A ratio of two beams formed at the same instant reads the geometry and ignores the echo strength.

#### Inverting the Ratio

The angle follows by inverting the tangent, `ψ = (4/N) arctan(Im Δ/Σ)` and `sin θ = sin θ₀ + ψ/(2πd/λ)`, as in `monopulse_angle(ratio, n, d_over_lambda, theta0)`. The inversion is unique while `|Nψ/4| < π/2`, between the sum beam's first nulls. Near boresight (`θ₀ = 0`), `Im Δ/Σ ≈ (N/4)(2πd/λ) θ`, with the *monopulse slope* `(N/4)(2πd/λ)` per radian.

**Example 10.21** (Inverting the monopulse ratio). The slope, the inversion for thirteen offsets from −3° to 3°, the edge of the unambiguous region, and the linear rule at 3°:

```text
--- Example 10.21: Inverting the monopulse ratio
slope at boresight: d(Im Delta/Sigma)/d(theta) = 12.5664 per rad = 0.2193 per deg
max |recovered - true| over -3..3 deg: 1.4e-17 rad
the ratio is monotonic out to the sum-beam null, 7.181 deg (1.129 HPBW)
linear rule at 3 deg: Im = 0.6580, exact 0.7724
```

The slope is `4π` per radian, confirmed by a central difference, and the inversion is exact to rounding. The ratio is unambiguous out to ±7.18°, a little beyond a full beamwidth on either side. At 3° the linear rule is already 15 % low, so a tracker should use the arctangent, as `monopulse_angle` does, or a calibrated curve.

#### Angle Accuracy in Noise

Let each element add independent noise of power `σ²`. The `Σ` and `Δ` channels each collect noise of power `Nσ²`, and the two noises are uncorrelated: `E[(n_R + n_L)(n_R − n_L)*] = E|n_R|² − E|n_L|² = 0`. For a target on boresight the signal part of `Δ` vanishes and `Σ ≈ Ns`, so `Im Δ/Σ ≈ Im(n_Δ)/(Ns)`. The imaginary part of circular noise of power `Nσ²` has variance `Nσ²/2`, so the ratio has variance `1/(2 SNR_Σ)`, with `SNR_Σ = N|s|²/σ²` the sum-channel SNR. Dividing by the slope,

    σ_θ = 4 / (N k d √(2 SNR_Σ)) = θ_3dB / (1.392 √(2 SNR_Σ)),

the second form using `θ_3dB ≈ 0.886λ/(Nd)`; the 1.392 is the sinc root of Example 10.9. The error shrinks like `1/√SNR`, with the beamwidth setting the scale.

**Example 10.22** (Monopulse angle noise). 20,000 single-pulse measurements of a boresight target at a 20 dB sum-channel SNR, each inverted by `monopulse_angle`:

```text
--- Example 10.22: Monopulse angle noise
target on boresight, sum-channel SNR 20 dB, 20000 trials:
  rms angle error 0.3195 deg, predicted 4/(N k d sqrt(2 SNR)) = 0.3224 deg
  = 0.0502 of the 6.359 deg beamwidth; mean -0.0002 deg
  correlation of the sum and difference noises: 0.0033
```

The spread matches the first-order formula within 1 %, the remainder coming from the arctangent and the neglected noise on `Σ`. At 20 dB one pulse measures the angle to a twentieth of a beamwidth, without bias.

#### Exercises

**Exercise 10.16.** Show that `Δ/Σ = i tan(Nψ/4)` for a uniform array split into halves. Evaluate it for `N = 16`, `d = λ/2`, a target 1° off broadside, and invert it.

<details><summary>Answer</summary>

Each half is a uniform `N/2` array `A(ψ)` with phase centre at `±Nd/4`, so `Σ = 2A cos(Nψ/4)` and `Δ = 2iA sin(Nψ/4)`. At 1°, `ψ = π sin 1°` and `Im Δ/Σ = tan(4π sin 1°) = 0.2229`. Then `ψ = (4/N) arctan(0.2229)` and `sin θ = ψ/π` recover 1.000000°.

</details>

**Exercise 10.17.** What sum-channel SNR gives a single-pulse rms error of 0.1° for the 16-element half-wavelength array at boresight?

<details><summary>Answer</summary>

`SNR = (4/(N kd σ_θ))²/2`. With `kd = π` and `σ_θ = 1.745 mrad`, `SNR = 1039.4`, or 30.17 dB: ten dB more than Example 10.22 buys a factor `√10` in accuracy.

</details>

**Exercise 10.18.** A sequential-lobing tracker compares the echo in a beam squinted left on one pulse with the echo in a beam squinted right on the next. Why does it fail against a Swerling 2 target, where monopulse works?

<details><summary>Answer</summary>

A Swerling 2 echo changes independently from pulse to pulse, so a 3 dB drop in RCS between the two pulses looks exactly like an angle offset. Monopulse forms `Σ` and `Δ` from the same pulse; the echo amplitude is common to both and cancels in the ratio, leaving only the noise error of Example 10.22.

</details>

## 10.4 Adaptive Beamforming

A fixed taper lowers all sidelobes a little without knowing where the trouble is. A jammer, a transmitter that floods the radar's band with noise from one direction, is often far stronger than any taper can suppress. An array that measures the interference it receives can put a deep null on the jammer and leave the rest of the pattern almost untouched.

### 10.4.1 A Jammer in the Sidelobes

The interference is described by its covariance across the elements.

#### The Interference Covariance

At one instant the array delivers a *snapshot*, the vector `x` of its `N` element signals. With a target of amplitude `s` in the look direction, a jammer of amplitude `j` from `θ_J`, and receiver noise,

    x = s a + j v + n,     a = a(θ₀),   v = a(θ_J).

The jammer is noise-like, with power `E|j|² = Jσ²`, where `J` is its *jammer-to-noise ratio* (JNR) per element; the noise components are independent with power `σ²`. The *interference-plus-noise covariance* is

    R = E[(jv + n)(jv + n)ᴴ] = σ² I + J σ² v vᴴ,

with `ᴴ` the conjugate transpose; the cross terms vanish because jammer and noise are independent. Noise puts equal power on the diagonal; the jammer adds a rank-one matrix carrying its plane-wave phases. The module builds `R` in `interference_covariance(n, d_over_lambda, jammer_angles, jnr_db, noise_power)`, one such term per jammer.

Since `vᴴv = N`, `Rv = σ²(1 + JN) v`: the jammer's steering vector is an eigenvector with the large eigenvalue `σ²(1 + JN)`, and every vector orthogonal to `v` is an eigenvector with eigenvalue `σ²`. The interference occupies one direction of the `N`-dimensional snapshot space; the rest holds only noise. An adaptive array exploits exactly this.

**Example 10.23** (The covariance of a jammer). The 16-element half-wavelength array, a jammer at 20° with a JNR of 40 dB per element, unit noise:

```text
--- Example 10.23: The covariance of a jammer
jammer at 20 deg, JNR 40 dB per element (J = 10000), unit noise per element:
  eigenvalues of R: largest 160001.0 = 1 + J N, the other 15 equal 1.000000 .. 1.000000
  condition number 160001 (52.04 dB); trace 160016
```

One eigenvalue is the jammer power `10⁴` times the array gain 16, plus the noise; fifteen are exactly 1, and the program confirms that `a(20°)` is the top eigenvector. The condition number of 160,001 means, as the computational-physics book, §2.2.1, explains, that relative errors in solving `Rw = a` can be amplified up to that factor: about five of sixteen digits are at risk. That is far from trouble, and it is why the module solves the system by Cholesky factorization rather than forming an inverse.

#### Uniform Weights against the Jammer

The conventional beam `w = a/N` passes the target with unit gain, reduces the noise to `σ²/N`, and passes the jammer through its sidelobe with power `Jσ²|AF(θ_J)|²`:

    SINR = P_s / (σ²/N + J σ² |AF(θ_J)|²).

**Example 10.24** (Uniform weights against the jammer). Unit signal power and unit noise per element:

```text
--- Example 10.24: Uniform weights against the jammer
response of the broadside beam at 20 deg: -20.91 dB
output: signal 1, noise 1/N = 0.0625, jammer J AF^2 = 81.049
SINR -19.09 dB (without the jammer 12.04 dB)
```

The jammer leaks through with 81 times the signal power, and the SINR collapses from 12.04 dB to −19.09 dB, a 31 dB loss that no detection threshold can absorb. A taper cannot fix this; a deep null in one direction can.

#### Exercises

**Exercise 10.19.** Show that any `u` with `vᴴu = 0` is an eigenvector of `R = σ²I + Jσ² vvᴴ` with eigenvalue `σ²`. What does this mean for a target whose steering vector is orthogonal to the jammer's?

<details><summary>Answer</summary>

`Ru = σ²u + Jσ² v(vᴴu) = σ²u`. Such a target lives in the noise-only subspace and the jammer does not affect it: the optimum SINR is the full `NP_s/σ²`. For a uniform half-wavelength array `aᴴv = N AF(θ_J)`, so `a ⊥ v` means the jammer sits on a null of the beam steered to the target.

</details>

**Exercise 10.20.** Place the 40 dB jammer on the second null of the broadside beam, `sin θ_J = 1/4`. What SINR do uniform weights reach? Why is this no practical defence?

<details><summary>Answer</summary>

At 14.478° the uniform array factor is zero, so the SINR is the jammer-free `10 log₁₀ 16 = 12.0412 dB`. But the null is a mathematical point: a jammer half a degree away, or an element error of a fraction of a dB, lets tens of dB of jammer power through. The null must be placed on the jammer deliberately and kept there, which is what adaptive weights do.

</details>

### 10.4.2 The MVDR Beamformer

The best weights keep the target and reject everything else. "Everything else" is measured by the output power of interference and noise, and "keep the target" is a constraint.

#### Minimum Variance, Distortionless Response

Minimize the interference-plus-noise output power `wᴴRw` subject to `wᴴa = 1`, unit gain toward the look direction (*distortionless*). With a Lagrange multiplier `μ`, minimize

    L(w) = wᴴRw − μ(wᴴa − 1) − μ*(aᴴw − 1).

Treating `w` and `w*` as independent, the derivative with respect to `w*` is `Rw − μa`; setting it to zero gives `w = μR⁻¹a`. The constraint becomes `μ* aᴴR⁻¹a = 1`, and since `R` is Hermitian positive definite, `aᴴR⁻¹a` is real and positive, so `μ = 1/(aᴴR⁻¹a)`. This is the *minimum-variance distortionless response* (MVDR) beamformer of Capon (1969):

    w = R⁻¹a / (aᴴR⁻¹a),     SINR = P_s aᴴR⁻¹a.

The SINR follows because the output interference-plus-noise power is `wᴴRw = 1/(aᴴR⁻¹a)` while the signal passes with power `P_s`. No weights do better (Exercise 10.22): the matrix `R^{−1/2}` *whitens* the interference, and in the whitened space the best weights are the matched filter of [Chapter 5](05-matched-filter.md#51-the-optimum-linear-filter). MVDR is the matched filter for coloured noise: like following a voice in a noisy room by first turning away from the loud corner.

The module's implementation is two lines:

```python
def mvdr_weights(cov, steering):
    ra = linalg.solve(cov, steering, assume_a="pos")
    return ra / np.vdot(steering, ra)
```

`assume_a="pos"` selects a Cholesky solver, and `np.vdot` conjugates its first argument, so the denominator is `aᴴR⁻¹a`.

**Example 10.25** (MVDR weights null the jammer). The scenario of Example 10.24 with MVDR weights:

```text
--- Example 10.25: MVDR weights null the jammer
w^H a = 1.000000000000 +1.3e-18 i (distortionless)
response at 20 deg: -124.92 dB
SINR 12.0059 dB (no jammer: 10 log10 N = 12.0412 dB); cost 0.0353 dB
improvement over uniform weights: 31.10 dB
```

The constraint holds to rounding. The response toward the jammer is −124.92 dB, a null more than 100 dB below the sidelobe it replaced, and the SINR is only 0.035 dB below the jammer-free array gain: 31.1 dB recovered. The program checks the weights against an explicit inverse, the SINR against the closed form below, and optimality directly: 200 random perturbations that keep `wᴴa = 1` all raise the output power.

#### Why the Null Forms: Sherman–Morrison

The *Sherman–Morrison formula*, `(A + uvᴴ)⁻¹ = A⁻¹ − A⁻¹uvᴴA⁻¹/(1 + vᴴA⁻¹u)`, inverts a rank-one update. With `A = σ²I`, the update `Jσ²vvᴴ` and `vᴴv = N`,

    R⁻¹ = (1/σ²) [I − J vvᴴ / (1 + JN)],

so the optimal SINR is

    SINR = (P_s/σ²) [N − J |aᴴv|² / (1 + JN)].

For a sidelobe jammer `|aᴴv|² = N²|AF(θ_J)|²` and the bracket is about `N(1 − |AF|²)`: the cost is the sidelobe level as a fraction of the array gain, and the jammer's power has dropped out. A −20.91 dB sidelobe (`|AF|² = 0.0081`) costs under 0.04 dB, whatever the jammer's strength.

Since `v` is an eigenvector, `R⁻¹v = v/(σ²(1 + JN))`, and the response toward the jammer is

    wᴴv = aᴴv / (σ²(1 + JN) aᴴR⁻¹a) ≈ AF(θ_J) / (1 + JN),

using `aᴴR⁻¹a ≈ N/σ²`. The null is the original sidelobe divided by `1 + JN`: the stronger the jammer, the deeper the null, in exact proportion. Read `R⁻¹` aloud and the mechanism appears: the identity is the conventional beam, and the rank-one term subtracts a beam aimed at the jammer, scaled by the jammer's measured power.

**Example 10.26** (Sherman-Morrison and the null depth). The closed-form inverse against NumPy's, the numerical null against the closed form, and the approximation "sidelobe over `1 + JN`":

```text
--- Example 10.26: Sherman-Morrison and the null depth
max |(I - J v v^H/(1 + J N)) - inv(R)| = 5.9e-12
null depth: numerical -124.92 dB, closed form -124.92 dB
  sidelobe / (1 + J N): -20.91 - 104.08 = -124.99 dB
```

The inverse agrees to `6 × 10⁻¹²`, consistent with the condition number of Example 10.23 times the rounding unit, and the null matches its closed form to `10⁻⁶` dB. The approximation is 0.07 dB deeper than the exact value; the difference is the factor `σ² aᴴR⁻¹a/N`, the 0.035 dB SINR cost entering an amplitude, so counted twice.

#### Null Depth, Jammer Power and the Mainlobe Jammer

Two limits test the formulas. As the jammer strengthens, the null should deepen and the SINR stay put. As it moves into the main beam, no null can reject it without rejecting the target: at `θ_J = θ₀` the formula gives `SINR = N/(1 + JN)`, and the array can only lower its own gain.

**Example 10.27** (Null depth, jammer power and a mainlobe jammer). The JNR of the 20° jammer is varied, then a 40 dB jammer moves toward broadside; every SINR is checked against Sherman–Morrison:

```text
--- Example 10.27: Null depth, jammer power and a mainlobe jammer
  JNR     null at 20 deg    residual jammer power   SINR
  20 dB     -84.93 dB         -64.93 dB          12.0059 dB
  40 dB    -124.92 dB         -84.92 dB          12.0059 dB
  60 dB    -164.92 dB        -104.92 dB          12.0059 dB
  jammer angle   uniform response   MVDR SINR
   20.0 deg       -20.91 dB           12.01 dB
   10.0 deg       -13.23 dB           11.83 dB
    5.0 deg        -8.57 dB           11.39 dB
    3.0 deg        -2.66 dB            8.65 dB
    1.0 deg        -0.28 dB           -0.02 dB
    0.5 deg        -0.07 dB           -5.95 dB
  jammer exactly in the look direction: SINR N/(1 + J N) = -40.00 dB
```

Each 20 dB of jammer power deepens the null by 40 dB, since its amplitude scales as `1/J`, so the residual jammer output `J|wᴴv|²` falls by 20 dB, and the SINR does not move in the fourth decimal. Moving the jammer in tells the other half. In the near sidelobes, at 10° and 5°, the loss stays under 1 dB. At 3°, inside the 6.36° main beam, it is 3.4 dB; at 1° the SINR is near 0 dB and at 0.5° it is −5.95 dB. An aperture cannot null a source within its own beamwidth without carving into the main beam, the Rayleigh limit again.

#### Exercises

**Exercise 10.21.** Show that with no jammer (`R = σ²I`) the MVDR weights are the conventional `a/N`.

<details><summary>Answer</summary>

`R⁻¹a = a/σ²` and `aᴴR⁻¹a = N/σ²`, so `w = a/N`. In white noise the matched filter is the conventional beam; the program confirms it to rounding.

</details>

**Exercise 10.22.** Derive `SINR = P_s aᴴR⁻¹a` for the MVDR weights, and show with Cauchy–Schwarz that no other weights exceed it.

<details><summary>Answer</summary>

The signal output is `|wᴴa|²P_s = P_s`, and `wᴴRw = aᴴR⁻¹RR⁻¹a/(aᴴR⁻¹a)² = 1/(aᴴR⁻¹a)`. For general `w`, put `u = R^{1/2}w`: then `|wᴴa|² = |uᴴR^{−1/2}a|² ≤ ‖u‖² aᴴR⁻¹a = (wᴴRw) aᴴR⁻¹a`, so `SINR ≤ P_s aᴴR⁻¹a`, with equality for `u ∝ R^{−1/2}a`, the MVDR direction.

</details>

**Exercise 10.23.** Add a second 40 dB jammer at −35° to Example 10.25 using `interference_covariance` with two angles. How many eigenvalues of `R` stand above the noise, and what SINR does MVDR reach?

<details><summary>Answer</summary>

Two, one per jammer. MVDR reaches 11.9766 dB, against 12.0059 dB with one jammer, with nulls of −124.5 dB and −125.7 dB on the two. After the look-direction constraint an `N`-element array has `N − 1` degrees of freedom, so it can null up to `N − 1` point jammers.

</details>

### 10.4.3 Estimating the Covariance

MVDR needs `R`, which must be estimated from noisy data.

#### Snapshots and Sample-Matrix Inversion

From `K` snapshots containing interference and noise but no target (range cells around the cell under test, or a listening interval), form the *sample covariance*

    R̂ = (1/K) Σ_k x_k x_kᴴ

and use it in the MVDR formula: *sample-matrix inversion* (SMI). `R̂` is a sum of `K` rank-one matrices, so it is invertible only for `K ≥ N`. Even then its fifteen noise eigenvalues, which should all equal `σ²`, scatter widely, and the weights treat the small ones as unusually quiet directions to exploit, raising the sidelobes.

Reed, Mallett and Brennan (1974) found the exact distribution of the loss. For Gaussian, target-free snapshots, the ratio `ρ` of the SMI weights' SINR to the optimum is Beta distributed with parameters `K + 2 − N` and `N − 1`, with mean

    E ρ = (K + 2 − N) / (K + 1).

The distribution does not depend on the jammers or the look direction: the loss comes from estimating an `N × N` matrix from `K` samples.

**Example 10.28** (Sample-matrix inversion with 32 snapshots). 2,000 independent sets of `K = 2N = 32` snapshots, drawn from the covariance of Example 10.23 by colouring white Gaussian vectors with its Cholesky factor; each set's SMI weights are evaluated with the true `R`:

```text
--- Example 10.28: Sample-matrix inversion with 32 snapshots
K = 2N = 32 snapshots, 2000 trials:
  mean SINR ratio 0.5463 = -2.63 dB (RMB (K + 2 - N)/(K + 1) = 0.5455)
  10th and 90th percentiles of rho: 0.433, 0.655 (Beta: 0.434, 0.655)
  median response at 20 deg -66.1 dB (exact R: -124.9 dB)
```

The mean, 0.5463, matches 18/33 = 0.5455 within the Monte Carlo error (three standard errors are 0.0057), and the spread matches the Beta distribution at the percentiles and by a Kolmogorov–Smirnov test. Half the SINR is gone. The null is still there, at −66 dB instead of −125 dB, deep enough to defeat the jammer; the loss comes from noise through raised sidelobes.

#### The Reed–Mallett–Brennan Rule

Setting the mean to one half gives `K = 2N − 3`: *about `2N` snapshots lose about 3 dB.* Fewer lose much more, and the last decibel is expensive.

**Example 10.29** (How many snapshots?). The mean and standard deviation of `ρ` for `N = 16`, checked against SciPy's Beta distribution:

```text
--- Example 10.29: How many snapshots?
  K       mean rho   mean loss   std of rho
    16    0.1176      9.29 dB    0.0759
    29    0.5000      3.01 dB    0.0898
    32    0.5455      2.63 dB    0.0854
    48    0.6939      1.59 dB    0.0652
    64    0.7692      1.14 dB    0.0519
   160    0.9068      0.42 dB    0.0228
```

With `K = N` the beamformer loses 9.3 dB; at `K = 29` exactly 3.01 dB; halving that takes `4N`, and `10N` still leaves 0.42 dB. The spread matters too: at `K = 2N` one trial in ten loses more than 3.6 dB.

Snapshots are not free. Each must be independent and target-free, and the interference must not change while they are collected. Range cells near the target, which the CFAR detector of [§9.2.1](09-cfar-clutter.md#921-the-sliding-window) also uses, run out quickly for a large array. Practical systems therefore add *diagonal loading*, `R̂ + δI` with `δ` a few times the noise power (Carlson 1988), which pulls the scattered noise eigenvalues together at the price of slightly shallower nulls, and with strong low-rank interference converges with far fewer than `2N` snapshots. A second failure is self-nulling: if the target is in the snapshots, MVDR tries to null it too, and the distortionless constraint protects it only if `a` matches the target exactly. A small pointing or calibration error lets MVDR treat the target as interference, which is why training data exclude the cell under test, the guard-cell idea of CFAR.

#### Exercises

**Exercise 10.24.** How many snapshots does SMI need for a mean loss of at most 1 dB with `N = 16`?

<details><summary>Answer</summary>

Solve `(K + 2 − N)/(K + 1) ≥ 10^{−0.1} = 0.7943`: `K ≥ (N − 2 + 10^{−0.1})/(1 − 10^{−0.1}) = 71.9`, so `K = 72`, or `4.5N`.

</details>

**Exercise 10.25.** Show that for large `N` the mean ratio at `K = 2N` tends to one half, and evaluate it for `N = 16`, 100 and 1000.

<details><summary>Answer</summary>

`(N + 2)/(2N + 1) → 1/2`. For `N = 16`, 100 and 1000 it is 0.5455, 0.5075 and 0.5007: −2.63, −2.95 and −3.00 dB. "3 dB at `2N`" is a large-array statement; small arrays do slightly better.

</details>

## Further reading

- R. J. Mailloux, *Phased Array Antenna Handbook*, 2nd ed., Artech House, 2005.
- C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., Wiley, 2016.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of Modern Radar: Basic Principles*, SciTech, 2010.
- T. T. Taylor, *Design of line-source antennas for narrow beamwidth and low side lobes*, IRE Transactions on Antennas and Propagation, 1955.
- J. Capon, *High-resolution frequency-wavenumber spectrum analysis*, Proceedings of the IEEE, 1969.
- I. S. Reed, J. D. Mallett and L. E. Brennan, *Rapid convergence rate in adaptive arrays*, IEEE Transactions on Aerospace and Electronic Systems, 1974.
- B. D. Carlson, *Covariance matrix estimation errors and diagonal loading in adaptive arrays*, IEEE Transactions on Aerospace and Electronic Systems, 1988.
- H. L. Van Trees, *Optimum Array Processing*, Wiley, 2002.
- S. M. Sherman, *Monopulse Principles and Techniques*, Artech House, 1984.
