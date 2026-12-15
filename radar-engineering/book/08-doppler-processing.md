# Chapter 8 — Doppler Processing

A police officer standing by a road hears a passing siren drop in pitch as
the car goes by. The source has not changed; its motion has compressed the
sound waves ahead of it and stretched those behind. A radar hears the same
effect on its own echo, twice over: the target meets the wavefronts faster
than they were sent, and sends them back from a moving point. The echo of a
target closing at speed `v` returns shifted in frequency by `f_D = 2v/λ`.
For a car at 30 m/s seen by a 10 GHz radar that is about 2 kHz, out of a
carrier of ten billion cycles per second. Measuring that small shift is
the radar's most powerful tool for separating what moves from what stands
still.

Hills, buildings, trees and the sea return echoes often a million times
stronger than the aircraft or car the radar is looking for. In range and
angle they overlap; in *velocity* they differ, because ground clutter is
nearly still. A radar that sorts echoes by Doppler can cancel clutter it
could never out-shout. The price is a set of surprises. A pulsed radar
does not measure Doppler within a pulse at all; it samples the echo phase
once per pulse, and that sampling aliases. Fast targets can look slow,
approaching targets can look as if they recede, and at certain *blind
speeds* a target vanishes into the clutter notch.

After this chapter you can compute Doppler shifts and blind speeds for any
radar, design and evaluate the two- and three-pulse cancellers of moving
target indication (MTI), compute the improvement factor they give against
clutter of a given spectral width, form and read a range–Doppler map with
the Doppler filter bank, and recover a true velocity from aliased
measurements at several pulse repetition frequencies (PRFs) with the
Chinese remainder theorem. The chapter rests on three earlier ones. The
pulse train and its unambiguous range come from
[Chapter 1](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes);
coherent integration, which the Doppler filter bank performs, from
[Chapter 4](04-noise-detection.md#441-coherent-integration); and
the ambiguity function of
[Chapter 7](07-ambiguity-function.md#733-pulse-trains-the-bed-of-nails)
predicted the whole structure in
advance, as a "bed of nails" whose Doppler spikes sit at multiples of the
PRF. [Chapter 9](09-cfar-clutter.md) picks up where this one stops: the clutter that survives
Doppler processing still has to be told apart from targets by an adaptive
threshold.

Every number below is printed and checked by the chapter's program,
`book/examples/ch08.py`, which uses the course module `radar.py`; the
notebook `notebooks/ch08-doppler-processing.ipynb` draws the figures this
text describes in words.

## 8.1 Doppler as a Phase Rate

The textbook picture of the Doppler effect is a change of frequency. For a
radar the more useful picture is a change of *phase*: the echo's phase
measures the target's range in units of half a wavelength, and Doppler is
the rate at which that phase turns. A pulsed radar samples that phase
once per pulse, so velocity is sampled at the PRF and aliases like any
other sampled signal.

### 8.1.1 The Doppler Shift of a Moving Target

The derivation needs only the echo delay and the complex baseband phase
of [§1.1.2](01-radar-equation.md#112-pulses-fast-time-and-slow-time).

#### The Echo Phase and Its Rate

A radar transmits a carrier `cos(2πf₀t)` at frequency `f₀` and wavelength
`λ = c/f₀`. An echo from range `R` arrives after the round-trip delay
`2R/c`, so the received carrier is, up to an amplitude,

    cos(2πf₀(t − 2R/c)) = cos(2πf₀t − 4πR/λ).

The receiver mixes this down to *complex baseband*: it multiplies by
`e^{−i2πf₀t}` and low-pass filters away the term at `2f₀`. What is left
is a single complex number per echo, the phasor

    x = a e^{−i4πR/λ}.

Its magnitude `a` carries the echo strength and its phase `−4πR/λ` the
range, in a peculiar unit: a full turn per `λ/2` of range, 1.5 cm at
10 GHz. The phase is a vernier on range, far finer than any range gate,
but it repeats every 1.5 cm and on its own says nothing about where the
target is.

Now let the target move. With `R(t) = R₀ − vt` the phase becomes

    φ(t) = −4π(R₀ − vt)/λ = −4πR₀/λ + 2π (2v/λ) t,

a constant plus a term growing linearly in time. A phase that grows at a
constant rate is a frequency. Dividing the rate by `2π`,

    f_D = (1/2π) dφ/dt = 2v/λ.

This book uses one sign convention throughout, the one `radar.py` uses:
`v > 0` means the target is *closing* (range decreasing), the echo phasor
is `a e^{−i4πR/λ}`, and a closing target therefore rotates as
`e^{+i2πf_D t}` with `f_D > 0`. A receding target has `v < 0` and a
negative Doppler. The convention matches
[§7.1.1](07-ambiguity-function.md#711-the-matched-filter-meets-a-moving-target),
where a moving target's
echo was `s(t) e^{i2πf_D t}`, and it matches NumPy's FFT, which puts
`e^{+i2πft}` in the positive-frequency bins. One warning ahead: the FMCW
beat signal of [§12.2.1](12-fmcw-sar.md#1221-the-second-fft) is formed as
`tx·rx*`, the conjugate of this phasor, and its code counts range rate
positive *receding*, so there a closing target sits at negative slow-time
frequency.

The module's function is one line:

```python
def doppler_shift(radial_velocity, frequency):
    return 2.0 * np.asarray(radial_velocity, dtype=float) / wavelength(frequency)
```

Only the *radial* component of the velocity counts, the component along
the line of sight. An aircraft flying across the beam at 250 m/s with no
change in range has zero Doppler, which is the first of several ways a
real target can hide in the clutter notch.

**Example 8.1** (Doppler shifts of four radars). The program evaluates
`doppler_shift` for an airport approach radar, an S-band surveillance
radar, an X-band radar and a 77 GHz automotive sensor, each checked
against `2vf₀/c`:

```text
--- Example 8.1: Doppler shifts of four radars
radar                       f (GHz)  lambda (cm)  v (m/s)   f_d (Hz)
airport approach, S band       2.8     10.7069   +100.0    +1867.96
surveillance, S band           3.0      9.9931   +250.0    +5003.46
X band, car                   10.0      2.9979    +30.0    +2001.38
automotive, 77 GHz            77.0      0.3893    +30.0   +15410.66
at 10 GHz: 66.713 Hz per m/s; at 77 GHz: 513.7 Hz per m/s
```

The shifts are parts in 10⁶ to 10⁷ of the carrier. For the same speed
they grow as `λ` shrinks: one metre per second is worth 66.7 Hz at X band
and 513.7 Hz at 77 GHz. A PRF that is ample at S band can be far too low
at 77 GHz.

#### The Factor of Two and the Exact Shift

The factor of two in `2v/λ` is the round trip. The range changes by `vt`,
the path by `2vt`, and the phase follows the path. Put another way, the
target first *receives* a shifted wave, running into the wavefronts, then
*re-radiates* it from a moving point, shifting it again. A siren makes one
shift; a radar echo makes two.

That second picture also gives the exact result. A receiver moving toward a
source at speed `v` hears `f₀(1 + β)` with `β = v/c`. A receiver at rest
hears a source of frequency `f` approaching at `v` at `f/(1 − β)`. The
target does both, so the
echo arrives at

    f₀ (1 + β)/(1 − β),   f_D,exact = f₀ [(1 + β)/(1 − β) − 1] = (2v/λ) · 1/(1 − β).

Special relativity gives the same product: each leg carries the factor
`√((1 + β)/(1 − β))`. The first-order formula `2v/λ` is thus off only by
the factor `1/(1 − β)`, which the phase picture misses because it freezes
the target while each echo is in flight.

**Example 8.2** (First-order and exact two-way Doppler). The program
compares the two for a car, an aircraft and a satellite at orbital speed,
and checks the relative difference against `β/(1 − β)`:

```text
--- Example 8.2: First-order and exact two-way Doppler
v (m/s)      2v/lambda (Hz)   exact f((c+v)/(c-v) - 1) (Hz)   relative difference
     30         2001.3846                       2001.3848   1.0007e-07
    300        20013.8457                      20013.8657   1.0007e-06
   7500       500346.1428                     500358.6604   2.5018e-05
```

Even at 7.5 km/s the first-order formula is good to 2.5 parts in 10⁵, a
12.5 Hz error on half a megahertz. For every radar in this book `2v/λ` is
exact for practical purposes.

#### Exercises

**Exercise 8.1.** An S-band surveillance radar at 3 GHz watches an
aircraft flying at 250 m/s on a heading 80° away from the line of sight.
What Doppler shift does it measure?

<details><summary>Answer</summary>

Only the radial component counts: `v_r = 250 cos 80° = 43.41 m/s`, so
`f_D = 2v_r/λ = 868.8 Hz` with `λ = 9.993 cm`. The same aircraft flying
straight at the radar would give 5003.5 Hz (Example 8.1). A tangential
course, 90°, gives zero.

</details>

**Exercise 8.2.** A 77 GHz automotive radar sees a car pulling away at
20 m/s. Give the sign and size of its Doppler shift, and say in which half
of an FFT spectrum it appears under this book's convention.

<details><summary>Answer</summary>

Receding means `v = −20 m/s`, so `f_D = −40/λ = −10273.8 Hz`. The echo
rotates as `e^{−i2π·10273.8 t}`, a negative frequency, and lands in the
negative half of the spectrum, below zero Doppler on a map whose positive
axis means closing.

</details>

### 8.1.2 Fast Time and Slow Time

A tuner measures frequency by listening to one long signal. A pulsed
radar cannot: each echo lasts a microsecond or so, and the measurement has
to be spread over many pulses.

#### Doppler Within One Pulse

Frequency resolution is the inverse of observation time: a signal
observed for `τ` seconds cannot reveal a frequency offset much smaller than
`1/τ`. For a 1 μs pulse, `1/τ = 1 MHz`, and a Doppler shift of 2 kHz is
five hundred times too small to see within one pulse.

The same statement in the language of
[§7.1.2](07-ambiguity-function.md#712-the-peak-and-the-two-cuts): the ambiguity function's
Doppler cut of a pulse of length `τ` is `E sinc(fτ)`, so a matched filter
designed for zero Doppler loses only the factor `sinc(f_D τ)` on a moving
target. When `f_D τ ≪ 1` this is `1 − (πf_D τ)²/6`, a loss that is
negligible.

**Example 8.3** (Doppler within one pulse and from pulse to pulse). The
program counts the 30 m/s car's Doppler cycles inside a 1 μs pulse and
their matched-filter loss, then the phase advance between pulses at PRFs
of 20 and 1 kHz, from `slow_time_samples`:

```text
--- Example 8.3: Doppler within one pulse and from pulse to pulse
f_d = 2001.38 Hz; within a 1 us pulse: 0.0020 cycles = 0.72 degrees
  matched-filter Doppler loss 20 log10 sinc(f_d tau) = -5.72e-05 dB
  PRF   20 kHz: phase advance per pulse   36.025 degrees, seen as  36.025 degrees
  PRF    1 kHz: phase advance per pulse  720.498 degrees, seen as   0.498 degrees
```

Within the pulse the echo turns by 0.72°, and the matched filter does not
notice. Between pulses at 20 kHz it turns by 36°, an easily measured
angle. At 1 kHz it turns by 720.5°, and the radar sees only the last half
degree, the subject of [§8.1.3](#813-slow-time-aliasing-and-blind-speeds).

#### The Slow-Time Sequence

[§1.1.2](01-radar-equation.md#112-pulses-fast-time-and-slow-time) stored
the echoes as a matrix: one row per pulse, sampled along *fast time* once
per range gate, and one column per gate, running down *slow time* at the
PRF. A coherent processing interval (CPI) of `N` pulses fills an `N × M`
matrix for `M` gates; stacked over the channels of an array
([Chapter 10](10-phased-arrays.md)) it becomes a *data cube*, a name used
even for the matrix.

One column of the matrix is the slow-time sequence of one range gate. If a
target sits in that gate at range `R_m = R₀ − vm/PRF` on pulse `m`, the
column holds

    x_m = a e^{−i4πR_m/λ} = a e^{−i4πR₀/λ} e^{i2π f_D m/PRF},

a complex sinusoid of frequency `f_D` sampled at the PRF. The module builds
exactly this, without ever being told the Doppler shift:

```python
def slow_time_samples(range_m, radial_velocity, frequency, prf, n_pulses, amplitude=1.0):
    m = np.arange(n_pulses)
    r = range_m - radial_velocity * m / prf
    return amplitude * np.exp(-4j * np.pi * r / wavelength(frequency))
```

The shift appears by itself, as a phase advance of `2πf_D/PRF` per pulse.

**Example 8.4** (Recovering `f_D` from the slow-time phase). The program
generates 64 pulses of the 30 m/s car at a 20 kHz PRF, starting at
`R₀ = 1000 m`, and estimates the frequency from the average pulse-to-pulse
phase advance, `(PRF/2π) arg Σ x_{m+1} x_m*`:

```text
--- Example 8.4: Recovering f_d from the slow-time phase
first four echo phases (degrees):  +65.146  +101.171  +137.196  +173.220
pulse-to-pulse advance: min 36.0249, max 36.0249 degrees
estimate PRF/(2 pi) arg sum x[m+1] x*[m] = 2001.3846 Hz; 2v/lambda = 2001.3846 Hz
```

The first phase, 65.146°, is `−4πR₀/λ` wrapped into `(−180°, 180°]`: the
range modulo 1.5 cm, of no use by itself. Every step is the same 36.0249°
(a range change of `v/PRF = 1.5 mm`), and the estimate returns `2v/λ` to
all printed digits. The product `x_{m+1} x_m*` removes the unknown
starting phase; summing before taking the angle averages the steps, which
matters once noise is added. This *pulse-pair* estimator is the standard
velocity measurement of weather radars.

#### When the Target Leaves Its Gate

The slow-time model assumes the target stays in one range gate for the
whole CPI. It moves by `vN/PRF`. If that is not small against the gate,
the echo walks into the next gate, a *range walk* or *range migration*,
and its energy is spread over gates that are processed separately.

**Example 8.5** (Range walk during a CPI). The program tabulates the
motion during a 64-pulse CPI at 10 kHz for 15 m gates (10 MHz of
bandwidth) and 0.15 m gates (1 GHz), and recovers the car's range change
from its unwrapped slow-time phase, a ruler marked in half wavelengths:

```text
--- Example 8.5: Range walk during a CPI
gate (m)   v (m/s)   CPI (ms)   motion (m)   fraction of a gate
   15.00        30        6.4        0.192                0.013
   15.00       600        6.4        3.840                0.256
    0.15        30        6.4        0.192                1.280
30 m/s: range change over 63 pulse intervals from the unwrapped phase: -0.1890 m
300 m/s crosses half a 15 m gate in 25 ms
```

A car crosses 1.3 % of a 15 m gate, and the slow-time model is excellent.
A 600 m/s missile crosses a quarter of a gate: tolerable. With 15 cm gates
the car crosses more than a whole gate, and SAR
([§12.4.1](12-fmcw-sar.md#1241-range-compression-and-range-migration)) has to
correct the migration explicitly. The phase ruler gives the car's 189.0 mm
over 63 pulse intervals exactly. A rule of thumb follows: keep the CPI
below the time the fastest target needs to cross half a gate, 25 ms for
300 m/s and 15 m gates.

#### Exercises

**Exercise 8.3.** Explain, with numbers for a 1 μs pulse and a 30 m/s
target at 10 GHz, why a pulsed radar cannot measure the target's Doppler
shift from a single echo, however good its receiver.

<details><summary>Answer</summary>

The frequency resolution of a 1 μs look is about `1/τ = 10⁶ Hz`, 500
times the 2001 Hz shift; the phase turns by only 0.72° within the pulse,
lost in the phase noise. Seeing a full Doppler cycle takes about `1/f_D`,
half a millisecond, which means many pulses.

</details>

**Exercise 8.4.** A radar with 1.5 m range gates tracks targets up to
300 m/s. What is the longest CPI that keeps the range walk below half a
gate, and how many pulses is that at a 10 kHz PRF?

<details><summary>Answer</summary>

Half a gate is 0.75 m, crossed in `0.75/300 = 2.5 ms`. At 10 kHz that is
25 pulses. A finer gate shortens the usable CPI, and so worsens the Doppler
resolution of [§8.3.1](#831-the-doppler-filter-bank): fine range resolution and fine Doppler resolution
compete when the targets are fast.

</details>

### 8.1.3 Slow-Time Aliasing and Blind Speeds

The slow-time sequence is a complex sinusoid sampled at the PRF, so the
sampling theorem applies to velocity: frequencies beyond the Nyquist range
fold back into it, and some fold onto zero.

#### Folding into the Unambiguous Interval

Sample a complex exponential `e^{i2πft}` at rate `PRF` and you get
`e^{i2πfm/PRF}`. Replace `f` by `f + k·PRF` for any integer `k` and the
samples are unchanged, because `e^{i2πkm} = 1`. A sampled sequence knows its
frequency only modulo the sampling rate. For complex samples the natural
representative lies in `[−PRF/2, PRF/2)`, and the *apparent* Doppler is

    f_app = f_D − PRF · round(f_D/PRF),

with the half-open interval deciding the tie at exactly `±PRF/2`. The
module writes it as a modulo:

```python
def fold_doppler(doppler, prf):
    f = np.asarray(doppler, dtype=float)
    return (f + prf / 2.0) % prf - prf / 2.0
```

The largest Doppler that is not folded is `PRF/2`, which corresponds to the
*unambiguous velocity*

    v_u = ±λ·PRF/4.

The analogy is the wagon wheel in an old film. The camera samples the
spokes 24 times a second. A wheel that turns slightly less than one spoke
spacing per frame seems to turn slowly backwards; one that turns exactly
one spacing per frame seems to stand still. The radar samples the echo
phase once per pulse, and the phase is the spoke. The same folding is
heard in digital audio as aliasing, where a rising tone above the Nyquist
frequency is heard falling (the python-audio course, Chapter 1).

**Example 8.6** (Velocity folding at a 10 kHz PRF). At 10 GHz and
10 kHz the program folds six speeds with `fold_doppler` and checks each
against the phase step of `slow_time_samples`:

```text
--- Example 8.6: Velocity folding at a 10 kHz PRF
unambiguous velocity lambda PRF/4 = +/- 74.95 m/s (Doppler +/- 5000 Hz)
true v (m/s)   f_d (Hz)    folded (Hz)   apparent v (m/s)
        30.0     2001.38      2001.38            +30.00
        60.0     4002.77      4002.77            +60.00
        80.0     5337.03     -4662.97            -69.90
       120.0     8005.54     -1994.46            -29.90
       150.0    10006.92         6.92             +0.10
       300.0    20013.85        13.85             +0.21
exactly +PRF/2 = 5000 Hz folds to -5000 Hz (the interval is [-PRF/2, PRF/2))
```

Up to 74.95 m/s the apparent velocity is the true one. An 80 m/s target
appears at −69.90 m/s, receding instead of approaching; a 120 m/s aircraft
appears to recede at 29.90 m/s; at 150 and 300 m/s the target seems almost
stationary. Nothing in the samples warns that anything has folded.

#### Blind Speeds

The worst folding is onto zero. When the phase advance per pulse is a whole
number of turns, `2πf_D/PRF = 2πn`, every pulse sees the same phasor, and
the target is indistinguishable from a stationary object. These *blind
speeds* are

    v_n = n λ·PRF/2,   n = 1, 2, …,

the speeds at which the target moves an exact multiple of `λ/2` per pulse
interval. A canceller built to reject stationary clutter ([§8.2](#82-mti-cancellers)) rejects a
target at a blind speed just as thoroughly.

**Example 8.7** (Blind speeds). An X-band radar with a 1 kHz PRF, and an
S-band approach radar with the same PRF. The program evaluates
`blind_speed`, folds the 30 m/s car, and confirms that a target at
exactly the second blind speed produces five identical samples:

```text
--- Example 8.7: Blind speeds
10 GHz, PRF 1 kHz: blind speeds 14.99, 29.98, 44.97 m/s
  car at 30 m/s: 0.021 m/s above the second; f_d 2001.38 Hz folds to 1.385 Hz = 0.0208 m/s
  a target at exactly 29.9792 m/s: max |x_m - x_0| over 5 pulses = 2.0e-15
2.8 GHz approach radar, PRF 1 kHz: blind speeds 53.53 and 107.07 m/s
```

At 10 GHz and 1 kHz the blind speeds are only 15 m/s apart, and the
30 m/s car sits 0.021 m/s above the second of them. Its 2001.38 Hz Doppler
folds to 1.385 Hz, a scatterer creeping along at 2 cm/s: to the radar the
car is part of the landscape. The five samples at exactly 29.9792 m/s
agree to `2×10⁻¹⁵`, the rounding level of double precision. At 2.8 GHz the
blind speeds, 53.53 and 107.07 m/s, are just the speeds of aircraft on
approach, which is why airport radars vary their PRF ([§8.4](#84-resolving-ambiguities-with-staggered-prfs)).

#### The Range–Velocity Trade

[§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes)
met the PRF as the limit on unambiguous range: an echo must
return before the next pulse leaves, so `R_u = c/(2·PRF)`. Unambiguous
velocity wants the opposite, `v_u = λ·PRF/4`. Multiply the two and the PRF
cancels:

    R_u · v_u = cλ/8.

A low PRF buys unambiguous range, a high PRF unambiguous velocity, never
both. *Low-PRF* radars (most surveillance radars) accept folded
velocities, *high-PRF* radars accept folded ranges, and *medium-PRF*
radars accept both and resolve them with several PRFs.

**Example 8.8** (The range–velocity product). The program evaluates both
limits at three PRFs at 10 GHz and for an S-band surveillance radar with a
PRF of 750 Hz:

```text
--- Example 8.8: The range-velocity product
carrier     PRF (kHz)   R_u (km)   v_u (m/s)   R_u v_u (m^2/s)   c lambda/8
  10 GHz        1.00     149.90        7.49       1.12344e+06   1.12344e+06
  10 GHz       10.00      14.99       74.95       1.12344e+06   1.12344e+06
  10 GHz      100.00       1.50      749.48       1.12344e+06   1.12344e+06
   3 GHz        0.75     199.86       18.74       3.74481e+06   3.74481e+06
```

At X band the product is 1.12×10⁶ m²/s: 150 km goes with ±7.5 m/s, and
±750 m/s with 1.5 km. The S-band radar, wanting 200 km of unambiguous
range, has an unambiguous velocity of only ±18.74 m/s. Surveillance radars
therefore live with folded Doppler and must design around the blind
speeds.

#### Exercises

**Exercise 8.5.** An L-band surveillance radar works at 1.3 GHz with a PRF
of 400 Hz. What is its first blind speed, and what does an MTI canceller do
to a target at that speed?

<details><summary>Answer</summary>

`λ = 0.2306 m`, so `v₁ = λ·PRF/2 = 0.2306 × 400/2 = 46.12 m/s`. The target
moves exactly `λ/2` per pulse interval, folds to exactly zero Doppler, and
is cancelled like the clutter.

</details>

**Exercise 8.6.** A 77 GHz automotive radar must measure closing speeds up
to ±50 m/s without folding. What pulse (or chirp) repetition frequency does
it need, and what unambiguous range would a pulsed radar at that rate
have?

<details><summary>Answer</summary>

`PRF = 4v_u/λ = 4 × 50/(3.893 mm) = 51.37 kHz`. A pulsed radar at that
rate would be unambiguous only to `c/(2·PRF) = 2918 m`, ample for a car.
(Automotive radars are FMCW, [Chapter 12](12-fmcw-sar.md), but the
slow-time argument is the same.)

</details>

## 8.2 MTI Cancellers

Moving target indication (MTI) is the oldest and simplest Doppler
processing: subtract each echo from the previous one. A stationary
scatterer returns the same phasor every pulse; a moving target's phasor
has turned.

### 8.2.1 Delay-Line Cancellers as Comb Filters

Early MTI radars stored one pulse in an acoustic delay line matched to the
pulse interval and subtracted it from the next. The digital version is a
short FIR filter applied down each column of the data cube.

#### The Two-Pulse Canceller

The two-pulse canceller outputs

    y_m = x_m − x_{m−1}.

Feed it a slow-time sinusoid `x_m = e^{i2πfm/PRF}` and the output is the
same sinusoid times

    H(f) = 1 − e^{−i2πf/PRF}.

To find its magnitude, factor out half the phase:

    H(f) = e^{−iπf/PRF} (e^{iπf/PRF} − e^{−iπf/PRF}) = 2i e^{−iπf/PRF} sin(πf/PRF),

so `|H(f)| = 2|sin(πf/PRF)|`. The response is zero at `f = 0`, as
designed, and also at every multiple of the PRF: the blind speeds of
[§8.1.3](#813-slow-time-aliasing-and-blind-speeds) are exactly this filter's nulls. Between nulls the response rises to
2, a gain of 6 dB in power, at `f = ±PRF/2`.

The filter is a familiar one. In audio it is the feed-forward comb
`y[n] = x[n] + g·x[n − d]` with `g = −1` and `d = 1` (the python-audio
course, Chapter 10), whose teeth sit every `SR/d` with extremes `1 ± g`, 0
and 2 here. The audio comb colours a sound; the radar comb cuts a notch
where the clutter lives.

The module computes the response from the weights rather than from the
closed form, so the closed form can check it:

```python
def mti_response(doppler, prf, n_pulses=2):
    w = mti_weights(n_pulses)
    f = np.asarray(doppler, dtype=float)[..., None]
    return np.abs(np.sum(w * np.exp(-2j * np.pi * f * np.arange(n_pulses) / prf), axis=-1))
```

**Example 8.9** (The two-pulse canceller response). The program tabulates
`|H|` across one PRF period and compares it with `2|sin(πf/PRF)|`:

```text
--- Example 8.9: The two-pulse canceller response
f/PRF      |H| (mti_response)   2|sin(pi f/PRF)|   |H|^2 (dB)
 0.00                0.000000           0.000000       -inf
 0.01                0.062822           0.062822     -24.04
 0.10                0.618034           0.618034      -4.18
 0.25                1.414214           1.414214       3.01
 0.50                2.000000           2.000000       6.02
 0.75                1.414214           1.414214       3.01
 1.00                0.000000           0.000000       -inf
```

The notch is not sharp: at 1 % of the PRF the response is 24 dB down, at
10 % still 4.2 dB down, and only at a quarter of the PRF does it reach its
average gain of 3 dB. A target folding near a multiple of the PRF loses
signal along with the clutter.

#### Binomial Cancellers

Cascading two cancellers squares the response. In terms of the samples,

    y_m = (x_m − x_{m−1}) − (x_{m−1} − x_{m−2}) = x_m − 2x_{m−1} + x_{m−2},

the *three-pulse canceller*, with `|H(f)| = (2|sin(πf/PRF)|)²`. Cascading
`n − 1` stages gives the `n`-pulse canceller, whose weights are the
binomial coefficients with alternating signs, the coefficients of
`(1 − z⁻¹)^{n−1}`. `mti_weights` builds them directly:

```python
def mti_weights(n_pulses):
    k = np.arange(n_pulses)
    return np.array([(-1) ** j * math.comb(n_pulses - 1, j) for j in k], dtype=float)
```

Each stage is a finite difference in slow time. A first difference removes
a constant; a second difference also removes a linear trend; the `n`-pulse
canceller removes any polynomial of degree `n − 2`. Near zero Doppler a
slowly turning phasor looks like a low-order polynomial, which is why each
extra stage deepens the notch.

**Example 8.10** (Binomial weights and the car at the blind speed). The
program checks the weights against repeated convolution of `[1, −1]`,
applies both cancellers to the 30 m/s car of Example 8.7, from
`mti_response` and directly from three samples, and evaluates a car at
half the first blind speed, whose Doppler folds to `−PRF/2`:

```text
--- Example 8.10: Binomial weights and the car at the blind speed
2 pulses: weights [1, -1]
3 pulses: weights [1, -2, 1]
4 pulses: weights [1, -3, 3, -1]
5 pulses: weights [1, -4, 6, -4, 1]
car at 30 m/s, PRF 1 kHz (folded 1.385 Hz):
  two-pulse:   |H| = -41.2 dB, direct |x1 - x0| = -41.2 dB
  three-pulse: |H| = -82.4 dB, direct |x2 - 2x1 + x0| = -82.4 dB
a car at 7.495 m/s (Doppler -500.0 Hz = -PRF/2): two-pulse +6.02 dB, three-pulse +12.04 dB
```

The car 2 cm/s from a blind speed is suppressed by 41.2 dB (two pulses)
and 82.4 dB (three), exactly like clutter, while the car at 7.495 m/s, at
the peak of the comb, gains 6.02 and 12.04 dB: a 94 dB difference in the
three-pulse output. A fast target is not guaranteed to show
up as fast, or at all.

#### Average Gain, Peak Gain and the Width of the Notch

A canceller must also be judged by what it does to targets, which can have
any Doppler. If the target's Doppler is equally likely anywhere in a PRF
interval, the average power gain is the mean of `|H|²` over one period. By Parseval's theorem that
mean is the sum of the squared weights,

    mean over f of |H(f)|² = Σ_j w_j²,

2 for the two-pulse canceller and 6 for the three-pulse (for `n` pulses,
`C(2n − 2, n − 1)`). White noise passes with the same gain, so on average
the canceller reshapes which Dopplers are favoured but creates no SNR.

**Example 8.11** (Average gain, peak gain and the width of the notch). The
program averages `|H|²` over one period, finds its peak, and measures the
fraction of the band where a target is attenuated more than 10 dB below
the average gain, against the closed form `2 arcsin(√s)/π` with
`s = (0.1 Σw²)^{1/(n−1)}/4`:

```text
--- Example 8.11: Average gain, peak gain and the width of the notch
pulses   sum w^2   mean |H|^2   peak |H|^2 (dB)   band >10 dB below mean   closed form
     2         2       2.0000              6.02                   0.1436        0.1436
     3         6       6.0000             12.04                   0.2901        0.2901
     4        20      20.0000             18.06                   0.3793        0.3793
```

The deeper canceller has a wider notch: 14 % of the band for two pulses,
29 % for three and 38 % for four. Each stage buys clutter rejection and
pays in the fraction of targets it treats badly.

#### Exercises

**Exercise 8.7.** A target at 15 m/s is watched by the X-band radar with a
1 kHz PRF. How much does the two-pulse canceller suppress it?

<details><summary>Answer</summary>

`f_D = 1000.69 Hz` folds to 0.692 Hz, because 15 m/s is just above the
first blind speed, 14.99 m/s. Then `|H| = 2 sin(π × 0.692/1000) = 0.00435`,
or −47.2 dB.

</details>

**Exercise 8.8.** Run unit-power white noise through the two-pulse
canceller with `radar.complex_noise` and measure the output power. Explain
the result.

<details><summary>Answer</summary>

The program measures 2.0031 for 400,000 seeded samples. Successive noise
samples are independent, so the output power is
`E|x_m − x_{m−1}|² = 1 + 1 = 2 = Σw²`, the average gain of Example 8.11.
The canceller doubles the noise and, on average over Doppler, doubles the
signal.

</details>

### 8.2.2 Moving Clutter and the Improvement Factor

Perfectly still clutter would be removed completely. Real clutter moves a
little: trees sway, waves rise and fall, the scanning antenna modulates
each echo, and the transmitter's phase jitters. All of these spread the
clutter spectrum around zero Doppler, and how much of its skirts escapes
the notch decides how good the MTI is.

#### The Clutter Spectrum and Its Correlation

A common model gives the clutter a Gaussian power spectrum centred at zero
Doppler, with standard deviation `σ_f` in hertz, or `σ_v = σ_f λ/2` in
metres per second:

    S(f) ∝ exp(−f²/(2σ_f²)).

What the canceller sees, though, is not a spectrum but a sequence of
samples, and what matters for subtraction is how alike successive samples
are. That is the correlation, and by the Wiener–Khinchin theorem it is the
Fourier transform of the power spectrum. The transform of a Gaussian is a
Gaussian. Normalizing `S` to unit area,

    ρ(τ) = ∫ S(f) e^{i2πfτ} df = exp(−2π²σ_f²τ²).

The wider the spectrum, the faster the correlation falls. The correlation
time, where `ρ = 1/e`, is `1/(√2 πσ_f)`. The thermal noise of
[Chapter 4](04-noise-detection.md#411-thermal-noise)
is the opposite limit: a flat spectrum, whose correlation vanishes at every
non-zero lag.

**Example 8.12** (The correlation of Gaussian-spectrum clutter). The
program evaluates `gaussian_clutter_correlation` for `σ_f = 10 Hz` at
several lags and compares it with a direct numerical Fourier transform of
the Gaussian spectrum:

```text
--- Example 8.12: The correlation of Gaussian-spectrum clutter
sigma_f = 10 Hz at 10 GHz is sigma_v = sigma_f lambda/2 = 0.150 m/s
lag (ms)   rho closed form   rho by integrating the spectrum
     1.0        0.99802803        0.99802803
     2.0        0.99213541        0.99213541
    10.0        0.82086872        0.82086872
    22.5        0.36813799        0.36813799
correlation time (rho = 1/e): 1/(sqrt(2) pi sigma_f) = 22.51 ms
```

A spread of 10 Hz at 10 GHz is 15 cm/s, a modest figure. At a 1 ms pulse
interval the clutter is still correlated to 0.998, and it takes 22.5 ms to
decorrelate to `1/e`: the canceller subtracts two samples that are almost,
but not quite, the same.

#### The Improvement Factor

The figure of merit of an MTI canceller is the *improvement factor* `I`:
the signal-to-clutter ratio at the output divided by that at the input,
averaged over all target Dopplers, which makes it a property of the
canceller rather than of one target. For weights `w`, the
average signal power gain is `Σw²` (Example 8.11). The clutter power gain
follows from the correlation matrix `R_jl = ρ((j − l)/PRF)`: with unit
clutter power at the input, the output power is
`E|Σ w_j c_j|² = Σ_j Σ_l w_j w_l R_jl = wᵀRw`. Therefore

    I = Σ w_j² / (wᵀ R w).

For the two-pulse canceller, `w = (1, −1)`:

    wᵀRw = 2 − 2ρ₁,   I₂ = 1/(1 − ρ₁),

where `ρ₁ = ρ(1/PRF)`. Write `a = 2π²σ_f²/PRF²`, so that `ρ₁ = e^{−a}` and
`ρ₂ = ρ(2/PRF) = e^{−4a}`. When `σ_f ≪ PRF`, `a` is small and
`1 − e^{−a} ≈ a`, giving

    I₂ ≈ 1/a = PRF²/(2π²σ_f²).

For the three-pulse canceller, `w = (1, −2, 1)`, `Σw² = 6`, and the
quadratic form collects three diagonal terms, four products at lag one and
two at lag two:

    wᵀRw = 6 − 8ρ₁ + 2ρ₂ = 6 − 8e^{−a} + 2e^{−4a}.

Expand each exponential to second order:

    6 − 8(1 − a + a²/2) + 2(1 − 4a + 8a²) = (6 − 8 + 2) + (8a − 8a) + (−4a² + 16a²) = 12a².

The constant cancels, as it must for stationary clutter; the linear term
cancels too, which is the second difference removing a linear trend. So

    I₃ ≈ 6/(12a²) = 1/(2a²) = PRF⁴/(8π⁴σ_f⁴).

Each extra stage multiplies the improvement by another factor of order
`(PRF/σ_f)²`.

**Example 8.13** (The improvement factor three ways on paper). For
`σ_f = 10 Hz` and a 1 kHz PRF the program works through the steps above
and compares `mti_improvement_factor` with the hand quadratic form and the
small-`σ_f` formula:

```text
--- Example 8.13: The improvement factor three ways on paper
a = 2 pi^2 sigma_f^2 / PRF^2 = 1.973921e-03; rho_1 = 0.99802803, rho_2 = 0.99213541
2-pulse: w'Rw = 2(1 - rho_1) = 3.943948e-03  (2a = 3.947842e-03)
3-pulse: w'Rw = 6 - 8 rho_1 + 2 rho_2 = 4.660286e-05  (12 a^2 = 4.675636e-05)
  2-pulse I: module 27.05 dB, hand quadratic form 27.05 dB, small-sigma formula 27.05 dB
  3-pulse I: module 51.10 dB, hand quadratic form 51.10 dB, small-sigma formula 51.08 dB
```

The two-pulse canceller improves the signal-to-clutter ratio by 27.05 dB
and the three-pulse by 51.10 dB; the small-`σ_f` formulas are within
0.02 dB. The three-pulse quadratic form, `4.66×10⁻⁵`, is the remainder of
terms of order one: the subtraction loses almost five significant digits,
which double precision can afford here. Exercise 8.10 shows where it
cannot.

#### A Monte Carlo Check

The improvement factor can also be measured: draw clutter vectors with the
right correlation, cancel them, and compare powers. To draw complex
Gaussian vectors with
covariance `R`, `gaussian_clutter` factors `R = VΛVᵀ` by its eigenvectors
and multiplies white noise by `V√Λ`, so that the result has covariance
`V√Λ √Λ Vᵀ = R`:

```python
cov = power * gaussian_clutter_correlation(lag, sigma_f)
vals, vecs = linalg.eigh(cov)
root = vecs * np.sqrt(np.clip(vals, 0.0, None))
return complex_noise((n_realizations, n_pulses), 1.0, rng) @ root.T
```

A Cholesky factor would do the same in exact arithmetic, but a matrix of
correlations all close to 1 is nearly singular: for narrow clutter or many
pulses its smallest eigenvalues can round to slightly negative values, and
Cholesky fails, while the eigen-decomposition clips them to zero. The
computational-physics book, §2.2.1, treats the condition number behind
this.

**Example 8.14** (The improvement factor by Monte Carlo). The program
draws 200,000 seeded three-pulse clutter vectors with `σ_f = 10 Hz` at a
1 kHz PRF and measures `I` for both cancellers. Each power is a mean of
200,000 exponential values, with relative standard error 0.22 %; the
ratio of two such means has at most `√2` times that, and the check allows
three standard errors:

```text
--- Example 8.14: The improvement factor by Monte Carlo
200000 seeded clutter vectors: mean power 0.9996; lag-1 correlation 0.99799 (model 0.99803)
  2-pulse: clutter out 3.9394e-03; I = 27.05 dB (Monte Carlo), 27.05 dB (exact), 3 s.e. = 0.041 dB
  3-pulse: clutter out 4.6484e-05; I = 51.11 dB (Monte Carlo), 51.10 dB (exact), 3 s.e. = 0.041 dB
```

The Monte Carlo, which knows nothing of the derivation, agrees with the
exact quadratic form to 0.01 dB, well within its 0.041 dB tolerance.

#### Wider Clutter

The small-`σ_f` formulas say how the improvement degrades as clutter
spreads. `I₂ ∝ σ_f⁻²`, so doubling `σ_f` costs a factor 4, or 6.02 dB;
`I₃ ∝ σ_f⁻⁴`, so the three-pulse canceller loses a factor 16, or 12.04 dB.
The better canceller is more sensitive to the clutter width, because its
advantage came from the smallness of `σ_f/PRF` (Skolnik 2001).

**Example 8.15** (Doubling the clutter width). The program sweeps `σ_f`
from 5 to 40 Hz at a 1 kHz PRF:

```text
--- Example 8.15: Doubling the clutter width
sigma_f (Hz)  sigma_v (m/s)   I2 exact  I2 formula   I3 exact  I3 formula   (dB)
           5          0.075      33.07       33.07      63.13       63.12
          10          0.150      27.05       27.05      51.10       51.08
              cost of doubling: 6.02 dB (2-pulse), 12.03 dB (3-pulse)
          20          0.300      21.04       21.03      39.10       39.04
              cost of doubling: 6.01 dB (2-pulse), 12.00 dB (3-pulse)
          40          0.600      15.07       15.01      27.23       27.00
              cost of doubling: 5.97 dB (2-pulse), 11.87 dB (3-pulse)
```

Each doubling costs close to 6 and 12 dB. The cost shrinks a little and
the small-`σ_f` formula drifts as `σ_f/PRF` grows: at 40 Hz the formula is
0.06 dB low for the two-pulse canceller and 0.23 dB low for the
three-pulse.

#### Exercises

**Exercise 8.9.** The clutter spectrum widens to `σ_f = 20 Hz` at a PRF of
1 kHz. Use the small-`σ_f` formulas to estimate `I₂` and `I₃`, and compare
them with the exact values.

<details><summary>Answer</summary>

`I₂ ≈ 10⁶/(2π² × 400) = 126.7`, 21.03 dB (exact 21.04 dB), and
`I₃ ≈ 10¹²/(8π⁴ × 1.6×10⁵) = 8021`, 39.04 dB (exact 39.10 dB). Doubling
`σ_f` from 10 Hz costs 6.01 and 12.00 dB. The approximation drifts as
`σ_f/PRF` grows, by 0.06 dB for the three-pulse canceller here.

</details>

**Exercise 8.10.** The course's first version of `mti_improvement_factor`
formed `wᵀRw` directly (`ch08.py` keeps it as
`first_version_mti_improvement_factor`). Evaluate it for `(3, 0.01, 1e3)`
and compare it with `PRF⁴/(8π⁴σ_f⁴)`. Explain the disagreement, and
evaluate `wᵀRw` in a way that avoids it.

<details><summary>Answer</summary>

The formula gives 171.08 dB; the first version misses it by more than
3 dB, by digits that differ from machine to machine. With
`a = 2π²σ_f²/PRF² ≈ 2×10⁻⁹`, the true `wᵀRw = 12a² ≈ 4.7×10⁻¹⁷` is
smaller than the rounding error of the terms 6, `8ρ₁` and `2ρ₂`, about
`6 × 1.1×10⁻¹⁶`: the subtraction cancels catastrophically (the
computational-physics book, §1.2.1). The computed `wᵀRw` is a whole
number of steps `2⁻⁵³ ≈ 1.1×10⁻¹⁶`, while the truth is 0.42 of a step,
so the result is at least 3.76 dB off, or even zero or negative. Expanding the exponentials before
subtracting gives the series
`6 − 8e^{−a} + 2e^{−4a} = Σ_{k≥2} (−a)^k (2·4^k − 8)/k! = 12a² − 20a³ + …`,
which has no cancellation and returns 171.08 dB; `radar.py` now sums
this series for narrow clutter. Real cancellers are
limited far below this by equipment instability, but the lesson stands.

</details>

**Exercise 8.11.** An S-band radar at 3 GHz with a 1 kHz PRF sees clutter
with the same velocity spread as Example 8.12, `σ_v = 0.15 m/s`. Find `σ_f`
and the two-pulse improvement factor. Why does the lower carrier help?

<details><summary>Answer</summary>

`σ_f = 2σ_v/λ = 2 × 0.15/0.09993 = 3.002 Hz`, and `I₂ = 37.50 dB`,
10.45 dB better than at X band (27.04 dB for the same `σ_v`). The same
motion gives a Doppler spread proportional to `1/λ`, and
`I₂ ∝ (PRF/σ_f)²` grows by about `(10/3)²`.

</details>

## 8.3 Pulse-Doppler Processing

A canceller asks one question of each range gate: is anything here moving?
A *pulse-Doppler* processor asks a better one: how fast is each thing here
moving? It replaces the two- or three-tap filter by a bank of `N`
narrowband filters, one per Doppler bin, computed all at once by an FFT
along slow time. The result is a *range–Doppler map*, an image whose axes
are range and radial velocity, the standard display of modern radars from
airborne fire control to automotive sensors.

### 8.3.1 The Doppler Filter Bank

The slow-time sequence of a target's gate is a sampled complex sinusoid in
noise. The best filter for a known signal in white noise is matched to it
([§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound)); here the frequency is unknown, so the processor builds one
matched filter for each of `N` trial frequencies, which is what the FFT
does.

#### Coherent Integration by FFT

The discrete Fourier transform of the slow-time sequence `x_m`, after
multiplying by a taper `w_m`, is

    X_k = Σ_{m=0}^{N−1} w_m x_m e^{−i2πkm/N},   k = 0, 1, …, N − 1.

Read each output `X_k` as a filter. It multiplies the data by
`e^{−i2πkm/N}`, which undoes a phase progression of exactly
`f_k = k·PRF/N`, and sums. A target at that Doppler has all its `N`
phasors rotated back into line, and they add *coherently*: the amplitude
grows as `N`, the power as `N²`. Noise samples have random phases, so
their powers add: the noise power grows only as `N`. The ratio, for a
rectangular taper (`w_m = 1`), is an SNR gain of exactly `N`. This is the
coherent integration of
[§4.4.1](04-noise-detection.md#441-coherent-integration), which assumed the phases already
aligned; the FFT aligns them for all `N` Doppler hypotheses at once. Think
of a choir of `N` voices: in step, their song adds up `N²`-fold in power,
while their random rustles add only `N`-fold.

A taper changes the bookkeeping. The peak amplitude becomes `Σw`, the
noise power `σ² Σw²`, and the SNR gain `(Σw)²/Σw²`, which is less than `N`
for any non-uniform `w` (Cauchy–Schwarz). For the periodic Hann taper
`w_m = 0.5 − 0.5 cos(2πm/N)`, `Σw = N/2` and `Σw² = 3N/8`, so the gain is
`2N/3`: a loss of `10 log₁₀(3/2) = 1.76 dB`, the price of the lower
sidelobes of [§8.3.2](#832-tapers-leakage-and-the-clutter-ridge).

`range_doppler_map` applies the taper down every column of the cube,
transforms along slow time, and shifts zero Doppler to the middle:

```python
rd = np.fft.fftshift(np.fft.fft(data * w[:, None], axis=0), axes=0)
return np.fft.fftshift(np.fft.fftfreq(n, 1.0 / prf)), rd
```

**Example 8.16** (Coherent gain of the Doppler filter bank). Sixty-four
pulses at 10 kHz and 10 GHz, a unit-amplitude target placed exactly on bin
+8 (1250 Hz, 18.737 m/s), and noise of power 0.01 per pulse, a per-pulse
SNR of 20 dB. The program measures the peak and, separately, the noise
power per Doppler bin over 4096 noise-only gates:

```text
--- Example 8.16: Coherent gain of the Doppler filter bank
N = 64, PRF 10 kHz; target 18.7370 m/s on bin +8 (1250.00 Hz); per-pulse SNR 20.00 dB
  rect: peak at 1250.00 Hz, |X|^2 =  4096.0; noise per bin 0.6388 (expected 0.6400); SNR 38.07 dB (closed form 38.06)
  hann: peak at 1250.00 Hz, |X|^2 =  1024.0; noise per bin 0.2397 (expected 0.2400); SNR 36.31 dB (closed form 36.30)
  coherent gain 10 log10 N = 18.06 dB; Hann SNR loss 10 log10(3/2) = 1.76 dB
```

Without a taper the peak power is `N² = 4096`, the noise per bin
`Nσ² = 0.64`, and the SNR rises from 20 dB to 38.06 dB, the full 18.06 dB
(the measured 38.07 dB carries the Monte Carlo error of the noise
estimate). With the Hann taper the peak is `(N/2)² = 1024`, the noise
`(3N/8)σ² = 0.24`, and the SNR 36.30 dB, 1.76 dB lower.

#### Bin Width, CPI and Resolution

The bins are spaced `PRF/N` apart, which is also `1/(N/PRF) = 1/T_CPI`, the
inverse of the coherent processing interval. That is no coincidence: an
observation of length `T_CPI` resolves frequencies about `1/T_CPI` apart,
the same rule that made a single 1 μs pulse useless for Doppler in
[§8.1.2](#812-fast-time-and-slow-time). Converted to velocity, the bin is `λ·PRF/(2N)` wide. A finer
velocity resolution needs a longer look, which range walk (Exercise 8.4),
target acceleration and the antenna's scan all limit.

How close can two targets be and still appear as two peaks? The answer is
set by the width of each filter's mainlobe. For the rectangular taper the
filter response is the Dirichlet kernel `sin(πδ)/(N sin(πδ/N))` of the
offset `δ` in bins, with its first null at one bin. The Hann taper is a
sum of three shifted Dirichlet kernels with weights 0.5, −0.25 and −0.25,
and its first null is at two bins.

**Example 8.17** (Bin width, CPI and the mainlobe). For 64 pulses at 10 kHz
and 10 GHz the program finds each window's 3 dB mainlobe width and first
null from the closed forms, against Harris's (1978) 0.89 and 1.44 bins:

```text
--- Example 8.17: Bin width, CPI and the mainlobe
PRF/N = 156.25 Hz = 2.342 m/s; CPI = N/PRF = 6.4 ms; 1/CPI = 156.25 Hz
  rect: 3 dB width 0.8860 bins = 2.075 m/s; first null at 1.0000 bins
  hann: 3 dB width 1.4406 bins = 3.374 m/s; first null at 2.0000 bins
```

Each bin is 156.25 Hz, or 2.342 m/s, after a 6.4 ms look. The rectangular
filter's 3 dB width is 0.886 bins, 2.08 m/s; the Hann filter's is 1.44
bins, 3.37 m/s. A taper widens the mainlobe because it de-emphasizes the
first and last pulses, shortening the effective look: the trade between
sidelobes and mainlobe that
[§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper) met in range,
now in Doppler.

#### Exercises

**Exercise 8.12.** What are the Doppler bin width, velocity resolution and
coherent processing interval of 64 pulses at a 10 kHz PRF and 10 GHz?

<details><summary>Answer</summary>

`PRF/N = 156.25 Hz`, which is `156.25 × λ/2 = 2.342 m/s`, over a CPI of
`64/10⁴ s = 6.4 ms`.

</details>

**Exercise 8.13.** At 10 GHz and a 10 kHz PRF, how many pulses are needed
for a Doppler bin 0.5 m/s wide, and how long is the CPI? Is that CPI
compatible with Exercise 8.4's range walk limit for 300 m/s targets?

<details><summary>Answer</summary>

The bin must be `2 × 0.5/λ = 33.4 Hz`, so `N ≥ PRF/33.4 = 300` pulses, a
CPI of 30 ms. A 300 m/s target moves 9 m in that time: more than half a
15 m gate (the 25 ms rule of Example 8.5) and six gates of 1.5 m. Fine
velocity and fine range resolution conflict for fast targets unless the
range walk is compensated.

</details>

### 8.3.2 Tapers, Leakage and the Clutter Ridge

Every filter of the bank has sidelobes, and through them a strong echo at
one Doppler leaks into every other bin. When the strong echo is clutter
40 or 60 dB above the noise, the leakage can bury the targets.

#### Doppler Sidelobes and Scalloping

The rectangular taper's response is the Dirichlet kernel, nearly a sinc,
with a first sidelobe 13.26 dB below the peak and further sidelobes falling
only as `1/δ`, 6 dB per octave of distance. The Hann taper starts and ends
at zero; its smooth edges make its sidelobes start at 31.5 dB down and fall
as `1/δ³`, 18 dB per octave, figures the python-audio course, Chapter 8,
derives for audio spectra.

*Scalloping* is the loss of a target falling between two bins. At half a
bin the rectangular response is `1/(N sin(π/2N)) ≈ 2/π`, a loss of
3.92 dB; the flatter Hann mainlobe loses 1.42 dB.

**Example 8.18** (Sidelobes and scalloping, rectangular and Hann). The
program measures the response of bin +8 of the 64-pulse bank by sweeping
4001 noise-free targets across ±20 bins through `range_doppler_map`,
checks it against the closed-form window transform, and reads off the
peak sidelobe, the scalloping loss and the response 12.5 bins away:

```text
--- Example 8.18: Sidelobes and scalloping, rectangular and Hann
  rect: peak sidelobe -13.25 dB, scalloping loss at half a bin 3.92 dB
        response 12.5 bins away: -31.3 dB
  hann: peak sidelobe -31.47 dB, scalloping loss at half a bin 1.42 dB
        response 12.5 bins away: -75.8 dB
```

The rectangular filter's highest sidelobe is −13.25 dB (−13.26 dB for the
continuous sinc; 64 pulses come very close), and 12.5 bins away it still
lets through −31.3 dB. The Hann filter's sidelobes start at −31.47 dB and
are at −75.8 dB by 12.5 bins. The Hann taper buys 44 dB of protection
twelve bins from a strong echo for 1.76 dB of SNR and a mainlobe 1.6 times
wider.

#### A Clutter Ridge

Ground clutter, present in every gate at nearly zero Doppler, forms a
bright *ridge* along zero velocity on the map, with a skirt of sidelobes
spreading into the bins where moving targets live. The skirt's expected
power in bin `k` follows from the clutter covariance:

    E|X_k|² = a_kᴴ R a_k,   a_k = (w_m e^{−i2πkm/N})_m,

the same quadratic form as the improvement factor, now with the filter's
weights in place of the canceller's.

**Example 8.19** (A clutter ridge leaking into the target bins). The
program builds 128 gates of clutter 40 dB above the noise per pulse, with
`σ_f = 20 Hz`, adds noise, forms the map with and without the Hann taper,
and compares the mean power in bin +13 (where the +30 m/s car of
Example 8.20 appears) with the closed form, in dB relative to the noise in
one bin:

```text
--- Example 8.19: A clutter ridge leaking into the target bins
  rect: bin +13 (+30.45 m/s), dB re the noise in a bin: clutter +17.8, clutter + noise +17.9; measured +17.7
        zero-Doppler bin +57.5 dB re noise
  hann: bin +13 (+30.45 m/s), dB re the noise in a bin: clutter -29.1, clutter + noise +0.0; measured +0.1
        zero-Doppler bin +55.9 dB re noise
```

Without a taper, clutter leaks into the +30 m/s bin at 17.8 dB above the
noise: a target there must beat the clutter skirt, not the noise, and
loses about 18 dB of sensitivity. With the Hann taper the leakage is 29 dB
*below* the noise, and the measured 0.1 dB is Monte Carlo scatter. At zero
Doppler the clutter stands 57.5 dB (rectangular) and 55.9 dB (Hann) above
the noise in a bin, its 40 dB per pulse plus the coherent gain. The course
notebook shows the two maps side by side: without the taper the ridge
smears across the whole map; with it, the ridge stays a narrow line.

#### Exercises

**Exercise 8.14.** A target gives 20 dB SNR per pulse. What SNR does it
reach in its Doppler bin after 64 pulses, with and without the Hann taper,
if it sits exactly on a bin? How does the answer change if it falls half a
bin off?

<details><summary>Answer</summary>

Without a taper, `20 + 10 log₁₀ 64 = 38.06 dB`; with Hann,
`38.06 − 1.76 = 36.30 dB` (Example 8.16). Half a bin off, scalloping
subtracts 3.92 dB without a taper (34.14 dB) and 1.42 dB with Hann
(34.88 dB): off-bin, the taper is ahead even on SNR alone.

</details>

**Exercise 8.15.** A radar applies a two-pulse MTI canceller down each
column before the Doppler FFT. Describe what this does to the clutter
ridge and to the bins near zero Doppler, and why it relaxes the demand on
the taper.

<details><summary>Answer</summary>

The canceller removes most of the clutter before the FFT sees it (27 dB
for the clutter and PRF of Example 8.13), so the ridge and every sidelobe
it casts drop by that much, and the taper has less to suppress. The cost
is the canceller's notch: targets in the bins around zero Doppler and its
PRF repeats are attenuated too (Example 8.11). Canceller first, filter
bank second, is the classic *moving target detector* arrangement.

</details>

### 8.3.3 Reading a Range–Doppler Map

A range–Doppler map looks like a photograph of the scene in range and
velocity, with one caveat: the velocity axis is folded, and nothing marks
which echoes were.

#### Three Targets

**Example 8.20** (The range–Doppler map of three targets). The scene of
the course's worked example: 64 pulses at 10 kHz and 10 GHz, 128 range
gates 15 m apart, noise power 0.01 (20 dB below a unit target in one
pulse), and three targets. A car at +30 m/s sits in gate 20, a receding
vehicle at −50 m/s with half the amplitude in gate 45, and an aircraft
closing at 120 m/s in gate 70. The program forms the map with the Hann
taper and checks each target's peak against its folded velocity, to half
a bin; the SNR is against the expected noise per bin, `σ²·3N/8`:

```text
--- Example 8.20: The range-Doppler map of three targets
PRF 10 kHz, N = 64, 128 gates, noise 0.01; bin 156.25 Hz = 2.342 m/s, unambiguous +/- 74.95 m/s
  gate  20: true  +30.00 m/s, folded  +30.00 m/s, map peak  +30.45 m/s, SNR 36.0 dB
  gate  45: true  -50.00 m/s, folded  -50.00 m/s, map peak  -49.18 m/s, SNR 29.5 dB
  gate  70: true +120.00 m/s, folded  -29.90 m/s, map peak  -30.45 m/s, SNR 36.2 dB
```

Each peak is within half a 2.34 m/s bin of the folded velocity. The car
appears at +30.45 m/s, the nearest bin centre, with an SNR of 36.0 dB: the
ideal 36.30 dB less a small scalloping loss and this realization's noise.
The −50 m/s target is about 6 dB weaker, as its half amplitude requires.
The aircraft at 120 m/s appears at −30.45 m/s, the mirror bin of the
genuine +30 m/s car. Its speed and its direction are both wrong, and
nothing on the map distinguishes it from a vehicle driving away.

#### The Map as a Cut of the Ambiguity Function

[§7.3.3](07-ambiguity-function.md#733-pulse-trains-the-bed-of-nails) drew
the ambiguity function of a train of `N` pulses at interval
`T_r = 1/PRF` as a bed of nails. It has spikes at every multiple of `T_r`
in delay, the range ambiguities, and at every multiple of `1/T_r = PRF` in
Doppler, each `1/(N T_r)` wide. The range–Doppler map is the output of
exactly that matched filter bank. Its Doppler spikes are the folding of
[§8.1.3](#813-slow-time-aliasing-and-blind-speeds) seen from the waveform's side, and the spike width
`1/(N T_r) = PRF/N` is the Doppler bin. The only thing that weights the
distant spikes differently is the single pulse's Doppler response,
`sinc(n·PRF·τ_p)` for the `n`-th spike and pulse length `τ_p`, very nearly
1 for short pulses.

**Example 8.21** (The filter bank cannot tell `f_D` from `f_D + PRF`). The
program compares the Doppler profiles of four noise-free targets one PRF
of Doppler apart, and the pulse-envelope weight of the first two spikes
for 1 μs pulses:

```text
--- Example 8.21: The filter bank cannot tell f_d from f_d + PRF
velocity step lambda PRF/2 = 149.896 m/s (one PRF of Doppler)
  v =  -29.896 m/s: map peak at -30.45 m/s
  v = +120.000 m/s: map peak at -30.45 m/s
  v = +269.896 m/s: map peak at -30.45 m/s
  v = +419.792 m/s: map peak at -30.45 m/s
  largest difference between the four Doppler profiles: 4.5e-10 (peak 30.9)
  pulse-envelope weight of the spike at 1 PRF, 1 us pulses: sinc(0.01) = 0.99984 (-0.0014 dB)
  pulse-envelope weight of the spike at 2 PRF, 1 us pulses: sinc(0.02) = 0.99934 (-0.0057 dB)
```

A target receding at 29.90 m/s and others closing at 120, 270 and
420 m/s produce Doppler profiles identical to `5×10⁻¹⁰`, rounding error on
a peak of 30.9. With 1 μs pulses the spikes at one and two PRFs are weaker
by only 0.0014 and 0.0057 dB. No processing within one CPI can separate
them; the information is not in the data. In the language of the volume
theorem ([§7.1.3](07-ambiguity-function.md#713-the-volume-theorem)), the pulse train piles its ambiguity volume into narrow
spikes: fine Doppler resolution, paid for with exact repeats.

#### Exercises

**Exercise 8.16.** In Example 8.20 the −50 m/s target peaks at
−49.18 m/s. Find its true Doppler in bins, the bin it lands in, and its
offset from that bin's centre.

<details><summary>Answer</summary>

`f_D = −2 × 50/λ = −3335.6 Hz`, or −21.35 bins of 156.25 Hz. The nearest
bin is −21, at −3281.25 Hz, which is −49.18 m/s. The target is 0.35 bins
from that centre, a Hann scalloping loss of 0.7 dB; most of the 6.5 dB
gap to the car's 36.0 dB is its 6.0 dB lower power.

</details>

**Exercise 8.17.** The radar of Example 8.20 sees a target at −30.45 m/s
in gate 70. Propose a way to decide, on the next CPI, whether it is truly
receding at about 30 m/s or closing at about 120 m/s.

<details><summary>Answer</summary>

Change the PRF. A genuine −30 m/s target stays at −30 m/s at any PRF
above twice its Doppler, while the folded 120 m/s target moves: at 8 kHz, for
example, its 8005.5 Hz Doppler folds to +5.5 Hz instead of −1994.5 Hz.
Comparing the apparent Dopplers at two or more PRFs is the subject of
[§8.4](#84-resolving-ambiguities-with-staggered-prfs).

</details>

## 8.4 Resolving Ambiguities with Staggered PRFs

One PRF cannot both see long ranges and measure fast targets, and [§8.3.3](#833-reading-a-rangedoppler-map)
showed that no processing within a CPI can undo the folding. The remedy is
to change the PRF. Each PRF folds a given Doppler differently, and the
pattern across several PRFs pins down the true value, much as two clocks
with different periods count far longer together than either alone. The
change of PRF also moves the blind speeds.

### 8.4.1 Residues and the Chinese Remainder Theorem

The arithmetic is the Chinese remainder theorem, which reconstructs an
integer from its remainders on division by several coprime numbers. It is
the Doppler version of the ladders of apparent ranges that
[§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes)
matched across two PRFs.

#### Two PRFs, Two Residues

At a PRF `p` the radar measures the Doppler modulo `p`, a *residue*. In
this section the residues are taken in `[0, p)` rather than
`[−p/2, p/2)`: the radar assumes the target is closing, as a fast
approaching aircraft or missile is, and so a single PRF is unambiguous over
the span `0 ≤ f_D < p`, a velocity span of `λp/2`. With PRFs of 7 and
8 kHz the two spans are 104.9 and 119.9 m/s.

When the PRFs are whole multiples of a unit, 1 kHz here, reducing modulo
a PRF removes whole units only, so the residues share their fractional
part (0.0277 kHz for `f_D = 40.0277 kHz`) and the problem reduces to
integers: `x ≡ 5 (mod 7)` and `x ≡ 0 (mod 8)`.

**Example 8.22** (Two PRFs see a 600 m/s target). The program computes the
two apparent Dopplers of a 600 m/s target at 10 GHz, unfolds them with
`resolve_doppler_ambiguity`, and splits the residues into their common
fraction and integer parts:

```text
--- Example 8.22: Two PRFs see a 600 m/s target
v = 600 m/s: f_d = 40.0277 kHz; seen at 7 kHz as 5.0277 kHz, at 8 kHz as 0.0277 kHz
  each alone: unambiguous to 104.9 and 119.9 m/s; unfolded 40.0277 kHz = 600.00 m/s
  common fractional part 0.0277 kHz; integer residues 5 and 0
```

Neither PRF alone could measure beyond 120 m/s; together they recover the
full 600.00 m/s.

#### Solving the Congruences

If `m₁` and `m₂` share no common factor, then as `x` runs over
`0, 1, …, m₁m₂ − 1` the pair `(x mod m₁, x mod m₂)` takes every possible
value exactly once, so the residues determine `x` uniquely in that range:
two values sharing a pair would differ by a multiple of both `m₁` and
`m₂`, hence of `m₁m₂`.

Finding `x` is constructive. Every `x ≡ r₁ (mod m₁)` has the form
`x = r₁ + m₁t`. The second condition, `r₁ + m₁t ≡ r₂ (mod m₂)`, gives

    t ≡ (r₂ − r₁) · m₁⁻¹ (mod m₂),

where `m₁⁻¹` is the inverse of `m₁` modulo `m₂`, the number whose product
with `m₁` leaves remainder 1. It exists exactly when `m₁` and `m₂` are
coprime, and Python computes it as `pow(m1, -1, m2)`. With more moduli
the step repeats, folding one congruence in at a time, which is the loop
of `chinese_remainder`:

```python
def chinese_remainder(residues, moduli):
    x, m = 0, 1
    for r, mi in zip(residues, moduli):
        t = ((r - x) * pow(m, -1, mi)) % mi
        x, m = x + m * t, m * mi
    return x % m
```

**Example 8.23** (The Chinese remainder theorem step by step). The program
traces the loop for `x ≡ 5 (mod 7)`, `x ≡ 0 (mod 8)` and checks the result
against a brute-force search of 0 to 55:

```text
--- Example 8.23: The Chinese remainder theorem step by step
  x = 0 (mod 1); need x + 1 t = 5 (mod 7): 1^-1 mod 7 = 1, t = 5 -> x = 5 (mod 7)
  x = 5 (mod 7); need x + 7 t = 0 (mod 8): 7^-1 mod 8 = 7, t = 5 -> x = 40 (mod 56)
  chinese_remainder: 40; brute force: 40; f_d = 40 kHz + 0.0277 kHz
```

The first pass sets `x = 5`; the second needs `5 + 7t ≡ 0 (mod 8)`. Since
`7 × 7 = 49 = 6 × 8 + 1`, the inverse of 7 modulo 8 is 7, so
`t ≡ −5 × 7 = −35 ≡ 5`, and `x = 5 + 35 = 40`. The Doppler is 40 kHz plus
the common fraction 0.0277 kHz.

#### Common Blind Speeds

A target is blind at a PRF when its Doppler is a multiple of that PRF. It
is blind at *both* PRFs only when its Doppler is a common multiple, and
the first one is the least common multiple, 56 kHz for 7 and 8 kHz. That
is the same number that bounds the unambiguous span. Staggering pushes the
first common blind speed out as far as it pushes the ambiguity.

**Example 8.24** (Staggering moves the blind speeds). The program scans
Doppler from 1 Hz to 60 kHz for the two-pulse canceller's nulls at each
PRF, finds where both null together, and finds the worst Doppler for a
radar that keeps whichever of the two responses is larger:

```text
--- Example 8.24: Staggering moves the blind speeds
two-pulse canceller at 7 kHz: first null 7 kHz (104.9 m/s); at 8 kHz: 8 kHz (119.9 m/s)
blind at both: first at 56 kHz = 839.4 m/s = lcm(7, 8) kHz
between 0.5 and 55.5 kHz the better of the two responses is lowest, -7.62 dB, at 7.466 kHz
```

Each PRF alone has a blind speed near 105 or 120 m/s; together they have
none below 839.4 m/s. Between the nulls at zero and 56 kHz the better of
the two cancellers never falls below −7.62 dB, or `2 sin(π/15)`, reached
at `7 + 7/15` kHz, where the two combs' responses are equal. An airport
radar that alternates PRFs is filling in its blind speeds this way.

#### Exercises

**Exercise 8.18.** A target's Doppler, in kHz, leaves residues 2 at a
9 kHz PRF and 3 at a 10 kHz PRF. Find its Doppler shift and its speed at
10 GHz.

<details><summary>Answer</summary>

`x ≡ 2 (mod 9)` gives `x = 2 + 9t`; then `2 + 9t ≡ 3 (mod 10)`, so
`9t ≡ 1` and `t ≡ 9` (since `9 × 9 = 81 ≡ 1`). So `x = 83`: `f_D = 83 kHz`,
or `83000 × λ/2 = 1244.1 m/s`. The program's brute-force check and the
unfolding search `resolve_doppler_ambiguity` agree.

</details>

**Exercise 8.19.** Find the first common blind speed at 10 GHz of a radar
that cycles through 7, 8 and 9 kHz. What goes wrong if the PRFs are 6 and
8 kHz instead?

<details><summary>Answer</summary>

`lcm(7, 8, 9) = 504 kHz`, or 7554.8 m/s. For 6 and 8 kHz, which share
the factor 2, the least common multiple is 24 kHz, not 48: the span and
the first common blind speed are half what the product suggests, which is
why the moduli must be pairwise coprime.

</details>

### 8.4.2 Unfolding in the Presence of Noise

The Chinese remainder theorem is exact arithmetic on exact residues.
Measured residues come from the peak of a Doppler filter bank, with noise
and a bin width.

#### One Bin Off

Suppose the 8 kHz residue is measured as 1 instead of 0, one 1 kHz unit
off. The congruences `x ≡ 5 (mod 7)`, `x ≡ 1 (mod 8)` have the solution
33. A unit error has moved the answer by 7 kHz, more than 100 m/s:
changing `r₂` by 1 changes `x` by `m₁ · (m₁⁻¹ mod m₂)` modulo `m₁m₂`,
here `7 × 7 = 49 ≡ −7 (mod 56)`. The theorem maps nearby residues to
distant answers and has no tolerance for error.

**Example 8.25** (One residue off by one bin). The program solves the
congruences for the correct residues and for each residue moved by one
unit up or down:

```text
--- Example 8.25: One residue off by one bin
residues (mod 7, mod 8) -> x (kHz)   error (kHz)   error (m/s)
  (5, 0)                 ->      40            +0          +0.0
  (5, 1)                 ->      33            -7        -104.9
  (5, 7)                 ->      47            +7        +104.9
  (4, 0)                 ->      32            -8        -119.9
  (6, 0)                 ->      48            +8        +119.9
```

Every single-unit error moves the answer by 7 or 8 kHz, 105 or 120 m/s.
The unfolded velocity is not slightly wrong but completely wrong, and
nothing in the arithmetic flags it.

#### Best-Fit Unfolding and a Third PRF

A robust method does not insist that the residues agree exactly. It asks
which unfolding agrees *best*. `resolve_doppler_ambiguity` tries each
candidate `f = a₁ + n·p₁` permitted by the first PRF and scores it by the
squared circular distance between its folds and the residues measured at
the other PRFs:

```python
for n in range(int(np.ceil(max_doppler / prfs[0]))):
    f = apparent[0] + n * prfs[0]
    cost = 0.0
    for a, p in zip(apparent[1:], prfs[1:]):
        d = (f - a) % p
        cost += min(d, p - d) ** 2
```

The circular distance `min(d, p − d)` matters: a residue of 7.99 kHz at
an 8 kHz PRF is close to 0. How often does a two-PRF search go wrong?
With independent Gaussian residue errors `e₁`, `e₂` of standard deviation
`σ`, the candidates' folds at 8 kHz sit 1 kHz apart (because
`7 ≡ −1 mod 8`), the true one misses by `e₁ − e₂`, and the search fails
when `|e₁ − e₂| > 500 Hz` (Exercise 8.21). Since `e₁ − e₂` has standard
deviation `√2 σ`,

    P(wrong) = 2Q(500 Hz/(√2 σ)),

with `Q(x) = ½ erfc(x/√2)` the Gaussian tail probability. A third PRF adds a
second, independent vote, and a wrong candidate must now fit both.

**Example 8.26** (Best-fit unfolding with noisy measurements). For each
noise level the program draws 4000 seeded targets between 2 and 54 kHz of
Doppler, adds noise to their residues at 7, 8 and 9 kHz, and unfolds them
with two and three PRFs, counting results more than 1 kHz off as wrong:

```text
--- Example 8.26: Best-fit unfolding with noisy measurements
noise (Hz)   2 PRFs (7, 8 kHz) wrong   predicted 2Q(500/(sqrt2 s))   3 PRFs (7, 8, 9 kHz) wrong
       100                    0.0003                        0.0004                       0.0000
       200                    0.0800                        0.0771                       0.0010
       300                    0.2340                        0.2386                       0.0215
```

With two PRFs the error rate follows the prediction: 0.03 % at 100 Hz of
noise, 8 % at 200 Hz and 23 % at 300 Hz. A third PRF cuts it to 0, 0.1 %
and 2 %. This is why practical radars use three or more PRFs and search
for the best-fitting unfolding rather than solving the congruences.
Airborne medium-PRF radars cycle through several PRFs per look and accept
a target where enough of them agree. With several targets in one gate,
the residues must also first be matched target by target, a problem that
grows quickly with the number of targets.

#### Exercises

**Exercise 8.20.** In Exercise 8.18 the 10 kHz residue is measured as 4
instead of 3. What Doppler does the Chinese remainder theorem return, and
how large is the velocity error at 10 GHz?

<details><summary>Answer</summary>

`x ≡ 2 (mod 9)`, `x ≡ 4 (mod 10)` gives `x = 74`: an error of −9 kHz, or
−134.9 m/s. Changing `r₂` by one changes `x` by `9 × (9⁻¹ mod 10) = 81 ≡ −9`
(mod 90).

</details>

**Exercise 8.21.** Derive the two-PRF error probability `2Q(500/(√2σ))`
of Example 8.26 in detail, and say why it does not depend on the target's
Doppler.

<details><summary>Answer</summary>

Write the measured residues as `a₁ = f + e₁ (mod 7 kHz)` and
`a₂ = f + e₂ (mod 8 kHz)`. The candidates are `f_n = a₁ + 7n kHz`; the true
one, `n*`, has `f_{n*} = f + e₁`. At the 8 kHz PRF, candidate `n` misses `a₂` by
`(e₁ − e₂) − (n − n*) kHz` modulo 8 kHz, because `7 ≡ −1`. The offsets
`n − n*` cover every whole kHz once, so the search picks `n*` exactly when
`|e₁ − e₂| < 500 Hz`. The difference of two independent `N(0, σ²)` errors
is `N(0, 2σ²)`, so
`P(wrong) = P(|e₁ − e₂| > 500) = 2Q(500/(√2σ))`. The true Doppler enters
only through `n*`, which drops out.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill,
  2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
  McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
  Modern Radar: Basic Principles*, SciTech, 2010.
- G. W. Stimson, *Introduction to Airborne Radar*, 2nd ed., SciTech, 1998.
- D. C. Schleher, *MTI and Pulsed Doppler Radar*, Artech House, 1991.
- N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004.
- F. J. Harris, *On the use of windows for harmonic analysis with the
  discrete Fourier transform*, Proceedings of the IEEE, 1978.
- P. M. Woodward, *Probability and Information Theory, with Applications
  to Radar*, Pergamon Press, 1953.
