
### 5.2.2 Bandwidth Sets Resolution

The autocorrelation's width decides how close two targets can be and still be seen as two. This section shows that the width is set by the pulse's bandwidth, not its duration.

#### The Spectrum of the Output

Take the Fourier transform of the autocorrelation. `R_s` is the convolution of `s(t)` with `s*(−t)`, and the transform of `s*(−t)` is `S*(f)`, where `S(f)` is the pulse's spectrum. By the convolution theorem,

    R_s(t)  ⟷  S(f) S*(f) = |S(f)|².

The autocorrelation is the inverse transform of the pulse's *energy spectrum*. All phase information in `S(f)` has been discarded: the matched filter's transfer function is `S*(f)`, which undoes the phase of every frequency component so that all of them arrive at the output in phase at `t = 0`. That is the frequency-domain view of the soldiers falling into step in Section 5.1.2. Evaluating the inverse transform at `t = 0` gives Parseval's theorem, `R_s(0) = ∫|S(f)|² df = E`.

**Example 5.13** (The spectrum of the autocorrelation). The program takes the 127-lag autocorrelation of the 64-sample chirp, arranges it circularly in a 128-point array (lag 0 first, negative lags at the end), and compares its DFT with `|S_k|²`, the squared magnitude of the chirp's 128-point DFT:

```text
--- Example 5.13: The spectrum of the autocorrelation
64-sample chirp, 128-point DFTs:
  max |DFT(R) - |S|^2| / max |S|^2 < 1e-12: True
  max |Im DFT(R)| / max |S|^2 < 1e-12: True
  R(0) = 64.000000   (1/128) sum |S_k|^2 = 64.000000
```

The DFT of the autocorrelation is real, because `R` is Hermitian, and equals `|S|²` to rounding. The 128 points are enough because the autocorrelation has only 127 lags, so nothing wraps around (Example 5.12). Parseval's identity in its discrete form, `R(0) = (1/N) Σ|S_k|²`, returns the energy 64.

#### Width Is About 1/B

A function and its Fourier transform cannot both be narrow. If `|S(f)|²` occupies a band of width `B`, its inverse transform `R_s(t)` has a main lobe roughly `1/B` wide. This is the time–frequency uncertainty relation, the same mathematics as the diffraction of light through a slit, where a narrow slit spreads the beam wide (Chapter 2 met it as the antenna pattern). The quantum mechanics book meets it as the position–momentum uncertainty principle; Chapter 7 returns to that analogy for the ambiguity function.

For an unmodulated rectangular pulse of duration `τ`, the spectrum is `τ sinc(fτ)`, with `sinc(x) = sin(πx)/(πx)`. Its 3-dB bandwidth is `0.886/τ`, and its first nulls are at `±1/τ`, so `B ≈ 1/τ`. The bandwidth is tied to the duration. The autocorrelation is a triangle of half-width `τ`, which is also `≈ 1/B`. For a chirp the two are independent: a 64-sample chirp sweeping `B = 0.25` cycles per sample has a nearly flat spectrum of width `B`, so its autocorrelation is close to the inverse transform of a rectangle, `sinc(Bt)`, with first nulls at `±1/B` and a 3-dB width of `0.886/B`.

**Example 5.14** (The width of the main lobe). The 3-dB width of an output `|y|` is the width of the region where `|y|² ≥ |y_peak|²/2`. For the triangle `1 − |t|/τ` it is the solution of `1 − |t|/τ = 1/√2`, a width of `2τ(1 − 1/√2)`. For the chirp, the program measures it with `compressed_pulse_metrics(output, sample_rate, upsample=64)`, which interpolates the output by zero-padding its FFT and finds the half-power points:

```text
--- Example 5.14: The width of the main lobe
3-dB width of the matched-filter output |y| (samples; fs = 1):
  rectangular, 64 samples (B ~ 1/64):  37.49   = 2 tau (1 - 1/sqrt 2) = 0.5858 tau
  linear FM, B = 0.25, T = 64:         3.50   sinc estimate 0.8859/B = 3.54
  first nulls: rectangular +/-64 samples (= tau), chirp ~ +/-4 samples (= 1/B); ratio 16 = BT
```

The two pulses have the same energy and the same duration, yet the chirp's peak is about ten times narrower at the 3-dB points and sixteen times narrower between nulls. The 3.50 samples differ from the ideal 3.54 by about 1 %, because the spectrum of a finite chirp is not quite a rectangle (Chapter 6 shows its ripples). The ratio of null widths, `τ/(1/B) = Bτ = 16`, is the *compression ratio*. A chirping bird whose two-second song sweeps a wide range of pitch can be squeezed, by a filter matched to the song, into a click.

#### Range Resolution c/(2B)

Two targets at ranges `R₁` and `R₂` return two echoes delayed by `2R₁/c` and `2R₂/c`. The matched-filter output is the sum of two copies of the autocorrelation, one centred at each delay. If the copies are farther apart than the autocorrelation's main-lobe width, the output has two peaks and the targets are *resolved*. If they are closer, the bumps merge into one. With a main-lobe width of about `1/B`, the delays must differ by about `1/B`, and the ranges by

    ΔR = c/(2B).

The factor 2 is the round trip. For the unmodulated pulse of Chapter 1, `B ≈ 1/τ` turns this into `cτ/2`, which is why the resolution first looked like a statement about pulse length. It is really a statement about bandwidth, and a long pulse with a wide bandwidth gets both the energy and the resolution.

**Example 5.15** (One peak or two). Two equal echoes, in phase, are separated by a few samples, and the program counts the local maxima of the output above half its maximum. A flat top counts as one peak. It then evaluates `c/(2B)` for three radars, checking it against `pulse_range_resolution(1/B)`:

```text
--- Example 5.15: One peak or two
two equal, in-phase echoes; matched-filter output peaks above half the maximum:
  rectangular, 64 samples  separation  32 samples: 1 peak
  rectangular, 64 samples  separation  64 samples: 1 peak
  rectangular, 64 samples  separation  96 samples: 2 peaks
  linear FM, B T = 16      separation   2 samples: 1 peak
  linear FM, B T = 16      separation   4 samples: 1 peak
  linear FM, B T = 16      separation   8 samples: 2 peaks
  S-band, 1 us pulse (B = 1 MHz)     c/(2B) = 149.9 m
  X-band SAR, B = 300 MHz            c/(2B) = 0.4997 m
  77 GHz automotive, B = 1 GHz       c/(2B) = 0.1499 m
```

For the rectangular pulse the boundary is exactly one pulse length. At a separation of 64 samples the two triangles add to a flat plateau, `(64 − u) + u = 64`, with no dip at all; at 96 the dip is down to half the peak. The chirp resolves the same two echoes at a separation of 8 samples, `2/B`, and merges them at 4. The real-world figures show what bandwidth buys: 150 m for a 1 MHz surveillance radar, half a metre for an X-band SAR satellite with 300 MHz, and 15 cm for a 77 GHz automotive radar with 1 GHz, fine enough to separate a pedestrian from the car beside them. The in-phase assumption matters. Two real echoes have independent carrier phases, and when they arrive in antiphase their bumps partly cancel, so the measured resolution of a real radar is a statistical quantity near `c/(2B)`, not a sharp threshold.

#### Exercises

**Exercise 5.13.** Prove that the Fourier transform of `R_s(t) = ∫ s(u) s*(u − t) du` is `|S(f)|²`.

<details><summary>Answer</summary>

Transform term by term: `∫ R_s(t) e^{−i2πft} dt = ∫∫ s(u) s*(u − t) e^{−i2πft} du dt`. Substitute `v = u − t` for `t`, so `e^{−i2πft} = e^{−i2πfu} e^{+i2πfv}`. The double integral factors into `∫ s(u) e^{−i2πfu} du · ∫ s*(v) e^{+i2πfv} dv = S(f) S*(f)`.

</details>

**Exercise 5.14.** For the rectangular pulse, compute the 3-dB width of the spectrum `|S(f)|²` and the 3-dB width of the matched-filter output, and their product. Compare with the chirp of Example 5.14.

<details><summary>Answer</summary>

`sinc²(fτ) = 1/2` at `fτ = 0.443`, a width of `0.886/τ`; the output's 3-dB width is `0.586τ`. Their product is 0.519, a number fixed by the pulse shape. For the chirp the output width is `≈ 0.886/B`, so the product with its bandwidth `B` is about 0.886, but the output width is `BT = 16` times smaller than the pulse duration. A rectangular pulse cannot have a product of time-span and bandwidth far from 1; a chirp can.

</details>

**Exercise 5.15.** An airport approach radar must separate two aircraft 15 m apart in range, and an automotive radar must separate objects 10 cm apart. What bandwidth does each need?

<details><summary>Answer</summary>

`B = c/(2ΔR)`: 9.993 MHz for 15 m and 1.499 GHz for 0.1 m. The first is easy for any modern radar; the second is why automotive radars moved to the 77–81 GHz band, where several gigahertz of spectrum are allocated.

</details>

## 5.3 Mismatch Loss

The matched filter is an ideal. Older receivers approximated it with whatever analogue filter they had, and modern ones deliberately mismatch it to lower sidelobes (Chapter 6). This sub chapter measures what a mismatch costs.

### 5.3.1 Filter Efficiency

One number grades any filter against the matched filter: the fraction of the attainable SNR it delivers.

#### Efficiency and Mismatch Loss

For a pulse `s` and any filter `h`, define the *efficiency*

    η = max_t |(s ∗ h)(t)|² / (‖s‖² ‖h‖²) ≤ 1.

The numerator is the filter's best output signal power, at whatever instant it peaks; the denominator is what the matched filter would deliver for a filter of the same energy, by Cauchy–Schwarz. The ratio is the output SNR of `h` divided by the bound `E/σ²`, so it is the SNR that the mismatch costs. The *mismatch loss* is `−10 log₁₀ η` dB. The module's `filter_efficiency(pulse, impulse_response)` computes `η` with an FFT convolution, on whatever grid both are sampled on; the sample spacing cancels between numerator and denominator.

Because `η` is a ratio of the overlap to the energies, it is blind to the filter's gain and to its delay. It depends only on the filter's *shape* relative to the pulse, which is the angle between them in the language of Section 5.1.2. Taking the maximum over `t` matters: a receiver samples at the instant its own filter peaks, not where the matched filter would.

**Example 5.16** (The efficiency of a boxcar). The 16-sample rectangular pulse through boxcars of `L` samples. From Example 5.3, the efficiency is the SNR `min(L, N)²/L` divided by the bound `N`:

    η = min(L, N)² / (N L) = L/N for L ≤ N,  N/L for L ≥ N.

```text
--- Example 5.16: The efficiency of a boxcar
rectangular pulse of 16 samples through a boxcar of L samples:
  L =  4: efficiency 0.2500   mismatch loss  6.02 dB
  L =  8: efficiency 0.5000   mismatch loss  3.01 dB
  L = 16: efficiency 1.0000   mismatch loss  0.00 dB
  L = 32: efficiency 0.5000   mismatch loss  3.01 dB
  L = 64: efficiency 0.2500   mismatch loss  6.02 dB
```

A factor of two in either direction costs 3.01 dB, a factor of four 6.02 dB. A boxcar is the matched filter of a rectangular pulse: in analogue form it is the *integrate-and-dump* circuit, which integrates the input for exactly one pulse length and is then sampled and reset.

#### A Flat Maximum

Near the optimum, small mismatches cost very little. Efficiency is a smooth function of the filter's parameters with a maximum of 1 at the matched filter, so its slope there is zero and the loss grows only quadratically with the error. A designer can be off by a fair margin before paying much. A pair of Gaussians shows this in closed form. A pulse `e^{−t²/(2a²)}` through a filter `e^{−t²/(2b²)}` peaks at `t = 0`, where the overlap is `∫ e^{−t²/(2a²) − t²/(2b²)} dt = √(2π) ab/√(a² + b²)`. The energies are `√π a` and `√π b`. So

    η = 2ab/(a² + b²) = 2r/(1 + r²),   r = b/a.

It is symmetric in `r` and `1/r`, like the boxcar, and it is flat at `r = 1`: writing `r = 1 + ε` gives `η ≈ 1 − ε²/2`.

**Example 5.17** (A Gaussian pulse through a Gaussian filter). With `a = 20` samples, `filter_efficiency` on the sampled Gaussians against the closed form:

```text
--- Example 5.17: A Gaussian pulse through a Gaussian filter
Gaussian pulse exp(-t^2/2a^2), filter exp(-t^2/2b^2), a = 20 samples:
  b/a = 1.0: efficiency 1.0000   2ab/(a^2+b^2) = 1.0000   loss 0.00 dB
  b/a = 1.5: efficiency 0.9231   2ab/(a^2+b^2) = 0.9231   loss 0.35 dB
  b/a = 2.0: efficiency 0.8000   2ab/(a^2+b^2) = 0.8000   loss 0.97 dB
  b/a = 4.0: efficiency 0.4706   2ab/(a^2+b^2) = 0.4706   loss 3.27 dB
```

A filter 50 % too long costs 0.35 dB and one twice too long costs 0.97 dB, against 3.01 dB for a boxcar twice too long. The Gaussians lose gently because they are smooth: their overlap degrades gradually as the widths part. The lesson carries over to the analogue filters below. Their optima are broad, so an approximate filter costs well under a decibel if its bandwidth is chosen well.

#### Exercises

**Exercise 5.16.** Derive `η = 2ab/(a² + b²)` for the Gaussian pair, and find the width ratio `b/a > 1` at which the loss reaches 1 dB.

<details><summary>Answer</summary>

The derivation is in the text: the overlap integral is a Gaussian integral with `1/c² = 1/a² + 1/b²`, giving `√(2π) c = √(2π) ab/√(a² + b²)`, and `∫ e^{−t²/a²} dt = √π a`. For 1 dB, `2r/(1 + r²) = 10^{−0.1}`, that is `r² − 2·10^{0.1} r + 1 = 0`, with roots `r = 10^{0.1} ± √(10^{0.2} − 1) = 2.024` and `0.494`. The program confirms that `filter_efficiency` gives 1.000 dB at `r = 2.024`.

</details>

**Exercise 5.17.** Why is the efficiency unchanged when the filter is multiplied by a gain or delayed? Give a receiver-level reason as well as the algebraic one.

<details><summary>Answer</summary>

Algebraically, a gain `K` multiplies the numerator by `|K|²` and `‖h‖²` by `|K|²`, and a delay shifts the output without changing its maximum or `‖h‖²`. At the receiver level, amplification after the noise has entered raises signal and noise together, and a delay only moves the instant at which the receiver must sample. Neither changes the SNR at the best sampling instant.

</details>

### 5.3.2 The RC Low-Pass

An analogue receiver of the 1940s did not correlate with a replica. It passed the echo through its intermediate-frequency (IF) amplifier, whose passband acted as a filter of some bandwidth `B`, and detected the result. The designer's only free parameter was `B`. The simplest model of such a filter is a single-pole RC low-pass at baseband.

#### The RC Filter's Response to a Rectangular Pulse

A single-pole low-pass has impulse response `h(t) = e^{−t/RC}` for `t ≥ 0` and transfer function `H(f) = RC/(1 + i2πf RC)`. Its power response falls to half (3 dB) at `f = 1/(2πRC)`. The convention here, as in the course, is that `B` is the *two-sided* 3-dB width, the width of the IF passband centred on the carrier, so the baseband cutoff is `B/2`:

    1/(2πRC) = B/2,   RC = 1/(πB).

Feed it a rectangular pulse of unit height on `0 ≤ t ≤ τ`. The output charges like a capacitor, `y(t) = RC(1 − e^{−t/RC})`, until the pulse ends, and then decays. Its peak is at the end of the pulse, `y(τ) = RC(1 − e^{−x})`, where

    x = τ/RC = πBτ.

The energies are `‖s‖² = τ` and `‖h‖² = ∫₀^∞ e^{−2t/RC} dt = RC/2`. Therefore

    η_RC = RC²(1 − e^{−x})² / (τ · RC/2) = 2(1 − e^{−x})²/x.

**Example 5.18** (The RC filter, closed form against convolution). The module's `rect_mismatch_efficiency(bandwidth_time, kind="rc")` does not use the formula. It samples the pulse and the filter on a grid of 400 points per pulse length, convolves them, and calls `filter_efficiency`. The program compares the two over a wide range of `Bτ`:

```text
--- Example 5.18: The RC filter, closed form against convolution
rectangular pulse through an RC low-pass (B = two-sided 3-dB bandwidth, x = pi B tau):
  B tau    RC loss    formula   2(1 - e^-x)^2/x
   0.05    5.702 dB   5.702 dB   0.2690
   0.20    1.594 dB   1.594 dB   0.6927
   0.40    0.891 dB   0.891 dB   0.8145
   1.00    2.345 dB   2.345 dB   0.5828
   2.00    4.988 dB   4.988 dB   0.3171
   5.00    8.950 dB   8.951 dB   0.1273
```

The convolution agrees with the formula to a thousandth of a decibel. The loss is 1.59 dB at `Bτ = 0.2`, has a minimum of 0.89 dB near `Bτ = 0.4`, and rises to 2.34 dB at `Bτ = 1` and 4.99 dB at `Bτ = 2`. The two ends fail for opposite reasons. A narrow filter (small `x`) responds so slowly that the output has barely begun to rise when the pulse ends: `η ≈ 2x`. A wide filter (large `x`) lets the output reach the pulse's full height, but its noise grows as `B` while the signal peak saturates: `η ≈ 2/x`. A wide filter keeps paying.

#### The Optimum Bandwidth Bτ = 0.4

Between the two failures there is a best bandwidth. Differentiate `(1 − e^{−x})²/x` with respect to `x`:

    d/dx [(1 − e^{−x})²/x] = [2x(1 − e^{−x})e^{−x} − (1 − e^{−x})²] / x².

Setting this to zero and dividing by `1 − e^{−x}`, which is positive, leaves the condition

    2x e^{−x} = 1 − e^{−x}.

It has no closed-form solution, but Newton's method converges in a few steps.

**Example 5.19** (The best RC bandwidth). The program solves the condition by Newton's method from `x = 1` and by bracketing (`brentq`), and compares with `optimum_mismatch("rc")`, which maximizes the convolution-based efficiency numerically. It also translates the result into a filter for the S-band radar's 1 μs pulse:

```text
--- Example 5.19: The best RC bandwidth
root of 2x e^-x = 1 - e^-x by Newton from x = 1: 1.281718, 1.256525, 1.256431, 1.256431
  x* = 1.2564, B tau = x*/pi = 0.3999, efficiency 0.8145, loss 0.891 dB
  optimum_mismatch('rc'): B tau = 0.3999, loss 0.891 dB
  1 us pulse: B = 400 kHz, baseband cutoff 200 kHz, RC = 0.796 us
```

Newton's iterates double their correct digits at each step, the quadratic convergence of a simple root. The root `x = 1.2564` gives `Bτ = 0.400` and a loss of 0.89 dB, the classic rule `Bτ ≈ 0.4` for a single-tuned IF stage (Skolnik 2001). For a 1 μs pulse the best RC filter has a 400 kHz IF bandwidth and a time constant of 0.796 μs, a little shorter than the pulse. The optimum is broad: the table of Example 5.18 shows that halving the bandwidth to `Bτ = 0.2` costs only 0.70 dB more.

#### Exercises

**Exercise 5.18.** Derive the optimum of the RC filter, `2x e^{−x} = 1 − e^{−x}`, and solve it for `x = τ/RC` and `Bτ`.

<details><summary>Answer</summary>

Differentiate `(1 − e^{−x})²/x` as in the text. The derivative vanishes where `2x e^{−x} = 1 − e^{−x}`. The root is `x = 1.2564`, so `Bτ = x/π = 0.400` and the loss is 0.89 dB.

</details>

**Exercise 5.19.** Derive the asymptotes `η ≈ 2x` for `x ≪ 1` and `η ≈ 2/x` for `x ≫ 1`. What losses do they predict at `Bτ = 0.05` and `Bτ = 5`, and how do these compare with Example 5.18?

<details><summary>Answer</summary>

For small `x`, `1 − e^{−x} ≈ x`, so `η ≈ 2x²/x = 2x`. For large `x`, `e^{−x} → 0` and `η ≈ 2/x`. At `Bτ = 0.05`, `x = 0.157` and `2x` gives 5.03 dB against the exact 5.70 dB; the next term, `1 − e^{−x} ≈ x(1 − x/2)`, makes up most of the difference. At `Bτ = 5`, `2/x` gives 8.95 dB, equal to the exact value to two decimals, since `e^{−15.7}` is negligible.

</details>

**Exercise 5.20.** An older radar uses a 10 μs pulse and a single-tuned IF filter. What IF bandwidth and what time constant should it have?

<details><summary>Answer</summary>

`B = 0.400/τ = 40.0 kHz`, and `RC = τ/x = 10 μs/1.2564 = 7.96 μs`. Every time in Example 5.19 scales with the pulse length, since only `Bτ` matters.

</details>

### 5.3.3 The Brick-Wall Low-Pass

The opposite idealization of an IF filter is a perfectly flat passband with vertical edges, a *brick wall*. It is not realizable, but it bounds what a sharp multi-stage filter can do, and its analysis introduces a function that appears again in Chapter 6.

#### The Sine-Integral Formula

A brick-wall low-pass with cutoff `B/2` (two-sided width `B`) has impulse response `h(t) = sinc(Bt) = sin(πBt)/(πBt)`, whose transform is `1/B` for `|f| < B/2` and 0 outside. Centre the rectangular pulse on `|t| ≤ τ/2`. The output is the integral of the filter over the pulse's span:

    y(t) = ∫_{t−τ/2}^{t+τ/2} sinc(Bu) du = (1/(πB)) [Si(πB(t + τ/2)) − Si(πB(t − τ/2))],

where `Si(z) = ∫₀^z (sin w / w) dw` is the *sine integral*. It rises from 0, overshoots to about 1.85 at `z = π`, and settles in decaying ripples to `π/2`. By symmetry the output is even in `t`. At the centre, `y(0) = (2/(πB)) Si(πBτ/2)`. The energies are `‖s‖² = τ` and `‖h‖² = ∫ sinc²(Bt) dt = 1/B`. If the output peaks at the centre,

    η = B y(0)²/τ = (2/π)² Si(πBτ/2)² / (Bτ).

There is a condition hidden in "if". Sharp filters ring, and a wide brick wall reproduces the pulse with Gibbs overshoots at both edges. The centre stays the peak only while the output is curved downward there, `y″(0) < 0`. Differentiating, `y′(t) = sinc(B(t + τ/2)) − sinc(B(t − τ/2))`, and `y″(0) = 2B sinc′(Bτ/2)`, which is negative only while `Bτ/2` lies before the first minimum of the sinc function.

**Example 5.20** (The ideal low-pass and the sine integral). `rect_mismatch_efficiency(bandwidth_time, kind="ideal")` convolves the pulse with a sinc truncated to `±2000τ` on a grid of 100 points per pulse length and takes the true maximum. The program compares it with the centre formula and with the sine-integral expression maximized over `t`:

```text
--- Example 5.20: The ideal low-pass and the sine integral
rectangular pulse through a brick-wall low-pass of cutoff B/2:
  B tau    module loss   Si formula (centre)   Si, true peak   peak at t/tau
    0.5     3.307 dB     3.308 dB              3.308 dB       +0.000
    1.0     1.183 dB     1.183 dB              1.183 dB       +0.000
    2.0     1.581 dB     1.580 dB              1.580 dB       +0.000
    3.0     4.423 dB     4.566 dB              4.423 dB       +0.167
  centre is a maximum while B tau/2 < first minimum of sinc, u = 1.4303: B tau < 2.86
  Si(inf) = pi/2: Si(1e6) = 1.570795
```

Up to `Bτ = 2` all three agree. At `Bτ = 3` the output's largest value has moved off-centre to `t = ±0.167τ`, an overshoot near each edge of the pulse, and the centre formula overstates the loss by 0.14 dB; the module, which takes the true maximum, agrees with the maximized sine-integral expression. The first minimum of `sinc(u)` is at `u = 1.4303` (where `tan πu = πu`), so the centre formula holds for `Bτ < 2.86`. For very wide filters `Si → π/2`, and the centre formula tends to `η → 1/(Bτ)`: the signal is captured whole and the noise grows in proportion to `B`.

#### The Optimum Bτ = 1.37 and a Comparison

Maximizing the centre formula (valid there, since the optimum lies well below 2.86) requires the derivative of `Si(πb/2)²/b` with respect to `b = Bτ` to vanish. With `Si′(z) = sin z/z`, the condition simplifies to

    2 sin(πBτ/2) = Si(πBτ/2).

**Example 5.21** (The best brick wall, and the three filters side by side). The program finds the optimum three ways: `optimum_mismatch("ideal")` on the module's convolution, a bounded scalar maximization of the sine-integral formula, and the root of the stationarity condition:

```text
--- Example 5.21: The best brick wall, and the three filters side by side
  module: B tau = 1.371, loss 0.84 dB;  Si formula: B tau = 1.371, loss 0.84 dB
  stationarity 2 sin(pi B tau/2) = Si(pi B tau/2): B tau = 1.3709
  filter on a rectangular pulse     best B tau   loss
  matched (integrate and dump)        -        0.00 dB
  RC low-pass                        0.400     0.89 dB
  brick-wall low-pass                1.371     0.84 dB
```

The brick wall's best bandwidth is `Bτ = 1.371`, with a loss of 0.84 dB. These are the classic rules for choosing an IF bandwidth for a rectangular pulse: about `0.4/τ` for a single-tuned stage and about `1.37/τ` for a sharp, flat filter, with losses under a decibel either way (Skolnik 2001).

The comparison holds a surprise. The brick wall, the "better" filter in the sense of a flatter passband and steeper skirts, beats the humble RC by only 0.05 dB, and it does so at more than three times the bandwidth. Neither is the right shape. The rectangular pulse's spectrum is `sinc(fτ)`, and the matched filter's transfer function is its conjugate, with sidelobes and nulls; neither a rolled-off single pole nor a flat rectangle reproduces it. Both lose about the same 0.9 dB. The wide optimum of the brick wall also has an advantage the table does not show: its 3-dB bandwidth comfortably passes a pulse whose carrier is offset by a Doppler shift or an oscillator drift, while the RC filter's narrow 0.4/τ does not. Chapter 6 meets the deliberate version of this trade: a matched filter mismatched on purpose, with a taper, to lower its sidelobes at a cost in SNR.

#### Exercises

**Exercise 5.21.** Derive the brick-wall efficiency `η = (2/π)² Si(πBτ/2)²/(Bτ)` from the output `y(0)` and the two energies, and check that it tends to `1/(Bτ)` for wide filters.

<details><summary>Answer</summary>

`y(0) = ∫_{−τ/2}^{τ/2} sinc(Bu) du`. Substitute `w = πBu`: `y(0) = (1/(πB)) ∫_{−πBτ/2}^{πBτ/2} (sin w/w) dw = (2/(πB)) Si(πBτ/2)`. Then `η = y(0)²/(τ · 1/B) = (4/(π²B²)) Si² · B/τ = (2/π)² Si²/(Bτ)`. As `Bτ → ∞`, `Si → π/2` and `η → 1/(Bτ)`.

</details>

**Exercise 5.22.** Show that the centre of the brick-wall output is a local maximum only for `Bτ < 2.86`, and explain physically what happens beyond.

<details><summary>Answer</summary>

`y″(0) = 2B sinc′(Bτ/2)`, negative while `sinc` is still falling, that is before its first minimum. The minimum is where `d/du [sin(πu)/(πu)] = 0`, that is `tan(πu) = πu`, at `u = 1.4303`, so `Bτ < 2.861`. Beyond, the filter's impulse response is short compared with the pulse, the output follows the rectangle's flat top, and Gibbs ringing puts the largest values near the edges, at `t = ±0.167τ` for `Bτ = 3`.

</details>
