# Chapter 5 — The Matched Filter

A radar receiver hears very little. The echo of a small aircraft at 100 km is far weaker than the transmitted pulse, and it arrives buried in the thermal hiss of the receiver. Chapter 4 showed how to decide whether an echo is present once the signal-to-noise ratio (SNR) of a sample is known: a threshold on the envelope, a false-alarm probability fixed in advance, and a detection probability read from the Marcum Q function. A steady target needs about 13.2 dB of SNR for a 90 % chance of detection at a false-alarm probability of 10⁻⁶. That chapter took the SNR as given. This chapter asks how to make it as large as possible.

The answer is one of the cleanest results in engineering. Among all linear filters, the one that maximizes the output SNR at a chosen instant is the time-reversed, complex-conjugated copy of the transmitted pulse. It is called the *matched filter*, and the SNR it delivers depends on the pulse only through its energy. The shape of the pulse, its peak power, its duration and its modulation do not appear. This is the reason radar designers count joules on target rather than watts, and it is the foundation of everything that follows: pulse compression in Chapter 6, the ambiguity function in Chapter 7, and the coherent Doppler processing of Chapter 8 are all matched filters seen from different sides.

After this chapter you will be able to derive the matched filter from the Cauchy–Schwarz inequality and say exactly when it is optimal; show that its output is the autocorrelation of the pulse, and read the range resolution `c/(2B)` off that autocorrelation's width; compute the *mismatch loss* of a practical receiver filter, including the classic RC and brick-wall approximations of an analogue receiver and their optimum bandwidths `Bτ ≈ 0.4` and `Bτ ≈ 1.37`; and compute the *straddle loss* that a digital receiver pays when the echo's peak falls between its samples. Every number is computed by the book's program `book/examples/ch05.py` with the course module `radar.py`, and the chapter's notebook `notebooks/ch05-matched-filter.ipynb` draws the pictures: the four autocorrelations, the mismatch-loss curves and the straddle loss against sampling phase.

A picture to carry through the chapter is a key and a lock. The transmitted pulse is the pattern of the key's teeth. The matched filter is a lock cut to that pattern, and it turns fully only when the key slides into place at the right instant. Noise is a random jumble of teeth: it moves the pins a little at every position but never lines them all up at once. Any other lock, cut to a different pattern, still turns partway for the right key. How far it turns is its *efficiency*, and the shortfall is the mismatch loss of Sub chapter 5.3.

## 5.1 The Optimum Linear Filter

This sub chapter sets up the receiver as a linear filter acting on signal plus white noise, computes the SNR of an arbitrary filter, and finds the best one. Section 5.1.1 builds the model, Section 5.1.2 proves the bound with the Cauchy–Schwarz inequality, and Section 5.1.3 draws the engineering consequence: only energy counts.

### 5.1.1 Signal, Noise and a Linear Filter

Before optimizing anything, we need a precise statement of what the receiver sees and what a filter does to each part of it.

#### The Received Signal at Complex Baseband

A radar transmits a pulse on a carrier of frequency `f_c`, for example 3 GHz for an S-band surveillance radar or 77 GHz for an automotive sensor. The receiver mixes the echo down to zero frequency with two local oscillators 90° apart and keeps both outputs, the in-phase part `I` and the quadrature part `Q`, as one complex number `I + iQ`. This is *complex baseband*. The course uses the convention

    real RF signal = √2 · Re{ s(t) e^{+i2πf_c t} },

so that `|s(t)|²` is the RF power averaged over a carrier cycle, in watts at a 1 Ω reference, and `Σ|s_k|² Δt` is the pulse energy in joules. The function `rect_pulse(duration, sample_rate, amplitude)` follows it: an amplitude of `√1000` gives a 1 kW pulse. With this sign convention, a target at range `R` returns `s(t − 2R/c) e^{−i4πR/λ}`, a delayed copy of the pulse multiplied by a phase that depends on the range in wavelengths; Chapter 8 builds Doppler processing on that phase.

The receiver therefore sees

    x(t) = a s(t − t₀) + n(t),

where `t₀ = 2R/c` is the round-trip delay, `a` is a complex amplitude that holds the target's reflectivity and the unknown carrier phase, and `n(t)` is noise. The noise is *white*: its power spectral density is flat across the band, two-sided density `N₀/2` for a real signal, with `N₀ = kT₀F` from Chapter 4. Sampled at complex baseband, white noise becomes a sequence of independent *circular* complex Gaussian numbers. "Circular" means that the real and imaginary parts are independent Gaussians of equal variance, so the noise has no preferred phase. If the total power per sample is `σ² = E|n|²`, each quadrature carries `σ²/2`. The module's `complex_noise(shape, power, rng)` draws exactly this.

**Example 5.1** (Complex noise, one sample at a time). The program draws 200,000 samples with `σ² = 1` and measures their statistics. Chapter 4 showed that `|n|²/(σ²/2)` is chi-square with 2 degrees of freedom, which is the same as saying that `|n|²` is exponential with mean `σ²`: `P(|n|² > t) = e^{−t/σ²}`.

```text
--- Example 5.1: Complex noise, one sample at a time
200000 samples of complex_noise with power sigma^2 = 1:
  mean |n|^2 = 0.9963   var(Re n) = 0.4988   var(Im n) = 0.4975   mean(Re n Im n) = -0.0005
  fraction with |n|^2 > 3: 0.0499   exponential law e^-3 = 0.0498
  echo of amplitude 1 in noise of power 4: per-sample SNR -6.02 dB
```

The power splits evenly between the quadratures, the quadratures are uncorrelated, and the tail matches the exponential law; every measured number is within four standard errors of its prediction (the standard error of the mean power is `1/√200000 ≈ 0.0022`). The last line defines the starting point of the chapter: an echo whose amplitude is 1 in noise of power 4 has a per-sample SNR of `10 log₁₀(1/4) = −6.02 dB`. Hiss under a whisper is the right picture: no single sample tells you that the echo is there.

#### What a Filter Does to White Noise

The receiver passes `x` through a linear, time-invariant filter with impulse response `h`. In discrete time the output is the convolution

    y_n = Σ_k h_k x_{n−k}.

Linearity lets us follow signal and noise separately. Consider the noise first. Each output sample is a weighted sum of independent input samples, so its variance is the sum of the individual variances:

    E|Σ_k h_k n_{n−k}|² = Σ_k Σ_l h_k h_l* E[n_{n−k} n*_{n−l}] = σ² Σ_k |h_k|².

The cross terms vanish because `E[n_i n_j*] = 0` for `i ≠ j`, which is what "white" means in discrete time. The output noise power is the input noise power times the filter's energy `Σ|h|²`. In continuous time the same steps give `(N₀/2) ∫|h(u)|² du` for real noise of two-sided density `N₀/2`.

A filter does one more thing to noise: it correlates it. Neighbouring outputs share input samples, so `E[y_{n+1} y_n*] = σ² Σ_k h_{k+1} h_k*`, which is generally not zero. The output noise is no longer white. It is still Gaussian, because a sum of Gaussians is Gaussian, so the detection theory of Chapter 4 still applies sample by sample.

**Example 5.2** (Filtering white noise). The program filters 400,000 samples of noise of power 2 with the arbitrary complex filter `h = [1, −2i, 3, 1 + i]`, whose energy is `1 + 4 + 9 + 2 = 16`. The predicted output power is `2 × 16 = 32`. The lag-1 correlation is `2(h₁h₀* + h₂h₁* + h₃h₂*) = 2(−2i + 6i + 3 + 3i) = 6 + 14i`:

```text
--- Example 5.2: Filtering white noise
h = [1, -2i, 3, 1+i], sum |h|^2 = 16, input noise power 2
  output noise power: measured 32.041   sigma^2 sum|h|^2 = 32
  lag-1 correlation of the output: measured +5.99+14.04i   predicted +6+14i
```

Both agree to the Monte Carlo accuracy. The rule `σ² Σ|h|²` is the whole story of what a linear filter does to the power of white noise; the shape of `h` matters only through its energy. The signal is different: what the filter does to it depends on how well `h` lines up with the pulse.

#### The Output SNR of Any Linear Filter

Now the signal. Take the echo noise-free, `x = s(t − t₀)`, and sample the output at `t₀`. Setting `t₀ = 0` to simplify the algebra, the signal part of that sample is

    y_s(0) = ∫ h(u) s(−u) du,

the overlap of the filter with the time-reversed pulse. Define the output SNR as the power of this signal sample divided by the power of the noise in the same sample. For real signals in noise of two-sided density `N₀/2`,

    SNR = |∫ h(u) s(−u) du|² / ((N₀/2) ∫ |h(u)|² du).

For complex baseband samples with noise power `σ²` per sample, the same reasoning gives

    SNR = |Σ_k h_k s_{−k}|² / (σ² Σ_k |h_k|²).

The numerator rewards a filter that overlaps the pulse; the denominator charges it for every bit of energy it has, overlapping or not, because every tap admits noise. A filter that is too short ignores part of the signal. A filter that is too long collects noise from instants when no signal is there.

**Example 5.3** (A boxcar of the wrong length). A rectangular pulse of `N = 16` samples of amplitude 1 enters a *boxcar* filter, `L` taps all equal to 1, in noise of power 1. The boxcar adds up `L` consecutive samples. At its best alignment its peak signal is `min(L, N)`, the number of pulse samples it can cover, and its noise power is `L`, so

    SNR(L) = min(L, N)² / L.

The program computes the peak of the actual convolution and the noise power `Σ|h|²` and compares with the closed form:

```text
--- Example 5.3: A boxcar of the wrong length
rectangular pulse of N = 16 samples, amplitude 1, noise power 1 per sample
  boxcar L   peak signal   noise power   output SNR   closed form min(L,N)^2/L
        4           4             4     4.00 ( 6.02 dB)     4.00
        8           8             8     8.00 ( 9.03 dB)     8.00
       16          16            16    16.00 (12.04 dB)    16.00
       32          16            32     8.00 ( 9.03 dB)     8.00
       64          16            64     4.00 ( 6.02 dB)     4.00
```

The SNR peaks at `L = N`, where it equals 16, and falls symmetrically on either side: half the length or twice the length both cost 3.01 dB. Fishing with a net is a fair picture. A net smaller than the shoal misses fish; a net larger than the shoal drags in weed. The best net has exactly the shape of the shoal, and for a rectangular pulse that is a boxcar of the same length. Section 5.1.2 shows that this is a special case of a general rule.

#### Exercises

**Exercise 5.1.** Show that `|n|²` of a circular complex Gaussian sample of power `σ²` is exponential with mean `σ²`. What is the probability that a noise sample is 10 dB above the mean noise power?

<details><summary>Answer</summary>

Write `n = n_I + i n_Q` with independent quadratures of variance `σ²/2`. The joint density in polar coordinates `(r, φ)` is `(r/(πσ²)) e^{−r²/σ²}`; integrating over `φ` gives the Rayleigh density of `r`, and changing variable to `p = r²` gives `(1/σ²) e^{−p/σ²}`, the exponential density. Hence `P(|n|² > 10σ²) = e^{−10} = 4.54×10⁻⁵`. The program's Monte Carlo of four million samples finds `4.35×10⁻⁵`, within its standard error of `3.4×10⁻⁶`.

</details>

**Exercise 5.2.** A boxcar of 4 taps filters white noise. Compute the correlation coefficient between neighbouring outputs, `E[y_{n+1} y_n*]/E|y_n|²`. Why does this matter to a detector that estimates the noise level from nearby samples, as the CFAR detectors of Chapter 9 do?

<details><summary>Answer</summary>

`σ² Σ h_{k+1} h_k* = 3σ²` and `σ² Σ|h|² = 4σ²`, so the coefficient is `3/4` (the program measures 0.750). Neighbouring output samples are far from independent, so averaging `M` adjacent ones gives much less than `M` independent looks at the noise. A noise estimator must use samples spaced by at least the filter length, or account for the correlation.

</details>

**Exercise 5.3.** A receiver integrates only 12 samples of a 16-sample rectangular pulse. Using the reasoning of Example 5.3, find the SNR it delivers as a fraction of the best possible, and the loss in dB.

<details><summary>Answer</summary>

The peak signal is 12 and the noise power 12σ², so the SNR is `12²/12 = 12` against 16 for the 16-tap boxcar: a fraction `12/16 = 0.75`, or a loss of `−10 log₁₀ 0.75 = 1.25 dB`. The module's `filter_efficiency(rect_pulse(16, 1.0), np.ones(12))` returns 0.7500.

</details>

### 5.1.2 The Cauchy–Schwarz Bound

The SNR of Section 5.1.1 is a ratio of an overlap squared to a product of energies. One inequality bounds every ratio of that kind, and its equality case names the optimum filter.

#### The Cauchy–Schwarz Inequality

For complex vectors `f` and `g` with inner product `⟨f, g⟩ = Σ_k f_k g_k*`, the *Cauchy–Schwarz inequality* states

    |⟨f, g⟩|² ≤ ⟨f, f⟩ ⟨g, g⟩,   with equality only if f = c g for some constant c.

The same holds for functions with `⟨f, g⟩ = ∫ f(t) g*(t) dt`. The proof takes three lines. If `g = 0` there is nothing to prove. Otherwise let `λ = ⟨f, g⟩/⟨g, g⟩` and expand the squared length of `f − λg`, which cannot be negative:

    0 ≤ ⟨f − λg, f − λg⟩ = ⟨f, f⟩ − |⟨f, g⟩|²/⟨g, g⟩.

Multiplying by `⟨g, g⟩` gives the inequality. Equality requires `f − λg = 0`, that is, `f` proportional to `g`.

Geometry gives the inequality a familiar face. In the plane, `⟨f, g⟩ = ‖f‖ ‖g‖ cos θ`, where `θ` is the angle between the two arrows, so the inequality says `cos²θ ≤ 1`. In many dimensions we can *define* `cos²θ = |⟨f, g⟩|²/(‖f‖²‖g‖²)`, and the inequality guarantees that it lies between 0 and 1. A shadow is never longer than the stick that casts it, and it is as long as the stick only when the light falls perpendicular to the ground, that is, when the stick lies along the ground.

**Example 5.4** (The angle between a filter and a signal). The program draws two random complex vectors in `C⁸`, then repeats the comparison with `g = (2 − i)f`, and finally averages `cos²θ` over 20,000 random pairs in `C⁶⁴`:

```text
--- Example 5.4: The angle between a filter and a signal
two random vectors f, g in C^8:
  |<f, g>|^2 = 4.6898   |f|^2 |g|^2 = 90.2027   cos^2 = 0.0520
  g = (2 - i) f:  cos^2 = 1.000000000000
  20000 random pairs in C^64: mean cos^2 = 0.01566   1/64 = 0.01562
```

A complex multiple of `f` is perfectly aligned with it: the factor `2 − i` scales and rotates every component in the same way, and `cos²θ = 1` to all printed digits. The last line is a warning about high dimensions. Two random directions in `C^N` are nearly perpendicular, with `E[cos²θ] = 1/N` exactly (Exercise 5.5). A filter chosen without regard to the pulse captures, on average, only a fraction `1/N` of the SNR that is available.

#### North's Matched Filter

Apply the inequality to the SNR. Take `f(u) = h(u)` and `g(u) = s*(−u)`, so that `⟨f, g⟩ = ∫ h(u) s(−u) du`, the numerator's overlap. Cauchy–Schwarz gives

    |∫ h(u) s(−u) du|² ≤ ∫|h(u)|² du · ∫|s(−u)|² du = ∫|h|² du · E,

where `E = ∫|s(t)|² dt` is the pulse energy (reversing time does not change it). Divide by the noise term `(N₀/2) ∫|h|² du`. The filter's energy cancels and

    SNR ≤ 2E/N₀,   with equality if and only if h(t) = K s*(t₀ − t).

This is the matched filter, derived by D. O. North in a 1943 report for RCA and reprinted in 1963 (North 1963). The equality condition is the important half. The best filter is a copy of the pulse, run backwards in time and conjugated, delayed so that its output peaks at the sampling instant `t₀`. The constant `K` is arbitrary, because a gain multiplies signal and noise alike. The delay `t₀` must be at least the pulse length for the filter to be causal, since the receiver cannot start correlating with the pulse before all of it has arrived. In discrete time at complex baseband the same argument gives

    SNR ≤ E/σ²,   E = Σ_k |s_k|²,   with equality if and only if h_k = K s*_{−k}.

Why the time reversal and the conjugate? Convolution flips the filter: `y(t₀) = ∫ h(u) x(t₀ − u) du` multiplies the input's recent past by `h` read forwards, which is the input read backwards. Reversing `h` undoes the flip, so the filter multiplies the received samples by the pulse in its own time order. The conjugate undoes the pulse's phase. Each product `s_k s_k* = |s_k|²` is real and positive, so the contributions of all samples add in phase, like soldiers falling into step, while the noise contributions keep their random phases and add only in power. The key-and-lock picture of the opening is this sentence: every pin lines up at once only at the instant the key is fully home.

**Example 5.5** (Keys for the chirp's lock). The pulse is a linear-FM chirp of 64 samples whose frequency sweeps a bandwidth `B = 0.25` cycles per sample, made by `lfm_chirp(0.25, 64.0, 1.0)`; its time-bandwidth product is `BT = 16` (Chapter 6 studies it). The module's `filter_efficiency(pulse, h)` computes the ratio of the achieved SNR to the bound, `η = max_t|(s ∗ h)(t)|²/(‖s‖²‖h‖²)`, which Sub chapter 5.3 studies in detail. Five filters:

```text
--- Example 5.5: Keys for the chirp's lock
64-sample linear-FM pulse (B T = 16) through five filters:
  filter                          efficiency   loss
  matched, s*(-t)                    1.0000    0.00 dB
  matched times (3 - 2i)             1.0000    0.00 dB
  matched, delayed 50 samples        1.0000    0.00 dB
  unconjugated s(-t)                 0.0565   12.48 dB
  boxcar of 64 samples               0.0775   11.11 dB
```

Scaling and delaying the matched filter changes nothing, as the theory says. Leaving out the conjugate is a disaster: the filter is then matched to a chirp sweeping the other way, and it loses 12.48 dB. The boxcar, which is the matched filter for a rectangular pulse of the same length and energy, loses 11.11 dB on the chirp, because its taps add the chirp's rotating phasors with no regard to their phases. The program checks each efficiency against a direct (non-FFT) convolution. A key with the right outline but the teeth cut in mirror image does not open the lock.

#### Real Signals, Complex Baseband and the Factor 2

North's bound reads `2E/N₀`; the complex-baseband bound reads `E/σ²`. The factor 2 is a bookkeeping difference between conventions, not a loss of 3 dB, and it is worth understanding once.

For a real signal sampled every `Δt`, white noise of two-sided density `N₀/2` has variance `σ_r² = (N₀/2)/Δt` per sample, and the energy is `E = Σ s_k² Δt`. The discrete bound `Σ s_k²/σ_r²` becomes `(E/Δt)/((N₀/2)/Δt) = 2E/N₀`. In this convention the SNR compares the square of the signal's *instantaneous peak* with the noise variance. A real echo oscillates at the carrier. Sampled at a crest, its value squared is twice its average over a cycle; this is the familiar statement that a sinusoid's peak power is twice its mean power.

At complex baseband the output is a complex number whose squared magnitude is the *envelope* power, the average over a carrier cycle, and the noise power counts both quadratures. With the √2 convention above, the I and Q noise each have density `N₀/2`, and the complex SNR is `E/N₀`. The radar equation of Chapter 1 computes exactly this: with a receiver bandwidth `B = 1/τ`, `P_r/(kT₀BF) = P_r τ/(kT₀F) = E/N₀`.

Why not use the bigger number? Because the real-signal bound assumes that the receiver knows the carrier phase of the echo, so that it can sample at the crest. A radar never knows it: the phase `−4πR/λ` changes by a full turn when the range changes by half a wavelength, 5 cm at 3 GHz. Averaged over an unknown phase, the real receiver's SNR falls to `E/N₀`, exactly what the complex receiver gets with no knowledge of the phase at all.

**Example 5.6** (Real signals, complex baseband and the factor 2). A real echo `√2 cos(πk/2)` of 64 samples (a carrier at a quarter of the sampling rate, RF power 1) sits in real white noise of variance 1. In these units `2E/N₀ = 64` and `E/N₀ = 32`. The program measures, over 20,000 noise draws, the SNR of a real matched filter that knows the carrier phase, the SNR `|y|²` of a complex-baseband matched filter after I/Q demodulation, and the SNR of the real filter when the echo arrives with a random carrier phase:

```text
--- Example 5.6: Real signals, complex baseband and the factor 2
real echo sqrt(2) cos(pi k/2), 64 samples (E/N0 = 32, 2E/N0 = 64), 20000 noise draws:
  real matched filter, known carrier phase:  SNR  62.79 +/- 0.63  (2E/N0 = 64)
  complex baseband matched filter, |y|^2:    SNR  31.73 +/- 0.23  (E/N0 = 32)
  real matched filter, random carrier phase: SNR  31.35  (mean of cos^2 = 1/2)
```

Each number is within Monte Carlo error of its prediction (the first is two standard errors low; the program accepts four). The phase-aware real filter reaches `2E/N₀`; the complex filter and the phase-blind real filter both reach `E/N₀`. The rest of the book uses the complex convention: `E/σ²` per sample, which equals `E/N₀`, is the number that goes into the detection curves of Chapter 4.

| | real-signal convention | complex-baseband convention |
|---|---|---|
| noise | variance `N₀/2` per unit bandwidth, one channel | power `σ²` per sample, `σ²/2` per quadrature |
| SNR measures | crest of the signal, squared | envelope power, `|y|²` |
| matched-filter bound | `2E/N₀` | `E/σ² = E/N₀` |
| needs carrier phase? | yes | no |

#### Exercises

**Exercise 5.4.** Prove the Cauchy–Schwarz inequality for complex vectors by choosing `λ` to minimize `‖f − λg‖²`, and show that the minimizing `λ` is the one used in the text.

<details><summary>Answer</summary>

`‖f − λg‖² = ‖f‖² − λ*⟨f, g⟩ − λ⟨g, f⟩ + |λ|²‖g‖²`. Completing the square, this equals `‖g‖² |λ − ⟨f, g⟩/‖g‖²|² + ‖f‖² − |⟨f, g⟩|²/‖g‖²`, which is smallest at `λ = ⟨f, g⟩/‖g‖²`. The minimum is non-negative, which is the inequality. Geometrically, `λg` is the projection of `f` onto `g`, and the minimum is the squared length of what is left.

</details>

**Exercise 5.5.** Show that for a direction `u` drawn uniformly at random on the unit sphere of `C^N`, `E|u₁|² = 1/N`, and hence that a filter drawn at random has mean efficiency `1/N` on any pulse of `N` samples (ignoring the choice of sampling instant). What does that mean for a random filter on a pulse of 1000 samples?

<details><summary>Answer</summary>

`Σ_k |u_k|² = 1`, and by symmetry every component has the same mean, so each mean is `1/N`. Rotate coordinates so that the normalized pulse is the first basis vector; then `cos²θ = |u₁|²`. For `N = 13`, the mean is `1/13 = 0.0769`; for `N = 1000` a random filter loses `10 log₁₀ 1000 = 30 dB` on average. Example 5.4 measured `0.01566` against `1/64 = 0.01562`.

</details>

**Exercise 5.6.** A colleague argues that a receiver that samples the real IF signal can reach `2E/N₀`, while an I/Q receiver reaches only `E/N₀`, so I/Q processing wastes 3 dB. Answer the argument.

<details><summary>Answer</summary>

The real receiver reaches `2E/N₀` only if it samples at the crest of the carrier, which requires knowing the echo's carrier phase, and that phase is uniformly random for a radar target. Averaged over the phase, the real receiver's SNR is `E/N₀`, as Example 5.6 measured (31.35 against 32). The I/Q receiver reaches `E/N₀` for every phase. The factor `10 log₁₀ 2 = 3.01 dB` is a difference of definitions, peak against envelope, not of detection performance.

</details>
