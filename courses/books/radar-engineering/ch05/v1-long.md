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

### 5.1.3 Energy Is All That Matters

The bound `E/σ²` contains the pulse only through its energy. This section draws out what that means for the design of a radar.

#### Four Pulses, One Energy

Read the bound again: `SNR ≤ E/σ²`. Nothing in it refers to the pulse's duration, its peak amplitude or its modulation. Two pulses of equal energy, each received through its own matched filter, are equally detectable, however different they look. This is where intuition fails. It is natural to think that a tall, short pulse stands out from the noise better than a long, low one, or that a smooth pulse is easier to find than a jagged code. Neither is true once each is matched-filtered. The filter gathers all the energy into one output sample, whatever the shape it was spread over.

**Example 5.7** (Four pulses, one energy). Four pulses of energy `E = 64` go through their own matched filters in noise of power 1 per sample: a rectangular pulse of 64 samples of amplitude 1; a rectangular pulse of 16 samples of amplitude 2, so four times the peak power; the chirp of Example 5.5; and a code of 64 chips with independent random phases. The function `matched_filter_output_snr(waveform, noise_power, n_trials, rng)` estimates the SNR at the output peak by Monte Carlo. Its signal term is `|Σ|s|²|² = E²`, and its noise term is the mean of `|Σ n_k s_k*|²` over the noise draws. With 4000 draws the standard error is `1/√4000 ≈ 1.6 %`, about 0.07 dB:

```text
--- Example 5.7: Four pulses, one energy
matched filter, noise power 1 per sample, 4000 noise draws per pulse:
  pulse                                   E    peak |s|^2   output SNR (MC)
  rectangular, 64 samples, amplitude 1     64    1.00        18.14 dB (+/- 0.07)
  rectangular, 16 samples, amplitude 2     64    4.00        17.97 dB (+/- 0.07)
  linear FM, 64 samples, BT = 16           64    1.00        18.05 dB (+/- 0.07)
  random-phase code, 64 chips              64    1.00        18.05 dB (+/- 0.07)
  E/sigma^2 = 64 -> 18.06 dB
```

All four land within three standard errors of `10 log₁₀ 64 = 18.06 dB`. The short pulse with four times the peak power gains nothing; the random code, which looks like noise itself, loses nothing. The output noise of each is `σ² Σ|s_k|² = σ²E` (Exercise 5.7), and the output signal is `E`, so the ratio is `E²/(σ²E) = E/σ²` for every pulse. The ratio of the output SNR to the per-sample SNR of a pulse of constant amplitude is the number of samples it spans, 64 here: the *processing gain* of the matched filter.

#### Joules on Target, Not Watts

A transmitter's peak power is fixed by its hardware: the voltage a tube or transistor can stand, the field a waveguide can carry without arcing. Its average power is fixed by heat and by the prime power supply. Within those limits the only way to put more energy into a pulse is to make it longer. The matched filter says that this is enough: a long pulse at modest power detects as well as a short pulse at high power, provided the energies are equal.

The radar equation of Chapter 1 already contains this. Its SNR is `P_r/(kT₀BFL)`, with `P_r` the received peak power. A matched receiver has a noise bandwidth `B ≈ 1/τ` (Section 5.2.2 explains why), so the SNR becomes `P_r τ/(kT₀FL) = E_r/(kT₀FL)`, the received energy over the noise density. Halving the peak power and doubling the pulse length leaves it unchanged.

**Example 5.8** (Joules on target). The S-band surveillance radar of Chapter 1 has a 40 dBi antenna at 3 GHz, a 3 dB noise figure and 6 dB of losses, and it looks for a 1 m² target at 100 km. Its standard pulse is 1 MW for 1 μs. The program evaluates `radar_equation_snr` with `B = 1/τ` for that pulse, for 100 kW held for 10 μs, and for 1 MW held for 10 μs, and checks each against `E_r/(kT₀FL)` written out by hand. It also gives the range at which the SNR falls to 13.2 dB (`max_detection_range`) and the resolution `cτ/2`:

```text
--- Example 5.8: Joules on target
S-band radar, G = 40 dBi, 3 GHz, 1 m^2 at 100 km, F = 3 dB, L = 6 dB, B = 1/tau:
  P_t        tau     energy   SNR        R_max (13.2 dB)   c tau/2
    1000 kW     1 us    1.0 J   21.99 dB    165.89 km          149.9 m
     100 kW    10 us    1.0 J   21.99 dB    165.89 km         1499.0 m
    1000 kW    10 us   10.0 J   31.99 dB    295.00 km         1499.0 m
```

The first two pulses both carry 1 J and give the same 21.99 dB, the budget of Chapter 1, and the same 165.89 km of detection range. A tenfold drop in peak power, which makes the transmitter far cheaper and far less likely to arc, costs nothing in detection. Ten joules buy 10 dB and stretch the range to 295.00 km, a factor `10^{1/4} = 1.78` because of the `R⁴` law. The last column shows the price. The long unmodulated pulse resolves targets only 1499 m apart, ten times worse than the short one. Section 5.2.2 shows that resolution depends on bandwidth, and Chapter 6 shows how a long pulse can have a wide bandwidth too.

#### From Output SNR to Detection

The matched filter is the step between the radar equation and the detector. Chapter 4's detection probability takes as input the SNR of the sample that is compared with the threshold, and the matched filter makes that sample as good as it can be. Before the filter, an echo can be invisible sample by sample; after it, the echo's energy is concentrated into one output sample whose SNR is `E/σ²`.

**Example 5.9** (Pulling an echo out of noise). A rectangular echo of 64 samples of amplitude 1 starts at sample 200 of a 500-sample record, in noise of power 4. The per-sample SNR is −6.02 dB, and the matched filter should deliver `E/σ² = 64/4 = 16`. The program computes the output with `fft_correlate(x, s)`, normalizes `|y|²` by the output noise power `σ²E`, and then evaluates Chapter 4's `detection_probability(snr, pfa)` at `P_fa = 10⁻⁶`, checking it against a numerical integral of the Rice density:

```text
--- Example 5.9: Pulling an echo out of noise
rectangular echo of 64 samples at sample 200, noise power 4 per sample:
  per-sample SNR -6.02 dB;  matched-filter SNR E/sigma^2 = 64/4 = 16 = 12.04 dB
  largest raw sample |x|^2/sigma^2 = 5.84 at sample 499
  output peak at sample 208, |y|^2 = 14.8 x output noise power; largest noise-only output 3.3
  P_fa = 1e-6, SNR  -6.02 dB: P_d = 0.0000
  P_fa = 1e-6, SNR  12.04 dB: P_d = 0.6888
  P_fa = 1e-6, SNR  13.18 dB: P_d = 0.8995
```

In the raw record, the strongest sample is a noise spike at sample 499, far from the echo. After the filter, the output at the echo stands at 14.8 times the output noise power, close to the expected 16, while no noise-only output exceeds 3.3. A single raw sample at −6.02 dB would essentially never cross a `10⁻⁶` threshold; the matched-filter output crosses it with probability 0.69, and the 13.18 dB of Chapter 4 gives 0.90. The peak falls at sample 208 rather than 200. The triangle that a rectangular pulse produces (Section 5.2.1) is broad and flat-topped compared with the noise's wiggles, so noise shifts its apparent maximum by several samples. Detection and range accuracy are different questions, and the second one is again a question of bandwidth.

#### Exercises

**Exercise 5.7.** Show that the matched filter's output noise power is `σ² Σ|s_k|²`, and hence that its SNR gain over a single sample is `N` for any unit-modulus code of `N` chips. What is the gain of a 13-chip code in dB?

<details><summary>Answer</summary>

The output noise at the peak is `Σ_k n_k s_k*`, a sum of independent terms of variance `σ²|s_k|²`, so its power is `σ²E`. The signal is `Σ|s_k|² = E`, so `SNR = E²/(σ²E) = E/σ²`. A unit-modulus code has `E = N` and a single sample has SNR `1/σ²`, so the gain is `N`. For 13 chips that is `10 log₁₀ 13 = 11.14 dB`. The program's Monte Carlo with the Barker code `barker_code(13)` gives 11.16 dB, within its standard error.

</details>

**Exercise 5.8.** A radar can transmit either 1 kW for 10 μs or 10 kW for 1 μs, both as unmodulated pulses. Compare their detection performance and their range resolution.

<details><summary>Answer</summary>

Both carry 10 mJ, so the matched-filter SNR `E/N₀` and the detection probability are the same. The range resolution `cτ/2` is 1499 m against 149.9 m. The long pulse needs modulation (Chapter 6) to resolve as well as the short one.

</details>

**Exercise 5.9.** In Example 5.9 the 64-sample echo gave `P_d = 0.69`. Keeping the amplitude and the noise power, how many samples long must the echo be for `P_d ≥ 0.9` at `P_fa = 10⁻⁶`?

<details><summary>Answer</summary>

`P_d = 0.9` needs 13.18 dB, that is `E/σ² ≥ 10^{1.318} = 20.80`. With `E = N` and `σ² = 4`, `N ≥ 83.2`, so 84 samples. The program finds `P_d = 0.9049` at 84 samples and 0.8983 at 83. The SNR grows linearly with `N`, so a third more pulse length buys the missing 1.14 dB.

</details>

## 5.2 The Matched Filter as a Correlator

Sub chapter 5.1 found the matched filter by asking for the best SNR at one instant. This sub chapter looks at its output at all instants. It is a correlation of the received signal with the transmitted pulse, its noise-free shape is the pulse's autocorrelation, and the width of that autocorrelation sets the range resolution.

### 5.2.1 The Output Is the Autocorrelation

Substituting the matched filter into the convolution turns filtering into template matching.

#### From Convolution to Correlation

With `h(t) = s*(−t)` (taking `K = 1` and `t₀ = 0`), the output is

    y(t) = ∫ x(u) h(t − u) du = ∫ x(u) s*(u − t) du.

This is a *cross-correlation*: slide a copy of the pulse to a trial delay `t`, multiply the received signal by its conjugate, and add up. The output at delay `t` measures how well the received signal resembles the pulse placed at `t`. A radar is therefore a template matcher. It holds a template, the transmitted pulse, and asks at each range how well the echo fits it. The same idea finds a word in a page of text, and the algorithms course, Chapter 10, uses exactly this FFT correlation to match strings with wildcards.

In discrete time, the module's `fft_correlate(x, h)` computes

    y[n] = Σ_k x[k + n] h*[k],   lags n = −(len h − 1), …, len x − 1,

and returns the zero lag at index `len(h) − 1`. Its docstring notes that it equals `np.correlate(x, h, "full")` and that it is "the matched filter for `h`".

**Example 5.10** (Correlation by FFT and by hand). The program correlates 10 random samples with a random 4-sample template in three ways: `fft_correlate`, NumPy's direct `np.correlate`, and an explicit double loop over the defining sum.

```text
--- Example 5.10: Correlation by FFT and by hand
x: 10 samples, h: 4 samples -> 13 lags, -3 ... 9, zero lag at index 3
  max |fft_correlate - np.correlate| < 1e-12: True
  max |fft_correlate - direct sum|   < 1e-12: True
  zero lag: y[3] = +2.1883-0.1107i = sum x[k] h*[k]
```

The three agree to rounding. The bookkeeping in the first line is worth fixing in memory, because it is a common source of off-by-one errors in range: `10 + 4 − 1 = 13` lags, the first three of which are negative (the template hanging off the start of the record), with the zero lag at index 3. To read the output as a function of delay from the start of the record, drop the first `len(h) − 1` samples, as Example 5.9 did with `[len(s) − 1:]`.

#### The Autocorrelation and Its Peak

If the input is the noise-free pulse itself, the output is the pulse's *autocorrelation*,

    R_s(t) = ∫ s(u) s*(u − t) du.

Three properties follow from its definition. At zero lag it equals the energy, `R_s(0) = ∫|s|² = E`. It is Hermitian, `R_s(−t) = R_s*(t)`, so its magnitude is symmetric about zero. And it never exceeds its value at zero lag, `|R_s(t)| ≤ R_s(0)`, which is Cauchy–Schwarz once more, applied to `s(u)` and its shifted copy `s(u − t)`, which have the same energy. The matched-filter output of a noise-free echo is thus a symmetric bump whose peak height is the energy and whose peak is at the echo's delay. Its *shape*, however, depends on the pulse, and that shape decides how well two nearby echoes can be told apart.

**Example 5.11** (Autocorrelations: one peak height, many shapes). For the four pulses of Example 5.7, and for the 13-chip Barker code (whose energy is 13), the program prints `R(0)`, `|R(1)|`, and the largest `|R(n)|` at lags of 4 or more, in dB relative to the peak:

```text
--- Example 5.11: Autocorrelations: one peak height, many shapes
  pulse                                  R(0)   |R(1)|   largest |R| at |lag| >= 4
  rectangular, 64 samples, amplitude 1    64.0    63.00     -0.56 dB
  rectangular, 16 samples, amplitude 2    64.0    60.00     -2.50 dB
  linear FM, 64 samples, BT = 16          64.0    56.91    -14.33 dB
  random-phase code, 64 chips             64.0    12.35    -12.76 dB
  Barker code, 13 chips                   13.0     0.00    -22.28 dB
```

All four energy-64 pulses peak at 64, as the theory demands, and the program checks the Hermitian symmetry and the bound `|R| ≤ R(0)` for each. Beyond that they could not differ more. The rectangular pulse of `N` samples and amplitude `A` has the triangle `R(n) = A²(N − |n|)`: 63 at lag 1 and 60 at lag 4 for the long pulse, `4(16 − 1) = 60` and `4(16 − 4) = 48` for the short one. Both are broad. The chirp's output falls 14.33 dB below the peak by lag 4, and the random code's falls to 12.35 already at lag 1. The Barker code is the extreme case: its sidelobes are at most 1 against a peak of 13, `20 log₁₀(1/13) = −22.28 dB`. Note the 20: `R` is an amplitude (a voltage-like quantity), and a power ratio in dB is `10 log₁₀` of `|R|²`, which is `20 log₁₀ |R|`. Equal SNR, very different sharpness: the energy decides *whether* an echo is seen, the autocorrelation's shape decides *where* it is and whether its neighbours are seen separately.

#### Correlating with the FFT

A correlation of a record of `N_x` samples with a template of `M` samples costs `N_x M` complex multiplications done directly. By the convolution theorem it can instead be done with Fourier transforms: transform both, multiply one transform by the conjugate of the other, and transform back. The catch is that the discrete Fourier transform (DFT) treats its input as one period of a periodic signal, so its products give a *circular* correlation, in which lags wrap around the ends. To obtain the *linear* correlation, both sequences must be padded with zeros to at least `N_x + M − 1` points, so that the wrapped-around terms land on zeros. `fft_correlate` pads to the next power of two above that length.

**Example 5.12** (Circular wrap-around). With `x = h` = eight ones, an 8-point FFT without padding gives the circular correlation, and `fft_correlate` gives the linear one. The program also counts operations for a realistic size, a record of 16,384 samples against a 4096-sample replica (a long chirp of the kind Chapter 12 uses for SAR):

```text
--- Example 5.12: Circular wrap-around
x = h = 8 ones:
  circular, 8-point FFT:  8 8 8 8 8 8 8 8
  linear, fft_correlate:  1 2 3 4 5 6 7 8 7 6 5 4 3 2 1
  cost for 16384 samples against a 4096-sample replica: direct 67,108,864 products; three 32768-point FFTs ~ 1,474,560
  ratio 46
```

Without padding every lag wraps around onto a full overlap, and the triangle becomes a flat line: the range information is gone. With padding the triangle of Example 5.11 appears. The cost line counts about `N log₂ N` operations per FFT of length `N`; the FFT route is some 46 times cheaper, and the advantage grows with the template length. A radar that compresses long pulses in real time depends on it. The python-audio course, Chapter 8, derives the FFT and the eigenstructure behind the convolution theorem; the same algorithm runs there at audio rates.

#### Exercises

**Exercise 5.10.** Show from the definition that `R_s(−t) = R_s*(t)` and that `|R_s(t)| ≤ R_s(0)`.

<details><summary>Answer</summary>

Conjugate the definition: `R_s*(t) = ∫ s*(u) s(u − t) du`. Substitute `v = u − t`: this is `∫ s(v) s*(v + t) dv`, which is the definition of `R_s` evaluated at `−t`. For the bound, apply Cauchy–Schwarz to `f(u) = s(u)` and `g(u) = s(u − t)`: `|R_s(t)|² ≤ ∫|s(u)|² du ∫|s(u − t)|² du = E²`.

</details>

**Exercise 5.11.** Show that the autocorrelation of a rectangular pulse of `N` samples and amplitude `A` is `A²(N − |n|)`. For the 16-sample pulse of amplitude 2, at what lag has `|R|` fallen to half its peak, and how many dB is that?

<details><summary>Answer</summary>

At lag `n` the pulse and its shifted copy overlap in `N − |n|` samples, each contributing `A · A* = A²`. Half the peak, `A²N/2`, occurs at `|n| = N/2 = 8`. In amplitude that is `20 log₁₀ 0.5 = −6.02 dB`; the program finds `|R(8)|/R(0) = 0.50`.

</details>

**Exercise 5.12.** An S-band radar records 1 ms of echoes at 10 MHz after each pulse and compresses them with a 13-chip code sampled once per chip. What is the smallest FFT length, a power of two, that gives the linear correlation?

<details><summary>Answer</summary>

`N_x + M − 1 = 10,000 + 13 − 1 = 10,012`, so the FFT length is 16,384. For a template this short the direct sum, `130,000` products, is also cheap. FFT correlation pays off for long templates.

</details>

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

## 5.4 Straddle Loss

A digital receiver does not see the continuous output `y(t)`. It samples the output every `Δ` seconds, and a target's delay is generally not a whole number of samples. The peak then falls between two samples, and the detector sees neither of them at full height. This sub chapter computes that *straddle loss*, first for the triangle of an unmodulated pulse, then for the sinc of a compressed pulse, and closes with a loss budget for the S-band radar.

### 5.4.1 Sampling the Triangle

The matched output of a rectangular pulse is a triangle, and the loss of a sample that misses its apex has a closed form.

#### A Peak Between Samples

The noise-free matched output of a rectangular pulse of length `τ` is the triangle `E(1 − |t|/τ)` for `|t| ≤ τ`, centred on the target's delay. A sample taken at an offset `u` from the apex sees the amplitude `1 − |u|/τ` of the peak. The SNR of that sample is lower by the square of this, so the loss in dB is

    L(u) = 10 log₁₀ (1 − |u|/τ)² = 20 log₁₀ (1 − |u|/τ).

The 20 appears because `1 − |u|/τ` is an amplitude ratio; the dB, as always, is ten times the logarithm of a power ratio. With samples every `Δ`, the nearest sample is never more than `Δ/2` from the apex, so the worst case is

    L_worst = 20 log₁₀ (1 − Δ/(2τ)).

The module's `straddle_loss_db(mf_output, step)` measures this on a finely sampled output: it keeps every `step`-th sample, starting at each of the `step` possible phases, records the largest kept sample relative to the true peak, and returns the worst and the mean over the phases.

**Example 5.22** (A peak between samples). The program builds the triangle with `fft_correlate` of two 1000-sample rectangles (1000 fine samples per `τ`), and decimates it with `Δ = τ/2` and `Δ = τ`:

```text
--- Example 5.22: A peak between samples
matched output of a rectangular pulse (a triangle), sampled every Delta:
  Delta = 0.5 tau: worst -2.50 dB   20 log10(1 - Delta/(2 tau)) = -2.50 dB
  Delta = 1.0 tau: worst -6.02 dB   20 log10(1 - Delta/(2 tau)) = -6.02 dB
  as a power ratio: 0.250 at Delta = tau, 0.562 at Delta = tau/2
```

Sampling once per pulse length, the natural choice if one thinks of a range bin as `cτ/2`, loses up to 6.02 dB: an unlucky target, sitting exactly between two range bins, is seen with a quarter of its SNR. Two samples per pulse length bring the worst case down to 2.50 dB, at twice the data rate. A strobe light is a fair picture: a dancer photographed at a slow flash rate is often caught mid-step, never quite at the top of the jump.

#### Averaging Over the Offset

A target's offset from the nearest sample is equally likely to be anywhere in `[−Δ/2, Δ/2]`. The average loss over a uniform offset, in dB, is

    L̄ = (1/(Δ/2)) ∫₀^{Δ/2} 20 log₁₀(1 − u/τ) du.

Substitute `a = Δ/(2τ)` and `v = u/τ`, and use `∫ ln(1 − v) dv = −(1 − v) ln(1 − v) − v`:

    L̄ = (20/ln 10) · (1/a) ∫₀^a ln(1 − v) dv = (20/ln 10) (−a − (1 − a) ln(1 − a)) / a.

Averaging in dB is a convention; it is the natural one for adding the result to a budget written in dB, as Section 5.4.2 does.

**Example 5.23** (Averaging over the offset). `straddle_loss_db` averages over the 500 or 1000 sampling phases of the fine triangle. The program compares with the closed form and with a numerical quadrature of the integral:

```text
--- Example 5.23: Averaging over the offset
  Delta = 0.5 tau: mean over offsets -1.19 dB   closed form -1.19 dB   quadrature -1.19 dB
  Delta = 1.0 tau: mean over offsets -2.67 dB   closed form -2.67 dB   quadrature -2.67 dB
```

The average target loses 1.19 dB at two samples per pulse length and 2.67 dB at one. These are the numbers to put in a link budget for "a typical target"; the worst-case numbers of Example 5.22 are for a guarantee.

#### How Finely to Sample

Halving `Δ` roughly halves the loss once `Δ` is small: for small `a`, `ln(1 − a) ≈ −a`, and the loss is about linear in `a` (Exercise 5.24). The price is in data rate and processing: each halving doubles the number of range samples that the Doppler processor, the CFAR detector and the tracker must handle.

**Example 5.24** (How finely to sample). For the S-band radar's 1 μs pulse, the program tabulates the sampling rate, the spacing of the samples in range (`cΔ/2`), and the worst and mean straddle losses, using a triangle with 2000 fine samples per `τ` so that every half-spacing falls on a fine sample:

```text
--- Example 5.24: How finely to sample
S-band radar, tau = 1 us (c tau/2 = 149.9 m):
  Delta/tau   rate     range bin   worst     mean
   1.000      1 MHz    149.9 m    -6.02 dB   -2.67 dB
   0.500      2 MHz     74.9 m    -2.50 dB   -1.19 dB
   0.250      4 MHz     37.5 m    -1.16 dB   -0.57 dB
   0.125      8 MHz     18.7 m    -0.56 dB   -0.28 dB
```

The first doubling of the rate saves 3.52 dB in the worst case; the third saves only 0.60 dB. A designer typically settles near two samples per resolution cell and accepts a mean loss of about a decibel, or interpolates between samples to recover the peak (the parabola fit of `compressed_pulse_metrics` is one way). The returns diminish because the triangle is flat near its top only to first order: close to the apex the loss is linear in the offset, so every halving of the offset halves the loss.

#### Exercises

**Exercise 5.23.** What sample spacing `Δ` keeps the worst-case straddle loss of a rectangular pulse below 1 dB? What sampling rate is that for `τ = 1 μs`?

<details><summary>Answer</summary>

`1 − Δ/(2τ) = 10^{−1/20}` gives `Δ = 2(1 − 10^{−0.05})τ = 0.2175τ`. For `τ = 1 μs` that is one sample every 0.2175 μs, or 4.598 MHz. The program's `straddle_loss_db` on a triangle of 10,000 fine samples per `τ` returns −1.000 dB at that spacing.

</details>

**Exercise 5.24.** Derive the mean straddle loss formula, and show that for small `a = Δ/(2τ)` it is approximately `−(10/ln 10) a ≈ −4.34a` dB. How good is the approximation at `Δ = τ/4`?

<details><summary>Answer</summary>

The derivation is in the text. Expand `(1 − a) ln(1 − a) = −a + a²/2 + a³/6 + …`, so `−a − (1 − a) ln(1 − a) = −a²/2 − a³/6 − …`. Dividing by `a` and multiplying by `20/ln 10` gives `L̄ ≈ −(10/ln 10) a`. At `Δ = τ/4`, `a = 1/8`, the approximation gives −0.543 dB against the exact −0.567 dB.

</details>

**Exercise 5.25.** The worst case `20 log₁₀(1 − Δ/(2τ))` treats the triangle's apex as a sharp corner. Explain why a real receiver's output is rounded at the top, and why its straddle loss is then somewhat smaller than the triangle's for the same `Δ`.

<details><summary>Answer</summary>

A real pulse has finite rise and fall times, so its spectrum falls faster than a sinc and its autocorrelation is smooth at the peak: locally a parabola, not a corner. Near the top, the loss of a parabola grows as the square of the offset, not linearly, so small offsets cost less than on the triangle. The triangle is the pessimistic limit of an ideal rectangular pulse.

</details>

### 5.4.2 Compressed Pulses and the Loss Budget

A compressed pulse has a sinc-shaped main lobe instead of a triangle. Its straddle loss has a closed form too, and it turns out to be a number already familiar from spectral analysis.

#### Sampling a Sinc

The matched output of a pulse with a flat spectrum of width `B` is `sinc(Bt)`, as Section 5.2.2 found for the chirp. Chapter 6 shows that this is what linear-FM pulse compression produces. A receiver of complex samples at rate `B` (one sample per resolution cell, the Nyquist rate for a complex signal of bandwidth `B`) samples it every `Δ = 1/B`. The worst offset is half a sample, `1/(2B)`, and the loss there is

    20 log₁₀ sinc(½) = 20 log₁₀ (sin(π/2)/(π/2)) = 20 log₁₀(2/π) = −3.92 dB.

**Example 5.25** (Sampling a sinc). The program samples `sinc(t)` on a fine grid of 1000 points per `1/B` and decimates it at `Δ = 1/B` and `Δ = 1/(2B)`, comparing the worst case with `20 log₁₀ sinc(Δ B/2)` and the mean with a quadrature of `20 log₁₀ sinc` over the offset:

```text
--- Example 5.25: Sampling a sinc
  compressed pulse sampled every 1.0/B: worst -3.92 dB (20 log10 sinc(0.5) = -3.92 dB), mean -1.26 dB (quadrature -1.26 dB)
  compressed pulse sampled every 0.5/B: worst -0.91 dB (20 log10 sinc(0.25) = -0.91 dB), mean -0.30 dB (quadrature -0.30 dB)
```

At one sample per `1/B` the sinc loses up to 3.92 dB and 1.26 dB on average, less than the triangle's 6.02 and 2.67 dB at one sample per `τ`. The sinc's top is rounded, not pointed, so a near miss costs less (Exercise 5.25 makes the same point for real pulses). Two samples per `1/B` bring the worst case below a decibel.

#### The Same Loss in the Frequency Domain

The number −3.92 dB is familiar from spectral analysis. The python-audio course, Chapter 8, lists it as the *scalloping loss* of the rectangular window: the drop in a DFT's output when a tone's frequency falls halfway between two bins. The two losses are the same function sampled in two domains. A DFT of `N` points is a bank of matched filters for the `N` tones `e^{i2πkn/N}`. Each bin correlates the record with one tone, and a tone halfway between bins is a straddle of half a bin in frequency. The response of a bin to a tone offset by `δ` bins is the Dirichlet kernel `|sin(πδ)/(N sin(πδ/N))|`, which tends to `sinc(δ)` for large `N`. The radar samples `sinc` in delay; the spectrum analyser samples it in frequency.

**Example 5.26** (The same loss in the frequency domain). A 64-point DFT of a unit tone at bin 10.5, against a tone exactly at bin 10:

```text
--- Example 5.26: The same loss in the frequency domain
64-point DFT, rectangular window, tone at bin 10.5:
  largest bin 40.7478 against 64 on a bin centre: scalloping -3.922 dB
  Dirichlet kernel 1/(N sin(pi/2N)) -> -3.922 dB;  N -> inf: 20 log10(2/pi) = -3.922 dB
```

The largest bin reaches `1/(64 sin(π/128)) = 0.6367` of the on-centre value, `−3.922 dB`; in dB it agrees with the infinite-`N` limit `20 log₁₀(2/π)` to three decimals. The python-audio course's table gives 3.92 dB for the rectangular window and 1.42 dB for the Hann window. The same remedies apply in both domains: sample more densely (zero-pad the DFT, oversample the range), or interpolate between samples. Chapter 8 meets the frequency-domain version again when the Doppler filter bank straddles a target's Doppler shift.

#### A Loss Budget

Losses in dB add, and in the radar equation they enter the denominator alongside the noise figure. By the `R⁴` law of Chapter 1, an extra loss of `L` dB shrinks the detection range by the factor `10^{−L/40}`.

**Example 5.27** (A loss budget for the S-band radar). The S-band radar of Example 5.8 reaches 165.89 km at 13.2 dB with no processing loss beyond its 6 dB of system losses. The program adds three processing-loss scenarios to the losses in `max_detection_range` and checks the result against the scaling `10^{−L/40}`. For the analogue receiver it measures the straddle loss on the RC filter's own output, which is not a triangle: it rises as `1 − e^{−t/RC}` to a corner at the end of the pulse and decays exponentially after it, a broader peak than the triangle's:

```text
--- Example 5.27: A loss budget for the S-band radar
RC output (B tau = 0.4) sampled every tau/2: worst -1.93 dB, mean -0.90 dB (triangle: -2.50, -1.19)
R_max at 13.2 dB with no processing loss: 165.89 km
  matched filter, sampled every tau/4 (mean straddle)  0.57 dB -> R_max 160.56 km (-3.2 %)
  RC filter at B tau = 0.4, sampled every tau/2        1.79 dB -> R_max 149.64 km (-9.8 %)
  matched filter, sampled every tau (worst case)       6.02 dB -> R_max 117.30 km (-29.3 %)
```

A digital matched filter sampled four times per pulse length costs 0.57 dB, or 3.2 % of the range. An analogue receiver with the best RC filter, digitized at two samples per pulse length, pays the 0.89 dB mismatch and a mean straddle of 0.90 dB, 1.79 dB in all, and loses 9.8 % of its range; a transmitter 1.510 times as powerful would be needed to buy it back. Its straddle loss is smaller than the triangle's 1.19 dB because the mismatched filter has smeared the peak: one loss partly offsets the other, but the sum is still worse than a matched filter sampled at the same rate. The worst case of a once-per-pulse sampler costs almost 30 % of the range on an unlucky target. These are the small decibels that separate a radar that meets its specification from one that does not.

| loss | where it comes from | typical size |
|---|---|---|
| mismatch | receiver filter not shaped like the pulse | 0.84–0.89 dB for analogue IF filters on a rectangular pulse at their best bandwidths |
| straddle, triangle | output sampled every `Δ` | mean 1.19 dB at `Δ = τ/2`, 2.67 dB at `Δ = τ` |
| straddle, sinc | compressed output sampled every `Δ` | worst 3.92 dB at `Δ = 1/B`, 0.91 dB at `Δ = 1/(2B)` |
| tapering | deliberate mismatch to lower sidelobes | Chapter 6 |

#### Exercises

**Exercise 5.26.** What is the worst-case straddle loss of a sinc-shaped compressed pulse sampled four times per `1/B`?

<details><summary>Answer</summary>

The worst offset is `1/(8B)`, so the loss is `20 log₁₀ sinc(1/8) = −0.224 dB`, which the program confirms with `straddle_loss_db` at a step of 250 fine samples.

</details>

**Exercise 5.27.** Explain why the rectangular window's scalloping loss and a compressed pulse's straddle loss are both 3.92 dB, in terms of what is being correlated with what in each case.

<details><summary>Answer</summary>

In the radar, the received echo is correlated with the transmitted pulse at a grid of trial delays; the noise-free output as a function of the delay error is the pulse's autocorrelation, `sinc(Bt)` for a flat spectrum of width `B`, and the grid spacing is `1/B`. In the DFT, the record is correlated with a grid of trial tones; the response as a function of the frequency error is the transform of the rectangular window, `sinc(Nδ/N) = sinc(δ)` in bins for large `N`, with a grid spacing of one bin. Both are a sinc sampled at its own null spacing, and the worst case is half a spacing off: `20 log₁₀ sinc(½) = 20 log₁₀(2/π)`. Time and frequency have swapped roles.

</details>

**Exercise 5.28.** The analogue receiver of Example 5.27 loses 1.79 dB. By how much must the peak power rise to restore the 165.89 km detection range? By how much must the pulse lengthen instead, at constant peak power, and what does the lengthening do to the optimum RC filter?

<details><summary>Answer</summary>

`10^{0.179} = 1.510`, so 1.510 times the peak power, or a pulse 1.510 times longer at the same power, since only the energy matters (Section 5.1.3). The longer pulse's optimum RC filter is narrower in the same proportion, `B = 0.4/τ`, and the losses in dB are unchanged because they depend only on `Bτ` and `Δ/τ`, provided the sampling interval is lengthened with the pulse. The program checks that `max_detection_range` with 1.510 times the power and 1.79 dB more loss returns the original range.

</details>

## Further reading

- D. O. North, "An analysis of the factors which determine signal/noise discrimination in pulsed-carrier systems", *Proceedings of the IEEE* 51, 1016–1027, 1963.
- G. L. Turin, "An introduction to matched filters", *IRE Transactions on Information Theory* IT-6, 311–329, 1960.
- P. M. Woodward, *Probability and Information Theory, with Applications to Radar*, Pergamon Press, 1953.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of Modern Radar: Basic Principles*, SciTech, 2010.
- N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004.
