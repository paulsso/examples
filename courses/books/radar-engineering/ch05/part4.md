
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
