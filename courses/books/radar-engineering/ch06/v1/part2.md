## 6.2 Compression: the Matched Filter for a Chirp

The matched filter of Chapter 5 is the best linear receiver for any known pulse in white noise. This sub chapter applies it to the chirp: first the shape of its output, then its signal-to-noise ratio. The two results are the heart of pulse compression, and they are independent of each other. The shape depends on the bandwidth, the SNR on the energy.

### 6.2.1 The Compressed Pulse

The output of the matched filter for a chirp is a short spike. This section computes the spike exactly and measures it.

#### Correlating with the Replica

The matched filter for a pulse `s` has impulse response `h(t) = s*(−t)`, so its output is a correlation of the received signal `x` with the transmitted replica:

    y(τ) = ∫ x(t + τ) s*(t) dt.

For a noise-free echo `x = s` this is the autocorrelation `R_s(τ)`, with its peak `R_s(0) = E` at zero lag. In frequency the filter multiplies by `S*(f)`, so its output spectrum is `|S(f)|²`, real and positive. For the chirp this has a picture. The filter's phase response, `−arg S(f) = πf²/k − π/4`, is quadratic in frequency, so its group delay (−1/2π times the derivative of the phase response) is `−f/k`, linear in frequency. The chirp visits frequency `f` at `t = f/k`; the filter delays that frequency by `−f/k`; every frequency emerges at `t = 0`. The filter holds back the early, low frequencies of an up-chirp and hurries the late, high ones, by exactly the amounts needed for all of them to arrive together. A dispersive line of this kind, a surface acoustic wave device, was the classical analogue compressor. In software the correlation is computed by FFT.

The course implements it as `pulse_compress(received, reference, window=None)`:

```python
ref = np.asarray(reference, dtype=complex)
if window is not None:
    ref = ref * (compression_taper(window, len(ref)) if isinstance(window, str) else np.asarray(window))
return fft_correlate(received, ref)
```

`fft_correlate(x, h)` returns `y[n] = Σ_k x[k + n] h*[k]` for every lag from `−(len h − 1)` to `len x − 1`, with the zero lag at index `len(h) − 1`. A sampled pulse of `N` samples and unit amplitude has `E = Σ|s|² = N`. The optional window is the subject of Sub chapter 6.3.

Then `compressed_pulse_metrics(output, sample_rate, upsample=16)` measures the result. It interpolates the output 16 times by zero-padding its spectrum, which is exact for a signal band-limited below the sample rate, as the compressed pulse is when `f_s > B`. It then finds the peak (refined by a parabola), the 3-dB width (by linear interpolation of the half-power points) and the highest sidelobe beyond the first minimum on each side.

**Example 6.7** (Compressing the BT = 1000 chirp). The worked example compresses the chirp of Example 6.3 with its own replica:

@@OUT 6.7@@

The peak equals the energy `N = 4000`, or `T` in continuous units, as Chapter 5's autocorrelation demands. The 3-dB width is 88.57 ns, `0.8857/B`, within 0.03 % of the sinc's `0.8859/B`. The *Rayleigh resolution* (peak to first null) is `1/B` in delay, which is `c/(2B) = 14.99 m` in range. The highest sidelobe is at −13.27 dB, against −13.27 dB from the exact formula of the next topic and −13.26 dB for the ideal sinc. A pulse that was 100 μs long now occupies about 100 ns: it has been compressed by `BT = 1000`.

#### The Exact Zero-Doppler Cut

The chirp's autocorrelation can be computed in closed form. For `0 ≤ τ < T` the pulse and its shifted copy overlap on `−T/2 + τ ≤ t ≤ T/2`, an interval of length `T − τ`. On it,

    s(t) s*(t − τ) = exp(iπk[t² − (t − τ)²]) = exp(iπk(2tτ − τ²)),

a pure tone of frequency `kτ` in the variable `t`. The quadratic terms have cancelled: two copies of the same chirp, one delayed, differ at every instant by the constant frequency `kτ`. The integral of a tone over an interval of length `L` has magnitude `|sin(πfL)/(πf)| = L |sinc(fL)|`, with `sinc x = sin(πx)/(πx)`. With `f = kτ` and `L = T − |τ|` (the same holds for negative `τ`):

    |y(τ)| = (T − |τ|) |sinc(kτ(T − |τ|))|,   |τ| < T.

This is the zero-Doppler cut of the ambiguity function that Chapter 7 develops. Near the peak, `|τ| ≪ T`, the argument is `kτT = Bτ` and

    |y(τ)| ≈ T |sinc(Bτ)|.

Everything about the compressed pulse follows from the sinc. Its 3-dB points are at `Bτ = ±0.443`, a width `0.886/B`. Its first nulls are at `τ = ±1/B`. Its first sidelobe is at `τ ≈ ±1.43/B`, with a height of `0.2172`, or −13.26 dB. Its sidelobes decay as `1/(πBτ)`, 6 dB per doubling of the delay.

Compare the unmodulated pulse of Example 6.2, whose output is the triangle `(T − |τ|)`. The chirp's output is the same triangle multiplied by a sinc whose argument grows with `τ`. The triangle is the *envelope*; the sinc carves a narrow spike out of it. The tone frequency `kτ` explains why: the further apart the two copies, the faster their product oscillates and the more completely it averages to zero. A chirp is like a ruler whose tick marks are spaced progressively closer: slide two copies against each other by any amount, and the marks line up only at zero offset.

**Example 6.8** (The exact zero-Doppler cut). The program compares the sampled output `|y|/N` at several lags with the exact cut and with the sinc limit:

@@OUT 6.8@@

Near the peak, all three columns agree. Further out the finite-`BT` cut departs from the sinc. At exactly `τ = 1/B = 100 ns`, the sinc has its null but the exact cut has `0.001`: the null has moved out to 100.1 ns, by the factor `1 + 1/(BT)`, because the argument is `kτ(T − τ)`, not `kτT`. At 1 μs (10 resolution cells) the exact cut is 0.0098 where the sinc is zero, and at 1.05 μs it is 0.0285 where the sinc is 0.0303. The sampled sum and the continuous formula agree to six digits everywhere except at 10.05 μs, where they differ by 4 × 10⁻⁶: the sampled correlation is a Dirichlet kernel, not a sinc, and the difference shows only far from the peak.

#### Exercises

**Exercise 6.7.** Derive the first null of the exact cut and show that it lies at `τ ≈ (1 + 1/(BT))/B`.

<details><summary>Answer</summary>

The null is where `kτ(T − τ) = 1`, a quadratic `kτ² − kTτ + 1 = 0` with the small root `τ = (T − √(T² − 4/k))/2`. Expanding the square root, `√(T² − 4/k) ≈ T − 2/(kT) − 2/(k²T³)`, gives `τ ≈ 1/(kT) + 1/(k²T³) = (1/B)(1 + 1/(BT))`. For `BT = 1000` that is 100.1 ns, as Example 6.8 prints.

</details>

**Exercise 6.8.** The compressed pulse is sampled every `1/f_s`. What is the worst straddle loss (Chapter 5) at `f_s = 4B`? At `f_s = B`?

<details><summary>Answer</summary>

The worst case puts the peak midway between samples, at an offset of `1/(2f_s)`. The mainlobe is `sinc(Bτ)`, so the loss is `20 log₁₀ sinc(B/(2f_s))`: `20 log₁₀ sinc(1/8) = −0.224 dB` at `f_s = 4B` and `20 log₁₀ sinc(1/2) = 20 log₁₀(2/π) = −3.92 dB` at `f_s = B`. The program decimates the interpolated compressed pulse of Example 6.7 and finds both values to 0.01 dB. The fourfold oversampling of this chapter costs four times the data but keeps the straddle loss below a quarter of a decibel.

</details>

### 6.2.2 Energy and the Compression Gain

The previous section was about shape. This one is about SNR: how much the compression helps a weak echo, and how to account for it in the radar equation.

#### The Compression Gain

Chapter 5 proved, with the Cauchy–Schwarz inequality, that the matched filter's output SNR is `2E/N₀` for white noise of two-sided spectral density `N₀/2`, or `E/σ²` at complex baseband with noise power `σ²` per sample, whatever the pulse's shape. The chirp attains the bound like any other pulse. The sweep buys resolution, the duration buys energy, and the two purchases do not interfere. Two buckets of the same volume, one tall and narrow, one wide and shallow, hold the same water; pulse compression pours the long shallow pulse into a tall narrow spike without spilling.

The same fact looks different from the receiver's point of view. Before compression, the echo is spread over `T`, and in a bandwidth `B` the noise power is `N₀B`. At complex baseband sampled at `f_s = B`, each sample sees the echo's power `|a|²` against noise power `σ²`, an SNR of `|a|²/σ²` per sample. The pulse has `N = BT` such samples. The matched filter adds them coherently: their signal amplitudes add (`N|a|`), while their independent noises add in power (`Nσ²`). The output SNR is

    (N|a|)²/(Nσ²) = N |a|²/σ² = BT × (SNR per sample).

The factor `BT` is the *compression gain*. A chirp of `BT = 1000` lifts an echo by 30 dB. An echo that is invisible in every individual sample, buried 20 dB under the noise, emerges from the compressor 10 dB above it.

This is the arithmetic of averaging `N` noisy measurements of one quantity, the coherent integration of Chapter 4 applied to the samples of one pulse; the matched filter undoes each sample's phase before adding, which is what makes the sum coherent.

**Example 6.9** (A target below the noise). The `BT = 1000` chirp is sampled at `f_s = B`, so that each sample is one resolution cell and `N = BT`. Its amplitude is 0.1 in noise of unit power per sample:

@@OUT 6.9@@

The SNR per sample is −20 dB. After compression it is +9.90 dB, within 1.5 standard errors of the predicted +10 dB. The 30 dB difference is `10 log₁₀ BT`. In a real receiver no single sample shows the target; the compressed output does.

#### The Radar Equation for a Compressed Pulse

The radar equation contains a bandwidth `B` in its noise term `k T₀ B F`. Which bandwidth is it for a chirp? The receiver's front end must pass the whole sweep, so the noise *before* the compressor is `k T₀ F` times the swept bandwidth. But the matched filter that follows collects signal energy and admits noise as if its bandwidth were `1/T`. The SNR at the compressor's output, which is what detection uses, is

    SNR = P_t T G² λ² σ / ((4π)³ R⁴ k T₀ F L) = E G² λ² σ / ((4π)³ R⁴ k T₀ F L),

the radar equation with `B = 1/T`. Equivalently, it is the SNR in the swept bandwidth plus the compression gain `10 log₁₀ BT`. The two bookkeeping methods give the same answer. Mixing them up is a classic error.

**Example 6.10** (The radar equation for a compressed pulse). The S-band radar of Example 6.1 transmits 20.9 kW for 100 μs with a 1 MHz sweep (`BT = 100`). The program evaluates `radar_equation_snr` with each candidate bandwidth:

@@OUT 6.10@@

With the swept bandwidth the target looks hopeless at −6.81 dB. With `1/T` it has the 13.2 dB it needs (13.19 dB, since 20.9 kW was rounded). The difference is exactly the compression gain, 20 dB. Both numbers are correct, for different points in the receiver: −6.81 dB per resolution cell before compression, +13.19 dB after it.

#### Exercises

**Exercise 6.9.** A radar can transmit either 1 kW for 10 μs or 10 kW for 1 μs, both unmodulated. Compare their detection performance and range resolution. What changes if the long pulse sweeps 1 MHz?

<details><summary>Answer</summary>

Both carry 10 mJ, so the matched-filter SNR and the probability of detection are the same. Unmodulated, the resolutions are `cτ/2 = 1499.0 m` and 149.9 m. With a 1 MHz sweep the long pulse resolves `c/(2B) = 149.9 m`, as well as the short pulse, at a tenth of its peak power.

</details>

**Exercise 6.10.** An echo has an SNR of −25 dB per sample at `f_s = B`, and the chirp has `BT = 2000`. What is the SNR after compression? Is the target detectable with the 13.2 dB of Example 6.1?

<details><summary>Answer</summary>

`−25 + 10 log₁₀ 2000 = −25 + 33.01 = +8.01 dB`. That is below 13.2 dB, so a single pulse is not enough for a 90 % detection probability at `P_fa = 10⁻⁶`. Integrating several pulses (Chapter 4) or a longer pulse would make up the 5.2 dB.

</details>

