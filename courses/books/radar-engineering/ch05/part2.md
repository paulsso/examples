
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
