# Chapter 6 — Pulse Compression with Linear FM

A radar designer wants two things from a pulse that seem to pull in opposite directions. Detection needs energy, and a transmitter of limited peak power can only deliver more energy by transmitting for longer. Resolution needs a short pulse: two aircraft 150 m apart in range are separated by an unmodulated pulse only if it is shorter than 1 μs. [Chapter 5](05-matched-filter.md) showed the way out. The matched filter's output signal-to-noise ratio depends on the pulse only through its energy, and its output is the pulse's autocorrelation, whose width is set by the *bandwidth*, not the duration. A pulse that is long *and* wideband gets both. Pulse compression builds such a pulse and squeezes its echo back into a short spike.

The linear-FM pulse, or *chirp*, is the oldest and most widely used way to do it. Its frequency sweeps steadily across a band `B` during a long pulse of duration `T`, like a bird's rising whistle. The matched filter holds back the start of the song and hurries the end until every note arrives at once: the whistle is squeezed into a click `1/B` wide, `BT` times narrower than the song, carrying the song's whole energy. In modern radars `BT` is commonly in the hundreds or thousands.

After this chapter you will be able to read a chirp's frequency from its phase; derive its flat spectrum by stationary phase; compress it with `pulse_compress` and predict the width, sidelobes and compression ratio from the exact zero-Doppler cut; explain why it detects like a short pulse of the same energy; trade sidelobes against signal-to-noise ratio (SNR) and resolution with a taper; predict where a Doppler-shifted echo lands; and replace a gigahertz analogue-to-digital converter (ADC) by a slow one with stretch processing. The examples use the course module `radar.py` through the program `book/examples/ch06.py`; the notebook `notebooks/ch06-pulse-compression.ipynb` plots the chirp, its spectrum and the compressed pulses.

The chapter sits between the matched filter of [Chapter 5](05-matched-filter.md), whose bound it attains, and the ambiguity function of [Chapter 7](07-ambiguity-function.md), which generalizes its zero-Doppler cut to a whole surface of delay and Doppler. The range–Doppler coupling of [§6.4.1](#641-rangedoppler-coupling) is the first glimpse of that surface. Stretch processing in [§6.4.3](#643-stretch-processing) is the idea behind the FMCW radar of [Chapter 12](12-fmcw-sar.md).

## 6.1 The Linear-FM Pulse

This sub chapter states the problem, builds the chirp and examines it in time and in frequency. The straight-line sweep of [§6.1.2](#612-the-chirp-in-time) makes the compressed pulse narrow; the flat spectrum of [§6.1.3](#613-the-chirps-spectrum) makes it a sinc.

### 6.1.1 Why Compress a Pulse

The radar equation and the resolution formula of [Chapter 1](01-radar-equation.md) both involve the pulse length `τ`, in opposite directions. This section puts numbers to the conflict and shows that it is only apparent.

#### Energy and Resolution Pull Apart

[§1.3.2](01-radar-equation.md#132-noise-and-the-signal-to-noise-ratio) wrote the single-pulse SNR of a radar as

    SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L),

with peak transmit power `P_t`, antenna gain `G`, wavelength `λ`, radar cross section `σ`, range `R`, Boltzmann's constant `k`, reference temperature `T₀ = 290 K`, receiver noise bandwidth `B`, noise figure `F` and losses `L`. For a filter matched to an unmodulated pulse of length `τ`, the noise bandwidth is `B ≈ 1/τ`, so the numerator and denominator combine into `P_t τ = E`, the pulse energy in joules. This SNR is the *peak* output signal power over the *average* noise power, for a *single* pulse before any integration; every SNR in this chapter is of that kind.

The pulse length also fixes the range resolution. Two point targets at ranges `R` and `R + ΔR` return echoes delayed by `2R/c` and `2(R + ΔR)/c`. Their unmodulated echoes overlap unless the extra delay `2ΔR/c` exceeds `τ`, so the resolution is

    ΔR = cτ/2.

A 1 μs pulse resolves 150 m. A 100 μs pulse resolves 15 km, which is useless for telling two aircraft apart.

Think of shouting into a canyon. A long shout comes back loud, but two cliffs at slightly different distances return two long shouts that run into each other; a short clap separates them but may be too faint to hear. A transmitter is a voice of fixed loudness. Solid-state amplifiers deliver kilowatts, not megawatts, so energy must come from duration.

**Example 6.1** (The energy–resolution dilemma). An S-band surveillance radar at 3 GHz has a 33 dBi antenna, a 3 dB noise figure and 4 dB of losses. It must see a 1 m² target at 100 km with the 13.2 dB (13.18 dB exactly, [§4.3.3](04-noise-detection.md#433-the-required-snr)) needed for a 90 % probability of detection at a false-alarm probability of 10⁻⁶. The program evaluates `radar_equation_snr` with the matched noise bandwidth `1/τ`, checks it against the radar equation written out by hand, and solves for the peak power:

```text
--- Example 6.1: The energy-resolution dilemma
S-band radar: 3 GHz, G = 33 dBi, sigma = 1 m^2, R = 100 km, F = 3 dB, L = 4 dB, SNR needed 13.2 dB
  tau =     1 us: SNR per watt -50.01 dB, peak power needed    2092.7 kW, energy 2.0927 J, resolution c tau/2 =    149.9 m
  tau =   100 us: SNR per watt -30.01 dB, peak power needed      20.9 kW, energy 2.0927 J, resolution c tau/2 =  14989.6 m
  chirp of B = 1 MHz on the 100 us pulse: resolution c/(2B) = 149.9 m
```

A 1 μs pulse needs 2.09 MW of peak power, a 100 μs pulse only 20.9 kW. Both deliver the 2.09 J that the radar equation really asks for. The long pulse fits a solid-state transmitter but resolves only 15 km. The last line is the chapter's promise: sweep the 100 μs pulse over 1 MHz and the resolution returns to 150 m with the energy unchanged.

#### Bandwidth Sets Resolution

[§5.2.1](05-matched-filter.md#521-the-output-is-the-autocorrelation) showed that the matched filter's output for a noise-free echo is the autocorrelation of the pulse, `R_s(τ) = ∫ s(t) s*(t − τ) dt`, and that the Fourier transform of the autocorrelation is the energy spectrum `|S(f)|²`. A function and its Fourier transform cannot both be narrow: if `|S(f)|²` occupies a band `B`, then `R_s` has a peak about `1/B` wide. The range resolution is therefore

    ΔR = c/(2B),

and the duration of the pulse has nothing to do with it, except that an unmodulated pulse happens to have `B ≈ 1/τ`. This is why `cτ/2` in [§1.2.1](01-radar-equation.md#121-resolving-two-targets) *looked* like a statement about pulse length. It was really a statement about bandwidth.

Energy is a property of the pulse's magnitude, `∫|s|² dt`; bandwidth is a property of how fast the pulse changes. A long constant-amplitude pulse whose *phase* changes rapidly has both. All pulse-compression waveforms are of this kind: the chirp varies its phase smoothly, the phase codes of [§7.3.1](07-ambiguity-function.md#731-binary-phase-codes-and-the-barker-family) in jumps.

**Example 6.2** (Same length, different bandwidth). Two pulses of the same 100 μs length go through their matched filters. The first is unmodulated, with a bandwidth of about 10 kHz. The second sweeps 10 MHz. The unmodulated pulse's autocorrelation is a triangle of half-width `T`, whose 3-dB width is `2(1 − 1/√2)T`, and the program measures it by linear interpolation, which is exact for a triangle. The chirp's width is measured by `compressed_pulse_metrics`, which [§6.2.1](#621-the-compressed-pulse) describes:

```text
--- Example 6.2: Same length, different bandwidth
100 us unmodulated pulse: 3-dB width of its matched output 58.58 us = 0.5858 T (triangle: 2(1 - 1/sqrt 2) T = 0.5858 T)
100 us chirp, B = 10 MHz: 3-dB width 88.57 ns = 0.8857/B
  ratio of widths 661.4; in range 8780.7 m against 13.28 m
```

The two pulses have the same energy and so the same peak SNR, but their peaks differ in width by a factor of 661, `0.5858 BT/0.8857` with `BT = 1000`: 8.8 km against 13 m in range. Only the phase changed.

#### Exercises

**Exercise 6.1.** A pulse of 100 μs sweeps 50 MHz. Give its compression ratio, its range resolution, and the resolution of an unmodulated pulse of the same length.

<details><summary>Answer</summary>

The compression ratio is `BT = 50 × 10⁶ × 100 × 10⁻⁶ = 5000`. The compressed resolution is `c/(2B) = 2.998 m`, against `cT/2 = 14.99 km` uncompressed. The program compresses this chirp at 100 MHz and measures a 3-dB width of `0.8857/B`, the same fraction of `1/B` as for the `BT = 1000` chirp.

</details>

**Exercise 6.2.** A 77 GHz automotive radar must separate two pedestrians 7.5 cm apart in range. What swept bandwidth does it need? What resolution does a 4 GHz sweep give?

<details><summary>Answer</summary>

`B = c/(2ΔR) = 1.9986 GHz`, about 2 GHz. A 4 GHz sweep, the most the 77–81 GHz band allows, gives `c/(2B) = 3.75 cm`. Note that the carrier frequency does not appear: only the bandwidth sets the resolution.

</details>

### 6.1.2 The Chirp in Time

This section writes down the chirp, reads its frequency from its phase and asks how fast it must be sampled.

#### Phase Is the Integral of Frequency

A complex baseband signal `s(t)` stands for the real radio-frequency signal `√2 Re{s(t) e^{i2πf_c t}}` on a carrier `f_c`. This book, like `radar.py`, uses the carrier `e^{+i2πf_c t}`. With this sign, a closing target, whose Doppler shift `f_D = 2v_r/λ` is positive (`v_r > 0` for a target approaching the radar), multiplies the echo by `e^{+i2πf_D t}`. A positive baseband frequency is a frequency above the carrier.

The linear-FM pulse is

    s(t) = exp(iπ k t²),   |t| ≤ T/2,   k = B/T,

with unit amplitude, centred on `t = 0`. The *instantaneous frequency* of a signal `e^{iφ(t)}` is `φ′(t)/2π`, the rate at which its phase turns, measured in cycles per second. Here `φ = πkt²` and `φ′ = 2πkt`, so

    f_i(t) = k t,

a straight line from `−B/2` at `t = −T/2` to `+B/2` at `t = +T/2`. The constant `k` (in Hz/s) is the *chirp rate*. For `k > 0` the frequency rises (an *up-chirp*), for `k < 0` it falls (a *down-chirp*).

Phase is the integral of frequency, so a linearly rising frequency gives a quadratic phase. The python-audio course, Chapter 6, makes the same point for synthesizers: a glide written as `sin(2πf(t)t)` ends at the wrong pitch, because its instantaneous frequency is `f + t f′`. The factor `π` rather than `2π` in `πkt²` is the same correction.

The course function `lfm_chirp(bandwidth, duration, sample_rate)` samples this formula on `round(T f_s)` instants centred on zero:

```python
n = int(round(duration * sample_rate))
t = (np.arange(n) - (n - 1) / 2.0) / sample_rate
k = bandwidth / duration
return t, np.exp(1j * np.pi * k * t ** 2)
```

and `instantaneous_frequency(signal, sample_rate)` measures the frequency from the phase advance between neighbouring samples, `f[n] = f_s arg(s[n+1] s*[n])/2π`. For a chirp this difference is exact at the midpoint between the two samples, because the phase is a quadratic and the central difference of a quadratic is exact.

**Example 6.3** (The chirp's instantaneous frequency). The chirp that runs through the whole chapter has `B = 10 MHz` and `T = 100 μs`, so `BT = 1000` and `k = 10¹¹ Hz/s`. It is sampled at 40 MHz, four complex samples per `1/B`:

```text
--- Example 6.3: The chirp's instantaneous frequency
B = 10 MHz, T = 100 us, k = B/T = 1e+11 Hz/s, fs = 40 MHz, 4000 samples
  first and last midpoints t = -49.97500 us, +49.97500 us
  instantaneous frequency -4.9975 ... +4.9975 MHz, slope 1e+11 Hz/s, max |f - k t| = 2e-06 Hz
  largest phase step per sample 0.2499 pi rad
```

The measured frequency is `kt` at every midpoint, to microhertz. The extremes are ±4.9975 MHz, not ±5 MHz, because the outermost midpoints lie one sample interval (25 ns) inside the pulse ends ±T/2. The largest phase step between samples is a quarter of π, at the band edges.

#### Sampling a Chirp

Complex samples at rate `f_s` represent frequencies from `−f_s/2` to `+f_s/2` unambiguously. A frequency outside is *aliased*, indistinguishable from `f ± f_s` inside. The chirp occupies `−B/2 … +B/2`, so complex sampling needs `f_s ≥ B`; real sampling would need twice that, one reason radar receivers work at complex baseband. In the phase picture, the step `2πf/f_s` between samples must stay below π, since `π + ε` looks like `−π + ε`.

An aliased chirp's frequency jumps by `f_s` where it crosses `±f_s/2`: a sawtooth where a straight line should be. The samples no longer describe the transmitted pulse. It is a film of a wagon wheel that speeds up: below half a spoke per frame the film is right; beyond, the wheel seems to slow and turn backwards.

**Example 6.4** (Sampling a chirp too slowly). The program samples the same chirp at 40, 12 and 8 MHz and compares the measured instantaneous frequency with `kt`:

```text
--- Example 6.4: Sampling a chirp too slowly
fs =   40 MHz (4000 samples): measured -4.9975 ... +4.9975 MHz, true -4.9975 ... +4.9975 MHz, aliased fraction 0.000
fs =   12 MHz (1200 samples): measured -4.9917 ... +4.9917 MHz, true -4.9917 ... +4.9917 MHz, aliased fraction 0.000
fs =    8 MHz ( 800 samples): measured +3.0125 ... -3.0125 MHz, true -4.9875 ... +4.9875 MHz, aliased fraction 0.198
```

At 40 and 12 MHz the measurement is the true sweep. At 8 MHz the frequencies beyond ±4 MHz fold back by 8 MHz: the sweep starts at +3.0125 MHz instead of −4.9875 MHz, and 19.8 % of it, `1 − 4/4.9875`, is aliased. The worked example's 40 MHz is four times the minimum; it buys an accurate picture of the compressed pulse, not a better SNR.

#### Exercises

**Exercise 6.3.** Show that `s(t) = exp(−iπkt²)` is a down-chirp, and that it is the complex conjugate of the up-chirp. What is its matched filter?

<details><summary>Answer</summary>

The phase is `−πkt²`, so `f_i = −kt`, falling from `+B/2` to `−B/2`. It equals `s*(t)` for the up-chirp `s`. The matched filter for any pulse `p` correlates with `p` itself; for the down-chirp it correlates with `s*`, which is what Example 6.21 does with `np.conj(s)`.

</details>

**Exercise 6.4.** Give the largest phase step between samples of a chirp sampled at `f_s = 4B` and at `f_s = B`.

<details><summary>Answer</summary>

At the band edge `f = B/2`, the step is `2π(B/2)/f_s = πB/f_s`: π/4 = 0.7854 rad at `f_s = 4B` and π = 3.1416 rad at `f_s = B`, the limit itself. Example 6.3 measures `0.2499π`; the edge midpoint lies one sample inside the pulse end, a factor `1 − 2/N` with `N = 4000`.

</details>

### 6.1.3 The Chirp's Spectrum

The chirp spends a known amount of time at each frequency. This section turns that observation into the spectrum and finds where it fails.

#### Each Frequency Visited Once

The Fourier transform of the chirp is

    S(f) = ∫_{−T/2}^{T/2} exp(iπkt² − i2πft) dt.

The integrand is a unit phasor whose phase `ψ(t) = πkt² − 2πft` turns rapidly almost everywhere. Contributions from neighbouring instants point in different directions and cancel. Only near a *stationary point*, where `ψ′(t) = 2πkt − 2πf = 0`, does the phase pause long enough for the contributions to add up. That point is

    t* = f/k,

the instant at which the instantaneous frequency `kt` equals `f`. This is the method of *stationary phase*: a frequency component of the spectrum is built from the part of the pulse that is "singing" that frequency. Near `t*`, expand the phase to second order, `ψ(t) ≈ ψ(t*) + πk(t − t*)²`, and use the Fresnel integral `∫ e^{iπku²} du = e^{iπ/4}/√k` over the whole line:

    S(f) ≈ (1/√k) exp(−iπf²/k + iπ/4),   |f| < B/2.

The magnitude is constant across the band:

    |S(f)|² ≈ 1/k = T/B.

A second view: the sweep crosses a strip `df` in a time `df/k`, so the energy per unit bandwidth is `1/k`, the time spent per hertz. A frequency lingered on gets a large spectral density, one swept through quickly a small one. The same argument gives Carson's rule for FM synthesis in the python-audio course, Chapter 13.

**Example 6.5** (A flat spectrum by stationary phase). The program takes a zero-padded FFT of the worked example's chirp, scales it by the sample interval so that it approximates the continuous transform, and compares `|S(f)|²` with `T/B`:

```text
--- Example 6.5: A flat spectrum by stationary phase
BT = 1000 chirp, FFT of 1048576 points; T/B = 1e-11 s^2
  mean |S(f)|^2 / (T/B) over |f| < 0.4 B: 1.0008
  energy: integral |S|^2 df = 100.000000 us (E = T = 100 us); inside |f| < B/2: 99.28 %
```

Across the central 80 % of the band the spectrum averages `T/B` to 0.08 %. The total energy is exactly `T`, and 99.28 % of it lies inside `±B/2`; the next topic explains the rest.

#### Fresnel Ripples at Modest BT

Stationary phase treats the pulse as extending forever on both sides of `t*`. A frequency near the band edge is visited near an end of the pulse, where half of its stationary-phase region is missing. The exact spectrum follows by completing the square, `πkt² − 2πft = πk(t − f/k)² − πf²/k`, and substituting `x = √(2k)(t − f/k)`:

    |S(f)|² = (1/2k) |[C(x) + i S(x)]_{x₁}^{x₂}|²,
    x₁ = √(2k)(−T/2 − f/k),   x₂ = √(2k)(T/2 − f/k),

where `C` and `S` are the Fresnel integrals `C(x) = ∫₀^x cos(πu²/2) du` and `S(x) = ∫₀^x sin(πu²/2) du`. They describe optical diffraction at a straight edge, and the spectrum shows the same fringes. At the band centre, `x₂ = −x₁ = √(BT/2)`. With `BT = 1000` that is 22, far out on the Fresnel spiral where `C` and `S` have converged to ½; at `BT = 20` it is only 3.2, and the ripples are large.

The ripples put a few per cent of the energy outside `±B/2` and make the sidelobes depart from the sinc's at small `BT`. Both effects fade as `BT` grows, because the edge region where stationary phase fails is about `√k` wide in frequency, a fraction `1/√(BT)` of the band.

**Example 6.6** (Fresnel ripples). For chirps of `B = 10 MHz` with `BT = 20`, 100 and 1000, the program computes the spectrum by FFT and from the Fresnel integrals (`scipy.special.fresnel`), and reports the extreme ripple over the central 80 % of the band and the fraction of energy inside the band:

```text
--- Example 6.6: Fresnel ripples
  BT    ripple over |f| < 0.4B (FFT)   (Fresnel integrals)    energy in |f| < B/2
    20  -1.62 ... +1.70 dB             -1.58 ... +1.67 dB          94.7 %
   100  -1.26 ... +1.14 dB             -1.24 ... +1.13 dB          97.7 %
  1000  -0.45 ... +0.45 dB             -0.45 ... +0.45 dB          99.3 %
```

The methods agree to a few hundredths of a decibel (the residual is the sampled pulse's aliased tail). The ripple shrinks from about ±1.6 dB at `BT = 20` to ±0.45 dB at `BT = 1000`, and the energy outside the band from 5.3 % to 0.7 %. Below `BT ≈ 20` the stationary-phase picture is only a rough guide.

#### Exercises

**Exercise 6.5.** Use the stationary-phase spectrum to find the energy of the chirp by Parseval's theorem, and compare it with `∫|s|² dt`.

<details><summary>Answer</summary>

`∫|S|² df ≈ ∫_{−B/2}^{B/2} (1/k) df = B/k = T`. The time integral of `|s|² = 1` over the pulse is also `T`. Example 6.5 finds `100.000000 μs` from the FFT.

</details>

**Exercise 6.6.** What fraction of the energy of a `BT = 20` chirp falls outside `±B/2`? Why does it matter for the sample rate?

<details><summary>Answer</summary>

Example 6.6 gives 94.7 % inside, so 5.3 % outside. It decays slowly beyond the band edges, as the spectrum of a pulse with sharp ends must, and a complex sample rate of exactly `B` would alias it into the band. A margin above `B` (the course uses `4B`) keeps the aliased part negligible.

</details>

## 6.2 Compression: the Matched Filter for a Chirp

The matched filter of [Chapter 5](05-matched-filter.md) is the best linear receiver for a known pulse in white noise. This sub chapter applies it to the chirp: first the shape of its output, which depends on the bandwidth, then its SNR, which depends on the energy.

### 6.2.1 The Compressed Pulse

The output of the matched filter for a chirp is a short spike. This section computes the spike exactly and measures it.

#### Correlating with the Replica

The matched filter for a pulse `s` has impulse response `h(t) = s*(−t)`, so its output is a correlation of the received signal `x` with the transmitted replica:

    y(τ) = ∫ x(t + τ) s*(t) dt.

For a noise-free echo `x = s` this is the autocorrelation `R_s(τ)`, peaking at `R_s(0) = E`. In frequency the filter multiplies by `S*(f)`, with phase response `πf²/k − π/4` and hence group delay `−f/k`. The chirp visits frequency `f` at `t = f/k`, the filter delays it by `−f/k`, and every frequency emerges at `t = 0`: the filter holds back the early, low frequencies and hurries the late, high ones. Surface-acoustic-wave delay lines did this in analogue; in software the correlation is computed by FFT.

The course implements it as `pulse_compress(received, reference, window=None)`:

```python
ref = np.asarray(reference, dtype=complex)
if window is not None:
    ref = ref * (compression_taper(window, len(ref)) if isinstance(window, str) else np.asarray(window))
return fft_correlate(received, ref)
```

`fft_correlate(x, h)` returns `y[n] = Σ_k x[k + n] h*[k]` with the zero lag at index `len(h) − 1`. A unit-amplitude pulse of `N` samples has `E = N`. The window is the subject of [§6.3](#63-weighting-no-free-lunch). Then `compressed_pulse_metrics(output, sample_rate, upsample=16)` interpolates the output 16 times by zero-padding its spectrum (exact for a band-limited signal, as the compressed pulse is when `f_s > B`) and measures the peak, the 3-dB width and the highest sidelobe beyond the first minimum on each side.

**Example 6.7** (Compressing the BT = 1000 chirp). The worked example compresses the chirp of Example 6.3 with its own replica:

```text
--- Example 6.7: Compressing the BT = 1000 chirp
peak |y| = 4000.0 = N, i.e. 1.000000 x T; peak at lag +0.000 ns
3-dB width 88.57 ns = 0.8857/B (sinc 0.8859/B); Rayleigh resolution c/(2B) = 14.99 m
compression ratio T/(1/B) = BT = 1000; peak sidelobe -13.27 dB (exact cut -13.27 dB, sinc limit -13.26 dB)
```

The peak equals the energy `N = 4000` (`T` in continuous units). The 3-dB width, `0.8857/B`, is within 0.03 % of the sinc's `0.8859/B`. The *Rayleigh resolution* (peak to first null) is `1/B`, or `c/(2B) = 14.99 m` in range. The highest sidelobe, −13.27 dB, matches the exact formula of the next topic; the ideal sinc gives −13.26 dB. A 100 μs pulse now occupies about 100 ns: it has been compressed by `BT = 1000`.

#### The Exact Zero-Doppler Cut

The chirp's autocorrelation can be computed in closed form. For `0 ≤ τ < T` the pulse and its shifted copy overlap on `−T/2 + τ ≤ t ≤ T/2`, an interval of length `T − τ`. On it,

    s(t) s*(t − τ) = exp(iπk[t² − (t − τ)²]) = exp(iπk(2tτ − τ²)),

a pure tone of frequency `kτ`: two copies of a chirp, one delayed, differ at every instant by the constant frequency `kτ`. The integral of a tone over an interval of length `L` has magnitude `|sin(πfL)/(πf)| = L |sinc(fL)|`, with `sinc x = sin(πx)/(πx)`. With `f = kτ` and `L = T − |τ|` (the same holds for negative `τ`):

    |y(τ)| = (T − |τ|) |sinc(kτ(T − |τ|))|,   |τ| < T.

This is the zero-Doppler cut of the ambiguity function that [§7.2.2](07-ambiguity-function.md#722-the-chirps-sheared-ridge) develops. Near the peak, `|τ| ≪ T`, the argument is `kτT = Bτ` and

    |y(τ)| ≈ T |sinc(Bτ)|.

Everything about the compressed pulse follows from the sinc. Its 3-dB points are at `Bτ = ±0.443`, a width `0.886/B`. Its first nulls are at `τ = ±1/B`. Its first sidelobe is at `τ ≈ ±1.43/B`, with a height of `0.2172`, or −13.26 dB. Its sidelobes decay as `1/(πBτ)`, 6 dB per doubling of the delay.

The unmodulated pulse of Example 6.2 gives the triangle `(T − |τ|)` alone. The chirp multiplies that envelope by a sinc that carves a narrow spike out of it: the further apart the two copies, the faster their product oscillates and the more completely it averages to zero. A chirp is like a ruler whose tick marks crowd progressively closer: slide two copies against each other, and the marks line up only at zero offset.

**Example 6.8** (The exact zero-Doppler cut). The program compares the sampled output `|y|/N` at several lags with the exact cut and with the sinc limit:

```text
--- Example 6.8: The exact zero-Doppler cut
  lag tau     |y|/N (sampled)   exact (1-|tau|/T)|sinc(k tau (T-|tau|))|   sinc(B tau)
      0.0 ns   1.000000          1.000000                                  1.000000
     50.0 ns   0.636620          0.636620                                  0.636620
    100.0 ns   0.001000          0.001000                                  0.000000
    150.0 ns   0.212201          0.212201                                  0.212207
   1000.0 ns   0.009836          0.009836                                  0.000000
   1050.0 ns   0.028515          0.028515                                  0.030315
  10050.0 ns   0.003015          0.003011                                  0.003167
first null at tau = 100.100 ns (1/B = 100 ns); first sidelobe near 1.4303/B = 143.0 ns
```

Near the peak all three columns agree. Further out the finite-`BT` cut departs from the sinc: at `τ = 1/B` it is 0.001, because its null has moved out by the factor `1 + 1/(BT)` to 100.1 ns; at 1 μs it is 0.0098 where the sinc is zero. The sampled correlation (a Dirichlet kernel) and the continuous formula agree to six digits except at 10.05 μs, where they differ by 4 × 10⁻⁶.

#### Exercises

**Exercise 6.7.** Derive the first null of the exact cut and show that it lies at `τ ≈ (1 + 1/(BT))/B`.

<details><summary>Answer</summary>

The null is where `kτ(T − τ) = 1`, a quadratic `kτ² − kTτ + 1 = 0` with the small root `τ = (T − √(T² − 4/k))/2`. Expanding the square root, `√(T² − 4/k) ≈ T − 2/(kT) − 2/(k²T³)`, gives `τ ≈ 1/(kT) + 1/(k²T³) = (1/B)(1 + 1/(BT))`. For `BT = 1000` that is 100.1 ns, as Example 6.8 prints.

</details>

**Exercise 6.8.** The compressed pulse is sampled every `1/f_s`. What is the worst straddle loss ([§5.4.2](05-matched-filter.md#542-compressed-pulses-and-the-loss-budget)) at `f_s = 4B`? At `f_s = B`?

<details><summary>Answer</summary>

The worst case puts the peak midway between samples, at an offset of `1/(2f_s)`. The mainlobe is `sinc(Bτ)`, so the loss is `20 log₁₀ sinc(B/(2f_s))`: `20 log₁₀ sinc(1/8) = −0.224 dB` at `f_s = 4B` and `20 log₁₀ sinc(1/2) = 20 log₁₀(2/π) = −3.92 dB` at `f_s = B`. The program decimates the interpolated compressed pulse of Example 6.7 and finds both values to 0.01 dB. The fourfold oversampling of this chapter costs four times the data but keeps the straddle loss below a quarter of a decibel.

</details>

### 6.2.2 Energy and the Compression Gain

This section is about SNR: how much compression helps a weak echo, and how to count it in the radar equation.

#### The Compression Gain

[§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound) proved, with the Cauchy–Schwarz inequality, that the matched filter's output SNR is `2E/N₀` for white noise of two-sided spectral density `N₀/2`, or `E/σ²` at complex baseband with noise power `σ²` per sample, whatever the pulse's shape. The chirp attains the bound like any other pulse. The sweep buys resolution, the duration buys energy, and the two purchases do not interfere. Pulse compression pours the long shallow pulse into a tall narrow spike without spilling.

The same fact looks different from the receiver's point of view. Before compression, the echo is spread over `T`, and in a bandwidth `B` the noise power is `N₀B`. At complex baseband sampled at `f_s = B`, each sample sees the echo's power `|a|²` against noise power `σ²`, an SNR of `|a|²/σ²` per sample. The pulse has `N = BT` such samples. The matched filter adds them coherently: their signal amplitudes add (`N|a|`), while their independent noises add in power (`Nσ²`). The output SNR is

    (N|a|)²/(Nσ²) = N |a|²/σ² = BT × (SNR per sample).

The factor `BT` is the *compression gain*. A chirp of `BT = 1000` lifts an echo by 30 dB. An echo that is invisible in every individual sample, buried 20 dB under the noise, emerges from the compressor 10 dB above it.

This is the arithmetic of averaging `N` noisy measurements of one quantity, the coherent integration of [§4.4.1](04-noise-detection.md#441-coherent-integration) applied to the samples of one pulse.

**Example 6.9** (A target below the noise). The `BT = 1000` chirp is sampled at `f_s = B`, so that each sample is one resolution cell and `N = BT`. Its amplitude is 0.1 in noise of unit power per sample:

```text
--- Example 6.9: A target below the noise
BT = 1000 chirp sampled at fs = B: N = 1000 samples, amplitude 0.1, noise power 1
  SNR per sample -20.00 dB; after compression +9.90 dB (+/- 0.07); expected N |a|^2 = 10 = +10.00 dB
  compression gain 29.90 dB; 10 log10 BT = 30.00 dB
```

The SNR per sample is −20 dB; after compression it is +9.90 dB, within 1.5 standard errors of the predicted +10 dB. No single sample shows the target; the compressed output does.

#### The Radar Equation for a Compressed Pulse

Which bandwidth belongs in the radar equation's noise term `k T₀ B F` for a chirp? The front end passes the whole sweep, so the noise *before* the compressor is that of the swept bandwidth. But the matched filter that follows behaves as if its bandwidth were `1/T`, and the SNR at its output, which detection uses, is

    SNR = P_t T G² λ² σ / ((4π)³ R⁴ k T₀ F L) = E G² λ² σ / ((4π)³ R⁴ k T₀ F L),

the radar equation with `B = 1/T`. Equivalently, it is the SNR in the swept bandwidth plus the compression gain `10 log₁₀ BT`. The two bookkeeping methods give the same answer. Mixing them up is a classic error.

**Example 6.10** (The radar equation for a compressed pulse). The S-band radar of Example 6.1 transmits 20.9 kW for 100 μs with a 1 MHz sweep (`BT = 100`). The program evaluates `radar_equation_snr` with each candidate bandwidth:

```text
--- Example 6.10: The radar equation for a compressed pulse
  P_t = 20.9 kW, T = 100 us, noise bandwidth B = 1 MHz (wrong) : SNR -6.81 dB
  P_t = 20.9 kW, T = 100 us, noise bandwidth 1/T = 10 kHz      : SNR +13.19 dB
  difference 20.00 dB = 10 log10(BT) with BT = 100
```

With the swept bandwidth the target looks hopeless at −6.81 dB; with `1/T` it has the 13.2 dB it needs (13.19 dB, since 20.9 kW was rounded). The difference is the compression gain, 20 dB. Both numbers are right, at different points in the receiver: before compression and after.

#### Exercises

**Exercise 6.9.** A radar can transmit either 1 kW for 10 μs or 10 kW for 1 μs, both unmodulated. Compare their detection performance and range resolution. What changes if the long pulse sweeps 1 MHz?

<details><summary>Answer</summary>

Both carry 10 mJ, so the matched-filter SNR and the probability of detection are the same. Unmodulated, the resolutions are `cτ/2 = 1499.0 m` and 149.9 m. With a 1 MHz sweep the long pulse resolves `c/(2B) = 149.9 m`, as well as the short pulse, at a tenth of its peak power.

</details>

**Exercise 6.10.** An echo has an SNR of −25 dB per sample at `f_s = B`, and the chirp has `BT = 2000`. What is the SNR after compression? Is the target detectable with the 13.2 dB of Example 6.1?

<details><summary>Answer</summary>

`−25 + 10 log₁₀ 2000 = −25 + 33.01 = +8.01 dB`. That is below 13.2 dB, so a single pulse is not enough for a 90 % detection probability at `P_fa = 10⁻⁶`. Integrating several pulses ([§4.4](04-noise-detection.md#44-integrating-several-pulses)) or a longer pulse would make up the 5.2 dB.

</details>

## 6.3 Weighting: No Free Lunch

The compressed chirp's sidelobes start at −13.26 dB and decay only as `1/(πBτ)`. Beside a strong target, that matters. This sub chapter lowers the sidelobes with a taper, counts the cost, and looks at where the method breaks down and at shaping the sweep instead.

### 6.3.1 Sidelobes and Tapers

A sidelobe is a false echo at a delay where there is no target. This section shows how sidelobes hide weak targets and how a taper suppresses them.

#### The Masking Problem

Picture a small boat beside a large ship. The ship's compressed pulse has a train of sidelobes: the first at −13.26 dB about `1.43/B` away, then falling as `1/(πBτ)`, to about −30 dB ten cells away and −50 dB a hundred cells away. A weak target smaller than the strong target's sidelobes at its delay is *masked*: its own peak is still the right height, but it is buried in a ripple a detector cannot tell from a target. A radar watching small boats near ships, or small aircraft near clutter, needs sidelobes 30 to 40 dB down.

**Example 6.11** (A weak target in the sidelobes). A target 35 dB weaker than a strong one sits 1.5 μs (15 cells) away. The program compresses each separately and measures the strong target's sidelobes 1.0–2.0 μs away and the weak target's peak, both relative to the strong peak:

```text
--- Example 6.11: A weak target in the sidelobes
  no taper : strong target's sidelobes 1.0-2.0 us away peak at -30.46 dB; weak target at 1.5 us: -35.00 dB; margin -4.54 dB
  hamming  : strong target's sidelobes 1.0-2.0 us away peak at -47.44 dB; weak target at 1.5 us: -35.00 dB; margin +12.44 dB
```

Without a taper the sidelobes in that window reach −30.46 dB (the sinc envelope `1/(π × 10.5)` gives −30.4 dB), 4.5 dB above the weak target. With the Hamming taper of the next topic they fall to −47.44 dB and the weak target stands 12.4 dB clear, as the notebook's plot shows.

#### Tapering the Receive Filter

The compressed pulse is the inverse transform of `|S(f)|²`, a rectangle of width `B`, and its −13 dB sidelobes come from the rectangle's sharp edges, just as a uniformly lit aperture gives the −13 dB sidelobes of [§2.3](02-antennas-propagation.md#23-tapering-trading-gain-for-sidelobes) and a rectangular FFT window the leakage of the python-audio course, Chapter 8. The cure is to round the edges: replace the matched filter `S*(f)` by

    H(f) = W(f) S*(f),

with a *weighting* `W(f)` that falls smoothly towards the band edges. The output spectrum is `≈ (T/B) W(f)` and the compressed pulse is the transform of `W`. For a chirp the weighting can be applied in time: the chirp visits `f` at `t = f/k`, so a taper `w(t/T)` on the *reference* weights the band by `w(f/B)`, to the accuracy of stationary phase. `pulse_compress` does this through `compression_taper(name, n)`:

```python
x = (np.arange(n) - (n - 1) / 2.0) / n
if name in (None, "rect"):
    return np.ones(n)
if name == "hann":
    return 0.5 + 0.5 * np.cos(2.0 * np.pi * x)
return aperture_taper(name, x)
```

The Hamming taper is literally `aperture_taper("hamming", x) = 0.54 + 0.46 cos(2πx)` from [Chapter 2](02-antennas-propagation.md): the antenna designer dims the edges of the dish, the receiver de-emphasizes the ends of the chirp. The taper goes only on the receive side, so the transmitter still runs saturated at full power.

**Example 6.12** (The Hamming taper on the BT = 1000 chirp). The program compresses the worked example's chirp with the Hamming-weighted reference:

```text
--- Example 6.12: The Hamming taper on the BT = 1000 chirp
taper ends 0.0800, centre 1.0000; peak |y| = 2160.0 = sum w
3-dB width 130.3 ns = 1.3031/B (x1.47); peak sidelobe -42.66 dB (continuous Hamming -42.68 dB)
```

The peak is now `Σw = 0.54 N = 2160`. The mainlobe has widened by 1.47, to `1.3031/B`, and the highest sidelobe is at −42.66 dB, within 0.02 dB of the continuous Hamming transform: 29 dB lower than before.

#### Exercises

**Exercise 6.11.** At what delay, and at what range offset, does the first sidelobe of an untapered `B = 10 MHz` chirp appear?

<details><summary>Answer</summary>

The first sidelobe of `sinc(Bτ)` is at `Bτ = 1.4303`, so `τ = 143.0 ns`, a range offset of `cτ/2 = 21.4 m`. A target 13 dB weaker, 21 m from a strong one, can be hidden exactly there.

</details>

**Exercise 6.12.** Why not taper the transmitted pulse, so that the matched filter (still matched) produces low sidelobes and no SNR loss?

<details><summary>Answer</summary>

Tapering the transmitted amplitude lowers the transmitted energy. A Hamming-weighted pulse of peak power `P_t` carries `mean(w²) = 0.3974` of the energy of a constant-amplitude pulse, a loss of 4.0 dB, much more than the 1.34 dB of receive weighting. In addition, efficient power amplifiers work saturated at a constant output, and amplitude modulation forces them to back off. Receive-side weighting, or the frequency shaping of [§6.3.3](#633-when-the-mapping-breaks), is preferred.

</details>

### 6.3.2 The Price of a Taper

A tapered filter is no longer matched, so by the Cauchy–Schwarz bound of [§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound) it loses SNR. This section computes that loss and the loss of resolution, and compares tapers.

#### Mainlobe Widening

For a long chirp the compressed pulse with taper `w` is, near the peak, `T` times the Fourier transform of `w` evaluated at `ν = Bτ`. The Hamming taper `w(x) = 0.54 + 0.46 cos(2πx)` on `|x| ≤ ½` is a constant plus two complex exponentials, `0.23 e^{i2πx} + 0.23 e^{−i2πx}`. The transform of a constant over a unit interval is `sinc ν`; an exponential `e^{±i2πx}` shifts it to `sinc(ν ∓ 1)`. So

    W(ν) = 0.54 sinc ν + 0.23 [sinc(ν − 1) + sinc(ν + 1)].

The shifted sincs are one lobe out of step with the central one, so their sidelobes have opposite signs, and 0.54 and 0.23 are chosen to cancel the first sidelobe almost perfectly. The price is in the mainlobe: at `ν = 1`, the uniform null, `0.23 sinc 0` remains, and the mainlobe extends to `ν = 2`.

**Example 6.13** (The continuous Hamming transform). The program evaluates `W(ν)/W(0)`, finds its first null and 3-dB width by root finding, and scans for its highest sidelobe:

```text
--- Example 6.13: The continuous Hamming transform
W(nu)/W(0) = [0.54 sinc nu + 0.23 (sinc(nu-1) + sinc(nu+1))]/0.54
  W(1)/W(0) = 0.425926; first null at nu = 2.0000 (uniform: 1)
  3-dB width 1.3030 (uniform 0.8859), ratio 1.4708; highest sidelobe -42.68 dB at nu = 4.498
```

The 3-dB width grows from 0.8859 to 1.3030, a ratio of 1.4708. The highest sidelobe, −42.68 dB, is not the first but sits at `ν = 4.5`: the first ones are cancelled so well that the fourth is the largest.

#### The SNR Loss

The tapered filter is `h = w s` in the correlator, with `w` the taper samples. For an echo `s` of unit amplitude, the output at the matched lag is the signal `Σ w_n |s_n|² = Σ w_n`. The noise output is `Σ n_m w_m s_m*`, a sum of independent terms of variance `σ² w_m²`, so its power is `σ² Σ w²`. The SNR is

    SNR_w = (Σw)² / (σ² Σw²),

against `N/σ²` for the matched filter (`w = 1`). Their ratio is the *taper loss*

    L = N Σw² / (Σw)² ≥ 1,

by the Cauchy–Schwarz inequality `(Σ w × 1)² ≤ Σw² × Σ1²`, with equality only for a constant taper. This is `window_snr_loss_db`, the reciprocal of the `array_taper_efficiency` of [§10.3.1](10-phased-arrays.md#1031-sidelobes-and-tapers), and the *equivalent noise bandwidth* in bins of the python-audio course, Chapter 8.

For a continuous taper `w = a + b cos(2πx)`, the mean of `w` is `a`, and the mean of `w²` is `a² + b²/2` (the cross term averages to zero, and `cos²` averages to ½). So

    L = 1 + b²/(2a²).

For Hamming (`a = 0.54`, `b = 0.46`) this is `1 + 2(0.23/0.54)² = 1.3628`, or 1.3444 dB. For Hann (`a = b = 0.5`) it is 1.5, or 1.76 dB.

**Example 6.14** (The SNR loss three ways). The program computes the Hamming loss from the taper samples, from the continuous formula, from the tapered filter's actual peak response and noise gain, and by Monte Carlo with 2000 seeded noise draws through both filters:

```text
--- Example 6.14: The SNR loss three ways
  N sum w^2 / (sum w)^2:                1.3444 dB
  continuous 1 + 2 (0.23/0.54)^2 = 1.3628: 1.3444 dB
  filter's peak^2 / (noise gain x E):   1.3444 dB
  Monte Carlo, 2000 noise draws:         1.32 dB
```

The first three agree to four decimals and the Monte Carlo average within its statistical error. A Hamming taper costs 1.34 dB, which shortens the maximum range by about 7 %. The taper's bill has two items, a 47 % wider mainlobe and 1.34 dB of SNR, and it buys dynamic range. There is no free lunch: the matched filter is the unique best filter for SNR, so any sidelobe reduction costs SNR.

#### A Menu of Tapers

The Hann taper `0.5 + 0.5 cos(2πx)` falls to zero with zero slope, so its sidelobes decay as `1/ν³`, but the first is at −31.5 dB. Hamming's pedestal of 0.08 leaves a jump at the ends, so its far sidelobes decay only as `1/ν`. The *Taylor* taper (Taylor 1955), designed for antennas, holds the first `n̄ − 1` sidelobes at a chosen level; it is the usual radar choice, losing the least SNR for a given peak sidelobe. The course provides `taylor_weights(n, sll_db, nbar)`.

**Example 6.15** (A menu of tapers). Each taper is applied to the worked example's chirp:

```text
--- Example 6.15: A menu of tapers
  taper              3-dB width   peak sidelobe   SNR loss
  uniform              0.886/B       -13.27 dB      0.00 dB
  Hamming              1.303/B       -42.66 dB      1.34 dB
  Hann                 1.441/B       -31.47 dB      1.76 dB
  Taylor 35 dB, nbar 5 1.188/B       -34.98 dB      0.93 dB
  Taylor 40 dB, nbar 5 1.246/B       -39.80 dB      1.14 dB
```

Every taper that lowers the sidelobes widens the mainlobe and costs SNR. The 35 dB Taylor taper reaches its design level for 0.93 dB and a 34 % wider mainlobe. Hann pays more than Hamming in width and SNR for 11 dB less suppression; its fast far-sidelobe decay matters more in spectral analysis.

#### Exercises

**Exercise 6.13.** Compare the SNR loss of the Hann and Hamming tapers. Why does the one with the lower first sidelobe lose less?

<details><summary>Answer</summary>

Hann loses `10 log₁₀ 1.5 = 1.76 dB` and Hamming 1.34 dB. Hamming keeps a pedestal of 0.08 at its ends, so it is closer to the uniform (matched) weighting and loses less. Its first sidelobe is cancelled by design, but its far sidelobes decay only as `1/ν`. Low sidelobes come from smooth weighting *of the right shape*, not simply from a deeper taper.

</details>

**Exercise 6.14.** Derive the loss `L = 1 + b²/(2a²)` for `w = a + b cos(2πx)` on `|x| ≤ ½`, and evaluate it for Hamming and Hann.

<details><summary>Answer</summary>

`L = mean(w²)/mean(w)²`. Over a whole period, `mean(cos) = 0` and `mean(cos²) = ½`, so `mean(w) = a` and `mean(w²) = a² + b²/2`. Then `L = 1 + b²/(2a²)`: 1.3628 for Hamming, 1.5000 for Hann. The program checks both by numerical averaging.

</details>

**Exercise 6.15.** By how much does each of the Hamming and the 35 dB Taylor tapers reduce a radar's maximum detection range?

<details><summary>Answer</summary>

`R_max ∝ SNR^{1/4}`, so a loss of `L` dB scales the range by `10^{−L/40}`. Hamming: `10^{−1.344/40} = 0.9255`, a range 7.4 % shorter. Taylor 35 dB: `10^{−0.926/40} = 0.9481`, 5.2 % shorter.

</details>

### 6.3.3 When the Mapping Breaks

The previous sections assumed a large `BT`, so that time maps onto frequency, and a linear sweep. This section relaxes each.

#### Tapers at Small BT

The time taper relies on the time–frequency map `f = kt`. But each frequency is built from a stretch of the pulse about `1/√k` long, so the time taper is smeared over about `√k = B/√(BT)` in frequency. And a short chirp's spectrum carries the Fresnel ripples of Example 6.6, so the output spectrum `W(f)|S(f)|²` is a taper times a ripple. Spectral ripple produces time sidelobes as surely as a sharp edge does.

**Example 6.16** (Tapers at small BT). The program compresses chirps of `B = 10 MHz` with `BT` from 20 to 1000, with and without the Hamming taper:

```text
--- Example 6.16: Tapers at small BT
  BT     uniform: width   sidelobe     Hamming: width   sidelobe
     20  0.8770/B    -13.96 dB          1.3086/B    -28.43 dB
     50  0.8825/B    -13.52 dB          1.3053/B    -36.39 dB
    100  0.8842/B    -13.39 dB          1.3041/B    -40.60 dB
    200  0.8850/B    -13.32 dB          1.3035/B    -42.21 dB
   1000  0.8857/B    -13.27 dB          1.3031/B    -42.66 dB
```

The untapered sidelobe barely moves (each value matches the exact finite-`BT` cut). The Hamming taper reaches −42.66 dB only at `BT = 1000`; at `BT = 20` it achieves −28.43 dB, 14 dB short of its design, though the mainlobe hardly changes. The remedies are a longer pulse, or a receive filter computed numerically for that exact pulse.

#### Nonlinear FM

The taper's SNR loss comes from mismatching the receiver to the pulse. Stationary phase suggests another route. The power spectrum of a frequency-modulated pulse is, approximately, the time spent per unit bandwidth:

    |S(f)|² ≈ 1/|f_i′(t*)|,

where `f_i(t)` is the instantaneous frequency and `t*` the instant at which it equals `f`. A sweep that lingers near the band centre and hurries through the edges makes a tapered spectrum with the transmitter's modulation instead of the receiver's weighting. The amplitude stays constant and the receiver stays matched, so nothing is lost. This is *nonlinear FM* (NLFM). For a Hamming-shaped spectrum, set `dt/df ∝ W(f) = 0.54 + 0.46 cos(2πf/B)`, integrate for `t(f)`, invert for `f_i(t)` and integrate again for the phase. The program's helper `nlfm_pulse` does this, since `radar.py` has no NLFM generator.

**Example 6.17** (A nonlinear-FM pulse). The NLFM pulse has the same `B = 10 MHz` and `T = 100 μs` as the worked example. It is compressed with its own matched filter, then both it and the linear chirp are given Doppler shifts:

```text
--- Example 6.17: A nonlinear-FM pulse
Hamming-shaped spectrum by the sweep rate: rate at the centre 5.4e+10 Hz/s, at the edges 6.74e+11 Hz/s (ratio 12.5)
matched filter, no taper: 3-dB width 1.3038/B, peak sidelobe -41.84 dB, SNR loss 0 dB
  Doppler    LFM: peak     sidelobe       NLFM: peak    sidelobe
     0 kHz    +0.000 dB    -13.27 dB       +0.000 dB    -41.84 dB
     5 kHz    -0.004 dB    -13.27 dB       -0.100 dB    -21.96 dB
    10 kHz    -0.009 dB    -13.26 dB       -0.366 dB    -15.73 dB
    50 kHz    -0.044 dB    -13.25 dB       -3.091 dB     -4.83 dB
```

The sweep is 12.5 times faster at the edges than at the centre (`1/0.08`). With no taper the NLFM pulse has a mainlobe of `1.3038/B`, almost Hamming's, sidelobes at −41.84 dB, and no SNR loss: the taper's 1.34 dB, recovered.

The Doppler rows show the catch. The linear chirp shrugs off 50 kHz. The NLFM sidelobes rise to −22 dB at only 5 kHz, half the Doppler resolution `1/T`, and at 50 kHz the response is smeared out. A Doppler shift adds `f_D` to the instantaneous frequency; for the straight line `kt` that is a rigid time shift `f_D/k` ([§6.4.1](#641-rangedoppler-coupling)), but for a curved sweep the shift `f_D/f_i′(t)` differs along the pulse by more than ten times, so its parts compress at different delays. NLFM trades Doppler tolerance for SNR (Levanon and Mozeson 2004); it suits targets of small, known Doppler.

#### Exercises

**Exercise 6.16.** Explain in your own words why a Hamming time taper does not give Hamming sidelobes on a `BT = 20` chirp.

<details><summary>Answer</summary>

The taper acts on the spectrum only through the time–frequency map `f = kt`, which is sharp only when the stationary-phase region, about `1/√k` long, is short compared with `T`, that is when `BT ≫ 1`. At `BT = 20` the map is blurred over `1/√20 ≈ 22 %` of the band. In addition, the chirp's spectrum carries ±1.6 dB Fresnel ripples (Example 6.6), and the output spectrum is the taper times these ripples. Spectral ripple makes time sidelobes; Example 6.16 measures −28.43 dB instead of −42.66 dB.

</details>

**Exercise 6.17.** For an NLFM pulse whose spectrum follows `W(f) = 0.54 + 0.46 cos(2πf/B)`, find the ratio of the sweep rates at the band edge and the band centre.

<details><summary>Answer</summary>

The time spent per hertz is proportional to `W`, so the sweep rate `df/dt` is proportional to `1/W`. The ratio is `W(0)/W(B/2) = 1/(0.54 − 0.46) = 1/0.08 = 12.5`. Example 6.17 measures `6.74 × 10¹¹ / 5.4 × 10¹⁰ = 12.5`.

</details>

## 6.4 Doppler and Stretch Processing

The matched filter of [§6.2](#62-compression-the-matched-filter-for-a-chirp) assumes no Doppler shift, but targets move. This sub chapter asks what motion does to the compressed chirp and how radars live with it, then turns the chirp's time–frequency structure to advantage in stretch processing.

### 6.4.1 Range–Doppler Coupling

A Doppler shift moves the chirp's compressed peak. This section derives by how much and compares the chirp's tolerance of Doppler with that of an unmodulated pulse.

#### The Shifted Peak

A target closing at radial speed `v_r` returns its echo with the Doppler shift `f_D = 2v_r/λ`, positive for a closing target. Like the pitch of a passing siren, the frequency is higher while the source approaches. At complex baseband with the carrier `e^{+i2πf_c t}`, the echo of the chirp is

    s(t) e^{i2πf_D t} = exp(iπkt² + i2πf_D t).

Complete the square:

    πkt² + 2πf_D t = πk(t + f_D/k)² − πf_D²/k.

Apart from a constant phase, the Doppler-shifted echo *is the chirp advanced by* `f_D/k`: its frequency line `kt + f_D = k(t + f_D/k)` is the same line moved left. Shifting a line up or sideways gives the same result, so the matched filter cannot tell an early echo from a higher-pitched one, and puts the peak at

    Δt = −f_D/k,

earlier than the true delay for a closing target on an up-chirp. In range that is an error of `−c f_D/(2k)`.

The echo's *envelope* has not moved, so only the overlap `B − |f_D|` of its band with the reference's takes part: the peak falls to `1 − |f_D|/B` and the mainlobe widens by `1/(1 − |f_D|/B)`. [§7.2.2](07-ambiguity-function.md#722-the-chirps-sheared-ridge) obtains these facts from the chirp's ambiguity function, `|χ(τ, f)| = (T − |τ|)|sinc((f + kτ)(T − |τ|))|`, whose ridge runs along `f = −kτ`: setting `τ = −f_D/k` makes the sinc's argument zero and leaves a height of `T − |f_D|/k = T(1 − |f_D|/B)`.

**Example 6.18** (A 50 kHz Doppler shift). The worked example's chirp returns from a target with `f_D = 50 kHz`, a fast jet closing at about Mach 2 on an X-band radar:

```text
--- Example 6.18: A 50 kHz Doppler shift
f_D = 50 kHz is a closing speed of f_D lambda/2 = 749.5 m/s at 10 GHz
  peak moves -0.5000 us (-74.94 m); -f_D/k = -0.5000 us
  peak height -0.044 dB; 20 log10(1 - f_D/B) = -0.044 dB
  3-dB width 0.8903/B (0.8859/(1 - f_D/B) = 0.8903/B), sidelobe -13.25 dB
```

The peak moves 0.5000 μs earlier, putting the target 74.94 m (five cells) too close. Its height falls by only 0.044 dB, and width and sidelobes hardly change: only the range is wrong.

#### Doppler Tolerance

A waveform whose compressed peak survives Doppler is *Doppler tolerant*; the chirp is the textbook example. An unmodulated pulse of the same length is the opposite: its output at zero lag is `T sinc(f_D T)`, zero at `f_D = 1/T`, and at other lags it is `|sin(πf_D u)|/(πf_D)` with overlap `u = T − |τ|`. Choosing `u = 1/(2f_D)` makes the numerator 1, so relative to the peak `T` the best it can do is

    1/(π f_D T),   f_D T ≥ ½.

**Example 6.19** (Doppler tolerance). The program compresses the chirp and an unmodulated pulse of the same 100 μs, each with Doppler-shifted echoes, and records the best response over all lags:

```text
--- Example 6.19: Doppler tolerance
  f_D        f_D T   chirp: peak   at        unmodulated: best peak   1/(pi f_D T)
       5 kHz    0.5   -0.004 dB    -0.050 us     -3.92 dB                 -3.92 dB
      10 kHz    1.0   -0.009 dB    -0.100 us     -9.94 dB                 -9.94 dB
      50 kHz    5.0   -0.044 dB    -0.500 us    -23.92 dB                -23.92 dB
     500 kHz   50.0   -0.446 dB    -5.000 us    -43.92 dB                -43.92 dB
    2000 kHz  200.0   -1.938 dB   -20.000 us    -55.93 dB                -55.96 dB
```

At 50 kHz the chirp has lost 0.044 dB and the unmodulated pulse 23.92 dB, as `1/(πf_D T)` predicts. At 2 MHz the chirp still loses under 2 dB, though its peak has wandered 20 μs. The chirp buys its tolerance by converting Doppler into a delay error; [§7.1.3](07-ambiguity-function.md#713-the-volume-theorem) shows this is a choice of where to put a fixed volume under the ambiguity surface.

#### Exercises

**Exercise 6.18.** A chirp of 10 MHz in 20 μs (`k = 5 × 10¹¹ Hz/s`) at 10 GHz sees a target closing at 600 m/s. Find the Doppler shift, the delay error and the range error.

<details><summary>Answer</summary>

`f_D = 2v/λ = 2 × 600 × 10¹⁰/c = 40.03 kHz`. The delay error is `f_D/k = 80.06 ns`, a range error of `c f_D/(2k) = 12.00 m`, with the target placed too close. The simulated compression of this `BT = 200` chirp puts the peak 79.92 ns early (11.98 m). The 0.14 ns gap is the tilt of the ridge's `(T − |τ|)` factor, which [§6.4.2](#642-living-with-the-coupling) computes as `3/(π²B²T) = 0.15 ns`.

</details>

**Exercise 6.19.** What closing speed gives a 50 kHz Doppler shift at 77 GHz? Is range–Doppler coupling a concern for an automotive radar using chirps of a few gigahertz in tens of microseconds?

<details><summary>Answer</summary>

`v = f_D λ/2 = 97.335 m/s`, or 350.4 km/h, faster than any car. The coupling is `f_D/k`: with, say, 1 GHz in 50 μs, `k = 2 × 10¹³ Hz/s` and the 50 kHz target's error is 2.5 ns, or 0.37 m: more than two 15 cm resolution cells, though small in absolute terms. [§12.2.2](12-fmcw-sar.md#1222-coupling-and-migration) treats this coupling in FMCW radars and shows why a steep chirp keeps it small.

</details>

### 6.4.2 Living with the Coupling

This section shows the two standard remedies for the range error: subtract it using a measured Doppler, or cancel it with a chirp of opposite slope.

#### Correcting from the Measured Doppler

A pulse-Doppler radar measures each target's Doppler from the phase change of its echo over a pulse train ([§8.1.1](08-doppler-processing.md#811-the-doppler-shift-of-a-moving-target)). With `f_D` known, the error can be added back:

    R = R_measured + c f_D/(2k).

The correction must use the unfolded Doppler, not an aliased value ([§8.1.3](08-doppler-processing.md#813-slow-time-aliasing-and-blind-speeds)). Even with a perfect `f_D` a small bias remains: along the ridge the factor `T − |τ|` grows towards zero delay and tilts the peak towards `τ = 0`. Write `τ = −f_D/k + δ`, with `T′ = T − f_D/k` the overlap at the ridge's centre, and expand the sinc for small `δ`: `sinc x ≈ 1 − π²x²/6` with `x = kδT′`. The response is then about `(T′ + δ)(1 − π²k²T′²δ²/6)`, whose derivative vanishes at

    δ ≈ 3/(π²k²T′³) ≈ 3/(π²B²T).

The bias shrinks as `1/(B²T)`. It is 30 ps for the worked example's chirp (10 MHz in 100 μs), far below anything that matters, but 3.0 ns for a 1 MHz sweep in 100 μs, 0.3 % of a resolution cell and enough to show in a simulation.

**Example 6.20** (Correcting the range from the measured Doppler). An S-band surveillance radar sweeps 1 MHz in 100 μs (`BT = 100`), and an airliner closes at 250 m/s. The program simulates the echo at a known delay, compresses it, converts the peak to range, and applies the correction:

```text
--- Example 6.20: Correcting the range from the measured Doppler
S-band 3 GHz, B = 1 MHz in 100 us (k = 1e+10 Hz/s, BT = 100), aircraft closing at 250 m/s
  f_D = 2v/lambda = 5003.5 Hz; predicted shift -f_D/k = -0.5003 us = -75.00 m (resolution c/(2B) = 149.9 m)
  simulated shift -0.4971 us; -f_D/k + 3/(pi^2 B^2 T) = -0.4973 us
  true range 60000.00 m; measured 59925.48 m; corrected by +c f_D/(2k): 60000.48 m (residual +0.48 m)
```

The 5.0 kHz Doppler moves the target 75.00 m closer, half a resolution cell. The simulated shift agrees with `−f_D/k` plus the ridge tilt of 3.0 ns, and after correction the range is right to 0.48 m, which is that tilt (`c × 3.0 ns/2 = 0.46 m`).

#### Up and Down Chirps

An up-chirp and a down-chirp couple range and Doppler with opposite signs. For the down-chirp `k` is negative, so its peak moves by `−f_D/k = +f_D/|k|`, later rather than earlier. A radar that transmits one of each and compresses each with its own replica measures

    t_up = τ − f_D/|k|,    t_down = τ + f_D/|k|.

Their mean is the true delay and their half-difference gives the Doppler shift:

    τ = (t_up + t_down)/2,    f_D = |k|(t_down − t_up)/2.

Two rulers bent in opposite directions give the right length on average, and their disagreement measures the bend.

**Example 6.21** (Up and down chirps). An echo at a delay of 3.0 μs with a Doppler shift of 50 kHz is compressed with the up-chirp and, separately, with the down-chirp `s*`:

```text
--- Example 6.21: Up and down chirps
echo at delay 3.000 us (449.69 m) with f_D = 50 kHz
  up-chirp peak   2.5000 us (tau - f_D/k = 2.5000)
  down-chirp peak 3.5000 us (tau + f_D/k = 3.5000)
  mean 3.0000 us -> range 449.69 m; k x half-difference = 50.00 kHz
```

The two chirps place the target 0.5 μs early and late; the mean returns 3.0000 μs and the half-difference 50.00 kHz: range and Doppler from one pair of pulses. The ridge-tilt bias pulls both peaks towards the true delay, so it cancels in the mean. It shortens the half-difference by 30 ps, which lowers the Doppler estimate by `kδ = 3 Hz`, invisible at this precision.

With two targets the processor must pair peaks, and the wrong pairing gives *ghost* targets (Exercise 6.21).

#### Exercises

**Exercise 6.20.** Derive the down-chirp's peak shift `+f_D/|k|` by completing the square in `−π|k|t² + 2πf_D t`.

<details><summary>Answer</summary>

`−π|k|t² + 2πf_D t = −π|k|(t − f_D/|k|)² + πf_D²/|k|`. The Doppler-shifted down-chirp is the down-chirp *delayed* by `f_D/|k|`, so its compressed peak appears `f_D/|k|` late. Example 6.21 measures 3.5000 μs for a true 3.0000 μs and `f_D/|k| = 0.5 μs`.

</details>

**Exercise 6.21.** Two targets give up-chirp peaks at `t₁, t₂` and down-chirp peaks at `t₃, t₄`. How many target hypotheses are there, and which are physically suspicious?

<details><summary>Answer</summary>

Each up-chirp peak can pair with either down-chirp peak: four combinations, of which two are real and two are ghosts. A pairing is suspicious if it implies an implausible speed (`f_D` beyond the fastest expected target) or a negative delay. Otherwise a third waveform or the track history must decide, because a single up/down pair cannot.

</details>

### 6.4.3 Stretch Processing

A 1 GHz chirp resolves 15 cm, and its matched filter needs complex samples at over 1 GHz. For targets in a short range window, such as a ship being imaged or a SAR scene, stretch processing (Caputi 1971) is cheaper: it mixes the echo with a copy of the chirp *before* the ADC, and range becomes frequency.

#### Dechirp on Receive

Multiply the echo `s(t − τ)` by the conjugate of the reference chirp `s(t)` in the analogue mixer:

    s(t − τ) s*(t) = exp(iπk[(t − τ)² − t²]) = exp(−i2πkτ t + iπkτ²).

The quadratic phases cancel and leave a *beat* tone at `−kτ`: an echo lagging by `τ` is always `kτ` lower in frequency. This is the cancellation of [§6.2.1](#621-the-compressed-pulse), done before sampling. An FFT of the beat is a range profile, with `R = −cf/(2k)`.

The course function `stretch_beat_signal(delays, amplitudes, bandwidth, duration, sample_rate)` produces the mixer output for echoes at given delays, sampled at the low ADC rate, and `stretch_range_profile(beat, sample_rate, chirp_rate)` takes the FFT and converts frequency to range.

Two singers perform the same glissando, one starting late: the listener hears a steady difference tone whose pitch tells how late.

**Example 6.22** (Stretch processing of two echoes). The worked example's chirp returns echoes from 200 and 600 ns (amplitudes 1 and 0.5). The beat signal is sampled at only 250 kHz, 25 samples over the 100 μs pulse:

```text
--- Example 6.22: Stretch processing of two echoes
echoes at 200 and 600 ns: beats -k tau = -20 and -60 kHz; ADC 250 kHz, 25 samples
  range peaks 29.979 m and 89.938 m; c tau/2 = 29.979 and 89.938 m
  bin spacing 14.990 m = c/(2kT) = c/(2B) = 14.990 m; peak heights 25.0 and 12.5
```

The beats are −20 and −60 kHz. The FFT's bins are `1/T = 10 kHz` apart, which in range is `c/(2kT) = c/(2B) = 14.99 m`: exactly the matched filter's resolution. Both tones fall on bins, so the peaks are at `cτ/2` to the micrometre, with heights equal to amplitude times the number of samples. The matched filter for this chirp needed 4000 samples at 40 MHz; the stretch processor needs 25 at 250 kHz, a rate 1/40 of the bandwidth.

#### Resolution and ADC Rate

Why is the resolution unchanged? Tones lasting `T` are resolved if they differ by `1/T`; echoes `Δτ` apart give beats `kΔτ` apart, so they are resolved when `Δτ ≥ 1/(kT) = 1/B`. Time and frequency have traded places, hence the name time-transformation.

The ADC rate is what changes. A range window of depth `ΔR` spans delays `2ΔR/c`, and so beats over a band

    B_beat = k · 2ΔR/c,

far less than `B` for a short window. With the reference timed to the window's centre `R_c`, the beats run over `±B_beat/2`, and a complex ADC slightly faster than `B_beat` holds them. Echoes from outside the window are aliased or filtered away: stretch processing is a zoom lens, not a wide-angle one ([§12.1.3](12-fmcw-sar.md#1213-stretch-processing-and-the-cheap-adc)).

**Example 6.23** (A 1 GHz sweep through a 12.5 MHz ADC). A high-resolution radar sweeps 1 GHz in 100 μs and images a window 150 m deep, with the reference timed to the window's centre. The program checks the beat at the window's far edge and resolves two echoes two range bins apart:

```text
--- Example 6.23: A 1 GHz sweep through a 12.5 MHz ADC
B = 1 GHz in 100 us (k = 1e+13 Hz/s), 150 m window, reference timed to its centre R_c
  beats span +-k 2 (75 m)/c = +-5.0035 MHz, a band of 10.0069 MHz; ADC 12.5 MHz complex, 1250 samples
  echo at R_c + 75 m: measured beat -5.0035 MHz
  bins c/(2B) = 14.99 cm; echoes at R_c + 29.979 and R_c + 30.279 m -> peaks at 29.979 and 30.279 m; bin midway -48 dB
```

A 12.5 MHz complex ADC with 1250 samples replaces a matched filter needing over 1 GHz and 100,000 samples, and two echoes 30 cm apart appear on their own bins with the bin between them 48 dB down.

#### Residual Video Phase and the Window Edges

The dechirp formula has two features the simple picture ignores.

The first is the term `iπkτ²`, the *residual video phase* (RVP). Each beat tone carries a phase that depends on the square of its delay. A range profile that keeps only magnitudes does not see it. Coherent processing does: in SAR or in Doppler processing the phase of each range bin is followed from pulse to pulse, and a range-dependent phase error that changes as the target's range changes corrupts it. Since the beat frequency is `f = −kτ`, the RVP is `πkτ² = πf²/k`, a known function of frequency, and it can be removed after the FFT by multiplying each bin by `exp(−iπf²/k)`. SAR processors do this routinely (Cumming and Wong 2005).

The second is the overlap. The echo at delay `τ` overlaps the reference only for `T − τ` (for `0 < τ < T`), so its tone is shorter than `T`, and its frequency resolution coarsens to `1/(T − τ)`. Echoes near the edges of a deep window are resolved less well than those near the reference. The fix is to make the reference longer than the transmitted pulse by the window's delay spread, so that every echo lies wholly inside it.

**Example 6.24** (Residual video phase and the shortened tone). Two echoes of the worked example's chirp, at 0.6 μs and 15 μs, are dechirped with a 5 MHz ADC. The program measures the phase of each tone after removing its frequency, and the 3-dB width of each range peak from a finely zero-padded FFT:

```text
--- Example 6.24: Residual video phase and the shortened tone
  delay     RVP = pi k tau^2   (mod 2 pi)   measured phase   tone length T - tau   3-dB width
   0.6 us     0.1131 rad       +0.1131      +0.1131 rad       99.4 us              13.36 m
  15.0 us    70.6858 rad       +1.5708      +1.5708 rad       85.0 us              15.62 m
  width ratio 1.169; (T - 0.6 us)/(T - 15 us) = 1.169
```

The measured phases are `πkτ²`, reduced modulo `2π`: 0.1131 rad at 0.6 μs, and 70.69 rad, or `22.5π`, at 15 μs. A small change of delay changes the second by many radians, which is why the RVP must be removed before coherent processing. The widths follow `0.886 c/(2k(T − τ))`: 13.36 m for the near echo, 15.62 m for the far one, whose tone lasts only 85 μs. Their ratio, 1.169, is `(T − 0.6 μs)/(T − 15 μs)`.

#### Exercises

**Exercise 6.22.** Stretch processing with `k = 5 × 10¹¹ Hz/s` covers a range window of 300 m, with the reference timed to the window's near edge. What beat bandwidth must the ADC handle?

<details><summary>Answer</summary>

`B_beat = k · 2ΔR/c = 5 × 10¹¹ × 600/c = 1.0007 MHz`. The program dechirps an echo from 300 m and measures exactly this frequency. With the reference at the near edge every beat is negative (0 to −1.0007 MHz), so a complex ADC at about 1 MHz needs an anti-aliasing filter centred on −0.5 MHz or a 0.5 MHz oscillator offset; behind a symmetric low-pass it must sample at 2 MHz. A matched filter for this 10 MHz chirp would need ten times the sample rate.

</details>

**Exercise 6.23.** In Example 6.23, what is the residual video phase of an echo at the window's edge, 75 m from the reference? At 7.5 m? Must it be corrected?

<details><summary>Answer</summary>

`τ = 2 × 75/c = 0.5 μs` and `πkτ² = 7.8649 rad = 450.6°`. At 7.5 m it is `4.51°`, a hundred times smaller since it grows as the square of the offset. Across the window the RVP varies by more than a full turn, so for coherent processing (Doppler or SAR) it must be removed, by multiplying each range bin by `exp(−iπf²/k)`. For a magnitude-only range profile it does no harm.

</details>

**Exercise 6.24.** An FMCW radar transmits a chirp continuously and mixes the echo with the transmitted signal. Explain how this is stretch processing, and what plays the role of the range window.

<details><summary>Answer</summary>

The transmitted signal *is* the reference chirp, so the mixer output is the dechirped beat, a tone at `−kτ` in this chapter's order `rx·tx*` (at `+kτ` in the `tx·rx*` order of [§12.1.1](12-fmcw-sar.md#1211-the-dechirped-signal)), whose frequency is proportional to range: exactly stretch processing with the reference timed to zero range. The window is set by the ADC: beats up to its bandwidth `B_ADC` correspond to ranges up to `c B_ADC/(2k)`, and the anti-aliasing filter before the ADC rejects echoes from farther away. [Chapter 12](12-fmcw-sar.md) develops this radar.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of Modern Radar: Basic Principles*, SciTech, 2010.
- N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004.
- C. E. Cook and M. Bernfeld, *Radar Signals: An Introduction to Theory and Application*, Academic Press, 1967.
- J. R. Klauder, A. C. Price, S. Darlington and W. J. Albersheim, *The theory and design of chirp radars*, Bell System Technical Journal, 1960.
- W. J. Caputi, *Stretch: a time-transformation technique*, IEEE Transactions on Aerospace and Electronic Systems, 1971.
- T. T. Taylor, *Design of line-source antennas for narrow beamwidth and low side lobes*, IRE Transactions on Antennas and Propagation, 1955.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proceedings of the IEEE, 1978.
- I. G. Cumming and F. H. Wong, *Digital Processing of Synthetic Aperture Radar Data: Algorithms and Implementation*, Artech House, 2005.
