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

**Example 6.1** (The energy–resolution dilemma). An S-band surveillance radar at 3 GHz has a 33 dBi antenna, a 3 dB noise figure and 4 dB of losses. It must see a 1 m² target at 100 km with the 13.2 dB that [§4.3.3](04-noise-detection.md#433-the-required-snr) found necessary for a 90 % probability of detection at a false-alarm probability of 10⁻⁶. The program evaluates `radar_equation_snr` with the matched noise bandwidth `1/τ`, checks it against the radar equation written out by hand, and solves for the peak power:

@@OUT 6.1@@

A 1 μs pulse needs 2.09 MW of peak power, a 100 μs pulse only 20.9 kW. Both deliver the 2.09 J that the radar equation really asks for. The long pulse fits a solid-state transmitter but resolves only 15 km. The last line is the chapter's promise: sweep the 100 μs pulse over 1 MHz and the resolution returns to 150 m with the energy unchanged.

#### Bandwidth Sets Resolution

[§5.2.1](05-matched-filter.md#521-the-output-is-the-autocorrelation) showed that the matched filter's output for a noise-free echo is the autocorrelation of the pulse, `R_s(τ) = ∫ s(t) s*(t − τ) dt`, and that the Fourier transform of the autocorrelation is the energy spectrum `|S(f)|²`. A function and its Fourier transform cannot both be narrow: if `|S(f)|²` occupies a band `B`, then `R_s` has a peak about `1/B` wide. The range resolution is therefore

    ΔR = c/(2B),

and the duration of the pulse has nothing to do with it, except that an unmodulated pulse happens to have `B ≈ 1/τ`. This is why `cτ/2` in [§1.2.1](01-radar-equation.md#121-resolving-two-targets) *looked* like a statement about pulse length. It was really a statement about bandwidth.

Energy is a property of the pulse's magnitude, `∫|s|² dt`; bandwidth is a property of how fast the pulse changes. A long constant-amplitude pulse whose *phase* changes rapidly has both. All pulse-compression waveforms are of this kind: the chirp varies its phase smoothly, the phase codes of [§7.3.1](07-ambiguity-function.md#731-binary-phase-codes-and-the-barker-family) in jumps.

**Example 6.2** (Same length, different bandwidth). Two pulses of the same 100 μs length go through their matched filters. The first is unmodulated, with a bandwidth of about 10 kHz. The second sweeps 10 MHz. The unmodulated pulse's autocorrelation is a triangle of half-width `T`, whose 3-dB width is `2(1 − 1/√2)T`, and the program measures it by linear interpolation, which is exact for a triangle. The chirp's width is measured by `compressed_pulse_metrics`, which [§6.2.1](#621-the-compressed-pulse) describes:

@@OUT 6.2@@

The two pulses have the same energy and so the same peak SNR, but their peaks differ in width by a factor of 661, `0.5858 BT/0.8859` with `BT = 1000`: 8.8 km against 13 m in range. Only the phase changed.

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

A complex baseband signal `s(t)` stands for the real radio-frequency signal `Re{s(t) e^{i2πf_c t}}` on a carrier `f_c`. This book, like `radar.py`, uses the carrier `e^{+i2πf_c t}`. With this sign, a closing target, whose Doppler shift `f_D = 2v_r/λ` is positive (`v_r > 0` for a target approaching the radar), multiplies the echo by `e^{+i2πf_D t}`. A positive baseband frequency is a frequency above the carrier.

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

@@OUT 6.3@@

The measured frequency is `kt` at every midpoint, to microhertz. The extremes are ±4.9975 MHz, not ±5 MHz, because the outermost midpoints lie half a sample inside the pulse. The largest phase step between samples is a quarter of π, at the band edges.

#### Sampling a Chirp

Complex samples at rate `f_s` represent frequencies from `−f_s/2` to `+f_s/2` unambiguously. A frequency outside is *aliased*, indistinguishable from `f ± f_s` inside. The chirp occupies `−B/2 … +B/2`, so complex sampling needs `f_s ≥ B`; real sampling would need twice that, one reason radar receivers work at complex baseband. In the phase picture, the step `2πf/f_s` between samples must stay below π, since `π + ε` looks like `−π + ε`.

An aliased chirp's frequency jumps by `f_s` where it crosses `±f_s/2`: a sawtooth where a straight line should be. The samples no longer describe the transmitted pulse. It is a film of a wagon wheel that speeds up: below half a spoke per frame the film is right; beyond, the wheel seems to slow and turn backwards.

**Example 6.4** (Sampling a chirp too slowly). The program samples the same chirp at 40, 12 and 8 MHz and compares the measured instantaneous frequency with `kt`:

@@OUT 6.4@@

At 40 and 12 MHz the measurement is the true sweep. At 8 MHz the frequencies beyond ±4 MHz fold back by 8 MHz: the sweep starts at +3.0125 MHz instead of −4.9875 MHz, and 19.8 % of it, `1 − 4/4.9875`, is aliased. The worked example's 40 MHz is four times the minimum; it buys an accurate picture of the compressed pulse, not a better SNR.

#### Exercises

**Exercise 6.3.** Show that `s(t) = exp(−iπkt²)` is a down-chirp, and that it is the complex conjugate of the up-chirp. What is its matched filter?

<details><summary>Answer</summary>

The phase is `−πkt²`, so `f_i = −kt`, falling from `+B/2` to `−B/2`. It equals `s*(t)` for the up-chirp `s`. The matched filter for any pulse `p` correlates with `p` itself; for the down-chirp it correlates with `s*`, which is what Example 6.21 does with `np.conj(s)`.

</details>

**Exercise 6.4.** Give the largest phase step between samples of a chirp sampled at `f_s = 4B` and at `f_s = B`.

<details><summary>Answer</summary>

At the band edge `f = B/2`, the step is `2π(B/2)/f_s = πB/f_s`: π/4 = 0.7854 rad at `f_s = 4B` and π = 3.1416 rad at `f_s = B`, the limit itself. Example 6.3 measures `0.2499π`; the edge midpoint lies half a sample inside the band edge, a factor `1 − 1/N` with `N = 4000`.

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

@@OUT 6.5@@

Across the central 80 % of the band the spectrum averages `T/B` to 0.08 %. The total energy is exactly `T`, and 99.28 % of it lies inside `±B/2`; the next topic explains the rest.

#### Fresnel Ripples at Modest BT

Stationary phase treats the pulse as extending forever on both sides of `t*`. A frequency near the band edge is visited near an end of the pulse, where half of its stationary-phase region is missing. The exact spectrum follows by completing the square, `πkt² − 2πft = πk(t − f/k)² − πf²/k`, and substituting `x = √(2k)(t − f/k)`:

    |S(f)|² = (1/2k) |[C(x) + i S(x)]_{x₁}^{x₂}|²,
    x₁ = √(2k)(−T/2 − f/k),   x₂ = √(2k)(T/2 − f/k),

where `C` and `S` are the Fresnel integrals `C(x) = ∫₀^x cos(πu²/2) du` and `S(x) = ∫₀^x sin(πu²/2) du`. They describe optical diffraction at a straight edge, and the spectrum shows the same fringes. At the band centre, `x₂ = −x₁ = √(BT/2)`. With `BT = 1000` that is 22, far out on the Fresnel spiral where `C` and `S` have converged to ½; at `BT = 20` it is only 3.2, and the ripples are large.

The ripples put a few per cent of the energy outside `±B/2` and make the sidelobes depart from the sinc's at small `BT`. Both effects fade as `BT` grows, because the edge region where stationary phase fails is about `√k` wide in frequency, a fraction `1/√(BT)` of the band.

**Example 6.6** (Fresnel ripples). For chirps of `B = 10 MHz` with `BT = 20`, 100 and 1000, the program computes the spectrum by FFT and from the Fresnel integrals (`scipy.special.fresnel`), and reports the extreme ripple over the central 80 % of the band and the fraction of energy inside the band:

@@OUT 6.6@@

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
