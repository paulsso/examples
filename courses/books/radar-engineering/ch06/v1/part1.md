# Chapter 6 — Pulse Compression with Linear FM

A radar designer wants two things from a pulse that seem to pull in opposite directions. Detection needs energy, and a transmitter whose peak power is limited can only deliver more energy by transmitting for longer. Resolution needs a short pulse: two aircraft 150 m apart in range are separated only if the echo of one has ended before the echo of the other begins, which for an unmodulated pulse means a pulse shorter than 1 μs. Chapter 5 showed the way out. The matched filter's output signal-to-noise ratio depends on the pulse only through its energy, and its output is the pulse's autocorrelation, whose width is set by the *bandwidth* rather than by the duration. A pulse that is long *and* wideband gets both. Pulse compression is the art of building such a pulse and of squeezing its echo back into a short spike.

The linear-FM pulse, or *chirp*, is the oldest and still the most widely used way to do it. Its frequency sweeps steadily across a band `B` during a long pulse of duration `T`. A bird that sings a rising whistle over a second makes the same kind of signal, and the matched filter is a device that slows down the start of the song and speeds up the end until every note arrives at the same instant: the long whistle is squeezed into a click. The click is `1/B` wide, `BT` times narrower than the song, and it carries the whole energy of the song. In a modern radar that ratio is commonly in the hundreds or thousands.

After this chapter you will be able to write down a chirp and read its frequency from its phase; derive its nearly flat spectrum by stationary phase; compress it with the course function `pulse_compress` and predict the width, sidelobes and compression ratio of the result from the exact zero-Doppler cut; explain why the compressed pulse detects as well as a short pulse of the same energy; trade sidelobes against signal-to-noise ratio (SNR) and resolution with a taper; predict where a Doppler-shifted echo lands; and replace a gigahertz analogue-to-digital converter (ADC) by a slow one with stretch processing. The examples run on the course module `radar.py` through the chapter's program `book/examples/ch06.py`, and the notebook `notebooks/ch06-pulse-compression.ipynb` draws the chirp, its spectrum and every compressed pulse of this chapter.

The chapter sits between the matched filter of Chapter 5, whose bound it attains, and the ambiguity function of Chapter 7, which generalizes its zero-Doppler cut to a whole surface of delay and Doppler. The range–Doppler coupling of [§6.4.1](#641-rangedoppler-coupling) is the first glimpse of that surface. Stretch processing in [§6.4.3](#643-stretch-processing) is the idea behind the FMCW radar of Chapter 12.

## 6.1 The Linear-FM Pulse

This sub chapter states the problem that pulse compression solves, builds the chirp and examines it in time and in frequency. Each property found here has a consequence later: the straight-line frequency sweep of [§6.1.2](#612-the-chirp-in-time) is what makes the compressed pulse narrow, and the flat spectrum of [§6.1.3](#613-the-chirps-spectrum) is what makes its shape a sinc.

### 6.1.1 Why Compress a Pulse

The radar equation and the resolution formula of Chapter 1 both involve the pulse length `τ`, in opposite directions. This section puts numbers to the conflict and shows, with Chapter 5's result, that the conflict is only apparent.

#### Energy and Resolution Pull Apart

Chapter 1 wrote the single-pulse SNR of a radar as

    SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L),

with peak transmit power `P_t`, antenna gain `G`, wavelength `λ`, radar cross section `σ`, range `R`, Boltzmann's constant `k`, reference temperature `T₀ = 290 K`, receiver noise bandwidth `B`, noise figure `F` and losses `L`. For a filter matched to an unmodulated pulse of length `τ`, the noise bandwidth is `B ≈ 1/τ`, so the numerator and denominator combine into `P_t τ = E`, the pulse energy in joules. The SNR here is the *peak* signal power at the matched-filter output over the *average* noise power, for a *single* pulse before any integration of several pulses. Every SNR in this chapter is of that kind unless stated otherwise.

The pulse length also fixes the range resolution. Two point targets at ranges `R` and `R + ΔR` return echoes delayed by `2R/c` and `2(R + ΔR)/c`. Their unmodulated echoes overlap unless the extra delay `2ΔR/c` exceeds `τ`, so the resolution is

    ΔR = cτ/2.

A 1 μs pulse resolves 150 m. A 100 μs pulse resolves 15 km, which is useless for telling two aircraft apart.

Think of shouting into a canyon and timing the echo. A long shout carries far and comes back loud, but two cliffs at slightly different distances return two long shouts that run into each other. A short clap separates the cliffs but may be too faint to hear from the far one. A radar transmitter is like a voice with a fixed loudness. Solid-state power amplifiers, in particular, deliver a peak power of kilowatts, not megawatts, so energy can only come from duration.

**Example 6.1** (The energy–resolution dilemma). An S-band surveillance radar at 3 GHz has a 33 dBi antenna, a 3 dB noise figure and 4 dB of losses. It must see a 1 m² target at 100 km with the 13.2 dB that Chapter 4 found necessary for a 90 % probability of detection at a false-alarm probability of 10⁻⁶. The program evaluates `radar_equation_snr` with the matched noise bandwidth `1/τ`, checks it against the radar equation written out by hand, and solves for the peak power:

@@OUT 6.1@@

A 1 μs pulse needs 2.09 MW of peak power; a 100 μs pulse needs only 20.9 kW. Both deliver the same 2.09 J, which is what the radar equation really asks for. The long pulse fits a solid-state transmitter, but its resolution is 15 km. The last line is the promise of this chapter: modulate the 100 μs pulse so that it sweeps 1 MHz, and the resolution returns to 150 m with the energy unchanged.

#### Bandwidth Sets Resolution

Chapter 5 showed that the matched filter's output for a noise-free echo is the autocorrelation of the pulse, `R_s(τ) = ∫ s(t) s*(t − τ) dt`, and that the Fourier transform of the autocorrelation is the energy spectrum `|S(f)|²`. A function and its Fourier transform cannot both be narrow: if `|S(f)|²` occupies a band `B`, then `R_s` has a peak about `1/B` wide. The range resolution is therefore

    ΔR = c/(2B),

and the duration of the pulse has nothing to do with it, except that an unmodulated pulse happens to have `B ≈ 1/τ`. This is why `cτ/2` in Chapter 1 *looked* like a statement about pulse length. It was really a statement about bandwidth.

The two ideas fit together as follows. Energy is a property of the pulse's magnitude, `∫|s|² dt`. Bandwidth is a property of how fast the pulse changes. A long pulse of constant amplitude whose *phase* changes rapidly has both: plenty of energy from its length, and plenty of bandwidth from its phase. All pulse-compression waveforms are of this kind. The chirp varies its phase smoothly. The phase codes of Chapter 7 change it in jumps.

**Example 6.2** (Same length, different bandwidth). Two pulses of the same 100 μs length go through their matched filters. The first is unmodulated, with a bandwidth of about 10 kHz. The second sweeps 10 MHz. The unmodulated pulse's autocorrelation is a triangle of half-width `T`, whose 3-dB width is `2(1 − 1/√2)T`, and the program measures it by linear interpolation, which is exact for a triangle. The chirp's width is measured by `compressed_pulse_metrics`, which section 6.2.1 describes:

@@OUT 6.2@@

The two pulses have the same energy, so their matched filters reach the same peak SNR. Their peaks differ in width by a factor of 661, the ratio `0.5858 BT/0.8859` with `BT = 1000`. In range, the unmodulated pulse smears a point target over 8.8 km at the 3-dB level; the chirp confines it to 13 m. Nothing but the phase of the pulse changed.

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

The relationship runs both ways. Phase is the integral of frequency, so a frequency that rises linearly gives a phase that grows quadratically. The python-audio course, Chapter 6, makes the same point for synthesizers: a glide written naively as `sin(2πf(t)t)` ends at the wrong pitch, because its instantaneous frequency is `f + t f′`, not `f`. The chirp's factor `π` rather than `2π` in `πkt²` is the same correction: differentiating `πkt²` gives `2πkt`, so the frequency is `kt`, not `2kt`.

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

The measured frequency is `kt` at every midpoint, to a few microhertz. The extremes are ±4.9975 MHz rather than ±5 MHz only because the first and last midpoints lie half a sample inside the pulse, at ±49.975 μs. The slope of a fitted line is `k` to eight digits. The largest phase step between samples is a quarter of π, at the band edges.

#### Sampling a Chirp

A complex sample stream at rate `f_s` represents frequencies from `−f_s/2` to `+f_s/2` without ambiguity. Any frequency outside that interval is *aliased*: it is indistinguishable from the frequency `f ± f_s` that falls inside. The chirp occupies `−B/2 … +B/2`, so complex sampling needs `f_s ≥ B`. Real sampling of a real signal at the same band needs twice that rate, which is one reason radar receivers work at complex baseband. The same rule in the phase picture: the phase step between samples, `2πf/f_s`, must stay below π in magnitude, because a step of `π + ε` is indistinguishable from a step of `−π + ε`.

The aliased chirp is not merely noisy. Its frequency jumps by `f_s` where it crosses `±f_s/2`, so its instantaneous frequency has a sawtooth where a straight line should be. The samples no longer describe the pulse that was transmitted, and a matched filter built from them is matched to the wrong waveform. Sampling a chirp is like filming a wagon wheel that speeds up. As long as the wheel turns less than half a spoke per frame, the film shows it correctly; beyond that, the wheel seems to slow down and turn backwards.

**Example 6.4** (Sampling a chirp too slowly). The program samples the same chirp at 40, 12 and 8 MHz and compares the measured instantaneous frequency with `kt`:

@@OUT 6.4@@

At 40 and 12 MHz the measurement is the true sweep. At 8 MHz, 0.8 complex samples per `1/B`, the frequencies beyond ±4 MHz fold back by 8 MHz: the sweep starts at +3.0125 MHz instead of −4.9875 MHz, and 19.8 % of it is aliased. The fraction is `1 − 4/4.9875`, the part of the sweep that lies beyond `f_s/2`. The program checks that every measured frequency equals the true one folded by a multiple of `f_s`. The worked example's 40 MHz is a comfortable four times the minimum; it buys an accurate picture of the compressed pulse, not a better SNR.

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

There is a second way to see the same number. The sweep passes through a strip of frequencies `df` in a time `df/k`, so the energy deposited per unit bandwidth is `1/k`, the time spent per hertz. A frequency visited for a long time gets a large spectral density; a frequency swept through quickly gets a small one. A check by Parseval's theorem: `∫|S|² df ≈ (T/B) × B = T`, which is the energy `∫|s|² dt = T` of a unit-amplitude pulse of length `T`.

The same argument gives Carson's rule for FM synthesis in the python-audio course, Chapter 13: a tone whose frequency swings over a range puts its power in that range, because that is where it spends its time.

**Example 6.5** (A flat spectrum by stationary phase). The program takes a zero-padded FFT of the worked example's chirp, scales it by the sample interval so that it approximates the continuous transform, and compares `|S(f)|²` with `T/B`:

@@OUT 6.5@@

Across the central 80 % of the band the spectrum averages `T/B` to 0.08 %. The total energy is exactly `T`, as Parseval demands of the sampled pulse, and 99.28 % of it lies inside `±B/2`. The remaining 0.72 % sits in tails just outside the band, which the next topic explains.

#### Fresnel Ripples at Modest BT

The stationary-phase result treats the pulse as if it extended forever on both sides of `t*`. The pulse has ends. A frequency near the band edge is visited near the start or end of the pulse, where half of its stationary-phase region is missing. The exact spectrum follows by completing the square, `πkt² − 2πft = πk(t − f/k)² − πf²/k`, and substituting `x = √(2k)(t − f/k)`:

    |S(f)|² = (1/2k) |[C(x) + i S(x)]_{x₁}^{x₂}|²,
    x₁ = √(2k)(−T/2 − f/k),   x₂ = √(2k)(T/2 − f/k),

where `C` and `S` are the Fresnel integrals `C(x) = ∫₀^x cos(πu²/2) du` and `S(x) = ∫₀^x sin(πu²/2) du`. These are the integrals of optics' diffraction at a straight edge, and the spectrum shows the same ripples: the bright and dark fringes near the shadow of an edge. At the band centre, `x₂ = −x₁ = √(BT/2)`. With `BT = 1000` that is 22, far out on the Fresnel spiral where `C` and `S` have converged to ½; at `BT = 20` it is only 3.2, and the ripples are large.

The ripples are a property of the pulse, not of the computation. They matter in two ways. They put a few per cent of the energy outside `±B/2`, and they make the compressed pulse's sidelobes depart from the sinc's at small `BT`. Both effects fade as `BT` grows, because the edge region where the stationary-phase argument fails is a fixed width of about `√k` in frequency, a fraction `1/√(BT)` of the band.

**Example 6.6** (Fresnel ripples). For chirps of `B = 10 MHz` with `BT = 20`, 100 and 1000, the program computes the spectrum by FFT and from the Fresnel integrals (`scipy.special.fresnel`), and reports the extreme ripple over the central 80 % of the band and the fraction of energy inside the band:

@@OUT 6.6@@

The two methods agree to a few hundredths of a decibel; the small residual is the sampled pulse's aliased spectral tail. The ripple shrinks from about ±1.6 dB at `BT = 20` to ±0.45 dB at `BT = 1000`. The energy outside the band falls from 5.3 % to 0.7 %. A chirp with `BT` below about 20 is hardly a chirp: its spectrum is far from flat, and the stationary-phase picture becomes only a rough guide.

#### Exercises

**Exercise 6.5.** Use the stationary-phase spectrum to find the energy of the chirp by Parseval's theorem, and compare it with `∫|s|² dt`.

<details><summary>Answer</summary>

`∫|S|² df ≈ ∫_{−B/2}^{B/2} (1/k) df = B/k = T`. The time integral of `|s|² = 1` over the pulse is also `T`. Example 6.5 finds `100.000000 μs` from the FFT.

</details>

**Exercise 6.6.** What fraction of the energy of a `BT = 20` chirp falls outside `±B/2`? Why does it matter for the sample rate?

<details><summary>Answer</summary>

Example 6.6 gives 94.7 % inside, so 5.3 % outside. This energy lies just beyond the band edges and decays only slowly, as the spectrum of a pulse with sharp ends must. A complex sample rate of exactly `B` would alias it back into the band. Sampling at a modest margin above `B` (the course uses `4B`) keeps the aliased fraction negligible.

</details>
