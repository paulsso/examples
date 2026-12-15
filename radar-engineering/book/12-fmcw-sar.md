# Chapter 12 — FMCW Radar and Synthetic Aperture Radar

The last chapter is about two radars that turn time into frequency. The first sits behind the bumper of a car: a 77 GHz frequency-modulated continuous-wave (FMCW) sensor that measures the distance to the car ahead to a few centimetres, and its speed to a quarter of a metre per second, with a receiver that samples at only 10 MHz. The second, a synthetic aperture radar (SAR) on an aircraft or a satellite, maps the ground with metre resolution from hundreds of kilometres away with an antenna a few metres long. Neither asks for new physics. Each reuses ideas the book has built: the linear-FM chirp and its compression ([Chapter 6](06-pulse-compression.md)), the matched filter ([Chapter 5](05-matched-filter.md)), and the slow-time Fourier transform that turns pulse-to-pulse phase into Doppler ([Chapter 8](08-doppler-processing.md)).

The common thread is one trick. In the FMCW radar a target's delay becomes a beat frequency, because the transmitter's frequency keeps rising while the echo is in flight, and the receiver only has to digitize that beat. In SAR a target's position along the flight path becomes a Doppler frequency, because the range changes as the platform flies past; the echo history of one point is itself a chirp, and compressing it gives a resolution a real antenna would need to be hundreds of metres long to match. In both, a geometric quantity is mapped onto a frequency, a Fourier transform reads it back, and the resolution is the reciprocal of the bandwidth swept.

After this chapter you will be able to derive the FMCW beat signal and its range resolution `c/(2B)`, design a chirp sequence, and explain range–Doppler coupling and range migration. You will be able to derive the SAR azimuth resolution `D/2` in two ways, explain why it depends on neither range nor wavelength, find the limits the pulse repetition frequency puts on the antenna, and form a SAR image with the range–Doppler algorithm. Every number comes from the course module `radar.py` and is checked by `book/examples/ch12.py`; the plots are in `notebooks/ch12-fmcw-sar.ipynb`.

Two sign conventions matter, so they are fixed here. The *range rate* `ṙ = dR/dt` is positive for a receding target; it is what the module's `fmcw_*` functions call `rates`; the worked example's 12.3 m target, which approaches at 4.5 m/s, has `ṙ = −4.5 m/s` (Example 12.11). The *Doppler shift* keeps the book's convention of [Chapter 8](08-doppler-processing.md), `f_D = 2v_r/λ`, positive for a closing target with closing speed `v_r = −ṙ`. The FMCW beat is formed as `tx·rx*`, the transmitted signal times the conjugate of the received one. That is the complex conjugate of [Chapter 8](08-doppler-processing.md)'s baseband echo, so in the FMCW beat a closing target sits at *negative* slow-time frequency. The SAR echoes keep [Chapter 8](08-doppler-processing.md)'s form `exp(−i4πR/λ)`, in which a closing target has positive Doppler. [§12.1.1](#1211-the-dechirped-signal), [§12.2.1](#1221-the-second-fft) and [§12.3.2](#1232-azimuth-compression) derive each case.

## 12.1 FMCW: Range Becomes Frequency

A pulsed radar measures range with a stopwatch, as in [§1.1.1](01-radar-equation.md#111-timing-an-echo). An FMCW radar never stops transmitting, so there is no moment to start one. Instead it transmits a tone whose frequency rises steadily, a *chirp*, and compares the echo's frequency with the one it is transmitting now. The difference is proportional to the delay. This sub chapter derives that beat, turns it into a range profile, and explains why the receiver can sample hundreds of times slower than the swept bandwidth.

### 12.1.1 The Dechirped Signal

The receiver multiplies the echo by a copy of what it is transmitting. Everything downstream of this *dechirping* is a Fourier transform.

#### Continuous Waves and Linear FM

A continuous-wave (CW) radar transmits all the time, so its transmitter and receiver run at once. That rules out high peak powers, but a car needs to see 200 m, not 200 km, and milliwatts are enough; there is also no blind zone near the antenna. A pure tone measures speed through the Doppler shift, as a police speed gun does, but not range: one cycle of a sine wave looks like every other, and the echo carries no mark of when it left.

Linear frequency modulation provides that mark. The transmitter sweeps its frequency linearly,

    f(t) = f_c + k t,     0 ≤ t ≤ T,     k = B/T,

from `f_c` up to `f_c + B` over the *chirp time* `T`. The constant `k` is the *chirp slope* in Hz/s. The phase is the integral of the frequency (the python-audio course, Chapter 6, makes the same point for synthesizers), so the transmitted signal is

    s_tx(t) = exp(i2π(f_c t + k t²/2)).

Every instant of the sweep now has its own frequency, like the marks on a ruler. An echo that left at time `t − τ` arrives with the frequency `f_c + k(t − τ)`, lower than the one being transmitted by `kτ`. [Chapter 6](06-pulse-compression.md) used this waveform as a short pulse compressed by a matched filter; the FMCW radar uses it as a continuous ruler.

**Example 12.1** (A 77 GHz automotive chirp). The worked example's radar sweeps `B = 4 GHz` in `T = 51.2 μs`, starting at `f_c = 77 GHz`, so it covers the 77–81 GHz automotive band. It takes 512 complex samples per chirp and repeats the chirp every 60 μs, 128 times:

```text
--- Example 12.1: A 77 GHz automotive chirp
carrier 77 GHz: lambda = 3.8934 mm; sweep 77 -> 81 GHz in T = 51.2 us
chirp slope k = B/T = 78.1250 MHz/us; 512 complex samples per chirp -> fs = 10.0 MHz
chirp period T_r = 60 us (sweep occupies 85.3 %), 128 chirps, frame 7.68 ms
```

The slope is 78 MHz per microsecond: the frequency changes by 2.6 MHz during the 33 ns round trip to a target at 5 m. The 8.8 μs gap between chirps lets the synthesizer return to the start frequency.

#### Mixing and the Beat Tone

The receiver multiplies the transmitted signal by the conjugate of the echo. With the echo `s_rx(t) = s_tx(t − τ)`, delayed by `τ = 2R/c` (the round trip of [Chapter 1](01-radar-equation.md)), the product has the phase

    φ(t) = 2π[f_c t + kt²/2] − 2π[f_c(t − τ) + k(t − τ)²/2].

Expand the square, `(t − τ)² = t² − 2tτ + τ²`. The terms `f_c t` and `kt²/2` cancel, and what remains is

    φ(t) = 2π(f_c τ + kτ t − kτ²/2).

This is the phase that `radar.fmcw_chirp_sequence` computes (its docstring says "phase of tx·rx*"). The only term that grows with `t` is `2πkτt`, so the product is a pure tone, the *beat*, at the frequency

    f_b = kτ = 2RB/(cT).

That is FMCW in one line: range is proportional to a frequency, with the constant `2k/c`. In practice the multiplication happens in an analogue mixer before the analogue-to-digital converter (ADC), which therefore only ever sees the beat.

Imagine singing a note that slides steadily upward and listening to its echo from a canyon wall. The echo is always a little behind, so it is always a little flat compared with what you sing now, and the interval is larger for a farther wall. A musician could read the distance off the interval without a clock.

The order of the product sets the sign. With `tx·rx*` the beat `kτ` is positive; the usual baseband order `rx·tx*` gives `−kτ`. Either is correct, as long as the range axis is labelled to match. The stretch processor of [§6.4.3](06-pulse-compression.md#643-stretch-processing) uses the second form, `stretch_beat_signal` multiplying the echo by the conjugate reference, and its `stretch_range_profile` maps the frequency back with `R = −cf/(2k)`; the two receivers produce complex-conjugate beats of the same target.

**Example 12.2** (The beat of a target at 5 m). The program computes the beat frequency with `radar.fmcw_beat_frequency` and measures it from the simulated signal, as the average phase advance between neighbouring samples times `fs/2π`:

```text
--- Example 12.2: The beat of a target at 5 m
delay tau = 2R/c = 33.3564 ns; f_b = k tau = 2RB/(cT) = 2.605969 MHz
phase slope of the simulated beat signal: 2.605969 MHz
cycles of beat in one chirp f_b T = 133.426  (the range FFT bin of the target)
```

The measured and the predicted frequency agree to all printed digits. The beat completes 133.4 cycles during the chirp, so its Fourier transform peaks between bins 133 and 134.

#### The Three Phase Terms

The beat phase `2π(f_c τ + kτt − kτ²/2)` has three terms, and each has a role.

- `f_c τ` is the *carrier phase*, the number of carrier cycles in the round trip. It is constant during a chirp, so it does not affect the beat frequency, but it turns once around when the range changes by half a wavelength, 1.9 mm. [§12.2](#122-chirp-sequences-velocity-from-phase) uses its chirp-to-chirp change to measure speed.
- `kτt` is the beat itself, which carries range.
- `kτ²/2` is the *residual video phase*, constant during the chirp and tiny at short range.

**Example 12.3** (The three phase terms at 5 m). The program prints each term in cycles and checks the simulated phase at the start of the chirp and its growth over the chirp:

```text
--- Example 12.3: The three phase terms at 5 m
f_c tau      =   2568.444 cycles  (constant over the chirp, changes from chirp to chirp if R moves)
k tau T      =    133.426 cycles  (accumulated over the chirp: the beat tone)
k tau^2 / 2  =   0.043463 cycles = 0.2731 rad  (residual video phase)
```

Only the fractional part of the carrier term is visible, and only its changes matter. The residual video phase is a quarter of a radian. For a single target it is harmless; radars that dechirp echoes from a wide span of delays remove it in processing, a step called *deskewing* (Exercise 12.3).

#### Exercises

**Exercise 12.1.** Repeat the derivation of the beat phase for the product `rx·tx*`. Show that the beat frequency becomes `−kτ`, and that the carrier term becomes `−f_c τ`.

<details><summary>Answer</summary>

The product `rx·tx*` is the complex conjugate of `tx·rx*`, so every phase term changes sign: `φ(t) = −2π(f_c τ + kτt − kτ²/2)`. The instantaneous frequency `φ′/2π = −kτ` is negative. A range axis built for this form maps negative frequencies to positive ranges, `R = −c f/(2k)`, which is what [Chapter 6](06-pulse-compression.md)'s `stretch_range_profile` does.

</details>

**Exercise 12.2.** Find the beat frequency of a target at 12.3 m and at 100 m for the chirp of Example 12.1. What goes wrong at 100 m?

<details><summary>Answer</summary>

`f_b = 2Rk/c`. At 12.3 m it is 6.4107 MHz. At 100 m it is 52.119 MHz, more than five times the 10 MHz complex sample rate. The beat aliases and the target appears at a false range ([§12.1.3](#1213-stretch-processing-and-the-cheap-adc)). In practice an anti-aliasing filter in front of the ADC removes such a tone, so the far target is simply not seen.

</details>

**Exercise 12.3.** The residual video phase is constant during a chirp. Why does it nevertheless matter for an imaging radar that dechirps echoes from many ranges at once?

<details><summary>Answer</summary>

It depends on the delay, so after the range FFT each range bin carries a different phase offset, which coherent processing over many echoes (such as SAR azimuth compression) would see as a phase error if the range changed between echoes. Since `f_b = kτ`, the offset `πkτ² = πf_b²/k` is quadratic in beat frequency, and deskewing removes it for every range at once by multiplying the beat spectrum by the opposite quadratic phase.

</details>

### 12.1.2 Range Resolution and the Range FFT

The beat of many targets is a sum of tones. A discrete Fourier transform (DFT), computed with the fast Fourier transform (FFT), separates them, and its frequency grid becomes a range grid.

#### One FFT Bin Is One Resolution Cell

An FFT of `N_s` samples taken at the rate `f_s` has bins `f_s/N_s` apart. The samples cover the chirp, `N_s = f_s T`, so the bins are `1/T` apart: frequencies closer than one over the observation time cannot be told apart (the python-audio course, Chapter 8, meets the same trade at audio rates). With `R = c f_b/(2k)`:

    ΔR = (c/2k)·(1/T) = c/(2kT) = c/(2B).

The chirp time and the sample rate have cancelled. The resolution depends only on the swept bandwidth, as for the compressed pulse of [§6.2.1](06-pulse-compression.md#621-the-compressed-pulse), and the course says so in its code: `fmcw_range_resolution(bandwidth)` returns `pulse_range_resolution(1/B)`.

Why does more bandwidth give finer resolution? Two targets 3.75 cm apart have delays 0.25 ns apart, so their beats differ by `k × 0.25 ns = 1/T`: over the chirp they drift apart by one full cycle, which is what the FFT needs to put them in different bins. A larger `B` in the same `T` makes the ramp steeper and the same delay difference a larger frequency difference.

**Example 12.4** (One FFT bin is one resolution cell).

```text
--- Example 12.4: One FFT bin is one resolution cell
FFT bin = fs/N_s = 1/T = 19.5312 kHz
range per bin = c fs/(2 k N_s) = 3.7474 cm;  c/(2B) = 3.7474 cm
fmcw_range_resolution(4e9) = 0.03747406 m
```

The 5 m target of Example 12.2 sits at bin 133.4, which is 5 m divided by 3.75 cm.

#### Resolving Two Targets

The FFT of a tone observed for a time `T` is a *sinc* pattern, `sin(πx)/(πx)` with `x` in bins: a main lobe with nulls one bin either side and slowly decaying sidelobes. Its −3 dB width is 0.886 bins. Two equal tones one bin apart sit each on the other's first null; two bins apart they are clearly separate; well under a bin apart they merge. "Resolution equals one bin" is the Rayleigh criterion of optics, applied to frequency.

**Example 12.5** (Two targets 7.5 cm and 2.5 cm apart). The program puts two equal targets near 5 m, first 7.5 cm apart, then 2.5 cm apart. It zero-pads each FFT to 4096 points (interpolating the spectrum, not adding information) and counts the peaks:

```text
--- Example 12.5: Two targets 7.5 cm and 2.5 cm apart
separation 7.5 cm = 2.00 bins: two peaks, dip between them 0.10 of the peak
separation 2.5 cm = 0.67 bins: one peak
```

At two bins the profile dips to a tenth of the peak between the targets; at two thirds of a bin there is one peak, and nothing shows that two objects are there (the notebook plots both). The exact shape of a nearly merged pair depends on the relative carrier phase `f_c τ` of the echoes, which changes completely when the range changes by a millimetre.

#### Windows and a Weaker Neighbour

The sinc's first sidelobe is only 13.26 dB below its peak, and a car's echo can be 30 dB stronger than a pedestrian's beside it. The cure is a *window*, an amplitude taper applied before the FFT. The Hann window `w[n] = 0.5 − 0.5 cos(2πn/N)` goes smoothly to zero at both ends of the chirp, trading a wider main lobe and a small loss of signal-to-noise ratio (SNR) for lower sidelobes.

**Example 12.6** (Rectangular and Hann range profiles). The program measures the profile of the single 5 m target with no window (rectangular) and with a periodic Hann window, and the SNR loss with `radar.window_snr_loss_db`:

```text
--- Example 12.6: Rectangular and Hann range profiles
window        peak sidelobe   -3 dB width        SNR loss
rectangular    -13.26 dB     0.886 bin = 3.32 cm   0.00 dB
Hann           -31.47 dB     1.441 bin = 5.40 cm   1.76 dB
```

Hann lowers the highest sidelobe by 18 dB and widens the main lobe by 63 %. The loss is `10 log₁₀ 1.5 = 1.76 dB`: the Hann window's equivalent noise bandwidth is 1.5 bins. These are the numbers of the python-audio course, Chapter 8, and the same trade as the aperture tapers of [Chapter 2](02-antennas-propagation.md) and the range tapers of [Chapter 6](06-pulse-compression.md).

#### Exercises

**Exercise 12.4.** Show that the range resolution of the FFT does not depend on the sample rate or the chirp time, only on `B`. Then explain in words why sampling faster does not improve it.

<details><summary>Answer</summary>

The bin is `1/T` in frequency, and `R = cf/(2k)` converts it to `c/(2kT) = c/(2B)`. Sampling faster over the same chirp adds bins at higher frequency, a longer range span ([§12.1.3](#1213-stretch-processing-and-the-cheap-adc)), but does not lengthen the observation, so the bins stay `1/T` apart.

</details>

**Exercise 12.5.** What is the −3 dB resolution, in centimetres, of the Hann-windowed profile?

<details><summary>Answer</summary>

1.441 bins times 3.747 cm, which is 5.40 cm. The rectangular window gives 0.886 bins, 3.32 cm.

</details>

**Exercise 12.6.** A target at 12.3 m has a neighbour 20.5 bins away whose echo is 40 dB weaker. Using the sidelobe envelopes `1/(πu)` (rectangular) and `1/(πu(u² − 1))` (Hann), with `u` the offset in bins, decide which window lets you see the neighbour.

<details><summary>Answer</summary>

At `u = 20.5` the rectangular envelope is `−36.18 dB` (the DFT gives −36.16 dB), above the −40 dB neighbour, which is buried. Hann's envelope is lower by `20 log₁₀(u² − 1) = 52.4 dB`, at −88.63 dB, so the neighbour stands 48 dB clear. The fast decay comes from Hann's smooth ends (18 dB per octave instead of 6).

</details>

### 12.1.3 Stretch Processing and the Cheap ADC

A pulsed radar compressing a 4 GHz chirp digitally would sample at 4 GHz or more. The FMCW radar samples at 10 MHz. This section explains why that is enough.

#### Sweep Bandwidth against Beat Bandwidth

A target at range `R` leaves a tone at `2RB/(cT)`, whatever the instantaneous transmit frequency. The beat bandwidth is therefore set by the span of ranges of interest, not by the sweep: a target at 19 m beats at 10 MHz, and nearer ones lower. The sweep's bandwidth still matters, through the slope `k` that turns small delay differences into measurable frequency differences.

**Example 12.7** (Sweep bandwidth against beat bandwidth).

```text
--- Example 12.7: Sweep bandwidth against beat bandwidth
swept bandwidth B = 4 GHz; ADC rate fs = 10 MHz; ratio B/fs = 400
beat frequencies for 0 ... 19.19 m: 0 ... 10.00 MHz
samples per chirp: stretch 512; Nyquist-sampled pulse of the same B and T 204800
```

A direct sampler would need 204,800 complex samples per chirp; the dechirped receiver takes 512. The factor of 400, swept bandwidth over beat bandwidth, is what makes a single-chip automotive radar possible. The price is a short window of ranges.

#### The Range Window

With complex sampling at `f_s`, the FFT represents beat frequencies from 0 to `f_s` without ambiguity, because the beat of `tx·rx*` is always positive. The largest range is therefore

    R_max = f_s c T/(2B) = N_s ΔR,

the number of samples times the range resolution: the FFT has `N_s` bins, each `ΔR` wide, and that is all the range it can hold. Real (not complex) samples cover only 0 to `f_s/2`, and halve the window.

**Example 12.8** (Range span equals samples times resolution). Keeping `T = 51.2 μs` and `f_s = 10 MHz`, the program tries three sweep bandwidths:

```text
--- Example 12.8: Range span equals samples times resolution
  B (GHz)   c/(2B) (cm)   R_max = fs c T/(2B) (m)   N_s c/(2B) (m)
      4        3.747           19.187                   19.187
      2        7.495           38.373                   38.373
      1       14.990           76.747                   76.747
```

The product of window and resolution is fixed at 512 cells, like a camera sensor whose pixels can be spread over a wide or a narrow field of view. Automotive radars therefore offer modes: a wide sweep for parking, a narrower sweep or a faster ADC for the motorway.

#### Exercises

**Exercise 12.7.** What is the largest range the FMCW example can measure with complex sampling at 10 MHz? And with real sampling at the same rate?

<details><summary>Answer</summary>

The beat must stay below the sampling rate: `R_max = f_s cT/(2B) = N_s ΔR = 19.187 m`. With real samples the unambiguous band is 0 to `f_s/2`, so the window halves to 9.593 m.

</details>

**Exercise 12.8.** A long-range mode must reach 250 m with the same 51.2 μs chirp and a 20 MHz complex ADC. What is the largest sweep bandwidth, and the resulting range resolution?

<details><summary>Answer</summary>

`B = f_s cT/(2R_max) = 614.0 MHz`, so `ΔR = c/(2B) = 24.41 cm`. Check: `ΔR = R_max/N_s` with `N_s = f_s T = 1024`, and 250 m/1024 is 24.41 cm.

</details>

**Exercise 12.9.** A pulsed radar uses stretch processing with a 100 μs reference chirp over a range window 15 km deep. Explain why its ADC must be much faster than for a 1.5 km window, and why stretch is used for narrow windows only.

<details><summary>Answer</summary>

The beat frequency is `k` times the delay relative to the reference. A window `W` deep spans delays `2W/c`, so the beat band is `2kW/c`: ten times wider for the 15 km window. When `W` approaches `cT/2` (15 km for this chirp) the beat band approaches the swept bandwidth `B`, and stretch saves nothing over direct sampling. It pays off for windows short compared with `cT/2`, such as the few tens of metres an automotive radar needs.

</details>

## 12.2 Chirp Sequences: Velocity from Phase

A car also needs to know how fast each object approaches, and to separate a parked car from a moving one at the same distance. Automotive radars therefore transmit a *chirp sequence*: the same chirp, repeated every `T_r`, `N` times. The range FFT of each chirp gives a profile; a second FFT across the chirps, at each range bin, measures the slow drift of the carrier phase. This is the pulse-Doppler processing of [Chapter 8](08-doppler-processing.md) with chirps in place of pulses.

### 12.2.1 The Second FFT

Within one chirp a moving target is effectively frozen: in 51 μs a car at 30 m/s moves 1.5 mm, about a twenty-fifth of a range cell. Between chirps, however, the carrier phase `2πf_c τ` turns by a measurable amount.

#### Phase Advance from Chirp to Chirp

Let the range be `R(t) = R₀ + ṙt`. From chirp `m` to chirp `m + 1` the range grows by `ṙT_r`, the delay by `2ṙT_r/c`, and the carrier phase `2πf_c τ` by

    Δφ = 2π f_c · 2ṙT_r/c = 4π ṙ T_r/λ.

At a fixed range bin the samples across chirps therefore form a complex tone in *slow time* (the chirp index) at the frequency `Δφ/(2πT_r) = 2ṙ/λ`. A receding target (`ṙ > 0`) gives a positive frequency here, because the beat is `tx·rx*`. In the book's Doppler convention `f_D = 2v_r/λ = −2ṙ/λ`, so the FMCW slow-time tone sits at `−f_D`: the mirror image of the slow-time signal of [§8.1.2](08-doppler-processing.md#812-fast-time-and-slow-time), `slow_time_samples`, which is `exp(−i4πR/λ)` with `v` positive closing.

Picture a clock hand photographed once per chirp. A stationary target leaves the hand where it is; a moving one turns it by the same angle every snapshot. The range FFT cannot see 120 μm of motion per chirp, but the phase can: 120 μm is 3 % of a wavelength.

**Example 12.9** (Phase advance from chirp to chirp). Two chirps of a target at 5 m receding at 2 m/s:

```text
--- Example 12.9: Phase advance from chirp to chirp
range rate +2 m/s (receding), T_r = 60 us: range change per chirp 120 um
predicted 4 pi rdot T_r/lambda = 0.387312 rad = 22.191 deg
simulated advance at fast-time sample 0: 0.387299 rad (difference -1.3e-05 rad: the change of k tau^2/2)
```

The phase turns by 22° per chirp. The tiny difference is the change of the residual video phase as `τ` grows, which the program checks against the exact `2π(f_c Δτ − kΔ(τ²)/2)`.

#### Unambiguous Rate and Rate Resolution

The slow-time signal is sampled once per chirp, at the rate `1/T_r`. A complex signal sampled at `1/T_r` has an unambiguous band of width `1/T_r`, from `−1/(2T_r)` to `+1/(2T_r)`. With `2ṙ/λ` in that band,

    |ṙ| < v_max = λ/(4T_r).

At `v_max` the phase advances by exactly π per chirp, and a forward and a backward turn look the same: the strobe-lit wagon wheel of [§8.1.3](08-doppler-processing.md#813-slow-time-aliasing-and-blind-speeds). Faster targets fold back into the interval.

The second FFT over `N` chirps has bins `1/(NT_r)` apart in slow-time frequency, which is

    Δv = λ/(2NT_r)

in range rate. As with range, the resolution is the reciprocal of the observation time, now the frame time `NT_r`: two velocities can be told apart if their phases drift apart by one full turn during the frame.

**Example 12.10** (The velocity axis of the chirp sequence). The course's first versions of `fmcw_max_velocity` and `fmcw_velocity_resolution`, which use the carrier wavelength (`ch12.py` keeps them as `first_version_fmcw_max_velocity` and `first_version_fmcw_velocity_resolution`), give:

```text
--- Example 12.10: The velocity axis of the chirp sequence
v_max = lambda/(4 T_r) = +-16.2225 m/s;  dv = lambda/(2 N T_r) = 0.2535 m/s
slow-time sample rate 1/T_r = 16.6667 kHz; Doppler bin 1/(N T_r) = 130.2083 Hz
phase per chirp at v_max = 1.000000 pi rad; 128 bins x dv = 32.445 m/s = 2 v_max
```

With the 77 GHz start wavelength, which the course's first version of this axis used, the span is ±16.2 m/s; the chirp-to-chirp phase actually follows the 79 GHz sweep centre ([§12.2.2](#1222-coupling-and-migration)), so the true span is ±15.81 m/s (±57 km/h). `radar.py`'s two functions now take the bandwidth and use that centre wavelength: ±15.812 m/s and bins of 0.2471 m/s. The bins are a quarter of a metre per second. The bandwidth enters only through that wavelength: the span is set by the wavelength and the chirp period, the resolution by the wavelength and the frame time. A motorway radar that must see 70 m/s of closing speed needs a shorter chirp period (Exercise 12.11) or a way to resolve the folding.

#### The Range–Doppler Map

`radar.fmcw_range_doppler_map` performs the two FFTs: along each row (fast time, giving range), then down each column (slow time, giving range rate), with the zero rate shifted to the centre row:

```python
def fmcw_range_doppler_map(beat):
    return np.fft.fftshift(np.fft.fft(np.fft.fft(beat, axis=1), axis=0), axes=0)
```

The two FFTs commute. The result is the range–Doppler map of [§8.3.3](08-doppler-processing.md#833-reading-a-rangedoppler-map), which a CFAR detector ([Chapter 9](09-cfar-clutter.md)) scans for targets and a tracker ([Chapter 11](11-tracking.md)) follows from frame to frame.

**Example 12.11** (The range–Doppler map of two targets). The worked example simulates two targets with `fmcw_chirp_sequence`, which uses the exact delay `2(R + ṙt)/c` at every sample: one at 5 m receding at 2 m/s with amplitude 1, one at 12.3 m approaching at 4.5 m/s with amplitude 0.5. The program finds the two strongest peaks and compares them with the truth at mid-frame, with rates on Example 12.10's first-version axis:

```text
--- Example 12.11: The range-Doppler map of two targets
peak   bin (range, rate)   range (m)   rate (m/s)   truth at mid-frame
       (134,  +8)            5.022      +2.028      5.008 m, +2.0 m/s
       (328, -18)           12.291      -4.563      12.283 m, -4.5 m/s
```

Both targets land within one bin of the truth, 3.75 cm in range and 0.25 m/s in rate. The comparison is with the *mid-frame* range because the map averages over the frame, during which the first target moves 1.5 cm. In the book's Doppler convention the first target has `f_D = −1.03 kHz` and the second `+2.31 kHz`; the map is labelled in range rate to avoid the double negative.

#### Exercises

**Exercise 12.10.** In the chirp sequence above, where does a target with range rate 25 m/s appear?

<details><summary>Answer</summary>

The phase per chirp, `4πṙT_r/λ`, folds modulo 2π, so with the carrier wavelength the target appears at `25 − 2 × 16.223 = −7.445 m/s`. [§12.2.2](#1222-coupling-and-migration) refines this: the map's phase per chirp follows the centre of the sweep, 79 GHz, so on the first version's axis the fold is near `25 × 79/77 − 32.445 = −6.796 m/s`; the simulated peak is at −6.939 m/s, the rest being the tilt from 19 cm of range walk. On `radar.py`'s centre-wavelength axis the fold is `25 − 2 × 15.812 = −6.624 m/s` and the peak −6.763 m/s. Either way a fast receding car shows up as a slower approaching one; real sensors use chirp sequences of two periods, as [§8.4.1](08-doppler-processing.md#841-residues-and-the-chinese-remainder-theorem) used two PRFs.

</details>

**Exercise 12.11.** What chirp period gives `v_max = 50 m/s` at 77 GHz? If the sweep keeps 85 % of the period and 512 samples, what ADC rate is needed?

<details><summary>Answer</summary>

`T_r = λ/(4 × 50) = 19.47 μs`. A sweep of 85 % of that lasts 16.55 μs, and 512 samples in 16.55 μs need `f_s = 30.9 MHz`. The range window `N_s c/(2B)` stays 19.19 m: the faster ADC compensates for the steeper ramp.

</details>

**Exercise 12.12.** Show that the slow-time FFT bin `1/(NT_r)` corresponds to `Δv = λ/(2NT_r)`, and find `Δv` and the frame time for 256 chirps.

<details><summary>Answer</summary>

A rate `ṙ` gives the slow-time frequency `2ṙ/λ`, so a bin `1/(NT_r)` corresponds to `ṙ` steps of `λ/(2NT_r)`. With 256 chirps, `Δv = 0.1267 m/s` and the frame lasts 15.36 ms.

</details>

### 12.2.2 Coupling and Migration

"Fast time gives range, slow time gives rate" is an approximation. Each correction below is small here and has a simple formula that tells when it stops being small.

#### Range–Doppler Coupling

The beat phase includes `2πf_c τ(t)`. During a chirp `τ` grows at the rate `2ṙ/c`, so this term contributes the frequency `f_c · 2ṙ/c = 2ṙ/λ` to the beat, on top of the range term `kτ`. The FFT cannot tell the two apart. A moving target therefore appears displaced in range by

    δR = (c/2k)·(2ṙ/λ) = ṙ T f_c/B.

This *range–Doppler coupling* is a property of linear FM itself: [§7.2.2](07-ambiguity-function.md#722-the-chirps-sheared-ridge) showed that the LFM ambiguity function is a diagonal ridge along which a Doppler shift looks like a delay.

**Example 12.12** (Range–Doppler coupling). Against range bins `1/T = 19.5 kHz` wide:

```text
--- Example 12.12: Range-Doppler coupling
  rdot (m/s)   Doppler 2 rdot/lambda   in range bins 1/T   apparent range shift
     2.000         1.027 kHz           0.053             1.971 mm
     4.500         2.312 kHz           0.118             4.435 mm
    16.223         8.333 kHz           0.427            15.989 mm
```

The example's targets move by 0.05 and 0.12 of a bin, a few millimetres; a target at `v_max` by 0.43 of a bin, exactly `T/(2T_r)`. The coupling is small because the beat changes by 0.52 MHz per metre (`2k/c`) but only 0.51 kHz per m/s (`2/λ`). Radars with slow sweeps, such as radar altimeters, must correct it, for instance by alternating up- and down-chirps, whose couplings have opposite signs.

#### Range Walk inside One Chirp

The range term `kτ` also changes during the chirp. With `τ = 2(R₀ + ṙt)/c`, the phase `2πkτt` contains `2πk(2ṙ/c)t²`, a small chirp of its own. Averaged over the chirp, it raises the beat frequency by `2ṙB/c`. Combined with the coupling, the beat of a moving target is shifted by

    δf = 2ṙ/λ + 2ṙB/c = (2ṙ/c)(f_c + B).

The second term is smaller than the first by the ratio `B/f_c`, 5 % here.

**Example 12.13** (Range walk inside one chirp). The program simulates one chirp of a target at 5 m with `ṙ = v_max`, measures its mean beat frequency, and subtracts the stationary target's beat from Example 12.2:

```text
--- Example 12.13: Range walk inside one chirp
target at 5 m with rdot = v_max = 16.223 m/s: beat moves by 8765.106 Hz
Doppler 2 rdot/lambda = 8333.333 Hz, range walk in the chirp 2 rdot B/c = 432.900 Hz, sum 8766.234 Hz
```

The simulated shift matches the sum to 0.013 %. The Doppler part dominates, as predicted, and the walk adds 5 %.

#### Range Migration over the Frame

Over the frame the target moves `ṙNT_r`. If that exceeds the range resolution, its beat drifts across range bins and its energy spreads: *range migration*, the miniature version of the problem that dominates SAR in [§12.4](#124-forming-the-image-the-rangedoppler-algorithm). If the tone drifts uniformly over `d` bins, the peak averages the sinc over the drift, `(1/d)∫ sinc(x) dx` over `|x| < d/2`.

**Example 12.14** (Range migration over the frame). The program forms the two-dimensional FFT with eightfold zero-padding (so straddle between bins does not affect the peak) and compares the peak with that of a stationary target, `N_s N`:

```text
--- Example 12.14: Range migration over the frame
  rdot (m/s)   walk rdot N T_r   in bins   peak loss (sim)   model: mean of sinc over the walk
     2.0         1.536 cm        0.41       -0.26 dB           -0.20 dB
     4.5         3.456 cm        0.92       -1.03 dB           -1.01 dB
    10.0         7.680 cm        2.05       -4.82 dB           -4.81 dB
```

Within a bin of walk the loss is about a decibel; at two bins it is nearly 5 dB. The rule of thumb `|ṙ|NT_r < ΔR` means `|ṙ| < 4.88 m/s` here. Faster targets need a shorter frame, coarser bins, or a correction that shifts each chirp's profile back before the second FFT, as SAR does with range-cell-migration correction.

#### Which Wavelength?

The course's first version of `fmcw_max_velocity` used the carrier wavelength. But the carrier phase at fast time `t` is `2π(f_c + kt)τ`, so the phase advance per chirp grows across the chirp, from `4πṙT_r f_c/c` at the first sample to `4πṙT_r(f_c + B)/c` at the last. The range FFT sums the samples, and its phase follows the *centre* of the sweep, `f_c + B/2`.

**Example 12.15** (Which wavelength sets the velocity scale). For `ṙ = 2 m/s`, the program measures the chirp-to-chirp phase at the first and last sample and at the target's range bin after the range FFT:

```text
--- Example 12.15: Which wavelength sets the velocity scale
phase per chirp for rdot = 2 m/s: first sample 0.38730 rad, last sample 0.40738 rad, range-FFT bin 0.39732 rad
rate read with lambda(77 GHz): 2.0517 m/s; ratio to truth 1.02583; (f_c + B/2)/f_c = 1.02597
unambiguous rate with the centre wavelength lambda(79 GHz)/(4 T_r) = +-15.812 m/s
```

The phase grows by 5 % across the chirp, and after the range FFT a velocity axis built with the 77 GHz wavelength reads 2.6 % high, the ratio 79/77. For the example's targets that is less than a bin, which is why the first version's axis still shows them in the right place (on `radar.py`'s centre-wavelength axis Example 12.11's rates read +1.976 and −4.447 m/s), but the true unambiguous interval is ±15.81 m/s, not ±16.22 m/s. Radars with a large `B/f_c` must use the centre wavelength, as `radar.py` now does.

#### Exercises

**Exercise 12.13.** Find the Doppler shift and the apparent range offset of a target with `ṙ = 10 m/s` in the example radar. What fraction of a range bin is it?

<details><summary>Answer</summary>

`2ṙ/λ = 5.137 kHz`. The offset is `ṙTf_c/B = 9.856 mm`, which is 0.263 of a 3.75 cm bin.

</details>

**Exercise 12.14.** What is the largest range rate for which a target walks less than one range cell during the 128-chirp frame?

<details><summary>Answer</summary>

`ΔR/(NT_r) = 3.747 cm/7.68 ms = 4.879 m/s`. The −4.5 m/s target of Example 12.11 is just inside this limit; a car at 30 m/s would walk six cells.

</details>

**Exercise 12.15.** Using the centre wavelength, find the true `v_max` of the example radar, and by how much it is below the carrier-based value.

<details><summary>Answer</summary>

The centre frequency is 79 GHz, so `λ = 3.7948 mm` and `v_max = λ/(4T_r) = 15.812 m/s`, 2.53 % below 16.223 m/s. The two differ by the factor `f_c/(f_c + B/2) = 77/79`.

</details>

## 12.3 Synthetic Aperture Radar: Resolution from Motion

An imaging radar must resolve the scene in two directions. Across the flight path, in range, pulse compression does it: a 100 MHz chirp resolves 1.5 m at any distance. Along the path, in *azimuth*, the only tool so far is the beam, about `λ/D` wide ([Chapter 2](02-antennas-propagation.md)), which at 3 km smears an L-band 2 m antenna's view over 360 m. SAR removes that limit by recording the phase of every echo as the platform flies past and combining them as if the recording positions were the elements of one long array.

### 12.3.1 Real and Synthetic Apertures

This section sets up the geometry and defines the synthetic aperture.

#### Side-Looking Geometry

The platform flies in a straight line at speed `v`, its antenna looking sideways and down: a *side-looking* radar. Pulsing at the pulse repetition frequency (PRF), it illuminates a strip parallel to the track, hence *strip-map* SAR. A point on the ground has a position `x` along the track and a *slant range* `R₀`, its distance from the flight line at closest approach.

Two clocks run in the data. *Fast time* `t` runs within one pulse's receive window and measures range, in microseconds. *Slow time* `η` counts pulses: the platform is at `vη`, and a pass over a target takes seconds. The raw data are a two-dimensional array, one row per pulse and one column per range sample, which is what `sar_raw_data` returns.

**Example 12.16** (The L-band strip map). The course's simulated SAR flies at 100 m/s and transmits 100 MHz chirps of 2 μs at 1.25 GHz:

```text
--- Example 12.16: The L-band strip map
lambda = c/1.25 GHz = 0.2398 m;  v = 100 m/s, PRF = 200 Hz -> 0.50 m of track per pulse
range pulse: B = 100 MHz, 2 us, B tau = 200; sampled at 120 MHz -> 240 samples per pulse
range sample c/(2 fs) = 1.2491 m; range resolution c/(2B) = 1.4990 m
1024 pulses = 512 m of track; 512 range samples = 639.6 m of slant range from 2900 m
```

The range samples, 1.25 m apart, are slightly finer than the 1.5 m range resolution. Along the track the platform moves 0.5 m between pulses; [§12.3.3](#1233-the-smaller-antenna-paradox) asks whether that is fine enough.

#### The Real Beam's Footprint

An antenna of length `D` along the track has a beam about `λ/D` radians wide in azimuth. [§2.2.1](02-antennas-propagation.md#221-the-line-aperture) derived this from the far-field pattern being the Fourier transform of the aperture, like light diffracting through a slit. At slant range `R` the beam covers the strip

    footprint = λR/D

along the track. A *real-aperture* radar, which images with the beam alone, cannot separate two points inside one footprint, so its azimuth resolution is the footprint and degrades in proportion to range.

**Example 12.17** (The real beam's footprint). `radar.sar_aperture_length` computes `λR/D`; here it is used for the footprint, which is the same length (the next topic explains why):

```text
--- Example 12.17: The real beam's footprint
  antenna     range     footprint lambda R/D
  L band, D = 2 m         3 km       359.8 m
  L band, D = 2 m        10 km      1199.2 m
  L band, D = 4 m         3 km       179.9 m
  X band, D = 4.8 m     600 km      3903.5 m
```

A real-aperture radar would see a 360 m smear at 3 km and nearly 4 km from an X-band satellite. To resolve 1 m at 3 km the antenna would have to be 720 m long (Exercise 12.17). The range resolution stays at 1.5 m everywhere, because it comes from bandwidth, not from the beam.

#### The Synthetic Aperture

As the platform flies past a point at slant range `R₀`, the point enters the leading edge of the beam, crosses it, and leaves by the trailing edge. It stays in the beam while the platform travels one footprint,

    L = λR₀/D,

and every pulse in that time returns an echo from it. The radar keeps the full complex value of each echo. Added later with the right phase corrections, the echoes give what an array of length `L` would have measured, whose elements are the antenna's positions at each pulse. `L` is the *synthetic aperture*: a long lens synthesized by walking with a short one, taking a picture at each step and keeping the phase of every picture.

The course's `sar_raw_data` models the beam as flat out to the squint angle `|sin φ| = λ/(2D)`, where the *squint angle* `φ` is measured from the perpendicular to the track. The illuminated stretch is then exactly `2R₀ tan φ`, which the small-angle approximation turns into `λR₀/D`.

**Example 12.18** (The synthetic aperture and the illuminated pulses). The program counts the pulses in which `sar_raw_data` actually returns an echo from a target at 3 km, and multiplies by the 0.5 m of track per pulse:

```text
--- Example 12.18: The synthetic aperture and the illuminated pulses
     D     L = lambda R/D   B_d = 2v/D   D/2     0.886 D/2   migration   lit pulses x v/PRF   2 R0 tan(phi)
     2 m       359.8 m       100.0 Hz   1.0 m   0.886 m     5.388 m       721 x 0.5 = 360.5 m      360.39 m
     4 m       179.9 m        50.0 Hz   2.0 m   1.772 m     1.348 m       359 x 0.5 = 179.5 m      179.95 m
```

The simulated aperture agrees with `2R₀ tan φ` to within one pulse spacing and with `λR₀/D` to within a metre. Halving the antenna doubles the aperture. The other columns, `B_d`, `D/2` and the migration, are the subject of what follows.

#### Exercises

**Exercise 12.16.** A C-band satellite SAR has `λ = 5.66 cm`, `D = 10 m` and `R₀ = 850 km`. Find the synthetic aperture, the azimuth resolution and the range migration `√(R₀² + (L/2)²) − R₀`.

<details><summary>Answer</summary>

`L = λR₀/D = 4.81 km`, `δ_az = D/2 = 5 m`, and the migration is `L²/(8R₀) = 3.40 m` (`radar.sar_range_migration`). That is comparable to a range cell of a few metres, so RCMC ([§12.4.2](#1242-the-rangedoppler-domain)) is needed.

</details>

**Exercise 12.17.** How long would a real L-band antenna have to be to resolve 1 m in azimuth at 3 km?

<details><summary>Answer</summary>

`D = λR/δ = 0.2398 × 3000/1 = 719.5 m`. No aircraft can carry that; a synthetic aperture of 360 m does better ([§12.3.2](#1232-azimuth-compression)) with a 2 m antenna.

</details>

**Exercise 12.18.** The footprint was taken as `λR/D`, while [Chapter 2](02-antennas-propagation.md) gives the −3 dB beamwidth of a uniformly illuminated aperture as `0.886λ/D`. Which is right for the synthetic aperture length?

<details><summary>Answer</summary>

It depends on how much of the beam the processor uses: a real antenna has no sharp edge, and echoes beyond the −3 dB points are weaker but usable. The course's flat beam ends sharply at `|sin φ| = λ/(2D)`, half the null-to-null width, which makes the aperture `λR₀/D` and the Doppler bandwidth exactly `2v/D`. Real processors choose a processed bandwidth, and the resolution is `v` divided by it.

</details>

### 12.3.2 Azimuth Compression

The phase history of a point target is a linear-FM chirp in slow time; compressing it is SAR azimuth processing, and its bandwidth sets the resolution.

#### The Hyperbolic Range History

Put the target at `x = 0` and closest approach at `η = 0`. At slow time `η` the platform is at `vη`, and by Pythagoras the range is

    R(η) = √(R₀² + v²η²) ≈ R₀ + v²η²/(2R₀),

a hyperbola that the binomial expansion `√(1 + ε) ≈ 1 + ε/2` turns into a parabola as long as `vη ≪ R₀`. The baseband echo carries the two-way phase `−4πR(η)/λ`, the same form as [Chapter 8](08-doppler-processing.md)'s slow-time samples `exp(−i4πR/λ)`. Substituting the parabola,

    phase(η) = −4πR₀/λ − 2πv²η²/(λR₀).

The first term is constant. The second is quadratic in slow time, so its derivative, the instantaneous frequency, is linear in slow time:

    f_η = (1/2π) d(phase)/dη = −2v²η/(λR₀) = −K_a η,     K_a = 2v²/(λR₀).

The echo history is a linear FM in slow time with *azimuth FM rate* `K_a`. Its frequency is the Doppler shift `−(2/λ)dR/dη`: positive before closest approach, while the radar approaches the target, zero abeam, negative after. That is the book's sign, positive for closing, and the passing siren of [Chapter 8](08-doppler-processing.md), whose pitch falls through its true value at closest approach.

**Example 12.19** (The hyperbolic range history). For the target at 3 km with the 2 m antenna, the aperture edge is at `η = L/(2v)`:

```text
--- Example 12.19: The hyperbolic range history
R0 = 3 km, aperture edge eta = L/(2v) = 1.7988 s
R(eta) exact 3005.3877 m, parabola R0 + v^2 eta^2/(2 R0) = 3005.3925 m
two-way phase change 4 pi (R - R0)/lambda = 282.3 rad = 44.93 cycles
azimuth FM rate K_a = 2 v^2/(lambda R0) = 27.7970 Hz/s
```

At the edge of the aperture the range has grown by 5.39 m and the parabola is off by only 5 mm, but the phase changes by 45 cycles: the echo history is a chirp with a great deal of structure, which is what locates the target to a metre. [§12.4.2](#1242-the-rangedoppler-domain) shows that the 5 mm still matter in phase.

#### Doppler Bandwidth and the D/2 Law

The chirp lasts the dwell time `L/v`, so it sweeps the Doppler bandwidth

    B_d = K_a · L/v = (2v²/(λR₀)) · (λR₀/(vD)) = 2v/D.

The same result follows directly from the beam. A target seen at squint angle `φ` has range rate `−v sin φ`, so its Doppler is `2v sin φ/λ`. Across the beam `sin φ` runs from `+λ/(2D)` to `−λ/(2D)`, so the Doppler runs from `+v/D` to `−v/D`, a band `2v/D` wide.

Compressing a chirp of bandwidth `B_d` gives a pulse about `1/B_d` long in slow time ([Chapter 6](06-pulse-compression.md)). In slow time the target is located to `1/B_d` seconds, during which the platform moves

    δ_az = v/B_d = v/(2v/D) = D/2.

With the flat beam the azimuth spectrum is rectangular, so the compressed response is a sinc with −3 dB width `0.886/B_d`, in distance `0.886 D/2`, the 0.886 of the rectangular window of Example 12.6.

**Example 12.20** (Doppler bandwidth and the D/2 law). The program also measures the Doppler of the simulated echoes: it range-compresses one target's data, takes the phase of the peak in each pulse, and converts the pulse-to-pulse change into frequency:

```text
--- Example 12.20: Doppler bandwidth and the D/2 law
dwell L/v = 3.5975 s; B_d = K_a x dwell = 100.000 Hz = 2v/D = 100.0 Hz
simulated slow-time Doppler: entering the beam +49.872 Hz, at closest approach -0.069 Hz, leaving -49.872 Hz
time-bandwidth product B_d L/v = 359.8;  resolution v/B_d = 1.0000 m
```

The echo enters the beam at +49.9 Hz, passes through zero abeam and leaves at −49.9 Hz, within 0.01 Hz of the geometric `−(2/λ)ΔR/Δη` and within 0.3 % of `±v/D` (the first lit pulse is just inside the beam edge). The few hundredths of a hertz abeam come from sampling the compressed pulse on a fixed range grid. The time–bandwidth product of 360 is the compression ratio in azimuth ([Chapter 6](06-pulse-compression.md)).

#### Exercises

**Exercise 12.19.** Derive `δ_az = D/2` from the Doppler bandwidth. Then show that the PRF must be at least `2v/D`.

<details><summary>Answer</summary>

`B_d = K_a L/v = 2v/D` and `δ_az = v/B_d = D/2`, as above. The azimuth signal is complex with bandwidth `B_d`, so the Nyquist criterion for complex sampling requires `PRF ≥ B_d = 2v/D`. Equivalently the platform moves at most `D/2` between pulses, one pulse per resolution cell.

</details>

**Exercise 12.20.** For the C-band satellite of Exercise 12.16 moving at 7.5 km/s, find `K_a`, the dwell time, `B_d` and the time–bandwidth product.

<details><summary>Answer</summary>

`K_a = 2v²/(λR₀) = 2338.4 Hz/s`, the dwell is `L/v = 0.6415 s`, `B_d = K_a L/v = 1500.0 Hz = 2v/D`, and the time–bandwidth product is 962. The product scales as `2λR₀/D²`.

</details>

**Exercise 12.21.** Derive `D/2` a second way, from array theory. A uniform array of length `L` has a one-way beamwidth of about `λ/L` ([Chapter 10](10-phased-arrays.md)). Why is the synthetic array's beamwidth `λ/(2L)`, and what resolution does it give at `R₀`?

<details><summary>Answer</summary>

In a real array the wave crosses the array once, so neighbouring elements a distance `d` apart differ in phase by `2πd sin θ/λ`. In the synthetic array each position transmits and receives, doubling the path difference to `4πd sin θ/λ`: the array behaves like a real one at half the wavelength, with beamwidth `λ/(2L)`. At range `R₀` that is `R₀λ/(2L) = D/2`. One derivation works in Doppler, the other in angle, and the Fourier transform links them.

</details>

### 12.3.3 The Smaller-Antenna Paradox

`R₀` and `λ` have cancelled from `δ_az = D/2`, and `D` sits in the numerator: both run against the intuition of real antennas. This section explains why, and what limits the designer instead.

#### Why Range and Wavelength Cancel

A distant target stays in the beam longer, which exactly makes up for the coarser angle: the aperture `λR₀/D` grows with `R₀` and `λ` as fast as the synthetic array's footprint `R₀λ/(2L)` does. A shorter antenna widens the beam, lengthens the aperture and sharpens the image. Walk past a lit window at night with a torch: a narrow beam lights it for a step or two, a wide one for many steps, and every step is another look from a different angle.

**Example 12.21** (Resolution against range and wavelength). The program compares the real-beam footprint `λR/D` with the SAR resolution `D/2` for several radars:

```text
--- Example 12.21: Resolution against range and wavelength
  radar                          R        real beam lambda R/D   SAR D/2   ratio
  L band airborne, D = 2 m         3 km        359.8 m            1.0 m       360
  L band airborne, D = 2 m        10 km       1199.2 m            1.0 m      1199
  X band airborne, D = 2 m        10 km        156.1 m            1.0 m       156
  C band satellite, D = 10 m     850 km       4811.0 m            5.0 m       962
  X band satellite, D = 4.8 m    600 km       3903.5 m            2.4 m      1626
```

The improvement factor `2λR/D²` is the azimuth time–bandwidth product; it grows with range, so SAR wins most from orbit. And L and X band give the same azimuth resolution with the same antenna, so the wavelength can be chosen for what it reveals (L band penetrates vegetation) without paying in resolution.

#### The PRF Window

The bill comes elsewhere. The azimuth signal must be sampled at `PRF ≥ 2v/D` (Exercise 12.19), so a smaller antenna needs more pulses per second. But all echoes of one pulse must arrive before the next is sent, the range ambiguity of [§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes), so a swath of slant extent `W_s` needs

    2W_s/c < 1/PRF,     i.e.     PRF < c/(2W_s).

The PRF must lie in a window, `2v/D ≤ PRF < c/(2W_s)`. A small antenna raises the floor; a wide swath lowers the ceiling.

**Example 12.22** (The PRF window). The program computes the floor for the airborne radar and for a C-band satellite at 7.5 km/s, the speed of a low Earth orbit, and the slant swath that the floor still allows:

```text
--- Example 12.22: The PRF window
  platform                      v (m/s)   D (m)   PRF_min = 2v/D   c/(2 PRF_min)
  L band airborne                  100     2.0         100 Hz       1498.96 km
  C band satellite                7500    10.0        1500 Hz         99.93 km
our airborne PRF 200 Hz: 0.50 m of travel per pulse (<= D/2 = 1 m), unambiguous range c/(2 PRF) = 749.5 km
```

For the aircraft the window is enormous. For the satellite, the floor of 1500 Hz allows at most 100 km of slant swath at 850 km range, so many pulses are in flight at once, and the PRF must place the swath between earlier pulses' echoes and away from the strong echo from directly below.

#### The Minimum Antenna Area

The two limits bound the antenna's area. Let it be `D` long and `H` high, and the beam meet the ground at incidence `θ` from the vertical. The elevation beam `λ/H` illuminates a ground swath of about `Rλ/(H cos θ)`, of slant extent `W_s = Rλ tan θ/H`. Requiring `2v/D < c/(2W_s)` gives

    D·H > 4vλR tan θ / c.

Smaller antennas give finer resolution, but an antenna smaller than this bound cannot avoid ambiguities in azimuth or in range, whatever the PRF.

**Example 12.23** (The minimum antenna area). For the C-band satellite at an incidence of 23°:

```text
--- Example 12.23: The minimum antenna area
C band satellite: v = 7500 m/s, lambda = 5.66 cm, R = 850 km, incidence 23 deg
A_min = 4 v lambda R tan(theta)/c = 2.044 m^2 -> with D = 10 m, height >= 0.204 m
a 10 m x 1 m antenna: elevation beam 0.0566 rad, ground swath 52.3 km, slant extent 20.4 km, needs PRF <= 7340 Hz (>= 1500 Hz)
```

The bound is 2 m². A 10 m × 1 m antenna, five times larger, leaves a PRF window from 1500 to 7340 Hz. This is why spaceborne SAR antennas are large panels rather than small horns; the extra gain also helps the radar equation of [Chapter 1](01-radar-equation.md), which from 850 km leaves the echoes weak.

#### Exercises

**Exercise 12.22.** An X-band satellite at 9.6 GHz flies at 7.6 km/s and images at a slant range of 600 km with an incidence of 35°. Find the minimum antenna area, and the minimum height of an antenna 4.8 m long.

<details><summary>Answer</summary>

`A_min = 4vλR tan θ/c = 1.330 m²`, so `H ≥ 1.330/4.8 = 0.277 m`. Since `λ/c = 1/f`, the bound can be written `4vR tan θ/f`: a higher frequency allows a smaller antenna.

</details>

**Exercise 12.23.** Why not use a 10 cm antenna for 5 cm resolution? Compute the minimum PRF and the corresponding unambiguous range for the aircraft (100 m/s) and the satellite (7.5 km/s).

<details><summary>Answer</summary>

`PRF ≥ 2v/D`: 2000 Hz for the aircraft, allowing 74.948 km of unambiguous range, which is workable; 150,000 Hz for the satellite, allowing 0.999 km, impossible at 850 km. A 10 cm antenna also has little gain ([Chapter 2](02-antennas-propagation.md)), and 5 cm range resolution would need 3 GHz of bandwidth.

</details>

**Exercise 12.24.** A *spotlight* SAR steers its beam to keep one patch of ground illuminated for longer than the beam would allow. How does this beat the `D/2` limit, and what does it cost?

<details><summary>Answer</summary>

Steering keeps the target in view over an angle larger than `λ/D`, so the Doppler bandwidth exceeds `2v/D` and `v/B_d` beats `D/2`. The cost is coverage: only the spotlit patch is imaged. In general the azimuth resolution is `λ/(2Δφ)`, with `Δφ` the total change of viewing angle; strip map has `Δφ = λ/D`.

</details>

## 12.4 Forming the Image: The Range–Doppler Algorithm

This sub chapter shows how `sar_range_doppler_image` reaches the resolution of [§12.3](#123-synthetic-aperture-radar-resolution-from-motion). The range–Doppler algorithm (Cumming and Wong 2005) has four steps: range compression, an FFT over slow time, range-cell-migration correction (RCMC), and the azimuth matched filter with an inverse FFT.

### 12.4.1 Range Compression and Range Migration

The raw echoes are long chirps in both directions. Range compression shortens them in fast time and reveals the curve each target traces through the data.

#### Simulating the Echoes

`sar_raw_data` builds the echoes from the geometry alone. For each pulse it computes `R(η)` for each target, keeps the pulse only if the target is inside the flat beam, and writes the LFM pulse delayed by `2R(η)/c` with the carrier phase `−4πR(η)/λ`:

```python
rr = np.sqrt(r0 ** 2 + (speed * eta - x) ** 2)
lit = np.abs((x - speed * eta) / rr) <= lam / (2.0 * antenna_length)
dt = t[None, :] - 2.0 * rr[:, None] / C_LIGHT - pulse_width / 2.0
inside = (np.abs(dt) <= pulse_width / 2.0) & lit[:, None]
raw += np.where(inside, amp * np.exp(1j * np.pi * k * dt ** 2
                                     - 4j * np.pi * rr[:, None] / lam), 0.0)
```

No Doppler shift is put in by hand. It appears by itself, as the change of `−4πR/λ` from pulse to pulse, as in [Chapter 8](08-doppler-processing.md).

**Example 12.24** (Simulated strip-map echoes). Three unit targets at different positions and ranges near 3 km, each exactly on a range sample:

```text
--- Example 12.24: Simulated strip-map echoes
raw data shape (1024, 512) (pulses, range samples)
  target (x, R0) (m)        first lit pulse   last lit pulse   lit pulses   range sample of R0
  ( +0.0,  2999.93)           152              872             721          80.00
  (+25.0,  2979.94)           205              919             715          64.00
  (-20.0,  3029.91)           109              835             727         104.00
```

Each target is lit for about 720 pulses, centred on its own `x`; the nearer target for fewer and the farther for more, because `λR₀/D` grows with range, the mechanism of [§12.3.3](#1233-the-smaller-antenna-paradox) visible in the raw data.

#### Range Compression

`sar_range_compress` applies the matched filter of [§5.2.1](05-matched-filter.md#521-the-output-is-the-autocorrelation) for the range chirp along every row. It uses FFT circular correlation over the row, so column `n` holds the echo that started at fast-time sample `n`.

**Example 12.25** (Range compression of one echo). The program compresses the echo of the first target at closest approach and compares the result with the shared core's linear `fft_correlate`:

```text
--- Example 12.25: Range compression of one echo
replica length 240 samples; compressed peak 240.000 at sample 80
sar_range_compress vs fft_correlate (first 300 lags): max difference below 1e-12
range IRW 1.3297 m;  0.886 c/(2B) = 1.3281 m
```

The peak equals the 240 samples of the pulse added in phase, the matched filter's gain of [Chapter 5](05-matched-filter.md), at the target's range sample. The −3 dB impulse response width (IRW), from `impulse_response_width`, is `0.886 c/(2B)` to 0.1 %.

#### Following the Migration Curve

After range compression each echo is a narrow peak at `R(η)`, so over the pulses the peak traces the hyperbola of [§12.3.2](#1232-azimuth-compression), moving by `L²/(8R₀)`, 5.39 m or 4.3 range samples, at the aperture edge. This *range migration* makes each target a shallow arc in the compressed data rather than a straight line.

**Example 12.26** (Following the migration curve). The program finds the peak of the compressed echo in several pulses, with sub-sample precision from FFT interpolation, and compares it with the geometry:

```text
--- Example 12.26: Following the migration curve
  pulse   eta (s)   along-track (m)   predicted (R - R0)/dr   measured peak shift (samples)
    152   -1.800      -180.0             4.319                   4.318
    242   -1.350      -135.0             2.431                   2.431
    332   -0.900       -90.0             1.081                   1.078
    422   -0.450       -45.0             0.270                   0.268
    512   +0.000        +0.0             0.000                  -0.001
```

The peak follows the hyperbola to a few thousandths of a sample. An azimuth filter reading one column would collect energy only near closest approach, so the curve must be straightened first.

#### Exercises

**Exercise 12.25.** How many pulses illuminate the first target with the 4 m antenna, and what length of track is that?

<details><summary>Answer</summary>

359 pulses, 179.5 m of track, half the 2 m antenna's aperture (Example 12.18). The exact flat-beam value is 179.95 m.

</details>

**Exercise 12.26.** `sar_range_compress` uses circular correlation. Under what condition does the wrap-around corrupt the image, and how do the course's parameters avoid it?

<details><summary>Answer</summary>

A compressed echo that starts within one pulse length (240 samples) of the row's end is cut and wrapped to the start. The targets start at samples 64 to 104 and migrate a few samples, far from the end of the 512-sample row. A real processor pads each row by at least the pulse length.

</details>

**Exercise 12.27.** How large is the migration for the 4 m antenna, in range samples and in resolution cells? Is RCMC still needed?

<details><summary>Answer</summary>

`sar_range_migration` gives 1.348 m, which is 1.08 range samples and 0.90 resolution cells. That still costs focus at the aperture's edges, so RCMC remains worthwhile, though the 2 m antenna's migration is four times larger (it scales as `1/D²`).

</details>

### 12.4.2 The Range–Doppler Domain

In the time domain each target's migration curve depends on its `x`. A Fourier transform over slow time removes that dependence.

#### One Curve for Every Target at One Range

Take the azimuth FFT of the range-compressed data. A target at `x` is a time-shifted copy of one at `x = 0`, and a shift only multiplies the spectrum by a linear phase, so after the FFT all targets at the same `R₀` lie on the same curve. By stationary phase, the Fourier integral is dominated by the slow time at which the target's Doppler equals `f_η`; there `sin φ = λf_η/(2v)` and the range is `R₀/cos φ`:

    R(f_η) = R₀ / D(f_η),     D(f_η) = √(1 − (λf_η/2v)²).

`D(f_η)` (not the antenna length) is the cosine of the squint angle. It is like sorting mail by postcode: in time each target takes its own route, in Doppler every target at one range takes the same route, and one correction serves them all.

**Example 12.27** (One curve for every target at one range). The program takes the azimuth FFT of the range-compressed data of all three targets and measures, at four Doppler frequencies, how far each target's peak lies from its `R₀`:

```text
--- Example 12.27: One curve for every target at one range
  f_eta (Hz)   predicted R0(1/D - 1)/dr for x = 0, +25, -20     measured shift (samples)
    9.961       0.171   0.170   0.173           0.154   0.161   0.190
   19.922       0.686   0.681   0.692           0.680   0.696   0.705
   30.078       1.564   1.553   1.579           1.565   1.555   1.592
   40.039       2.773   2.755   2.801           2.777   2.752   2.800
```

The three targets, 45 m apart along the track, follow the curve to within 0.05 samples; their small differences are those of `R₀`. Near the band edge the stationary-phase approximation weakens.

#### RCMC as a Phase Ramp

Range-cell-migration correction shifts each Doppler row back by `R₀(1/D − 1)`. The shift is fractional, so the course applies it by the Fourier shift theorem: each row is transformed over range, multiplied by the phase ramp `exp(i4πf_r Δ/c)` (`Δ` the shift, `f_r` the range frequency), and transformed back:

```python
shift = r_ref * (1.0 / dfac - 1.0)                  # extra range at each Doppler
f_r = np.fft.fftfreq(n_r, 1.0 / fs)
rd = np.fft.ifft(np.fft.fft(rd, axis=1)
                 * np.exp(4j * np.pi * f_r[None, :] * shift[:, None] / C_LIGHT), axis=1)
```

The shift is evaluated at one reference range for the whole swath, *bulk RCMC*. Targets at other ranges are left with a residual `(R₀ − R_ref)(1/D − 1)`.

**Example 12.28** (Bulk RCMC at the reference range). With `R_ref = 3 km`, at the edge of the Doppler band:

```text
--- Example 12.28: Bulk RCMC at the reference range
band edge f_eta = v/D = 50 Hz: D(f) = 0.998201, shift R_ref(1/D - 1) = 5.4071 m = 4.329 samples
  target at R0 = 2999.93 m: residual (R0 - R_ref)(1/D - 1) =  -0.01 cm = -0.0001 samples
  target at R0 = 2979.94 m: residual (R0 - R_ref)(1/D - 1) =  -3.61 cm = -0.0289 samples
  target at R0 = 3029.91 m: residual (R0 - R_ref)(1/D - 1) =  +5.39 cm = +0.0432 samples
```

The correction moves the band edge by 4.33 samples, and the residual stays under 0.05 samples over 50 m of swath. Deeper swaths need a range-dependent correction (Exercise 12.29), such as the chirp scaling and omega-k algorithms of Cumming and Wong.

#### The Azimuth Matched Filter

After RCMC, each range bin holds the azimuth spectrum of its targets. Stationary phase gives that spectrum the phase `−4πR₀D(f_η)/λ`. The matched filter cancels its variation with `f_η` by multiplying by

    exp(i4πR₀(D(f_η) − 1)/λ),

which leaves the constant phase `−4πR₀/λ`. An inverse FFT over slow time then compresses each target to a point. Expanding `D ≈ 1 − x²/2 − x⁴/8`, with `x = λf_η/(2v)`, the quadratic term gives the parabolic filter `−πf_η²/K_a` of the linear-FM model of [§12.3.2](#1232-azimuth-compression). The quartic term is the error of the parabola: at the band edge it is `πR₀x⁴/(2λ)` with `x = λ/(2D)`.

**Example 12.29** (The azimuth matched filter: hyperbola and parabola). The program compares the exact filter phase with the parabola at the band edge:

```text
--- Example 12.29: The azimuth matched filter: hyperbola and parabola
  L band airborne  : at f = v/D =    50 Hz the exact phase   -282.802 rad, parabola -pi f^2/K_a   -282.548 rad, difference -0.2544 rad
  C band satellite : at f = v/D =   750 Hz the exact phase   -755.712 rad, parabola -pi f^2/K_a   -755.710 rad, difference -0.0015 rad
```

For the airborne radar the parabola is off by a quarter of a radian at the band edge, tolerable (the usual limit is π/4) but growing with the fourth power of the beamwidth; for the satellite, with a twenty times narrower beam, it is 1.5 mrad. The course uses the exact filter, which costs no more.

#### Exercises

**Exercise 12.28.** Derive `R(f_η) = R₀/D(f_η)` by stationary phase. Start from the phase `−4πR(η)/λ − 2πf_η η` and find where its derivative vanishes.

<details><summary>Answer</summary>

The derivative is `−(4π/λ)v²η/R(η) − 2πf_η = 0`, so `f_η = −2v²η/(λR(η)) = 2v sin φ/λ`, with `sin φ = −vη/R(η)`. Then `sin φ = λf_η/(2v)` and `cos φ = D(f_η)`. Since `R(η) cos φ = R₀` (the right triangle formed by the track and the line of sight), `R = R₀/D(f_η)`.

</details>

**Exercise 12.29.** How large is the bulk RCMC residual at the band edge for a target 300 m from the reference range?

<details><summary>Answer</summary>

`300 × (1/D − 1) = 0.541 m`, 0.433 range samples, nearly half a sample. That blurs the target and lowers its peak, so a swath that deep needs a correction that varies with range, either per range block or by chirp scaling.

</details>

**Exercise 12.30.** Show that the quartic phase error at the band edge is `πλ³R₀/(32D⁴)`, and evaluate it for both radars of Example 12.29.

<details><summary>Answer</summary>

With `x = λ/(2D)`, `x⁴ = λ⁴/(16D⁴)` and `πR₀x⁴/(2λ) = πλ³R₀/(32D⁴)`. For L band (`λ = 0.2398 m`, `D = 2 m`, `R₀ = 3 km`) it is 0.254 rad; for the C-band satellite (`λ = 5.66 cm`, `D = 10 m`, `R₀ = 850 km`) 0.0015 rad, as Example 12.29 shows. The `λ³/D⁴` dependence penalizes long wavelengths and small antennas, exactly the low-frequency airborne case.

</details>

### 12.4.3 The Image and What Goes Wrong

The image can now be judged against the theory: widths `0.886 D/2` in azimuth and `0.886 c/(2B)` in range.

#### Three Targets at Their Own Pixels

**Example 12.30** (Three targets at their own pixels). The program forms the image with `sar_range_doppler_image(..., rcmc=True, r_ref=3000.0)`, finds the brightest pixel near each target, and measures the IRW in both directions:

```text
--- Example 12.30: Three targets at their own pixels
  target (x, R0) (m)      peak pixel (x, R) (m)    azimuth IRW   range IRW
  ( +0.0, 2999.93)       ( +0.0, 2999.93)          0.886 m      1.338 m
  (+25.0, 2979.94)       (+25.0, 2979.94)          0.888 m      1.339 m
  (-20.0, 3029.91)       (-20.0, 3029.91)          0.887 m      1.339 m
```

Every target is at its own pixel. The azimuth widths, 0.886 to 0.888 m, are `0.886 D/2` at three ranges 50 m apart. The range widths are 0.8 % above `0.886 c/(2B) = 1.328 m`, against 0.1 % for the single line of Example 12.25: the two-dimensional processing costs a little range focus.

#### Range-Independent Resolution and the Larger Antenna

**Example 12.31** (A 4 m antenna blurs the image). The same scene with a 4 m antenna:

```text
--- Example 12.31: A 4 m antenna blurs the image
  R0 (m)      azimuth IRW D = 2 m   D = 4 m   ratio
  2999.93        0.886 m         1.773 m   2.002
  2979.94        0.888 m         1.772 m   1.996
  3029.91        0.887 m         1.772 m   1.997
peak amplitude D = 4 m relative to D = 2 m: -6.03 dB; energy 359/721 pulses and width x 2: 10 log10(N_4 B_4/(N_2 B_2)) = -6.04 dB
```

Doubling the antenna doubles the azimuth width. The peak falls by 6 dB: half as many pulses carry energy (−3 dB), spread over a response twice as wide (−3 dB). A real 4 m antenna has twice the gain on transmit and on receive, which the flat-beam model leaves out and which would restore the image peak and, with the course's azimuth filter over the whole PRF band, its SNR (a processor that keeps only the Doppler band `2v/D` halves the noise for the 4 m antenna and ends 3 dB better); only the resolution would suffer.

#### Skipping Range-Cell-Migration Correction

**Example 12.32** (Skipping range-cell-migration correction). The same image formed with `rcmc=False`:

```text
--- Example 12.32: Skipping range-cell-migration correction
migration 5.388 m = 4.31 range samples
without RCMC: peak -8.24 dB re the focused image, azimuth IRW 1.197 m (focused 0.886 m)
```

Without RCMC each range bin's azimuth filter sees only the part of the Doppler band whose migration curve passes through that bin; the rest lies 1 to 4 samples away. The peak drops by 8.24 dB and the azimuth response widens by 35 %. Migration correction is the difference between a focused and a blurred image.

#### Exercises

**Exercise 12.31.** What azimuth IRW would a 1 m antenna give in the course's simulation, and why is that antenna the smallest the PRF of 200 Hz allows?

<details><summary>Answer</summary>

`0.886 × 0.5 = 0.443 m`. Its Doppler bandwidth is `2v/D = 200 Hz`, exactly the PRF, so the azimuth spectrum fills the whole sampled band. A smaller antenna would alias the band edges, giving *azimuth ambiguities*, ghost copies displaced along the track.

</details>

**Exercise 12.32.** Compare the area of the focused image's resolution cell (azimuth IRW times range IRW, Example 12.30) with that of a real-aperture radar using the same 2 m antenna and the same pulse at 3 km.

<details><summary>Answer</summary>

The SAR cell is `0.886 × 1.338 = 1.185 m²`. The real-aperture cell is the footprint times the range width, `359.8 × 1.338 = 481.3 m²`, 406 times larger. The range width is common to both.

</details>

**Exercise 12.33.** Without RCMC, a crude estimate of the peak loss is the fraction of the aperture over which the migration stays within half a range resolution cell. Estimate that fraction and compare it with the simulated −8.24 dB.

<details><summary>Answer</summary>

The migration `v²η²/(2R₀)` stays below half a cell, 0.75 m, for `|vη| < √(2 × 3000 × 0.75) = 67 m`, which is 37 % of the 360 m aperture. Coherent gain in proportion to the used aperture gives `20 log₁₀(0.37) = −8.6 dB`, close to the simulated −8.24 dB. It ignores the partial contributions of the rest of the aperture, so it is slightly pessimistic.

</details>

## Further reading

- I. G. Cumming and F. H. Wong, *Digital Processing of Synthetic Aperture Radar Data: Algorithms and Implementation*, Artech House, 2005.
- J. C. Curlander and R. N. McDonough, *Synthetic Aperture Radar: Systems and Signal Processing*, Wiley, 1991.
- W. G. Carrara, R. S. Goodman and R. M. Majewski, *Spotlight Synthetic Aperture Radar: Signal Processing Algorithms*, Artech House, 1995.
- A. Moreira, P. Prats-Iraola, M. Younis, G. Krieger, I. Hajnsek and K. P. Papathanassiou, *A tutorial on synthetic aperture radar*, IEEE Geoscience and Remote Sensing Magazine, 2013.
- A. G. Stove, *Linear FMCW radar techniques*, IEE Proceedings F (Radar and Signal Processing), 1992.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
