## 6.3 Weighting: No Free Lunch

The compressed chirp has sidelobes at −13.26 dB, decaying only as `1/(πBτ)`. For one target that does not matter. For a scene with a strong target beside a weak one, it does. This sub chapter lowers the sidelobes with a taper and counts the cost, then looks at where the method breaks down and at the alternative of shaping the sweep itself.

### 6.3.1 Sidelobes and Tapers

A sidelobe is a false echo. It appears at a delay where there is no target, with a level fixed relative to the real target that caused it. This section shows how sidelobes hide weak targets and how a taper suppresses them.

#### The Masking Problem

Picture a large ship and a small boat beside it, or a passenger jet and a light aircraft in the same approach corridor. The large target's compressed pulse has a mainlobe and, on either side, a train of sidelobes: the first at −13.26 dB about `1.43/B` away, then sidelobes falling off as `1/(πBτ)`. A weak target whose echo is smaller than the strong target's sidelobes at its delay is *masked*. It is still there, and its own compressed peak is still the right height, but it is buried in a ripple that a detector cannot tell from a target. The weak voice is drowned out not by the loud voice itself but by its echo in the room.

The sidelobe level that matters depends on the distance. A target 1.4 cells away competes with −13 dB; ten cells away, with about −30 dB; a hundred cells away, with about −50 dB. A radar watching small boats near large ships, or low-RCS aircraft near clutter, needs sidelobes 30 to 40 dB down everywhere.

**Example 6.11** (A weak target in the sidelobes). A strong target sits at zero delay and a target 35 dB weaker sits 1.5 μs (15 cells) away. The program compresses each target separately, so that the strong target's sidelobes and the weak target's peak can be measured on their own, both relative to the strong target's peak. The window "1.0–2.0 μs away" is the part of the strong target's sidelobe train that a detector looking for the weak target would see:

@@OUT 6.11@@

Without a taper, the strong target's sidelobes in that window reach −30.46 dB, 4.5 dB above the weak target. A detector would report a forest of targets in the window, or none. With the Hamming taper of the next topic the sidelobes there fall to −47.44 dB, and the weak target stands 12.4 dB clear. The notebook plots both responses: the weak target is invisible in one and plain in the other. The untapered value is close to the sinc envelope `1/(π × 10.5)`, −30.4 dB, at the first sidelobe peak inside the window.

#### Tapering the Receive Filter

The compressed pulse is the inverse Fourier transform of `|S(f)|²`, which is a rectangle of height `T/B` and width `B`. The −13 dB sidelobes are those of the rectangle's transform, the sinc. The sharp edges of the spectrum cause them, just as the sharp edges of a uniformly lit aperture cause the −13 dB sidelobes of its antenna pattern in Chapter 2, and the sharp edges of a rectangular FFT window cause the leakage of the python-audio course, Chapter 8. The cure in every case is the same: round the edges. Replace the matched filter `S*(f)` by

    H(f) = W(f) S*(f),

with a *weighting* `W(f)` that falls smoothly towards the band edges. The output spectrum is `W(f)|S(f)|² ≈ (T/B) W(f)`, and the compressed pulse is the transform of `W`, whose sidelobes can be made far lower than the sinc's.

For a chirp, the weighting can be applied in time instead of frequency. The chirp visits frequency `f` at time `t = f/k`, so multiplying the *reference* (the replica in the correlator) by a taper `w(t/T)` multiplies the band at `f = kt` by `w(f/B)`. A time taper on the reference is, to the accuracy of stationary phase, a spectral weighting. That is what `pulse_compress` does when given a window, through `compression_taper(name, n)`:

```python
x = (np.arange(n) - (n - 1) / 2.0) / n
if name in (None, "rect"):
    return np.ones(n)
if name == "hann":
    return 0.5 + 0.5 * np.cos(2.0 * np.pi * x)
return aperture_taper(name, x)
```

The Hamming taper is literally Chapter 2's `aperture_taper("hamming", x) = 0.54 + 0.46 cos(2πx)` on positions `x ∈ [−½, ½]`. An antenna designer lowers sidelobes by dimming the edges of the dish; a radar receiver lowers range sidelobes by de-emphasizing the start and end of the chirp. The taper goes only on the receive side. The transmitter keeps sending the constant-amplitude chirp, so that its amplifier can run saturated at full power.

**Example 6.12** (The Hamming taper on the BT = 1000 chirp). The program compresses the worked example's chirp with the Hamming-weighted reference:

@@OUT 6.12@@

The taper runs from 0.08 at the ends to 1 at the centre. The peak output is no longer `N = 4000` but `Σw = 0.54 N = 2160`, since the filter now multiplies each sample by its weight. The mainlobe has widened to 130.3 ns, `1.3031/B`, a factor 1.47, and the highest sidelobe is at −42.66 dB, within 0.02 dB of the continuous Hamming transform's −42.68 dB. The sidelobes have fallen by 29 dB.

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

A taper is no longer the matched filter, and Chapter 5's Cauchy–Schwarz bound says that any other filter loses SNR. This section computes that loss, and the loss of resolution, and compares tapers.

#### Mainlobe Widening

For a long chirp the compressed pulse with taper `w` is, near the peak, `T` times the Fourier transform of `w` evaluated at `ν = Bτ`. The Hamming taper `w(x) = 0.54 + 0.46 cos(2πx)` on `|x| ≤ ½` is a constant plus two complex exponentials, `0.23 e^{i2πx} + 0.23 e^{−i2πx}`. The transform of a constant over a unit interval is `sinc ν`; an exponential `e^{±i2πx}` shifts it to `sinc(ν ∓ 1)`. So

    W(ν) = 0.54 sinc ν + 0.23 [sinc(ν − 1) + sinc(ν + 1)].

The three sincs are arranged so that their sidelobes cancel. Each sinc alternates in sign from one lobe to the next, and the two shifted sincs are one lobe out of step with the central one. Where the central sinc has a positive sidelobe the shifted ones are negative, and the coefficients 0.54 and 0.23 are chosen so that the cancellation is nearly perfect at the first sidelobe. The price is paid in the mainlobe: at `ν = 1`, where the uniform weighting has its null, two of the three sincs vanish but `0.23 sinc 0 = 0.23` remains, so the mainlobe continues out to the first null of the shifted sincs at `ν = 2`.

**Example 6.13** (The continuous Hamming transform). The program evaluates `W(ν)/W(0)`, finds its first null and 3-dB width by root finding, and scans for its highest sidelobe:

@@OUT 6.13@@

At `ν = 1` only the 0.23 sinc survives, leaving `0.23/0.54 = 0.426`. The first null has moved from 1 to 2, and the 3-dB width from 0.8859 to 1.3030, a ratio of 1.4708. The highest sidelobe is at −42.68 dB, and it is not the first one: it sits at `ν = 4.5`. The coefficients cancel the first sidelobes so well that the fourth becomes the largest. Example 6.12 measured 1.47 and −42.66 dB on the sampled chirp.

#### The SNR Loss

The tapered filter is `h = w s` in the correlator, with `w` the taper samples. For an echo `s` of unit amplitude, the output at the matched lag is the signal `Σ w_n |s_n|² = Σ w_n`. The noise output is `Σ n_m w_m s_m*`, a sum of independent terms of variance `σ² w_m²`, so its power is `σ² Σ w²`. The SNR is

    SNR_w = (Σw)² / (σ² Σw²),

against `N/σ²` for the matched filter (`w = 1`). Their ratio is the *taper loss*

    L = N Σw² / (Σw)² ≥ 1,

which is `≥ 1` by the Cauchy–Schwarz inequality `(Σ w × 1)² ≤ Σw² × Σ1²`, with equality only for a constant taper. This is `window_snr_loss_db`, and it is the reciprocal of the taper efficiency `array_taper_efficiency` that Chapter 10 uses for arrays. In the python-audio course, Chapter 8, the same quantity is the window's *equivalent noise bandwidth* in bins: the noise bandwidth of a tapered FFT bin, relative to an untapered one.

For a continuous taper `w = a + b cos(2πx)`, the mean of `w` is `a`, and the mean of `w²` is `a² + b²/2` (the cross term averages to zero, and `cos²` averages to ½). So

    L = 1 + b²/(2a²).

For Hamming (`a = 0.54`, `b = 0.46`) this is `1 + 2(0.23/0.54)² = 1.3628`, or 1.3444 dB. For Hann (`a = b = 0.5`) it is 1.5, or 1.76 dB.

**Example 6.14** (The SNR loss three ways). The program computes the Hamming loss from the taper samples, from the continuous formula, from the tapered filter's actual peak response and noise gain, and by Monte Carlo with 2000 seeded noise draws through both filters:

@@OUT 6.14@@

The first three agree to four decimals; the Monte Carlo average agrees within its statistical error. A Hamming taper costs 1.34 dB of SNR. In the radar equation that is a loss like any other: at fixed detection performance, the maximum range shrinks by `10^{−1.344/40}`, about 7 %, because range enters as the fourth root of SNR.

So the taper's bill has two items. Resolution: the mainlobe is 47 % wider. Sensitivity: 1.34 dB less SNR. What it buys is dynamic range: the ability to see a target 40 dB weaker than its neighbour. There is no free lunch. Sidelobes cannot be lowered without paying in SNR and resolution, because the matched filter is the unique best filter for SNR, and its output is fixed by the pulse.

#### A Menu of Tapers

Many tapers are in use, each a different compromise. The Hann taper `0.5 + 0.5 cos(2πx)` falls to zero at the ends with zero slope, so its transform's sidelobes decay fast, as `1/ν³`, but its first sidelobe is only at −31.5 dB. Hamming keeps a pedestal of 0.08 at the ends; its first sidelobes are cancelled, but its far sidelobes decay only as `1/ν`, because of the jump at the ends. The *Taylor* taper (Taylor 1955), designed for antennas, keeps the first `n̄ − 1` sidelobes at a chosen level and lets the rest decay. It is the radar designer's usual choice because it loses the least SNR for a given peak sidelobe. The course provides it as `taylor_weights(n, sll_db, nbar)`.

**Example 6.15** (A menu of tapers). Each taper is applied to the worked example's chirp:

@@OUT 6.15@@

The table is the trade in one view. Every taper that lowers the sidelobes widens the mainlobe and costs SNR, and they are ranked consistently. The 35 dB Taylor taper reaches its design level for only 0.93 dB and a 34 % wider mainlobe. Hann is a poor choice here: it pays more than Hamming in both width and SNR, and gets 11 dB less sidelobe suppression in return. Its strength, the fast decay of its far sidelobes, matters more in spectral analysis than in pulse compression, where the peak sidelobe usually sets the masking.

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

Two assumptions held the previous sections together: that `BT` is large, so that time maps onto frequency, and that the waveform is a linear chirp. This section relaxes each.

#### Tapers at Small BT

The time taper works because the chirp visits each frequency at one well-defined instant. Section 6.1.3 showed that this is only approximately true. Each frequency is built from a stretch of the pulse about `1/√k` long around its stationary point, so the time taper is smeared over a frequency width of about `√k = B/√(BT)` before it acts as a spectral weighting. On top of that, the spectrum of a short chirp is not flat but carries the Fresnel ripples of Example 6.6. The output spectrum `W(f)|S(f)|²` is then a smooth taper times a ripple, and a ripple in the spectrum produces sidelobes in the compressed pulse just as surely as a sharp edge does.

**Example 6.16** (Tapers at small BT). The program compresses chirps of `B = 10 MHz` with `BT` from 20 to 1000, with and without the Hamming taper:

@@OUT 6.16@@

The untapered sidelobe barely moves: from −13.96 dB at `BT = 20` to −13.27 dB at `BT = 1000`. The program checks each value against the exact finite-`BT` cut. The Hamming taper is another matter. It reaches −42.66 dB only for `BT = 1000`; at `BT = 200` it still loses half a decibel; at `BT = 20` it achieves only −28.43 dB, 14 dB short of its design. The mainlobe width, a property of the central part of the spectrum, hardly changes. A designer who uses a short chirp to save transmitter duty cycle and expects textbook Hamming sidelobes will be disappointed. The remedies are a longer pulse, or a receive filter computed numerically for that exact pulse rather than from a standard taper.

#### Nonlinear FM

The taper's SNR loss comes from mismatching the receiver to the pulse. Stationary phase suggests another route. The power spectrum of a frequency-modulated pulse is, approximately, the time spent per unit bandwidth:

    |S(f)|² ≈ 1/|f_i′(t*)|,

where `f_i(t)` is the instantaneous frequency and `t*` the instant at which it equals `f`. For the linear sweep `f_i′ = k` everywhere and the spectrum is flat. A sweep that lingers near the band centre and hurries through the edges produces a spectrum that is high in the middle and low at the edges: a tapered spectrum, made by the transmitter's frequency modulation rather than by the receiver's weighting. The pulse keeps constant amplitude, so the transmitter still runs at full power, and the receiver uses the plain matched filter, so there is no mismatch loss. This is *nonlinear FM* (NLFM).

To aim for a Hamming-shaped spectrum, choose the time spent near each frequency proportional to the weight: `dt/df ∝ W(f) = 0.54 + 0.46 cos(2πf/B)`. Integrating gives the time `t(f)` at which each frequency is visited; inverting it gives `f_i(t)`; integrating once more gives the phase. The chapter's program does this in a short helper, `nlfm_pulse`, since `radar.py` has no NLFM generator.

**Example 6.17** (A nonlinear-FM pulse). The NLFM pulse has the same `B = 10 MHz` and `T = 100 μs` as the worked example. It is compressed with its own matched filter, then both it and the linear chirp are given Doppler shifts:

@@OUT 6.17@@

The sweep rate at the centre is `0.54 k`, and at the edges it is 12.5 times faster, the ratio `W(0)/W(±B/2) = 1/0.08`. With no taper at all, the compressed NLFM pulse has a mainlobe of `1.3038/B`, almost exactly Hamming's 1.303, and sidelobes at −41.84 dB, close to Hamming's −42.66 dB. Its SNR loss is zero, because the filter is matched. That is the 1.34 dB the taper cost, recovered.

The Doppler rows show the catch. The linear chirp shrugs off Doppler shifts: at 50 kHz its peak has fallen by 0.044 dB and its sidelobes are unchanged. The NLFM pulse's sidelobes rise to −22 dB at only 5 kHz, half the Doppler resolution `1/T`, and at 50 kHz its response is smeared out completely, the highest "sidelobe" within 5 dB of a peak that has itself lost 3 dB. The reason is the shape of the sweep. A Doppler shift adds `f_D` to the instantaneous frequency. For the straight line `kt` that is the same as a time shift of `f_D/k` everywhere, so the whole pulse moves rigidly and still compresses (Sub chapter 6.4). For a curved sweep, the time shift `f_D/f_i′(t)` is different in each part of the pulse: ten times larger where the sweep is slow than where it is fast. The parts of the pulse compress at different delays, and the spike falls apart. NLFM trades Doppler tolerance for SNR (Levanon and Mozeson 2004). It suits targets of known, small Doppler, or a radar that compensates the Doppler before compression.

#### Exercises

**Exercise 6.16.** Explain in your own words why a Hamming time taper does not give Hamming sidelobes on a `BT = 20` chirp.

<details><summary>Answer</summary>

The taper acts on the spectrum only through the time–frequency map `f = kt`, which is sharp only when the stationary-phase region, about `1/√k` long, is short compared with `T`, that is when `BT ≫ 1`. At `BT = 20` the map is blurred over `1/√20 ≈ 22 %` of the band. In addition, the chirp's spectrum carries ±1.6 dB Fresnel ripples (Example 6.6), and the output spectrum is the taper times these ripples. Spectral ripple makes time sidelobes; Example 6.16 measures −28.43 dB instead of −42.66 dB.

</details>

**Exercise 6.17.** For an NLFM pulse whose spectrum follows `W(f) = 0.54 + 0.46 cos(2πf/B)`, find the ratio of the sweep rates at the band edge and the band centre.

<details><summary>Answer</summary>

The time spent per hertz is proportional to `W`, so the sweep rate `df/dt` is proportional to `1/W`. The ratio is `W(0)/W(B/2) = 1/(0.54 − 0.46) = 1/0.08 = 12.5`. Example 6.17 measures `6.74 × 10¹¹ / 5.4 × 10¹⁰ = 12.5`.

</details>
