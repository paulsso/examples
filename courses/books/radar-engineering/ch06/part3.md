## 6.3 Weighting: No Free Lunch

The compressed chirp's sidelobes start at −13.26 dB and decay only as `1/(πBτ)`. Beside a strong target, that matters. This sub chapter lowers the sidelobes with a taper, counts the cost, and looks at where the method breaks down and at shaping the sweep instead.

### 6.3.1 Sidelobes and Tapers

A sidelobe is a false echo at a delay where there is no target. This section shows how sidelobes hide weak targets and how a taper suppresses them.

#### The Masking Problem

Picture a small boat beside a large ship. The ship's compressed pulse has a train of sidelobes: the first at −13.26 dB about `1.43/B` away, then falling as `1/(πBτ)`, to about −30 dB ten cells away and −50 dB a hundred cells away. A weak target smaller than the strong target's sidelobes at its delay is *masked*: its own peak is still the right height, but it is buried in a ripple a detector cannot tell from a target. A radar watching small boats near ships, or small aircraft near clutter, needs sidelobes 30 to 40 dB down.

**Example 6.11** (A weak target in the sidelobes). A target 35 dB weaker than a strong one sits 1.5 μs (15 cells) away. The program compresses each separately and measures the strong target's sidelobes 1.0–2.0 μs away and the weak target's peak, both relative to the strong peak:

@@OUT 6.11@@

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

@@OUT 6.12@@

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

@@OUT 6.13@@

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

@@OUT 6.14@@

The first three agree to four decimals and the Monte Carlo average within its statistical error. A Hamming taper costs 1.34 dB, which shortens the maximum range by about 7 %. The taper's bill has two items, a 47 % wider mainlobe and 1.34 dB of SNR, and it buys dynamic range. There is no free lunch: the matched filter is the unique best filter for SNR, so any sidelobe reduction costs SNR.

#### A Menu of Tapers

The Hann taper `0.5 + 0.5 cos(2πx)` falls to zero with zero slope, so its sidelobes decay as `1/ν³`, but the first is at −31.5 dB. Hamming's pedestal of 0.08 leaves a jump at the ends, so its far sidelobes decay only as `1/ν`. The *Taylor* taper (Taylor 1955), designed for antennas, holds the first `n̄ − 1` sidelobes at a chosen level; it is the usual radar choice, losing the least SNR for a given peak sidelobe. The course provides `taylor_weights(n, sll_db, nbar)`.

**Example 6.15** (A menu of tapers). Each taper is applied to the worked example's chirp:

@@OUT 6.15@@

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

@@OUT 6.16@@

The untapered sidelobe barely moves (each value matches the exact finite-`BT` cut). The Hamming taper reaches −42.66 dB only at `BT = 1000`; at `BT = 20` it achieves −28.43 dB, 14 dB short of its design, though the mainlobe hardly changes. The remedies are a longer pulse, or a receive filter computed numerically for that exact pulse.

#### Nonlinear FM

The taper's SNR loss comes from mismatching the receiver to the pulse. Stationary phase suggests another route. The power spectrum of a frequency-modulated pulse is, approximately, the time spent per unit bandwidth:

    |S(f)|² ≈ 1/|f_i′(t*)|,

where `f_i(t)` is the instantaneous frequency and `t*` the instant at which it equals `f`. A sweep that lingers near the band centre and hurries through the edges makes a tapered spectrum with the transmitter's modulation instead of the receiver's weighting. The amplitude stays constant and the receiver stays matched, so nothing is lost. This is *nonlinear FM* (NLFM). For a Hamming-shaped spectrum, set `dt/df ∝ W(f) = 0.54 + 0.46 cos(2πf/B)`, integrate for `t(f)`, invert for `f_i(t)` and integrate again for the phase. The program's helper `nlfm_pulse` does this, since `radar.py` has no NLFM generator.

**Example 6.17** (A nonlinear-FM pulse). The NLFM pulse has the same `B = 10 MHz` and `T = 100 μs` as the worked example. It is compressed with its own matched filter, then both it and the linear chirp are given Doppler shifts:

@@OUT 6.17@@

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
