## 1.2 Range Resolution and Bandwidth

A radar must also *separate* targets that are close together: an airliner
and the aircraft following it, two cars in adjacent lanes. This sub
chapter finds how close two targets can be and still appear as two, first
in terms of pulse length and then, more fundamentally, of bandwidth, and
ends with the dilemma that follows: the long pulses that carry the most
energy are the ones that blur.

### 1.2.1 Resolving Two Targets

Two targets at nearly the same range return two echoes at nearly the same
time. Whether the radar sees two depends on how much they overlap.

#### When Echoes Overlap

Two point targets `ΔR` apart return echoes `2ΔR/c` apart in time. A
rectangular pulse of width `τ` returns an echo lasting `τ`, so the echoes
overlap while `2ΔR/c < τ` and just stop overlapping at the **range
resolution** of an uncoded pulse,

    ΔR = cτ/2,

149.9 m for 1 μs, which the module's `pulse_range_resolution` returns.
In the canyon, a clap returns two distinct claps from two cliff faces a
few metres apart in depth; a long held note returns one long note with a
ragged ending. A short sound resolves, a long one blurs.

The matched filter makes the overlap more interesting. Correlating a
rectangular pulse of `N = τf_s` samples with itself gives a **triangle**,
`N − |k|` at lag `k` (Exercise 1.12). Two equal, in-phase echoes `d`
samples apart give the sum of two triangles. Between the peaks one falls
with slope −1 while the other rises with slope +1, so the sum is **flat**
at height `2N − d` wherever both are nonzero. For `d < N` that flat stretch
joins the peaks into one plateau with no dip; for `d > N` each triangle has
fallen to `N − d/2` at the midpoint, the sum `2N − d` is below the peaks,
and a dip separates two maxima.

**Example 1.9** (Two equal echoes through the matched filter). Simulate
two equal, in-phase targets near 30 km, `d` samples apart, with
`simulate_pulse_echoes` at 10 MHz (`N = 10`), matched-filter with
`fft_correlate`, and count the maxima, a flat run counting as one point:

```text
--- Example 1.9: Two equal echoes through the matched filter
     d   spacing    peaks   output between them (re a single echo's peak)
     5     74.9 m     1      max 1.50, min 1.50  (flat top)
    10    149.9 m     1      max 1.00, min 1.00  (flat top)
    15    224.8 m     2      max 1.00, min 0.50  (dip to -6.02 dB)
    20    299.8 m     2      max 1.00, min 0.00  (zero midway)
```

At 75 m the targets give one flat top of height 1.5. At exactly
`cτ/2 = 149.9 m` the top is still flat, at one echo's height. At 225 m two
peaks emerge with a dip to half height, −6.02 dB, and at 300 m the
triangles no longer overlap. So `cτ/2` is the boundary between one maximum
and two. Other criteria, such as the half-power width of one target's
response, differ by factors near one ([Chapter 5](05-matched-filter.md)). The example assumed
equal, in-phase echoes; anti-phase echoes cancel between the peaks and
can look resolved when closer (Exercise 1.13), and a weak echo can hide in
a strong one's triangle.

#### Sampling Is Not Resolution

The range bin `c/(2f_s)` is not the resolution. Resolution is set by the
*signal*: two targets 50 m apart blur into one with a 1 μs pulse however
finely the output is sampled, because the blur is already in the analogue
echo. Sampling too slowly costs something else. The triangle's peak lies
at the target's exact delay, generally between samples; a peak a fraction
`u/τ` of the half-width from the nearest sample is down by
`20 log₁₀(1 − |u|/τ)` dB (an amplitude ratio, hence 20 log₁₀). The worst
case, `u = Δt/2`, is the **straddle loss**, a loss of SNR, not of
resolution.

**Example 1.10** (Sampling is not resolution: the straddle). Compute the
worst-case straddle loss `20 log₁₀(1 − Δt/(2τ))` for a 1 μs pulse sampled at
10, 2 and 1 MHz, checked against a finely tabulated triangle:

```text
--- Example 1.10: Sampling is not resolution: the straddle
  worst-case straddle loss 20 log10(1 - dt/(2 tau)), tau = 1 us:
    fs =   10 MHz: bin   14.99 m, worst-case loss -0.45 dB
    fs =    2 MHz: bin   74.95 m, worst-case loss -2.50 dB
    fs =    1 MHz: bin  149.90 m, worst-case loss -6.02 dB
```

At ten samples per pulse the loss is under half a decibel. At one sample
per pulse a target halfway between samples loses 6.02 dB, which costs
29 % of the detection range of
[§1.4](01-radar-equation.md#14-detection-range-and-its-limits). [Chapter 5](05-matched-filter.md)
computes the average straddle loss.

#### Exercises

**Exercise 1.12.** Show that the matched-filter output of `N` unit
samples, `y[k] = Σ_n x[n + k] x[n]`, is `N − |k|` for `|k| < N` and 0
otherwise, and find its half-power width.

<details><summary>Answer</summary>

`x[n + k]x[n]` is 1 where the pulse and its copy shifted by `k` are both
on, for `N − |k|` values of `n`. The output falls to `1/√2` of its peak at
`|k| = N(1 − 1/√2) = 0.293N`, a half-power width of `0.586N` samples, or
`0.586τ`.

</details>

**Exercise 1.13.** Repeat Example 1.9 for two echoes 75 m apart (`d = 5`)
with amplitudes `+1` and `−1`. What is the largest output, and what is the
output midway?

<details><summary>Answer</summary>

Between the peaks the triangles now have equal slopes of opposite sign, so
the sum falls linearly from `+d` to `−d` and is zero midway; around each
peak it is `±d`. The largest output is `d = 5`, half a single echo's 10.
The pair looks resolved although closer than `cτ/2`, with each echo 6 dB
weaker than alone. The in-phase case defines resolution.

</details>

### 1.2.2 Bandwidth Sets Resolution

`ΔR = cτ/2` is stated in terms of duration, but that is a coincidence of
the rectangular pulse. What really sets resolution is bandwidth.

#### The Spectrum of a Pulse

The Fourier transform of a unit rectangular pulse of width `τ` centred on
`t = 0` is

    S(f) = ∫_{−τ/2}^{τ/2} e^{−i2πft} dt = τ sinc(fτ),     sinc x = sin(πx)/(πx),

a main lobe with nulls at `±1/τ, ±2/τ, …` and decaying side lobes. Halve
the pulse and the spectrum doubles in width. Its **bandwidth** is
`B ≈ 1/τ` by any reasonable definition, so

    ΔR = cτ/2 = c/(2B).

This is the general form. [Chapter 5](05-matched-filter.md) proves it: the matched filter's
output is the pulse's autocorrelation, whose Fourier transform is
`|S(f)|²`, so its width is about `1/B` whatever the duration. For a plain
pulse "short" and "wideband" are the same; for other waveforms they are
not, and bandwidth is what counts. Diffraction is the analogy: a narrow
slit gives a wide pattern, because the pattern is the slit's Fourier
transform ([Chapter 2](02-antennas-propagation.md) makes this exact for antennas). It is also the
time–frequency uncertainty principle; the quantum mechanics book, §3.3.2,
proves the corresponding inequality with the same Cauchy–Schwarz argument
[Chapter 5](05-matched-filter.md) uses for the matched filter.

**Example 1.11** (The spectrum of a rectangular pulse). Sample a 1 μs
pulse every nanosecond, take a 2²²-point zero-padded FFT, and measure the
first null and the two-sided half-power width, checked against the root of
`sinc(fτ) = 1/√2` by bisection:

```text
--- Example 1.11: The spectrum of a rectangular pulse
  tau = 1 us sampled every 1 ns, FFT of 4194304 points:
    first spectral null at 0.9999 MHz (1/tau = 1 MHz)
    3-dB (half-power) bandwidth, two-sided: 0.8860 MHz (0.886/tau)
    from sinc(f tau) = 1/sqrt 2 by bisection: two-sided 0.8859/tau
```

The null is at `1/τ` to within the FFT's 238 Hz bin, and the half-power
width is `0.886/τ`. The padding only interpolates the spectrum (the
python-audio course, Chapter 8). Null to null (`2/τ`), half power
(`0.886/τ`) or the matched filter's noise bandwidth (exactly `1/τ`,
[Chapter 5](05-matched-filter.md)): all are `1/τ` up to a factor of order one, and the radar
convention is `B = 1/τ`.

#### Resolution across Four Radars

With `ΔR = c/(2B)` every radar's resolution follows from its bandwidth.

**Example 1.12** (Resolution set by bandwidth, for four radars). Compute
`c/(2B)` with `pulse_range_resolution(1/B)` for the S-band radar's 1 μs
pulse, an approach radar with a similar pulse, a SAR satellite with a
300 MHz chirp, and a 77 GHz car radar sweeping 1 GHz or 4 GHz (the
77–81 GHz band allows 4 GHz):

```text
--- Example 1.12: Resolution set by bandwidth, for four radars
  S-band surveillance, 1 us pulse    B =      1 MHz   c/(2B) =  149.8962 m
  airport approach radar, 1 MHz      B =      1 MHz   c/(2B) =  149.8962 m
  X-band SAR, 300 MHz chirp          B =    300 MHz   c/(2B) =    0.4997 m
  77 GHz automotive, 1 GHz sweep     B =   1000 MHz   c/(2B) =    0.1499 m
  77 GHz automotive, 4 GHz sweep     B =   4000 MHz   c/(2B) =    0.0375 m
```

150 m suffices for air traffic, where aircraft are kept much further
apart. Half-metre SAR cells show individual cars, and 15 cm or 4 cm lets
a car radar separate a pedestrian from a parked car. None of the last
three uses a short pulse: a 0.25 ns pulse would have to carry its whole
energy in a quarter of a nanosecond. They spread the bandwidth over a long
waveform instead, which resolves the next section's dilemma.

#### Exercises

**Exercise 1.14.** What bandwidth gives 15 cm range resolution, and how
long would an uncoded pulse with that bandwidth be?

<details><summary>Answer</summary>

`B = c/(2 × 0.15 m) = 999.3 MHz`, about 1 GHz, and `τ = 1/B ≈ 1.0 ns`.

</details>

**Exercise 1.15.** Derive `S(f) = τ sinc(fτ)` and show that the half-power
points satisfy `sinc(x) = 1/√2` with `x = fτ`. Why does an amplitude ratio
of `1/√2` mean half power?

<details><summary>Answer</summary>

`∫_{−τ/2}^{τ/2} e^{−i2πft} dt = (e^{iπfτ} − e^{−iπfτ})/(i2πf) = τ sinc(fτ)`.
The energy spectrum `|S|²` halves where `|sinc(fτ)| = 1/√2`, at
`x = 0.443`. Power goes as amplitude squared, so an amplitude ratio `a` is
`20 log₁₀ a` dB, and `1/√2` is `−3.01 dB`.

</details>

### 1.2.3 Energy against Resolution

Detection depends on a pulse's energy
([§1.3](01-radar-equation.md#13-the-radar-equation)), resolution on its
bandwidth. A plain pulse ties the two together.

#### Energy on Target

A pulse carries `E = P_t τ`. With a matched receiver bandwidth
`B = 1/τ`, the radar equation's SNR is proportional to `P_t/B = E`
([§1.3.3](01-radar-equation.md#133-the-link-budget-in-decibels)), so pulses
of equal energy detect equally well. Peak power is limited by hardware: a
vacuum tube gives megawatts, a transistor hundreds of watts. A
transistor radar must make long pulses to put enough energy on the
target, and a long plain pulse has narrow bandwidth and coarse resolution.

**Example 1.13** (Same energy, different pulses). Give the S-band radar's
1 J as 1 MW for 1 μs and as 10 kW for 100 μs, each with `B = 1/τ`, and
compute the SNR at 100 km with `radar_equation_snr` and the resolution:

```text
--- Example 1.13: Same energy, different pulses
  P_t =   1000 kW, tau =     1 us (B = 1/tau): E = 1.00 J, SNR at 100 km 21.99 dB, resolution    149.9 m
  P_t =     10 kW, tau =   100 us (B = 1/tau): E = 1.00 J, SNR at 100 km 21.99 dB, resolution  14989.6 m
```

The SNR is the same: 20 dB less peak power is repaid exactly by 20 dB less
noise in the narrower band. The resolution is a hundred times worse; an
approach radar using this pulse could not separate an aircraft on final
approach from the one behind it.

#### A Chirping Bird: Pulse Compression in Preview

The way out is to break the tie between duration and bandwidth. Sweep the
long pulse's frequency across a band `B`, as a bird's chirp sweeps in
pitch. Such a **linear FM** or **chirp** pulse lasts `T` but has bandwidth
`B`, with `BT ≫ 1` possible. Its matched filter delays the early
frequencies and advances the late ones so that all emerge together,
squeezing the chirp into a click about `1/B` wide. This **pulse
compression** ([Chapter 6](06-pulse-compression.md)) gives the energy of a long pulse and the
resolution `c/(2B)` of a short one; the **time–bandwidth product** `BT`
is the compression ratio.

**Example 1.14** (A chirp squeezed into a click). Generate a chirp of
`B = 1 MHz` and `T = 100 μs` with `lfm_chirp`, measure its frequency with
`instantaneous_frequency`, compress it with `pulse_compress` and measure
the result with `compressed_pulse_metrics`:

```text
--- Example 1.14: A chirp squeezed into a click
  linear FM pulse: B = 1 MHz, T = 100 us, time-bandwidth product BT = 100
  instantaneous frequency sweeps -499.0 kHz -> +499.0 kHz
  compressed: peak |y| = 1000.0 (= number of samples), 3-dB width 0.885 us, i.e. 132.6 m
```

The frequency sweeps the 1 MHz band (measured between samples, hence
499 kHz at the ends). The peak,
1000, is the number of unit samples: the filter gathered the whole energy
of the 100 μs pulse. The half-power width, 0.885 μs, is `0.886/B`, the
plain 1 μs pulse's spectral width turned into time, or 132.6 m, against
15 km for the uncompressed pulse. In the language of the uncertainty
principle the chirp sits far above the minimum, as does the chirped,
spreading Gaussian of the quantum mechanics book, §3.3.3; a radar
engineer welcomes that excess.

#### Exercises

**Exercise 1.16.** A solid-state radar sends a 100 μs chirp sweeping
1 MHz. What is its compression ratio and its blind zone? Why does
compression not shrink the blind zone?

<details><summary>Answer</summary>

`BT = 100`. The blind zone is set by the time the transmitter is on,
`cT/2 = 14.99 km`: the receiver still cannot listen while the pulse goes
out. Such radars add a short "fill" pulse to cover near ranges.

</details>

**Exercise 1.17.** Why not simply make the pulse shorter and its peak
power higher until the energy is enough and the resolution fine?

<details><summary>Hint</summary>

Consider what limits peak power: the voltage a tube or transistor can
stand, arcing in the waveguide at high fields, the power supply, and
detectability by others. Average power is the same either way. Compare
Example 1.14, which reaches 1 MHz of bandwidth at a hundredth of the peak
power.

</details>

