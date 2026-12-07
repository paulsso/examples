## 1.4 Detection Range and Its Limits

Turned around, the radar equation gives the range at which the SNR falls
to the minimum a detector needs: the **maximum detection range**, the
number most often quoted for a radar. This sub chapter derives it, shows
how little more power buys, and ends where the simple picture misleads.

### 1.4.1 The Fourth-Power Law of Range

The SNR falls as `R⁻⁴`, and everything distinctive about radar range
follows from that exponent.

#### Two Inverse Squares

A one-way radio link suffers one inverse-square spreading, so its
received power falls as `R⁻²`. A radar suffers two, because the target is
not a mirror returning the beam intact but a scatterer that becomes a new,
weak source ([§1.3.1](01-radar-equation.md#131-following-the-power)). In
decibels,

    SNR(R) = SNR(R₀) − 40 log₁₀(R/R₀),

a line of slope −40 dB per decade on a logarithmic range axis. Doubling
the range costs `40 log₁₀ 2 = 12.04 dB`, a factor of 16, where a one-way
link pays 6.02 dB. With a torch and a mirror ball: at twice the distance
the ball receives four times less light, and its glint, spreading back,
arrives four times weaker again.

**Example 1.23** (SNR against range: 40 dB per decade). Evaluate
`radar_equation_snr` for the S-band radar from 10 to 1000 km in one
vectorized call, checking each value against
`SNR(100 km) − 40 log₁₀(R/100 km)`:

```text
--- Example 1.23: SNR against range: 40 dB per decade
  R =     10 km   SNR =  +61.99 dB
  R =     50 km   SNR =  +34.03 dB
  R =    100 km   SNR =  +21.99 dB
  R =    150 km   SNR =  +14.95 dB
  R =    200 km   SNR =   +9.95 dB
  R =    300 km   SNR =   +2.91 dB
  R =   1000 km   SNR =  -18.01 dB
  doubling the range (100 -> 200 km) costs 12.04 dB; one decade costs 40.00 dB
  a one-way (R^-2) link would pay 6.02 dB per doubling
```

Between 10 and 1000 km the SNR spans 80 dB, a factor of `10⁸`; the
notebook plots the line with the 13.2 dB requirement crossing it.

#### The Maximum Detection Range

A detector declares a target when the SNR exceeds `SNR_min`. Setting
`SNR(R) = SNR_min`,

    R_max = [ P_t G² λ² σ / ((4π)³ k T₀ B F L SNR_min) ]^{1/4}.

The module's `max_detection_range` evaluates the bracket as the SNR at
1 m over `SNR_min`:

```python
    snr_at_1m = radar_equation_snr(peak_power, gain_db, frequency, rcs, 1.0, bandwidth,
                                   noise_figure_db, losses_db, temperature)
    return (snr_at_1m / from_db10(snr_required_db)) ** 0.25
```

From any range `R₀` with known SNR, the ratio of SNRs is the fourth power
of the ratio of ranges, so

    R_max = R₀ · 10^{(SNR(R₀) − SNR_min)/40}     (SNRs in dB).

Every 40 dB of surplus is a factor of ten in range. `SNR_min` comes from
detection theory ([Chapter 4](04-noise-detection.md)): noise alone sometimes crosses a threshold (a
**false alarm**) and a weak echo sometimes stays below it (a **missed
detection**). Fixing the false-alarm probability `P_fa` sets the
threshold, and the SNR then sets the detection probability `P_d`. A common
specification, `P_d = 0.9` at `P_fa = 10⁻⁶` for a steady target, needs
about 13.2 dB, from the statistics of a sine wave in noise (Rice 1945;
Marcum 1960).

**Example 1.24** (The maximum detection range). Compute `R_max` for
13.2 dB with `max_detection_range`, from the 100 km SNR, and by bisection
on `SNR(R) = 13.2 dB`, and ask the module's detection theory for the
exact requirement:

```text
--- Example 1.24: The maximum detection range
  steady target, P_d = 0.9 at P_fa = 1e-6 needs 13.18 dB (Chapter 4); the course uses 13.2 dB
  closed form   R_max = 165.89 km
  R0 10^((SNR(R0) - 13.2)/40) with R0 = 100 km: 165.89 km
  bisection on SNR(R) = 13.2 dB: 165.89 km
  unambiguous range at PRF 1 kHz: 149.90 km
  at exactly 13.2 dB the module's detection_probability gives P_d = 0.9021
```

All three give 165.89 km. `required_snr_db(0.9, 1e-6)` is 13.18 dB; the
course's rounded 13.2 dB gives `P_d = 0.902`. The line before last is a
warning taken up in
[§1.4.3](01-radar-equation.md#143-where-intuition-fails): the radar
detects targets beyond the range it can measure unambiguously.

#### Exercises

**Exercise 1.26.** At what range does the SNR on 1 m² fall to 0 dB? What
is the range for `P_d = 0.5` at `P_fa = 10⁻⁶`, which needs 11.24 dB
(`required_snr_db(0.5, 1e-6)`)?

<details><summary>Answer</summary>

`100 km × 10^{21.99/40} = 354.7 km` for 0 dB, and
`100 km × 10^{(21.99 − 11.24)/40} = 185.68 km` for `P_d = 0.5`. A coin-toss
detection buys only 12 % more range than 90 %: the requirement changes by
2 dB, the range by its fortieth.

</details>

**Exercise 1.27.** Derive `R_max = R₀ 10^{(SNR(R₀) − SNR_min)/40}`, and
explain the slope of −40 dB per decade.

<details><summary>Answer</summary>

All factors but `R⁻⁴` are equal at `R₀` and `R_max`, so
`SNR(R₀)/SNR_min = (R_max/R₀)⁴`; take `10 log₁₀`. A decade of range is
`10⁴` in `R⁴`, which is 40 dB.

</details>

### 1.4.2 Trading the Parameters

Every factor in the bracket enters the range only as its fourth root.

#### The Tyranny of the Fourth Root

Doubling the transmitter power adds `2^{1/4} = 1.19`, 19 % more range;
sixteen times the power doubles it. The antenna does better because its
gain enters squared, `R_max ∝ G^{1/2}`: doubling the dish's area adds 41 %,
doubling its diameter doubles the range. Lowering the noise figure by
2 dB is worth 58 % more transmitter power, and a target ten times smaller
is seen at 56 % of the range. A factor of ten in any parameter
changes the range by only 1.78.

**Example 1.25** (What each change buys). Recompute `R_max` for 13.2 dB
with one parameter changed at a time, checking each ratio against the
fourth root:

```text
--- Example 1.25: What each change buys
  baseline                             R_max =  165.89 km  (x 1.0000)
  peak power x 2 (+3.01 dB)            R_max =  197.28 km  (x 1.1892)
  peak power x 16 (+12.04 dB)          R_max =  331.78 km  (x 2.0000)
  gain +3.01 dB (dish area x 2)        R_max =  234.60 km  (x 1.4142)
  gain +6.02 dB (dish diameter x 2)    R_max =  331.78 km  (x 2.0000)
  noise figure 3 dB -> 1 dB            R_max =  186.13 km  (x 1.1220)
  target 0.1 m^2 (-10 dBsm)            R_max =   93.29 km  (x 0.5623)
  bandwidth / 10 (tau = 10 us)         R_max =  295.00 km  (x 1.7783)
```

The last line, a 10 μs pulse at
the same peak power, has ten times the energy and reaches 295 km, but
with ten times coarser resolution unless compressed (Exercise 1.29).

#### Frequency, Aperture and Gain

Frequency enters through `λ²`, and its effect depends on what is held
fixed. A dish of diameter `D` and aperture efficiency `η` has gain
`G = η(πD/λ)²` ([Chapter 2](02-antennas-propagation.md)). With the *dish* fixed, `G²λ² ∝ λ⁻²` and
`R_max ∝ f^{1/2}`: a given antenna reaches further at higher frequency.
With the *gain* fixed, `G²λ² ∝ λ²` and `R_max ∝ f^{−1/2}`: the smaller
antenna that gives the same beam at higher frequency catches less echo.
Both are true; they answer different questions. The equation omits that
atmospheric and rain attenuation grow steeply with frequency ([Chapter 2](02-antennas-propagation.md)),
one reason long-range surveillance stays at L- and S-band.

**Example 1.26** (Frequency at fixed dish and at fixed gain). Find the
diameter of a dish with `η = 0.6` giving 40 dBi at 3 GHz, checked with
`gain_from_aperture`, and recompute `R_max` at 1 and 10 GHz with the same
dish and with the same gain:

```text
--- Example 1.26: Frequency at fixed dish and at fixed gain
  40 dBi at 3 GHz with aperture efficiency 0.6 needs a dish of D = 4.107 m (gain_from_aperture: 40.00 dBi)
     1 GHz: same dish (G = 30.46 dBi) R_max =   95.78 km;  same gain R_max =  287.33 km
    10 GHz: same dish (G = 50.46 dBi) R_max =  302.87 km;  same gain R_max =   90.86 km
```

At 10 GHz the 4.1 m dish has 50.46 dBi and reaches `√(10/3) = 1.83` times
further in free space; a 40 dBi antenna at 10 GHz, only 1.2 m across,
reaches `√(3/10) = 0.55` times as far. At 1 GHz the roles reverse.

#### Exercises

**Exercise 1.28.** Show that `R_max ∝ D` for a dish of diameter `D` at
fixed aperture efficiency, and check with the budget.

<details><summary>Answer</summary>

`G = η(πD/λ)²`, so `G² ∝ D⁴` and `R_max ∝ (G²)^{1/4} ∝ D`. Adding 6.02 dB
of gain doubles `R_max` exactly, from 165.89 km to 331.78 km.

</details>

**Exercise 1.29.** Keep the peak power and lengthen the pulse to 10 μs
with a matched 100 kHz receiver. Find `R_max` and the range resolution.
What would pulse compression to 1 MHz bandwidth give?

<details><summary>Answer</summary>

The bandwidth falls by 10 dB, so the SNR rises by 10 dB and `R_max` by
`10^{10/40}`, to 295.00 km; the resolution coarsens to 1499.0 m. With
compression to 1 MHz the matched filter still collects the whole energy,
so the range stays 295.00 km while the resolution returns to 149.9 m
([Chapter 6](06-pulse-compression.md)).

</details>

**Exercise 1.30.** Which buys more range: twice the transmitter power, or
an amplifier that lowers the noise figure from 3 dB to 1 dB? What else
matters?

<details><summary>Answer</summary>

`×1.189` against `×1.122`, so the transmitter wins on range, but it
doubles prime power and heat and may cost far more. Cost, weight, power
and reliability usually decide.

</details>

### 1.4.3 Where Intuition Fails

Two intuitions remain to be corrected: that a radar can range everything
it detects, and that the single-pulse equation is the whole story.

#### Detecting What You Cannot Range

The maximum detection range depends on power, antenna, noise and target;
the unambiguous range on the PRF alone. Nothing ties them together. The
S-band radar detects 1 m² out to 165.89 km but ranges unambiguously only
to 149.90 km at 1 kHz, so targets in between are detected and folded.
Worse, a processor that believes the apparent range `R_app` will infer an
RCS from the radar equation at that range, `σ_app = σ(R_app/R)⁴`, far too
small.

**Example 1.27** (Detected but misplaced: the apparent RCS). Use the folded
peak of Example 1.7, at 10.103 km and 17.04 dB below the 60 km echo, to
infer the RCS a naive processor would assign, and check that this RCS at
the apparent range gives the SNR of 1 m² at 160 km:

```text
--- Example 1.27: Detected but misplaced: the apparent RCS
  a 1 m^2 target at 160 km appears at 10.103 km; read there, its echo implies
  sigma_app = sigma (R_app/R)^4 = 1.590e-05 m^2 = -47.99 dBsm
  the PRF whose R_u equals R_max: 903.6 Hz
```

A 1 m² aircraft is reported as −47.99 dBsm, smaller than an insect, and
would likely be discarded as clutter, or reported as a phantom close in.
Lowering the PRF to 903.6 Hz so that `R_u = R_max` helps only for 1 m²: a
100 m² aircraft is detected out to `165.89 × 100^{1/4} = 524.59 km` and
folds anyway. Real radars therefore rely on the staggered PRFs of
[§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes).

#### What the Single-Pulse Equation Leaves Out

The equation describes one pulse, in free space, on a steady target, with
losses lumped into `L`. Later chapters relax each assumption:

- **Many pulses.** Adding `n` echoes coherently multiplies signal power by
  `n²` and noise power by `n`, so the SNR grows by `n` and the range by
  `n^{1/4}`. Non-coherent integration gains less ([Chapter 4](04-noise-detection.md)); Doppler
  processing is coherent ([Chapter 8](08-doppler-processing.md)).
- **Atmosphere and earth.** Absorption grows with range, so it cannot be
  a constant in `L`; the earth's curvature hides low targets, and ground
  reflection makes the echo oscillate with range ([Chapter 2](02-antennas-propagation.md)).
- **Fluctuating targets.** RCS changes with aspect, and a fluctuating
  target needs more average SNR for the same `P_d` ([Chapter 3](03-radar-cross-section.md)).
- **Clutter.** Echoes from ground, sea and rain often exceed the noise;
  the remedies are Doppler filtering and adaptive thresholds ([Chapters 8](08-doppler-processing.md)
  and [9](09-cfar-clutter.md)).

**Example 1.28** (What the single-pulse equation leaves out). Compute
`R_max` with 10 and 100 pulses integrated coherently, and with a one-way
attenuation of 0.01 dB/km, which has no closed form and which the
module's `max_detection_range_attenuated` ([Chapter 2](02-antennas-propagation.md)) solves; the program
checks it by bisection:

```text
--- Example 1.28: What the single-pulse equation leaves out
    1 pulses added coherently (+ 0.00 dB): R_max =  165.89 km
   10 pulses added coherently (+10.00 dB): R_max =  295.00 km
  100 pulses added coherently (+20.00 dB): R_max =  524.59 km
  atmosphere 0.01 dB/km one way (Chapter 2): R_max = 141.03 km (two-way loss 2.82 dB)
```

Ten coherent pulses reach the 295.00 km of the ten times longer pulse of
Example 1.25 without coarsening the resolution. A seemingly negligible
0.01 dB/km costs 2.82 dB at the new maximum range and cuts it by 15 %:
loss that grows with range bites hardest where the SNR is already
marginal.

#### Exercises

**Exercise 1.31.** How many pulses must the S-band radar integrate
coherently to detect 1 m² at 300 km with 13.2 dB?

<details><summary>Answer</summary>

`n ≥ (300/165.89)⁴ = 10.70`, so 11 pulses, an 11 ms dwell at 1 kHz.

</details>

**Exercise 1.32.** A jammer on an aircraft transmits noise towards the
radar. How does the ratio of echo power to jamming power vary with range,
and what does that imply?

<details><summary>Answer</summary>

Echo `∝ R⁻⁴`, jamming `∝ R⁻²` (one-way), so their ratio `∝ R⁻²`, improving
by 6 dB per halving of range. Far away the jammer wins; inside a
**burn-through range** the echo emerges. The asymmetry of
[§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range) is why
even a weak jammer is effective at long range.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill,
  2001.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
  Modern Radar: Basic Principles*, SciTech Publishing, 2010.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
  McGraw-Hill, 2014.
- B. R. Mahafza, *Radar Systems Analysis and Design Using MATLAB*, 3rd
  ed., CRC Press, 2013.
- J. B. Johnson, *Thermal agitation of electricity in conductors*,
  Physical Review, 1928.
- H. Nyquist, *Thermal agitation of electric charge in conductors*,
  Physical Review, 1928.
- H. T. Friis, *Noise figures of radio receivers*, Proceedings of the IRE,
  1944.
