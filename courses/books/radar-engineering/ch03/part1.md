# Chapter 3 — Targets and Radar Cross Section

The radar equation of [Chapter 1](01-radar-equation.md#13-the-radar-equation) has one term that belongs to the target
rather than to the radar: the radar cross section `σ`. Power, gain,
wavelength, noise figure and losses are chosen by the engineer. The cross
section belongs to the aircraft, ship, car, raindrop or calibration sphere
at the far end of the path. The same object can be large at one frequency
and small at another, bright nose-on and nearly invisible a few degrees
off, steady for a millisecond and different on the next scan. This
chapter is about that one number.

Think of shouting in a canyon. How loud the echo is depends on your voice
and the distance, but also on what the sound hits. A cliff face square to
you sends back a loud echo, a rounded boulder a weak one, a field of loose
rocks a mumble that changes as you step sideways. Radar cross section is
the loudness of the echo with the voice and the distance divided out.

The chapter works through three kinds of target. The conducting sphere,
solved exactly by the Mie series, shows the Rayleigh, resonance and
optical regimes. The flat plate and the corner reflector follow from the
antenna theory of [Chapter 2](02-antennas-propagation.md#22-the-far-field-is-a-fourier-transform) and explain flashes and calibration targets.
The complex target, an aircraft or a car, has an echo that is a random sum
of phasors; Swerling's models describe it, and the chapter ends with what
that randomness costs in signal-to-noise ratio, and when it helps.

After this chapter you can convert between field ratios, square metres and
dBsm, evaluate the Mie series with `radar.sphere_rcs_normalized`, size
plates and calibration reflectors, and find the mean SNR a fluctuating
target needs, borrowing the threshold of
[Chapter 4](04-noise-detection.md#432-the-threshold-and-the-marcum-q-function).
The trihedral returns in SAR, [Chapter 12](12-fmcw-sar.md#123-synthetic-aperture-radar-resolution-from-motion).

## 3.1 What Radar Cross Section Measures

A radar never measures a target's size, only how much power comes back.
The radar cross section turns that power into an area.

### 3.1.1 The Definition

The definition separates the target from the radar by comparing scattered
and incident power densities.

#### Power Density In, Power Density Out

A wave travels from the radar and reaches the target with power density
`S_i` (W/m²). The target scatters some of it, and at distance `R` the
scattered wave has power density `S_s` back at the radar. Imagine a
fictitious target that intercepts the power falling on an area `σ`, that
is `σ S_i` watts, and reradiates all of it equally in every direction. At
distance `R` that power is spread over a sphere of area `4πR²`, so

    S_s = σ S_i / (4πR²),     σ = 4πR² S_s/S_i.

The *radar cross section* (RCS) is the area of the isotropic scatterer that
would return the observed density. For a plane wave the power density is
`|E|²/(2η₀)`, with `η₀ ≈ 377 Ω` the impedance of free space, so the ratio
of densities is the ratio of squared field amplitudes. Taking the limit of
large `R` removes the near-field terms that fall faster than `1/R`:

    σ = lim_{R→∞} 4πR² |E_s|²/|E_i|²   (m²).

The factor `4πR²` cancels the spreading of the scattered wave, so `σ` does
not depend on range; the ratio of fields cancels the radar's power and
gain; the limit restricts the definition to the far field, where `|E_s|`
falls as exactly `1/R`. What remains describes the target alone, for one
frequency, one aspect and one polarization. For a *monostatic* radar, the
case of this book, transmitter and receiver share one site and the
observation direction is straight back.

The word "isotropic" is where intuition first goes wrong. A flat plate
sends nearly all its scattered power into a narrow beam, like a mirror. A
target that concentrates its scattered power towards the radar has an RCS
much larger than its physical area; one that sends it elsewhere, much
smaller.

**Example 3.1** (Equivalent isotropic area). An isotropic scatterer of
`σ = 1 m²` at 10 km returns a density ratio `σ/(4πR²)`. A 1 m × 1 m metal
plate seen face-on at 10 GHz intercepts the power on its 1 m², but
reradiates it with the gain of a 1 m² aperture antenna, `G = 4πA/λ²`
([§3.3.1](#331-the-flat-plate-as-an-antenna) derives this). Its cross section is the intercepted area
times that gain:

@@OUT 3.1@@

The isotropic target's density ratio is −90.99 dB: 10 log₁₀ of the power
ratio, and equally 20 log₁₀ of the field ratio `|E_s|/|E_i|`. The plate
collects only 1 m², but its "antenna" has 41.46 dBi of gain, so it looks
like an isotropic scatterer of about 14,000 m². Its far field begins at
`2D²/λ ≈ 67 m`, so an indoor range that measures it must create a plane
wave artificially.

#### Decibels Square Metres and the Radar Equation

Cross sections span insects to ships, so they are quoted in decibels
relative to one square metre:

    σ_dBsm = 10 log₁₀(σ / 1 m²).

A 1 m² target is 0 dBsm, 100 m² is +20 dBsm and 0.01 m² is −20 dBsm. The
radar equation of [§1.3.1](01-radar-equation.md#131-following-the-power),

    SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L),

is a product, so in decibels it is a sum, and the cross section enters as
one more line of the budget: change the target's RCS by some number of dB
and the SNR changes by the same number of dB. The maximum range,

    R_max = [P_t G² λ² σ / ((4π)³ k T₀ B F L SNR_min)]^{1/4},

grows only as the fourth root of `σ`. A target 10 dB smaller is detected at
`10^{−10/40} = 0.562` of the range: stealth lives on this fourth root,
since cutting an aircraft's RCS by 20 dB shrinks its detection range only
by a factor `100^{1/4} = 3.16`.

**Example 3.2** (Cross section in the radar equation). Take the S-band
surveillance radar of [§1.3.3](01-radar-equation.md#133-the-link-budget-in-decibels): 1 MW peak, 40 dBi, 3 GHz, 1 MHz
bandwidth, 3 dB noise figure and 6 dB losses. Call
`radar.radar_equation_snr` and `radar.max_detection_range` for targets from
+20 to −20 dBsm:

@@OUT 3.2@@

Each 10 dB of `σ` moves the SNR by exactly 10 dB and the range by
`10^{1/4} = 1.778`. A 0.01 m² drone or bird is detected only inside 52 km;
a 100 m² airliner out to 525 km, far beyond the radar's 150 km unambiguous
range ([§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes)),
so its echo folds into the wrong range interval.

#### Exercises

**Exercise 3.1.** A target 5 km away scatters a field `|E_s| = 10⁻⁴ |E_i|`
back towards the radar. What is its RCS in m² and in dBsm?

<details><summary>Answer</summary>

`σ = 4πR²|E_s|²/|E_i|² = 4π (5000)² (10⁻⁴)² = π m² = 3.1416 m²`, which
is 4.97 dBsm. The field ratio is −80 dB as 20 log₁₀ of a field ratio, and
the same −80 dB as 10 log₁₀ of the density ratio.

</details>

**Exercise 3.2.** For the radar of Example 3.2, at what range does a
−10 dBsm target reach the 13.2 dB SNR of [§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range)?

<details><summary>Answer</summary>

`R_max` scales as `σ^{1/4}`, so `165.89 km × 0.1^{1/4} = 93.29 km`, the
−10 dBsm row of the table.

</details>

### 3.1.2 What Radar Cross Section Depends On

A cross section is a function, not a number: `σ(f, aspect, polarization)`.
What matters is the target's size measured in wavelengths.

#### Wavelength, Aspect and Polarization

*Frequency.* A plate's cross section `4πA²/λ²` grows as `f²`, 20 dB per
decade, while a small sphere's falls as `λ⁻⁴` ([§3.2](#32-the-conducting-sphere)). No single
exponent holds for every target.

*Aspect.* The *aspect* is the direction from which the target is seen. A
plate seen face-on is a mirror pointing at the radar; tilted by a degree,
its echo drops by tens of dB. A sphere's RCS does not depend on aspect at
all, which is why spheres are used for calibration.

*Polarization.* A target can return the polarization it receives (HH,
VV) or convert part of it (HV, VH). A sphere or a face-on plate returns no
cross-polarized field in backscatter; a dihedral tilted at 45° converts H
into V almost completely. This book uses co-polarized cross sections.

**Example 3.3** (One plate in three bands). The 1 m² plate face-on at
3 GHz (the S-band surveillance radar), 10 GHz (X-band SAR) and 77 GHz (an
automotive sensor), from `radar.flat_plate_rcs`:

@@OUT 3.3@@

Going from 3 GHz to 77 GHz adds 28.19 dB, `20 log₁₀(77/3)`, because the
plate is 659 times larger in square wavelengths.

#### Electrical Size and Scale Models

Maxwell's equations in vacuum contain no length scale. Multiply every
dimension of a perfectly conducting target and the wavelength by `s`, and
the field pattern is the same pattern drawn on a larger sheet; the
scattered field at `sR` equals the small problem's field at `R`, so

    σ(s·geometry, s·λ) = s² σ(geometry, λ).

Dividing by a physical area removes the `s²`, so for the sphere `σ/πa²`
depends only on the *electrical size*

    ka = 2πa/λ,

the circumference in wavelengths. One curve `σ/πa²` against `ka`, which
`radar.sphere_rcs_normalized(ka)` returns, describes every conducting
sphere at every frequency. RCS ranges use the same law to measure scale
models: a 1:10 model at ten times the frequency is exactly 20 dB below
full scale.

**Example 3.4** (Scale models). Compare a 1 m sphere at 300 MHz with a
10 cm sphere at 3 GHz, and a tilted 2 m × 1 m plate at 5 GHz with a 1:10
model at 50 GHz:

@@OUT 3.4@@

The two spheres share `ka = 6.2875` and the normalized value 1.00798, and
their areas differ by exactly `s² = 100`; the plate model is exactly
20 dB below full scale.

#### Size Is Not Cross Section

Four objects that each present about one square metre make the point.

**Example 3.5** (One square metre, many cross sections). At 10 GHz, a
1 m × 1 m plate head-on and tilted by 2° and 30° about one edge
(`radar.rect_plate_rcs`), and a sphere whose shadow, `πa²`, is 1 m²:

@@OUT 3.5@@

The answers span 42 dB, though every object intercepts about a square
metre. Head-on the plate focuses its echo straight back; at 2° only its
sidelobes reach the radar; at its first null, 0.859°, physical optics
gives no echo at all. The sphere returns its shadow area, 0.9995 m², from
every direction. Stealth shaping exploits this: facets angled away from
likely radar directions give a small RCS almost everywhere, at the price
of brief flashes.

#### Exercises

**Exercise 3.3.** A 1:20 scale model of an aircraft is measured at
200 GHz and shows −20 dBsm at some aspect. What is the full-scale cross
section at 10 GHz and the same aspect?

<details><summary>Answer</summary>

`s = 20`, so the full-scale RCS is `s² = 400` times larger:
`−20 + 20 log₁₀ 20 = −20 + 26.02 = +6.02 dBsm`. The program checks the
`s²` law on spheres of 10 cm at 20 GHz and 2 m at 1 GHz.

</details>

**Exercise 3.4.** Explain in one paragraph how an object can have an RCS
larger than its physical area, and give an object whose RCS is smaller
than its area from almost every direction.

<details><summary>Answer</summary>

The RCS compares the target with an isotropic scatterer. A target that
focuses its scattered power towards the radar (a face-on plate, a corner
reflector) sends far more density than an isotropic scatterer of its own
area. A plate seen from any other direction sends its mirror beam
elsewhere, so its RCS is below its area from almost every direction (the
30° row of Example 3.5: 0.77 m²).

</details>