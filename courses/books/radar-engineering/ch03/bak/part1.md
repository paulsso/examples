# Chapter 3 — Targets and Radar Cross Section

The radar equation of Chapter 1 has one term that belongs to the target
rather than to the radar: the radar cross section `σ`. Every other factor
(power, gain, wavelength, noise figure, losses) is chosen by the engineer
and printed on a data sheet. The cross section is not. It belongs to the
aircraft, the ship, the car, the raindrop or the calibration sphere at the
far end of the path. The same object can be a large target at one
frequency and a small one at another. It can be bright when seen nose-on
and nearly invisible a few degrees off, and steady for a millisecond, then
different on the next scan. This chapter is about that one number: what it
means, how it is computed for shapes simple enough to solve exactly, and
how a radar copes when it fluctuates.

Think of shouting in a canyon. How loud the echo is depends on your voice
and the distance, which the radar equation accounts for, but also on what
the sound hits. A flat cliff face square to you sends back a loud, clear
echo. A rounded boulder sends back a weak one, and a field of loose rocks a
mumble that changes as you step sideways. Radar cross section is the
number that says how loud the echo is, with the voice and the distance
divided out.

The chapter works through three kinds of target. The first is the
perfectly conducting sphere, whose cross section is known exactly at every
frequency from the Mie series. It shows the three regimes of scattering
(Rayleigh, resonance and optical) and why a small object's echo collapses
as the fourth power of frequency. The second is the flat plate and the
corner reflector. They are large, simple shapes whose echoes follow from
the antenna theory of Chapter 2, and they explain why flat surfaces flash
and why corner reflectors are the standard calibration targets. The third
is the complex target, an aircraft or a car made of many scattering
centres, whose echo is a random sum of phasors. Swerling's models describe
that randomness, and the chapter ends by working out what it costs in
signal-to-noise ratio, and when it helps.

After this chapter you can convert between field ratios, square metres and
dBsm; evaluate the Mie series with `radar.sphere_rcs_normalized` and say
which region a target is in; compute the cross section of plates and
trihedrals at any frequency and size a calibration reflector; and find the
mean SNR a fluctuating target needs for a given probability of detection.
Detection theory proper is the subject of Chapter 4; this chapter borrows
its threshold and its steady-target result, and Chapter 4 then derives
them in full. The trihedral returns in Chapter 12 as the reference target
of SAR images, and the pulse-to-pulse fluctuations of Section 3.4 return
in Chapter 9, where clutter is treated as a target that fluctuates
everywhere at once.

## 3.1 What Radar Cross Section Measures

A radar never measures a target's size. It measures how much power comes
back. The radar cross section turns that power into an area, and this sub
chapter defines the area precisely, shows how it enters the radar
equation, and lists the things it depends on.

### 3.1.1 The Definition

The definition has to separate the target from the radar. It does so by
comparing the scattered power density with the incident one and correcting
for the spreading of the scattered wave on its way back.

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

Each part of this formula has a job. The factor `4πR²` cancels the
spreading of the scattered wave, so `σ` does not depend on how far away the
radar is. The ratio of fields cancels the radar's power and gain, so `σ`
does not depend on the radar either. The limit says that the definition is
for the far field. There the scattered wave looks locally like a plane wave
from a point source, and `|E_s|` falls as exactly `1/R`. What remains
describes the target alone, for one frequency, one direction of incidence,
one direction of observation and one polarization. For a *monostatic*
radar, the case of this book, transmitter and receiver are in the same
place and the observation direction is straight back towards the source.

The word "isotropic" is where intuition first goes wrong. A real target
does not reradiate equally in all directions. A flat plate sends nearly
all of its power into a narrow beam, like a mirror. The cross section asks
how big an *isotropic* scatterer would have to be to send the same density
towards the radar. A target that concentrates its scattered power towards
the radar therefore has an RCS much larger than its physical area, and one
that sends its power elsewhere has an RCS much smaller.

**Example 3.1** (Equivalent isotropic area). An isotropic scatterer of
`σ = 1 m²` at 10 km returns a density ratio `σ/(4πR²)`. A 1 m × 1 m metal
plate seen face-on at 10 GHz intercepts the power on its 1 m², but
reradiates it with the gain of a 1 m² aperture antenna, `G = 4πA/λ²`
(Section 3.3 derives this). Its cross section is the intercepted area
times that gain:

@@OUT 3.1@@

The isotropic target's density ratio is −90.99 dB. This is a ratio of
power densities, so it is 10 log₁₀ of the power ratio, and equally
20 log₁₀ of the field-amplitude ratio `|E_s|/|E_i|`. The plate collects
only 1 m², but its "antenna" has a gain of 41.46 dBi, so it looks like an
isotropic scatterer of about 14,000 m². The definition's limit matters
here: the far field of a 1 m plate at 3 cm wavelength begins at
`2D²/λ ≈ 67 m`. A compact range that measures RCS indoors must either be
larger than that or create a plane wave artificially.

#### Decibels Square Metres and the Radar Equation

Cross sections span an enormous range, from insects to ships, so they are
quoted in decibels relative to one square metre:

    σ_dBsm = 10 log₁₀(σ / 1 m²).

A 1 m² target is 0 dBsm, 100 m² is +20 dBsm and 0.01 m² is −20 dBsm. The
radar equation of Chapter 1,

    SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L),

is a product, so in decibels it is a sum, and the cross section enters as
one more line of the budget: change the target's RCS by some number of dB
and the SNR changes by the same number of dB. The maximum range,

    R_max = [P_t G² λ² σ / ((4π)³ k T₀ B F L SNR_min)]^{1/4},

grows only as the fourth root of `σ`. A target 10 dB smaller is detected at
`10^{−10/40} = 0.562` of the range, and stealth design lives on this
fourth root. Reducing an aircraft's RCS by 20 dB, a factor of 100, shrinks
the range at which a given radar detects it only by a factor of
`100^{1/4} = 3.16`.

**Example 3.2** (Cross section in the radar equation). Take the S-band
surveillance radar of Chapter 1: 1 MW peak, 40 dBi, 3 GHz, 1 MHz
bandwidth, 3 dB noise figure and 6 dB losses. Call
`radar.radar_equation_snr` and `radar.max_detection_range` for targets from
+20 to −20 dBsm:

@@OUT 3.2@@

Each 10 dB step of `σ` moves the SNR at 100 km by exactly 10 dB and the
maximum range by a factor `10^{1/4} = 1.778`. The program checks both
against the 1 m² row: the SNR column is 21.99 dB plus the dBsm column, and
the range column is 165.89 km times `σ^{1/4}`. A 0.01 m² target, a small
drone or a bird, is barely above the noise at 100 km and is detected only
inside 52 km. The same radar sees a 100 m² ship or airliner out to 525 km,
far beyond its 150 km unambiguous range (Chapter 1), so its echo folds
back into the wrong range interval.

#### Exercises

**Exercise 3.1.** A target 5 km away scatters a field `|E_s| = 10⁻⁴ |E_i|`
back towards the radar. What is its RCS in m² and in dBsm?

<details><summary>Answer</summary>

`σ = 4πR²|E_s|²/|E_i|² = 4π (5000)² (10⁻⁴)² = π m² = 3.1416 m²`, which
is 4.97 dBsm. The field ratio is −80 dB as 20 log₁₀ of a field ratio, and
the same −80 dB as 10 log₁₀ of the density ratio.

</details>

**Exercise 3.2.** For the radar of Example 3.2, at what range does a
−10 dBsm target reach the 13.2 dB SNR of Chapter 1?

<details><summary>Answer</summary>

`R_max` scales as `σ^{1/4}`, so `165.89 km × 0.1^{1/4} = 93.29 km`, the
−10 dBsm row of the table.

</details>

**Exercise 3.3.** Why must the definition take the limit `R → ∞`? What
goes wrong if `σ` is computed from fields measured at a distance
comparable to the target's size?

<details><summary>Answer</summary>

Near the target the scattered field contains terms that fall as `1/R²` and
`1/R³` (the near field) and the contributions from different parts of the
target arrive with phase differences that still depend on `R`. Then
`4πR²|E_s|²/|E_i|²` changes with `R`, and the quantity is not a property of
the target alone. Only beyond about `2D²/λ`, for a target of size `D`, do
the path differences across the target stop changing with `R`, and the
product settles to a constant.

</details>

### 3.1.2 What Radar Cross Section Depends On

A cross section is a function, not a number: `σ(f, aspect, polarization)`.
This section takes the arguments one at a time and shows that the
combination that matters is the size of the target measured in
wavelengths.

#### Wavelength, Aspect and Polarization

*Frequency.* The same plate that scatters like a large antenna at 10 GHz
is a small antenna at 300 MHz. The gain of an aperture of area `A` is
`4πA/λ²`, so the plate's cross section `4πA²/λ²` grows as `f²`, 20 dB per
decade of frequency. A small sphere goes the other way at low frequency:
its cross section falls as `λ⁻⁴` (Section 3.2). No single exponent holds
for every target or every frequency.

*Aspect.* The *aspect* is the direction from which the target is seen,
usually given as azimuth and elevation angles in the target's own
coordinates. A plate seen face-on is a mirror pointing at the radar.
Tilted by a degree, its mirror beam misses the radar and the echo drops by
tens of dB. A sphere is the one shape whose RCS does not depend on aspect
at all, which is why spheres are used for calibration.

*Polarization.* The electric field of the radar wave points in a
direction, say horizontal (H) or vertical (V). The target can return a
field with the same polarization (co-polarized, HH or VV) or turn part of
it into the other (cross-polarized, HV or VH). A sphere or a flat plate
face-on returns no cross-polarized field. A dihedral (two plates at right
angles) tilted at 45° about the line of sight converts H into V almost
completely. Polarimetric radars measure all four combinations, a 2 × 2
scattering matrix, and use the differences to classify targets. This book
uses co-polarized cross sections throughout.

**Example 3.3** (One plate in three bands). The 1 m² plate face-on at
3 GHz (the S-band surveillance radar), 10 GHz (X-band SAR) and 77 GHz (an
automotive sensor), from `radar.flat_plate_rcs`:

@@OUT 3.3@@

Going from 3 GHz to 77 GHz adds 28.19 dB, `20 log₁₀(77/3)`, because the
plate is `(77/3)² = 659` times larger in square wavelengths. The column
`A/λ²` is the plate's area in square wavelengths, and it is the quantity
that controls the physics. All three cases satisfy `A ≫ λ²`, the condition
for the formula to hold. The automotive sensor sees a road sign or the
back of a truck as an enormous mirror; Example 3.16 shows how narrow its
flash is.

#### Electrical Size and Scale Models

Maxwell's equations in vacuum contain no length scale. If every dimension
of a perfectly conducting target is multiplied by `s` and the wavelength
is multiplied by `s` as well, the field pattern is the same pattern, drawn
on a larger sheet. Fields at corresponding points are equal, and the
scattered field at a distance `sR` equals the field at `R` in the small
problem, so `4π(sR)²|E_s|²/|E_i|²` is `s²` times as large:

    σ(s·geometry, s·λ) = s² σ(geometry, λ).

Dividing by a physical area removes the `s²`. For the sphere this means
`σ/πa²` depends on `a` and `λ` only through the *electrical size*

    ka = 2πa/λ,

the circumference measured in wavelengths. One curve `σ/πa²` against `ka`
describes every conducting sphere at every frequency, and it is exactly
what `radar.sphere_rcs_normalized(ka)` returns. Scaling is also an
engineering tool: RCS ranges measure scale models of aircraft and ships at
proportionally higher frequencies. A 1:10 model is measured at ten times
the frequency, and the full-scale cross section is the model's plus 20 dB.
The materials must scale too, which for a perfect conductor is automatic.

**Example 3.4** (Scale models). Compare a 1 m sphere at 300 MHz with a
10 cm sphere at 3 GHz, and a tilted 2 m × 1 m plate at 5 GHz with a 1:10
model at 50 GHz:

@@OUT 3.4@@

The two spheres have the same `ka = 6.2875` and the same normalized cross
section 1.00798. Their areas differ by `s² = 100`, exactly. The plate
pattern scales the same way: the model at ten times the frequency and the
same tilt angle is exactly 20 dB below full scale.

#### Size Is Not Cross Section

The two previous topics already show that the cross section of an object
is not its area. The next example makes the point with four objects that
each present roughly one square metre to the radar.

**Example 3.5** (One square metre, many cross sections). At 10 GHz, a
1 m × 1 m plate head-on and tilted by 2° and 30° about one edge
(`radar.rect_plate_rcs`), and a sphere whose shadow, `πa²`, is 1 m²:

@@OUT 3.5@@

The four answers span 42 dB, a factor of 18,000, yet every object
intercepts about a square metre of the incident wave. Head-on, the plate
focuses its echo straight back. At 2° the mirror beam points away and only
its sidelobes reach the radar, and at the first null, 0.859°, the
physical-optics model gives no echo at all. The sphere, by contrast,
returns exactly its geometrical shadow area, 0.9995 m², from every
direction. This is the root of stealth shaping: an aircraft built of flat
facets angled away from likely radar directions has a small RCS from
almost everywhere, at the price of brief flashes from a few angles.

#### Exercises

**Exercise 3.4.** A 1:20 scale model of an aircraft is measured at
200 GHz and shows −20 dBsm at some aspect. What is the full-scale cross
section at 10 GHz and the same aspect?

<details><summary>Answer</summary>

`s = 20`, so the full-scale RCS is `s² = 400` times larger:
`−20 + 20 log₁₀ 20 = −20 + 26.02 = +6.02 dBsm`. The program checks the
`s²` law on spheres of 10 cm at 20 GHz and 2 m at 1 GHz.

</details>

**Exercise 3.5.** Explain in one paragraph how an object can have an RCS
larger than its physical area, and give an object whose RCS is smaller
than its area from almost every direction.

<details><summary>Answer</summary>

The RCS compares the target with an isotropic scatterer. A target that
focuses its scattered power towards the radar (a plate face-on, a corner
reflector) sends a density far larger than an isotropic scatterer of its
own area would, so its equivalent area is larger. A flat plate seen from
any direction other than face-on sends its mirror beam elsewhere: its
RCS is smaller than its area from almost every direction, as the 30° row
of Example 3.5 shows (0.77 m² against 1 m², and far less at other angles
near its nulls).

</details>

**Exercise 3.6.** A conducting sphere is seen by an HH radar and a VV
radar. Do they measure different cross sections? Does the answer change
for a cross-polarized (HV) receiver?

<details><summary>Answer</summary>

No and yes. The sphere is symmetric about the line of sight, so rotating
the polarization about that line changes nothing: HH and VV are equal.
In exact backscatter the field returned by a sphere has the polarization
of the incident field, so an HV receiver measures zero. Polarimetric
radars use this: a strong cross-polarized echo means the target is not
sphere-like (a dihedral, vegetation, a rough surface).

</details>
