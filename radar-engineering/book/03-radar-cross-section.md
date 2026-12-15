# Chapter 3 — Targets and Radar Cross Section

The radar equation of [Chapter 1](01-radar-equation.md#13-the-radar-equation)
has one term that belongs to the target, not the radar: the radar cross
section `σ`. The same object can be large at one frequency and small at
another, bright nose-on and nearly invisible a few degrees off, steady for
a millisecond and different on the next scan. This chapter is about that
one number.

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

```text
--- Example 3.1: Equivalent isotropic area
isotropic 1 m^2 scatterer at R = 10 km: |E_s|^2/|E_i|^2 = 7.9577e-10 = -90.99 dB
1 m x 1 m plate at 10 GHz: intercepts A = 1 m^2, reradiates with G = 4 pi A/lam^2 = 13982.0 (41.46 dBi)
  sigma = A G = 13982.0 m^2 = 41.46 dBsm;  far field beyond 2D^2/lam = 66.7 m
  effective aperture of a 41.46 dBi antenna at 10 GHz (Chapter 2): 1.000000 m^2 = the plate's area
```

The isotropic target's density ratio is −90.99 dB: 10 log₁₀ of the power
ratio, and equally 20 log₁₀ of the field ratio `|E_s|/|E_i|`. The plate
collects only 1 m², but its "antenna" has 41.46 dBi of gain, so it looks
like an isotropic scatterer of about 14,000 m². Running that gain through
`radar.effective_aperture` returns exactly 1 m²: the plate is a uniform
aperture. Its far field begins at `2D²/λ ≈ 67 m`.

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

```text
--- Example 3.2: Cross section in the radar equation
S-band radar of Chapter 1, R = 100 km:  sigma = 1 m^2 gives SNR 21.99 dB; R_max(13.2 dB) = 165.89 km
  sigma (m^2)   dBsm    SNR at 100 km   R_max (km)
      100.00   +20.0      +41.99 dB       524.59
       10.00   +10.0      +31.99 dB       295.00
        1.00    +0.0      +21.99 dB       165.89
        0.10   -10.0      +11.99 dB        93.29
        0.01   -20.0       +1.99 dB        52.46
```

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

```text
--- Example 3.3: One plate in three bands
  f =    3 GHz  lam =  99.931 mm  A/lam^2 =       100  sigma =  31.00 dBsm
  f =   10 GHz  lam =  29.979 mm  A/lam^2 =      1113  sigma =  41.46 dBsm
  f =   77 GHz  lam =   3.893 mm  A/lam^2 =     65969  sigma =  59.19 dBsm
  77 GHz over 3 GHz: +28.19 dB (20 log10 of the frequency ratio)
```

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

```text
--- Example 3.4: Scale models
sphere a = 1 m at 300 MHz: 3.16666 m^2;  1:10 model a = 10 cm at 3 GHz: 0.0316666 m^2;  ratio 100.000000
2 m x 1 m plate tilted 1.5 deg at 5 GHz: 23.76 dBsm;  1:10 model at 50 GHz: 3.76 dBsm;  difference 20.00 dB
both spheres have ka = 6.2875: sigma/pi a^2 = 1.00798
```

The two spheres share `ka = 6.2875` and the normalized value 1.00798, and
their areas differ by exactly `s² = 100`; the plate model is exactly
20 dB below full scale.

#### Size Is Not Cross Section

Four objects that each present about one square metre make the point.

**Example 3.5** (One square metre, many cross sections). At 10 GHz, a
1 m × 1 m plate head-on and tilted by 2° and 30° about one edge
(`radar.rect_plate_rcs`), and a sphere whose shadow, `πa²`, is 1 m²:

```text
--- Example 3.5: One square metre, many cross sections
10 GHz, objects that each present about 1 m^2:
  plate 1 m x 1 m, head-on                +41.46 dBsm  (1.398e+04 m^2)
  plate 1 m x 1 m, tilted 2 deg           +22.84 dBsm  (192.1 m^2)
  plate 1 m x 1 m, tilted 30 deg           -1.12 dBsm  (0.7734 m^2)
  sphere, pi a^2 = 1 m^2 (a = 56.4 cm)     -0.00 dBsm  (0.9995 m^2)
  plate at its first null, asin(lam/2a) = 0.859 deg: zero (physical optics)
```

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

## 3.2 The Conducting Sphere

The perfectly conducting sphere is the hydrogen atom of radar scattering:
the one target whose cross section is known exactly at every frequency.
Gustav Mie published the solution in 1908, for light scattered by
colloidal gold; radar engineers inherited it unchanged.

### 3.2.1 The Mie Series

The solution expands the incident wave into standing waves of definite
angular pattern and solves the boundary condition for each separately.

#### Multipoles on a Sphere

A plane wave can be written as a sum of *multipoles*: spherical waves with
the angular patterns of a dipole (`n = 1`), a quadrupole (`n = 2`) and so
on. The radial dependence of the `n`th multipole is a *spherical Bessel
function*. The incident wave uses `j_n(x)`, finite at the origin. The
scattered wave uses the *spherical Hankel function*
`h_n = j_n + i y_n`, built with the second solution `y_n`, which behaves at
large `x` as `e^{ix}/x` up to a constant phase: an outgoing spherical
wave. The lowest orders are elementary:

    j₁(x) = sin x/x² − cos x/x,     y₁(x) = −cos x/x² − sin x/x.

For each order there are two families: one whose tangential electric
field on a sphere of radius `r` is proportional to `z_n(kr)`, and one
whose tangential field is proportional to `(1/r) d[r z_n(kr)]/dr`, with
`z_n` either `j_n` or `h_n`. A perfect conductor forces the total
tangential field to vanish at `r = a`: `j_n + c h_n = 0` for the first
family and `[x j_n]′ + c [x h_n]′ = 0` for the second, with `x = ka`. The
scattered amplitudes, up to sign, are the *Mie coefficients*

    a_n = j_n(x)/h_n(x),     b_n = [x j_n(x)]′/[x h_n(x)]′.

Here `a_n` belongs to the magnetic (TE) multipoles and `b_n` to the
electric (TM) ones, the labelling of the course module; Bohren and
Huffman (1983) use the opposite labels. The backscatter sum and the total
cross section are unchanged by the swap.

The coefficients have a property worth seeing. Write `h_n = |h_n| e^{iφ}`;
since `j_n` is the real part of `h_n`, `j_n = |h_n| cos φ` and

    a_n = cos φ · e^{−iφ},     |a_n|² = cos²φ = Re a_n.

The coefficient lies on a circle of diameter 1 in the complex plane, and
so does `b_n`: a lossless sphere can shift the phase of each multipole but
cannot absorb it. (The formulas assume the physicist's `e^{−iωt}`, for
which `h_n` is the outgoing wave. With the engineer's `e^{+iωt}` every
coefficient is conjugated; cross sections do not notice.)

**Example 3.6** (Mie coefficients at ka = 1). The module's private helper
`radar._sphere_mie_terms(ka)` evaluates `j_n`, `y_n` and their derivatives
with `scipy.special.spherical_jn` and `spherical_yn`, using
`[x z_n]′ = z_n + x z_n′`, and returns `n`, `a_n`, `b_n`:

```text
--- Example 3.6: Mie coefficients at ka = 1
ka = 1: n_max = int(x + 4 x^(1/3) + 2) = 7
   n     |a_n|          |b_n|          arg a_n (deg)   arg b_n (deg)
   1   2.1296e-01    5.4030e-01     +77.7042        -57.2958
   2   1.7205e-02    3.0372e-02     +89.0142        -88.2595
   3   5.4115e-04    7.5586e-04     +89.9690        -89.9567
   4   8.9551e-06    1.1409e-05     +89.9995        -89.9993
   5   9.2613e-08    1.1224e-07     +90.0000        -90.0000
   6   6.5775e-10    7.7185e-10     +90.0000        -90.0000
   7   3.4105e-12    3.9123e-12     +90.0000        -90.0000
  |a_n|^2 = Re a_n and |b_n|^2 = Re b_n for every n: yes (to 1e-14)
```

The dipole terms dominate; each further order is smaller by a factor that
grows from about 12 to over 100, and the phases approach ±90°. The
program checks `|a_n|² = Re a_n` for every `n` and checks `a₁` against the
closed forms of `j₁` and `y₁`.

#### Summing the Series

Each multipole contributes a scattered wave, and the backscattered field
is their sum in the direction straight back. The angular functions there
give a factor `(2n + 1)/2` and an alternating sign: multipoles of
successive order point alternately towards and away from the radar.
Normalized by the shadow area `πa²`,

    σ/πa² = (1/x²) |Σ_{n≥1} (−1)ⁿ (2n + 1)(a_n − b_n)|²,     x = ka.

How many terms are needed? By the *localization principle* the multipole
of order `n` corresponds to a ray passing the centre at about
`(n + ½)/k`. For `n > ka` the ray misses the sphere and the coefficients
die off rapidly; a margin of order `x^{1/3}` covers the grazing rays.
Wiscombe (1980) settled on

    n_max = x + 4x^{1/3} + 2,

which the module uses: 7 terms at `ka = 1`, 66 at `ka = 50`.

**Example 3.7** (The Mie series from Rayleigh to optical).
`radar.sphere_rcs_normalized` evaluates the sum for an array of `ka`. The
program checks it against a second implementation that builds `j_n` by
Miller's downward recurrence and `y_n` by upward recurrence (each stable
in its own direction, the stable rewriting of the computational-physics
book, §1.2.2), and repeats the sum with 20 extra terms:

```text
--- Example 3.7: The Mie series from Rayleigh to optical
    ka     sigma/pi a^2    9 (ka)^4     region
   0.050     5.6224e-05    5.625e-05    Rayleigh
   0.100    0.000898337       0.0009    Rayleigh
   0.200      0.0142935       0.0144    Rayleigh
   0.500       0.529576       0.5625    resonance
   1.000        3.63757            9    resonance
   1.028        3.65495        10.05    resonance
   2.000        1.00814          144    resonance
   5.000        1.16884         5625    resonance
  10.000        0.92923        9e+04    optical
  20.000       0.966357     1.44e+06    optical
  50.000       0.995918    5.625e+07    optical
recurrence implementation agrees to 1e-9 (relative) at every ka: yes
20 extra terms change sigma by at most 1.8e-08 (relative, at ka = 50)
```

The implementations agree to 10⁻⁹ at every `ka`, and 20 extra terms change
the result by at most 1.8 × 10⁻⁸. The table already tells the whole story:
`9(ka)⁴` is excellent at `ka = 0.05` and useless by `ka = 1`; near `ka = 1`
the cross section is almost four times the shadow area; by `ka = 50` it is
within half a percent of `πa²`.

#### Backscatter and Total Scattering

The sphere also scatters in every other direction. Integrating the
squared far field over all directions (the cross terms vanish by
orthogonality) gives the *total scattering cross section*

    σ_s/πa² = Q_sca = (2/x²) Σ (2n + 1)(|a_n|² + |b_n|²).

The power removed from the incident wave, the *extinction*, follows from
the *optical theorem*: only in the forward direction can the scattered
wave interfere with the incident one and reduce it, so the forward
amplitude alone fixes it:

    Q_ext = (2/x²) Σ (2n + 1) Re(a_n + b_n).

A lossless sphere absorbs nothing, so extinction equals scattering, term
by term the circle property `|a_n|² = Re a_n`.

**Example 3.8** (Total scattering and the optical theorem).
`radar.sphere_scattering_efficiency` returns `Q_sca`; the program computes
`Q_ext` from the real parts and compares:

```text
--- Example 3.8: Total scattering and the optical theorem
    ka     Q_sca = sigma_s/pi a^2    Q_ext (forward amplitude)
    0.05            2.08458e-05             2.08458e-05
    1.00                2.03586                 2.03586
   10.00                2.06241                 2.06241
  100.00                 2.0081                  2.0081
Q(0.05)/((10/3)(ka)^4) = 1.00060;  Q(100) = 2.0081 (-> 2)
```

The columns agree to 12 digits, as energy conservation demands. At
`ka = 0.05` the total is 1.0006 times the Rayleigh value `(10/3)(ka)⁴`; at
`ka = 100` it is 2.0081. A sphere with a shadow of `πa²` removes *twice*
that power from the incident wave, the extinction paradox of
[§3.2.2](#322-the-three-regions).

#### Exercises

**Exercise 3.5.** How many terms does the module sum at `ka = 50` and at
`ka = 100`? Why does the count grow faster than `ka` itself?

<details><summary>Answer</summary>

`n_max = int(x + 4x^{1/3} + 2)`: 66 at `ka = 50`, 120 at `ka = 100`: one
multipole per ray that hits the sphere, plus `4(ka)^{1/3}` for the grazing
rays, whose band widens slowly with size.

</details>

**Exercise 3.6.** Show from `a_n = j_n/h_n` with real `x` that
`|a_n|² = Re a_n`, and explain why the same identity holds for `b_n`.

<details><summary>Answer</summary>

`a_n = j_n/(j_n + i y_n) = j_n (j_n − i y_n)/(j_n² + y_n²)`, so
`Re a_n = j_n²/(j_n² + y_n²) = |a_n|²`. For `b_n` the same algebra applies
with `j_n, y_n` replaced by the real quantities `[x j_n]′` and `[x y_n]′`,
since `[x h_n]′ = [x j_n]′ + i[x y_n]′`.

</details>

### 3.2.2 The Three Regions

On logarithmic axes the normalized cross section rises with slope 4,
overshoots near `ka = 1`, oscillates and settles on 1. The three parts have
separate physical explanations (Ruck et al. 1970).

#### The Rayleigh Region

For `ka ≪ 1` the incident field is nearly uniform across the sphere. A
uniform electric field induces an electric dipole `p = 4πε₀a³E₀` as the
charges cancel the field inside. A magnetic field is excluded by surface
currents, which form a magnetic dipole `m = −2πa³H₀`, half as strong in
radiated field.

An oscillating dipole radiates a far field proportional to `k²` times its
moment. The electric dipole alone gives a backscattered amplitude
`k²a³E₀/R` and `σ = 4πk⁴a⁶ = 4(ka)⁴ πa²`; the magnetic one half the
amplitude, `(ka)⁴ πa²`. Straight back the two add in phase (forward they
partly cancel), so the amplitude is `3/2` times the electric one:

    σ = (3/2)² · 4πk⁴a⁶ = 9πk⁴a⁶ = 9(ka)⁴ πa².

The total power is easier: the two dipoles radiate orthogonal patterns,
so their powers add. The electric dipole scatters `(8π/3)k⁴a⁶`, the
magnetic a quarter of that, together `(10/3)(ka)⁴ πa²`.

The key result is `σ ∝ λ⁻⁴`: halve the frequency and a small object's
echo falls by 12 dB. The same law makes the sky blue. Raindrops are
dielectric, with no magnetic dipole and a factor `|K|²` (about 0.93 for
water at microwave frequencies), with `K = (ε − 1)/(ε + 2)`, but obey the same law, which is why weather radars use S- and C-band while
long-range L-band surveillance radars see through rain.

**Example 3.9** (The Rayleigh law and its correction). The program checks
the dipole arithmetic, reads the ratio of the two dipole coefficients from
the series, and measures how fast the exact series approaches `9(ka)⁴`:

```text
--- Example 3.9: The Rayleigh law and its correction
induced dipoles: electric alone 4 (ka)^4, magnetic alone (ka)^4, in phase (1 + 1/2)^2 4 (ka)^4 = 9 (ka)^4
ka = 0.05: b_1/a_1 = -2.0045 (dipoles: -2), so a_1 - b_1 = 3.0045 a_1
  ka = 0.05: sigma/(9 (ka)^4 pi a^2) - 1 = -4.627e-04   divided by (ka)^2: -0.1851
  ka = 0.10: sigma/(9 (ka)^4 pi a^2) - 1 = -1.848e-03   divided by (ka)^2: -0.1848
  ka = 0.20: sigma/(9 (ka)^4 pi a^2) - 1 = -7.398e-03   divided by (ka)^2: -0.1849
halving ka divides the deviation by 3.995 (a (ka)^2 correction: 4)
```

In the series `b₁ ≈ −2a₁`: the dipole coefficients have opposite signs, so
`a₁ − b₁ = 3a₁` adds them, with the electric twice the magnetic. The
deviation from `9(ka)⁴` divided by `(ka)²` is −0.185 at all three sizes,
so the exact series is `9(ka)⁴[1 − 0.185(ka)² + …]` and halving `ka`
divides the error by 3.995. Up to `ka = 0.2` the Rayleigh law is good to
1 %.

#### The Resonance Region

Between `ka ≈ 0.5` and `ka ≈ 10` two contributions interfere: the
*specular* echo from the point nearest the radar, and a *creeping wave*
that grazes the sphere at its shadow boundary, travels around the dark
side, and leaves towards the radar from the far boundary. Relative to the
specular point it has extra path `2a` (to the tangent plane through the
centre and back) plus half the circumference `πa`, so the two come in and
out of phase with period

    Δ(ka) = 2π/(2 + π) = 1.222.

The creeping wave radiates energy away as it travels, so the oscillation
dies as `ka` grows. The largest maximum comes first, at `ka = 1.028`, where
the circumference is about one wavelength and the sphere acts like a
resonant loop: the cross section reaches 3.655 times the shadow area.

**Example 3.10** (The resonance peak and the creeping wave). The program
locates the peak on a fine grid, checks it against the recurrence
implementation, and lists the first maxima and minima:

```text
--- Example 3.10: The resonance peak and the creeping wave
peak sigma/pi a^2 = 3.6550 = +5.63 dB at ka = 1.028: lambda = 6.111 a, circumference 1.028 lambda
  maxima at ka = 1.028, 2.336, 3.555, 4.761, 5.966, 7.171
  values       3.655, 1.970, 1.589, 1.410, 1.307, 1.240
  minima at ka = 1.744, 2.957, 4.163, 5.367, 6.571, 7.775
  values       0.285, 0.506, 0.635, 0.716, 0.772, 0.813
mean spacing of maxima 2-10: 1.207 in ka;  2 pi/(2 + pi) = 1.222
```

The peak, 5.63 dB above the optical value, is at `λ = 6.111a`. The maxima
then come every 1.207 in `ka`, 1.2 % closer than 1.222, because the
creeping wave is slightly slower than light. Each maximum is lower and
each minimum higher than the one before; at the first minimum,
`ka = 1.744`, the two contributions nearly cancel, leaving 0.285 of the
shadow area.

#### The Optical Region

For `ka ≫ 1` only the specular point matters, and geometrical optics
gives the cross section from its curvature. Rays hitting the sphere within
`b` of the axis meet the surface `θ ≈ b/a` from the normal and leave at
`2θ`, so the power on the disc `πb²` spreads over a solid angle
`π(2b/a)² = 4πb²/a²`: `S_i a²/4` per steradian. An isotropic scatterer
sends `σ S_i/(4π)`. Equating,

    σ = πa².

For a smooth surface with principal radii of curvature `ρ₁, ρ₂` at the
specular point the same argument gives `σ = πρ₁ρ₂`. Flatter surfaces
reflect more strongly; the flat plate, `ρ → ∞`, needs diffraction
([§3.3.1](#331-the-flat-plate-as-an-antenna)).

Total scattering tends to `2πa²`, the *extinction paradox*. The sphere
reflects the power on its shadow area, but the shadow itself is a wave
effect: a diffracted wave cancels the incident wave behind the sphere,
and by Babinet's principle it carries just as much power. It is confined
to a forward cone of order `1/(ka)` radians, invisible in backscatter but
exploited by forward-scatter radars.

**Example 3.11** (Into the optical region). The cross section at large
`ka`, and the largest deviation from `πa²` over one ripple period near
three values of `ka`:

```text
--- Example 3.11: Into the optical region
  ka =  10.0: sigma/pi a^2 = 0.929230 (-0.319 dB)
  ka =  20.0: sigma/pi a^2 = 0.966357 (-0.149 dB)
  ka =  50.0: sigma/pi a^2 = 0.995918 (-0.018 dB)
  ka = 100.0: sigma/pi a^2 = 0.999025 (-0.004 dB)
  largest |sigma/pi a^2 - 1| over one ripple period near ka = 10, 20, 50: 0.1345, 0.0471, 0.0069
  geometrical optics, sphere: pi rho1 rho2 = pi a^2 (relative 1)
```

The ripple shrinks from 13 % near `ka = 10` to 0.7 % near `ka = 50`, and at
`ka = 100` the sphere is within 0.004 dB of `πa²`.

#### Exercises

**Exercise 3.7.** Estimate the RCS of a conducting sphere of 1 mm radius
at λ = 10 cm, and say how far the Rayleigh formula is from the exact
value.

<details><summary>Answer</summary>

`ka = 2π × 10⁻³/0.1 = 0.0628`, deep in the Rayleigh region, so
`σ = 9πk⁴a⁶ = 4.4067 × 10⁻¹⁰ m²`, which is −93.56 dBsm. The Mie series
gives 4.4035 × 10⁻¹⁰ m²: the Rayleigh formula is 0.07 % high, the
`0.185(ka)²` correction of Example 3.9.

</details>

**Exercise 3.8.** What sphere radius sits on the resonance peak at
77 GHz? At 3 GHz?

<details><summary>Answer</summary>

`a = 1.028 λ/(2π)`: 0.637 mm at 77 GHz (λ = 3.89 mm) and 1.63 cm at
3 GHz. Millimetre-sized droplets and debris are therefore at resonance
for an automotive radar, not in the Rayleigh region.

</details>

**Exercise 3.9.** A conducting ellipsoid with semi-axes `a, b, c` is
seen along its `c` axis. Its principal radii of curvature at the tip are
`a²/c` and `b²/c`. Find its optical RCS, and evaluate it for
`a = 2 m, b = 1 m, c = 4 m` and for the same body seen along its 1 m axis.

<details><summary>Answer</summary>

`σ = πρ₁ρ₂ = πa²b²/c²`: 0.7854 m² along the 4 m axis. Along the 1 m axis
the radii are `a²/b = 4 m` and `c²/b = 16 m`, so `σ = 201.06 m²`, 24 dB
more: a pointed nose is a small target head-on, the same body a large one
side-on.

</details>

### 3.2.3 One Sphere, Many Frequencies

A real sphere has a fixed radius and a radar a fixed band; this section
shows where on the normalized curve each band falls.

#### A 10 cm Sphere from VHF to X-Band

`radar.sphere_rcs(radius, frequency)` multiplies the normalized curve by
`πa²` at `ka = 2πaf/c`.

**Example 3.12** (A 10 cm sphere from VHF to X-band). A sphere of 10 cm
radius at 100 MHz, at 477 MHz (where `ka = 1`) and at 10 GHz:

```text
--- Example 3.12: A 10 cm sphere from VHF to X-band
  f =     100 MHz  ka =   0.210  sigma = 5.4111e-04 m^2 =  -32.67 dBsm
  f =     477 MHz  ka =   1.000  sigma = 1.1427e-01 m^2 =   -9.42 dBsm
  f =   10000 MHz  ka =  20.958  sigma = 3.0271e-02 m^2 =  -15.19 dBsm
  optical value pi a^2 = 3.1416e-02 m^2 = -15.03 dBsm
  Rayleigh: sigma(100 MHz)/sigma(50 MHz) = 15.902 (lambda^-4: 16)
```

The sphere is brightest in the resonance region, −9.42 dBsm at 477 MHz,
almost 6 dB above its optical −15.03 dBsm. At 100 MHz it is 23 dB fainter,
and halving the frequency again costs a factor of 15.9, the `λ⁻⁴` law. At
10 GHz it is 0.16 dB below `πa²`, on a small ripple.

#### Calibration Spheres and Radar Bands

Radars are calibrated by measuring a target of known cross section. A
sphere's RCS does not depend on aspect, so it can hang from a balloon or
tumble in orbit. The question is its `ka` and how much its RCS changes
across the band.

**Example 3.13** (A calibration sphere across the radar bands). The
10 cm sphere at a frequency in each band, with its deviation from `πa²`
there and the worst deviation anywhere within ±10 % of that frequency:

```text
--- Example 3.13: A calibration sphere across the radar bands
  band     f (GHz)     ka     sigma (dBsm)  minus pi a^2   worst over f +- 10 %
  VHF        0.15     0.31      -25.67       -10.64 dB        -12.46 dB
  UHF        0.45     0.94       -9.59        +5.43 dB         +5.63 dB
  L          1.30     2.72      -15.31        -0.28 dB         -2.96 dB
  S          3.00     6.29      -14.99        +0.03 dB         +1.16 dB
  C          5.60    11.74      -14.91        +0.12 dB         +0.55 dB
  X         10.00    20.96      -15.19        -0.16 dB         +0.22 dB
  Ka        35.00    73.35      -15.04        -0.01 dB         +0.02 dB
  W         77.00   161.38      -15.03        +0.00 dB         +0.00 dB
```

At VHF the sphere is more than 10 dB below its shadow area; at UHF it is
at the resonance peak, 5.4 dB above. At L-band it happens to sit near `πa²`
at 1.3 GHz, but within ±10 % it is off by up to 3 dB. From X-band upwards
it is within 0.22 dB everywhere. A calibration sphere needs `ka` of at
least 20, or the exact Mie value at the exact frequency.

#### Exercises

**Exercise 3.10.** Raindrops are much smaller than the wavelength at both
S-band (3 GHz) and X-band (10 GHz). By how many dB is a drop's RCS larger
at X-band? Check the answer with the Mie series for a 0.5 mm conducting
sphere.

<details><summary>Answer</summary>

In the Rayleigh region `σ ∝ f⁴`, so the ratio is `(10/3)⁴ = 123.5`,
20.92 dB. For a conducting sphere of 0.5 mm radius the Mie series gives
20.91 dB; the difference is the `(ka)²` correction at `ka = 0.105`. Rain
clutter is therefore about 21 dB stronger, relative to a large target, at
X-band than at S-band.

</details>

**Exercise 3.11.** At 3 GHz the 10 cm sphere is only 0.03 dB from `πa²`
(Example 3.13). Why would a careful engineer still calibrate an S-band
radar with a 30 cm sphere instead? Use the module to compare the worst
deviation over 2.7–3.3 GHz.

<details><summary>Answer</summary>

The 0.03 dB is luck: at `ka = 6.29` the sphere is on a ripple, and within
±10 % of 3 GHz the deviation reaches +1.16 dB. A 30 cm sphere has
`ka = 18.86` at 3 GHz and stays within −0.26 dB of `πa²` over the whole
2.7–3.3 GHz band, so its RCS does not depend on knowing the frequency
precisely, and it is 9.5 dB brighter.

</details>

## 3.3 Flat Plates and Corner Reflectors

The sphere is the easiest target to solve; flat surfaces and corners
dominate real echoes. Ship sides, tail fins and the backs of lorries are
nearly flat, and the strongest returns from buildings and ships come from
corners where surfaces meet at right angles. Both follow from the antenna
theory of [Chapter 2](02-antennas-propagation.md).

### 3.3.1 The Flat Plate as an Antenna

A conducting plate much larger than the wavelength behaves, face-on, like
an aperture antenna that first receives and then transmits; tilted, like
that antenna steered off its beam.

#### The Specular Flash

[§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity) showed that an aperture of effective area `A_e` has gain
`G = 4πA_e/λ²`, with `A_e = A` for uniform illumination. A plane wave
falling squarely on a plate of area `A ≫ λ²` induces a uniform, in-phase
current, so the plate intercepts `S_i A` and reradiates it with gain
`4πA/λ²` straight back: `σ = A · G = 4πA²/λ²`, growing as the *square* of
the area. A torch shone at a mirror ball returns a dim glint; shone at a
flat mirror, a beam into your eyes. Both mirrors intercept similar power;
what differs is the gain of the reflection.

Now tilt the plate by `θ` about one edge. The *physical-optics* (PO)
approximation takes the current on the lit side to be that of an infinite
plane, twice the tangential incident magnetic field, and zero on the dark
side. With the side `a` along `x`, from `−a/2` to `a/2`, and the tilt in
the plane containing it, a point at `x` has a two-way path `2x sin θ`
shorter than the centre, and the backscattered field is proportional to

    ∫_{−a/2}^{a/2} e^{i2kx sin θ} dx = a · sin(ka sin θ)/(ka sin θ).

The side `b` contributes a factor `b`, the current's component across the
line of sight a factor `cos θ`, and at `θ = 0` the result must be
`4πA²/λ²`:

    σ(θ) = (4πa²b²/λ²) cos²θ [sin(ka sin θ)/(ka sin θ)]².

This is the uniform line-aperture pattern `sin(πu)/(πu)` of
[§2.2.1](02-antennas-propagation.md#221-the-line-aperture), with the
phase advancing at `2k` instead of `k`, because the path is out and back.
The plate's "beam" is half as wide as an antenna of the same size, with
its first null at

    sin θ = λ/(2a)

instead of `λ/a`. The radar sees the sidelobes of an antenna pointed
slightly away. The module's `rect_plate_rcs(a, b, theta, frequency)`
evaluates this with NumPy's `np.sinc(2a sin θ/λ) = sin(ka sin θ)/(ka sin θ)`.

**Example 3.14** (The specular flash of a tilted plate). The 1 m × 1 m
plate at 10 GHz tilted by 0, 0.5, 1 and 2°. The program checks the closed
form against a direct numerical evaluation of the PO surface integral
(midpoint rule, 4000 points across the plate):

```text
--- Example 3.14: The specular flash of a tilted plate
  theta = 0.000 deg:  closed form +41.46 dBsm   surface integral +41.46 dBsm
  theta = 0.500 deg:  closed form +35.92 dBsm   surface integral +35.92 dBsm
  theta = 1.000 deg:  closed form +24.06 dBsm   surface integral +24.06 dBsm
  theta = 2.000 deg:  closed form +22.84 dBsm   surface integral +22.84 dBsm
  first null at sin(theta) = lam/(2a): 0.859 deg
  half-power half-width 0.380 deg; antenna of the same 1 m aperture: 0.761 deg
```

Half a degree of tilt costs 5.5 dB, and the echo is gone at 0.859°. The
half-power half-width, 0.380°, is half that of a 1 m antenna's beam. This
is the *specular flash*: a slowly turning flat surface gives a burst of
echo lasting a fraction of a degree, then nothing. Ships rolling in a
swell and building walls seen by a scanning radar produce exactly this.

#### Sidelobes of the Flash

Beyond the first null the sidelobes sit at the maxima of `[sin x/x]²`,
`x = ka sin θ`, where `tan x = x`; the first root is `x = 1.4303π`, at
−13.26 dB, the first sidelobe of the uniform aperture in
[§2.2.1](02-antennas-propagation.md#221-the-line-aperture). They fall
about 6 dB per doubling of the angle.

Physical optics is accurate near the specular direction and over the
first few sidelobes. Far from it the echo comes from the edges, where the
PO current is wrong, and where the two polarizations differ though PO
gives them the same answer. The geometrical theory of diffraction and full
numerical solutions take over there (Knott et al. 1993).

**Example 3.15** (Sidelobes of the flash, and a road sign at 77 GHz). The
program finds the first sidelobe of the 1 m plate at 10 GHz numerically
and compares it with the root of `tan(πu) = πu`. Then it takes a 60 cm ×
60 cm metal road sign seen by a 77 GHz automotive radar:

```text
--- Example 3.15: Sidelobes of the flash, and a road sign at 77 GHz
  first sidelobe at 1.228 deg: +28.19 dBsm, -13.26 dB re head-on
  tan(pi u) = pi u: u = 1.4303, sinc^2 = -13.26 dB
  60 cm x 60 cm sign at 77 GHz: head-on +50.31 dBsm, first null 0.186 deg, 0.1 deg: +45.69 dBsm
  the sign's far field begins at 2D^2/lam = 185 m
```

The numerical sidelobe sits at `2a sin θ/λ = 1.4303`, 13.26 dB below
head-on. The road sign is more extreme: about +50 dBsm face-on, far
brighter than any car, 4.6 dB down a tenth of a degree off, and in its
first null at 0.186°. Its far field, though, begins 185 m away, so at the
20–50 m ranges an automotive radar cares about the far-field formula
overstates and over-narrows the flash. Real sensors still see large,
angle-sensitive returns from signs and gantries, and must reject them.

#### Exercises

**Exercise 3.12.** Derive the PO integral above from the path lengths:
show that a point at `x` on a plate tilted by `θ` has a two-way path
`2x sin θ` shorter than the plate's centre, and evaluate the integral.

<details><summary>Answer</summary>

A point displaced by `x` along the plate is displaced by `x sin θ` along
the line of sight, so the paths out and back are each shorter by
`x sin θ`. Then
`∫_{−a/2}^{a/2} e^{i2kx sin θ} dx = 2 sin(ka sin θ)/(2k sin θ)
= a sin(ka sin θ)/(ka sin θ)`.

</details>

**Exercise 3.13.** Find the half-power half-width of the 60 cm road sign's
flash at 77 GHz. By what factor is it narrower than the 1 m plate's flash
at 10 GHz?

<details><summary>Answer</summary>

Half power is at `2a sin θ/λ = 0.4429`, so
`θ = asin(0.4429 × 3.893 mm/1.2 m) = 0.0823°`. The 1 m plate at 10 GHz
has 0.380°, 4.6 times wider. The width scales as `λ/a`:
`(29.98/1)/(3.893/0.6) = 4.6`.

</details>

### 3.3.2 The Trihedral Corner Reflector

A plate is a superb target only if it faces the radar. A corner reflector
gives almost the same peak return without precise aiming.

#### Three Bounces Back to the Source

A *trihedral* is three plates joined at right angles, like the corner of
a room. The *triangular* trihedral has its corner at the origin, faces in
the planes `x = 0`, `y = 0`, `z = 0`, and edges to `(a, 0, 0)`,
`(0, a, 0)` and `(0, 0, a)`. Reflection off `x = 0` reverses a ray's
`x` component, and the other two faces reverse the others, so after three
reflections, in any order,

    (d_x, d_y, d_z) → (−d_x, −d_y, −d_z):

the ray goes back the way it came, whatever its direction. Cat's eyes,
bicycle reflectors and the retroreflectors on the Moon use the same
property.

Not every ray that enters returns. Look along the symmetry axis
`(1, 1, 1)/√3`. The opening is the equilateral triangle through the edge
tips, side `a√2`, area `(√3/2)a²`. The three reflections act on positions
as on directions: a ray entering at `p`, measured from the axis, leaves
through `−p`. It contributes only if `−p` is also in the opening, so the
effective area is the overlap of the triangle with its reflection through
the centre, a regular hexagon of two thirds of the area:

    A_eff = (2/3)(√3/2)a² = a²/√3.

The trihedral therefore behaves on its axis as a flat plate of area
`a²/√3` facing the radar:

    σ = 4π(a²/√3)²/λ² = 4πa⁴/(3λ²).

**Example 3.16** (Three reflections reverse a ray). The program reflects a
random direction off the three planes, computes the hexagon by clipping
the opening against its reflection, and traces 300,000 rays into the
corner, counting those that leave after three reflections:

```text
--- Example 3.16: Three reflections reverse a ray
  incoming direction [-0.5127  0.3423  0.7874]  after x, y, z reflections [ 0.5127 -0.3423 -0.7874]
  on the axis, edge 1 m: aperture triangle 0.8660 m^2, effective (hexagon) 0.5774 m^2 = 0.6667 of it
  ray trace, 300000 rays: 0.5790 +- 0.0015 m^2;  a^2/sqrt(3) = 0.5774 m^2
```

The exact overlap is 0.5774 m², two thirds of the 0.8660 m² opening. The
ray trace, which knows nothing about hexagons, agrees within its
standard error of 0.0015 m² (`√(p(1 − p)/N)` times the sampled area).

#### A Wide Cone of Strong Return

Off the axis the same construction works: project the opening onto a
plane square to the line of sight, reflect it through the projected
corner and take the overlap, which shrinks slowly as the corner turns.
This geometrical optics assumes an overlap of many square wavelengths and
ignores single and double bounces, which return only in special
directions.

**Example 3.17** (The trihedral's wide cone). The effective area, from
the exact polygon overlap and from the ray trace, as the radar moves off
the axis in azimuth at the axis' elevation (35.26° above each face):

```text
--- Example 3.17: The trihedral's wide cone
  azimuth off axis   A_eff overlap   ray trace (+- s.e.)   sigma re peak
       0 deg          0.5774        0.5792 +- 0.0015         -0.00 dB
      10 deg          0.5480        0.5471 +- 0.0015         -0.45 dB
      20 deg          0.4593        0.4580 +- 0.0014         -1.99 dB
      30 deg          0.3094        0.3102 +- 0.0012         -5.42 dB
      40 deg          0.1124        0.1128 +- 0.0007        -14.21 dB
  -3 dB at 23.9 deg off axis in azimuth (flat 1 m plate: 0.380 deg)
```

The overlap and the ray trace agree within three standard errors at every
angle. The cross section is down only 2 dB at 20° and 3 dB at 23.9°, 63
times wider than the plate's flash. That is why corner reflectors are
used wherever a strong echo is needed from an object that is not aimed:
on fibreglass boats, nearly invisible to radar otherwise, on buoys and
channel markers, and as calibration targets.

#### Calibration Targets for SAR and Automotive Radar

A trihedral's peak cross section is a third of a plate of side `a`
(−4.77 dB), but it needs no aiming and its RCS follows from its
dimensions. In a SAR image
([Chapter 12](12-fmcw-sar.md#123-synthetic-aperture-radar-resolution-from-motion))
each surveyed trihedral is a bright point that checks the geometry and
fixes the absolute scale.

**Example 3.18** (Reflectors for X-band SAR and a 77 GHz sensor). The
edge length for a given cross section follows from inverting the formula,
`a = (3σλ²/(4π))^{1/4}`:

```text
--- Example 3.18: Reflectors for X-band SAR and a 77 GHz sensor
  1 m edges at 10 GHz: 36.68 dBsm (1 m^2 plate: 41.46 dBsm, difference -4.77 dB)
    20 dBsm at  10 GHz: edge  38.27 cm
    40 dBsm at  10 GHz: edge 121.03 cm
    10 dBsm at  77 GHz: edge   7.76 cm
    20 dBsm at  77 GHz: edge  13.79 cm
  the same 1 m reflector at 77 GHz: 54.41 dBsm (+17.73 dB)
```

A 1 m trihedral gives 36.68 dBsm at X-band, enough to stand out against
almost any ground clutter; +40 dBsm needs 1.21 m edges. At 77 GHz the
same reflector is 17.73 dB brighter (`σ ∝ f²`), and a 10 dBsm automotive
target needs edges of only 7.76 cm. The fourth root is forgiving: 20 dB
more needs only 3.16 times the edge.

#### Exercises

**Exercise 3.14.** What edge length gives a 30 dBsm trihedral at 10 GHz?

<details><summary>Answer</summary>

`a = (3σλ²/(4π))^{1/4}` with `σ = 1000 m²` and `λ = 0.029979 m`:
`a = 0.6806 m`.

</details>

**Exercise 3.15.** Show that the overlap of an equilateral triangle with
its reflection through its centre is a regular hexagon of two thirds of
the triangle's area.

<details><summary>Answer</summary>

The two triangles form a six-pointed star. The reflected triangle's sides
pass through the points that divide the original's sides into thirds, so
each cuts off a corner triangle of side one third and area `1/9`. Removing
three leaves `2/3`, a hexagon with all sides one third of the triangle's.

</details>

**Exercise 3.16.** A *dihedral* is two plates at right angles. Show that
it returns a ray to the source for any direction in the plane
perpendicular to its fold line, but not for other directions. What does
this mean for its RCS pattern?

<details><summary>Answer</summary>

Put the fold along `z` and the plates in `x = 0` and `y = 0`. Two
reflections reverse `d_x` and `d_y` and leave `d_z`, so the ray returns only
if `d_z = 0`. The dihedral's RCS is broad as it turns about the fold and
narrow, like a plate's flash, as it tilts out of that plane. Walls meeting
decks make ships' superstructures full of dihedrals.

</details>

## 3.4 Fluctuating Targets and the Swerling Models

The sphere, plate and trihedral have cross sections a formula predicts to
a fraction of a dB. An aircraft is dozens of scattering centres (inlets,
wing edges, cockpit, antennas, tail), and a fraction of a degree of aspect
change reshuffles their phases and moves the total by tens of dB. The
next scan's echo is unpredictable, but its statistics are not. This sub
chapter derives them, names Swerling's standard cases, and computes what
fluctuation does to detection.

### 3.4.1 Many Scatterers, Random Phasors

Model the target as `N` point scatterers, scatterer `i` with cross
section `σ_i` at range `r_i`. Its echo at complex baseband is
`√σ_i e^{−i2kr_i}`: the two-way delay `2r_i/c` is the phase
`−4πr_i/λ`. This is the sign convention of `radar.py`, which writes an echo
from range `R` as `a·exp(−i4πR/λ)` with the carrier `e^{+iωt}`. For cross
sections the sign is irrelevant; it matters with Doppler in [Chapter 8](08-doppler-processing.md#81-doppler-as-a-phase-rate).

#### The Phasor Sum

The target's cross section is the squared magnitude of the sum,

    σ = |Σ_i √σ_i e^{−i2kr_i}|².

At 3 GHz, `2k` is 126 radians per metre: moving a scatterer 5 cm turns
its phase through a full cycle. Turning the target by `Δθ` moves a
scatterer at cross-range `x` by about `xΔθ` in range, so a few tenths of a
degree scramble every phase of a 15 m aircraft, and the phases are best
treated as independent and uniform.

The sum of many independent random phasors, none dominating, is a
two-dimensional random walk. By the central limit theorem its real and
imaginary parts are independent Gaussians of equal variance, a *circular
complex Gaussian*, whose squared magnitude is exponential ([§4.2.1](04-noise-detection.md#421-complex-noise-and-the-rayleigh-envelope) meets
the same fact for noise, with its Rayleigh envelope):

    p(σ) = (1/σ̄) e^{−σ/σ̄},     σ̄ = Σ_i σ_i.

The mean is the sum of the parts, since the cross terms average to zero.
The standard deviation equals the mean, and fades are common: the RCS is
below a tenth of its mean 9.5 % of the time. Think of a choir singing one
note slightly out of tune: the loudness at one seat swells and collapses
as the phases drift, though every singer is steady. For `N` equal
scatterers the normalized variance is exactly `1 − 1/N` (Exercise 3.17).

**Example 3.19** (A target of many scatterers). Twenty scatterers of
1 m² each, scattered at random over a 15 m × 3 m rectangle, seen at 3 GHz
from every aspect in steps of 0.005°:

```text
--- Example 3.19: A target of many scatterers
  20 scatterers of 1 m^2 in a 15 m x 3 m box, S-band, 72000 aspects over 360 deg
  mean sigma 19.17 m^2 (sum of the parts: 20); variance/mean^2 0.934 (1 - 1/N = 0.950)
  P(sigma > mean) = 0.371 (exponential: e^-1 = 0.368);  min -35.1 dBsm, max +21.2 dBsm
  between 40 and 41 deg of aspect: -9.8 to +14.9 dBsm
```

The mean, 19.17 m², is close to the 20 m² sum of the parts; the aspect
samples are correlated (Example 3.20), so 4 % is about the expected error
(the computational-physics book, §10.4.1). The normalized variance, 0.934,
is near `1 − 1/N`, and the mean is exceeded 37.1 % of the time. The echo
spans 56 dB over the circle, and nearly 25 dB between 40° and 41° alone.

#### How Fast the Echo Decorrelates

How much must the aspect change for a new, independent draw? With
scatterers spread uniformly over a cross-range extent `L`, a turn by `Δθ`
changes the phase at `x` by `2kx sin Δθ`, and the correlation is the
average of `e^{−i2kx sin Δθ}` over `x`, the Fourier transform of a uniform
distribution:

    ρ(Δθ) = sin(kL sin Δθ)/(kL sin Δθ),

which first vanishes at

    Δθ = λ/(2L).

This is the plate's flash of [§3.3.1](#331-the-flat-plate-as-an-antenna) again, from the same Fourier
pair of extent and angle. Frequency does the same in range: a scatterer's
phase is `4πfr/c`, so a step `Δf` shifts relative phases across a radial
depth `L_r` by up to `4πΔf L_r/c`, and the echo decorrelates when

    Δf = c/(2L_r).

**Example 3.20** (How fast the echo decorrelates). A 15 m target at
3 GHz, and a seeded ensemble of 20,000 targets of 30 random scatterers
each, to measure the correlation directly:

```text
--- Example 3.20: How fast the echo decorrelates
  L = 15 m at 3 GHz: aspect change lam/(2L) = 3.331 mrad = 0.191 deg; frequency step c/(2L) = 9.99 MHz
  aspect change    field correlation   sinc(2 L sin(dtheta)/lam)
   0.25 lam/(2L)        0.900               0.900
   0.50 lam/(2L)        0.637               0.637
   1.00 lam/(2L)        0.004               0.000
  car, L = 4.5 m at 77 GHz: lam/(2L) = 0.433 mrad = 0.0248 deg
```

The measured correlation follows the sinc to three decimals and vanishes
at `λ/(2L) = 0.191°`. A surveillance radar scanning every few seconds sees
an aircraft whose heading has wandered far more than that, so each scan
is a fresh draw; the pulses within a scan, a millisecond apart, all see
the same draw. A radar that hops its carrier by 10 MHz from pulse to pulse
(*frequency agility*) makes every pulse independent. A car at 77 GHz
decorrelates after only 0.025°.

#### The Swerling Cases

A target with one large scatterer (a flat panel, an engine inlet) plus
many small ones fluctuates less: its echo is a steady phasor plus a
circular Gaussian, the Rice model of [§4.2.2](04-noise-detection.md#422-signal-plus-noise-the-rice-density). Swerling (1960) replaced
it by the chi-square density with 4 degrees of freedom, with the same mean
and a similar shape:

    p(σ) = (4σ/σ̄²) e^{−2σ/σ̄}.

A sum of squares of `m` independent unit Gaussians is chi-square with `m`
degrees of freedom: the exponential has 2 (one complex Gaussian), and the
4-degree density behaves like the average power of two independent
phasors. Its normalized variance is 1/2 instead of 1. Swerling combined
the two densities with two time scales:

| Case | Density of `σ` | Changes | Typical target |
|---|---|---|---|
| 0 (or 5) | constant | never | sphere, calibration target |
| 1 | exponential (χ², 2 dof) | scan to scan | aircraft, many comparable scatterers |
| 2 | exponential (χ², 2 dof) | pulse to pulse | the same, frequency agile |
| 3 | χ², 4 dof | scan to scan | one dominant scatterer plus many small |
| 4 | χ², 4 dof | pulse to pulse | the same, frequency agile |

The cases are idealizations; real targets fall between and beyond them.
They remain the common language of detection requirements because they
span the realistic range with closed-form results.

**Example 3.21** (One dominant scatterer: chi-square with 4 degrees of
freedom). A steady phasor of power `P_s` plus a circular Gaussian of
power `P_r` has normalized variance `(2a + 1)/(a + 1)²` with
`a = P_s/P_r`. Setting that to 1/2 gives `a = 1 + √2`. The program
simulates 400,000 draws of this Rice model and compares its exceedance
probability, computed exactly with `radar.marcum_q`, with the chi-square-4
and exponential laws:

```text
--- Example 3.21: One dominant scatterer: chi-square with 4 degrees of freedom
  dominant/rest power ratio 1 + sqrt(2) = 2.4142: variance/mean^2 = 0.5000 (chi-square 4: 0.5); Monte Carlo 0.5016
   x/mean   dominant+rest (exact)   chi-square 4   exponential
     0.1       0.9626              0.9825        0.9048
     0.5       0.7290              0.7358        0.6065
     1.0       0.4204              0.4060        0.3679
     2.0       0.0932              0.0916        0.1353
     3.0       0.0150              0.0174        0.0498
```

With matched mean and variance the chi-square-4 law tracks the exact
dominant-scatterer distribution to within 0.02. The exponential is far
off in both tails: too many deep fades (9.5 % below a tenth of the mean,
against 3.7 %) and too many glints (5 % above three times the mean,
against 1.5 %). Those tails are exactly what detection cares about.

#### Exercises

**Exercise 3.17.** For `N` scatterers of equal cross section `σ₁` with
independent uniform phases, show that `E[σ] = Nσ₁` and
`var(σ)/E[σ]² = 1 − 1/N`.

<details><summary>Answer</summary>

`σ = σ₁ Σ_{i,j} e^{i(φ_i − φ_j)}`; only `i = j` survives the average, so
`E[σ] = Nσ₁`. In `E|Σ e^{iφ_i}|⁴` only `i = j, k = l` or `i = l, k = j`
survive: `2N²` terms, minus the `N` with all four equal counted twice. So
`var(σ) = (2N² − N − N²)σ₁²`, and the ratio is `1 − 1/N`, tending to the
exponential's 1.

</details>

**Exercise 3.18.** A car 4.5 m long is seen side-on by a 77 GHz radar
20 m away. How far must the car move along the road for its echo to
decorrelate?

<details><summary>Answer</summary>

`Δθ = λ/(2L) = 3.893 mm/9 m = 0.433 mrad`; at 20 m that is `d = 0.87 cm`
of travel along the road. A car at walking pace decorrelates over a
hundred times a second.

</details>

### 3.4.2 Detecting a Fluctuating Target

[Chapter 4](04-noise-detection.md#43-the-neymanpearson-threshold) derives the detector and threshold in full; this section uses
the single-pulse result and averages it over the Swerling densities.

#### The Steady Target, One Pulse

Normalize the receiver so that its output noise, a circular complex
Gaussian sample, has unit mean power. A *square-law detector* forms
`y = |z|²` in the cell under test and declares a target if `y` exceeds
`η`. Noise alone makes `y` exponential with unit mean, so the
*probability of false alarm* is

    P_fa = P(y > η) = e^{−η},     η = −ln P_fa.

A steady target adds a phasor of power `S`, the single-pulse peak SNR
after the matched filter of [Chapter 5](05-matched-filter.md#51-the-optimum-linear-filter). Then `y` has the noncentral
density of the Rice model,

    p(y | S) = e^{−(y + S)} I₀(2√(yS)),

with `I₀` the modified Bessel function, and `P_d = P(y > η)` is the Marcum
Q function `Q₁(√(2S), √(2η))` (Marcum 1960), `radar.detection_probability`
in the module.

**Example 3.22** (The steady target, single pulse). For `P_fa = 10⁻⁶`,
`radar.swerling_required_snr_db(0.9, 1e-6, 0)` solves `P_d = 0.9` for the
SNR. The program checks the answer by integrating the Rice envelope
density `radar.rician_pdf` above the threshold:

```text
--- Example 3.22: The steady target, single pulse
  P_fa = 1e-6: power threshold eta = -ln P_fa = 13.8155 (noise power 1); envelope threshold 5.257 sigma
  P_d = 0.9 needs SNR 13.18 dB; integral of the Rice density above the threshold at that SNR: 0.900000
```

The threshold is 13.8 times the mean noise power, 11.4 dB, or 5.257 times
the per-quadrature standard deviation in envelope terms. A steady target
of 13.18 dB crosses it 90 % of the time: the "required SNR" of [Chapter 1](01-radar-equation.md#13-the-radar-equation)'s
radar equation. The Rice integral reproduces the Marcum result to six
decimals.

#### Swerling 1 in Closed Form

A Swerling 1 target is constant during a scan but drawn afresh from the
exponential each scan, with mean SNR `S̄`. One route is to average the
steady result,

    P_d = ∫₀^∞ Q₁(√(2S), √(2η)) (1/S̄) e^{−S/S̄} dS,

which the program does numerically. A shorter route: an exponentially
distributed power with uniform phase is exactly a circular Gaussian phasor
of power `S̄`. Signal plus noise is then circular Gaussian of power
`1 + S̄`, its squared magnitude exponential with that mean, and

    P_d = e^{−η/(1 + S̄)} = P_fa^{1/(1 + S̄)}.

The fluctuating target simply looks like stronger noise, and the formula
inverts in one line:

    S̄ = ln P_fa/ln P_d − 1.

**Example 3.23** (Swerling 1 in closed form). For `P_d = 0.9` and
`P_fa = 10⁻⁶`, with the module's root finder, the closed form, the
numerical average of the Marcum Q function, and a seeded Monte Carlo of
40,000 trials (`radar.monte_carlo_detection_probability` with
`swerling=1`):

```text
--- Example 3.23: Swerling 1 in closed form
  P_d = 0.9, P_fa = 1e-6: S = ln P_fa/ln P_d - 1 = 130.126 = 21.14 dB
  Marcum Q averaged over the exponential SNR density at 21.14 dB: P_d = 0.90000000
  Monte Carlo, 40000 trials: P_d = 0.8981 (3 s.e. = 0.0045)
```

The closed form, the root and the averaged Marcum function agree to eight
digits, and the Monte Carlo is 0.0019 from 0.9, inside three standard
errors. The required mean SNR, 130 or 21.14 dB, is almost 8 dB more than
the steady target needs.

#### Swerling 3

The chi-square-4 average also has a closed form, through a Laplace
transform. Write `θ = S̄/2`, so `p(S) = (S/θ²) e^{−S/θ}`. The average of
the conditional density needs

    ∫₀^∞ S e^{−pS} I₀(2√(yS)) dS = (1/p²)(1 + y/p) e^{y/p},

which follows by differentiating the standard transform
`∫₀^∞ e^{−pS} I₀(2√(yS)) dS = (1/p) e^{y/p}` with respect to `p`. Here
`p = 1 + 1/θ`. With `c = 1 + θ = 1 + S̄/2`, the exponents combine as
`y − y/p = y/c`, and the density of the detector output becomes

    p(y) = (1/c²)(1 + yθ/c) e^{−y/c}.

Integrating from `η` to infinity, with `∫_η^∞ e^{−y/c} dy = c e^{−η/c}` and
`∫_η^∞ y e^{−y/c} dy = (cη + c²) e^{−η/c}`, gives

    P_d = e^{−η/(1 + S̄/2)} [1 + η (S̄/2)/(1 + S̄/2)²].

The same steps with the exponential density reproduce Swerling 1, and the
module evaluates the formula directly in `swerling_detection_probability`.

**Example 3.24** (Swerling 3). The required mean SNR for `P_d = 0.9`, the
two factors of the closed form, and the same two independent checks:

```text
--- Example 3.24: Swerling 3
  P_d = 0.9 needs 17.30 dB: 1 + S/2 = 27.827, e^(-eta/(1+S/2)) = 0.6087, bracket 1 + eta (S/2)/(1+S/2)^2 = 1.4786
  Marcum Q averaged over the chi-square-4 density: P_d = 0.90000000;  Monte Carlo 0.8995 (3 s.e. = 0.0045)
```

Swerling 3 needs 17.30 dB, between the steady target and Swerling 1; the
bracket lifts the exponential factor 0.6087 by 1.4786 to 0.9. The program
also checks `p(y)` at `y = 20` against a direct numerical average, which
needs SciPy's scaled `i0e` because `I₀(2√(yS))` overflows (stable
rewriting, the computational-physics book, §1.2.2).

#### Exercises

**Exercise 3.19.** What mean SNR does a Swerling 1 target need for
`P_d = 0.5` at `P_fa = 10⁻⁶`?

<details><summary>Answer</summary>

`S̄ = ln(10⁻⁶)/ln(0.5) − 1 = 19.93 − 1 = 18.93`, i.e. 12.77 dB.

</details>

**Exercise 3.20.** Derive the Swerling 1 formula `P_d = P_fa^{1/(1 + S̄)}`
by averaging the exponential density of `σ`, and show that it falls below
the steady target's `P_d` only above a crossover probability.

<details><summary>Answer</summary>

Averaged over an exponential `σ` with uniform phase, the signal phasor is
circular Gaussian with power `S̄`, so signal plus noise has power `1 + S̄`
and `P(|z|² > η) = e^{−η/(1 + S̄)}`. At high `P_d` a fade on the one pulse
loses the detection; at low `P_d` the steady target rarely crosses, while
the fluctuating one crosses on its glints. Example 3.26 finds the
crossover at `P_d = 0.3130`.

</details>

**Exercise 3.21.** Find the mean SNR a Swerling 3 target needs for
`P_d = 0.5` at `P_fa = 10⁻⁶`, and compare it with Swerling 1 and the
steady target.

<details><summary>Answer</summary>

Solving the chi-square-4 formula (`radar.swerling_required_snr_db(0.5,
1e-6, 3)`) gives 11.95 dB, against 12.77 dB for Swerling 1 and 11.24 dB
for the steady target. At `P_d = 0.5` the fluctuation loss is small: 0.71
and 1.53 dB.

</details>

### 3.4.3 Fluctuation Loss and Its Sign

The extra SNR a fluctuating target needs is the *fluctuation loss*. It is
large at high `P_d`, small at moderate `P_d`, and at low `P_d` it changes
sign.

#### The Cost at High Detection Probability

With one pulse a Swerling 1 target is detected only if this scan's draw
is strong enough. For `P_d = 0.9` it may fall short only about 10 % of
the time, and the exponential is below a tenth of its mean 9.5 % of the
time, so the mean must sit roughly 10 dB higher. The exact 7.96 dB is less
because noise sometimes lifts a faded target over the threshold.

**Example 3.25** (Fluctuation loss). The required mean SNR for
`P_fa = 10⁻⁶` at several `P_d`, and what the loss at `P_d = 0.9` does to
the range of [Chapter 1](01-radar-equation.md#133-the-link-budget-in-decibels)'s S-band radar for a target of mean RCS 1 m²:

```text
--- Example 3.25: Fluctuation loss
   P_d     Swerling 0   Swerling 1   Swerling 3    loss 1    loss 3
   0.50     11.24 dB     12.77 dB     11.95 dB     +1.53     +0.71
   0.80     12.57 dB     17.85 dB     15.31 dB     +5.28     +2.74
   0.90     13.18 dB     21.14 dB     17.30 dB     +7.96     +4.11
   0.95     13.66 dB     24.29 dB     19.10 dB    +10.62     +5.44
   0.99     14.49 dB     31.38 dB     22.95 dB    +16.88     +8.45
  S-band radar of Chapter 1, sigma-bar = 1 m^2, P_d = 0.9:
    Swerling 0: R_max =  166.0 km
    Swerling 1: R_max =  105.0 km
    Swerling 3: R_max =  131.0 km
    ratio Swerling 1/steady = 0.632 = 10^(-7.96/40)
```

At `P_d = 0.99` Swerling 1 needs 16.88 dB more than a steady target, at
0.9 7.96 dB, at 0.5 only 1.53 dB; Swerling 3 pays about half as much in
dB. The 7.96 dB shrinks the S-band radar's range from 166 km to 105 km, a
factor 0.632. ([Chapter 1](01-radar-equation.md#141-the-fourth-power-law-of-range)'s 165.89 km used 13.2 dB.) Fluctuation is often
the largest single entry in a detection budget.

#### When Fluctuation Helps

At low `P_d` the argument reverses. A steady target too weak for the
threshold crosses it only when noise adds constructively. A Swerling 1
target of the same mean exceeds three times its mean 5 % of the time, and
on those glints it is detected almost surely. A lottery ticket is worth
more than a steady wage to a gambler who needs a large win, and a radar
that needs only an occasional detection is that gambler.

**Example 3.26** (When fluctuation helps). The required SNR at
`P_d = 0.3`, and the crossover probabilities where the fluctuating curves
cross the steady one:

```text
--- Example 3.26: When fluctuation helps
  P_d = 0.3: Swerling 0 10.30 dB, Swerling 1 10.20 dB, Swerling 3 10.08 dB
  Swerling 1 and steady cross at P_d = 0.3130, SNR 10.37 dB (steady P_d there 0.3130)
  Swerling 3 and steady cross at P_d = 0.3490, SNR 10.56 dB (steady P_d there 0.3490)
  Swerling 1: P(S > S-bar) = e^-1 = 0.368; P(S > 3 S-bar) = e^-3 = 0.0498
```

At `P_d = 0.3` the fluctuating targets need *less* SNR than the steady
one. The curves cross at `P_d = 0.3130` (Swerling 1) and 0.3490
(Swerling 3), which the program confirms with the steady target's Marcum
`P_d` at the crossover SNR. Fluctuation loss is a statement about the tails
of `p(σ)`, not about the target being weaker.

#### Pulse-to-Pulse Diversity

With one pulse, Swerling 1 and 2 coincide, as do 3 and 4. They differ when
`N` square-law outputs are added (*noncoherent integration*,
[§4.4.2](04-noise-detection.md#442-noncoherent-integration)). For
Swerling 1 one fade spoils all `N` pulses; for Swerling 2 each pulse is a
new exponential draw of mean `1 + S̄`, the sum is gamma-distributed, and

    P_d = Γ(N, η_N/(1 + S̄))/Γ(N),

with `η_N` the threshold the noise-only sum exceeds with probability
`P_fa`. Frequency agility (Example 3.20) turns Swerling 1 into Swerling 2
and recovers much of the loss.

**Example 3.27** (Ten pulses: scan-to-scan against pulse-to-pulse). Ten
pulses at a mean SNR of 5 dB each, `P_fa = 10⁻⁶`. The steady target uses
`radar.detection_probability(snr, pfa, 10)`; Swerling 1 is that function
averaged numerically over the exponential density; Swerling 2 is the
gamma-function closed form. Each is checked against 20,000 Monte Carlo
trials:

```text
--- Example 3.27: Ten pulses: scan-to-scan against pulse-to-pulse
  10 pulses, mean SNR 5 dB per pulse, P_fa = 1e-6 (square-law sum, threshold 32.710):
    Swerling 0 (steady)             P_d = 0.8533   Monte Carlo 0.8509 (3 s.e. 0.0075)
    Swerling 1 (one draw per scan)  P_d = 0.4855   Monte Carlo 0.4811 (3 s.e. 0.0106)
    Swerling 2 (a draw per pulse)   P_d = 0.7340   Monte Carlo 0.7292 (3 s.e. 0.0094)
```

The steady target is detected 85 % of the time and Swerling 1 only 49 %:
when its one draw is weak, all ten pulses are weak. Swerling 2 recovers to
73 %. Diversity does not raise the mean signal; it lowers the chance that
the signal is small on every look at once, the same idea as diversity
reception against fading in communications.

#### Exercises

**Exercise 3.22.** What is the Swerling 1 fluctuation loss at
`P_d = 0.99`, `P_fa = 10⁻⁶`, and what does it do to the detection range?

<details><summary>Answer</summary>

31.38 − 14.49 = 16.88 dB (Example 3.25's table). The range shrinks by
`10^{−16.88/40} = 0.38`: a radar specified for 99 % single-scan detection
of a fluctuating target has well under half the range it would have
against a steady one.

</details>

**Exercise 3.23.** Derive the Swerling 2 formula for `N` pulses, and use
it to find the per-pulse SNR for `P_d = 0.9` with `N = 10` and
`P_fa = 10⁻⁶`. Compare with the steady target.

<details><summary>Answer</summary>

Each pulse's output is exponential with mean `1 + S̄`, independently, so
the sum is gamma-distributed and `P_d = Q(N, η_N/(1 + S̄))`, the
regularized upper incomplete gamma function. Solving for `P_d = 0.9`
gives 6.29 dB per pulse against 5.27 dB for the steady target: ten
independent looks cut the fluctuation loss from 7.96 dB to about 1 dB.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
  McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
  Modern Radar: Basic Principles*, SciTech, 2010.
- E. F. Knott, J. F. Shaeffer and M. T. Tuley, *Radar Cross Section*,
  2nd ed., Artech House, 1993.
- G. T. Ruck, D. E. Barrick, W. D. Stuart and C. K. Krichbaum, *Radar
  Cross Section Handbook*, Plenum Press, 1970.
- C. F. Bohren and D. R. Huffman, *Absorption and Scattering of Light by
  Small Particles*, Wiley, 1983.
- G. Mie, *Beiträge zur Optik trüber Medien, speziell kolloidaler
  Metallösungen*, Annalen der Physik, 1908.
- W. J. Wiscombe, *Improved Mie Scattering Algorithms*, Applied Optics,
  1980.
- P. Swerling, *Probability of detection for fluctuating targets*, IRE
  Transactions on Information Theory, 1960.
- J. I. Marcum, *A statistical theory of target detection by pulsed
  radar*, IRE Transactions on Information Theory, 1960.
