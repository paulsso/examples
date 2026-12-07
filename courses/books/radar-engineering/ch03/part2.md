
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

@@OUT 3.6@@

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

@@OUT 3.7@@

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

@@OUT 3.8@@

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
dielectric, with no magnetic dipole and a factor `|K|²`,
`K = (ε − 1)/(ε + 2)` (about 0.93 for water at microwave frequencies),
but obey the same law, which is why weather radars use S- and C-band while
long-range L-band surveillance radars see through rain.

**Example 3.9** (The Rayleigh law and its correction). The program checks
the dipole arithmetic, reads the ratio of the two dipole coefficients from
the series, and measures how fast the exact series approaches `9(ka)⁴`:

@@OUT 3.9@@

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

@@OUT 3.10@@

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

@@OUT 3.11@@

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

@@OUT 3.12@@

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

@@OUT 3.13@@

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
