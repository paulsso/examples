
## 3.2 The Conducting Sphere

The perfectly conducting sphere is the hydrogen atom of radar scattering:
the one target of practical interest whose cross section is known exactly
at every frequency. Gustav Mie published the solution in 1908, for light
scattered by colloidal gold particles; radar engineers inherited it
unchanged. This sub chapter builds the series, sums it with the course
module, and reads off the three regimes that every target passes through
as the frequency rises.

### 3.2.1 The Mie Series

The solution expands the incident wave into a sum of standing waves, each
with a definite angular pattern, and solves the boundary condition for
each one separately. Here are the pieces, the formula they produce, and
how many terms it needs.

#### Multipoles on a Sphere

A plane wave can be written as a sum of *multipoles*: spherical waves with
the angular patterns of a dipole (`n = 1`), a quadrupole (`n = 2`), an
octupole (`n = 3`) and so on. The radial dependence of the `n`th
multipole is a *spherical Bessel function*. Two kinds appear. The function
`j_n(x)` is finite at the origin and describes a standing wave; the
incident plane wave uses only these. The *spherical Hankel function*
`h_n(x) = j_n(x) + i y_n(x)`, built with the second solution `y_n`, which
is singular at the origin, behaves at large `x` as `e^{ix}/x` up to a
constant phase: an outgoing spherical wave whose amplitude falls as `1/r`.
The scattered field is a sum of these outgoing waves. The lowest orders
are elementary:

    j₁(x) = sin x/x² − cos x/x,     y₁(x) = −cos x/x² − sin x/x.

For each order there are two families of multipole: one whose tangential
electric field on a sphere of radius `r` is proportional to `z_n(kr)`, and
one whose tangential electric field is proportional to
`(1/r) d[r z_n(kr)]/dr`, where `z_n` is `j_n` or `h_n`. A perfect
conductor forces the total tangential electric field to vanish at
`r = a`. In each multipole, incident plus scattered gives
`j_n + c h_n = 0` for the first family and `[x j_n]′ + c [x h_n]′ = 0` for
the second, with `x = ka` and the prime a derivative with respect to `x`.
The scattered amplitudes, up to the sign convention, are therefore

    a_n = j_n(x)/h_n(x),     b_n = [x j_n(x)]′/[x h_n(x)]′.

These are the *Mie coefficients*. They are the whole physics of the
problem: everything else is the geometry of adding multipoles.

The coefficients have a property that is worth seeing. Write
`h_n = |h_n| e^{iφ}`. Since `j_n` is the real part of `h_n`,
`j_n = |h_n| cos φ`, and

    a_n = cos φ · e^{−iφ},     |a_n|² = cos²φ = Re a_n.

The coefficient lies on a circle of diameter 1 in the complex plane, and
the same holds for `b_n`. This is energy conservation for each multipole:
a lossless sphere can shift the phase of a multipole but cannot absorb
it. (The formulas assume the physicist's time dependence `e^{−iωt}`, for
which `h_n = j_n + iy_n` is the outgoing wave. With the engineer's
`e^{+iωt}` every coefficient is complex conjugated. Cross sections are
squared magnitudes and do not notice.)

**Example 3.6** (Mie coefficients at ka = 1). The module's private helper
`radar._sphere_mie_terms(ka)` returns `n`, `a_n` and `b_n`:

```python
def _sphere_mie_terms(ka):
    x = float(ka)
    n = np.arange(1, int(x + 4.0 * x ** (1.0 / 3.0) + 2.0) + 1)
    j, jp = special.spherical_jn(n, x), special.spherical_jn(n, x, derivative=True)
    y, yp = special.spherical_yn(n, x), special.spherical_yn(n, x, derivative=True)
    h, hp = j + 1j * y, jp + 1j * yp
    return n, j / h, (j + x * jp) / (h + x * hp)
```

The last line uses `[x z_n]′ = z_n + x z_n′`. At `ka = 1`:

@@OUT 3.6@@

The dipole terms dominate, and each further order is smaller by a factor
that grows from about 12 to more than 100. The phases approach ±90°: a small coefficient
`cos φ e^{−iφ}` with `φ` near 90° is nearly imaginary. The program checks
`|a_n|² = Re a_n` to 10⁻¹⁴ for every `n`, and checks `a₁` against the
closed forms of `j₁` and `y₁` above.

#### Summing the Series

Each multipole contributes a scattered wave, and the backscattered field
is their sum evaluated in the direction straight back to the source. The
angular functions of order `n`, evaluated at that direction, give a
factor `(2n + 1)/2` and an alternating sign: multipoles of successive
order point alternately towards and away from the radar there. The
result, normalized by the shadow area `πa²`, is

    σ/πa² = (1/x²) |Σ_{n≥1} (−1)ⁿ (2n + 1)(a_n − b_n)|²,     x = ka.

How many terms are needed? A useful picture is the *localization
principle* of geometrical optics: the multipole of order `n` corresponds
to a ray that passes the centre at a distance of about `(n + ½)/k`. Rays
with `(n + ½)/k > a`, that is `n > ka`, miss the sphere, and their
coefficients die off rapidly. A margin covers the edge region, where rays
graze the surface; its width grows as `x^{1/3}`. Wiscombe (1980) settled on

    n_max = x + 4x^{1/3} + 2,

and the module uses exactly that. It is a few terms in the Rayleigh
region, 7 at `ka = 1` and 66 at `ka = 50`.

**Example 3.7** (The Mie series from Rayleigh to optical).
`radar.sphere_rcs_normalized` evaluates the sum for an array of `ka`. The
program checks it against a second implementation that builds `j_n` by
Miller's downward recurrence and `y_n` by upward recurrence, without
SciPy's Bessel routines, and it repeats the sum with 20 extra terms to
test the truncation:

@@OUT 3.7@@

The two implementations agree to better than 10⁻⁹ at every `ka`.
Extending the series changes the result by at most 1.8 × 10⁻⁸ (at
`ka = 50`), far below anything a radar can measure. The table already
shows the whole story of this section: the Rayleigh law `9(ka)⁴` is
excellent at `ka = 0.05` and useless by `ka = 1`; near `ka = 1` the cross
section is almost four times the shadow area; by `ka = 50` it is within
half a percent of `πa²`.

Why two recurrences in opposite directions? The upward recurrence
`z_{n+1} = ((2n + 1)/x) z_n − z_{n−1}` amplifies the growing solution
`y_n` and is stable for it, but for the decaying `j_n` it amplifies
rounding error until the answer is garbage. Running the recurrence
downwards from a large starting order reverses the roles, and normalizing
by `j₀ = sin x/x` fixes the scale. This is an example of the stable
rewriting discussed in the computational-physics book, §1.2.2.

#### Backscatter and Total Scattering

Backscatter is what a monostatic radar sees, but the sphere scatters in
every direction, and the total scattered power is a second useful number.
Integrating the squared far field over all directions, the cross terms
between different multipoles vanish (the angular functions are
orthogonal), and the *total scattering cross section* is

    σ_s/πa² = Q_sca = (2/x²) Σ (2n + 1)(|a_n|² + |b_n|²).

The power removed from the incident wave, the *extinction*, is given by
the *optical theorem*: it is set by the scattered amplitude in the
forward direction alone, because only there can the scattered
wave interfere with the incident wave and reduce it. For the sphere this
gives

    Q_ext = (2/x²) Σ (2n + 1) Re(a_n + b_n).

A lossless sphere absorbs nothing, so extinction equals scattering, and
term by term that is the circle property `|a_n|² = Re a_n`. In the
Rayleigh region the total scattering is `(10/3)(ka)⁴ πa²`, and in the
optical region it tends to `2πa²`.

**Example 3.8** (Total scattering and the optical theorem).
`radar.sphere_scattering_efficiency` returns `Q_sca`; the program computes
`Q_ext` from the real parts and compares:

@@OUT 3.8@@

The two columns agree to 12 digits, as energy conservation demands. At
`ka = 0.05` the total is 1.0006 times the Rayleigh value; at `ka = 100`
it is 2.0081, approaching 2 from above. A sphere with a shadow of `πa²`
removes *twice* that much power from the incident wave. Section 3.2.2
explains this result, the extinction paradox.

#### Exercises

**Exercise 3.7.** How many terms does the module sum at `ka = 50` and at
`ka = 100`? Why does the count grow faster than `ka` itself?

<details><summary>Answer</summary>

`n_max = int(x + 4x^{1/3} + 2)`: 66 at `ka = 50` and 120 at `ka = 100`.
The count grows like `ka` (one multipole per ray that hits the sphere)
plus `4(ka)^{1/3}` for the grazing rays near the edge, whose band widens
slowly with size.

</details>

**Exercise 3.8.** Show from `a_n = j_n/h_n` with real `x` that
`|a_n|² = Re a_n`, and explain why the same identity holds for `b_n`.

<details><summary>Answer</summary>

`a_n = j_n/(j_n + i y_n) = j_n (j_n − i y_n)/(j_n² + y_n²)`, so
`Re a_n = j_n²/(j_n² + y_n²) = |a_n|²`. For `b_n` the same algebra applies
with `j_n, y_n` replaced by the real quantities `[x j_n]′` and `[x y_n]′`,
since `[x h_n]′ = [x j_n]′ + i[x y_n]′`.

</details>

**Exercise 3.9.** By the localization principle, which multipole order
corresponds to a ray that grazes a sphere of `ka = 20`? Why must the sum
continue some distance beyond it?

<details><summary>Answer</summary>

The grazing ray has impact parameter `a`, so `(n + ½)/k = a` gives
`n ≈ ka − ½ ≈ 19.5`. Waves are not rays: the edge is blurred over a band
of impact parameters of width proportional to `(ka)^{1/3}/k`, so orders up
to about `ka + 4(ka)^{1/3} ≈ 31` still contribute; the module sums 32.

</details>

### 3.2.2 The Three Regions

Plotted against `ka` on logarithmic axes, the normalized cross section
rises as a straight line of slope 4, overshoots to a peak near `ka = 1`,
oscillates, and settles on 1. The three parts of that curve have names
and separate physical explanations (Ruck et al. 1970).

#### The Rayleigh Region

When the sphere is much smaller than the wavelength, `ka ≪ 1`, the
incident field is nearly uniform across it. A uniform electric field
induces an electric dipole: the charges on the conductor rearrange to
cancel the field inside, and the result is the dipole moment
`p = 4πε₀a³E₀`. A uniform magnetic field cannot penetrate a perfect
conductor either; surface currents exclude it and form a magnetic dipole
`m = −2πa³H₀`, half as strong in the units that matter here and pointing
against the field.

An oscillating dipole radiates, with a far field proportional to
`k²` times its moment. The electric dipole alone gives a backscattered
field of amplitude `k²a³E₀/R`, so `4πR²|E_s|²/|E_i|²` gives
`σ = 4πk⁴a⁶ = 4(ka)⁴ πa²`. The magnetic dipole alone gives half the
amplitude, a quarter of the power, `(ka)⁴ πa²`. In the backward direction
the two fields add in phase (in the forward direction they partly
cancel), so the amplitude is `1 + ½ = 3/2` times the electric one, and

    σ = (3/2)² · 4πk⁴a⁶ = 9πk⁴a⁶ = 9(ka)⁴ πa².

The total scattered power is easier: the two dipoles radiate into
orthogonal field patterns, so their powers add without interference. An
electric dipole of this strength scatters `(8π/3)k⁴a⁶` in total, the
magnetic one a quarter of that, and together they give
`(8π/3)(5/4)k⁴a⁶ = (10/3)(ka)⁴ πa²`, the value Example 3.8 confirmed.

The key result is `σ ∝ k⁴ ∝ f⁴ ∝ λ⁻⁴`. Halve the frequency and the echo
of a small object falls by a factor of 16, 12 dB. This is the same law
that makes the sky blue: air molecules are tiny dipole scatterers, and
blue light, with about two-thirds the wavelength of red, is scattered
about five times more strongly. For radar it means that objects much smaller than
the wavelength nearly vanish. Raindrops are dielectric, not conducting,
so they have no magnetic dipole and carry a factor `|K|²`, with
`K = (ε − 1)/(ε + 2)` (about 0.93 for liquid water at microwave
frequencies), but the `λ⁻⁴` law is the same. This is why weather radars
work at S-band and C-band, where rain is visible, while long-range air
surveillance radars at L-band and below see through it.

**Example 3.9** (The Rayleigh law and its correction). The program checks
the dipole arithmetic, reads the ratio of the two dipole coefficients from
the series, and measures how fast the exact series approaches `9(ka)⁴`:

@@OUT 3.9@@

In the series, `b₁ ≈ −2a₁`: the two dipole coefficients have opposite
signs, so in the backscatter sum `a₁ − b₁ = 3a₁` they add, and the electric
one is twice the magnetic, as the dipole picture says. The relative
deviation from `9(ka)⁴` divided by `(ka)²` is the same, −0.185, at all
three sizes. The exact series is therefore
`9(ka)⁴[1 − 0.185(ka)² + …]`, and halving `ka` divides the error by 3.995,
close to 4. Up to `ka = 0.2` the Rayleigh law is good to better than 1 %.

#### The Resonance Region

Between `ka ≈ 0.5` and `ka ≈ 10` the curve oscillates. Two contributions
interfere. The first is the *specular* echo from the point of the sphere
nearest the radar, the reflection a mirror ball would give. The second is
a *creeping wave*: the incident wave grazes the sphere at its shadow
boundary, travels around the dark back side as a surface wave, and leaves
again towards the radar from the far shadow boundary. Measured from the
specular point, the creeping wave has extra path `2a` (from the front of
the sphere back to the tangent plane through its centre, and out again)
plus half the circumference, `πa`: in total `(2 + π)a`. The two waves come
back in and out of phase as `ka` changes, with a period

    Δ(ka) = 2π/(2 + π) = 1.222.

The creeping wave loses energy as it travels, radiating tangentially all
the way around, so it is strong only when the sphere is small in
wavelengths, and the oscillation dies away as `ka` grows.

The largest maximum comes first, at `ka = 1.028`, where the circumference
is about one wavelength. There the sphere behaves like a resonant loop:
the creeping wave returns in phase with the specular echo and almost as
strong. The cross section reaches 3.655 times the shadow area.

**Example 3.10** (The resonance peak and the creeping wave). The program
locates the peak on a fine grid, checks it against the recurrence
implementation, and lists the first maxima and minima:

@@OUT 3.10@@

The peak, 5.63 dB above the optical value, occurs at `λ = 6.111a`. The
maxima then come every 1.207 in `ka` on average, 1.2 % closer together
than the simple estimate 1.222. The difference is real physics, not a
numerical error: the creeping wave travels slightly slower than light
along the curved surface, so its electrical path is a little longer than
`(2 + π)a`. Each maximum is lower and each minimum higher than the one
before, the signature of a creeping wave that weakens as the sphere grows.
Note how low the first minimum is: at `ka = 1.744` the two contributions
nearly cancel, and the sphere returns only 0.285 of its shadow area.

#### The Optical Region

For `ka ≫ 1` the creeping wave is negligible and only the specular point
matters. Geometrical optics then gives the cross section from the
curvature at that point. For a sphere the argument takes three lines.
Rays hitting the sphere within a small distance `b` of the axis meet the
surface at an angle `θ ≈ b/a` from the normal and leave at `2θ` from the
axis. The power on the disc `πb²` is therefore spread over a cone of
half-angle `2b/a`, a solid angle `π(2b/a)² = 4πb²/a²`. The reflected
intensity is `S_i πb²/(4πb²/a²) = S_i a²/4` per steradian. An isotropic
scatterer of cross section `σ` would send `σ S_i/(4π)` per steradian.
Equating the two gives

    σ = πa².

For a general smooth surface with principal radii of curvature `ρ₁` and
`ρ₂` at the specular point, the same argument gives `σ = πρ₁ρ₂`. A flatter
surface (larger radii) spreads the reflected rays less, which makes the
echo stronger. A flat plate is the limit `ρ → ∞`, where geometrical optics
predicts an infinite cross section and diffraction (Section 3.3) has to
take over.

Total scattering in the optical region tends to `2πa²`, twice the shadow
area. This is the *extinction paradox*. The sphere reflects the power
falling on its shadow area `πa²`, as expected. But a shadow behind an
obstacle is itself a wave effect. It forms because a diffracted wave
cancels the incident wave there, and by Babinet's principle that
diffracted wave carries exactly as much power as falls on the obstacle.
It is concentrated in a narrow forward cone of angular width of order
`1/(ka)` radians, so close to the sphere it is invisible, and only far
downstream does the shadow fill in. A radar sees none of it in
backscatter, but a forward-scatter radar, with the target between
transmitter and receiver, uses exactly this effect.

**Example 3.11** (Into the optical region). The cross section at large
`ka`, and the largest deviation from `πa²` over one ripple period near
three values of `ka`:

@@OUT 3.11@@

The ripple shrinks from 13 % near `ka = 10` to 0.7 % near `ka = 50`, and
at `ka = 100` the sphere is within 0.004 dB of `πa²`. The creeping wave
weakens rapidly with electrical size because it radiates more of its
energy away per radian of travel on a sphere that is large in
wavelengths.

#### Exercises

**Exercise 3.10.** Estimate the RCS of a conducting sphere of 1 mm radius
at λ = 10 cm, and say how far the Rayleigh formula is from the exact
value.

<details><summary>Answer</summary>

`ka = 2π × 10⁻³/0.1 = 0.0628`, deep in the Rayleigh region, so
`σ = 9πk⁴a⁶ = 4.4067 × 10⁻¹⁰ m²`, which is −93.56 dBsm. The Mie series
gives 4.4035 × 10⁻¹⁰ m²: the Rayleigh formula is 0.07 % high, the
`0.185(ka)²` correction of Example 3.9.

</details>

**Exercise 3.11.** What sphere radius sits on the resonance peak at
77 GHz? At 3 GHz?

<details><summary>Answer</summary>

`a = 1.028 λ/(2π)`: 0.637 mm at 77 GHz (λ = 3.89 mm) and 1.63 cm at
3 GHz. Millimetre-sized droplets and debris are therefore at resonance
for an automotive radar, not in the Rayleigh region.

</details>

**Exercise 3.12.** A conducting ellipsoid with semi-axes `a, b, c` is
seen along its `c` axis. Its principal radii of curvature at the tip are
`a²/c` and `b²/c`. Find its optical RCS, and evaluate it for
`a = 2 m, b = 1 m, c = 4 m` and for the same body seen along its 1 m axis.

<details><summary>Answer</summary>

`σ = πρ₁ρ₂ = πa²b²/c²`. Nose-on (along the 4 m axis):
`π × 4 × 1/16 = 0.7854 m²`. Along the 1 m axis the radii are `a²/b = 4 m`
and `c²/b = 16 m`, so `σ = π × 4 × 16 = 201.06 m²`, 24 dB more. A pointed
nose seen head-on is a small target, while the same body seen side-on is
a large one.

</details>

**Exercise 3.13.** A large sphere removes `2πa²` of power from a beam,
yet a monostatic radar measures `σ = πa²`. Are these two numbers
measuring the same thing? Explain.

<details><summary>Answer</summary>

No. `2πa²` is the total power taken out of the incident wave, integrated
over all scattering directions: `πa²` is reflected, roughly isotropically
for a sphere, and another `πa²` is diffracted into a narrow forward cone
to form the shadow. The RCS `πa²` describes only the density sent
straight back, compared with an isotropic scatterer. That it equals the
reflected part is a property of the sphere (it reflects isotropically);
a plate of the same area reflects the same `πa²`-sized power into a
narrow beam and has a far larger RCS face-on.

</details>

### 3.2.3 One Sphere, Many Frequencies

A real calibration sphere has a fixed radius, and the radar has a fixed
band. Turning the normalized curve into numbers for one sphere shows
where on that curve each radar band falls.

#### A 10 cm Sphere from VHF to X-Band

`radar.sphere_rcs(radius, frequency)` multiplies the normalized curve by
`πa²` at `ka = 2πaf/c`:

```python
def sphere_rcs(radius, frequency):
    a = np.asarray(radius, dtype=float)
    return np.pi * a**2 * sphere_rcs_normalized(2.0 * np.pi * a / wavelength(frequency))
```

**Example 3.12** (A 10 cm sphere from VHF to X-band). A sphere of 10 cm
radius at 100 MHz, at 477 MHz (where `ka = 1`) and at 10 GHz:

@@OUT 3.12@@

The sphere is brightest in the resonance region, −9.42 dBsm at 477 MHz,
almost 6 dB above its optical value −15.03 dBsm. At 100 MHz it is
−32.67 dBsm, 23 dB fainter, and halving the frequency again costs another
factor of 15.9: the `λ⁻⁴` law, short of 16 by the `(ka)²` correction. At
10 GHz it is −15.19 dBsm, 0.16 dB below `πa²` because `ka = 20.96` is
still on a small ripple. A naive guess that a bigger wavelength "sees" a
target better is wrong in both directions: it is right up to the
resonance and wrong below it.

#### Calibration Spheres and Radar Bands

Radars are calibrated by measuring a target of known cross section. A
sphere is attractive because it does not depend on aspect: it can be
carried by a balloon, released from a rocket, or put into orbit, and its
RCS is the same whichever way it tumbles. The question is which `ka` the
sphere has at the radar's frequency, and how much its RCS changes across
the band.

**Example 3.13** (A calibration sphere across the radar bands). The
10 cm sphere at a frequency in each band, with its deviation from `πa²`
there and the worst deviation anywhere within ±10 % of that frequency:

@@OUT 3.13@@

At VHF the sphere is in the Rayleigh region, more than 10 dB below its
shadow area, and its RCS changes as `f⁴`, by several dB across the band. At UHF it is at
the resonance peak, 5.4 dB above. At L-band it happens to sit near `πa²`
at 1.3 GHz, but anywhere within ±10 % of that frequency it can be off by
3 dB, so an L-band calibration with this sphere would need the exact Mie
value at the exact frequency. From X-band upwards the sphere is within
0.22 dB of `πa²` everywhere, and at 77 GHz it is indistinguishable from
the optical value. The rule of thumb is that a calibration sphere should
have `ka` of at least 20, or else the Mie value at the exact frequency
must be used. The module makes the second option easy.

#### Exercises

**Exercise 3.14.** Raindrops are much smaller than the wavelength at both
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

**Exercise 3.15.** At 3 GHz the 10 cm sphere is only 0.03 dB from `πa²`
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
