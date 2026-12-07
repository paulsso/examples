
## 3.3 Flat Plates and Corner Reflectors

The sphere is the target whose physics is easiest to solve; flat surfaces
and corners are the targets that dominate real echoes. The side of a ship,
the tail fin of an aircraft, the back of a lorry and the cab of a tractor
are flat or nearly so, and the strongest returns from buildings and ships
come from corners where two or three surfaces meet at right angles. This
sub chapter treats both with the antenna theory of Chapter 2.

### 3.3.1 The Flat Plate as an Antenna

A flat conducting plate much larger than the wavelength behaves, face-on,
exactly like an aperture antenna that first receives and then transmits.
Tilted, it behaves like that antenna steered off its beam.

#### Collect, Then Reradiate

Chapter 2 showed that an aperture antenna of effective area `A_e` has
gain `G = 4πA_e/λ²`, and that a uniformly illuminated aperture has
`A_e = A`, its physical area. A plane wave falling squarely on a
conducting plate of area `A ≫ λ²` induces a uniform surface current over
the whole plate: the plate is a uniformly illuminated aperture. It
intercepts the power `S_i A`. The induced currents radiate it again, and
because they are uniform and in phase, they radiate it as an antenna of
gain `G = 4πA/λ²` would, with the beam pointing straight back. The density
at the radar is then `S_i A G/(4πR²)`, and comparison with the definition
`S_s = σS_i/(4πR²)` gives

    σ = A · G = 4πA²/λ².

The cross section is the product of the collecting area and the
reradiating gain, and it grows as the *square* of the area. A torch shone
at a mirror ball returns a dim, spread-out glint; the same torch shone
squarely at a flat mirror returns a beam into your eyes. Both mirrors
intercept similar power. What differs is the gain of the reflection.

**Example 3.14** (Collect, then reradiate). Square plates at 10 GHz,
from 10 cm to 1 m on a side, with `radar.flat_plate_rcs`; and the
effective aperture of the 1 m² plate recovered from its gain with
`radar.effective_aperture` of Chapter 2:

@@OUT 3.14@@

Doubling the side quadruples the area and multiplies the cross section by
16, +12.04 dB. A 10 cm plate, a postcard of metal, already has the
cross section of a 1.4 m² isotropic target at X-band, though at only 11
square wavelengths it is at the edge of where the formula applies. Feeding
the plate's gain into the effective-aperture formula returns exactly its
physical area: the plate is a uniform aperture, with the efficiency 1 that
Chapter 2 showed only uniform illumination can reach.

#### The Specular Flash

Tilt the plate by an angle `θ` about one of its edges. Every point of the
plate still carries current, but the points are now at different
distances from the radar, and their contributions arrive with different
phases. The *physical-optics* (PO) approximation makes this precise. It
assumes that the current on the lit side of the plate is the current an
infinite plane would carry, twice the tangential incident magnetic field,
and that there is no current on the dark side. Put the plate's side of
length `a` along `x`, from `−a/2` to `a/2`, with the tilt in the plane
containing that side. A point at `x` is nearer to the radar by
`x sin θ`, and its two-way path is shorter by `2x sin θ`. The
backscattered field is the sum over the plate of the current element's
contribution with phase `e^{i2kx sin θ}`:

    ∫_{−a/2}^{a/2} e^{i2kx sin θ} dx = a · sin(ka sin θ)/(ka sin θ).

The other side, `b`, contributes a constant factor `b`. The current's
component across the line of sight brings a factor `cos θ`, and at
`θ = 0` the result must reduce to `4πA²/λ²`. Together,

    σ(θ) = (4πa²b²/λ²) cos²θ [sin(ka sin θ)/(ka sin θ)]².

This is the far-field pattern of Chapter 2's uniform line aperture
`sin(πu)/(πu)`, with one difference: the phase advances at `2k` instead of
`k`, because the path is out and back. The plate's "beam" is therefore
half as wide as the beam of an antenna of the same size, and its first
null comes at

    sin θ = λ/(2a)

instead of `λ/a`. A tilted plate is an antenna pointed slightly away from
the radar, and the echo the radar sees is the sidelobe structure of that
antenna. The module's version uses NumPy's `np.sinc(x) = sin(πx)/(πx)`:

```python
def rect_plate_rcs(a, b, theta, frequency):
    lam = wavelength(frequency)
    th = np.asarray(theta, dtype=float)
    return 4.0 * np.pi * (a * b) ** 2 / lam**2 * np.cos(th) ** 2 * np.sinc(2.0 * a * np.sin(th) / lam) ** 2
```

with `np.sinc(2a sin θ/λ) = sin(ka sin θ)/(ka sin θ)`.

**Example 3.15** (The specular flash of a tilted plate). The 1 m × 1 m
plate at 10 GHz tilted by 0, 0.5, 1 and 2°. The program checks the closed
form against a direct numerical evaluation of the PO surface integral
(midpoint rule, 4000 points across the plate):

@@OUT 3.15@@

Half a degree of tilt costs 5.5 dB, and the echo is gone at 0.859°. The
half-power half-width of the flash is 0.380°, exactly half the 0.761°
half-width of a 1 m antenna's beam at the same wavelength. This is the
*specular flash*: a radar watching a slowly turning flat surface sees
nothing much, then a burst of echo lasting a fraction of a degree of
rotation, then nothing again. Ships rolling in a swell produce exactly
this signature, and so do the flat sides of buildings seen by a scanning
radar.

#### Sidelobes of the Flash

Beyond the first null the pattern has sidelobes, at the maxima of
`[sin x/x]²` with `x = ka sin θ`. Setting the derivative to zero gives
`tan x = x`, whose first nonzero root is `x = 1.4303π`. There the square
of the sinc is −13.26 dB, the first sidelobe level of a uniform aperture
from Chapter 2. The sidelobes then fall as `1/x²`, about 6 dB per doubling
of the angle, so a plate seen 30° off its normal is still a fair target
(Example 3.5 found 0.77 m²), but its echo there is the sum of
weak edge contributions rather than a mirror reflection.

Physical optics is accurate near the specular direction and over the
first few sidelobes. Far from it, the echo comes from the plate's edges,
and the PO current, which is wrong near the edges, gives the wrong
answer. PO also predicts the same cross section for both polarizations,
which edge diffraction does not. More accurate methods, the geometrical
theory of diffraction and full numerical solutions of Maxwell's equations,
take over there (Knott et al. 1993).

**Example 3.16** (Sidelobes of the flash, and a road sign at 77 GHz). The
program finds the first sidelobe of the 1 m plate at 10 GHz numerically
and compares it with the root of `tan(πu) = πu`. Then it takes a 60 cm ×
60 cm metal road sign seen by a 77 GHz automotive radar:

@@OUT 3.16@@

The numerically located sidelobe sits at `2a sin θ/λ = 1.4303`, 13.26 dB
below the head-on value: the same −13.26 dB that Chapter 2 found for the
uniform aperture, as it must be, since the plate is one. The road sign is
more extreme. Face-on it is a +50 dBsm target, a hundred thousand square
metres, far brighter than any car. A tenth of a degree off it has lost
4.6 dB, and at 0.186° it is in its first null. The last line is a warning:
the sign's far field begins 185 m away, so at the 20–50 m ranges where an
automotive radar cares about it, the far-field formula overstates the
flash. The phase across the sign is no longer linear, and the echo is
spread over a wider range of angles. Real automotive radars still see
large, angle-sensitive returns from signs, gantries and guard rails, and
their processing has to reject them.

#### Exercises

**Exercise 3.16.** Derive the PO integral above from the path lengths:
show that a point at `x` on a plate tilted by `θ` has a two-way path
`2x sin θ` shorter than the plate's centre, and evaluate the integral.

<details><summary>Answer</summary>

The radar is far away in the direction making angle `θ` with the plate's
normal. A point displaced by `x` along the plate is displaced by
`x sin θ` along the line of sight, towards the radar for `x > 0`. The path
out and the path back are each shorter by `x sin θ`. With `e^{i2kx sin θ}`,
`∫_{−a/2}^{a/2} e^{i2kx sin θ} dx = [e^{i2kx sin θ}/(i2k sin θ)]` between
the limits, which is `2 sin(ka sin θ)/(2k sin θ) = a sin(ka sin θ)/(ka sin θ)`.

</details>

**Exercise 3.17.** Find the half-power half-width of the 60 cm road sign's
flash at 77 GHz. By what factor is it narrower than the 1 m plate's flash
at 10 GHz?

<details><summary>Answer</summary>

Half power is at `2a sin θ/λ = 0.4429`, so
`θ = asin(0.4429 × 3.893 mm/1.2 m) = 0.0823°`. The 1 m plate at 10 GHz
has 0.380°, 4.6 times wider. The width scales as `λ/a`:
`(29.98/1)/(3.893/0.6) = 4.6`.

</details>

**Exercise 3.18.** Physical optics gives the same RCS for horizontal and
vertical polarization. Why is that plausible near the specular direction
and wrong far from it?

<details><summary>Answer</summary>

Near specular, the echo is dominated by the large uniform current in the
middle of the plate, where the infinite-plane current `2n̂ × H_i` is
correct for either polarization. Far from specular, the central currents
cancel (the sinc's nulls and small sidelobes) and what remains comes from
the edges. Near an edge, the true current depends strongly on whether the
incident electric field is parallel or perpendicular to it, so the two
polarizations give different echoes. PO ignores this, so its wide-angle
sidelobes are only rough estimates.

</details>

### 3.3.2 The Trihedral Corner Reflector

A plate is a superb target only if it faces the radar. A corner reflector
gives almost the same peak return and does not need to be aimed precisely.

#### Three Bounces Back to the Source

A *trihedral* is three flat plates joined at right angles, like the
corner of a room. The *triangular* trihedral has triangular faces: in
coordinates with the corner at the origin, its faces lie in the planes
`x = 0`, `y = 0` and `z = 0`, and its edges run from the origin to
`(a, 0, 0)`, `(0, a, 0)` and `(0, 0, a)`. A ray entering the corner with
direction `(d_x, d_y, d_z)` and reflecting off the plane `x = 0` has its
`x` component reversed. Reflecting off the other two planes reverses the
other two components. After three reflections, in any order,

    (d_x, d_y, d_z) → (−d_x, −d_y, −d_z):

the ray goes back exactly the way it came, whatever its direction. Cat's
eyes in roads, the reflectors on bicycles and the retroreflectors left on
the Moon all use this property.

Not every ray that enters is returned. Look along the trihedral's
symmetry axis `(1, 1, 1)/√3`. The opening is the equilateral triangle
through the three edge tips, with side `a√2` and area `(√3/2)a²`, square
to the line of sight. The three reflections act on positions as on
directions: a ray that enters at a point `p` of the opening, measured from
the axis, leaves through the point `−p`. A ray contributes to the echo
only if `−p` is also inside the opening, so the effective area is the
overlap of the triangle with its own reflection through the centre: a
regular hexagon with two thirds of the triangle's area,

    A_eff = (2/3)(√3/2)a² = a²/√3.

The trihedral therefore behaves on its axis as a flat plate of area
`a²/√3` facing the radar:

    σ = 4π(a²/√3)²/λ² = 4πa⁴/(3λ²).

**Example 3.17** (Three reflections reverse a ray). The program reflects a
random direction off the three planes, computes the hexagon by clipping
the opening against its reflection, and traces 300,000 rays into the
corner, counting those that leave after three reflections:

@@OUT 3.17@@

The exact overlap is 0.5774 m², two thirds of the 0.8660 m² opening, which
is `a²/√3`. The ray trace, a completely different computation that knows
nothing about hexagons, agrees within its statistical error of 0.0015 m²
(the standard error of a Monte Carlo fraction, `√(p(1 − p)/N)` times the
sampled area). So `radar.trihedral_rcs(a, f)` is the cross section of a
plate of area `a²/√3`, and the program checks that identity too.

#### A Wide Cone of Strong Return

Off the axis the same construction works: project the opening onto a
plane square to the line of sight, reflect it through the projected
corner, and take the overlap. As the trihedral turns, the projected
triangle shrinks and slides off its reflection, and the overlap falls
slowly. This is geometrical optics again. It assumes the overlap is many
square wavelengths, and it ignores rays that bounce only once or twice,
which return to the radar only in special directions (a single face
seen at normal incidence, for instance, gives its own plate flash).

**Example 3.18** (The trihedral's wide cone). The effective area, from
the exact polygon overlap and from the ray trace, as the radar moves off
the axis in azimuth at the axis' elevation (35.26° above each face):

@@OUT 3.18@@

The overlap and the ray trace agree within three standard errors at every
angle. The cross section is down only 2 dB at 20° and 3 dB at 23.9°. A
flat plate's flash has a half-power half-width of 0.380°; the trihedral's
is 63 times wider. This is why corner reflectors, not plates, are used
wherever a strong echo is needed from an object that is not precisely
aimed: on small boats, whose fibreglass hulls are nearly invisible to
radar, on buoys and channel markers, and as calibration targets.

#### Calibration Targets for SAR and Automotive Radar

A trihedral's peak cross section is one third of that of a plate of
side `a`: `4πa⁴/(3λ²)` against `4πa⁴/λ²`, a difference of −4.77 dB. In
return it needs no precise aiming, and its RCS is known from its
dimensions alone. Imaging radars are calibrated with trihedrals placed at
surveyed positions. In a SAR image (Chapter 12) each one appears as a
bright point whose position checks the image geometry and whose
brightness, compared with `4πa⁴/(3λ²)`, fixes the absolute scale.
Automotive radars are tested with small trihedrals on posts, because the
same 1 m reflector that suits a satellite would be absurdly bright at
77 GHz.

**Example 3.19** (Reflectors for X-band SAR and a 77 GHz sensor). The
edge length for a given cross section follows from inverting the formula,
`a = (3σλ²/(4π))^{1/4}`:

@@OUT 3.19@@

A 1 m trihedral gives 36.68 dBsm at X-band, enough to stand out against
almost any ground clutter in a SAR image. For +40 dBsm the edges grow to
1.21 m, and the reflector's weight and its flatness tolerance (a fraction
of a wavelength over the whole face) become engineering problems. At
77 GHz the same 1 m reflector is 54.41 dBsm, 17.73 dB more, because `σ`
grows as `f²` at fixed size. A 10 dBsm automotive test target needs edges
of only 7.76 cm. The fourth root in the edge formula is forgiving: 20 dB
more cross section needs only `10^{20/40} = 3.16` times the edge.

#### Exercises

**Exercise 3.19.** What edge length gives a 30 dBsm trihedral at 10 GHz?

<details><summary>Answer</summary>

`a = (3σλ²/(4π))^{1/4}` with `σ = 1000 m²` and `λ = 0.029979 m`:
`a = 0.6806 m`.

</details>

**Exercise 3.20.** Show that the overlap of an equilateral triangle with
its reflection through its centre is a regular hexagon of two thirds of
the triangle's area.

<details><summary>Answer</summary>

The reflected triangle points the other way, and the two form a
six-pointed star. Divide each side of the original triangle into thirds.
The reflected triangle's sides pass through these division points, so each
cuts off a corner triangle of side one third. Each such corner has
`(1/3)² = 1/9` of the area, and three of them remove `3/9 = 1/3`, leaving
a hexagon with all sides equal to one third of the triangle's side and
`2/3` of its area.

</details>

**Exercise 3.21.** A *dihedral* is two plates at right angles. Show that
it returns a ray to the source for any direction in the plane
perpendicular to its fold line, but not for other directions. What does
this mean for its RCS pattern?

<details><summary>Answer</summary>

Put the fold line along `z` and the plates in `x = 0` and `y = 0`. Two
reflections reverse `d_x` and `d_y` but leave `d_z` unchanged, so the ray
returns along its incoming direction only if `d_z = 0`. The dihedral is a
retroreflector in one plane: its RCS is broad (like a trihedral's) as it
turns about the fold line, and narrow (like a plate's flash) as it tilts
out of that plane. Ships' superstructures, where walls meet decks, are
full of dihedrals, which is one reason their RCS is so large near
broadside.

</details>
