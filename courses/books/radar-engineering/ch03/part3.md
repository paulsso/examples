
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

@@OUT 3.14@@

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

@@OUT 3.15@@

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

@@OUT 3.16@@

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

@@OUT 3.17@@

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

@@OUT 3.18@@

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
