# Chapter 2 — Antennas and Propagation

[Chapter 1](01-radar-equation.md) wrote the radar equation with two symbols that it did not
explain. The gain `G` appeared squared, once for the transmitted beam and
once for the received echo, and the path was empty space, so the echo
fell exactly as `R⁻⁴`. This chapter opens both boxes. The antenna decides
how much of the transmitter's power reaches a target, how much of the
echo the receiver collects, and how finely the radar can tell two
directions apart. The path is rarely empty: the Earth curves away, the
air bends and absorbs the waves, and a smooth sea acts as a mirror that
sends a second copy of every ray.

The central idea of the first three sub chapters comes from signals and
systems: the far-field pattern of an antenna is the Fourier transform of
the way its aperture is illuminated, with angle in the role of frequency.
A wide aperture makes a narrow beam, as a long record makes a sharp
spectral line. A uniform illumination gives the `sinc` pattern and its
−13.26 dB sidelobes, as a rectangular window does, and tapering costs
gain exactly as a window costs signal-to-noise ratio. Light diffracting
through a slit or a pinhole obeys the same mathematics, which is why the
first null of a circular dish sits at the `1.22 λ/D` of the Rayleigh
criterion in optics.

The last sub chapter follows the wave from the antenna to the target over
a real Earth. The radar horizon limits how far a low target can be seen.
Reflection from the sea splits the coverage into lobes, 12 dB above free
space, and nulls where no transmitter power can help, and beyond the last
lobe the echo of a low target falls as `R⁻⁸` instead of `R⁻⁴`.
Atmospheric absorption adds a loss that grows with range, and turns
[Chapter 1](01-radar-equation.md)'s fourth-root law into an equation whose solution needs
Lambert's `W` function.

After this chapter you can convert between gain, effective aperture and
beamwidth, compute the pattern of a line or circular aperture with any
taper and read off its beamwidth, nulls, sidelobes and efficiency, and
predict where a target near the sea will fade and how much range the
atmosphere costs. The patterns return in [Chapter 10](10-phased-arrays.md), where an array of
elements makes the Fourier transform a discrete one, and the taper loss
returns in [Chapter 6](06-pulse-compression.md#632-the-price-of-a-taper) as the cost of a window on a compressed pulse. The
notebook `notebooks/ch02-antennas-propagation.ipynb` draws every pattern
and coverage diagram that this text describes in words.

## 2.1 Gain and Effective Aperture

An antenna does two jobs. On transmit it concentrates power into a
direction; on receive it collects power from a direction. The first job
is measured by the *gain*, the second by the *effective aperture*, an
area. Reciprocity makes them the same property of the antenna, related by
the factor `λ²/(4π)`.

### 2.1.1 Directivity and Gain

The reference point for every antenna is the *isotropic radiator*, which
sends the same power in every direction. No real antenna is isotropic,
but it is the yardstick for concentration, which is why gains are quoted
in dBi, decibels relative to isotropic.

#### Radiation Intensity and Directivity

Let an antenna radiate a total power `P_rad`. Far from it, the power flows
outward along radii, and the power per unit solid angle in the direction
`(θ, φ)` is the *radiation intensity* `U(θ, φ)`, in watts per steradian.
A solid angle is the area a cone cuts out of a sphere, divided by the
radius squared. The whole sphere is `4π` steradians (sr). The isotropic
radiator spreads `P_rad` evenly, so its intensity is `P_rad/(4π)` in every
direction. The *directivity* of a real antenna is its intensity relative to
that:

    D(θ, φ) = U(θ, φ) / (P_rad/(4π)) = 4π U(θ, φ) / P_rad.

The *gain* is the same ratio taken relative to the power `P_in` accepted at
the antenna's terminals rather than the power radiated,

    G(θ, φ) = 4π U(θ, φ) / P_in = e_r D(θ, φ),

where `e_r = P_rad/P_in ≤ 1` is the *radiation efficiency*. It accounts for
the power the antenna turns into heat in its conductors, dielectric and
radome. For the large reflector and array antennas of radar, `e_r` is
close to 1 and the two words are often used interchangeably. When a
single number is quoted, as in "a 40 dBi antenna", it is the maximum, on
the axis of the beam.

At range `R` along the beam axis, the power density of the transmitted
wave is the isotropic density times the gain:

    S = P_t G / (4π R²)   (W/m²).

The product `P_t G` is the *effective isotropic radiated power* (EIRP): the
power an isotropic radiator would need to produce the same density on the
beam axis. An antenna does not create power; it redistributes it, more
in some directions and less in others. A bare bulb lights a whole room
dimly, and the same bulb in a torch with a reflector throws a bright
spot. The bulb's wattage is the same; the reflector is the gain.

**Example 2.1** (What 40 dBi buys). [Chapter 1](01-radar-equation.md)'s S-band surveillance radar
transmits `P_t = 1 MW` peak through a 40 dBi antenna. At 100 km an
isotropic radiator would give a density of `P_t/(4πR²)`; the antenna
multiplies it by `G = 10⁴`. In decibels, `60 + 40 − 10 log₁₀ 4π − 20 log₁₀ 10⁵`
gives the density in dBW/m²:

```text
--- Example 2.1: What 40 dBi buys
P_t = 1 MW, R = 100 km: isotropic density P_t/(4 pi R^2) = 7.9577e-06 W/m^2
with G = 40 dBi on the beam axis: 0.07958 W/m^2 = -10.99 dBW/m^2
EIRP = P_t G = 100 dBW = 10 GW
```

Eight microwatts per square metre become 80 milliwatts. The EIRP of
10 GW is not a power anyone generates; it is what an isotropic
transmitter would need to match the beam on its axis. In decibels the
arithmetic is a column of sums, as in [Chapter 1](01-radar-equation.md)'s link budget ([§1.3.3](01-radar-equation.md#133-the-link-budget-in-decibels)).

#### Beam Solid Angle

Integrate the directivity over the whole sphere. Since
`∫ U dΩ = P_rad`, the definition gives

    ∫ D(θ, φ) dΩ = 4π.

Directivity is therefore a budget: an antenna can raise `D` in one
direction only by lowering it elsewhere, and its average over the sphere
is always 1. Imagine that the antenna radiates its whole power uniformly
into a solid angle `Ω_A` and nothing outside it. Then `D = 4π/Ω_A` inside.
For a real antenna the *beam solid angle* is defined as the integral of
the normalized power pattern, and the same relation holds, because the
peak intensity times `Ω_A` must equal the total power:

    Ω_A = ∫ |E(θ, φ)/E_max|² dΩ,     D_max = 4π/Ω_A.

A real beam is not a sharp-edged cone; `Ω_A` counts its rounded main lobe
and its sidelobes, weighted by their power. The picture still makes a
40 dBi antenna concrete: it is equivalent to one that puts all its power
into one ten-thousandth of the sky.

Small solid angles are measured in square degrees: a small square of
side `a` radians has solid angle `a²` sr, so one square degree is
`(π/180)²` sr.

**Example 2.2** (The sky in square degrees). Count the square degrees on
the whole sphere, and find the square beam that a 40 dBi antenna is
equivalent to:

```text
--- Example 2.2: The sky in square degrees
whole sphere: 4 pi sr = 41252.96 deg^2
G = 40 dBi: Omega_A = 4 pi/G = 1.2566e-03 sr = 4.1253 deg^2, a square 2.031 deg on a side
```

The sky holds 41 253 square degrees, a number worth remembering. A 40 dBi
antenna squeezes its power into 4.13 of them, a patch 2.03° on a side, so
it needs about ten thousand beam positions to cover the whole sky once.
Its actual half-power width will turn out to be 1.852° (Example 2.11),
narrower than the square because the solid angle also counts the
sidelobes and the shoulders of the main lobe.

#### Exercises

**Exercise 2.1.** A 77 GHz automotive sensor feeds 10 dBm into a 25 dBi
antenna. What is its EIRP in dBm and in watts, and what power density
does it produce on the beam axis at 100 m?

<details><summary>Answer</summary>

EIRP = 10 + 25 = 35 dBm = 3.162 W. The density is
`3.162/(4π · 100²) = 2.516 × 10⁻⁵ W/m²`. A milliwatt-class transmitter
produces, at 100 m, a density 35.0 dB below that of the megawatt
surveillance radar at 100 km: 95 dB less EIRP, a thousand times closer.

</details>

**Exercise 2.2.** What square beam is a 30 dBi antenna equivalent to?

<details><summary>Answer</summary>

`Ω_A = 41 253/1000 = 41.25 deg²`, a square 6.42° on a side. Ten decibels
less gain widens each side of the equivalent square by `√10`.

</details>

**Exercise 2.3.** An antenna has a directivity of 41 dBi and loses 1 dB in
its feed and radome. What is its gain, and what fraction of the input
power is radiated? Why does the radar equation use the gain and not the
directivity?

<details><summary>Answer</summary>

`G = 40 dBi`, and `e_r = 10^{−0.1} = 0.7943`. The radar equation counts
the power delivered by the transmitter, which reaches the antenna's
terminals, so the dissipated part must be charged against it. The same
loss counts again on receive, where it also adds thermal noise
([Chapter 4](04-noise-detection.md)).

</details>

### 2.1.2 Effective Aperture and Reciprocity

On receive, an antenna behaves like a net held up against the incoming
wave, and the power it catches is the incident density times an area,
the *effective aperture* `A_e`. For a large dish this is close to the
dish's area; for a thin wire it is far larger than the wire. Either way,
`A_e` is fixed by the gain.

#### Receiving Area

Let a plane wave of power density `S` (W/m²) arrive from the direction
`(θ, φ)`. The power that the antenna delivers to a matched load is

    P_r = S · A_e(θ, φ),

which defines `A_e`. *Reciprocity*, a property of Maxwell's equations in
linear media, says that an antenna's pattern is the same on transmit and
receive. So `A_e(θ, φ)` is proportional to `G(θ, φ)`, with a constant that
is the same for every antenna:

    A_e = G λ²/(4π),     G = 4π A_e/λ².

The next topic shows why the constant is `λ²/(4π)`. For an aperture
antenna, a dish or a flat array, a uniformly illuminated aperture of
physical area `A` has `A_e = A`, and any other illumination has
`A_e = η A` with an *aperture efficiency* `η < 1`. For a circular dish of
diameter `D` with uniform illumination, then,

    G = 4π (πD²/4)/λ² = (πD/λ)².

The gain grows as the square of the diameter measured in wavelengths, a
theme of the whole chapter: an antenna's properties depend on its size
only through `D/λ`.

**Example 2.3** (The aperture of the 40 dBi dish). [Chapter 1](01-radar-equation.md)'s radar has
`G = 40 dBi` at 3 GHz. The functions `radar.effective_aperture(gain_db,
frequency)` and `radar.gain_from_aperture(effective_area, frequency)`
convert between the two forms:

```python
def effective_aperture(gain_db, frequency):
    return from_db10(gain_db) * wavelength(frequency) ** 2 / (4.0 * np.pi)
```

```text
--- Example 2.3: The aperture of the 40 dBi dish
f = 3 GHz, lam = 0.099931 m: A_e = G lam^2/(4 pi) = 7.947 m^2
uniformly lit circle of that area: D = 3.181 m;  (pi D/lam)^2 = 40.00 dBi
lam/D = 0.031416 = pi/100 = 0.031416
```

A 40 dBi antenna at 3 GHz collects echoes over 7.947 m², the area of a
uniformly lit dish 3.181 m across. The last line saves arithmetic later:
`(πD/λ)² = 10⁴` means `λ/D = π/100` exactly, so every beamwidth of this
dish in units of `λ/D` converts to radians by multiplying by `π/100`.

With `A_e` in hand, the radar equation of [§1.3.1](01-radar-equation.md#131-following-the-power) reads step by step: the
echo density `P_t G σ/((4π)² R⁴)` times `A_e = Gλ²/(4π)` is
`P_t G² λ² σ/((4π)³ R⁴)`. One `G` comes from transmission and one,
disguised as `A_e`, from reception.

#### Why the Factor Is λ²/(4π)

The factor `λ²/(4π)` follows from a classic thermodynamic argument. Put
the antenna inside a large closed box whose walls are at temperature `T`,
and connect it to a matched resistor at the same temperature. The box is
filled with blackbody radiation. At radio
frequencies, where `hf ≪ kT`, the Rayleigh–Jeans law gives the brightness
of that radiation: in one polarization, the power per unit area, per unit
solid angle and per hertz is `kT/λ²`. The antenna receives one
polarization from every direction, so in a bandwidth `B` it delivers

    P_antenna = B ∫ (kT/λ²) A_e(θ, φ) dΩ

to the resistor. The resistor delivers its thermal noise power `kTB` ([§4.1.1](04-noise-detection.md#411-thermal-noise)) to the antenna, which radiates it into the box. In
equilibrium the two flows must be equal, which requires

    ∫ A_e(θ, φ) dΩ = λ².

Every antenna, large or small, collects exactly `λ²` when its effective
area is summed over all directions. A dish spends that budget on a narrow
cone; a dipole spreads it over most of the sky. Now use
reciprocity, `A_e(θ, φ) = c G(θ, φ)`, and the fact that
`∫ G dΩ = 4π e_r`, which is 4π for a lossless antenna ([§2.1.1](#211-directivity-and-gain)). Then
`c · 4π = λ²`, and `A_e = Gλ²/(4π)`.

In terms of the beam solid angle, `∫ A_e dΩ = A_e,max Ω_A = λ²`, so

    Ω_A = λ²/A_e.

A wide aperture makes a narrow beam. This is the diffraction limit of
optics, and in Fourier language an uncertainty relation between the
extent of the aperture and that of its pattern, the same mathematics as
`Δx Δp ≥ ħ/2` in the quantum mechanics book, §3.3.

**Example 2.4** (The Airy beam collects λ² over the sky). The pattern of a
uniformly lit circular aperture is derived in [§2.2.2](#222-the-circular-aperture). It is
`E = 2J₁(x)/x`, with `x = π(D/λ) sin θ`. For a large dish the beam is
narrow, so `sin θ ≈ θ`, and the solid angle element near the axis is
`dΩ ≈ 2π θ dθ`. Changing variables to `x`,

    Ω_A = ∫ |E|² dΩ = (λ/D)² (2/π) ∫₀^∞ (2J₁(x)/x)² x dx.

A table of integrals gives `∫₀^∞ J₁(x)²/x dx = 1/2`, so the last integral is
2 and `Ω_A = (4/π)(λ/D)² = λ²/A`. The program evaluates the integral by
the trapezoid rule on `0 ≤ x ≤ 2000π`, adding the mean of the slowly
decaying tail, `4/(πX)` beyond `X`:

```text
--- Example 2.4: The Airy beam collects lambda^2 over the sky
integral of (2J1(x)/x)^2 x dx over [0, inf) = 2.00000 (exact 2)
beam solid angle Omega_A = 1.27324 (lam/D)^2 = 4/pi (lam/D)^2 = lam^2/A
A x Omega_A / lam^2 = 1.00000
```

The collecting area times the beam solid angle is `λ²` to five digits:
the thermodynamic identity, checked against an explicit pattern.

#### Aperture Efficiency and Frequency Scaling

A real reflector falls short of `A_e = A` for several reasons, each a
factor in `η`. The feed's illumination is tapered
towards the rim (a *taper efficiency*, the subject of
[§2.3.2](#232-what-a-taper-costs)); some of the feed's power misses the
reflector altogether (*spillover*); the feed and its struts block part of
the aperture (*blockage*); and the surface is not a perfect paraboloid
(*surface error*, also in [§2.3.2](#232-what-a-taper-costs)). The product of these factors is
typically between about one half and three quarters.
Since the gain of a fixed aperture is `G = 4πηA/λ²`, the efficiency
enters the radar equation twice, as `η²`.

The formula `G = 4πA_e/λ²` also says that the same dish has more gain at
a higher frequency: the gain grows as `f²` and the beam narrows as `1/f`.
That is one reason why airborne and automotive radars, with little room
for an antenna, run at X band and above.

**Example 2.5** (One dish at two frequencies, and a 77 GHz antenna). Keep
the 7.947 m² aperture of Example 2.3 and change the frequency, then ask
how large a 25 dBi antenna must be at 77 GHz:

```text
--- Example 2.5: One dish at two frequencies, and a 77 GHz antenna
  A_e = 7.947 m^2 at  3.0 GHz: G = 40.00 dBi, HPBW = 1.029 lam/D = 1.852 deg
  A_e = 7.947 m^2 at 10.0 GHz: G = 50.46 dBi, HPBW = 1.029 lam/D = 0.556 deg
  77 GHz (lam = 3.8934 mm), G = 25 dBi: A_e = 3.8146 cm^2, a square 19.53 mm on a side
```

At 10 GHz the same dish gains `20 log₁₀(10/3) = 10.46 dB` and its beam
shrinks from 1.852° to 0.556° (the beamwidth formula `1.029 λ/D` comes in
[§2.2.2](#222-the-circular-aperture)). At 77 GHz a 25 dBi antenna fits in a square two centimetres on a
side, which is why an automotive radar hides behind a bumper. Which
frequency is "better" depends on what is held fixed. At fixed aperture
area the radar equation becomes `P_t A_e² σ/(4π λ² R⁴ k T₀ B F L)`, and
the SNR grows as `f²`. At fixed gain (fixed beamwidth) the SNR falls as
`1/f²`, because the smaller antenna collects less of the echo.

#### Exercises

**Exercise 2.4.** What dish diameter gives 40 dBi at 3 GHz with an
aperture efficiency of 0.6?

<details><summary>Answer</summary>

`A_e = 7.947 m² = 0.6 · πD²/4`, so `D = 4.107 m`, against 3.181 m for a
uniformly lit dish. The diameter grows by `1/√0.6 = 1.291`.

</details>

**Exercise 2.5.** A half-wave dipole has a directivity of 1.64 (2.15 dBi).
What is its effective aperture in units of `λ²`, and in cm² at 3 GHz? Why
can a wire a few millimetres thick collect power over an area so much
larger than its cross section?

<details><summary>Answer</summary>

`A_e = 1.64 λ²/(4π) = 0.1305 λ²`, which is 13.03 cm² at `λ = 9.993 cm`.
The wire's reradiated field interferes with the incoming wave over a
region about a wavelength across, and draws power from all of it. The
receiving area is set by the pattern, through `∫ A_e dΩ = λ²`, not by the
metal.

</details>

**Exercise 2.6.** Keep the 3.181 m dish of Example 2.3 and move
[Chapter 1](01-radar-equation.md)'s radar from 3 GHz to 6 GHz, with everything else unchanged. Show that
the single-pulse SNR rises by 6.02 dB, and check it with
`radar.radar_equation_snr`.

<details><summary>Answer</summary>

At fixed `A_e` the gain rises by `20 log₁₀ 2 = 6.02 dB`, so `G²` rises
by 12.04 dB, while `λ²` falls by 6.02 dB: the net is +6.02 dB. The
function gives +6.02 dB when called with 46.02 dBi at 6 GHz. Hold the gain
fixed instead, and the SNR falls by 6.02 dB.

</details>

## 2.2 The Far Field Is a Fourier Transform

Gain tells how strongly an antenna concentrates power, but not where it
goes. For that we need the *pattern*, the field radiated in every
direction. Every point of an aperture radiates a small wave, and far away
the waves add with phases set by their path lengths. Along a direction
tilted by `θ`, the path from the point `x` is shorter by `x sin θ`, a phase
linear in `x`, so the sum over the aperture is a Fourier integral. This is
diffraction through a slit, and it turns antenna design into window
design.

### 2.2.1 The Line Aperture

Start with a line of length `D`, or a rectangular aperture seen in one of
its principal planes. The *illumination* `w(x)` is the field amplitude
across it, set by a reflector's feed or an array's weights.

#### Path Differences and the Far-Field Condition

Place the aperture on the `x` axis from `−D/2` to `D/2`, and an observer at
distance `r` from its centre, in a direction at angle `θ` from the normal.
The distance from the point `x` to the observer is

    ρ(x) = √(r² − 2rx sin θ + x²) ≈ r − x sin θ + x² cos² θ/(2r) + … .

Each point contributes a wave proportional to `w(x) e^{−ikρ(x)}/ρ(x)`, with
wavenumber `k = 2π/λ`. Here the sign convention matters for the first
time in this chapter. The course writes a wave that has travelled a path
`ℓ` with the factor `e^{−ikℓ}`, the convention that also gives the echo
phase `e^{−i4πR/λ}` of `radar.slow_time_samples` in [§8.1.2](08-doppler-processing.md#812-fast-time-and-slow-time).

The *far field*, or *Fraunhofer region*, is where the quadratic term can be
dropped. Then the amplitude factor `1/ρ` is the same `1/r` for every
point, the common phase `e^{−ikr}` comes out of the integral, and what is
left is

    E(θ) ∝ ∫_{−D/2}^{D/2} w(x) e^{ikx sin θ} dx.

The quadratic term is largest at the edges, `x = ±D/2`, where it is
`D²/(8r)` on axis. The usual criterion asks that this path error be at
most `λ/16`, a phase error of `π/8 = 22.5°`, which gives the *far-field
distance*

    r ≥ 2D²/λ.

Inside that distance, in the *Fresnel region*, the beam has not yet
formed and the pattern still depends on range.

**Example 2.6** (Where the far field begins). Compute `2D²/λ` for the
3.181 m dish at 3 GHz, a 5 m X-band SAR antenna at 9.6 GHz, and a 5 cm
automotive antenna at 77 GHz, and check the edge path error there against
`λ/16` with the exact square root:

```text
--- Example 2.6: Where the far field begins
  S-band dish         D = 3.181 m, f =  3.0 GHz: 2D^2/lam =   202.52 m; edge path error 0.06250 lam (22.50 deg)
  X-band SAR antenna  D = 5.000 m, f =  9.6 GHz: 2D^2/lam =  1601.11 m; edge path error 0.06250 lam (22.50 deg)
  77 GHz sensor       D = 0.050 m, f = 77.0 GHz: 2D^2/lam =     1.28 m; edge path error 0.06249 lam (22.50 deg)
```

The surveillance radar's beam forms within 200 m, and the SAR antenna's
1.6 km is trivial against the hundreds of kilometres from orbit. For the
automotive sensor, a pedestrian next to the bumper is in the near field,
where the textbook pattern does not yet apply. Large, high-frequency
apertures have the longest near fields.

#### The Pattern Integral

Measure position in units of the aperture length, `ξ = x/D`, and angle by

    u = (D/λ) sin θ,

so that `kx sin θ = 2π(x/λ) sin θ = 2πuξ`. The far-field pattern becomes

    E(u) = ∫_{−1/2}^{1/2} w(ξ) e^{i2πuξ} dξ.

That is the whole theory of the line aperture: the pattern is the Fourier
transform of the illumination, with `ξ` in the role of time and `u` in the
role of frequency. The variable `u` measures angle in units of `λ/D`, so
every result about functions of `u` holds for any aperture size; only the
conversion `θ = arcsin(uλ/D) ≈ uλ/D` depends on `D/λ`.

Two facts follow at once. First, the *visible region* is `|sin θ| ≤ 1`,
or `|u| ≤ D/λ`. A large aperture shows a long stretch of its transform,
with many sidelobes; an aperture smaller than a wavelength shows only
part of the main lobe, which is why small antennas have broad patterns.
Second, a wide illumination gives a narrow pattern, the trade the
python-audio course, Chapter 8, describes for a window: a longer record
narrows every spectral line. The antenna is the slit, and its far-field
pattern is what a screen far behind the slit would show.

The course computes the integral numerically, so that any illumination,
even an array of weights, can be handled. The function
`radar.line_aperture_pattern(u, taper="uniform", n_points=2000)` applies
the midpoint rule on `n_points` cells:

```python
x = (np.arange(n_points) + 0.5) / n_points - 0.5
w = aperture_taper(taper, x) if isinstance(taper, str) else np.asarray(taper, dtype=float)
e = np.cos(2.0 * np.pi * np.multiply.outer(u, x)) @ w   # symmetric taper: the sine part cancels
return e / np.sum(w)
```

For a symmetric taper the sine part vanishes, so the function keeps only
the cosine; for the same reason the sign convention does not matter here.
The division by `Σw` normalizes the pattern to `E(0) = 1`.

**Example 2.7** (The pattern integral by the midpoint rule). For uniform
illumination the integral is `sin(πu)/(πu) = sinc u` exactly. The midpoint
rule's error for `∫ f` over an interval is `−(h²/24)[f′(b) − f′(a)]` to
leading order, with `h` the cell width. Here `f = cos(2πuξ)`, so the
computed pattern exceeds `sinc u` by `h² πu sin(πu)/6`. Compare the module
with `np.sinc` for two cell counts:

```text
--- Example 2.7: The pattern integral by the midpoint rule
  n_points =  500: max |E - sinc u| over 0 <= u <= 5 = 9.45e-06  (h^2 max(pi u |sin pi u|)/6 = 9.45e-06)
  n_points = 2000: max |E - sinc u| over 0 <= u <= 5 = 5.91e-07  (h^2 max(pi u |sin pi u|)/6 = 5.90e-07)
  error ratio 16.00 for 4x the points (second order: 16)
```

The error formula predicts the measured error to two digits, and four
times as many points cut it sixteenfold: the rule is second order here,
because `cos(2πuξ)` is not periodic on the aperture and its end
derivatives do not cancel. On a periodic integrand the same rule
converges much faster, as the computational-physics book, §5.3.2, shows.
The default 2000 points keep the error below 10⁻⁶ out to `u = 5`; since
the error grows with `u`, patterns far into the sidelobes need more
points.

#### Beamwidth, Nulls and Sidelobes

Three numbers summarize a pattern. The *half-power beamwidth* (HPBW) is
the width of the main lobe where the power `|E|²` is above half its peak
(−3.01 dB). The *first null* is where `|E|` first reaches zero. The *peak
sidelobe level* is the largest `|E|` outside the main lobe, as
`20 log₁₀ |E|`: `E` is a field amplitude, and the dB is of its square, the
power.

For the uniform line all three follow from `sinc u`:

- Half power: `sinc²(u) = 1/2` at `u = 0.4429`, so the HPBW is
  `0.8859 λ/D` radians for small angles.
- Nulls: `sin(πu) = 0` at every nonzero integer, so the first null is at
  `u = 1`, an angle `λ/D`, and the main lobe is `2λ/D` wide between nulls.
- Sidelobes: the extrema of `sin(πu)/(πu)` are where its derivative
  vanishes, `πu cos(πu) − sin(πu) = 0`, that is `tan(πu) = πu`. The first
  root beyond the main lobe is `u = 1.4303`, slightly before the midpoint
  1.5 between the nulls, because the `1/(πu)` envelope is falling.

The module's `radar.beam_metrics(pattern)` finds the three numbers for any
symmetric pattern by root finding (`brentq`) and bounded minimization, so
the closed forms are an independent check:

**Example 2.8** (Beamwidth, null and sidelobe of the uniform line).

```text
--- Example 2.8: Beamwidth, null and sidelobe of the uniform line
beam_metrics: HPBW = 0.8859 lam/D, first null 1.0000, peak sidelobe -13.26 dB
closed form: sinc^2(u) = 1/2 at u = 0.4429; tan(pi u) = pi u at u = 1.4303, sinc = -0.21723 (-13.26 dB)
```

The first sidelobe of a uniformly lit aperture is 13.26 dB below the
peak, whatever its size or frequency. It is the same −13.26 dB that the
python-audio course, Chapter 8, lists for the rectangular window, because
it is the same function. The sidelobes after it fall off with the `1/(πu)`
envelope, 6 dB per octave of `u`. For a radar this number is a real
problem. A target in the first sidelobe appears with 26.5 dB less echo
power than in the main beam (the pattern counts twice, on transmit and
receive), so a large aircraft in a sidelobe can look like a small one in
the main beam, in the wrong direction.

#### Exercises

**Exercise 2.7.** An airport approach radar at 2.8 GHz has a reflector
5 m wide. How far away must a probe be to measure its horizontal pattern?

<details><summary>Answer</summary>

`2D²/λ = 2 · 25/0.10707 = 467 m`. Test ranges for large antennas are long,
or use a reflector to make a plane wave close to the antenna.

</details>

**Exercise 2.8.** Expand `sinc²(u) ≈ 1 − (πu)²/3` near the peak and
estimate the half-power beamwidth from this quadratic. Why does the
estimate come out low?

<details><summary>Answer</summary>

`1 − (πu)²/3 = 1/2` gives `u = √(3/(2π²)) = 0.3898`, a beamwidth of 0.7797
against the exact 0.8859. The next term of the series, `+2(πu)⁴/45`, is
positive, so the quadratic falls faster than `sinc²` and reaches half
power too early.

</details>

**Exercise 2.9.** A flat array of length `D` scans its beam electronically
to the angle `θ₀` ([§10.1.1](10-phased-arrays.md#1011-elements-phases-and-steering)). Its pattern is `E(u − u₀)` with
`u₀ = (D/λ) sin θ₀`. Show that the beamwidth in angle grows as `1/cos θ₀`,
and evaluate the factor at 60°.

<details><summary>Answer</summary>

The half-power points are at fixed `Δu = ±0.4429` about `u₀`. Since
`du = (D/λ) cos θ dθ`, a fixed `Δu` is an angle `Δθ = Δu λ/(D cos θ₀)`. At
60° the beam is twice as wide as at broadside: the aperture, seen from
60°, looks half as long.

</details>

### 2.2.2 The Circular Aperture

A dish is round. Its pattern is a two-dimensional Fourier transform over
a disc, and when the illumination depends only on the radius, the
angular part can be done in closed form, leaving a one-dimensional
integral with a Bessel function in it.

#### The Hankel Transform

Let the disc have diameter `D` and radial illumination `w(ρ)`, with
`ρ = 2r/D` running from 0 at the centre to 1 at the rim. A point at polar
coordinates `(r, φ′)` in the aperture, seen from the direction `(θ, φ)`,
has the path difference `r sin θ cos(φ′ − φ)`. The far field is then

    E ∝ ∫₀^{D/2} w(r) [∫₀^{2π} e^{ikr sin θ cos(φ′ − φ)} dφ′] r dr.

The inner integral is a standard one, `∫₀^{2π} e^{ia cos ψ} dψ = 2π J₀(a)`,
where `J₀` is the Bessel function of the first kind and order zero. With
`kr sin θ = (2π/λ)(ρD/2) sin θ = πuρ` and the same `u = (D/λ) sin θ` as
before, the normalized pattern is

    E(u) = ∫₀¹ w(ρ) J₀(πuρ) ρ dρ / ∫₀¹ w(ρ) ρ dρ.

This is a *Hankel transform*, the form the two-dimensional Fourier
transform takes for a circularly symmetric function. For uniform
illumination the identity `d[xJ₁(x)]/dx = xJ₀(x)` gives
`∫₀¹ J₀(πuρ) ρ dρ = J₁(πu)/(πu)`, and dividing by `∫₀¹ ρ dρ = 1/2`,

    E(u) = 2J₁(πu)/(πu).

This is the *Airy pattern* of optics (Born and Wolf 1999): a star seen
through a telescope, a bright spot with faint rings, is this function
squared.

The course's `radar.circular_aperture_pattern(u, taper="uniform",
n_points=200)` evaluates the Hankel integral by Gauss–Legendre quadrature
on `ρ ∈ [0, 1]`:

```python
nodes, weights = np.polynomial.legendre.leggauss(n_points)
rho = 0.5 * (nodes + 1.0)
wq = 0.5 * weights * rho * aperture_taper(taper, rho)
return special.j0(np.pi * np.multiply.outer(u, rho)) @ wq / np.sum(wq)
```

The nodes and weights are mapped from `[−1, 1]` to `[0, 1]`, which halves
the weights, and the factor `ρ` of the area element is folded into them.

**Example 2.9** (The Hankel transform against the Airy pattern). Compare
the module's quadrature with `2J₁(x)/x` and, for the parabolic taper
`1 − ρ²` of [§2.3.1](#231-tapered-illuminations), with its closed form `8J₂(x)/x²`, and watch the error as
the number of nodes falls:

```text
--- Example 2.9: The Hankel transform against the Airy pattern
  uniform  : max |E - closed form| over 0 <= u <= 5: < 1e-13 (2J1(x)/x)
  parabolic: max |E - closed form| over 0 <= u <= 5: < 1e-13 (8J2(x)/x^2)
  uniform, fewer Gauss-Legendre nodes (max error over 0 <= u <= 5):
     5 nodes: 2.9e-02
    10 nodes: 1.1e-07
    15 nodes: < 1e-13
    20 nodes: < 1e-13
```

The two rules behave very differently. The midpoint rule of Example 2.7
gained a factor of 16 for four times the points. Gauss–Legendre gains
five orders of magnitude from 5 to 10 nodes and reaches round-off by 15.
The integrand `J₀(πuρ) ρ` is smooth with no singularity anywhere, and for
such functions the Gauss–Legendre error falls geometrically with the
number of nodes (the computational-physics book, §5.3.2). The module's
200 nodes pay for patterns far into the sidelobes, where `J₀(πuρ)`
oscillates many times across the disc.

#### The Airy Pattern and the Rayleigh Criterion

The three summary numbers of the Airy pattern come from properties of
Bessel functions:

- Half power: `(2J₁(x)/x)² = 1/2` at `x = π · 0.5145`, so the HPBW is
  `1.0290 λ/D`.
- First null: `J₁(x) = 0` at its first positive root `j₁,₁ = 3.8317`, so
  `u = j₁,₁/π = 1.2197`. In optics this is the *Rayleigh criterion*: two
  stars are just resolved by a telescope of aperture `D` when one sits on
  the first dark ring of the other, `1.22 λ/D` apart.
- Sidelobe: the derivative of `2J₁(x)/x` is `−2J₂(x)/x`, so the extrema
  sit at the zeros of `J₂`. The first is `x = 5.1356`, where
  `2J₁(x)/x = −0.1323`, −17.57 dB.

**Example 2.10** (The Airy pattern's beamwidth, null and sidelobe). Run
`radar.beam_metrics` on the module's pattern and compare with the Bessel
closed forms; then compare the circle with the line:

```text
--- Example 2.10: The Airy pattern's beamwidth, null and sidelobe
beam_metrics: HPBW = 1.0290 lam/D, first null 1.2197, peak sidelobe -17.57 dB
closed form: (2J1(x)/x)^2 = 1/2 at u = 0.5145; j11/pi = 1.2197; sidelobe at J2(x) = 0, x = 5.1356: -17.57 dB
circle vs line: beam x 1.162, null x 1.220, sidelobe -4.31 dB
line aperture with the projected taper sqrt(1 - 4 xi^2): max |E - 2J1(x)/x| = 1.4e-07
```

A uniformly lit disc of diameter `D` has a beam 16 % wider than a
uniformly lit line of length `D`, and sidelobes 4.31 dB lower. The last
line explains why. Seen from a direction in the plane `φ = 0`, every
strip of the disc perpendicular to that plane contributes with one phase,
so the disc acts like a line aperture illuminated by the length of each
strip: the chord `√(1 − 4ξ²)`, a semicircle. A uniform disc is a *tapered*
line, and a taper widens the beam and lowers the sidelobes ([§2.3.1](#231-tapered-illuminations)). This
is the projection-slice theorem of tomography: one cut through a
two-dimensional transform is the one-dimensional transform of the
projection. (The error, 1.4 × 10⁻⁷, is the midpoint rule slowed by the
square root's infinite slope at the rim.)

#### Beams on the Sky

For the 40 dBi dish, `λ/D = π/100` (Example 2.3), so its half-power
beamwidth is `1.0290 π/100` radians. A beam of width `θ` covers about `Rθ`
at range `R`; two targets at one range closer than that fall in the same
beam, and only range or Doppler can tell them apart.

The beam solid angle connects the beamwidth back to the gain. For the
uniform disc, `Ω_A = (4/π)(λ/D)²` (Example 2.4) and `θ₃ = 1.0290 λ/D`, so
`Ω_A = 1.2025 θ₃²` and `G = 4π/Ω_A = 10.450/θ₃²`, with `θ₃` in radians.

**Example 2.11** (The dish's beam on the sky). Find the beamwidth of the
3.181 m dish in degrees, its footprint at 100 km, and the gain–beamwidth
constant in degrees:

```text
--- Example 2.11: The dish's beam on the sky
HPBW = 1.0290 lam/D = 32.3268 mrad = 1.852 deg
at 100 km the half-power beam spans 3.233 km (range resolution of a 1 us pulse: 149.9 m)
Omega_A/HPBW^2 = (4/pi)/1.0290^2 = 1.2025: G = 10.450/HPBW^2 = 34306/HPBW_deg^2
```

The beam is 1.852° wide and 3.233 km across at 100 km, more than twenty
times the 150 m range resolution of [Chapter 1](01-radar-equation.md)'s 1 μs pulse. The
resolution cell is a thin slab that widens with range, which is why
the synthetic aperture of [§12.3.1](12-fmcw-sar.md#1231-real-and-synthetic-apertures), whose cross-range resolution does not
depend on range, is so valuable.

The constant 34 306 gives the gain of a uniformly lit dish from its
beamwidth in degrees: `34 306/1.852² = 10 000`. A sharp-edged square beam
`θ₃` on a side would give `41 253/θ₃²` (Example 2.2); the real beam spreads
power into its shoulders and sidelobes, and its gain is lower by the
factor 1.2025. Tapers change the constant again, which is why rules of
thumb in the literature use somewhat smaller ones.

#### Exercises

**Exercise 2.10.** A marine navigation radar at 9.4 GHz needs a 1° beam.
What diameter would a uniformly lit circular dish need?

<details><summary>Answer</summary>

`D = 1.0290 λ/θ = 1.0290 · 0.03189/0.017453 = 1.880 m`. Marine radars
actually use a long, low antenna, with a beam narrow in azimuth and wide
in elevation, so that the ship's roll does not lose the horizon.

</details>

**Exercise 2.11.** Use `d[x⁻ⁿ Jₙ(x)]/dx = −x⁻ⁿ Jₙ₊₁(x)` to show that the
sidelobe peaks of the Airy pattern sit at the zeros of `J₂`.

<details><summary>Answer</summary>

With `n = 1`, `d[J₁(x)/x]/dx = −J₂(x)/x`, so the derivative of `2J₁(x)/x`
is `−2J₂(x)/x`. It vanishes exactly where `J₂(x) = 0`, at
`x = 5.1356, 8.4172, …`; the first gives the −17.57 dB sidelobe.

</details>

**Exercise 2.12.** At 50 km, how wide is the beam of the 40 dBi dish, and
how many 149.9 m range cells would fit across it?

<details><summary>Answer</summary>

`50 km × 32.33 mrad = 1.616 km`, about 10.8 range cells. Halve the range
and the beam covers half as much ground, but the range cell stays the
same.

</details>

## 2.3 Tapering: Trading Gain for Sidelobes

A uniformly lit aperture has the narrowest beam and the highest gain its
size allows, and sidelobes only 13.26 dB down, which let in clutter,
jamming and echoes from the wrong directions. The remedy is the one for
spectral leakage: taper the illumination towards the edges. This sub
chapter computes what tapering buys and what it costs.

### 2.3.1 Tapered Illuminations

The course's `radar.aperture_taper(name, x)` provides four
illuminations: `"uniform"`, `"cosine"` (`cos πx`), `"hamming"`
(`0.54 + 0.46 cos 2πx`) on the line `x ∈ [−½, ½]`, and `"parabolic"`
(`1 − ρ²`) on the radius `ρ ∈ [0, 1]` of a disc.

#### The Cosine Taper

The cosine taper `w(ξ) = cos πξ` falls to zero at the edges of the
aperture. Its pattern follows from the product formula
`cos A cos B = ½[cos(A − B) + cos(A + B)]`. With `A = πξ` and `B = 2πuξ`,
each half integrates to a sine over `|ξ| ≤ ½`:

    ∫_{−1/2}^{1/2} cos(πξ) cos(2πuξ) dξ
        = sin(π(1 − 2u)/2)/(π(1 − 2u)) + sin(π(1 + 2u)/2)/(π(1 + 2u))
        = cos(πu) [1/(π(1 − 2u)) + 1/(π(1 + 2u))]
        = (2/π) cos(πu)/(1 − 4u²).

At `u = 0` this is `2/π = ∫ w`, so the normalized pattern is

    E(u) = cos(πu)/(1 − 4u²).

The zeros of `cos πu` are at `u = ½, 3/2, 5/2, …`, but the first of them is
cancelled by the zero of the denominator at `u = ½`: there the pattern
takes the limiting value `π/4`, not zero. The first null is therefore at
`u = 3/2`, half as far again as the uniform aperture's. The sidelobes fall
as `1/u²`, 12 dB per octave, twice as fast as the uniform aperture's
`1/u`. The reason is smoothness: the cosine illumination is continuous at
the edges, where the uniform one jumps from 1 to 0. The python-audio
course, Chapter 8, states the general rule for windows: each further
continuous derivative at the ends adds 6 dB per octave to the sidelobe
decay.

**Example 2.12** (The cosine taper). Compare the module's quadrature with
the closed form and measure the beam:

```text
--- Example 2.12: The cosine taper
max |E - cos(pi u)/(1 - 4u^2)| = 1.4e-07
HPBW = 1.1890 lam/D, first null 1.5000, peak sidelobe -23.00 dB at u = 1.8894
```

The sidelobe falls from −13.26 dB to −23.00 dB, and the beam widens by a
factor 1.342: the taper makes the aperture effectively shorter.

#### The Hamming Taper

The Hamming taper `w(ξ) = 0.54 + 0.46 cos 2πξ` is a raised cosine on a
pedestal: it falls to `0.54 − 0.46 = 0.08` at the edges, not to zero.
Writing the cosine as two exponentials,
`0.46 cos 2πξ = 0.23(e^{i2πξ} + e^{−i2πξ})`, turns its transform into three
shifted copies of the uniform pattern, by the shift theorem of Fourier
analysis:

    E(u) ∝ 0.54 sinc u + 0.23 [sinc(u − 1) + sinc(u + 1)].

Since `sinc(±1) = 0`, the value at `u = 0` is 0.54, and the normalized
pattern is this sum divided by 0.54. The two side copies have the
opposite sign to the central `sinc` in its first sidelobes, where they
overlap, and cancel most of them. Using `sin(π(u ± 1)) = −sin(πu)`, the
sum can be written

    E(u) ∝ (sin πu/π) · (0.08u² − 0.54) / (u(u² − 1)),

which vanishes at the integers `u = 2, 3, 4, …` (the zeros at `u = ±1` are
cancelled by the denominator) and also where `0.08u² = 0.54`, at
`u = √6.75 = 2.598`. The coefficients 0.54 and 0.46 were chosen by
Hamming to place that extra null where it suppresses the largest
sidelobe.

**Example 2.13** (The Hamming taper). Compare the module with the
three-sinc closed form, find the nulls, and compare the sidelobe peak of
the quadrature with the closed form's:

```text
--- Example 2.13: The Hamming taper
max |E - three-sinc closed form| = 8.7e-08
HPBW = 1.3030 lam/D, first null 2.0000, second null 2.5981 = sqrt(6.75)
peak sidelobe: -42.6749 dB from the 2000-point integral, -42.6750 dB from the closed form
```

The highest sidelobe is −42.675 dB, which rounds to −42.68 dB; the
2000-point integral lands 10⁻⁴ dB above it and so prints as −42.67 with
two decimals (Example 2.15). A field error of 10⁻⁷ becomes 10⁻⁴ dB on a
sidelobe of amplitude 0.0073. The price is the widest beam so far,
1.3030 λ/D, and a first null at `u = 2`. Because the Hamming illumination
does not reach zero at the edges, its distant sidelobes decay only as
`1/u`, but from a level so low that this rarely matters.

#### Tapering a Circular Dish

A reflector's feed horn cannot illuminate the dish uniformly: its pattern
falls off towards the rim. A common model of that fall-off is the
parabolic taper `w(ρ) = 1 − ρ²`, which is 1 at the centre and 0 at the
rim. The Hankel transform of [§2.2.2](#222-the-circular-aperture) gives a closed form for it, by the
Bessel identity `∫₀¹ (1 − ρ²) J₀(xρ) ρ dρ = 2J₂(x)/x²`. With `∫₀¹ (1 − ρ²) ρ dρ = 1/4`
for the normalization,

    E(u) = 8J₂(πu)/(πu)².

Its first null is at the first zero of `J₂`, `j₂,₁ = 5.1356`, so
`u = j₂,₁/π = 1.6347`.

For a disc, the taper efficiency uses area integrals. The on-axis field
is `∫ w dA`, the radiated power is proportional to `∫ w² dA`, and the
uniform disc of area `A` is the reference:

    η = |∫ w dA|² / (A ∫ w² dA).

For `1 − ρ²`, with `dA = 2πρ dρ` and the `2π` cancelling,
`η = (1/4)²/((1/2)(1/6)) = 3/4`.

**Example 2.14** (Tapering a circular dish). The program measures the
parabolic pattern with `radar.beam_metrics` and computes the efficiency
by 50-node Gauss–Legendre quadrature (exact here, since the integrands
are polynomials):

```text
--- Example 2.14: Tapering a circular dish
parabolic 1 - rho^2: HPBW = 1.2697 lam/D, first null 1.6347 (j21/pi = 1.6347), peak sidelobe -24.64 dB
aperture efficiency (int w dA)^2/(A int w^2 dA) = 0.7500 (-1.249 dB)
```

The parabolic taper takes the disc's sidelobes from −17.57 dB to
−24.64 dB and widens its beam from 1.0290 to 1.2697 λ/D, for 1.249 dB of
gain. A real feed does not fall to zero at the rim; designers usually aim
for an *edge taper* of about −10 dB, which spills less power past the
rim.

#### Exercises

**Exercise 2.13.** Show that the cosine taper `w(ξ) = cos πξ` has the
pattern `(2/π) cos(πu)/(1 − 4u²)` (before normalization), first nulls at
`u = ±3/2`, and taper efficiency `8/π²`.

<details><summary>Answer</summary>

Write `cos(πξ) cos(2πuξ)` as half the sum of `cos(π(1 ± 2u)ξ)` and
integrate over `|ξ| ≤ ½` to get
`cos(πu)[1/(π(1 + 2u)) + 1/(π(1 − 2u))] = (2/π) cos(πu)/(1 − 4u²)`. The
zero of `cos πu` at `u = ½` cancels against the denominator, so the first
null is at `u = 3/2`. With `∫ w = 2/π` and `∫ w² = ½`, `η_t = 8/π²`.

</details>

**Exercise 2.14.** For the family `w = a₀ + (1 − a₀) cos 2πξ`, show that
the extra null sits at `u² = a₀/(2a₀ − 1)`. Where is it for `a₀ = 0.54`,
and where for `a₀ = 25/46`?

<details><summary>Answer</summary>

The three-sinc sum is proportional to
`(sin πu/π)[a₀(u² − 1) − (1 − a₀)u²]/(u(u² − 1))`, which vanishes where
`(2a₀ − 1)u² = a₀`. For 0.54 that is `u = √6.75 = 2.5981`; for
`a₀ = 25/46`, `u² = 25/4` and the null is at exactly `u = 2.5`. The
rounded 0.54 of the usual Hamming taper is close to 25/46 = 0.5435.

</details>

**Exercise 2.15.** Derive the efficiency 3/4 of the parabolic taper on a
disc. Then compare it with a *line* aperture tapered by `1 − 4ξ²` (the same
parabola across a line): is the loss larger or smaller, and why?

<details><summary>Answer</summary>

`∫₀¹ (1 − ρ²) ρ dρ = 1/4`, `∫₀¹ (1 − ρ²)² ρ dρ = 1/6`, `∫₀¹ ρ dρ = 1/2`, so
`η = (1/16)/(1/12) = 3/4`. For the line, `∫(1 − 4ξ²) dξ = 2/3` and
`∫(1 − 4ξ²)² dξ = 8/15`, so `η = (4/9)/(8/15) = 5/6 = 0.833`. The disc loses
more, because most of a disc's area lies near its rim, where the taper is
low: half the area is outside `ρ = 0.707`.

</details>

### 2.3.2 What a Taper Costs

A taper costs a wider main lobe, which we have measured, and a lower
peak gain, which this section derives. The gain loss is the same quantity
as the signal-to-noise loss of a window.

#### Taper Efficiency

The field on the beam axis is the plain sum of the aperture's
contributions, all in phase, so it is proportional to `∫ w dξ`. The power
radiated is the power passing through the aperture, proportional to
`∫ w² dξ`. The gain, the on-axis intensity per unit radiated power,
therefore scales as `|∫ w|²/∫ w²`. Normalizing by the uniform aperture of
the same length (on `|ξ| ≤ ½`, `∫ 1 = ∫ 1² = 1`) gives the *taper
efficiency*

    η_t = |∫ w dξ|² / ∫ w² dξ ≤ 1.

The inequality is the Cauchy–Schwarz inequality,
`|∫ w · 1|² ≤ ∫ w² ∫ 1²`, with equality only when `w` is constant: every
taper costs gain. Turning the edges down lowers the coherent on-axis
field faster than the total power.

The same ratio appears in any coherent sum of weighted samples in
noise. In pulse compression ([Chapter 6](06-pulse-compression.md#63-weighting-no-free-lunch)) the receiver weights the samples
of a pulse by a window `w` before summing; the signal adds as `Σ w`, the
noise power as `Σ w²`, and the SNR loss is `|Σ w|²/(N Σ w²)`, the discrete
form of `η_t`. The course computes both with one function,
`radar.array_taper_efficiency`, through which `radar.taper_efficiency` also
goes.

**Example 2.15** (Taper efficiency, and what Hamming costs). Tabulate the
three line tapers, compare Hamming with uniform, and compute the SNR loss
of a 4000-sample Hamming window from [Chapter 6](06-pulse-compression.md#632-the-price-of-a-taper)'s
`radar.window_snr_loss_db(radar.compression_taper("hamming", 4000))`:

```text
--- Example 2.15: Taper efficiency, and what Hamming costs
  taper     HPBW (lam/D)  peak sidelobe   efficiency    gain
  uniform      0.8859       -13.26 dB    1.0000    +0.000 dB
  cosine       1.1890       -23.00 dB    0.8106    -0.912 dB
  hamming      1.3030       -42.67 dB    0.7338    -1.344 dB
Hamming vs uniform: sidelobe -29.41 dB, beamwidth x 1.471, gain x 0.7338 (-1.344 dB)
SNR loss of a 4000-sample Hamming window on a compressed pulse: 1.344 dB
```

The table is the whole trade-off in three rows. The cosine taper
(efficiency `8/π² = 0.8106`) buys 9.74 dB of sidelobe for 0.912 dB of gain.
The Hamming taper (efficiency `0.54²/(0.54² + 0.46²/2) = 0.7338`) buys
29.41 dB of sidelobe for 1.344 dB of gain and a beam 1.471 times wider.
Used on transmit and receive, the Hamming taper costs 2.69 dB of SNR,
which is why many radars taper the receive aperture heavily and the
transmit aperture lightly.

The last line is the same number for a different system. A Hamming
window on a compressed pulse costs 1.344 dB of SNR, exactly the gain a
Hamming taper costs an antenna, because both are `|Σ w|²/(N Σ w²)`. No
taper can lower the sidelobes, keep the beamwidth and keep the gain all at
once (Balanis 2016). Optimal tapers, such as the Taylor taper of [§10.3.1](10-phased-arrays.md#1031-sidelobes-and-tapers),
make the best of the trade, giving the narrowest beam for a given
sidelobe level, but they do not escape it.

#### Parseval and the Beam Solid Angle

The taper efficiency can be derived a second way, from the pattern
instead of the aperture. Parseval's theorem says that a function and its
Fourier transform have the same energy: `∫ |E(u)|² du = ∫ |w(ξ)|² dξ`.
Divide by `E(0)² = |∫ w|²` to normalize the pattern to 1 on axis:

    ∫ |E(u)/E(0)|² du = ∫ w² / |∫ w|² = 1/η_t.

The left side is the *equivalent width* of the beam in `u`: the width of
a rectangle of height 1 with the same area under the power pattern. A
uniform aperture's beam has equivalent width 1 (that is, `λ/D` in
angle); a taper's beam is wider by `1/η_t`.

Now build a rectangular aperture of sides `D_x` and `D_y` from two such
line illuminations. Its power pattern is a product, and for a large
aperture the beam is narrow enough that `sin θ ≈ θ` over it. The beam
solid angle is the product of the two equivalent widths, in radians:

    Ω_A = (λ/D_x)(1/η_x) · (λ/D_y)(1/η_y) = λ²/(η A),     A = D_x D_y,

and the gain is

    G = 4π/Ω_A = 4π η A/λ².

This is `G = 4πA_e/λ²` with `A_e = ηA`, derived without thermodynamics:
for apertures, the reciprocity relation of [§2.1.2](#212-effective-aperture-and-reciprocity) is Parseval's theorem
in disguise, and the beam's equivalent width grows by exactly the factor
the gain loses. The python-audio course, Chapter 8, calls the
same quantity the *equivalent noise bandwidth* (ENBW) of a window,
measured in bins; its 1.363 bins for the Hamming window is `1/0.7338`.

**Example 2.16** (Parseval and the beam solid angle). Integrate the
normalized power pattern over `|u| ≤ 400` by the trapezoid rule, using the
closed forms of Examples 2.8, 2.12 and 2.13. For the uniform taper, add
the tail beyond 400, whose mean is `1/(π² · 400)`:

```text
--- Example 2.16: Parseval and the beam solid angle
  taper     int |E(u)|^2 du    1/eta_t
  uniform        1.00000     1.00000
  cosine         1.23370     1.23370
  hamming        1.36282     1.36283
```

The equivalent widths are `1/η_t` to five or six digits: 1 for uniform,
`π²/8 = 1.2337` for cosine, 1.3628 for Hamming. The last digit of the
Hamming row differs because the closed form's far sidelobes decay only as
`1/u`, so a little of its energy lies beyond `|u| = 400`. Parseval fixes
the total area under the power pattern, not how it is shared between the
main lobe and the sidelobes.

#### Surface Errors and the Ruze Loss

Tapering is a deliberate amplitude error. A reflector also suffers an
accidental *phase* error: its surface deviates from the ideal paraboloid
by a small random distance `ε` at each point. A ray reflected at near
normal incidence travels the deviation twice, so the phase error is
`δ = 2kε = 4πε/λ`. The on-axis field is the aperture average of `e^{iδ}`.
If `δ` is Gaussian with rms `σ = 4πε_rms/λ`, then
`⟨e^{iδ}⟩ = e^{−σ²/2}`, the characteristic function of the Gaussian, and the
gain falls by its square:

    G/G₀ = exp(−(4π ε_rms/λ)²).

This is the *Ruze equation* (Ruze 1966). The lost power is not absorbed;
it is scattered into a broad, low pattern that raises the far-sidelobe
floor. Since the loss depends on `ε/λ`, the same dish that works well at
S-band can be useless at millimetre waves: the surface tolerance, not the
size, sets a reflector's highest usable frequency.

**Example 2.17** (A rough dish: the Ruze loss). Simulate an aperture of
100 000 cells, each with an independent Gaussian phase error of rms
`4πε/λ`, and average `|⟨e^{iδ}⟩|²` over 20 seeded trials, for three surface
accuracies:

```text
--- Example 2.17: A rough dish: the Ruze loss
  rms error   phase rms 4 pi eps/lam   Monte Carlo gain   exp(-sigma^2)   loss
  lam/50      0.2513 rad              0.9388           0.9388        -0.27 dB
  lam/32      0.3927 rad              0.8571           0.8571        -0.67 dB
  lam/16      0.7854 rad              0.5388           0.5396        -2.68 dB
```

The simulation matches the formula to within the Monte Carlo
scatter, below 10⁻³. An rms error of `λ/50` costs a quarter of a decibel, `λ/16`
costs 2.68 dB: negligible until it suddenly is not. For the 3.181 m dish
at 3 GHz, `λ/50` is 2 mm, an easy tolerance; at 77 GHz, 2 mm is half a
wavelength.

#### Exercises

**Exercise 2.16.** Prove `η_t ≤ 1` with equality only for constant `w`,
without quoting Cauchy–Schwarz: expand `∫ (w − w̄)² dξ ≥ 0` with
`w̄ = ∫ w dξ` on `|ξ| ≤ ½`.

<details><summary>Answer</summary>

`∫ (w − w̄)² = ∫ w² − 2w̄ ∫ w + w̄² = ∫ w² − w̄²` (since the interval has
length 1). This is `≥ 0`, so `w̄² ≤ ∫ w²` and `η_t = w̄²/∫ w² ≤ 1`, with
equality only when `w = w̄` almost everywhere. The taper loss is the
variance of the illumination relative to its mean square.

</details>

**Exercise 2.17.** Find the taper efficiency of the Hann taper
`w = cos² πξ` analytically and with `radar.taper_efficiency` (pass the
squared cosine as an array). Relate it to the equivalent noise bandwidth
of the Hann window.

<details><summary>Answer</summary>

`∫ cos² πξ = 1/2` and `∫ cos⁴ πξ = 3/8`, so `η_t = (1/4)/(3/8) = 2/3`, a
loss of 1.76 dB; the module gives 0.6667. The window's ENBW is
`1/η_t = 1.500` bins, as the python-audio course, Chapter 8, tabulates.
For Hamming, `1/0.7338 = 1.363` bins.

</details>

**Exercise 2.18.** What rms surface error costs 1 dB of gain at 10 GHz?

<details><summary>Answer</summary>

`(4πε/λ)² = 0.1 ln 10 = 0.2303`, so `ε = 0.4799 λ/(4π) = 0.0382 λ`, which is
1.145 mm at `λ = 29.98 mm`.

</details>

## 2.4 Propagation over the Earth

Near the ground the empty space of [Chapter 1](01-radar-equation.md)
changes in three ways: the Earth hides low targets, the sea reflects a
second ray, and the air absorbs. Each enters the radar equation as one
more factor.

### 2.4.1 The Radar Horizon

A radar cannot see a target below its horizon, which depends on the
heights of radar and target and, less obviously, on the air.

#### Refraction and the Four-Thirds Earth

The refractive index of air, `n`, exceeds 1 by about three parts in 10⁴ at
the surface and falls with height. A horizontal ray bends towards the
denser air below, with curvature `−dn/dh`. Straighten the ray and bend
the Earth instead: subtracting the ray's curvature from the Earth's,
`1/R_e`, gives an equivalent Earth of radius `kR_e` with straight rays:

    1/(kR_e) = 1/R_e + dn/dh,     k = 1/(1 + R_e dn/dh).

For the *standard atmosphere* the gradient makes `k = 4/3`. From a height
`h` above a sphere of radius `kR_e`, the tangent to the surface has length
`√((kR_e + h)² − (kR_e)²) = √(2kR_e h + h²)`, and for `h ≪ kR_e`

    d ≈ √(2kR_e h) = 4.12 √h km   (h in metres).

**Example 2.18** (The four-thirds Earth horizon). The course's
`radar.radar_horizon(height, k_factor=4/3)` evaluates `√(2kR_e h)` with
`R_e = 6371 km`. Compare it with the exact tangent, and with no refraction:

```text
--- Example 2.18: The four-thirds Earth horizon
k = 4/3: d = sqrt(2 k R_e h) = 4.1218 sqrt(h) km;  k = 1 (no refraction): 3.5696 sqrt(h) km
  h =      20 m: approx   18.433 km, exact tangent   18.433 km
  h =       5 m: approx    9.217 km, exact tangent    9.217 km
  h =   10000 m: approx  412.181 km, exact tangent  412.302 km
k = 1/(1 + R_e dn/dh): k = 4/3 needs dn/dh = -1/(4 R_e) = -39.2 x 10^-6 per km; k -> infinity at -157 x 10^-6 per km
```

Refraction stretches every horizon by `√(4/3) = 1.155`. The approximation
drops the `h²` term, which matters only for targets kilometres high, and
even at 10 km it errs by 0.03 %. The last line shows how fragile the
picture is. The standard gradient is −39 × 10⁻⁶ per km, a quarter of the
Earth's curvature. Over a warm sea the gradient near the surface can
reach −157 × 10⁻⁶ per km, where `k` becomes infinite: rays then follow the
curve of the Earth in a *duct*, and a radar can see low targets far
beyond its nominal horizon, or fail to see targets just above the duct.

#### Line of Sight between Radar and Target

A radar and a target see each other when the straight line between them
clears the (equivalent) Earth. Each has its own horizon, and the line of
sight is their sum, `d = 4.12(√h_r + √h_t)` km.

**Example 2.19** (Line of sight to a sea skimmer and to an airliner). A
ship's radar on a 20 m mast watches for a missile 5 m above the sea, and
for an airliner at 10 km:

```text
--- Example 2.19: Line of sight to a sea skimmer and to an airliner
radar at 20 m, target at 5 m: 27.65 km (exact tangents 27.65 km)
radar at 20 m, aircraft at 10 km: 430.6 km
(time to impact at 300 m/s: 92 s; a 40 m mast adds 7.6 km)
```

The sea skimmer appears only at 27.65 km, 92 s from impact at a speed
near that of sound; the airliner is in view at 430 km. Raising the mast
helps only as `√h_r`: doubling it adds 7.6 km.

#### Exercises

**Exercise 2.19.** A radar on a 25 m mast watches for a sea skimmer at
5 m. How far is the line of sight?

<details><summary>Answer</summary>

`4.1218(√25 + √5) = 29.83 km`, 2.18 km more than from 20 m.

</details>

**Exercise 2.20.** How high must the mast be for a 40 km line of sight to
a target at 5 m?

<details><summary>Answer</summary>

`√h_r = 40/4.1218 − √5`, so `h_r = 55.78 m`. Long-range low-altitude
surveillance is why radars go up hills, towers and aircraft.

</details>

**Exercise 2.21.** Under what condition is `k` negative, and what does a
radar see then?

<details><summary>Answer</summary>

`k < 0` when `dn/dh < −1/R_e`, a gradient steeper than −157 × 10⁻⁶ per
km: rays curve down more strongly than the Earth and are trapped between
the surface and the top of the layer. This *duct* carries energy beyond
the horizon along the surface, with little spreading loss, so sea clutter
and low targets appear at unexpectedly long ranges.

</details>

### 2.4.2 Multipath Lobing

Over a calm sea, a low target is lit by a direct ray and a ray reflected
from the sea, and their interference makes lobes and nulls. In the canyon
of [Chapter 1](01-radar-equation.md), the shout reaches the far wall
directly and by a bounce off a lake, and at some distances the two
cancel.

#### Two Rays over a Mirror Sea

Treat the sea as a flat mirror. The reflected ray then appears to come
from an image of the radar antenna at depth `h_r` below the surface. The
direct path to a target at height `h_t` and ground range `R` has length
`√(R² + (h_t − h_r)²)`, the reflected path `√(R² + (h_t + h_r)²)`. For
`R ≫ h_r, h_t`, expanding each root to first order,

    Δ ≈ [(h_t + h_r)² − (h_t − h_r)²]/(2R) = 2h_r h_t/R.

At grazing incidence a smooth sea reflects with coefficient close to −1:
the reflected wave is inverted. Relative to free space, the one-way field
is the sum of the direct ray and the inverted, delayed one, the
*pattern-propagation factor*

    F = |1 − e^{−ikΔ}| = 2|sin(kΔ/2)| = 2|sin(2πh_r h_t/(λR))|.

The echo returns along the same two paths, so the received power is
multiplied by `F⁴`. The nulls are where `kΔ/2 = nπ`, at `R_n = 2h_r h_t/(nλ)`;
the peaks, where `F = 2` and `F⁴ = 16` (+12.04 dB), are at
`R = 4h_r h_t/((2n + 1)λ)`. The last peak, `n = 0`, is the farthest, at
`R = 4h_r h_t/λ`.

The course's `radar.flat_earth_propagation_factor` evaluates this
formula, and `radar.two_ray_propagation_factor` computes
`|1 + Γe^{ikΔ}|` from the exact path difference for any reflection
coefficient `Γ`. (For real `Γ` the sign of the exponent does not change the
modulus.)

**Example 2.20** (Lobes and nulls of a 10 GHz radar on a 20 m mast). Track
the sea skimmer at 5 m with both functions:

```text
--- Example 2.20: Lobes and nulls of a 10 GHz radar on a 20 m mast
lam = 29.9792 mm: last lobe peak 4 h_r h_t/lam = 13.343 km, nulls at 2 h_r h_t/(n lam) = 6.671 km/n
     R (km)   F^4 flat earth (dB)   F^4 exact geometry (dB)
      3.336          < -60               < -60
      4.448         +12.04              +12.04
      6.671          < -60               < -60
     13.343         +12.04              +12.04
     20.000          +9.55               +9.55
     25.000          +6.89               +6.89
max |F_exact - F_flat| over 3-30 km: 2.7e-04
```

The approximation agrees with the exact geometry to 2.7 × 10⁻⁴. The
target is 12.04 dB brighter than in free space at 13.343 and 4.448 km, and
vanishes at 6.671 and 3.336 km, where no transmitter power helps. As the
missile approaches, it fades and returns, which a tracker
([Chapter 11](11-tracking.md)) must ride through.

#### The R⁻⁸ Tail

Beyond the last lobe, `x = 2πh_r h_t/(λR) < π/2`, and as `x` shrinks
`sin x ≈ x`, so `F ≈ 4πh_r h_t/(λR)`. The echo power, `F⁴/R⁴`, then falls as
`R⁻⁸`. In general, with `P ∝ sin⁴(x)/R⁴` and `dx/d ln R = −x`,

    d ln P/d ln R = −4 − 4x cot x,
    d(10 log₁₀ P)/d(log₁₀ R) = −40(1 + x cot x)  dB/decade.

**Example 2.21** (The R⁻⁸ tail). Differentiate the echo power numerically
with the exact two-ray factor and compare with the formula:

```text
--- Example 2.21: The R^-8 tail
  R =  13.34 km: x = 1.5708, slope  -40.00 dB/decade, -40(1 + x cot x) =  -40.00
  R =  20.01 km: x = 1.0472, slope  -64.18 dB/decade, -40(1 + x cot x) =  -64.18
  R =  27.65 km: x = 0.7580, slope  -72.03 dB/decade, -40(1 + x cot x) =  -72.03
  R = 100.00 km: x = 0.2096, slope  -79.41 dB/decade, -40(1 + x cot x) =  -79.41
  at 100 km: F = 0.416107, small-angle 4 pi h_r h_t/(lam R) = 0.419169
```

At the last lobe peak the slope is the free-space −40 dB per decade; by
the line of sight it is −72, and far out it approaches −80. Beyond its
12 dB peak at 13.3 km the sea skimmer's echo falls ever faster than the
radar equation predicts, approaching twice as fast, so the free-space
detection range is an overestimate. The small-angle form is 0.7 % high at 100 km, the factor
`1 − x²/6`.

#### Lobes in Elevation

Seen from the radar, the lobes are fingers in elevation. With
`h_t/R = sin ε`, the factor `2 sin(2πh_r sin ε/λ)` depends only on the
elevation angle `ε`, and the lowest lobe peaks at `sin ε = λ/(4h_r)`. Below
it the coverage fades into the sea; above it the lobes alternate with
nulls.

**Example 2.22** (The lobes in elevation). Find the lowest lobe, and the
heights of the first lobes and nulls at 10 km by maximizing and
root-finding `F` in height:

```text
--- Example 2.22: The lobes in elevation
lowest lobe: sin(eps) = lam/(4 h_r) = 0.3747 mrad = 0.0215 deg
  at R = 10 km:
    lobe 1: peak at h_t = 3.747 m, null above it at h_t = 7.495 m
    lobe 2: peak at h_t = 11.242 m, null above it at h_t = 14.990 m
```

The lowest lobe sits 0.0215° above the horizon. At 10 km, a target at
3.75 m is in the lowest lobe and one at 7.5 m is invisible; the notebook
draws this as a coverage diagram. A higher mast or a shorter wavelength
packs more, thinner lobes into the same elevation.

#### Exercises

**Exercise 2.22.** At what elevation does the lowest multipath lobe
point, for the 20 m, 10 GHz radar? Check it against the range of the last
lobe peak.

<details><summary>Answer</summary>

The first maximum of `sin(2πh_r h_t/(λR))` is at `h_t/R = sin ε = λ/(4h_r)`,
0.3747 mrad = 0.0215°. A target at 5 m is at that elevation at
`R = 4h_r h_t/λ = 13.343 km`, the last lobe peak.

</details>

**Exercise 2.23.** Derive the slope `−40(1 + x cot x)` dB/decade from
`P ∝ sin⁴(x)/R⁴`, `x = 2πh_r h_t/(λR)`.

<details><summary>Answer</summary>

`ln P = 4 ln sin x − 4 ln R + const`, and `dx/d ln R = −x`, so
`d ln P/d ln R = 4 cot x · (−x) − 4`. Multiply by 10 to convert
`d ln P/d ln R` into dB per decade (`10 log₁₀ P` against `log₁₀ R`). At
`x = π/2` the cotangent vanishes: −40. As `x → 0`, `x cot x → 1`: −80.

</details>

**Exercise 2.24.** A rough sea reflects with `Γ = −0.5`. What are `F⁴` at the
old nulls and peaks? Check with `radar.two_ray_propagation_factor(...,
reflection=-0.5)`.

<details><summary>Answer</summary>

`F = |1 + Γe^{ikΔ}|` ranges from `1 − |Γ| = 0.5` to `1 + |Γ| = 1.5`: −12.04 dB
at the old nulls and +7.04 dB at the old peaks. Roughness fills the nulls
and flattens the lobes.

</details>

### 2.4.3 Atmospheric Attenuation

Oxygen absorbs strongly near 60 GHz, water vapour near 22 GHz, and rain
absorbs and scatters increasingly with frequency. Below a few gigahertz
in clear air the loss is small; at X band in rain or at millimetre waves
it can dominate the budget.

#### Specific Attenuation

The loss is described by the one-way *specific attenuation* `α` in dB/km.
Over a two-way path of length `R` the loss is `2αR` dB, and it multiplies
the radar equation's loss factor `L`. Unlike every other loss of
[Chapter 1](01-radar-equation.md#132-noise-and-the-signal-to-noise-ratio), it grows with range. The course's `radar.two_way_atmospheric_loss_db`
computes `2αR`.

**Example 2.23** (Two-way atmospheric losses). Three illustrative cases,
with assumed specific attenuations:

```text
--- Example 2.23: Two-way atmospheric losses
  S-band, clear air    alpha = 0.01 dB/km, R = 141.030 km: two-way loss  2.82 dB (power x 0.522)
  X-band, rain         alpha = 0.20 dB/km, R =  20.000 km: two-way loss  8.00 dB (power x 0.158)
  77 GHz, short range  alpha = 0.50 dB/km, R =   0.250 km: two-way loss  0.25 dB (power x 0.944)
```

The automotive radar runs at a lossy frequency but over a few hundred
metres, and loses a quarter of a decibel; the S-band radar's small
attenuation over a long path costs half its echo power.

#### The Attenuated Range Equation

With the loss, the condition `SNR = SNR_min` becomes
`SNR_free(R) − 2αR = SNR_min` in dB. Since `SNR_free` falls as `R⁻⁴`,
`SNR_free(R) − SNR_min = 40 log₁₀(R_f/R)`, where `R_f` is the free-space
maximum range, and

    40 log₁₀(R_f/R) = 2αR/1000   (R in metres, α in dB/km).

The course's `radar.max_detection_range_attenuated` solves this with
`brentq`, as if there were no closed form. There is one, in terms of a
special function. Multiply out: `ln(R_f/R) = cR`, with
`c = α ln 10/20 000` per metre, so `cR e^{cR} = cR_f`. The function that
inverts `z = we^w` is *Lambert's W*, so

    R = W(cR_f)/c.

Lambert's W is in SciPy as `scipy.special.lambertw`, and the program uses
it as an independent check on the root finder.

**Example 2.24** ([Chapter 1](01-radar-equation.md)'s range with attenuation, and Lambert's W).
Take [Chapter 1](01-radar-equation.md)'s radar, `R_f = 165.89 km`, and sweep `α`:

```text
--- Example 2.24: Chapter 1's range with attenuation, and Lambert's W
free space: R_max = 165.89 km
  alpha (dB/km)   R_max (km)   ratio   two-way loss   Lambert W (km)
     0.000         165.89     1.000      0.00 dB        165.89
     0.005         151.99     0.916      1.52 dB        151.99
     0.010         141.03     0.850      2.82 dB        141.03
     0.020         124.53     0.751      4.98 dB        124.53
     0.050          95.65     0.577      9.57 dB         95.65
```

The two methods agree to every printed digit. Only 0.01 dB/km cuts
165.89 km to 141.03 km, a factor 0.850 for 2.82 dB: range is expensive to
buy and cheap to lose, since recovering it costs more power, and the loss
grows with the recovered range. The closed form needs a constant `α`; a
real path climbs through thinning air and needs the numerical root.

Here intuition fails: a ground-based radar does not see low targets
uniformly. A sea skimmer at constant height flies through nulls, where no power helps, and
lobes 12 dB above free space; beyond the last lobe it fades as `R⁻⁸`; and
the air takes its toll in proportion to range. Near the surface the
free-space radar equation errs in both directions.

#### Exercises

**Exercise 2.25.** For small `cR_f`, expand `W(z) = z − z² + (3/2)z³ − …`
to estimate the attenuated range at 0.01 dB/km. Why is the first-order
estimate poor?

<details><summary>Answer</summary>

`z = cR_f = 0.19099`. First order, `R_f(1 − z) = 134.21 km`; second order,
`R_f(1 − z + 3z²/2) = 143.28 km`; exact 141.03 km. The series alternates
and converges slowly because `z` is not small against the series' radius
of convergence, `1/e`.

</details>

**Exercise 2.26.** At what specific attenuation does [Chapter 1](01-radar-equation.md)'s
detection range halve?

<details><summary>Answer</summary>

Set `R = R_f/2` in `40 log₁₀ 2 = 2αR`: `α = 12.04/165.89 = 0.07259 dB/km`.
The module's root finder returns 82.945 km: less than a tenth of a
decibel per kilometre halves the range.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill,
  2001.
- C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., Wiley,
  2016.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
  Modern Radar: Basic Principles*, SciTech, 2010.
- M. Born and E. Wolf, *Principles of Optics*, 7th ed., Cambridge
  University Press, 1999.
- J. Ruze, *Antenna tolerance theory — a review*, Proceedings of the IEEE,
  1966.
- T. T. Taylor, *Design of line-source antennas for narrow beamwidth and
  low side lobes*, IRE Transactions on Antennas and Propagation, 1955.
