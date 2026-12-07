
## 10.2 Beamwidth, Scan Loss and Grating Lobes

A fixed array looks at a target at 60° through an aperture foreshortened to half its length. The beam widens and becomes lopsided, the gain falls, and if the elements are too far apart a second main beam appears.

### 10.2.1 Beamwidth in sin θ and in Angle

The array factor depends on angle only through `ψ = kd(sin θ − sin θ₀)`. In `u = sin θ` the beam has one fixed shape that slides along the axis as `θ₀` changes; the notebook's first plot shows three steered beams collapse onto one curve.

#### The Half-Power Width in sin θ

The *half-power beamwidth* (HPBW) is the width between the two points where `|AF|²` has fallen to one half, −3 dB. For the continuous aperture of [§2.2.1](02-antennas-propagation.md#221-the-line-aperture) these lie at `sinc² u = 1/2`; with `x = πu`, the root of `sin x / x = 1/√2` is `x = 1.39156`, so the width is `2x/π = 0.886` in units of `λ/D`. For the array, the root `ψ_h` of `sin(Nψ/2)/(N sin(ψ/2)) = 1/√2` tends to `2 × 1.39156/N`, and with `ψ = 2π(d/λ)Δu` the width in sine space is

    Δu = 2ψ_h / (2π d/λ) ≈ 0.886 λ/(N d),

the same constant as for the slit.

**Example 10.9** (Where 0.886 comes from). The program finds both roots by Brent's method:

```text
--- Example 10.9: Where 0.886 comes from
root of sin(x)/x = 1/sqrt(2): x = 1.39156; 2x/pi = 0.8859
N = 16 Dirichlet kernel: half power at psi = 0.174239, N psi/2 = 1.39391
  half-power width in sin(theta): du = 0.110924, against 0.886/(N d) = 0.110750
```

For 16 elements the root sits 0.17 % above the continuous value, and the exact width is 0.16 % wider than the rule.

#### Scan Broadening

Near the beam centre `du = cos θ dθ`, so a fixed `Δu` corresponds to

    θ_3dB ≈ 0.886 λ / (N d cos θ₀).

The beam broadens as `1/cos θ₀` because, seen from `θ₀`, the array of length `Nd` appears foreshortened to `Nd cos θ₀`. Tilt a torch toward a wall and its round spot stretches; the array's beam does the same. The exact edges are the directions whose sines differ from `sin θ₀` by `±Δu/2`:

    θ_3dB = arcsin(sin θ₀ + Δu/2) − arcsin(sin θ₀ − Δu/2).

The module's `array_beamwidth(weights, d_over_lambda, theta0)` assumes no formula: on each side it steps outward in `sin θ` by `0.05λ/(Nd)` until `|AF|²` drops below one half, then root-finds `|AF|² − 1/2` within that step. The stepping makes it work for any taper.

**Example 10.10** (Scan broadening of the 16-element beam). The exact width, the arcsine mapping, and the `1/cos θ₀` rule:

```text
--- Example 10.10: Scan broadening of the 16-element beam
  scan   exact HPBW    arcsin mapping   0.886 lambda/(N d cos th0)   rule/exact
    0    6.359 deg     6.359 deg         6.346 deg                  0.9979
   30    7.349 deg     7.349 deg         7.327 deg                  0.9971
   45    9.025 deg     9.025 deg         8.974 deg                  0.9943
   60   12.993 deg    12.993 deg        12.691 deg                  0.9767
```

The root-finder and the arcsine mapping agree to `10⁻⁹` rad, confirming that the pattern is a pure translation in `sin θ`. The rule is good to 0.3 % out to 30°; at 60° it is 2.3 % narrow (the exact beam is 2.4 % wider), because the arcsine curves away from its tangent across the beam. A 6.4° beam at broadside becomes 13° at 60°, halving the angular accuracy.

#### The Lopsided Beam at Large Scan

The arcsine's slope `1/√(1 − u²)` grows toward `u = 1`, so the outer half of the beam, nearer endfire, is stretched more than the inner half. If `sin θ₀ + Δu/2 > 1` the outer edge does not exist at all: the pattern never falls to half power before endfire.

**Example 10.11** (The lopsided beam at large scan). Both edges of the beam steered to 60°, checked by the independent element sum, and the scan at which the outer edge reaches 90°:

```text
--- Example 10.11: The lopsided beam at large scan
steered to 60 deg: half-power edges at 54.151 and 67.144 deg
  inner half-width 5.849 deg, outer half-width 7.144 deg
the outer edge reaches endfire at a scan of 70.83 deg
array_beamwidth at 75 deg raises ValueError: True
```

At 60° the outer half is 22 % wider than the inner, and the midpoint of the edges, 60.65°, is not the beam's peak. Beyond 70.83° there is no outer edge, and `array_beamwidth` raises a `ValueError` rather than return a meaningless number. Practical arrays limit their scan to about ±60°, for this reason and the next.

#### Exercises

**Exercise 10.7.** Compute the broadside HPBW of a 64-element half-wavelength array with `array_beamwidth` and compare it with `0.886λ/(Nd)`. Why is the agreement better than for 16 elements?

<details><summary>Answer</summary>

Both give 1.5864°, agreeing to better than 0.1 %. With more elements the main beam occupies a smaller `ψ`, where `N sin(ψ/2) ≈ Nψ/2`, so the half-power root approaches the sinc root 1.39156.

</details>

**Exercise 10.8.** At what scan does the `1/cos θ₀` rule predict a beam twice as wide as at broadside? What does the exact calculation give there?

<details><summary>Answer</summary>

`cos θ₀ = 1/2`, so 60°. The exact ratio is `12.993/6.359 = 2.043`, slightly more than double, consistent with the rule being 2.3 % narrow at 60°.

</details>

### 10.2.2 Scan Loss and the Element Pattern

The foreshortening that widens the beam also lowers its gain.

#### The Projected Aperture

[§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity) related gain to effective area, `G = 4πA_e/λ²`. Seen from `θ₀`, an array of area `A` presents the projected area `A cos θ₀`. An ideal element, one that adds nothing beyond its share of the aperture, therefore has the power pattern `cos θ`, and

    G(θ₀) = G(0) cos θ₀,     scan loss = 10 log₁₀ cos θ₀  dB (one way),

which is −3.01 dB at 60°. The loss and the broadening are two faces of one fact: in the scan plane the beam widens as `1/cos θ₀`, in the other plane it does not, so the solid angle it fills grows as `1/cos θ₀` and the directivity falls as `cos θ₀`. The product `θ_3dB cos θ₀` stays nearly constant.

Real elements are worse. Mutual coupling changes each element's impedance as the array scans, and a patch over a ground plane has its own pattern; a common model is `cos^{1.5} θ`. The module's `scan_loss_db(theta0, exponent)` returns `exponent × 10 log₁₀ cos θ₀`.

**Example 10.12** (Scan loss of the projected aperture). The one-way loss for the ideal and the `cos^{1.5}` element, and the product `θ_3dB cos θ₀`:

```text
--- Example 10.12: Scan loss of the projected aperture
  scan    cos(th0)   one-way loss, cos element   cos^1.5 element
    0    1.0000         0.00 dB                   0.00 dB
   30    0.8660        -0.62 dB                  -0.94 dB
   45    0.7071        -1.51 dB                  -2.26 dB
   60    0.5000        -3.01 dB                  -4.52 dB
   70    0.3420        -4.66 dB                  -6.99 dB
  HPBW x cos(th0): 6.359 deg at 0, 6.364 deg at 30
```

The loss stays under 1 dB to 30° and steepens beyond 45°; at 70° the `cos^{1.5}` element loses 7 dB one way. The product `θ_3dB cos θ₀` is constant to 0.1 % from 0° to 30°.

#### Scan Loss in the Radar Equation

A monostatic array transmits and receives, and the radar equation of [§1.3.1](01-radar-equation.md#131-following-the-power), `SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L)`, contains the gain squared. The one-way loss is paid twice: 6.02 dB at 60° for an ideal element. The maximum range scales as `SNR^{1/4}`, so `R_max(θ₀) = R_max(0) (cos θ₀)^{1/2}`.

**Example 10.13** (Scan loss in the radar equation). [§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range)'s S-band radar (1 MW, 40 dBi, 3 GHz, a 1 m² target, 1 MHz, 3 dB noise figure, 6 dB losses) with its required single-pulse SNR of 13.2 dB, the gain reduced by the ideal scan loss and passed to `max_detection_range`:

```text
--- Example 10.13: Scan loss in the radar equation
Chapter 1 radar (1 MW, 40 dBi, 3 GHz, 1 m^2, B = 1 MHz, F = 3 dB, L = 6 dB), SNR 13.2 dB:
  broadside: R_max = 165.89 km
  scanned to 30 deg: G = 39.38 dBi, two-way loss 1.25 dB, R_max = 154.38 km (0.9306 x)
  scanned to 45 deg: G = 38.49 dBi, two-way loss 3.01 dB, R_max = 139.50 km (0.8409 x)
  scanned to 60 deg: G = 36.99 dBi, two-way loss 6.02 dB, R_max = 117.30 km (0.7071 x)
```

At 60° the radar sees about 30 % less far, and the ratios are exactly `√cos θ₀`. A single face covers its sector unevenly, which is why ship-borne and missile-defence radars use three or four faces of about ±45° to ±60° each, or spend more pulses on beams far from broadside to win the loss back by integration ([§4.4](04-noise-detection.md#44-integrating-several-pulses)).

#### Exercises

**Exercise 10.9.** With a `cos^{1.5} θ` element pattern, what is the two-way scan loss at 60°, and by what factor does the maximum range fall?

<details><summary>Answer</summary>

`2 × 1.5 × 10 log₁₀ 2 = 9.03 dB`. The range scales as `10^{−9.03/40} = (1/2)^{0.75} = 0.5946`: the radar of Example 10.13 would see only 98.6 km at 60°.

</details>

**Exercise 10.10.** For an ideal element, at what scan has the maximum range fallen to 90 % of its broadside value?

<details><summary>Answer</summary>

`√cos θ₀ = 0.9` gives `cos θ₀ = 0.81`, `θ₀ = 35.90°`.

</details>

### 10.2.3 Grating Lobes

[§10.1.2](#1012-the-geometric-series-and-its-closed-form) found that the array factor repeats: at `ψ = 2π` every element is again in phase with its neighbour, and the full main beam reappears. Whether that copy lands in real space depends on the spacing.

#### Spatial Aliasing

The array factor is periodic in `ψ` with period `2π`, since shifting `ψ` by `2π` multiplies every term by the same factor `±1`. Wherever `ψ = 2πq`, `q ≠ 0`, a complete copy of the main beam appears, at

    sin θ_g = sin θ₀ + q λ/d,     q = ±1, ±2, …

These *grating lobes* are not sidelobes: they have the full gain of the main beam, and a target in one is detected as well as in the main beam and reported at the wrong angle.

The cause is sampling. An array samples the aperture every `d` and cannot tell phase ramps apart that differ by `2π` per element. In time this is aliasing; in slow time it is Doppler folding and the blind speeds of [§8.1.3](08-doppler-processing.md#813-slow-time-aliasing-and-blind-speeds), the strobe-lit wagon wheel that seems to stand still. In optics it is the diffraction grating, whose orders obey `d sin θ = nλ` (the quantum mechanics book, §1.3.2, uses the same equation for electron diffraction from a crystal). A widely spaced array *is* a diffraction grating, and the grating lobes are its higher orders.

**Example 10.14** (A grating lobe at 0.7 wavelength spacing). Space the 16 elements 0.7λ apart and steer to 45°. `grating_lobe_directions(d_over_lambda, theta0)` lists every `θ_g` in visible space, and the program checks the element sum there:

```text
--- Example 10.14: A grating lobe at 0.7 wavelength spacing
d = 0.7 lambda steered to 45 deg: grating lobes at -46.18 deg
  psi there = -2.000000 pi, |AF| = 1.000000
  grating-free scan limit for 0.7 lambda: 25.38 deg
```

With `q = −1`, `sin θ_g = 0.70711 − 1/0.7 = −0.72146`, or −46.18°: a target there is received with exactly the gain of one at +45°. The `q = +1` copy would need `sin θ = 2.13`. Directions with `|sin θ| > 1` form *invisible space*: the formula extends there, but no wave travels that way.

#### The Grating-Free Condition

To keep every grating lobe invisible for scans up to `|θ₀|`, the nearest one, on the opposite side (`q = −sign θ₀`), must stay beyond 1: `λ/d − |sin θ₀| ≥ 1`, or

    d ≤ λ / (1 + |sin θ₀|).

Broadside alone allows `d ≤ λ`; scanning to endfire requires `d ≤ λ/2`. Half-wavelength spacing is the *spatial Nyquist rate*, two samples per wavelength of the aperture field, as two samples per period is the Nyquist rate in time. The module's `max_scan_without_grating_lobes(d_over_lambda)` returns `arcsin(λ/d − 1)`: `π/2` for `d ≤ λ/2`, 0 at `d = λ`, and NaN for `d > λ`, where even the broadside beam has grating lobes.

**Example 10.15** (Spacing against grating-free scan). The program evaluates six spacings and confirms, for each finite limit, that no lobe is visible just inside it:

```text
--- Example 10.15: Spacing against grating-free scan
  d/lambda   largest grating-free scan
   0.50      90.00 deg
   0.55      54.90 deg
   0.70      25.38 deg
   0.80      14.48 deg
   1.00      0.00 deg
   1.20      none (lobes even at broadside)
```

The limit falls steeply. Ten per cent above λ/2 already restricts the scan to ±55°, and 0.7λ allows only ±25°: the 45° steer of Example 10.14 was outside the safe range, which is why its grating lobe appeared.

#### Elements versus Scan

Why not always use λ/2? Every element costs a transmit/receive module. A square grid of spacing `d` fills an area `A` with `A/d²` elements; with `A = Gλ²/(4π)` from [§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity) and `d = λ/(1 + sin θ_max)`,

    N_el = G (1 + sin θ_max)² / (4π),

which is `G/π` at `d = λ/2`. The scan requirement sets the element count, and the count sets the cost.

**Example 10.16** (Elements of a 40 dBi array). Chapter 1's 40 dBi gain at 3 GHz as a square-grid planar array:

```text
--- Example 10.16: Elements of a 40 dBi array
40 dBi at 3 GHz: aperture G lambda^2/(4 pi) = 7.947 m^2
  scan req.   max spacing d/lambda   elements A/d^2
  endfire     0.5000                    3183
  +-60 deg    0.5359                    2771
  +-45 deg    0.5858                    2319
  +-30 deg    0.6667                    1790
```

At half-wavelength spacing the 7.947 m² aperture of [§2.1.2](02-antennas-propagation.md#212-effective-aperture-and-reciprocity) needs 3,183 elements. A face that scans only ±60° saves 13 % of them, a ±30° face 44 %: another reason multi-face radars give each face a narrower sector.

#### Exercises

**Exercise 10.11.** Derive `d ≤ λ/(1 + |sin θ₀|)` from `sin θ_g = sin θ₀ + qλ/d`. Up to what scan is a 0.6λ array free of grating lobes?

<details><summary>Answer</summary>

The nearest grating lobe, `q = −sign(θ₀)`, sits at `|sin θ_g| = λ/d − |sin θ₀|`, which must stay beyond 1. For `d = 0.6λ`, `|sin θ₀| ≤ 1/0.6 − 1 = 2/3`, so `θ₀ ≤ arcsin(2/3) = 41.81°`.

</details>

**Exercise 10.12.** A 77 GHz automotive radar must steer over ±60° without grating lobes. What is the largest spacing, in wavelengths and in millimetres?

<details><summary>Answer</summary>

`d ≤ λ/(1 + sin 60°) = 0.5359λ`, which with `λ = 3.8934 mm` is 2.086 mm.

</details>

**Exercise 10.13.** A linear array has `d = λ`. Where are its grating lobes at broadside, and why are they a problem?

<details><summary>Answer</summary>

`sin θ_g = ±1`: the lobes sit at ±90°, at endfire, with full gain. Anything along the array's axis is received as strongly as in the main beam, and the slightest scan brings a lobe into visible space. The element pattern, weak at endfire, softens them but does not remove them.

</details>
