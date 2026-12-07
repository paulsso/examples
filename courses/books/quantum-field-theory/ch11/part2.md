
## 11.2 Regularization

A divergent integral cannot be computed, only defined. A **regulator** makes every loop integral finite and depends on a parameter, a cutoff `Λ` or the number of dimensions `d`. Physics is recovered when the parameter is removed, after the divergences have been absorbed into the measured mass and charge. A regulator is scaffolding: it must leave no trace in the finished building. This sub chapter applies the two standard regulators to one integral and finds the one quantity they agree on.

### 11.2.1 Wick Rotation and a Hard Cutoff

A Minkowski loop integral has poles near the real `k⁰` axis, placed there by the Feynman `iε`. The first step of every loop computation moves the contour off those poles into a four-dimensional Euclidean space, where a cutoff has an obvious meaning.

#### Rotating the Contour

After the Feynman-parameter step of [§11.3.2](#1132-the-vacuum-polarization-function), the typical one-loop integral is

    ∫d⁴k/(2π)⁴ 1/(k² − Δ + iε)ⁿ,    k² = (k⁰)² − |k|².

At fixed `|k|`, with `E² = |k|² + Δ`, the poles in `k⁰` sit at `±(E − iε′)`: just below the positive real axis and just above the negative one, the placement the Feynman propagator of [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced) gives. [§4.3.3](04-propagators.md#433-feynmans-reading-and-the-vacuum) rotated a single mode this way; here the same rotation acts on a loop. The first and third quadrants are empty, so the contour can be turned counterclockwise by 90° onto the imaginary axis without crossing a pole; the arcs at infinity vanish because the integrand falls like `(k⁰)^{−2n}`. On the imaginary axis put `k⁰ = ik⁴`: then `dk⁰ = i dk⁴`, `k² = −k_E²` with the Euclidean `k_E = (k⁴, k)`, and

    ∫d⁴k/(2π)⁴ 1/(k² − Δ)ⁿ = i(−1)ⁿ ∫d⁴k_E/(2π)⁴ 1/(k_E² + Δ)ⁿ.

This is the **Wick rotation**. The Euclidean integrand is positive, has no poles and depends only on `|k_E|`. The `iε`, the small friction that picks the causal direction, has done its last job: it told the contour which way to swing. With the poles on the other sides the rotation would have had to go clockwise, with the opposite sign.

**Example 11.5** (Rotating the contour). Take `∫dk⁰ ((k⁰)² − E² + iε)⁻²` at `E = 1`. For finite `ε` it equals `iπ/(2a³)` with `a = √(E² − iε)`, from `∫dx/(x² + b²)² = π/(2b³)` with `b = ia`. The program integrates along the real axis for three values of `ε`, then evaluates the rotated form `i∫dk⁴ ((k⁴)² + E²)⁻²`:

{{OUT 11.5}}

The real-axis quadrature matches the closed form to every digit. As `ε` shrinks both approach the rotated value `iπ/2`, with an error that falls tenfold with each tenfold drop in `ε`; the real part, an artefact of finite `ε`, goes to zero. The integral wanted, at `ε → 0⁺`, is `i` times a smooth, positive Euclidean integral.

#### The Euclidean Bubble with a Cutoff

Every logarithmic divergence of this chapter reduces to the "bubble"

    I = ∫d⁴k_E/(2π)⁴ 1/(k_E² + m²)².

At large `k_E` the integrand goes as `k_E⁻⁴` and the measure as `k_E³dk_E`, so `I` diverges logarithmically. The **hard cutoff** stops the integral at `|k_E| = Λ`. The unit three-sphere has area `2π²` (compute `∫d⁴x e^{−x²} = π²` once as four Gaussians and once in radial form), so a radial integrand has `d⁴k_E/(2π)⁴ → k³dk/8π²`, and with `u = k²`,

    I(Λ) = (1/16π²) ∫₀^{Λ²} u du/(u + m²)² = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/16π².

For `Λ ≫ m` this is `[ln(Λ²/m²) − 1]/16π² + O(m²/Λ²)`. The course's `qft.euclidean_bubble_cutoff` is the closed form:

```python
def euclidean_bubble_cutoff(cutoff, m):
    x = (np.asarray(cutoff, dtype=float) / m) ** 2
    return (np.log1p(x) - x / (1 + x)) / (16 * np.pi**2)
```

`np.log1p` keeps small `Λ` accurate, where `ln(1 + x)` and `x/(1 + x)` nearly cancel.

**Example 11.6** (The bubble with a hard cutoff). The program compares the closed form with radial quadrature at `Λ/m = 10` and 1000, and with the asymptotic form:

{{OUT 11.6}}

Closed form and quadrature agree. At `Λ = 10m` the asymptotic form is off in the fourth digit, by the `2m²/Λ²` correction of Exercise 11.6; at `Λ = 1000m` the two agree to `10⁻⁸`. Multiplying the cutoff by 100 adds about `ln(10⁴)/16π² = 0.058`. A logarithmic divergence is mild, but no finite `Λ` is privileged.

#### Exercises

**Exercise 11.5.** Wick-rotate `∫d⁴k/(2π)⁴ (k² − Δ + iε)⁻³` and evaluate it. Check the Euclidean integral numerically at `Δ = 2`.

<details><summary>Answer</summary>

The rotation gives `i(−1)³∫d⁴k_E/(2π)⁴ (k_E² + Δ)⁻³`, and the Euclidean integral is `(1/16π²)∫₀^∞u du/(u + Δ)³ = 1/(32π²Δ)`, finite because `D = −2`. So the result is `−i/(32π²Δ)`. At `Δ = 2` the program's quadrature gives 0.00158314, equal to `1/64π²`.

</details>

**Exercise 11.6.** Expand the cutoff bubble to order `m⁴/Λ⁴` and use it to explain the gap between the closed and asymptotic forms at `Λ = 10m` in Example 11.6.

<details><summary>Answer</summary>

With `x = Λ²/m²`, `ln(1 + x) = ln x + 1/x − 1/(2x²) + …` and `x/(1 + x) = 1 − 1/x + 1/x² − …`, so `16π²I = ln x − 1 + 2/x − 3/(2x²) + O(x⁻³)`. At `x = 100`, `(2/x − 3/2x²)/16π² = 1.257 × 10⁻⁴`, exactly the gap between 0.02295572 and 0.02283001. The truncated expansion gives 0.02295571.

</details>

### 11.2.2 Dimensional Regularization

A cutoff is intuitive but breaks gauge invariance, as this section's last topic shows. 't Hooft and Veltman (1972) found a regulator that respects every symmetry of QED: compute the integral in `d` dimensions, where it converges, and treat `d` as a continuous variable.

#### Integrals in d Dimensions

In `d` Euclidean dimensions, with the sphere area `S_{d−1} = 2π^{d/2}/Γ(d/2)`,

    I_d = ∫d^dk_E/(2π)^d 1/(k_E² + m²)² = (S_{d−1}/(2π)^d) ∫₀^∞ k^{d−1}dk/(k² + m²)².

For `d < 4` the radial integral converges and, with `u = k²/m²`, is a Beta function, `(m^{d−4}/2)Γ(d/2)Γ(2 − d/2)`. The `Γ(d/2)` cancels against the sphere:

    I_d = Γ(2 − d/2)/(4π)^{d/2} · m^{d−4}.

This is an analytic function of `d`, singular only where `Γ(2 − d/2)` has poles, `d = 4, 6, …`. The four-dimensional divergence has become a pole. Set `d = 4 − ε`. The charge acquires mass dimension `ε/2`, compensated by writing `e → eμ^{ε/2}` with an arbitrary scale `μ`, so the bubble becomes `I = Γ(ε/2)(4πμ²/m²)^{ε/2}/16π²`. With `Γ(ε/2) = 2/ε − γ_E + O(ε)` (Exercise 11.7), where `γ_E = 0.5772…` is Euler's constant,

    I = [2/ε − γ_E + ln 4π − ln(m²/μ²)]/16π² + O(ε).

The pole `2/ε` plays the role of the cutoff's `ln Λ²`, and both come with `−ln m²`. The method resembles the zeta-function regularization of the Casimir sum `1 + 2 + 3 + …` in [§3.4.2](03-canonical-quantization.md#342-the-casimir-energy-in-one-dimension): compute where the expression converges, find an analytic formula, and continue it. The divergence does not disappear; it becomes a pole that can be seen and subtracted.

**Example 11.7** (Integrals in d dimensions). The program checks the `d`-dimensional formula against radial quadrature at `d = 3` and 3.5, then compares the exact `Γ(ε/2)(4π)^{ε/2}/16π²` (at `m = μ = 1`) with its two-term expansion:

{{OUT 11.7}}

At `d = 3` the formula gives `1/(8π) = 0.03978874`; at `d = 3.5`, a dimension with no geometric meaning, quadrature agrees just as well. Near four dimensions the exact value grows like `2/ε`, while its difference from the expansion falls tenfold with `ε`: the remainder is `O(ε)` and vanishes once the pole is subtracted.

#### One Logarithm, Two Constants

The two regulators give

    cutoff:      I = [ln(Λ²/m²) − 1]/16π²,
    dim. reg.:   I = [2/ε − γ_E + ln 4π − ln(m²/μ²)]/16π².

They disagree about the constant, and that does not matter: a constant inside a divergent quantity is absorbed with the divergence into the measured charge. The conventions for what to subtract are renormalization *schemes*: subtracting `2/ε` alone is minimal subtraction (MS); subtracting `2/ε − γ_E + ln 4π` is the widely used MS-bar. Predictions expressed through measured quantities are the same in every scheme. What the regulators agree on is the coefficient of the logarithm, `1/16π²` per unit of `ln Λ²` or `ln μ²`. It says how fast the integral changes when the scale where it is cut off changes, and in [§11.3.3](#1133-the-running-coupling) it becomes the rate at which `α` runs, which is measurable. The Casimir energy of [§3.4.3](03-canonical-quantization.md#343-a-lattice-regulator-and-regulator-independence) taught the same lesson: a lattice and an exponential cutoff disagreed on every divergent term and agreed on the finite force. Two surveyors who measure heights from sea level and from a valley floor quote different heights for every hill, but agree on every slope.

**Example 11.8** (One logarithm, two constants). The program differentiates the cutoff bubble with respect to `ln Λ²` at `Λ = 1000m`, and the dimensionally regularized bubble with respect to `ln μ²`, which gives `(ε/2)Γ(ε/2)/16π² = Γ(1 + ε/2)/16π²`, at `ε = 10⁻⁶`:

{{OUT 11.8}}

Both slopes are `1/16π² = 0.00633257` up to corrections that vanish with the regulator: the cutoff slope is `(1 − 2m²/Λ²)/16π²`, low by a fraction `2 × 10⁻⁶` at `Λ = 1000m`. The constants differ: `−1` against `−γ_E + ln 4π = 1.9538086` beside the pole.

#### Gauge Invariance Chooses the Regulator

The Ward identity of [§8.3.2](08-photons.md#832-the-ward-identity) requires the vacuum polarization to vanish at `q = 0` ([§11.3.1](#1131-the-photon-self-energy)). There its numerator is

    Tr[γ^μ(k̸ + m)γ^ν(k̸ + m)] = 4[2k^μk^ν − g^{μν}(k² − m²)].

Under symmetric integration `k^μk^ν → g^{μν}k²/d`, the only symmetric tensor with the right trace. After Wick rotation `Π^{μν}(0)` is `g^{μν}` times

    J = ∫d^dk_E/(2π)^d [(1 − 2/d)k_E² + m²]/(k_E² + m²)².

A nonzero `J` is a photon mass term. With a cutoff in `d = 4`, using `u(u/2 + m²) = ½[(u + m²)² − m⁴]`,

    J(Λ) = (1/16π²) ∫₀^{Λ²} u(u/2 + m²)du/(u + m²)² = [Λ² − m²Λ²/(Λ² + m²)]/32π²,

which grows like `Λ²/32π²`: a photon mass squared of order `αΛ²`. In `d` dimensions the two pieces are `(d/2)Γ(1 − d/2)m^{d−2}/(4π)^{d/2}` and `Γ(2 − d/2)m^{d−2}/(4π)^{d/2}`, and since `(1 − 2/d)(d/2) = d/2 − 1` and `Γ(2 − d/2) = (1 − d/2)Γ(1 − d/2)`,

    J ∝ (d/2 − 1)Γ(1 − d/2) + (1 − d/2)Γ(1 − d/2) = 0

for every `d`, and so for its continuation to `d = 4`. The photon stays massless.

**Example 11.9** (Gauge invariance chooses the regulator). The program evaluates `J` with a cutoff by quadrature and closed form, and in dimensional regularization at `d = 1` and 1.5, where both pieces converge:

{{OUT 11.9}}

With a cutoff `J/Λ²` approaches `1/32π² = 0.003166`. At `d = 1` and 1.5 the integral vanishes to quadrature precision, though its integrand changes sign at one radius only: positive and negative parts cancel exactly. A cutoff needs a photon-mass counterterm added by hand at every order; dimensional regularization builds the symmetry in.

| | Hard cutoff `Λ` | Dimensional regularization |
|---|---|---|
| divergence appears as | `ln Λ²`, `Λ²` | a pole `2/ε` |
| power divergences | present, `∝ Λ²` | absent (scaleless integrals vanish) |
| coefficient of the log | `1/16π²` | `1/16π²` |
| constant | `−1` | `−γ_E + ln 4π` (scheme dependent) |
| gauge invariance | broken: photon mass `∝ Λ²` | kept |

#### Exercises

**Exercise 11.7.** Derive `Γ(ε/2) = 2/ε − γ_E + O(ε)` from `Γ(1 + x) = xΓ(x)` and `Γ′(1) = −γ_E`, and expand `(4πμ²/m²)^{ε/2}` to obtain the dimensionally regularized bubble.

<details><summary>Answer</summary>

`Γ(x) = Γ(1 + x)/x = [1 − γ_Ex + O(x²)]/x = 1/x − γ_E + O(x)`; put `x = ε/2`. Next `A^{ε/2} = 1 + (ε/2)ln A + O(ε²)`. The product is `2/ε − γ_E + ln A + O(ε)`, and `A = 4πμ²/m²` gives the result. Only the first two terms of each factor matter, because the `O(ε)` terms multiply at most `2/ε`.

</details>

**Exercise 11.8.** The *tadpole* `∫d^dk_E/(2π)^d (k² + m²)⁻¹` has `D = 2`. Evaluate it with a cutoff and in dimensional regularization. Where has the `Λ²` gone?

<details><summary>Answer</summary>

Cutoff: `[Λ² − m² ln(1 + Λ²/m²)]/16π²`. Dimensional: `Γ(1 − d/2)m^{d−2}/(4π)^{d/2}`, and with `Γ(−1 + ε/2) = −(2/ε − γ_E + 1) + O(ε)` it is `−(m²/16π²)[2/ε − γ_E + ln 4π + 1 − ln(m²/μ²)]`. The program finds −12.683871 at `ε = 0.001` (`m = μ = 1`) against −12.683853 for the expansion, an `O(ε)` remainder. There is no `Λ²`: a pure power `∫d^dk (k²)^{−a}` has no scale to carry its dimension and is zero in dimensional regularization, so only logarithms, multiplied by the masses present, survive.

</details>
