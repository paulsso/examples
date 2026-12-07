
## 3.3 The 1PI Effective Action

Many connected diagrams are still redundant. A two-point diagram made of two self-energy insertions joined by a line says nothing its halves did not already say. The Legendre transform of `W` strips these too and leaves the effective action `Γ`, built only from diagrams that cannot be cut in two by severing one line. `Γ` is the quantum analogue of the classical action, and this sub chapter shows in what precise sense.

### 3.3.1 The Legendre Transform

Thermodynamics uses the Legendre transform to exchange entropy for temperature, or volume for pressure. Here it exchanges the source for the mean field.

#### From a Source Knob to a Field Knob

`W(J)` answers: with the source set to `J`, what are the fluctuations? Its derivative is the mean, `φ(J) ≡ W′(J) = ⟨x⟩_J`. Often one wants the converse: which source holds the mean at a chosen `φ`, and what does that cost? An experimentalist can set a magnetic field and measure the magnetization (the *source knob*), or ask which field holds the magnetization at a chosen value (the *field knob*). The *effective action* answers the second question:

    Γ(φ) = Jφ − W(J),     with J = J(φ) the solution of W′(J) = φ.

The definition is due to Jona-Lasinio (1964). `W″` is a variance, hence positive, so `W′` is increasing and `J(φ)` is unique. Differentiating, `Γ′(φ) = J + φJ′ − W′(J)J′ = J`. The roles are symmetric: `W′(J) = φ` and `Γ′(φ) = J`, each function the Legendre transform of the other, just as the Gibbs free energy `G(T, P) = F + PV` is the transform of the Helmholtz `F(T, V)`. The vacuum has no source, `J = 0`, so it sits where `Γ′(φ) = 0`. That is why [Chapter 8](08-effective-potential.md) finds vacua by minimizing `Γ`.

For a free field, `W = J²/2`, so `φ = J` and `Γ = φ²/2`: the effective action equals the classical action. With interactions `Γ = S + (quantum corrections)`, which [§3.4.1](#341-loops-count-powers-of-ħ) orders in `ħ`. The module transforms numerically, solving `⟨x⟩_J = φ` with Brent's method from the classical guess `J = S′(φ)`:

```python
def zero_dim_effective_action(phi, lam, hbar=1.0):
    mean = lambda j: zero_dim_w(lam, j, hbar, moment=1) - phi
    j0 = phi + lam * phi**3 / 6  # classical source S'(φ)
    j = optimize.brentq(mean, j0 - 2.0, j0 + 2.0, xtol=1e-14, rtol=1e-15)
    return float(j * phi - zero_dim_w(lam, j, hbar)), float(j)
```

**Example 3.10** (The Legendre transform at λ = 1). The program computes `Γ(φ)` and `J(φ)`, then checks `Γ′(φ) = J` and `W′(J) = φ` by central differences:

@@3.11@@

Both relations hold. `Γ` lies above `S`, and the source lies above the classical force: at `φ = 1`, `J = 1.440` against `S′ = 1.167`. The integral of a total derivative vanishes, `∫dx (d/dx)e^{−S + Jx} = 0`, so `⟨S′(x)⟩_J = J` exactly (the zero-dimensional Schwinger–Dyson equation, which the program checks as `J = φ + λ⟨x³⟩_J/6`). The source equals the force averaged over the fluctuations, not the force at the average. The cubic force weights the large excursions, `⟨x³⟩ = φ³ + 3φG_c^{(2)} + G_c^{(3)}`, and at `φ = 1` the average exceeds `S′(φ)` by 0.273.

#### The Curvature Is the Inverse Propagator

Differentiate `Γ′(φ(J)) = J` with respect to `J`: `Γ″(φ)φ′(J) = 1`, and `φ′ = W″`, so

    Γ″(φ) = 1 / W″(J).

`W″` is the connected two-point function in the background `φ`, the full propagator; `Γ″` is the full inverse propagator. At tree level it is `S″`. In a field theory `Γ″` is the operator `δ²Γ/δφ(x)δφ(y)`, whose Fourier transform at `φ = 0` is `p² + m² − Σ(p²)` with the self-energy `Σ` of [§3.3.2](#332-one-particle-irreducibility). Its zero is the pole of the propagator, the physical mass, which is how [Chapter 5](05-phi4-renormalization.md) fixes the mass counterterm.

**Example 3.11** (The curvature of Γ is the inverse propagator). The program compares second differences of `Γ` with the reciprocal variance at the corresponding source:

@@3.12@@

At `φ = 0` the curvature is `1.332` against the classical 1: the interaction stiffens the field, a positive mass shift. The perturbative `1 + λ/2 − 5λ²/12 = 1.083` is far off at `λ = 1`. The exact `Γ″` is easy in zero dimensions; in four it is the hardest part of the theory.

#### Γ Is Convex

`W″(J)` is a variance and positive for every `J`, so `Γ″(φ) > 0` for every `φ`: the effective action is convex whatever the classical action looks like. For a double well, `S = −x²/2 + λx⁴/4!`, with two minima at `±√(6/λ)` and a hump between, this is striking. `Γ(φ)` is the cheapest way to hold the *average* at `φ`. Between the wells the cheapest way is not to sit on the hump but to occupy both wells with suitable weights. The effective potential is the true landscape after averaging the shaking, and the shaking removes every dip that a mixture can undercut.

**Example 3.12** (Γ is convex even when S is not). For `λ = 0.5` the program transforms the double well with its own quadrature and compares second differences of `Γ` with `1/W″`:

@@3.13@@

`S″ < 0` for `|φ| < 2`, yet `Γ″ > 0` everywhere. Its smallest value, `0.094` at the origin, is the reciprocal of a large variance, `⟨x²⟩ ≈ 10.7`: with no source the field sits in either well, near `x² = 12`. At the classical minimum `φ = 3.4641`, `Γ` lies `0.74` above `Γ(0)`, close to `ln 2 = 0.69`. Holding the mean at 0 lets the field use both wells; holding it at one minimum confines it to one, an entropy cost `ln 2`. In infinite volume that cost becomes negligible next to the volume, and `Γ` turns flat between the minima, the Maxwell construction that [Chapter 8](08-effective-potential.md) connects with symmetry breaking.

#### Exercises

**Exercise 3.12.** Show that the Legendre transform of `W = ½JᵀGJ` is `Γ = ½φᵀAφ` with `A = G⁻¹`, and check `zero_dim_effective_action(0.7, 0.0)`.

<details><summary>Answer</summary>

`φ = GJ`, so `J = Aφ` and `Γ = φᵀAφ − ½φᵀAφ = ½φᵀAφ`: for a free theory `Γ = S`. The module returns `Γ = 0.245` and `J = 0.7`.

</details>

**Exercise 3.13.** Differentiate `Γ″(φ(J)) = 1/W″(J)` once more to show `Γ‴ = −W‴/W″³`, and check it at `λ = 1`, `J = 0.8`.

<details><summary>Answer</summary>

The left side gives `Γ‴W″`, the right side `−W‴/W″²`. The program finds `Γ‴ = 0.38116` from `Γ` and `−W‴/W″³ = 0.38114` from `W`: the vertex is the connected three-point function with its legs removed.

</details>

**Exercise 3.14.** A student argues that the double well's `Γ` has two minima, because `Γ = S + (small corrections)`. What is wrong, and when is the argument nearly right?

<details><summary>Answer</summary>

Where `S″ < 0` the corrections are not small; the one-loop term `ln S″` of [§3.4.1](#341-loops-count-powers-of-ħ) is not even real. Convexity is exact. The argument is nearly right when tunnelling is suppressed, at small `ħ` or large volume: then `Γ` is nearly flat between the wells and close to `S + (ħ/2) ln S″` near each minimum.

</details>

### 3.3.2 One-Particle Irreducibility

A diagram is *one-particle irreducible* (1PI) if it stays connected when any single internal line is cut. This section shows that the Taylor coefficients of `Γ` are the 1PI diagrams with their legs removed, and that `W` is rebuilt from them as trees.

#### Self-Energy and the Geometric Series

Let the *self-energy* `Σ` be the sum of 1PI two-point diagrams without their two external propagators. Every connected two-point diagram is a chain, line–insertion–line–insertion–…, because a reducible diagram has a line whose cutting leaves two parts, each again a chain. Summing,

    G = G₀ + G₀ΣG₀ + G₀ΣG₀ΣG₀ + … = 1/(G₀⁻¹ − Σ),     Γ⁽²⁾ = 1/G = G₀⁻¹ − Σ.

This is the Dyson equation; in zero dimensions `Γ⁽²⁾ = 1 − Σ`. Watch the sign. The weight is `e^{−S}`, so the action's `+λx⁴/4!` gives the diagram factor `−λ`, while `Γ` enters like `S`. Hence for `n ≥ 3` the coefficient `Γ⁽ⁿ⁾` is *minus* the sum of amputated 1PI diagrams, and `Γ⁽⁴⁾` starts at `+λ` while the cross is `−λ`.

**Example 3.13** (The self-energy and the geometric series). The program sums the 1PI two-point diagrams, inverts `1 − Σ` as a series, and compares with `zero_dim_series`:

@@3.14@@

The 1PI diagrams are the tadpole and, at second order, the double scoop and the sunset, `5/12`. The geometric series supplies the reducible cactus, `Σ₁² = 1/4`. In field theory only the sunset depends on the momentum flowing through it, which makes it the first diagram to renormalize the field in [Chapter 5](05-phi4-renormalization.md).

#### Amputation and the Four-Point Vertex

Two more derivatives of `Γ″ = 1/W″` (Exercise 3.13 did the first) give

    Γ⁗ = −W⁗/W″⁴ + 3W‴²/W″⁵,     so at φ = 0:  Γ⁽⁴⁾ = −G_c^{(4)} / (G_c^{(2)})⁴,

since symmetry makes `W‴` vanish there. Each external point of `G_c^{(4)}` hangs on a full propagator; dividing by four of them *amputates* the legs and leaves the vertex itself, without the corrections that merely dress the incoming and outgoing particles.

**Example 3.14** (Amputation: the four-point vertex). The program compares the connected, the 1PI and the amputated exact series, then computes `Γ⁽⁴⁾` at `λ = 0.1` from fourth differences of `Γ` and from the moments:

@@3.15@@

The connected `7/2` is three bubbles and four leg tadpoles, `3·½ + 4·½`. The 1PI diagrams are the bubbles alone, and amputation removes the leg tadpoles, which are first-order self-energies on a leg. At `λ = 0.1` both numerical routes give `0.08872`, and the exact series brackets it: `0.08500`, `0.09025`, `0.08800` through `λ²`, `λ³`, `λ⁴`, with growing coefficients, a first sight of [§3.4.2](#342-the-series-is-asymptotic). In four dimensions the bubble's loop integral diverges logarithmically, the subject of [Chapter 4](04-loops-regularization.md).

#### Trees of Γ Rebuild W

Take `Γ` as if it were a classical action, with propagator `1/Γ″` and vertices `−Γ⁽ⁿ⁾`, and draw only *trees*, diagrams without loops. Their sum is the exact `W`. The reason is the Legendre transform itself. At tree level `∫dx e^{−S + Jx}` is dominated by the classical solution `S′(x_c) = J`, and `W_tree = Jx_c − S(x_c)` is the transform of `S`. Solving `S′(x) = J` by iteration, `x = J − (λ/6)x³ = J − (λ/6)J³ + …`, grafts one vertex onto the branches at each step: the iteration *is* the sum of trees. Since `W` is the transform of `Γ`, it is the sum of trees of `Γ`. The full quantum theory is the classical theory of `Γ`; that is the sense in which `Γ` is the *quantum action*, with all the loops hidden in its vertices.

At `φ = 0`, two more derivatives of the Legendre relations give the six-point function

    G_c^{(6)} = −Γ⁽⁶⁾ (G_c^{(2)})⁶ + 10 (Γ⁽⁴⁾)² (G_c^{(2)})⁷:

one 1PI six-point vertex with six legs, plus two four-point vertices joined by one line, with 10 ways to split six legs into two triples. The first 1PI six-point diagram is the triangle, a loop of three vertices each with two legs: 15 ways to pair the legs, one cyclic arrangement, `S = 1`, so `Γ⁽⁶⁾ = −(−λ)³·15 = 15λ³`.

**Example 3.15** (Trees of Γ rebuild W: the six-point function). The program computes the sixth cumulant from exact moments and compares with the tree formula:

@@3.16@@

Both give `10λ² − 80λ³`. At `λ²` the six-point function is a pure tree, two crosses joined by a line. At `λ³` the tree term gives `−65λ³` (loop corrections on its vertices and lines) and the triangle `−15λ³`.

#### Three Routes to the Same Coefficients

The table collects the diagrams through second order, signs `(−1)ⁿ` included, with `Γ⁽⁴⁾ = −(1PI)`:

| quantity | λ¹ | λ² |
|---|---|---|
| `W(0)` | figure-eight `−1/8` | dumbbell `1/16` + basketball `1/48` = `1/12` |
| `G_c^{(2)}` | tadpole `−1/2` | cactus `1/4` + double scoop `1/4` + sunset `1/6` = `2/3` |
| `G_c^{(4)}` | cross `−1` | bubbles `3·½` + leg tadpoles `4·½` = `7/2` |
| `Γ⁽²⁾ = 1 − Σ` | `+1/2` | `−`(double scoop `1/4` + sunset `1/6`) = `−5/12` |
| `Γ⁽⁴⁾` | `1` | `−3/2` (bubbles only) |

Three independent routes give these numbers: the program's enumeration of Wick pairings, classified by graph algorithms; the exact series of `zero_dim_series`, with logarithm, division and the Legendre relations done in rational arithmetic; and quadrature by `zero_dim_w` at eight couplings between 0.002 and 0.016, followed by a least-squares fit of a degree-5 polynomial.

**Example 3.16** (Three routes to the same coefficients).

@@3.17@@

The first two columns agree fraction for fraction, and the fits agree with them to better than `10⁻⁴`: perturbation theory checked by its own rules, by the integral it approximates, and by numbers that know nothing about either. A fit has a limited depth of field: on a window ten times wider the neglected powers, whose coefficients grow like `n!`, would contaminate even the low coefficients.

#### Exercises

**Exercise 3.15.** Derive `Γ⁗ = −W⁗/W″⁴ + 3W‴²/W″⁵`.

<details><summary>Answer</summary>

Differentiate `Γ‴ = −W‴W″^{−3}` with respect to `J` and divide by `φ′(J) = W″`: `Γ⁗ = [−W⁗W″^{−3} + 3W‴²W″^{−4}]/W″`.

</details>

**Exercise 3.16.** Solve `S′(x) = J` to order `λ²` and show that `W_tree = J²/2 − λJ⁴/24 + λ²J⁶/72 + …`. Which number of Example 3.15 does the last term reproduce?

<details><summary>Answer</summary>

`x = J − λJ³/6 + λ²J⁵/12`, and `dW_tree/dJ = x_c` integrates to the stated series. `6!/72 = 10`: the `10λ²` of the six-point function, two crosses joined by a line.

</details>

**Exercise 3.17.** Extend the table to `λ³` for `W(0)`, and check against the quadrature fit.

<details><summary>Answer</summary>

The exact series gives `−11/96 = −0.114583`; the fit gives `−0.1146`. The four connected three-vertex vacuum diagrams have `1/S = 1/48` (a triangle with doubled edges), `1/48` (a triangle with a self-loop at each corner), `1/32` (self-loop, double line, double line, self-loop) and `1/24` (two vertices joined by three lines whose remaining legs meet at a third vertex with a self-loop), summing to `11/96`, with the sign `(−1)³`.

</details>
