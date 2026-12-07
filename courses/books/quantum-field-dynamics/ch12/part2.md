
## 12.2 Two-Dimensional Compact U(1): an Exact Solution

Before trusting a Monte Carlo program we want a theory we can solve exactly, as the 4×4 Ising model served the computational-physics book. Two-dimensional compact U(1) is one: its plaquettes are independent random variables, and everything follows from a Bessel-function ratio.

### 12.2.1 Axial Gauge and Independent Plaquettes

Every site carries a gauge transformation that changes links but nothing measurable. In two dimensions removing that redundancy leaves one variable per plaquette.

#### Fixing a Maximal Tree

On the lattice gauge fixing is optional: the group is compact, its normalized Haar measure gives each gauge orbit the volume 1, and gauge-invariant averages are the same with or without fixing, unlike the continuum of [§9.2](09-gauge-theories.md#92-quantizing-gauge-fields-faddeevpopov) where Faddeev and Popov had to divide out an infinite orbit volume. When it helps, it can be done completely, with no Gribov copies ([§9.4.2](09-gauge-theories.md#942-gribov-copies-in-gauge-theories)).

Take a **maximal tree**, a set of links that connects every site and contains no loop. Starting from a root site, choose each site's `Ω` to set the tree link leading to it to 1: a tree on `n` sites has `n − 1` links and uses up the `n − 1` non-trivial gauge transformations. On an open `L×L` block of plaquettes, the comb "all 2-links plus the 1-links of the bottom row" is **axial gauge**; the remaining 1-links are one per plaquette.

Ordered row by row from the bottom, each plaquette contains its top remaining link with coefficient `−1` plus links already accounted for, so the map from links to plaquette angles is triangular with Jacobian ±1. The Haar measure becomes `Π_p dθ_p/2π`, the action is a sum of independent terms, and each plaquette angle is an independent random variable with density

    P(θ_p) = e^{β cos θ_p} / (2π I₀(β)),    I₀(β) = (1/2π) ∫_{−π}^{π} e^{β cos θ} dθ.

**Example 12.7** (counting variables in axial gauge). Counts for open lattices and tori, and the Jacobian on the open 4×4 block from its incidence matrix:

{{12.7}}

On a torus there are two more variables than independent plaquettes: the plaquette angles obey one constraint (their product is 1, each link appearing twice with opposite orientations), and two **holonomies**, the Polyakov loops around the torus, are invisible to the action and integrate to a constant. [§12.2.2](#1222-wilson-loops-and-the-character-expansion) handles the constraint.

#### The Plaquette Expectation Value

With independent plaquettes `Z = I₀(β)^V` up to factors of `2π`, and the average plaquette is the logarithmic derivative

    ⟨cos θ_p⟩ = (1/V) ∂ ln Z/∂β = I₀′(β)/I₀(β) = I₁(β)/I₀(β),

using `I₀′ = I₁` (differentiate `(1/2π)∫e^{β cos θ}dθ` under the integral). The ratio rises from 0 at `β = 0`, uniform angles, to 1 at `β = ∞`; `qfd.u1_plaquette_exact(beta)` computes it with the scaled Bessel functions `scipy.special.ive`. Each plaquette is a pendulum whose average height is `⟨cos θ_p⟩`: at small `β` it spins freely, at large `β` it oscillates near the bottom, and unlike a harmonic oscillator it knows that its angle is periodic.

**Example 12.8** (the plaquette from Bessel functions). The module's ratio against the ratio of the two `θ` integrals by quadrature:

{{12.8}}

The values 0.446390, 0.697775 and 0.863523 are the targets of the Monte Carlo of [§12.3](#123-monte-carlo-and-honest-error-bars).

#### Strong and Weak Coupling

The exact result interpolates between two expansions. At **strong coupling**, small `β`, `I₀ = 1 + β²/4 + …` and `I₁ = β/2 + β³/16 + …`, so

    ⟨cos θ_p⟩ = β/2 − β³/16 + β⁵/96 − …    (strong coupling).

Each power of `β` is a plaquette "tile"; in four dimensions tiles build the area law of Wilson loops, Wilson's original argument for confinement. At **weak coupling** the asymptotic series `I_ν(β) ≈ e^β/√(2πβ)[1 − (4ν² − 1)/(8β) + …]` gives

    1 − ⟨cos θ_p⟩ = 1/(2β) + 1/(8β²) + 1/(8β³) + …    (weak coupling).

The leading term is the Gaussian value: near `θ = 0` the weight is `e^{−βθ²/2}`, of variance `1/β`, so `1 − ⟨cos θ⟩ ≈ ⟨θ²⟩/2 = 1/(2β)`, the free photon; the corrections come from the compact, non-Gaussian weight.

**Example 12.9** (strong and weak coupling). The truncated series against the exact ratio:

{{12.9}}

The strong series is good to `10⁻⁷` at `β = 0.1`, with remainder `β⁵/96`; the weak one to `4×10⁻⁶` at `β = 32`, with remainder `−1/(8β³)`. Around `β = 2` neither is good to 2%. That crossover is where a non-perturbative method is needed, and in four-dimensional gauge theories it is where the interesting physics lives. Two-dimensional U(1) is smooth throughout; four-dimensional compact U(1) has a phase transition between a confining and a Coulomb phase.

#### Exercises

**Exercise 12.5.** Expand `I₁(β)/I₀(β)` at small `β` to order `β³` and evaluate the result at `β = 0.01`.

<details><summary>Answer</summary>

`I₁/I₀ = (β/2)(1 + β²/8)/(1 + β²/4) + … = (β/2)(1 + β²/8 − β²/4) = β/2 − β³/16`. At `β = 0.01` this is `0.005 − 6.25×10⁻⁸ = 0.0049999375`, and the program finds `I₁/I₀ = 0.0049999375` to ten digits.

</details>

**Exercise 12.6.** Expand `1 − ⟨cos θ_p⟩` at large `β` to order `1/β²`, and relate the leading term to the free-field (Gaussian) value. Show also that `⟨θ_p²⟩ = 1/β + 1/(2β²) + …`, and reconcile the two.

<details><summary>Answer</summary>

With the asymptotic series, `I₀ ∝ 1 + 1/(8β) + 9/(128β²)` and `I₁ ∝ 1 − 3/(8β) − 15/(128β²)`, so `I₁/I₀ = 1 − 1/(2β) − 1/(8β²) + O(β⁻³)`. The leading `1/(2β)` is `⟨θ²⟩/2` for a Gaussian of variance `1/β`, the equipartition value of one plaquette mode. Treating `βθ⁴/24` to first order, `⟨θ²⟩ = 1/β + (β/24)(⟨θ⁶⟩ − ⟨θ²⟩⟨θ⁴⟩)₀ = 1/β + (β/24)(15 − 3)/β³ = 1/β + 1/(2β²)`. Then `1 − ⟨cos θ⟩ = ⟨θ²⟩/2 − ⟨θ⁴⟩/24 = 1/(2β) + 1/(4β²) − 3/(24β²) = 1/(2β) + 1/(8β²)`. At `β = 100` the program finds `1 − ⟨cos θ_p⟩ = 5.01262699×10⁻³` against `5.01250000×10⁻³`.

</details>

**Exercise 12.7.** A Wilson loop of charge `q` carries `U^q` on its links. Show that its string tension is `σ_q a² = −ln(I_q(β)/I₀(β))`, evaluate the ratio `σ₂/σ₁` at `β = 2` and `β = 64`, and explain the large-`β` limit.

<details><summary>Answer</summary>

Each enclosed plaquette contributes `⟨e^{iqθ_p}⟩ = ⟨cos qθ_p⟩ = I_q/I₀`, since `(1/2π)∫cos(qθ)e^{β cos θ}dθ = I_q(β)`. At `β = 2`: `σ₁a² = 0.359859`, `σ₂a² = 1.196582`, ratio 3.3251; at `β = 64` the ratio is 3.9997. In the continuum the energy density between charges `±qg` is `(qg)²/2`, so `σ_q ∝ q²`, and the ratio tends to 4: Casimir scaling in its simplest form. At strong coupling the ratio is not 4, because a lattice string of charge 2 is not twice as "thick" as one of charge 1.

</details>

### 12.2.2 Wilson Loops and the Character Expansion

Confinement is a statement about large loops, finite volume one about the whole torus; both have exact answers here.

#### The Area Law and Confinement

A **Wilson loop** `W(C) = Π_{ℓ∈C}U_ℓ` is the product of links around a closed curve. For an `R×T` rectangle it is the amplitude for a static charge pair at distance `R` held for Euclidean time `T`: `⟨W⟩ ∝ e^{−V(R)T}`, with `V(R)` the **static potential**. On an open two-dimensional lattice the loop is the product of the enclosed plaquettes (interior links cancel, a lattice Stokes theorem), which are independent with `⟨e^{iθ_p}⟩ = ⟨cos θ_p⟩`, so

    ⟨W(R×T)⟩ = (I₁(β)/I₀(β))^{RT},    σa² = −ln(I₁(β)/I₀(β)).

`−ln⟨W⟩` is proportional to the *area*: the **area law**, a linear potential `V(R) = σR`, confinement at every `β`. A theory whose potential saturates gives instead a **perimeter law**, `−ln⟨W⟩ ∝ R + T`. `qfd.u1_string_tension(beta)` returns `σa²`.

In two dimensions confinement is no surprise: field lines on a line cannot spread, so the energy between `±g` grows linearly ([§12.4.1](#1241-approaching-the-continuum)). What carries over to four dimensions is the strong-coupling argument: a large loop's leading contribution tiles the surface it bounds, one factor proportional to `β` per tile, again an area law.

**Example 12.10** (the area law). String tension and loops at three couplings, and the static potential at `β = 2` from loops of time extent 6:

{{12.10}}

The potential rises by exactly `σa² = 0.359859` per spacing, perfectly linear. At `β = 1` the 3×3 loop is already below `10⁻³`; such exponentially small signals are the main difficulty of string-tension measurements in four dimensions, where no exact answer exists.

#### The Character Expansion on a Torus

On a torus the plaquette angles must add up to a multiple of `2π`. The constraint is handled by the **character expansion**, the Fourier series of one plaquette's weight,

    e^{β cos θ} = Σ_{n=−∞}^{∞} I_n(β) e^{inθ},

the generating function of the Bessel functions. The `e^{inθ}` are the characters of the representations of U(1): the expansion decomposes each plaquette's weight into representations, like a chord into notes. Integrating each link, which appears in two plaquettes with opposite orientations, forces their `n` to be equal, so on a connected lattice all `n_p` share one `n`:

    Z = Σ_n I_n(β)^V,    ⟨cos θ_p⟩ = Σ_n I_n(β)^{V−1} I_n′(β) / Σ_n I_n(β)^V,

with `I_n′ = ½(I_{n−1} + I_{n+1})`. The `n = 0` term is `I₁/I₀`; the `n = ±1` terms are suppressed by `(I₁/I₀)^V = e^{−σa²V}`, the weight of a unit of electric flux wrapped around the torus for its whole time extent. `qfd.u1_plaquette_exact(beta, volume=V)` sums `n` from −40 to 40.

**Example 12.11** (finite volume and the character expansion). The plaquette at `β = 2` on tori of `V` plaquettes. For `V = 2` the constraint forces `θ₂ = −θ₁`, giving `I₁(2β)/I₀(2β)`; for `V = 3` the program integrates numerically with `θ₃ = −θ₁ − θ₂`:

{{12.11}}

On tiny tori the constraint matters: with `V = 2` the locked plaquettes feel twice the coupling. On the 8×8 torus the correction is `5×10⁻¹¹` at `β = 2` and `7×10⁻⁶` at `β = 4` (0.863530 against 0.863523), far below the statistical errors we will reach.

#### Exercises

**Exercise 12.8.** Compute the 2×2 Wilson loop at `β = 2` and read off `σa²`.

<details><summary>Answer</summary>

`⟨W(2×2)⟩ = (I₁/I₀)⁴ = 0.697775⁴ = 0.237061`, and `σa² = −ln⟨W⟩/4 = 0.359859`. The program checks the loop against the fourth power of the ratio of `θ` integrals.

</details>

**Exercise 12.9.** Show from the character expansion that the `V = 2` torus gives `⟨cos θ_p⟩ = I₁(2β)/I₀(2β)`, and deduce the identity `Σ_n I_n(β)² = I₀(2β)`.

<details><summary>Answer</summary>

Normalize `Z = ∫Π_p (dθ_p/2π) 2π δ_{2π}(Σ_p θ_p) e^{β Σ_p cos θ_p}`, with `2π δ_{2π}(x) = Σ_n e^{inx}` the periodic delta function. Doing the `n` sum last gives `Σ_n Π_p I_n(β) = Σ_n I_n(β)^V`, the character expansion. Doing the delta function first for `V = 2` sets `θ₂ = −θ₁` and leaves `∫dθ/2π e^{2β cos θ} = I₀(2β)`; differentiating, `⟨cos θ_p⟩ = ½ ∂_β ln Z = I₁(2β)/I₀(2β)`. Equating the two gives Neumann's addition formula `Σ_n I_n(β)² = I₀(2β)`.

</details>
