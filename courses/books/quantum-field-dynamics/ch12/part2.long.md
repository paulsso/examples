
## 12.2 Two-Dimensional Compact U(1): an Exact Solution

Before trusting a Monte Carlo program we want a theory we can solve exactly, as the 4×4 Ising model served the computational-physics book. Two-dimensional compact U(1) with the Wilson action is such a theory: its plaquettes turn out to be independent random variables, and everything follows from one Bessel-function ratio.

### 12.2.1 Axial Gauge and Independent Plaquettes

A lattice gauge theory has more variables than physical degrees of freedom: every site carries a gauge transformation that changes the links but nothing measurable. In two dimensions removing that redundancy leaves exactly one variable per plaquette.

#### Fixing a Maximal Tree

On the lattice, gauge fixing is optional. The group is compact and its Haar measure is normalized, so integrating over a gauge orbit gives a factor 1, and the expectation value of a gauge-invariant observable is the same with or without fixing. This is unlike the continuum path integral of Chapter 9, where the orbit volume is infinite and Faddeev and Popov had to divide it out. But fixing a gauge can make a calculation easier, and on a lattice it can be done completely, with no Gribov copies.

The construction uses a **maximal tree**, a set of links that connects every site and contains no closed loop. Pick a root site and set its `Ω` to 1. Every other site is reached from the root along a unique path in the tree, and choosing the `Ω` at each new site to cancel the link that leads to it sets every tree link to the identity, one site at a time. A tree on `n` sites has `n − 1` links, and it uses up exactly the `n − 1` non-trivial gauge transformations (a global `Ω` leaves every link alone). On an open `L×L` block of plaquettes the comb-shaped tree "all links in the 2-direction, plus the 1-links of the bottom row" is **axial gauge**. The remaining links are the 1-links above the bottom row, one for every plaquette.

The change of variables from the remaining links to the plaquette angles is triangular. Order the plaquettes row by row from the bottom: the plaquette in row `y` contains the remaining link on its top edge with coefficient `−1`, plus links already fixed or already expressed by lower rows. So the Jacobian is ±1, the Haar measure of the links becomes the flat measure `Π_p dθ_p/2π`, and the action `β Σ_p (1 − cos θ_p)` is a sum of independent terms. The plaquettes of two-dimensional U(1) on an open lattice are **independent random variables**, each with the density

    P(θ_p) = e^{β cos θ_p} / (2π I₀(β)),    I₀(β) = (1/2π) ∫_{−π}^{π} e^{β cos θ} dθ.

A dictionary helps here. Translating a sentence word by word changes nothing about what it says, but choosing a good dictionary can turn a tangled sentence into a list of independent statements. The gauge-fixed plaquette angles are such a list.

**Example 12.7** (counting variables in axial gauge). The program counts sites, links, tree links and plaquettes for open lattices and tori, and computes the Jacobian of the map from the remaining links to the plaquette angles on the open 4×4 block by building its 16×16 incidence matrix:

{{12.7}}

On an open lattice the remaining links match the plaquettes one for one, with unit Jacobian. On a torus there are two more variables than independent plaquettes: the plaquette angles obey one constraint (the product of all plaquettes is 1, since every link appears twice with opposite orientations), and two **holonomies**, the Polyakov loops around the two cycles of the torus, are gauge invariant but invisible to any plaquette. They do not enter the Wilson action, so they integrate out to a constant factor, and the constraint is what makes the torus differ from the open lattice. Section 12.2.2 deals with it.

#### The Plaquette Expectation Value

With independent plaquettes the partition function is a product, `Z = I₀(β)^V` (up to factors of `2π`), and every plaquette average is a one-dimensional integral. The average plaquette is the logarithmic derivative,

    ⟨cos θ_p⟩ = (1/V) ∂ ln Z/∂β = I₀′(β)/I₀(β) = I₁(β)/I₀(β),

using `I₀′ = I₁`, which follows from differentiating `(1/2π)∫e^{β cos θ}dθ` under the integral sign: `I₁(β) = (1/2π)∫cos θ e^{β cos θ}dθ`. The ratio `I₁/I₀` rises from 0 at `β = 0`, where the plaquette angle is uniformly distributed, to 1 at `β = ∞`, where every plaquette is the identity. This is `qfd.u1_plaquette_exact(beta)`, computed with the exponentially scaled Bessel functions `scipy.special.ive` so that large `β` does not overflow.

The result is the lattice version of the equipartition theorem with a twist. Each plaquette is a pendulum: `θ_p` is its angle, `−β cos θ_p` its potential energy in units of the temperature, and `⟨cos θ_p⟩` its average height. At high temperature (small `β`) the pendulum spins freely around the circle; at low temperature it oscillates near the bottom. Unlike a harmonic oscillator, the pendulum knows that `θ_p` is an angle, which is compactness again.

**Example 12.8** (the plaquette from Bessel functions). The program compares the module's Bessel ratio with the ratio of the two `θ` integrals done by adaptive quadrature:

{{12.8}}

The two agree to rounding. These three values, 0.446390, 0.697775 and 0.863523, are the targets of the Monte Carlo of Section 12.3.

#### Strong and Weak Coupling

The exact result interpolates between two expansions that a lattice theorist uses constantly. At **strong coupling**, small `β`, expand the exponential: `I₀(β) = 1 + β²/4 + …` and `I₁(β) = β/2 + β³/16 + …`, so

    ⟨cos θ_p⟩ = β/2 − β³/16 + β⁵/96 − …    (strong coupling).

Each power of `β` is a plaquette "tile" in the expansion of `e^{β cos θ_p}`; in four dimensions the same expansion in tiles builds the area law of Wilson loops, Wilson's original argument for confinement. At **weak coupling**, large `β`, the weight `e^{β cos θ}` is sharply peaked at `θ = 0`, and the asymptotic series of the Bessel functions, `I_ν(β) ≈ e^β/√(2πβ) [1 − (4ν² − 1)/(8β) + …]`, gives

    1 − ⟨cos θ_p⟩ = 1/(2β) + 1/(8β²) + 1/(8β³) + …    (weak coupling).

The leading term is the Gaussian value: near `θ = 0`, `e^{β cos θ} ≈ e^{β} e^{−βθ²/2}`, a Gaussian of variance `1/β`, so `1 − ⟨cos θ⟩ ≈ ⟨θ²⟩/2 = 1/(2β)`. This is the perturbative regime, the lattice version of the free photon, and the corrections are the effects of the compact, non-Gaussian weight: the first is the interaction `βθ⁴/24` of the expansion of `cos θ`, treated to first order.

**Example 12.9** (strong and weak coupling). The two truncated series against the exact ratio:

{{12.9}}

At `β = 0.1` the strong-coupling series is good to `10⁻⁷`, and the remainder is the next term `β⁵/96`; at `β = 32` the weak-coupling series is good to `4×10⁻⁶`, and the remainder is `−1/(8β³)`. In between, around `β = 2`, neither series is good to 2%: the strong-coupling one is off by 0.2, the weak-coupling one by 0.02. A non-perturbative method is needed exactly there, and in four-dimensional gauge theories this crossover region is where the interesting physics lives. In two-dimensional U(1) the function is smooth all the way, with no phase transition between the regimes; in four-dimensional compact U(1) there is one, a transition between a confining and a Coulomb phase.

#### Exercises

**Exercise 12.7.** Expand `I₁(β)/I₀(β)` at small `β` to order `β³` and evaluate the result at `β = 0.01`.

<details><summary>Answer</summary>

`I₁/I₀ = (β/2)(1 + β²/8)/(1 + β²/4) + … = (β/2)(1 + β²/8 − β²/4) = β/2 − β³/16`. At `β = 0.01` this is `0.005 − 6.25×10⁻⁸ = 0.0049999375`, and the program finds `I₁/I₀ = 0.0049999375` to ten digits.

</details>

**Exercise 12.8.** Expand `1 − ⟨cos θ_p⟩` at large `β` to order `1/β²`, and relate the leading term to the free-field (Gaussian) value. Show also that `⟨θ_p²⟩ = 1/β + 1/(2β²) + …`, and reconcile the two.

<details><summary>Answer</summary>

With the asymptotic series, `I₀ ∝ 1 + 1/(8β) + 9/(128β²)` and `I₁ ∝ 1 − 3/(8β) − 15/(128β²)`, so `I₁/I₀ = 1 − 1/(2β) − 1/(8β²) + O(β⁻³)`. The leading `1/(2β)` is `⟨θ²⟩/2` for a Gaussian of variance `1/β`, the equipartition value of one plaquette mode. Treating `βθ⁴/24` to first order, `⟨θ²⟩ = 1/β + (β/24)(⟨θ⁶⟩ − ⟨θ²⟩⟨θ⁴⟩)₀ = 1/β + (β/24)(15 − 3)/β³ = 1/β + 1/(2β²)`. Then `1 − ⟨cos θ⟩ = ⟨θ²⟩/2 − ⟨θ⁴⟩/24 = 1/(2β) + 1/(4β²) − 3/(24β²) = 1/(2β) + 1/(8β²)`. At `β = 100` the program finds `1 − ⟨cos θ_p⟩ = 5.01262699×10⁻³` against `5.01250000×10⁻³`.

</details>

**Exercise 12.9.** A Wilson loop of charge `q` carries `U^q` on its links. Show that its string tension is `σ_q a² = −ln(I_q(β)/I₀(β))`, evaluate the ratio `σ₂/σ₁` at `β = 2` and `β = 64`, and explain the large-`β` limit.

<details><summary>Answer</summary>

Each enclosed plaquette contributes `⟨e^{iqθ_p}⟩ = ⟨cos qθ_p⟩ = I_q/I₀`, since `(1/2π)∫cos(qθ)e^{β cos θ}dθ = I_q(β)`. At `β = 2`: `σ₁a² = 0.359859`, `σ₂a² = 1.196582`, ratio 3.3251; at `β = 64` the ratio is 3.9997. In the continuum the energy density between charges `±qg` is `(qg)²/2`, so `σ_q ∝ q²`, and the ratio tends to 4: Casimir scaling in its simplest form. At strong coupling the ratio is not 4, because a lattice string of charge 2 is not twice as "thick" as one of charge 1.

</details>

### 12.2.2 Wilson Loops and the Character Expansion

The plaquette is a local observable. Confinement is a statement about large loops, and finite volume is a statement about the whole torus; both have exact answers here.

#### The Area Law and Confinement

A **Wilson loop** `W(C) = Π_{ℓ∈C} U_ℓ` is the product of the links around a closed lattice curve `C`, a gauge-invariant phase. Physically, `⟨W⟩` for an `R×T` rectangle is the amplitude for a static charge and anticharge created at distance `R`, held for Euclidean time `T`, and annihilated: for large `T`, `⟨W(R×T)⟩ ∝ e^{−V(R)T}`, where `V(R)` is the energy of the pair, the **static potential**. It is the lattice's way of asking how hard it is to pull two charges apart.

In two dimensions, on an open lattice, the loop is the product of the plaquettes it encloses (a lattice Stokes theorem: the interior links appear twice, with opposite orientations, and cancel). In axial gauge those plaquettes are independent, and `⟨e^{iθ_p}⟩ = ⟨cos θ_p⟩` because `⟨sin θ_p⟩ = 0` by symmetry. So

    ⟨W(R×T)⟩ = (I₁(β)/I₀(β))^{RT},    σa² = −ln(I₁(β)/I₀(β)).

The logarithm of the loop is proportional to its *area*, `−ln⟨W⟩ = σ A`: the **area law**. The potential is linear, `V(R) = σR`, and the charges are confined at every `β`, with string tension `σ`. The contrast is a **perimeter law**, `−ln⟨W⟩ ∝ 2(R + T)`, which is what a theory with a potential that saturates at large distance gives. `qfd.u1_string_tension(beta)` returns `σa²`.

In two dimensions confinement is no surprise: the electric field of a point charge on a line does not spread out, so the field between `+g` and `−g` is constant, and the energy grows linearly with separation (Section 12.4.1 makes this precise). What carries over to four dimensions is the strong-coupling argument: there, the leading strong-coupling contribution to a large loop comes from tiling the flat surface it bounds with plaquettes, one factor proportional to `β` per tile, which is again an area law. Wilson's 1974 paper was built on that observation.

**Example 12.10** (the area law). The string tension and a few Wilson loops at three couplings, and the static potential at `β = 2` from loops of time extent 6:

{{12.10}}

The 2×2 loop at `β = 2` is `0.697775⁴ = 0.237061`. The potential rises by exactly `σa² = 0.359859` per lattice spacing: perfectly linear, with no Coulomb term and no constant. At `β = 1` the 3×3 loop is already below `10⁻³`. Large loops are exponentially small signals, and measuring them against statistical noise is the main difficulty of string-tension measurements in four-dimensional simulations, where no exact answer is available.

#### The Character Expansion on a Torus

On a torus the plaquettes are not quite independent: their angles must add up to a multiple of `2π`. The cleanest way to handle the constraint is the **character expansion**, the Fourier series of the Boltzmann weight of one plaquette,

    e^{β cos θ} = Σ_{n=−∞}^{∞} I_n(β) e^{inθ},

which is the generating function of the modified Bessel functions (`I_{−n} = I_n`). The functions `e^{inθ}` are the characters of the irreducible representations of U(1), so the expansion decomposes the weight of each plaquette into representations, like decomposing a chord into notes.

Insert the expansion for every plaquette and integrate over the links. Each link appears in exactly two plaquettes, with opposite orientations, so it carries `e^{i(n_p − n_{p′})θ_ℓ}`, and `∫dθ_ℓ/2π` sets `n_p = n_{p′}`. On a connected lattice every plaquette is linked to every other, so all `n_p` are equal to a common `n`, and

    Z = Σ_n I_n(β)^V,    ⟨cos θ_p⟩ = Σ_n I_n(β)^{V−1} I_n′(β) / Σ_n I_n(β)^V,

with `I_n′ = ½(I_{n−1} + I_{n+1})`. The `n = 0` term is the infinite-volume answer `I₁/I₀`; the terms `n = ±1` are suppressed by `(I₁/I₀)^V = e^{−σa²V}`. That factor has a physical reading: it is the Wilson loop of the whole torus, a unit of electric flux wrapped around one cycle for the whole extent of the other, a "string" of length `L` living for time `L`. Finite-volume effects are exponentially small in the area, and in two-dimensional U(1) the module evaluates them exactly with `qfd.u1_plaquette_exact(beta, volume=V)`, summing `n` from −40 to 40.

**Example 12.11** (finite volume and the character expansion). The plaquette at `β = 2` for tori of `V` plaquettes, with two independent checks. For `V = 2` the constraint forces `θ₂ = −θ₁`, so `⟨cos θ₁⟩ = ∫cos θ e^{2β cos θ}/∫e^{2β cos θ} = I₁(2β)/I₀(2β)`; for `V = 3` the program integrates over `θ₁` and `θ₂` with `θ₃ = −θ₁ − θ₂` numerically:

{{12.11}}

On tiny tori the constraint matters a great deal: with `V = 2` the plaquette at `β = 2` behaves like an infinite-volume plaquette at `β = 4`, because the two plaquettes are locked together and each feels twice the coupling. At `V = 64`, the 8×8 torus of the simulations, the correction is `5×10⁻¹¹`, far below any statistical error we will reach. At `β = 4` it is `7×10⁻⁶` (0.863530 against 0.863523), because `I₁/I₀` is closer to 1 and the wrapped string is cheaper.

#### Exercises

**Exercise 12.10.** Compute the 2×2 Wilson loop at `β = 2` and read off `σa²`.

<details><summary>Answer</summary>

`⟨W(2×2)⟩ = (I₁/I₀)⁴ = 0.697775⁴ = 0.237061`, and `σa² = −ln⟨W⟩/4 = 0.359859`. The program checks the loop against the fourth power of the ratio of `θ` integrals.

</details>

**Exercise 12.11.** Show from the character expansion that the `V = 2` torus gives `⟨cos θ_p⟩ = I₁(2β)/I₀(2β)`, and deduce the identity `Σ_n I_n(β)² = I₀(2β)`.

<details><summary>Answer</summary>

Normalize `Z = ∫Π_p (dθ_p/2π) 2π δ_{2π}(Σ_p θ_p) e^{β Σ_p cos θ_p}`, with `2π δ_{2π}(x) = Σ_n e^{inx}` the periodic delta function. Doing the `n` sum last gives `Σ_n Π_p I_n(β) = Σ_n I_n(β)^V`, the character expansion. Doing the delta function first for `V = 2` sets `θ₂ = −θ₁` and leaves `∫dθ/2π e^{2β cos θ} = I₀(2β)`; differentiating, `⟨cos θ_p⟩ = ½ ∂_β ln Z = I₁(2β)/I₀(2β)`. Equating the two gives Neumann's addition formula `Σ_n I_n(β)² = I₀(2β)`.

</details>

**Exercise 12.12.** A Wilson loop in a theory with a Coulomb potential `V(R) = −e²/(4πR)` in four dimensions behaves for large loops as `⟨W⟩ ≈ e^{−c(R + T)}`. Explain why, and why a perimeter law means "not confined".

<details><summary>Answer</summary>

`⟨W⟩ ∝ e^{−V(R)T}` with `V(R) = V₀ − e²/(4πR)`, where the constant `V₀ ∝ 1/a` is the self-energy of the two lattice charges. For large `R` the potential tends to `V₀`, so `−ln⟨W⟩ ≈ V₀T`, plus a similar contribution from the short sides: a cost proportional to the perimeter, the self-energy of the charges' world lines. Separating the charges further costs nothing more, so they are free. An area law, `−ln⟨W⟩ ∝ RT`, means `V(R) ∝ R`: the energy grows without bound and the charges cannot be separated.

</details>
</content>
</invoke>
