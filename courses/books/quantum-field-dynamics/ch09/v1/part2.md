
## 9.2 Quantizing Gauge Fields: Faddeev–Popov

The path integral of [Chapter 1](01-path-integrals.md) sums over every field configuration. For a gauge field that sum counts each physical configuration infinitely often, once for every gauge transformation of it. This sub chapter shows why that is fatal for perturbation theory, how Faddeev and Popov (1967) removed the overcounting, and why the price is a new field with the wrong statistics. Every step is first carried out in two variables, where the integrals can be done exactly.

### 9.2.1 The Problem of Gauge Orbits

A *gauge orbit* is the set of all configurations reachable from one configuration `A` by gauge transformations, `{A^α}` for all `α`. All points of an orbit describe the same physics. The action is constant along each orbit, and the path integral integrates along it anyway.

#### Zero Modes and the Missing Propagator

Perturbation theory needs a propagator, and the propagator is the inverse of the operator in the quadratic part of the action. For Yang–Mills theory the quadratic part is `N² − 1` copies of the Maxwell Lagrangian, and §8.3.3 of the quantum field theory book showed that its momentum-space operator, `−k²g^{μν} + k^μk^ν`, annihilates `k_ν` and has no inverse. The null vector `A_ν ∝ k_ν` is a pure gauge, `A_ν = ∂_να`, the direction in field space along the gauge orbit through `A = 0`. The action does not change in that direction, so there is no restoring force, and a Gaussian integral along a flat direction diverges.

The same thing happens in two variables. Take the Euclidean "action" `S = (a/2)(x₁ − x₂)²`. It is invariant under the "gauge transformation" `x → x + α(1, 1)`, which shifts both coordinates together, so the orbits are the lines `x₁ − x₂ = const`. The Hessian `a[[1, −1], [−1, 1]]` has a zero eigenvalue along `(1, 1)`, and `∫d²x e^{−S}` diverges, because it integrates `e^{−S}` along each infinite line on which `S` is constant. The cure in QED, adding a gauge-fixing term `−(1/2ξ)(∂·A)²`, has an analogue here: add `x₂²/(2ξ)`, which penalizes motion along the orbit.

**Example 9.11** (A zero mode in a gauge-invariant Gaussian). With `a = 2` the program diagonalizes the Hessian with and without the gauge-fixing term:

<<OUT 9.11>>

Without gauge fixing the eigenvalues are 0 and `2a = 4`, and the zero mode is the gauge direction. With the extra term both eigenvalues are positive and the determinant is `a/ξ`, so the "propagator", the inverse Hessian, exists. A smaller `ξ` pins `x₂` more tightly. This is the whole problem of quantizing a gauge field, in a 2 × 2 matrix.

#### The Volume of a Gauge Orbit

Adding a term by hand works, but it hides the logic. A cleaner view: the divergence is a harmless overall factor, the length of the orbit, and the job is to divide it out. In the toy model, cut the plane down to a box `|x₁|, |x₂| ≤ L/2`. With `y = x₁ − x₂`, the line of fixed `y` has length `L − |y|` inside the box, so

    Z_box(L) = ∫_{−L}^{L} (L − |y|) e^{−ay²/2} dy = L√(2π/a) erf(L√(a/2)) − (2/a)(1 − e^{−aL²/2}).

For large `L` the integral grows like `L√(2π/a) − 2/a`: proportional to the length of the orbits, with an edge correction from the corners of the box. Divided by `L`, it tends to `√(2π/a)`, the integral over the single direction *across* the orbits. That finite number is what a physicist wants. An analogy: to count the people in a hall of mirrors, one must not count every reflection, and the number of reflections, like the orbit length, depends only on the mirrors, not on the people.

**Example 9.12** (The integral grows like the orbit length). The program integrates over the box by two-dimensional quadrature and compares with the closed form:

<<OUT 9.12>>

Doubling `L` doubles `Z_box`, up to the constant edge term, and `Z_box/L` follows `√(2π/a) − 2/(aL)` to every printed digit, approaching `√π = 1.77245385` for `a = 2`. In field theory the orbit is the set of all gauge functions `α(x)`, the "length" is `∫Dα = Π_x ∫dα(x)`, one infinite factor for each point of spacetime, and the same division is needed.

#### A Compact Gauge Orbit

When the gauge group is compact, its orbits have finite volume and the integral converges. The model of THEORY.md, the module's `gauge_orbit_model_action`, takes `x ∈ ℝ²` and

    S = (|x|² − 1)²,

which is invariant under rotations, the "gauge group" SO(2). The orbits are circles of radius `r`, each with length `2πr`. In polar coordinates the angular integral is the orbit volume `2π`, and the radial integral, with `u = r²`,

    Z = 2π∫₀^∞ r e^{−(r²−1)²} dr = π∫₀^∞ e^{−(u−1)²} du = π∫_{−1}^∞ e^{−v²} dv = (π^{3/2}/2)(1 + erf 1).

The structure is `Z = (volume of the group) × (integral over the space of orbits)`, the space of orbits being the half-line `r ≥ 0`. This model serves Sub chapter 9.4 too, because its orbits are closed: a straight gauge-fixing line crosses each circle twice, and so the Gribov problem is built in.

**Example 9.13** (A compact gauge orbit: the SO(2) model). The program evaluates `Z` three ways: by the module's two-dimensional quadrature `gauge_orbit_partition_function`, by the one-dimensional radial integral, and from the closed form:

<<OUT 9.13>>

All three agree to eight digits. Dividing by the group volume `2π` leaves `0.81652553`, the integral over the orbit space with measure `r dr`. A gauge-fixed calculation must reproduce this number, or `Z` itself if the group volume is kept.

#### Exercises

**Exercise 9.10.** For `S = (a/2)(x₁ − x₂)² + x₂²/(2ξ)`, find the Hessian's determinant and its eigenvalues, and show that the lower eigenvalue tends to 0 as `ξ → ∞`.

<details><summary>Answer</summary>

The Hessian is `[[a, −a], [−a, a + 1/ξ]]`, with determinant `a(a + 1/ξ) − a² = a/ξ` and trace `2a + 1/ξ`. The eigenvalues are `λ± = ½(2a + 1/ξ) ± ½√(4a² + 1/ξ²)`. For `ξ → ∞`, `λ₋ ≈ 1/(2ξ) → 0`, the zero mode of the ungauged theory; `λ₊ → 2a`. For `a = 2`, `ξ = 1`: `λ = 0.438447` and `4.561553`, as in Example 9.11.

</details>

**Exercise 9.11.** Predict `Z_box/L` for `L = 100` and `a = 2`, and explain the sign of the correction.

<details><summary>Answer</summary>

`√π − 2/(2·100) = 1.772454 − 0.01 = 1.762454`. The correction is negative because orbits near the corners of the box are cut short: an orbit at distance `y` across has only length `L − |y|` inside.

</details>

**Exercise 9.12.** In the SO(2) model, the orbit through `x = 0` is a single point rather than a circle. Why does this not affect `Z`? Does an analogous degenerate orbit exist for gauge fields?

<details><summary>Answer</summary>

The origin has measure zero in `ℝ²`, so it contributes nothing to `Z`. Configurations left unchanged by some gauge transformations (here the origin, which every rotation fixes) are called *reducible*. For gauge fields `A = 0` is one: constant gauge transformations leave it unchanged. Such configurations are also of measure zero in the functional integral, but they are where the space of orbits is singular, and they matter in the global analysis of the gauge-fixing problem.

</details>

### 9.2.2 The Faddeev–Popov Trick

The idea is to write 1 in a way that contains an integral over the gauge group, factor that integral out, and keep exactly one point on each orbit. Faddeev and Popov did this with a δ function and a Jacobian.

#### Inserting One

Start in one dimension. If a function `G(θ)` has a single simple zero at `θ₀`, then `∫dθ δ(G(θ)) = 1/|G′(θ₀)|`, because near the zero `G ≈ G′(θ₀)(θ − θ₀)` and a δ function of `cu` is `δ(u)/|c|`. So

    1 = |G′(θ₀)| ∫dθ δ(G(θ)).

With many variables the derivative becomes a Jacobian matrix and its determinant. For a gauge field, `G(A)` is a gauge condition, for example `G^a = ∂^μAᵃ_μ`, one condition per generator and spacetime point, and `A^α` is the field gauge-transformed with parameter `α`:

    1 = Δ_FP[A] ∫Dα δ(G(A^α)),    Δ_FP[A] = det(δG(A^α)/δα)|_{G(A^α) = 0}.

`Δ_FP` is the *Faddeev–Popov determinant*. The formula assumes that `G(A^α) = 0` has exactly one solution `α` on each orbit. If it has several, the integral of the δ function adds one term per solution, `Σ_i 1/|G′(θ_i)|`, and the "1" is not 1. That case is the Gribov problem of Sub chapter 9.4, and the next example shows it in miniature.

**Example 9.14** (Counting where an orbit crosses the slice). In the SO(2) model, rotate a point of radius `r` by `θ` and impose `G = x₂ = 0`: `G(θ) = r sin θ`, which vanishes at `θ = 0` and `θ = π`, each with `|G′| = r`. The program replaces δ by a narrow Gaussian and integrates over one turn:

<<OUT 9.14>>

The integral is `2/r`, not `1/r`: the circle crosses the line twice. Inserting the Jacobian `|∂G/∂θ|` turns the integral into a count of crossings, 2 for every orbit. A gauge condition is like a road crossing a river: the Faddeev–Popov recipe assumes one bridge per river, and a line through the origin builds two over every circle.

#### Factoring Out the Orbit Volume

Insert the 1 into the path integral:

    Z = ∫DA e^{iS[A]} = ∫Dα ∫DA Δ_FP[A] δ(G(A^α)) e^{iS[A]}.

Three things are gauge invariant: the action, `S[A^α] = S[A]`; the measure, `DA^α = DA`, since a gauge transformation is a rotation plus a shift of `A`; and `Δ_FP` itself, because the integral `∫Dα δ(G(A^{αβ}))` over the whole group does not care where on the orbit it starts. Change variables from `A` to `A^α` in the inner integral; the integrand then no longer depends on `α`, and

    Z = (∫Dα) · ∫DA Δ_FP[A] δ(G(A)) e^{iS[A]}.

The first factor is the infinite group volume, an overall constant that cancels between numerator and denominator of every expectation value. The second is a well-defined integral over one representative per orbit, weighted by the Jacobian. The δ function is the photograph that freezes each orbit at one point; `Δ_FP` corrects for how obliquely the slice cuts the orbit, the way a map projection needs a Jacobian to get areas right.

The derivation also shows that the result cannot depend on the choice of `G`, as long as `G` crosses every orbit once: different `G` are different ways of writing the same 1.

**Example 9.15** (The answer does not depend on the slice). In the two-variable Gaussian of §9.2.1, take the family of gauge conditions `G = x₁ cos β + x₂ sin β`. Under `x → x + α(1, 1)` it changes by `α(cos β + sin β)`, so `Δ = |cos β + sin β|`, a constant. Parametrize the slice `G = 0` as `x = s(−sin β, cos β)`, on which `x₁ − x₂ = −s(cos β + sin β)`. Because `G` is a unit-normal coordinate, `∫d²x δ(G)f = ∫ds f`, and

    Z_FP(β) = |cos β + sin β| ∫ds e^{−a s²(cos β + sin β)²/2} = √(2π/a).

<<OUT 9.15>>

Every slice gives `√(2π/a) = 1.77245385`, which is `lim Z_box/L` of Example 9.12. The Jacobian exactly compensates the angle at which the slice crosses the orbits: a steep slice (large `Δ`) samples the orbits densely and gets a small weight, a shallow one the reverse. At `β = 3π/4` the slice runs parallel to the orbits; it either misses an orbit entirely or contains all of it, `Δ = 0`, and the recipe breaks down. A gauge condition must be *transverse* to the orbits.

#### Averaging over Gauges: the ξ Term

The Lorenz condition `∂·A = 0` is awkward inside a path integral, because a δ function is not a Gaussian. Faddeev and Popov's way out is to use the condition `G^a = ∂^μAᵃ_μ − ωᵃ(x)` for an arbitrary function `ω`. `Δ_FP` does not depend on `ω` (a shift by `ω` does not change `δG/δα`), so `Z` does not depend on `ω` either, and it may be averaged over `ω` with any normalized weight. With the Gaussian weight `exp(−i∫d⁴x ω²/(2ξ))`, the δ function sets `ω = ∂·A`, and

    Z = ∫DA Δ_FP[A] exp(i∫d⁴x [ℒ_YM − (1/2ξ)(∂^μAᵃ_μ)²]).

The gauge-fixing term of QED appears, now derived rather than postulated, and its inverse gives the gluon propagator

    −iδ^{ab}(g_{μν} − (1 − ξ)k_μk_ν/k²)/(k² + iε),

the photon propagator of the quantum field theory book's §8.3.3 times `δ^{ab}`. The parameter `ξ` labels a family of equally valid gauges: Feynman gauge `ξ = 1`, Landau gauge `ξ → 0`, which enforces `∂·A = 0` sharply.

In the toy model, `G = x₂ − ω` averaged with the Euclidean weight `e^{−ω²/(2ξ)}` adds `x₂²/(2ξ)` to the action, the term of Example 9.11. The covariance matrix, the toy's propagator, is the inverse Hessian, `(ξ/a)[[a + 1/ξ, a], [a, a]]`.

**Example 9.16** (Averaging over gauges: what depends on ξ). The program inverts the gauge-fixed Hessian for three values of `ξ`, and samples one case:

<<OUT 9.16>>

The gauge-invariant quantity `⟨(x₁ − x₂)²⟩ = 1/a = 0.5` is the same in every gauge. The gauge-dependent ones, `⟨x₂²⟩ = ξ` and `⟨x₁²⟩ = ξ + 1/a`, move with `ξ`. The same split holds in QCD: the gluon propagator depends on `ξ`, and so do individual diagrams, but cross sections and other gauge-invariant quantities do not. Sampling 400 000 seeded points from the Gaussian reproduces both numbers to three digits, a reminder that a Monte Carlo average is only as good as its statistics.

#### Exercises

**Exercise 9.13.** For the two-variable Gaussian with the gauge condition `G = x₁`, compute `Δ` and `Z_FP`.

<details><summary>Answer</summary>

`G(x + α(1, 1)) = x₁ + α`, so `Δ = 1`. On the slice `x₁ = 0`, `S = ax₂²/2`, and `Z_FP = ∫dx₂ e^{−ax₂²/2} = √(2π/a) = 1.772454` for `a = 2`, the `β = 0` row of Example 9.15.

</details>

**Exercise 9.14.** Show that `Δ_FP[A^β] = Δ_FP[A]`. (Hint: write `Δ_FP[A]⁻¹ = ∫Dα δ(G(A^α))` and use the invariance of the group measure, `D(αβ) = Dα`.)

<details><summary>Answer</summary>

`Δ_FP[A^β]⁻¹ = ∫Dα δ(G(A^{βα}))`. With `α′ = βα` (group composition) and `Dα′ = Dα` (the Haar measure is invariant under left translation), this is `∫Dα′ δ(G(A^{α′})) = Δ_FP[A]⁻¹`. The determinant is a property of the orbit, not of the point on it.

</details>

**Exercise 9.15.** Invert `O^{μν} = −k²g^{μν} + (1 − 1/ξ)k^μk^ν` and check that the result is the propagator quoted above (without the factor `i`). Which value of `ξ` makes it transverse?

<details><summary>Answer</summary>

Try `D_{νρ} = −(g_{νρ} − (1 − ξ)k_νk_ρ/k²)/k²`. In the product `O^{μν}D_{νρ}`, the `δ^μ_ρ` term is 1 and the `k^μk_ρ` terms carry `−(1 − ξ) − (1 − 1/ξ) + (1 − 1/ξ)(1 − ξ) = 0`. With `ξ = 0`, `k^νD_{νρ} = −(k_ρ − k_ρ)/k² = 0`: Landau gauge is transverse.

</details>

### 9.2.3 Ghosts

The Faddeev–Popov determinant is a functional of `A`. For a non-Abelian group it cannot be pulled out of the integral, and the way to keep it in the Lagrangian is to write it as an integral over new fields.

#### Determinants as Grassmann Integrals

[§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians) showed that a Gaussian integral over anticommuting variables produces a determinant in the numerator. With *Grassmann* variables `θ_i`, `θ̄_i` obeying `θ_iθ_j = −θ_jθ_i` and the Berezin rules `∫dθ 1 = 0`, `∫dθ θ = 1`,

    ∫Π_i dθ̄_i dθ_i exp(−θ̄ᵀMθ) = det M,

whereas a real bosonic Gaussian gives `(2π)^{N/2}(det M)^{−1/2}`, and a complex one `π^N(det M)^{−1}`. The reason is that a Grassmann exponential stops after `N` terms: only the term with every `θ` and `θ̄` exactly once survives the integration, and the signs from reordering them build the determinant's alternating sum over permutations. A bosonic integral divides by `√det` because each mode contributes `∫e^{−λx²/2}dx ∝ λ^{−1/2}`; a fermionic one multiplies by `λ` because `∫dθ̄dθ e^{−λθ̄θ} = ∫dθ̄dθ (1 − λθ̄θ) = λ`.

So the Faddeev–Popov determinant can be exponentiated with a pair of Grassmann-valued fields `c^a(x)` and `c̄^a(x)`, one per generator:

    Δ_FP[A] = det(δG/δα) ∝ ∫Dc̄Dc exp(i∫d⁴x c̄ᵃ(−δGᵃ/δαᵇ)cᵇ).

Constant factors such as `1/g` and `i` are absorbed in the normalization of `Z`.

**Example 9.17** (A determinant from Grassmann variables). `qfd.grassmann_gaussian` does the Berezin integral of Chapter 1 symbolically in the module's `Grassmann` algebra. The program applies it to a non-symmetric 3 × 3 matrix and compares with a bosonic Gaussian of the symmetric part:

<<OUT 9.17>>

The Grassmann integral is `det M = 2.571`, which the program also computes by cofactor expansion, `2(1.5 − 0.12) − 0.5(0.1 + 0.08) − 0.3(0.03 + 0.3)`. The bosonic integral is `(2π)^{3/2}` divided by a square root of a determinant. One determinant up, one down: a pair of complex ghost fields cancels a complex boson with the same operator, which is exactly how ghosts will cancel unphysical gluons.

#### The Ghost Lagrangian

For the Lorenz-type condition `G^a = ∂^μAᵃ_μ − ωᵃ`, an infinitesimal gauge transformation gives `δG^a = ∂^μδAᵃ_μ = (1/g)∂^μ(D_μα)ᵃ`, so the Faddeev–Popov operator is `(1/g)∂^μD_μ^{ab}`, with the adjoint covariant derivative `D_μ^{ab} = ∂_μδ^{ab} + gf^{acb}Aᶜ_μ`. Dropping the constant `1/g`, the complete gauge-fixed Lagrangian is

    ℒ = −¼Fᵃ_μνF^{aμν} − (1/2ξ)(∂^μAᵃ_μ)² + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

The fields `c` and `c̄` are the *Faddeev–Popov ghosts*: scalar fields, with a Klein–Gordon kinetic term `c̄ᵃ(−∂²)cᵃ`, but anticommuting. That combination violates the spin–statistics theorem, which is acceptable because they never appear as external particles; they are a device for writing a determinant as a local Lagrangian. Expanding the covariant derivative gives one interaction, `−gc̄ᵃ∂^μ(f^{abc}Aᵇ_μcᶜ)`, a ghost–ghost–gluon vertex. In the conventions of Peskin and Schroeder the ghost propagator is `iδ^{ab}/(p² + iε)` and the vertex is `−gf^{abc}p^μ`, with `p` the momentum of the outgoing ghost line.

The key point is that `∂^μD_μ` depends on `A` when `f ≠ 0`. In QED, `D_μ = ∂_μ` on the gauge parameter, the operator is `∂²`, its determinant is a constant, and the ghosts decouple: they are free fields that cancel against nothing and can be dropped. That is why the quantum field theory book never met them.

**Example 9.18** (The Faddeev–Popov matrix in a constant SU(2) background). Take a constant field `A`, which satisfies `∂·A = 0`, and act with the Euclidean operator `−∂_μD_μ` on a ghost plane wave `cᵃ ∝ εᵃe^{ik·x}`. Then `∂_μ → ik_μ` and

    (−∂_μD_μc)ᵃ = k²cᵃ − igf^{abc}(k·Aᵇ)cᶜ,    so    M = k²·1 − g nᵇT_Aᵇ,  nᵇ = k·Aᵇ,

an `(N² − 1) × (N² − 1)` matrix for each `k`. For SU(2) the eigenvalues of `n·T_A` are `−|n|, 0, |n|` (spin 1 along `n`), so the eigenvalues of `M` are `k² ± g|n|` and `k²`, and `det M = k²(k⁴ − g²n²)`. The program varies the strength `A` of `n = A·n̂` at `k² = 1`, `g = 1`:

<<OUT 9.18>>

At `A = 0` the matrix is `k²·1`, as in QED. As the field grows one eigenvalue falls, reaches zero at `g|n| = k²`, and turns negative: the Faddeev–Popov operator acquires a zero mode, and its determinant changes sign. Perturbation theory, an expansion about `A = 0`, never gets there. Sub chapter 9.4 shows what happens when it does: the boundary where the lowest eigenvalue first vanishes is the Gribov horizon.

#### Ghost Loops and the Minus Sign

Because the ghosts are Grassmann fields, every closed ghost loop in a Feynman diagram carries a factor `−1`, like a fermion loop. That sign is their purpose. In Feynman gauge the four components of `Aᵃ_μ` propagate like four scalar fields, two of which, the timelike and the longitudinal, are unphysical. In QED they decouple from conserved currents (the Ward identity of the quantum field theory book's §8.3.2). In Yang–Mills theory they do not decouple from the gluons themselves: a gluon loop in Feynman gauge circulates all four polarizations, and the self-couplings feed the unphysical ones. The ghost loop, with its minus sign and its two (complex) degrees of freedom, subtracts them.

The bookkeeping is easiest in the free theory. The Gaussian integral over the four components of `A` in Feynman gauge gives `det(−∂²)^{−4/2}`, and the ghost pair gives `det(−∂²)^{+1}`. The net power is `−1 = 2 × (−½)`, the determinant of two real scalar fields: two physical polarizations. In `d` dimensions the count is `d − 2`. Ghosts are bookkeeping, like the entries in a double-entry ledger that record a debit for every phantom credit so the books balance.

**Example 9.19** (Two polarizations from four components and two ghosts). On a periodic 4⁴ lattice the program builds the scalar operator `K = −Δ_lat + m²` with `qfd.free_field_kernel` (Euclidean, with a small mass `m = 0.5` to remove the constant zero mode, the same for every component), computes `ln det K` both from the matrix and from the Fourier sum `Σ_p ln(m² + Σ_μ 4 sin²(p_μ/2))`, and adds up the contributions:

<<OUT 9.19>>

Four gauge components contribute `−2 ln det K`, the ghosts `+ln det K`, and the total is exactly that of two real scalars. The ghost determinant is the same operator as the gauge field's only in the free theory; with interactions both become field-dependent, and the cancellation of the unphysical modes then has to be proved for every diagram. Sub chapter 9.3 does that with a symmetry.

#### Exercises

**Exercise 9.16.** Do the Berezin integral `∫dθ̄₁dθ₁dθ̄₂dθ₂ exp(−Σ_{ij} θ̄_iM_{ij}θ_j)` for a 2 × 2 matrix by hand and show that it is `M₁₁M₂₂ − M₁₂M₂₁`.

<details><summary>Answer</summary>

Only the second-order term `½(θ̄ᵀMθ)²` has all four generators. It contains `M₁₁M₂₂(θ̄₁θ₁θ̄₂θ₂ + θ̄₂θ₂θ̄₁θ₁)` and `M₁₂M₂₁(θ̄₁θ₂θ̄₂θ₁ + θ̄₂θ₁θ̄₁θ₂)`, times ½. The pairs `θ̄θ` are even and commute, so the first bracket is `2θ̄₁θ₁θ̄₂θ₂`. In the second, `θ̄₁θ₂θ̄₂θ₁ = −θ̄₁θ₁θ̄₂θ₂`: moving `θ₁` left past `θ̄₂` and `θ₂` gives two signs, and reordering `θ₂θ̄₂ = −θ̄₂θ₂` a third. The same holds for `θ̄₂θ₁θ̄₁θ₂`, so the bracket is `−2θ̄₁θ₁θ̄₂θ₂`. With `∫dθ̄₁dθ₁dθ̄₂dθ₂ θ̄₁θ₁θ̄₂θ₂ = ∫dθ̄₁dθ₁θ̄₁θ₁ · ∫dθ̄₂dθ₂θ̄₂θ₂ = (−1)(−1) = 1`, the result is `M₁₁M₂₂ − M₁₂M₂₁`.

</details>

**Exercise 9.17.** Expand `c̄ᵃ(−∂^μD_μ^{ab})cᵇ` and identify the free ghost Lagrangian and the interaction. Why do the ghosts couple to the gluon but not to the quarks?

<details><summary>Answer</summary>

`−c̄ᵃ∂²cᵃ − gf^{acb}c̄ᵃ∂^μ(Aᶜ_μcᵇ)`; integrating by parts, `∂^μc̄ᵃ∂_μcᵃ + gf^{acb}(∂^μc̄ᵃ)Aᶜ_μcᵇ`. The ghosts come from the gauge condition, which involves only `A`, so the Faddeev–Popov operator `δG/δα` contains only `A`. Quarks enter neither `G` nor its variation.

</details>

**Exercise 9.18.** How many physical polarizations does a gauge field have in `d` spacetime dimensions? Evaluate for `d = 3, 4, 10`.

<details><summary>Answer</summary>

`d` components in Feynman gauge minus 2 from the ghost pair: `d − 2`. That is 1 in three dimensions, 2 in four, 8 in ten (the transverse directions of a light-like momentum).

</details>

**Exercise 9.19.** In Example 9.18 replace SU(2) by SU(3) with `n` along `T³`. The eigenvalues of `T_A³` are `±1`, `±½` (each twice) and `0` (twice). At which field strength does the Faddeev–Popov matrix first acquire a zero mode?

<details><summary>Answer</summary>

`M = k² − gn T_A³` has eigenvalues `k² − gnλ` with `λ ∈ {−1, −½, −½, 0, 0, ½, ½, 1}`. The first zero is at `g|n| = k²`, from `λ = 1` (or `−1` for `n < 0`); the doubly degenerate `λ = ½` modes follow at `g|n| = 2k²`. The program confirms the spectrum of `T_A³`.

</details>
