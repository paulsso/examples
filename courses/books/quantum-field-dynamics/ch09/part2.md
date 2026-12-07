
## 9.2 Quantizing Gauge Fields: Faddeev–Popov

The path integral of [Chapter 1](01-path-integrals.md) sums over every configuration, and for a gauge field that counts each physical configuration once for every gauge transformation of it. This sub chapter shows why that is fatal for perturbation theory, how Faddeev and Popov removed the overcounting, and why the price is a field with the wrong statistics. Every step is first done in two variables.

### 9.2.1 The Problem of Gauge Orbits

A *gauge orbit* is the set `{A^α}` of all configurations reachable from `A` by gauge transformations. All its points describe the same physics, and the action is constant along it.

#### Zero Modes and the Missing Propagator

A propagator is the inverse of the operator in the quadratic part of the action. For Yang–Mills theory that part is `N² − 1` copies of Maxwell's, and §8.3.3 of the quantum field theory book showed that `−k²g^{μν} + k^μk^ν` annihilates `k_ν` and has no inverse. The null direction `A_ν ∝ k_ν` is a pure gauge `∂_να`, the orbit through `A = 0`. With no restoring force along it, the Gaussian integral diverges.

Two variables show the same. The Euclidean action `S = (a/2)(x₁ − x₂)²` is invariant under `x → x + α(1, 1)`; the orbits are the lines `x₁ − x₂ = const`, and `∫d²x e^{−S}` integrates the constant `e^{−S}` along each infinite line. Cut to a box of side `L`, the integral grows like `L√(2π/a)`: the orbit length times the finite integral *across* the orbits, `√(2π/a)`, which is what a physicist wants. Counting people in a hall of mirrors, one must divide out the reflections. In field theory the "length" is `∫Dα = Π_x ∫dα(x)`, one infinite factor per spacetime point. The QED cure, a gauge-fixing term, has an analogue here: add `x₂²/(2ξ)`, which penalizes motion along the orbit.

**Example 9.10** (A zero mode in a gauge-invariant Gaussian). With `a = 2` the program diagonalizes the Hessian with and without the extra term:

<<OUT 9.10>>

The zero mode is the gauge direction. With gauge fixing both eigenvalues are positive and the determinant is `a/ξ`, so the "propagator", the inverse Hessian, exists. This is the whole problem of quantizing a gauge field in a 2 × 2 matrix.

#### A Compact Gauge Orbit

When the gauge group is compact its orbits have finite volume. The model of `gauge_orbit_model_action` takes `x ∈ ℝ²` and

    S = (|x|² − 1)²,

invariant under the rotations SO(2). The orbits are circles; in polar coordinates the angle gives the group volume `2π`, and with `u = r²`

    Z = 2π∫₀^∞ r e^{−(r²−1)²} dr = π∫_{−1}^∞ e^{−v²} dv = (π^{3/2}/2)(1 + erf 1).

`Z` is the group volume times an integral over the space of orbits, the half-line `r ≥ 0`. A straight gauge-fixing line crosses each circle twice, which makes this model the laboratory for [Sub chapter 9.4](#94-where-it-fails-gribov-copies).

**Example 9.11** (A compact gauge orbit: the SO(2) model). Three ways: the module's 2D quadrature `gauge_orbit_partition_function`, the radial integral, and the closed form:

<<OUT 9.11>>

All agree to eight digits. A gauge-fixed calculation must reproduce `Z`, or `Z/2π = 0.81652553` if the group volume is dropped.

#### Exercises

**Exercise 9.10.** For `S = (a/2)(x₁ − x₂)² + x₂²/(2ξ)`, find the Hessian's eigenvalues and show that the lower one tends to 0 as `ξ → ∞`.

<details><summary>Answer</summary>

The Hessian `[[a, −a], [−a, a + 1/ξ]]` has determinant `a/ξ` and trace `2a + 1/ξ`, so `λ± = ½(2a + 1/ξ) ± ½√(4a² + 1/ξ²)`. For `ξ → ∞`, `λ₋ ≈ 1/(2ξ) → 0`, the zero mode. For `a = 2`, `ξ = 1`: `0.438447` and `4.561553`, as in Example 9.10.

</details>

**Exercise 9.11.** In the SO(2) model the orbit through `x = 0` is a single point. Why does it not affect `Z`? Is there an analogue for gauge fields?

<details><summary>Answer</summary>

The origin has measure zero. Configurations fixed by some gauge transformations are called *reducible*; for gauge fields `A = 0` is one, left unchanged by constant transformations. They have measure zero in the functional integral too, but the space of orbits is singular there, which matters for the global gauge-fixing problem.

</details>

### 9.2.2 The Faddeev–Popov Trick

The idea is to write 1 as an integral over the gauge group, factor that integral out, and keep one point per orbit.

#### Inserting One

If `G(θ)` has a single simple zero at `θ₀`, then `∫dθ δ(G(θ)) = 1/|G′(θ₀)|`, so `1 = |G′(θ₀)|∫dθ δ(G(θ))`. For a gauge field, with a condition `G^a(A)` per generator and point (say `∂^μAᵃ_μ`),

    1 = Δ_FP[A] ∫Dα δ(G(A^α)),    Δ_FP[A] = det(δG(A^α)/δα)|_{G(A^α) = 0},

which defines the *Faddeev–Popov determinant*. The formula assumes one solution per orbit. With several, the δ integral gives `Σ_i 1/|G′(θ_i)|` and the "1" is not 1: the Gribov problem of [Sub chapter 9.4](#94-where-it-fails-gribov-copies).

**Example 9.12** (Counting where an orbit crosses the slice). In the SO(2) model, rotating a point of radius `r` by `θ` gives `G = x₂ = r sin θ`, with zeros at `0` and `π` and `|G′| = r` at both. With a narrow Gaussian for δ:

<<OUT 9.12>>

The integral is `2/r`, not `1/r`; with the Jacobian inserted it counts the crossings, two per orbit. The recipe assumes one bridge per river, and a line through the origin builds two over every circle.

#### Factoring Out the Orbit Volume

Insert the 1 into the path integral:

    Z = ∫DA e^{iS[A]} = ∫Dα ∫DA Δ_FP[A] δ(G(A^α)) e^{iS[A]}.

The action, the measure `DA` and `Δ_FP` (Exercise 9.13) are gauge invariant, so after the change of variables `A → A^α` the inner integral no longer depends on `α`:

    Z = (∫Dα) · ∫DA Δ_FP[A] δ(G(A)) e^{iS[A]}.

The infinite group volume cancels in every expectation value. What is left integrates over one representative per orbit, with `Δ_FP` correcting for how obliquely the slice cuts the orbits, as a map projection needs a Jacobian to get areas right. Different `G` are different ways of writing 1, so the result cannot depend on `G` as long as it crosses each orbit once.

**Example 9.13** (The answer does not depend on the slice). In the Gaussian of [§9.2.1](#921-the-problem-of-gauge-orbits) take `G = x₁ cos β + x₂ sin β`. A shift by `α(1, 1)` changes `G` by `α(cos β + sin β)`, so `Δ = |cos β + sin β|`. On the slice `x = s(−sin β, cos β)`, `x₁ − x₂ = −s(cos β + sin β)`, and since `G` is a unit-normal coordinate,

    Z_FP(β) = |cos β + sin β| ∫ds e^{−a s²(cos β + sin β)²/2} = √(2π/a).

<<OUT 9.13>>

Every slice gives `√(2π/a) = 1.77245385`, the integral across the orbits. A steep slice samples the orbits densely and gets a small weight, a shallow one the reverse. At `β = 3π/4` the slice runs along the orbits, `Δ = 0`, and the recipe fails: a gauge condition must be transverse to the orbits.

#### Averaging over Gauges: the ξ Term

A δ function is awkward in a path integral. Faddeev and Popov used `G^a = ∂^μAᵃ_μ − ωᵃ(x)` with an arbitrary `ω`. `Δ_FP` does not depend on `ω`, so neither does `Z`, and it may be averaged over `ω` with the normalized weight `exp(−i∫ω²/(2ξ))`. The δ function sets `ω = ∂·A`:

    Z = ∫DA Δ_FP[A] exp(i∫d⁴x [ℒ_YM − (1/2ξ)(∂^μAᵃ_μ)²]).

The QED gauge-fixing term appears, derived rather than postulated, and its inverse is the gluon propagator `−iδ^{ab}(g_{μν} − (1 − ξ)k_μk_ν/k²)/(k² + iε)`, the photon's times `δ^{ab}`. Feynman gauge is `ξ = 1`; Landau gauge, `ξ → 0`, enforces `∂·A = 0` sharply. In the toy, `G = x₂ − ω` averaged with `e^{−ω²/(2ξ)}` adds `x₂²/(2ξ)`, the term of Example 9.10, and the toy's propagator is the inverse Hessian `(ξ/a)[[a + 1/ξ, a], [a, a]]`.

**Example 9.14** (Averaging over gauges: what depends on ξ). The program inverts the gauge-fixed Hessian for three `ξ` and samples one case:

<<OUT 9.14>>

The gauge-invariant `⟨(x₁ − x₂)²⟩ = 1/a` is the same in every gauge; `⟨x₂²⟩ = ξ` and `⟨x₁²⟩ = ξ + 1/a` are not. In QCD the gluon propagator and individual diagrams depend on `ξ`, cross sections do not. Seeded sampling reproduces both numbers to three digits.

#### Exercises

**Exercise 9.12.** For the Gaussian toy with `G = x₁`, compute `Δ` and `Z_FP`.

<details><summary>Answer</summary>

`G(x + α(1, 1)) = x₁ + α`, so `Δ = 1`; on `x₁ = 0`, `S = ax₂²/2` and `Z_FP = √(2π/a) = 1.772454` for `a = 2`, the `β = 0` row of Example 9.13.

</details>

**Exercise 9.13.** Show that `Δ_FP[A^β] = Δ_FP[A]`, starting from `Δ_FP[A]⁻¹ = ∫Dα δ(G(A^α))`.

<details><summary>Answer</summary>

`Δ_FP[A^β]⁻¹ = ∫Dα δ(G(A^{βα}))`. With `α′ = βα` and the invariance of the group (Haar) measure, `Dα′ = Dα`, this is `Δ_FP[A]⁻¹`. The determinant belongs to the orbit, not to the point on it.

</details>

**Exercise 9.14.** Invert `O^{μν} = −k²g^{μν} + (1 − 1/ξ)k^μk^ν` and check the propagator above (without `i`). Which `ξ` makes it transverse?

<details><summary>Answer</summary>

With `D_{νρ} = −(g_{νρ} − (1 − ξ)k_νk_ρ/k²)/k²`, the `k^μk_ρ` terms of `O·D` carry `−(1 − ξ) − (1 − 1/ξ) + (1 − 1/ξ)(1 − ξ) = 0`, leaving `δ^μ_ρ`. For `ξ = 0`, `k^νD_{νρ} = 0`: Landau gauge is transverse.

</details>

### 9.2.3 Ghosts

For a non-Abelian group `Δ_FP` depends on `A` and cannot be pulled out of the integral. It is kept by writing it as an integral over new fields.

#### Determinants as Grassmann Integrals

[§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians) showed that a Gaussian integral over Grassmann variables, with `θ_iθ_j = −θ_jθ_i`, `∫dθ 1 = 0` and `∫dθ θ = 1`, puts the determinant in the numerator:

    ∫Π_i dθ̄_i dθ_i exp(−θ̄ᵀMθ) = det M,

while a real bosonic Gaussian gives `(2π)^{N/2}(det M)^{−1/2}` and a complex one `π^N(det M)^{−1}`. One mode shows why: `∫dx e^{−λx²/2} ∝ λ^{−1/2}`, but `∫dθ̄dθ (1 − λθ̄θ) = λ`. So, up to constants,

    Δ_FP[A] ∝ ∫Dc̄Dc exp(i∫d⁴x c̄ᵃ(−δGᵃ/δαᵇ)cᵇ),

with Grassmann fields `cᵃ(x)`, `c̄ᵃ(x)`, one per generator.

**Example 9.15** (A determinant from Grassmann variables). `qfd.grassmann_gaussian` does the Berezin integral in the module's `Grassmann` algebra for a non-symmetric 3 × 3 matrix; the program compares with a bosonic Gaussian of its symmetric part:

<<OUT 9.15>>

The Grassmann integral is `det M = 2.571`, which the program also gets by cofactors, `2(1.5 − 0.12) − 0.5(0.1 + 0.08) − 0.3(0.03 + 0.3)`. One determinant up, one down: a ghost pair cancels a complex boson with the same operator, which is how ghosts will cancel unphysical gluons.

#### The Ghost Lagrangian

For `G^a = ∂^μAᵃ_μ − ωᵃ`, `δG^a = (1/g)∂^μ(D_μα)ᵃ`, so the Faddeev–Popov operator is `(1/g)∂^μD_μ^{ab}` with `D_μ^{ab} = ∂_μδ^{ab} + gf^{acb}Aᶜ_μ`. Dropping `1/g`,

    ℒ = −¼Fᵃ_μνF^{aμν} − (1/2ξ)(∂^μAᵃ_μ)² + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

The *Faddeev–Popov ghosts* `c`, `c̄` are scalars with a Klein–Gordon kinetic term but Fermi statistics, a violation of spin and statistics that is harmless because they never appear as external particles. Expanding `D` gives a ghost–ghost–gluon vertex; in the conventions of Peskin and Schroeder the ghost propagator is `iδ^{ab}/(p² + iε)` and the vertex `−gf^{abc}p^μ`, with `p` the outgoing ghost momentum. In QED the operator is `∂²`, field independent, and the ghosts decouple, which is why the quantum field theory book never met them.

**Example 9.16** (The Faddeev–Popov matrix in a constant SU(2) background). A constant `A` satisfies `∂·A = 0`. On a ghost plane wave `cᵃ ∝ εᵃe^{ik·x}` the Euclidean operator `−∂_μD_μ` becomes

    M = k²·1 − g nᵇT_Aᵇ,    nᵇ = k·Aᵇ,

and for SU(2) the eigenvalues of `n·T_A` are `−|n|, 0, |n|`, so `det M = k²(k⁴ − g²n²)`. At `k² = 1`, `g = 1`, with `n = A n̂`:

<<OUT 9.16>>

At `A = 0` the matrix is `k²·1`, as in QED. As the field grows one eigenvalue falls, vanishes at `g|n| = k²` and turns negative: the operator acquires a zero mode and its determinant changes sign. Perturbation theory, an expansion about `A = 0`, never gets there; [§9.4.2](#942-gribov-copies-in-gauge-theories) shows what happens when one does.

#### Ghost Loops and the Minus Sign

Each closed ghost loop carries `−1`, like a fermion loop, and that is their purpose. In Feynman gauge the four components of `Aᵃ_μ` propagate like four scalars, two of them, timelike and longitudinal, unphysical. In QED they decouple from conserved currents (§8.3.2 of the quantum field theory book); in Yang–Mills theory the self-couplings feed them inside gluon loops, and ghost loops subtract them. In the free theory the bookkeeping is a count of determinants: four components give `det(−∂²)^{−4/2}`, the ghost pair `det(−∂²)^{+1}`, net `det^{−1}`, the determinant of two real scalars. In `d` dimensions, `d − 2` polarizations. Ghosts are like the entries of a double-entry ledger that record a debit for every phantom credit.

**Example 9.17** (Two polarizations from four components and two ghosts). On a periodic 4⁴ lattice (Euclidean) the program builds `K = −Δ_lat + m²` with `qfd.free_field_kernel`, a small mass `m = 0.5` removing the constant zero mode, and checks `ln det K` against the Fourier sum `Σ_p ln(m² + Σ_μ 4 sin²(p_μ/2))`:

<<OUT 9.17>>

The total is exactly two real scalars. With interactions both determinants become field dependent, and the cancellation must be proved diagram by diagram; [Sub chapter 9.3](#93-brst-symmetry) does it with a symmetry.

#### Exercises

**Exercise 9.15.** Do `∫dθ̄₁dθ₁dθ̄₂dθ₂ exp(−Σ_{ij} θ̄_iM_{ij}θ_j)` by hand.

<details><summary>Answer</summary>

Only `½(θ̄ᵀMθ)²` contains all four generators: `M₁₁M₂₂` multiplies `2θ̄₁θ₁θ̄₂θ₂`, since even pairs commute, and `M₁₂M₂₁` multiplies `θ̄₁θ₂θ̄₂θ₁ + θ̄₂θ₁θ̄₁θ₂ = −2θ̄₁θ₁θ̄₂θ₂` (moving `θ₁` left past two odd generators, then `θ₂θ̄₂ = −θ̄₂θ₂`). Since `∫dθ̄dθ θ̄θ = −1` for each pair, the measure gives `(−1)² = 1`, and the result is `M₁₁M₂₂ − M₁₂M₂₁`.

</details>

**Exercise 9.16.** Expand `c̄ᵃ(−∂^μD_μ^{ab})cᵇ`. Why do ghosts couple to gluons but not to quarks?

<details><summary>Answer</summary>

`−c̄ᵃ∂²cᵃ − gf^{acb}c̄ᵃ∂^μ(Aᶜ_μcᵇ)`, or after integrating by parts `∂^μc̄ᵃ∂_μcᵃ + gf^{acb}(∂^μc̄ᵃ)Aᶜ_μcᵇ`. The gauge condition involves only `A`, so its variation does too.

</details>

**Exercise 9.17.** How many physical polarizations does a gauge field have in `d = 3, 4, 10`?

<details><summary>Answer</summary>

`d − 2`: 1, 2 and 8, the directions transverse to a light-like momentum.

</details>

**Exercise 9.18.** Replace SU(2) in Example 9.16 by SU(3) with `n` along `T³`, where `T_A³` has eigenvalues `±1`, `±½` (twice each) and `0` (twice). Where is the first zero mode?

<details><summary>Answer</summary>

`k² − gnλ` first vanishes at `g|n| = k²` (from `λ = ±1`); the `λ = ±½` modes follow at `2k²`. The program confirms the spectrum of `T_A³`.

</details>
