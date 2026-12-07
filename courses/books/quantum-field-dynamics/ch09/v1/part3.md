
## 9.3 BRST Symmetry

Gauge fixing destroys gauge invariance on purpose. What replaces it is a stranger symmetry, discovered by Becchi, Rouet and Stora (1976) and independently by Tyutin: a global transformation with an anticommuting parameter that mixes the gauge field with the ghosts. It is the tool that proves the two things the Faddeev–Popov recipe promises but does not by itself guarantee: that physical results do not depend on the gauge, and that the negative-norm states never show up in a probability.

### 9.3.1 The BRST Transformation

The transformation is a gauge transformation whose parameter is the ghost field. To make it square to zero without using equations of motion, one more field is needed.

#### The Auxiliary Field

Replace the gauge-fixing term by a Gaussian in an auxiliary field `Bᵃ(x)`, the *Nakanishi–Lautrup field*:

    ℒ = −¼Fᵃ_μνF^{aμν} + Bᵃ∂^μAᵃ_μ + (ξ/2)BᵃBᵃ + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

`B` has no kinetic term; its equation of motion is algebraic, `∂·Aᵃ + ξBᵃ = 0`, so `Bᵃ = −∂·Aᵃ/ξ`. Substituting back gives `−(∂·A)²/ξ + (∂·A)²/(2ξ) = −(∂·A)²/(2ξ)`, the term of §9.2.2. In the path integral the same happens by completing the square: `B` enters quadratically, and its Gaussian integral reproduces the gauge-fixing term exactly, not only classically. The auxiliary field also makes the limit `ξ → 0` smooth: at `ξ = 0`, `B` is a Lagrange multiplier that imposes `∂·A = 0` as a δ function.

Why bother? `B` is the gauge-fixing function written as an independent field, and with it the BRST transformation below closes without using the equations of motion. An analogy from mechanics: a constrained system can be written with the constraint solved, or with a Lagrange multiplier left in; the multiplier form keeps the symmetry structure visible.

**Example 9.20** (Integrating out the auxiliary field B). In Euclidean form the `B` integral is `∫dB exp(−ξB²/2 + iBG)` with `G` standing for `∂·A`. Completing the square, `−(ξ/2)(B − iG/ξ)² − G²/(2ξ)`, gives `√(2π/ξ) e^{−G²/(2ξ)}`. The program does the integral by quadrature:

<<OUT 9.20>>

The odd part `sin(BG)` integrates to zero, and the even part gives the Gaussian in `G` with width `√ξ`, which is the averaging over gauges of §9.2.2 run backwards. The Minkowski version, with `e^{iS}`, is a Fresnel integral and gives the same exponent with `e^{−iG²/(2ξ)}`.

#### Nilpotency and the Jacobi Identity

Let `ε` be a constant Grassmann number. The BRST transformation is `δX = εsX`, with

    sAᵃ_μ = (D_μc)ᵃ,   sψ = igcᵃTᵃψ,   scᵃ = −(g/2)f^{abc}cᵇcᶜ,   sc̄ᵃ = Bᵃ,   sBᵃ = 0.

The first two lines are a gauge transformation with parameter `αᵃ = gεcᵃ`; compare `δA = (1/g)Dα` and `δψ = iαᵃTᵃψ`. So the Yang–Mills Lagrangian and the matter Lagrangian are invariant. The rule for `c` is chosen so that `s` squares to zero. `s` acts as an odd derivation: on a product it obeys `s(XY) = (sX)Y ± X(sY)`, with the minus sign when `X` is Grassmann-odd. *Nilpotency*, `s² = 0` on every field, then follows:

- on `c`: `s²cᵃ` is a sum `f^{abe}f^{ecd}cᵇcᶜcᵈ`; the three ghosts anticommute, so only the totally antisymmetric part of the coefficient survives, and that part is the Jacobi combination, which vanishes;
- on `A`: `s(D_μc)ᵃ = ∂_μ(scᵃ) + gf^{abc}(sAᵇ_μ)cᶜ + gf^{abc}Aᵇ_μ(scᶜ)`. The terms with one `f` cancel in pairs, and those with two `f` form a Jacobi sum (Exercise 9.20);
- on `c̄` and `B`: `s²c̄ = sB = 0`, trivially.

With `s² = 0`, any term of the form `s(X)` is automatically BRST invariant. The gauge-fixing and ghost terms are of that form:

    s[c̄ᵃ(∂^μAᵃ_μ + ξBᵃ/2)] = Bᵃ(∂^μAᵃ_μ + ξBᵃ/2) − c̄ᵃ∂^μ(D_μc)ᵃ,

where the minus sign comes from moving `s` past the odd `c̄`. This is exactly `B∂·A + (ξ/2)B² + c̄(−∂·D)c`. The whole gauge-fixed Lagrangian is `ℒ_YM + s(Ψ)` with the *gauge-fixing fermion* `Ψ = c̄ᵃ(∂·Aᵃ + ξBᵃ/2)`.

The structure has a geometric meaning worth knowing. The ghost `c` behaves like a differential `dα` on the gauge group, the rule `sc = −(g/2)f cc` is the Maurer–Cartan equation of the group, and `s` acts like the exterior derivative `d`, whose square vanishes for the same reason that mixed partial derivatives commute. BRST symmetry is gauge invariance with the gauge parameter promoted to a form.

**Example 9.21** (s² = 0 on the ghosts needs the Jacobi identity). The program represents `c¹ … c^{N²−1}` as generators of the module's `Grassmann` algebra, builds `scᵃ` as quadratic elements, and applies `s` again as an odd derivation, term by term, `s(c^{i₁}c^{i₂}) = (sc^{i₁})c^{i₂} − c^{i₁}(sc^{i₂})`. It also applies `s²` to a constant gauge field, for which `sAᵃ = gf^{abc}Aᵇcᶜ`. Then it repeats the ghost test with the counterfeit structure constants of Example 9.3:

<<OUT 9.21>>

For SU(2) and SU(3), every coefficient of `s²cᵃ` and `s²Aᵃ` vanishes to rounding. For the counterfeit, `s²c` has a coefficient of 0.075, which the program reproduces independently as `(g²/2)` times the totally antisymmetrized product `f^{abr}f^{bpq}` computed with `einsum`. BRST symmetry exists only for genuine Lie algebras, and its nilpotency is the Jacobi identity in another guise.

#### Exercises

**Exercise 9.20.** Show that `s²Aᵃ_μ = 0` follows from `scᵃ = −(g/2)f^{abc}cᵇcᶜ` and the Jacobi identity, and that `s²cᵃ = 0` *is* the Jacobi identity.

<details><summary>Answer</summary>

`s²Aᵃ_μ = ∂_μ(scᵃ) + gf^{abc}(D_μc)ᵇcᶜ + gf^{abc}Aᵇ_μ(scᶜ)`. The terms with one `f` and no `A`: `−(g/2)f^{abc}∂_μ(cᵇcᶜ) + gf^{abc}(∂_μcᵇ)cᶜ`; since `∂_μ(cᵇcᶜ) = (∂_μcᵇ)cᶜ + cᵇ∂_μcᶜ` and `f^{abc}cᵇ∂_μcᶜ = f^{abc}(∂_μcᵇ)cᶜ` (swap the anticommuting factors and relabel `b ↔ c`, two signs), they cancel. The terms with two `f` and one `A`, `g²f^{abc}f^{bde}Aᵈcᵉcᶜ − (g²/2)f^{abc}f^{cde}Aᵇcᵈcᵉ`, are antisymmetric in the two ghosts and combine into `g²A·(Jacobi sum)·cc = 0`. For the ghost, `s²cᵃ = (g²/2)f^{abc}f^{bde}cᵈcᵉcᶜ`; antisymmetrizing the coefficient over `(d, e, c)` gives the three cyclic terms of the Jacobi identity.

</details>

**Exercise 9.21.** Check `s²ψ = 0`.

<details><summary>Answer</summary>

`s(igcᵃTᵃψ) = ig(scᵃ)Tᵃψ − igcᵃTᵃ(sψ)`, the minus sign from moving `s` past `cᵃ`. That is `−(ig²/2)f^{abc}cᵇcᶜTᵃψ − ig·ig cᵃcᵇTᵃTᵇψ`. Since `cᵃcᵇ` is antisymmetric, `cᵃcᵇTᵃTᵇ = ½cᵃcᵇ[Tᵃ, Tᵇ] = (i/2)f^{abc}cᵃcᵇTᶜ`. The second term is therefore `+(g²/2)·i f^{abc}cᵃcᵇTᶜψ`, which after relabelling cancels the first.

</details>

**Exercise 9.22.** Assign *ghost number* +1 to `c`, −1 to `c̄`, and 0 to `A`, `ψ`, `B`. Show that `s` raises the ghost number by 1 and that the Lagrangian has ghost number 0. Why must the gauge-fixing fermion `Ψ` have ghost number −1?

<details><summary>Answer</summary>

`sA = Dc` (0 → 1), `sc ∝ cc` (1 → 2), `sc̄ = B` (−1 → 0), `sψ ∝ cψ` (0 → 1). Every term of `ℒ` pairs a `c` with a `c̄` or has neither. Since `s` adds 1, `s(Ψ)` has ghost number 0, as a term in the Lagrangian must, only if `Ψ` has −1: it must contain one antighost, as `c̄(∂·A + ξB/2)` does.

</details>

### 9.3.2 Gauge Independence and Unitarity

Two consequences of BRST symmetry make the gauge-fixed theory trustworthy. Terms of the form `s(X)` cannot change physical answers, and states of the form `Q_B|χ⟩` cannot be observed.

#### Exact Terms Do Not Matter

A quantity of the form `sX` is called *BRST-exact*; a quantity with `sO = 0` is *BRST-closed*. The BRST transformation is a change of variables in the path integral that leaves the action and the measure invariant (the Jacobian is 1, essentially because `f^{aab} = 0`). Then, for any `X`,

    ⟨sX⟩ = 0.

Proof: since the integral does not change under the change of variables `φ → φ + εsφ`, `⟨X⟩ = ⟨X + εsX⟩`, so `ε⟨sX⟩ = 0`. For a BRST-closed operator `O`, `O·sX = ±s(OX)`, and so `⟨O sX⟩ = 0` as well.

Now differentiate with respect to `ξ`. The `ξ`-dependence of the action is `∫(ξ/2)B²`, which is the `ξ`-dependent part of `s(Ψ)`: `∂ℒ/∂ξ = s(c̄B/2)`. Therefore

    ∂⟨O⟩/∂ξ = i⟨O ∫d⁴x s(c̄B/2)⟩ = 0

for every BRST-closed `O`. The same argument works for any change of the gauge-fixing fermion, `Ψ → Ψ + δΨ`: the action changes by `s(δΨ)` and closed expectation values do not. Gauge-invariant operators such as `Tr F²` or a Wilson loop are BRST-closed, and so their expectation values, and the S-matrix between physical states, are the same in every gauge. An analogy: an exact term is like a total derivative in an ordinary integral, a quantity whose integral is fixed by its boundary values; adding it changes the integrand everywhere and the integral nowhere.

**Example 9.22** (Z does not depend on ξ or on the gauge condition). In the two-variable Gaussian, use the gauge condition `G = x₂ + γx₁`, so `Δ = 1 + γ` (a constant, Abelian ghost determinant), and the auxiliary `B` with weight `ξ`. After the `B` integral of Example 9.20,

    Z(ξ, γ) = (1 + γ)√(2π/ξ) ∫d²x exp(−(a/2)(x₁ − x₂)² − (x₂ + γx₁)²/(2ξ)).

The quadratic form has determinant `a(1 + γ)²/ξ`, so the Gaussian gives `2π√ξ/(√a|1 + γ|)`, and every `ξ` and `γ` cancels: `Z = (2π)^{3/2}/√a`. The program does the two-dimensional integral by quadrature:

<<OUT 9.22>>

Five gauges, one answer, `(2π)^{3/2}/√2 = 11.13665599`. The ghost factor `1 + γ` and the `B` normalization `√(2π/ξ)` are both needed: drop either and `Z` depends on the gauge. In the BRST language, changing `ξ` or `γ` adds an exact term to the action. At `γ = −1` the condition `x₂ − x₁ = 0` is an orbit rather than a slice, `Δ = 0`, and gauge fixing fails, as at `β = 3π/4` in Example 9.15.

#### Physical States as Cohomology

The Noether charge of BRST symmetry, `Q_B`, generates `s` on fields, `[Q_B, X}= sX` (a commutator or an anticommutator according to the statistics of `X`), and inherits `Q_B² = 0`. The state space of the covariantly quantized theory is large: it contains timelike and longitudinal gluons and ghosts, and its inner product is indefinite, as the quantum field theory book found for the photon in §8.3.1. The physical states are selected by

    Q_B|phys⟩ = 0,    with |phys⟩ ~ |phys⟩ + Q_B|χ⟩.

States annihilated by `Q_B` are *closed*; states of the form `Q_B|χ⟩` are *exact*. Every exact state is closed, since `Q_B²|χ⟩ = 0`. Because `Q_B` is self-adjoint in the indefinite metric, an exact state is orthogonal to every closed state, itself included: `⟨phys|Q_Bχ⟩ = ⟨Q_B phys|χ⟩ = 0`. So adding it changes no inner product and no probability, and the physical Hilbert space is the quotient *closed modulo exact*, the *cohomology* of `Q_B`. For the photon this is the Gupta–Bleuler construction, in which `|ψ⟩` and `|ψ⟩ + |k⟩` are the same state; BRST cohomology is its generalization to interacting non-Abelian theories. Readers who have met differential forms will recognize the pattern of de Rham cohomology: closed forms modulo exact ones, with `d² = 0` playing the role of `Q_B² = 0`.

**Example 9.23** (Physical states as the cohomology of Q). A six-state model captures one gluon momentum. The states are two transverse gluons `T1, T2`, two unphysical gluon states `a, b`, a ghost `c` and an antighost `c̄`. `Q` maps `a → c` and `c̄ → b`. The metric is positive on `T1, T2` and pairs `a` with `b` and `c` with `c̄` off the diagonal, like the light-like pair `n̄, k` of Example 9.24:

<<OUT 9.23>>

`Q² = 0`, and `Q` is self-adjoint in the metric. The full space has two negative-norm directions. The closed states are `T1, T2, b, c` (dimension 4); the exact ones are `b, c` (dimension 2); the cohomology has dimension 2, the two transverse gluons. On the closed subspace the metric has eigenvalues `1, 1, 0, 0`: positive on the transverse states and zero on the exact ones. No negative norm survives, and the null states, being orthogonal to everything closed, can be dropped.

#### The Kugo–Ojima Quartet

Kugo and Ojima (1979) showed how this works in the full theory. At the level of free fields, `sA_μ = ∂_μc` means that `Q_B` maps a gluon state of polarization `ε` to a ghost state with amplitude proportional to `k·ε`. So the gluon whose polarization has `k·ε ≠ 0`, along the light-like vector `n̄` with `k·n̄ ≠ 0`, is mapped to the ghost `c`: this is the state `a` of Example 9.23. And `sc̄ = B ∝ ∂·A` means that the antighost is mapped to the gluon polarized along `k` itself: the state `b`. The four states (`n̄`-gluon, `k`-gluon, `c`, `c̄`) form a *quartet*, in which two are exact and two are not closed. Quartets contribute zero to every unitarity sum: whatever a timelike or longitudinal gluon puts into an intermediate state, a ghost–antighost pair takes out. The S-matrix restricted to the BRST cohomology is unitary on the two transverse polarizations, although the full state space contains negative norms.

The cancellation can be seen in the polarization sum. For a light-like `k`, choose the light-like `n̄` with `k·n̄ = 1` and two transverse polarizations `ε₁, ε₂`. Then

    −g^{μν} = ε₁^με₁^ν + ε₂^με₂^ν − (k^μn̄^ν + n̄^μk^ν)/(k·n̄).

In Feynman gauge a cut gluon line carries `−g^{μν}`, so the unitarity sum contains, besides the physical transverse sum, the `k n̄` term. Contracted with an amplitude `J^μ` it gives `−2Re[(k·J)(n̄·J*)]/(k·n̄)`. In QED `k·J = 0` (the Ward identity) and the term vanishes. For a gluon emitted from a non-Abelian process with another gluon unphysical, `k·J ≠ 0`, and this term is exactly what the ghost contributions cancel.

**Example 9.24** (The polarization sum and what the ghosts must cancel). The program takes `k = 1.3(1, 0.36, 0.48, 0.8)`, builds `n̄` and the transverse pair, verifies the identity, and evaluates both sides for a conserved and a non-conserved random current:

<<OUT 9.24>>

`k` and `n̄` both have zero norm, and their mutual product is 1, the off-diagonal pairing of `a` and `b` in Example 9.23. For a conserved current the covariant sum equals the transverse sum. For a non-conserved one, the difference is `−2.318465`, which matches `−2Re[(k·J)(n̄·J*)]/(k·n̄)` to rounding. Of the unphysical parts of a current (`k·J` and the component along `k`) only the combination `(k·J)(n̄·J*)` survives in the covariant sum, and in Yang–Mills theory that is the piece a ghost loop or a ghost pair in the cut subtracts.

#### Exercises

**Exercise 9.23.** Show that an exact state `Q_B|χ⟩` has zero norm and is orthogonal to every closed state. Which assumption about `Q_B` is used?

<details><summary>Answer</summary>

`⟨ψ|Q_Bχ⟩ = ⟨Q_Bψ|χ⟩ = 0` for closed `|ψ⟩`. Since `Q_B|χ⟩` is itself closed (`Q_B² = 0`), its norm vanishes too. The assumption is that `Q_B` is self-adjoint in the indefinite inner product, which holds because the BRST current is Hermitian with the standard ghost conjugation conventions. Example 9.23 checks both properties in the six-state model.

</details>

**Exercise 9.24.** In Example 9.22, what goes wrong if the ghost factor `1 + γ` is omitted? And if the `B` normalization `√(2π/ξ)` is omitted?

<details><summary>Answer</summary>

Without `1 + γ`, `Z = (2π)^{3/2}/(√a|1 + γ|)` depends on `γ`: the Jacobian of the gauge condition is what makes different slices agree. Without `√(2π/ξ)`, `Z ∝ √ξ` depends on `ξ`: the normalized average over `ω` requires it. Each is the toy model's version of a ghost or of the `B` integral.

</details>

**Exercise 9.25.** For QED, write the BRST transformations and show that `Q_B|phys⟩ = 0` on one-photon states reproduces the Gupta–Bleuler condition `k·ε = 0`.

<details><summary>Answer</summary>

`sA_μ = ∂_μc`, `sc = 0`, `sc̄ = B`, `sψ = iecψ`. Acting on a one-photon state with polarization `ε`, `Q_B` produces a ghost state with amplitude `∝ k·ε`. So `Q_B|ε⟩ = 0` exactly when `k·ε = 0`: the transverse photons and the photon polarized along `k`, the latter exact (`= Q_B|c̄⟩`) and of zero norm.

</details>
