
## 9.3 BRST Symmetry

Gauge fixing destroys gauge invariance on purpose. What replaces it is a global symmetry with an anticommuting parameter, found by Becchi, Rouet and Stora (1976) and independently by Tyutin, which mixes the gauge field with the ghosts. It proves what the Faddeev–Popov recipe promises but does not guarantee: physical results do not depend on the gauge, and negative-norm states never appear in a probability.

### 9.3.1 The BRST Transformation

The transformation is a gauge transformation whose parameter is the ghost. To make it square to zero without the equations of motion, one more field is needed.

#### The Auxiliary Field

Write the gauge-fixing term with the *Nakanishi–Lautrup field* `Bᵃ(x)`:

    ℒ = −¼Fᵃ_μνF^{aμν} + Bᵃ∂^μAᵃ_μ + (ξ/2)BᵃBᵃ + c̄ᵃ(−∂^μD_μ^{ab})cᵇ.

`B` has no kinetic term; its equation `∂·Aᵃ + ξBᵃ = 0` gives `Bᵃ = −∂·Aᵃ/ξ`, and substituting back gives `−(∂·A)²/ξ + (∂·A)²/(2ξ) = −(∂·A)²/(2ξ)`. In the path integral the Gaussian `B` integral reproduces this exactly. At `ξ = 0`, `B` is a Lagrange multiplier imposing `∂·A = 0`. As in mechanics, a constraint can be solved or kept with a multiplier, and the multiplier form keeps the symmetry visible.

**Example 9.18** (Integrating out the auxiliary field B). In Euclidean form, `∫dB exp(−ξB²/2 + iBG)` with `G` standing for `∂·A`; completing the square gives `√(2π/ξ)e^{−G²/(2ξ)}`:

<<OUT 9.18>>

The odd part integrates to zero and the even part is a Gaussian of width `√ξ` in `G`: the averaging over gauges of [§9.2.2](#922-the-faddeevpopov-trick) run backwards.

#### Nilpotency and the Jacobi Identity

With a constant Grassmann `ε`, the BRST transformation is `δX = εsX`:

    sAᵃ_μ = (D_μc)ᵃ,   sψ = igcᵃTᵃψ,   scᵃ = −(g/2)f^{abc}cᵇcᶜ,   sc̄ᵃ = Bᵃ,   sBᵃ = 0.

On `A` and `ψ` it is a gauge transformation with `αᵃ = gεcᵃ`, so `ℒ_YM` and the matter Lagrangian are invariant. `s` is an odd derivation, `s(XY) = (sX)Y ± X(sY)` with `−` for odd `X`, and the rule for `c` makes it *nilpotent*, `s² = 0` on every field. On `c`, `s²cᵃ ∝ f^{abe}f^{ecd}cᵇcᶜcᵈ`, and since the ghosts anticommute only the antisymmetrized coefficient survives, which is the Jacobi sum. On `A`, the one-`f` terms cancel and the two-`f` terms form a Jacobi sum (Exercise 9.19). On `c̄` and `B`, trivially.

Any `s(X)` is then BRST invariant, and the gauge-fixing and ghost terms are of this form:

    s[c̄ᵃ(∂^μAᵃ_μ + ξBᵃ/2)] = Bᵃ(∂^μAᵃ_μ + ξBᵃ/2) − c̄ᵃ∂^μ(D_μc)ᵃ,

the minus sign from moving `s` past `c̄`. So `ℒ = ℒ_YM + s(Ψ)` with the *gauge-fixing fermion* `Ψ = c̄ᵃ(∂·Aᵃ + ξBᵃ/2)`. Geometrically, `c` is a differential `dα` on the gauge group, `sc = −(g/2)fcc` is the group's Maurer–Cartan equation, and `s` acts like the exterior derivative, whose square vanishes as mixed partial derivatives commute.

**Example 9.19** (s² = 0 on the ghosts needs the Jacobi identity). The program represents the `cᵃ` as generators of the module's `Grassmann` algebra, builds `scᵃ`, and applies `s` again term by term, `s(c^{i₁}c^{i₂}) = (sc^{i₁})c^{i₂} − c^{i₁}(sc^{i₂})`; it does the same for a constant field, `sAᵃ = gf^{abc}Aᵇcᶜ`, and for the counterfeit `f` of Example 9.3:

<<OUT 9.19>>

For SU(2) and SU(3) every coefficient of `s²c` and `s²A` vanishes. For the counterfeit, `s²c` has a coefficient 0.075, which the program reproduces independently as `g²/2` times the antisymmetrized `f^{abr}f^{bpq}`. BRST symmetry exists only for genuine Lie algebras.

#### Exercises

**Exercise 9.19.** Show that `s²Aᵃ_μ = 0` follows from the Jacobi identity, and that `s²cᵃ = 0` *is* it.

<details><summary>Answer</summary>

`s²Aᵃ_μ = ∂_μ(scᵃ) + gf^{abc}(D_μc)ᵇcᶜ + gf^{abc}Aᵇ_μ(scᶜ)`. The terms without `A`: `−(g/2)f^{abc}∂_μ(cᵇcᶜ) + gf^{abc}(∂_μcᵇ)cᶜ`, and since `f^{abc}cᵇ∂_μcᶜ = f^{abc}(∂_μcᵇ)cᶜ` (swap the odd factors and relabel `b ↔ c`), they cancel. The terms `g²f^{abc}f^{bde}Aᵈcᵉcᶜ − (g²/2)f^{abc}f^{cde}Aᵇcᵈcᵉ` are antisymmetric in the ghosts and combine into a Jacobi sum. For the ghost, `s²cᵃ = (g²/2)f^{abc}f^{bde}cᵈcᵉcᶜ`, whose coefficient antisymmetrized over `(d, e, c)` is the Jacobi combination.

</details>

**Exercise 9.20.** Check `s²ψ = 0`.

<details><summary>Answer</summary>

`s(igcᵃTᵃψ) = ig(scᵃ)Tᵃψ − igcᵃTᵃ(sψ) = −(ig²/2)f^{abc}cᵇcᶜTᵃψ + g²cᵃcᵇTᵃTᵇψ`. Antisymmetry of `cᵃcᵇ` gives `cᵃcᵇTᵃTᵇ = ½cᵃcᵇ[Tᵃ, Tᵇ] = (i/2)f^{abc}cᵃcᵇTᶜ`, and after relabelling the two terms cancel.

</details>

**Exercise 9.21.** Give `c` ghost number +1, `c̄` −1, and `A`, `ψ`, `B` 0. Show that `s` raises it by 1, and explain why `Ψ` must have ghost number −1.

<details><summary>Answer</summary>

`sA = Dc` (0 → 1), `sc ∝ cc` (1 → 2), `sc̄ = B` (−1 → 0), `sψ ∝ cψ` (0 → 1). A Lagrangian term must have ghost number 0, so `s(Ψ)` requires `Ψ` at −1: one antighost, as in `c̄(∂·A + ξB/2)`.

</details>

### 9.3.2 Gauge Independence and Unitarity

Two consequences make the gauge-fixed theory trustworthy: exact terms cannot change physical answers, and exact states cannot be observed.

#### Exact Terms Do Not Matter

A quantity `sX` is *BRST-exact*; one with `sO = 0` is *BRST-closed*. The change of variables `φ → φ + εsφ` leaves action and measure invariant (the Jacobian is 1 because `f^{aab} = 0`), so `⟨X⟩ = ⟨X + εsX⟩` and

    ⟨sX⟩ = 0,    ⟨O sX⟩ = ±⟨s(OX)⟩ = 0  for closed O.

The `ξ`-dependence of the action is `∂ℒ/∂ξ = B²/2 = s(c̄B/2)`, so `∂⟨O⟩/∂ξ = i⟨O∫s(c̄B/2)⟩ = 0` for every closed `O`. Any change `δΨ` of the gauge-fixing fermion likewise adds `s(δΨ)`. Gauge-invariant operators such as `Tr F²` or a Wilson loop are closed, so their expectation values and the S-matrix between physical states are the same in every gauge. An exact term is like a total derivative: it changes the integrand everywhere and the integral nowhere.

**Example 9.20** (Z does not depend on ξ or on the gauge condition). In the Gaussian toy take `G = x₂ + γx₁`, so `Δ = 1 + γ`, and the auxiliary `B` with weight `ξ`. After the `B` integral,

    Z(ξ, γ) = (1 + γ)√(2π/ξ) ∫d²x exp(−(a/2)(x₁ − x₂)² − (x₂ + γx₁)²/(2ξ)).

The quadratic form has determinant `a(1 + γ)²/ξ`, so every `ξ` and `γ` cancels and `Z = (2π)^{3/2}/√a`. By quadrature:

<<OUT 9.20>>

Five gauges, one answer. Both the ghost factor `1 + γ` and the `B` normalization are needed. At `γ = −1` the condition `x₂ = x₁` is an orbit, `Δ = 0`, and gauge fixing fails, as at `β = 3π/4` in Example 9.13.

#### Physical States as Cohomology

The BRST charge `Q_B` generates `s`, `[Q_B, X} = sX` (commutator or anticommutator by statistics), and `Q_B² = 0`. The covariant state space contains timelike and longitudinal gluons and ghosts, with an indefinite inner product, as §8.3.1 of the quantum field theory book found for the photon. Physical states satisfy

    Q_B|phys⟩ = 0,    with |phys⟩ ~ |phys⟩ + Q_B|χ⟩.

Exact states `Q_B|χ⟩` are closed, and since `Q_B` is self-adjoint in the indefinite metric they are orthogonal to every closed state, themselves included: `⟨phys|Q_Bχ⟩ = ⟨Q_B phys|χ⟩ = 0`. Adding one changes no probability, and the physical space is *closed modulo exact*, the *cohomology* of `Q_B`. For the photon this is Gupta–Bleuler, where `|ψ⟩` and `|ψ⟩ + |k⟩` are the same state. It is the pattern of de Rham cohomology, closed forms modulo exact ones, with `Q_B² = 0` for `d² = 0`.

**Example 9.21** (Physical states as the cohomology of Q). Six states model one gluon momentum: transverse gluons `T1, T2`, unphysical gluons `a, b`, a ghost `c` and an antighost `c̄`, with `Q: a → c, c̄ → b`. The metric pairs `a` with `b` and `c` with `c̄`, like the light-like `n̄` and `k` of Example 9.22:

<<OUT 9.21>>

The full space has two negative-norm directions. Closed states: `T1, T2, b, c`; exact: `b, c`; the cohomology is two-dimensional. On the closed subspace the metric is `1, 1, 0, 0`, positive on the transverse states and zero on the exact ones, which can be dropped.

#### The Kugo–Ojima Quartet

Kugo and Ojima (1979) showed how this works in the full theory. For free fields `sA_μ = ∂_μc`, so `Q_B` maps a gluon of polarization `ε` to a ghost with amplitude `∝ k·ε`: the gluon polarized along the light-like `n̄` (with `k·n̄ ≠ 0`) goes to `c`, the state `a` above. And `sc̄ = B ∝ ∂·A` maps the antighost to the gluon polarized along `k`, the state `b`. These four states form a *quartet* that contributes zero to every unitarity sum: whatever a timelike or longitudinal gluon puts into an intermediate state, a ghost pair takes out. The S-matrix is unitary on the two transverse polarizations although the state space has negative norms.

The polarization sum shows what must cancel. For light-like `k`, with light-like `n̄`, `k·n̄ = 1`, and transverse `ε₁, ε₂`,

    −g^{μν} = ε₁^με₁^ν + ε₂^με₂^ν − (k^μn̄^ν + n̄^μk^ν)/(k·n̄).

A cut gluon line in Feynman gauge carries `−g^{μν}`, so contracted with an amplitude `J^μ` it adds `−2Re[(k·J)(n̄·J*)]/(k·n̄)` to the transverse sum. In QED `k·J = 0`. For a non-Abelian amplitude with another gluon unphysical, `k·J ≠ 0`, and this term is what the ghosts cancel.

**Example 9.22** (The polarization sum and what the ghosts must cancel). With `k = 1.3(1, 0.36, 0.48, 0.8)`:

<<OUT 9.22>>

`k` and `n̄` have zero norm and mutual product 1, the pairing of `a` and `b` in Example 9.21. For a conserved current the sums agree; for a non-conserved one they differ by `−2.318465`, matching `−2Re[(k·J)(n̄·J*)]/(k·n̄)`.

#### Exercises

**Exercise 9.22.** Show that `Q_B|χ⟩` has zero norm and is orthogonal to every closed state. Which property of `Q_B` is used?

<details><summary>Answer</summary>

`⟨ψ|Q_Bχ⟩ = ⟨Q_Bψ|χ⟩ = 0` for closed `ψ`, and `Q_B|χ⟩` is itself closed, so its norm vanishes. The property is self-adjointness in the indefinite metric. Example 9.21 checks both.

</details>

**Exercise 9.23.** In Example 9.20, what goes wrong without the factor `1 + γ`, or without `√(2π/ξ)`?

<details><summary>Answer</summary>

Without `1 + γ`, `Z = (2π)^{3/2}/(√a|1 + γ|)` depends on the slice; without `√(2π/ξ)`, `Z ∝ √ξ`. They are the toy's ghost determinant and `B` integral.

</details>

**Exercise 9.24.** Write the QED BRST transformations and show that `Q_B|phys⟩ = 0` on one-photon states is the Gupta–Bleuler condition `k·ε = 0`.

<details><summary>Answer</summary>

`sA_μ = ∂_μc`, `sc = 0`, `sc̄ = B`, `sψ = iecψ`. `Q_B` maps a photon of polarization `ε` to a ghost with amplitude `∝ k·ε`, so the closed one-photon states have `k·ε = 0`: the transverse photons and the zero-norm photon along `k`, which is exact.

</details>
