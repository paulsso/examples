# Chapter 7 — The Dirac Field

Up to here every field in this book has been a scalar, one number at each point of spacetime. That was enough to build the machinery, from canonical quantization to cross sections. But the electron, the muon, the quarks and the neutrinos have spin ½, and the world is made of them. This chapter builds the quantum field of a spin-½ particle, the *Dirac field*, and finds two deep differences from the scalar. Its components mix under a rotation in a way no vector does: a rotation by `2π` multiplies the field by `−1`. And it cannot be quantized with commutators. The attempt produces a Hamiltonian with no lowest state, and the cure, anticommutators, brings the Pauli exclusion principle with it.

The reader has met the Dirac equation as a one-particle wave equation in the advanced quantum mechanics book, Chapter 12. There it delivered spin, `g = 2` and the fine structure of hydrogen, and then ran into negative-energy states it could not explain (that book's §12.4). Here the same equation becomes the field equation of a classical field, which is then quantized as the scalar field was in [Chapter 3](03-canonical-quantization.md). The negative-energy solutions become antiparticles with positive energy, and Dirac's sea disappears into the definition of the vacuum. The chapter ends with a six-mode Dirac field whose 64 states are diagonalized exactly, so that the sea, the holes and the failure of commutators can be seen in numbers.

After this chapter you will be able to build the spinor representation of the Lorentz group, use the spinors `u` and `v`, apply the spin sums and trace theorems on which every QED calculation of [Chapter 9](09-qed-tree-level.md) to [Chapter 11](11-running-alpha.md) rests, use charge conjugation, parity and chirality, and quantize the Dirac field. [Chapter 8](08-photons.md) does the same for the photon, and [Chapter 9](09-qed-tree-level.md) couples the two.

**Conventions.** Natural units `ħ = c = 1`, metric `g = diag(+1, −1, −1, −1)`. The gamma matrices are in the *Dirac representation* unless stated, `γ⁰ = diag(1, 1, −1, −1)`, `γ^i = [[0, σ_i], [−σ_i, 0]]` in 2×2 blocks; the *Weyl* (chiral) representation is used where chirality matters. `γ⁵ = iγ⁰γ¹γ²γ³` and `ε^{0123} = +1`, so that `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}`. Spinors are normalized to `ū u = 2m`, `v̄ v = −2m`, equivalently `u†u = v†v = 2E`; the mode operators obey `{a_p^r, a_q^{s†}} = (2π)³δ³(p − q)δ^{rs}`, and one-particle states are `|p, s⟩ = √(2E_p) a_p^{s†}|0⟩`, as for the scalar field of [§3.3.1](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states). Momenta and masses in the examples are in GeV; the test momentum is `p = (0.3, −0.7, 1.1)` GeV with `m = 0.8` GeV. The program `book/examples/ch07.py` prints and checks every number below with the module `qft.py`; the notebook `notebooks/ch07-dirac-field.ipynb` draws the figures described in words.

## 7.1 Spinors and the Lorentz Group

A field is defined by how it transforms. A scalar does not change; a vector field such as `A^μ` mixes its components with the matrix `Λ` that moves the coordinates. A spin-½ field needs a new rule, and the gamma matrices supply it.

### 7.1.1 The Clifford Algebra and Its Representations

The Dirac equation is first order in time and in space. That single demand fixes an algebra of four matrices, and everything in this chapter grows out of it.

#### From the Dirac Equation to the Clifford Algebra

Dirac looked for an equation `(iγ^μ∂_μ − m)ψ = 0` whose solutions also obey the Klein–Gordon equation, so that every plane wave has `E² = p² + m²`. Multiply it by `(iγ^ν∂_ν + m)`:

    (iγ^ν∂_ν + m)(iγ^μ∂_μ − m)ψ = −(γ^νγ^μ∂_ν∂_μ + m²)ψ = 0.

Derivatives commute, so only the symmetric part `½{γ^ν, γ^μ}` survives the double sum, and the result is the Klein–Gordon operator `−(∂² + m²)` exactly when

    {γ^μ, γ^ν} = γ^μγ^ν + γ^νγ^μ = 2g^{μν} · 1.

This is the *Clifford algebra*: `(γ⁰)² = 1`, `(γ^i)² = −1`, and different gammas anticommute. Numbers cannot do this, so the `γ^μ` are matrices and `ψ` is a column of components, a *spinor*. The advanced quantum mechanics book (§12.2.1) showed that 2×2 matrices are too small, and the smallest choice is 4×4.

The algebra fixes the matrices only up to a change of basis, `γ^μ → Uγ^μU†`. The Dirac representation makes `γ⁰` diagonal, which separates the large and small components of a slow particle; the Weyl representation, `γ⁰ = [[0, 1], [1, 0]]` with the same `γ^i`, makes `γ⁵` diagonal and separates left- from right-handed parts. Choosing a representation is like choosing axes in a room: the furniture, the algebra, stays put.

**Example 7.1** (The Clifford algebra in two representations). `dirac_gamma_matrices("dirac")` and `dirac_gamma_matrices("weyl")` return the four matrices as an array of shape `(4, 4, 4)`. The program forms all sixteen anticommutators in each representation, checks that `γ⁰` is Hermitian and the `γ^i` anti-Hermitian, and checks that `U = [[1, −1], [1, 1]]/√2` carries one representation into the other:

@@OUT 7.1@@

Every entry is 0, ±1 or ±i, so the algebra holds exactly. The squares are `+1, −1, −1, −1`: the gammas are matrix square roots of the metric.

#### γ⁵ and Chirality

The product of all four gammas gives a fifth matrix, `γ⁵ = iγ⁰γ¹γ²γ³`. Moving any `γ^μ` through it, `γ^μ` anticommutes with the three factors that differ from it and commutes with one, so `γ^μγ⁵ = −γ⁵γ^μ`. Squaring, the eight factors pair off after six swaps, and `(γ⁵)² = i²(γ⁰)²(γ¹)²(γ²)²(γ³)² = (−1)(+1)(−1)³ = 1`; the factor `i` makes `γ⁵` Hermitian. A Hermitian matrix that squares to one has eigenvalues `±1`, and its two eigenspaces define the *chirality* (handedness) of a spinor, with projectors

    P_L = (1 − γ⁵)/2,     P_R = (1 + γ⁵)/2.

Chirality is what the weak interaction cares about: only left-handed electrons and neutrinos feel the W boson. For a massless particle it coincides with helicity, the spin along the motion ([§7.2.2](#722-plane-wave-spinors-u-and-v)).

**Example 7.2** (γ⁵ and the chiral projectors). `dirac_gamma5(representation)` multiplies the four gammas. The program checks its properties in both representations, the projectors, and the identity `P_Lγ^μ = γ^μP_R`, which follows from `γ^μγ⁵ = −γ⁵γ^μ`:

@@OUT 7.2@@

In the Weyl representation `γ⁵ = diag(−1, −1, 1, 1)`: a spinor is a left-handed two-component spinor stacked on a right-handed one. The rule `P_Lγ^μ = γ^μP_R` says that a gamma matrix flips chirality, which is why a vector current couples left to left and a mass term left to right (Example 7.23).

#### Slashed Vectors and Hermiticity

Contracting a four-vector with the gammas is common enough to get Feynman's *slash*, `p̸ = γ^μp_μ = p⁰γ⁰ − p·γ`. The Clifford algebra gives `p̸p̸ = ½p_μp_ν{γ^μ, γ^ν} = p²`: the slash is a matrix square root of the invariant length, and on shell `p̸² = m²`. Read backwards, `(p̸ − m)(p̸ + m) = p² − m² = 0` on shell, so `p̸ − m` has a null space, and the spinors live in it. Hermitian conjugation also has a compact form: `γ⁰` is Hermitian and the `γ^i` anti-Hermitian, which together say `γ^μ† = γ⁰γ^μγ⁰`.

**Example 7.3** (Slashed vectors). `feynman_slash(p)` builds `p⁰γ⁰ − p¹γ¹ − p²γ² − p³γ³`. For the test momentum `E = √(0.64 + 0.09 + 0.49 + 1.21) = √2.43`. The program also uses the off-shell vector `q = (2, 0.4, 0.1, −1.3)`, with `p·q = 2E − (0.12 − 0.07 − 1.43) = 2E + 1.38`:

@@OUT 7.3@@

`p̸p̸` is `m² = 0.64` times the identity, and `p̸q̸ + q̸p̸ = 2p·q`. These two identities do most of the work in trace calculations.

#### Exercises

**Exercise 7.1.** Show that `p̸q̸ + q̸p̸ = 2p·q` for any two four-vectors, and deduce that `p̸q̸ = −q̸p̸` when `p·q = 0`.

<details><summary>Answer</summary>

`p̸q̸ + q̸p̸ = p_μq_ν(γ^μγ^ν + γ^νγ^μ) = p_μq_ν 2g^{μν} = 2p·q`; if `p·q = 0` the anticommutator vanishes. Example 7.3 checks the identity for `p·q = 4.497691`.

</details>

**Exercise 7.2.** Show that the sixteen matrices `1`, `γ^μ`, `σ^{μν} = (i/2)[γ^μ, γ^ν]` (μ < ν), `γ^μγ⁵`, `γ⁵` are linearly independent, so that they span all 4×4 matrices. Use the inner product `Tr(A†B)`.

<details><summary>Answer</summary>

Each of the sixteen is a phase times a product of distinct gammas, and each is unitary, so `Tr(A†A) = 4`. For two different ones, `A†B` is, up to a phase, a product of distinct gammas that is not the identity, and its trace vanishes (by the trace theorems of [§7.3.1](#731-the-trace-theorems)). So the Gram matrix is four times the 16×16 identity, and sixteen orthogonal non-zero matrices are independent; the space of 4×4 matrices has dimension 16, so they span it. The program finds rank 16 and the Gram matrix `4 × 1`.

</details>

### 7.1.2 The Spinor Representation of the Lorentz Group

If `ψ` is to be a relativistic field, there must be a rule `ψ'(x') = S(Λ)ψ(x)` under which the Dirac equation holds in every frame.

#### The Generators S^{μν}

A Lorentz transformation near the identity is `Λ^μ_ν = δ^μ_ν + ω^μ_ν`, with `ω_{μν} = −ω_{νμ}`: three rotation angles `ω_{ij}` and three rapidities `ω_{0i}`. The boosts and rotations of [§1.2.2](01-why-fields.md#122-boosts-and-rapidity) and [§1.2.3](01-why-fields.md#123-rotations-and-the-thomaswigner-rotation) are exponentials of such `ω`; the module's `vector_transformation(omega)` computes `Λ = exp(ω^μ_ν)` with `ω^μ_ν = g^{μρ}ω_{ρν}`. For spinors, define

    S^{μν} = (i/4)[γ^μ, γ^ν],     S(Λ) = exp(−(i/2)ω_{μν}S^{μν}).

Two facts make this work, both consequences of the Clifford algebra. The six `S^{μν}` obey the commutation relations of the Lorentz group,

    [S^{μν}, S^{ρσ}] = i(g^{νρ}S^{μσ} − g^{μρ}S^{νσ} − g^{νσ}S^{μρ} + g^{μσ}S^{νρ}),

the same as the vector generators, so `S(Λ)` multiplies like `Λ` (up to the sign of [§7.1.3](#713-rotations-by-2π-and-double-valuedness)). And the gammas behave as a vector under commutation, `[γ^μ, S^{ρσ}] = (J^{ρσ})^μ_ν γ^ν`, with the vector generators `(J^{ρσ})^μ_ν = i(g^{ρμ}δ^σ_ν − g^{σμ}δ^ρ_ν)`.

The generators come in two kinds. The rotation generators are the spin matrices, `S^{ij} = ½ε^{ijk}Σ^k` with `Σ^k = diag(σ_k, σ_k)`, and they are Hermitian. The boost generators are `S^{0i} = (i/2)γ⁰γ^i = (i/2)α_i`, where `α_i = γ⁰γ^i` are the Hermitian matrices of Dirac's Hamiltonian `α·p + βm`; so the boost generators are anti-Hermitian.

**Example 7.4** (The generators obey the Lorentz algebra). `spinor_lorentz_generators()` returns all `S^{μν}` as an array of shape `(4, 4, 4, 4)`. The program checks the commutation relations for all 256 index combinations, identifies the rotation and boost generators, and checks the vector property of `γ^μ`:

@@OUT 7.4@@

The algebra closes exactly. The anti-Hermitian boost generators announce that `S(Λ)` will not be unitary.

#### Finite Transformations and Covariance

Exponentiating `[γ^μ, S^{ρσ}]` gives `S(Λ)⁻¹γ^μS(Λ) = Λ^μ_ν γ^ν`: sandwiched between spinor transformations, the gammas rotate like a four-vector. With it the Dirac equation is covariant. Let `ψ'(x) = Sψ(Λ⁻¹x)`; the derivative of the argument brings out `(Λ⁻¹)^ν_μ`, and

    (iγ^μ∂_μ − m)ψ'(x) = S(iS⁻¹γ^μS(Λ⁻¹)^ν_μ∂_ν − m)ψ = S(iΛ^μ_ργ^ρ(Λ⁻¹)^ν_μ∂_ν − m)ψ = S(iγ^ν∂_ν − m)ψ = 0,

with `ψ` evaluated at `Λ⁻¹x`. The matrix `S` on the spinor index exactly undoes the change of the derivatives.

For a boost of rapidity `η` along `x`, `ω_{01} = −ω_{10} = η`, and `S = exp(−iηS^{01}) = exp(ηα_x/2)`. Since `α_x² = 1`, the series splits into even and odd powers, `S = cosh(η/2) + α_x sinh(η/2)`, while the vector has `cosh η` and `sinh η`. The spinor turns through half the "angle" of the vector: the half-angles that make a `2π` rotation produce `−1` are already here.

**Example 7.5** (A boost of rapidity 0.7: covariance and the boosted spinor). `spinor_transformation(omega)` exponentiates `−(i/2)ω_{μν}S^{μν}` with `scipy.linalg.expm`. The program compares `S⁻¹γ^μS` with the closed-form `Λ`, and boosts the rest spinor of mass 0.8 GeV, `u(0, s) = √(2m)(χ_s, 0)`:

@@OUT 7.5@@

The boosted rest spinor is exactly `dirac_spinor_u` at `p = m sinh η = 0.606867` GeV: the plane-wave spinors of [§7.2.2](#722-plane-wave-spinors-u-and-v) are rest spinors seen from a moving frame.

#### Not Unitary, Yet ψ̄ψ Is Invariant

Rotations are unitary, but `S = exp(ηα_x/2)` is Hermitian, and `S†S = S² = cosh η + α_x sinh η ≠ 1`. This is unavoidable: the Lorentz group is non-compact (rapidities run to infinity), and a non-compact simple group has no faithful finite-dimensional unitary representation. Unitarity belongs to the Hilbert space of states; `S` acts only on the spinor index.

The price is that `ψ†ψ` is not invariant. The invariant uses the *Dirac adjoint* `ψ̄ = ψ†γ⁰`, because

    S†γ⁰S = γ⁰,   equivalently   γ⁰S†γ⁰ = S⁻¹.

`γ⁰` commutes with the rotation generators and anticommutes with `α_i`, so moving it through `S†` flips the sign of `η` and produces `S⁻¹`. Then `ψ̄ → ψ̄S⁻¹`, `ψ̄ψ` is a scalar, and `ψ̄γ^μψ → ψ̄S⁻¹γ^μSψ = Λ^μ_ν ψ̄γ^νψ` is a vector. An analogy: `ψ†ψ` is a length measured with a ruler at rest, which changes from frame to frame; `ψ̄ψ` is the proper length.

**Example 7.6** (Not unitary, yet ψ̄ψ is invariant). For the same boost, the program measures how far `S` is from unitary, checks `S†γ⁰S = γ⁰`, and compares the two bilinears of the rest spinor before and after the boost:

@@OUT 7.6@@

The largest entry of `S†S − 1` is exactly `sinh 0.7`, the off-diagonal entry of `cosh η + α_x sinh η`. The scalar `ūu = 2m = 1.6` is unchanged, while `u†u` grows from `2m` to `2m cosh η = 2E`: it is the time component of the vector `ūγ^μu`, and it grows like an energy.

#### Exercises

**Exercise 7.3.** Show from `γ^μ† = γ⁰γ^μγ⁰` that `S^{ij}` is Hermitian and `S^{0i}` anti-Hermitian.

<details><summary>Answer</summary>

`(S^{μν})† = −(i/4)[γ^ν†, γ^μ†] = (i/4)[γ^μ†, γ^ν†] = γ⁰S^{μν}γ⁰`. `γ⁰` anticommutes with both `γ^i` and `γ^j`, so it commutes with `[γ^i, γ^j]` and `(S^{ij})† = S^{ij}`; it commutes with `γ⁰` and anticommutes with `γ^i`, so it anticommutes with `[γ⁰, γ^i]` and `(S^{0i})† = −S^{0i}`.

</details>

**Exercise 7.4.** Show that `S = cosh(η/2) + α_x sinh(η/2)` for a boost along `x`, and find the diagonal entries of `S†S − 1` at `η = 0.7`. Why is the largest entry `sinh η` rather than `cosh η − 1`?

<details><summary>Answer</summary>

`S = exp(ηα_x/2)` and `α_x² = 1` separates even powers (`cosh`) from odd ones (`sinh`). Then `S†S = S² = cosh η + α_x sinh η`. `α_x` is off-diagonal, so the diagonal of `S†S − 1` is `cosh 0.7 − 1 = 0.255169` and the off-diagonal entries are `sinh 0.7 = 0.758584`. Since `sinh η − (cosh η − 1) = 1 − e^{−η} > 0`, the off-diagonal entry is the largest.

</details>

### 7.1.3 Rotations by 2π and Double-Valuedness

A rotation by `2π` is the identity on every vector. The spinor matrix disagrees, and the disagreement is physical.

#### A Spinor Needs 4π

For a rotation by `θ` about `z`, `ω_{12} = −ω_{21} = θ` and `S = exp(−iθS^{12}) = exp(−iθΣ_z/2)`. Since `Σ_z` is diagonal with entries `±1`,

    S(θ) = cos(θ/2) − iΣ_z sin(θ/2) = diag(e^{−iθ/2}, e^{iθ/2}, e^{−iθ/2}, e^{iθ/2}),

while the vector matrix has `cos θ` and `sin θ`. At `θ = 2π`, `S = −1` while `Λ = +1`; only at `4π` does the spinor come back. The quantum mechanics book found this sign for Pauli spinors (its §8.4.3), and the advanced quantum mechanics book for the Dirac Hamiltonian (its §12.2.3). The reason is that the spinor matrices are built from `SL(2, ℂ)`, the complex 2×2 matrices of unit determinant (in the Weyl representation a matrix `A` acts on the left-handed block and `(A†)⁻¹` on the right-handed one), and `SL(2, ℂ)` covers the Lorentz group twice: `S` and `−S` give the same `Λ`. In Dirac's belt trick, a belt twisted through one full turn cannot be untangled with its ends held fixed, but one twisted through two turns can: the buckle's orientation is `Λ`, and the belt, like `S`, remembers how the buckle got there.

**Example 7.7** (A spinor needs 4π). The program tabulates the first diagonal entries of `S(θ)` from `spinor_transformation` and of `Λ(θ)` from `vector_transformation`, and checks the full matrices at `2π` and `4π`:

@@OUT 7.7@@

`S₁₁ = e^{−iθ/2}` goes once around the unit circle while `θ` goes to `4π`; `Λ¹₁ = cos θ` goes around twice.

#### When the Sign Can Be Seen

Every observable is bilinear in the field, `ψ̄ψ`, `ψ̄γ^μψ`, `ψ†hψ`, so a sign multiplying `ψ` cancels: a `2π` rotation of the *whole* system is unobservable, and the double-valuedness is no contradiction. The sign shows when one part of a superposition is rotated and the other is not. A neutron beam split in two, with one half precessing in a magnetic field, recombines with intensity `|ψ + S(θ)ψ|²`. Rauch and collaborators and Werner and collaborators did this in 1975, and the interference pattern repeats with period `4π`, not `2π`.

**Example 7.8** (Interference between a rotated and an unrotated spinor). The program adds the rest spinor `u(0, 0)` to its rotated copy and compares the normalized intensity with `(1 + cos(θ/2))/2`, which follows from `S(θ)u = e^{−iθ/2}u`; then it checks that the bilinears of a boosted spinor survive a `2π` rotation:

@@OUT 7.8@@

At `θ = 2π` the two halves cancel completely, where vectors would have added; at `4π` the intensity is back to 1. The bilinears are blind to the sign.

#### Exercises

**Exercise 7.5.** Derive `S(θ) = cos(θ/2) − iΣ_z sin(θ/2)` and evaluate it at `θ = π`.

<details><summary>Answer</summary>

`S = exp(−iθΣ_z/2)` with `Σ_z² = 1`: even powers sum to `cos(θ/2)`, odd ones to `−iΣ_z sin(θ/2)`. At `θ = π`, `S = −iΣ_z`, which squares to `−1` as half of `S(2π)` must. The program checks `S(π) = −iΣ_z`.

</details>

**Exercise 7.6.** If physics cannot see the sign of a `2π` rotation of the whole system, why can it not simply be removed by choosing `−S` whenever `S(2π)` appears?

<details><summary>Answer</summary>

The choice must be continuous along any path of rotations and compatible with composition, `S(R₁)S(R₂) = S(R₁R₂)`. Following the rotation about `z` continuously from `θ = 0`, where `S = 1`, to `2π` ends at `S = −1`; no continuous choice can end at `+1`. The sign is an obstruction of topology (the rotation group is not simply connected), not a bookkeeping convention, and Example 7.8 shows it is observable.

</details>
