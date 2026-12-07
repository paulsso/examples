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

```text
--- Example 7.1: The Clifford algebra in two representations
dirac: 16 anticommutators, max |{g^mu, g^nu} - 2 g^mu nu| = < 1e-13; g^0 Hermitian, g^i anti-Hermitian: True
weyl : 16 anticommutators, max |{g^mu, g^nu} - 2 g^mu nu| = < 1e-13; g^0 Hermitian, g^i anti-Hermitian: True
(g^0)^2, (g^1)^2, (g^2)^2, (g^3)^2 = +1, -1, -1, -1 (x 1)
U = [[1, -1], [1, 1]]/sqrt2 maps the Dirac gammas to the Weyl gammas: max dev < 1e-13
```

Every entry is 0, ±1 or ±i, so the algebra holds exactly. The squares are `+1, −1, −1, −1`: the gammas are matrix square roots of the metric.

#### γ⁵ and Chirality

The product of all four gammas gives a fifth matrix, `γ⁵ = iγ⁰γ¹γ²γ³`. Moving any `γ^μ` through it, `γ^μ` anticommutes with the three factors that differ from it and commutes with one, so `γ^μγ⁵ = −γ⁵γ^μ`. Squaring, the eight factors pair off after six swaps, and `(γ⁵)² = i²(γ⁰)²(γ¹)²(γ²)²(γ³)² = (−1)(+1)(−1)³ = 1`; the factor `i` makes `γ⁵` Hermitian. A Hermitian matrix that squares to one has eigenvalues `±1`, and its two eigenspaces define the *chirality* (handedness) of a spinor, with projectors

    P_L = (1 − γ⁵)/2,     P_R = (1 + γ⁵)/2.

Chirality is what the weak interaction cares about: only left-handed electrons and neutrinos feel the W boson. For a massless particle it coincides with helicity, the spin along the motion ([§7.2.2](#722-plane-wave-spinors-u-and-v)).

**Example 7.2** (γ⁵ and the chiral projectors). `dirac_gamma5(representation)` multiplies the four gammas. The program checks its properties in both representations, the projectors, and the identity `P_Lγ^μ = γ^μP_R`, which follows from `γ^μγ⁵ = −γ⁵γ^μ`:

```text
--- Example 7.2: gamma5 and the chiral projectors
dirac: g5 Hermitian True, g5^2 = 1 True, max |{g5, g^mu}| = < 1e-13, Tr g5 = 0
weyl : g5 Hermitian True, g5^2 = 1 True, max |{g5, g^mu}| = < 1e-13, Tr g5 = 0
g5 (Dirac) = [[0, 1], [1, 0]]: True   g5 (Weyl) = diag(-1, -1, 1, 1)
P_L = (1 - g5)/2, P_R = (1 + g5)/2: P_L^2 = P_L True, P_R^2 = P_R True, P_L P_R = 0 True, P_L + P_R = 1 True, rank 2 + 2
P_L g^mu = g^mu P_R for all mu: max dev < 1e-13
```

In the Weyl representation `γ⁵ = diag(−1, −1, 1, 1)`: a spinor is a left-handed two-component spinor stacked on a right-handed one. The rule `P_Lγ^μ = γ^μP_R` says that a gamma matrix flips chirality, which is why a vector current couples left to left and a mass term left to right (Example 7.23).

#### Slashed Vectors and Hermiticity

Contracting a four-vector with the gammas is common enough to get Feynman's *slash*, `p̸ = γ^μp_μ = p⁰γ⁰ − p·γ`. The Clifford algebra gives `p̸p̸ = ½p_μp_ν{γ^μ, γ^ν} = p²`: the slash is a matrix square root of the invariant length, and on shell `p̸² = m²`. Read backwards, `(p̸ − m)(p̸ + m) = p² − m² = 0` on shell, so `p̸ − m` has a null space, and the spinors live in it. Hermitian conjugation also has a compact form: `γ⁰` is Hermitian and the `γ^i` anti-Hermitian, which together say `γ^μ† = γ⁰γ^μγ⁰`.

**Example 7.3** (Slashed vectors). `feynman_slash(p)` builds `p⁰γ⁰ − p¹γ¹ − p²γ² − p³γ³`. For the test momentum `E = √(0.64 + 0.09 + 0.49 + 1.21) = √2.43`. The program also uses the off-shell vector `q = (2, 0.4, 0.1, −1.3)`, with `p·q = 2E − (0.12 − 0.07 − 1.43) = 2E + 1.38`:

```text
--- Example 7.3: Slashed vectors
p = (E, 0.3, -0.7, 1.1) GeV, m = 0.8 GeV, E = sqrt(m^2 + p^2) = 1.558846 GeV
pslash pslash = 0.640000 x 1 (max off-identity < 1e-13); p.p = m^2 = 0.640000
q = (2, 0.4, 0.1, -1.3): pslash qslash + qslash pslash = 2 p.q x 1 with p.q = 4.497691: True
g^mu^dag = g^0 g^mu g^0: max dev < 1e-13;  pslash^dag = g^0 pslash g^0: True
```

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

```text
--- Example 7.4: The generators S^{mu nu} obey the Lorentz algebra
[S^mn, S^rs] = i(g^nr S^ms - g^mr S^ns - g^ns S^mr + g^ms S^nr): 256 combinations, max dev < 1e-13
S^12, S^23, S^31 = Sigma_z/2, Sigma_x/2, Sigma_y/2: True;  S^0i = (i/2) alpha_i: True
S^ij Hermitian (max dev < 1e-13), S^0i anti-Hermitian (max dev < 1e-13)
[g^mu, S^rs] = (J^rs)^mu_nu g^nu (64 combinations): max dev < 1e-13
```

The algebra closes exactly. The anti-Hermitian boost generators announce that `S(Λ)` will not be unitary.

#### Finite Transformations and Covariance

Exponentiating `[γ^μ, S^{ρσ}]` gives `S(Λ)⁻¹γ^μS(Λ) = Λ^μ_ν γ^ν`: sandwiched between spinor transformations, the gammas rotate like a four-vector. With it the Dirac equation is covariant. Let `ψ'(x) = Sψ(Λ⁻¹x)`; the derivative of the argument brings out `(Λ⁻¹)^ν_μ`, and

    (iγ^μ∂_μ − m)ψ'(x) = S(iS⁻¹γ^μS(Λ⁻¹)^ν_μ∂_ν − m)ψ = S(iΛ^μ_ργ^ρ(Λ⁻¹)^ν_μ∂_ν − m)ψ = S(iγ^ν∂_ν − m)ψ = 0,

with `ψ` evaluated at `Λ⁻¹x`. The matrix `S` on the spinor index exactly undoes the change of the derivatives.

For a boost of rapidity `η` along `x`, `ω_{01} = −ω_{10} = η`, and `S = exp(−iηS^{01}) = exp(ηα_x/2)`. Since `α_x² = 1`, the series splits into even and odd powers, `S = cosh(η/2) + α_x sinh(η/2)`, while the vector has `cosh η` and `sinh η`. The spinor turns through half the "angle" of the vector: the half-angles that make a `2π` rotation produce `−1` are already here.

**Example 7.5** (A boost of rapidity 0.7: covariance and the boosted spinor). `spinor_transformation(omega)` exponentiates `−(i/2)ω_{μν}S^{μν}` with `scipy.linalg.expm`. The program compares `S⁻¹γ^μS` with the closed-form `Λ`, and boosts the rest spinor of mass 0.8 GeV, `u(0, s) = √(2m)(χ_s, 0)`:

```text
--- Example 7.5: A boost of rapidity 0.7: covariance and the boosted spinor
Lambda (closed form): cosh 0.7 = 1.255169, sinh 0.7 = 0.758584; exp(omega) agrees: True
max |S^-1 g^mu S - Lambda^mu_nu g^nu| = < 1e-13
rest momentum boosted: p = (1.004135, 0.606867, 0, 0) = m(cosh, sinh)
max |S u(rest, s) - u(Lambda p, s)| over both spins = < 1e-13
S = cosh(eta/2) + alpha_x sinh(eta/2): True
```

The boosted rest spinor is exactly `dirac_spinor_u` at `p = m sinh η = 0.606867` GeV: the plane-wave spinors of [§7.2.2](#722-plane-wave-spinors-u-and-v) are rest spinors seen from a moving frame.

#### Not Unitary, Yet ψ̄ψ Is Invariant

Rotations are unitary, but `S = exp(ηα_x/2)` is Hermitian, and `S†S = S² = cosh η + α_x sinh η ≠ 1`. This is unavoidable: the Lorentz group is non-compact (rapidities run to infinity), and a non-compact simple group has no faithful finite-dimensional unitary representation. Unitarity belongs to the Hilbert space of states; `S` acts only on the spinor index.

The price is that `ψ†ψ` is not invariant. The invariant uses the *Dirac adjoint* `ψ̄ = ψ†γ⁰`, because

    S†γ⁰S = γ⁰,   equivalently   γ⁰S†γ⁰ = S⁻¹.

`γ⁰` commutes with the rotation generators and anticommutes with `α_i`, so moving it through `S†` flips the sign of `η` and produces `S⁻¹`. Then `ψ̄ → ψ̄S⁻¹`, `ψ̄ψ` is a scalar, and `ψ̄γ^μψ → ψ̄S⁻¹γ^μSψ = Λ^μ_ν ψ̄γ^νψ` is a vector. An analogy: `ψ†ψ` is a length measured with a ruler at rest, which changes from frame to frame; `ψ̄ψ` is the proper length.

**Example 7.6** (Not unitary, yet ψ̄ψ is invariant). For the same boost, the program measures how far `S` is from unitary, checks `S†γ⁰S = γ⁰`, and compares the two bilinears of the rest spinor before and after the boost:

```text
--- Example 7.6: Not unitary, yet psibar psi is invariant
max |S^dag S - 1| = 0.7585837018;  sinh 0.7 = 0.7585837018
max |S^dag g^0 S - g^0| = < 1e-13
rest spinor: ubar u = 1.600000, u^dag u = 1.600000
boosted:     ubar u = 1.600000, u^dag u = 2.008270 = 2m cosh 0.7 = 2.008270
```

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

```text
--- Example 7.7: A spinor needs 4 pi
  theta/pi   S_11 (spinor)          Lambda^1_1 (vector)
   0.0       +1.000000 +0.000000i    +1.000000
   0.5       +0.707107 -0.707107i    +0.000000
   1.0       +0.000000 -1.000000i    -1.000000
   1.5       -0.707107 -0.707107i    +0.000000
   2.0       -1.000000 +0.000000i    +1.000000
   3.0       +0.000000 +1.000000i    -1.000000
   4.0       +1.000000 +0.000000i    +1.000000
theta = 2 pi: S = -1 True, Lambda = +1 True;  theta = 4 pi: S = +1 True
```

`S₁₁ = e^{−iθ/2}` goes once around the unit circle while `θ` goes to `4π`; `Λ¹₁ = cos θ` goes around twice.

#### When the Sign Can Be Seen

Every observable is bilinear in the field, `ψ̄ψ`, `ψ̄γ^μψ`, `ψ†hψ`, so a sign multiplying `ψ` cancels: a `2π` rotation of the *whole* system is unobservable, and the double-valuedness is no contradiction. The sign shows when one part of a superposition is rotated and the other is not. A neutron beam split in two, with one half precessing in a magnetic field, recombines with intensity `|ψ + S(θ)ψ|²`. Rauch and collaborators and Werner and collaborators did this in 1975, and the interference pattern repeats with period `4π`, not `2π`.

**Example 7.8** (Interference between a rotated and an unrotated spinor). The program adds the rest spinor `u(0, 0)` to its rotated copy and compares the normalized intensity with `(1 + cos(θ/2))/2`, which follows from `S(θ)u = e^{−iθ/2}u`; then it checks that the bilinears of a boosted spinor survive a `2π` rotation:

```text
--- Example 7.8: Interference between a rotated and an unrotated spinor
  theta/pi   |u + S(theta) u|^2 / |2u|^2   (1 + cos(theta/2))/2
     0       1.000000                        1.000000
     1       0.500000                        0.500000
     2       0.000000                        0.000000
     3       0.500000                        0.500000
     4       1.000000                        1.000000
bilinears after 2 pi: psibar psi 1.600000, psibar g^mu psi unchanged: True
```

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

## 7.2 The Dirac Lagrangian and Its Plane Waves

With the transformation law in hand, the Dirac field is treated like the scalar field of [Chapter 2](02-classical-fields.md): a Lagrangian, its field equation, Hamiltonian and conserved current, and then the classical solutions in which the quantum field will be expanded.

### 7.2.1 The Lagrangian and the Hamiltonian

The Lagrangian is the simplest Lorentz scalar that is first order in derivatives and quadratic in the field.

#### The Lagrangian and the Field Equation

[§7.1.2](#712-the-spinor-representation-of-the-lorentz-group) offers two scalars, `ψ̄ψ` and `ψ̄γ^μ∂_μψ`. The Dirac Lagrangian density combines them:

    ℒ = ψ̄(iγ^μ∂_μ − m)ψ = ψ̄(i∂̸ − m)ψ.

Treat `ψ` and `ψ̄` as independent, as `φ` and `φ*` were for the complex scalar of [§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field). `ℒ` contains no derivative of `ψ̄`, so its Euler–Lagrange equation is `∂ℒ/∂ψ̄ = 0`, which is the Dirac equation `(i∂̸ − m)ψ = 0`. Varying `ψ` gives the adjoint equation `i∂_μψ̄γ^μ + mψ̄ = 0`, the Hermitian conjugate of the first multiplied by `γ⁰`. Unlike the scalar case, the equation is first order, and `ℒ` vanishes on every solution, being `ψ̄` times the field equation.

**Example 7.9** (The field equation from the Lagrangian). For `ψ = u(p, s)e^{−ip·x}`, `i∂̸` becomes `p̸` and the equation is `(p̸ − m)u = 0`; for `ψ = v(p, s)e^{+ip·x}` it is `(p̸ + m)v = 0`. The program checks both, evaluates `ℒ` on shell and with the energy shifted by 0.1 GeV, and applies `iγ^μ∂_μ − m` to the plane wave by central differences with step `h = 10⁻⁴`:

```text
--- Example 7.9: The field equation from the Lagrangian
max |(pslash - m) u| = < 1e-13,  max |(pslash + m) v| = < 1e-13
on shell: L = ubar (pslash - m) u = 3.0e-16
off shell (E -> E + 0.1): ubar (pslash' - m) u = 0.311769 = 0.1 u^dag u = 0.311769
finite differences, h = 1e-4: max |(i g^mu d_mu - m) psi| = 7.8e-09 (O(h^2))
```

On shell `ℒ` vanishes. Off shell it is `ūγ⁰u δE = u†u δE = 2E δE`: the Lagrangian measures how far the wave is from its equation. The finite-difference residual is `O(h²)`.

#### Canonical Momentum and the Hamiltonian

The momentum conjugate to `ψ` is `π = ∂ℒ/∂(∂₀ψ) = iψ†`. It is not an independent variable but the conjugate field itself, the hallmark of a first-order system, like a Lagrangian `L = iq*q̇ − ωq*q` whose momentum is `iq*`. The Hamiltonian density is

    ℋ = π∂₀ψ − ℒ = ψ̄(−iγ^i∂_i + m)ψ = ψ†(−iα·∇ + βm)ψ,

with `β = γ⁰`, `α_i = γ⁰γ^i`; the time derivatives cancel. `ℋ` is the one-particle Dirac Hamiltonian `h = α·p + βm` of the advanced quantum mechanics book (§12.2.1), sandwiched between `ψ†` and `ψ`. In momentum space `h(p) = γ⁰(γ·p + m)`, with eigenvalues `±E_p`, two of each.

**Example 7.10** (The single-particle Hamiltonian α·p + βm). The program diagonalizes `h(p)` and checks that `u(p, s)` and `v(p, s)` are eigenvectors, the latter of `h(−p)`, because `v(p)e^{+ip·x}` has energy `−E` and momentum `−p`:

```text
--- Example 7.10: The single-particle Hamiltonian alpha.p + beta m
eigenvalues of h(p): -1.558846 -1.558846 +1.558846 +1.558846;  E = sqrt(2.43) = 1.558846
h(p) u(p, s) = +E u: max dev < 1e-13;  h(-p) v(p, s) = -E v: max dev < 1e-13
h = g^0 (g.p + m): True
```

The spectrum is `±√2.43 = ±1.558846` GeV, each twice. So the classical `H = ∫ψ†hψ` has no lower bound: the negative half of the spectrum counts with a minus sign. Only the quantum theory, with anticommutators, repairs this ([§7.4.1](#741-mode-expansion-and-the-sign-problem)).

#### The Conserved Current

`ℒ` is unchanged by a constant phase, `ψ → e^{−iα}ψ`, `ψ̄ → e^{iα}ψ̄`. Noether's theorem ([§2.3.1](02-classical-fields.md#231-symmetries-and-conserved-currents)) gives, with `δψ = −iαψ`, the current `(∂ℒ/∂(∂_μψ))δψ/α = ψ̄γ^μψ`:

    j^μ = ψ̄γ^μψ,     ∂_μ j^μ = 0,     Q = ∫d³x ψ†ψ.

Conservation follows from the two field equations, `γ^μ∂_μψ = −imψ` and `∂_μψ̄γ^μ = imψ̄`, whose contributions cancel. The density `j⁰ = ψ†ψ` is positive for every spinor, which is how Dirac's equation escaped the negative densities of Klein–Gordon. After quantization `Q` counts electrons minus positrons ([§7.4.3](#743-spin-statistics-and-causality)), and `e j^μ` is the electromagnetic current of [Chapter 9](09-qed-tree-level.md).

**Example 7.11** (The current of a plane wave). For a plane wave the current is `ūγ^μu`. The program evaluates it for both spins, for `u` and for `v`:

```text
--- Example 7.11: The current of a plane wave
ubar g^mu u = vbar g^mu v = (+3.117691, +0.600000, -1.400000, +2.200000) for s = 0 and 1
2 p^mu = (+3.117691, +0.600000, -1.400000, +2.200000): max deviation < 1e-13
```

Every one is `2p^μ`: the current of a plane wave points along its four-momentum, with density `2E`. The `v` current is `+2p^μ` too; the charge `−1` of the antiparticle only appears after quantization, through the reordering `bb† = −b†b + …` of [§7.4.1](#741-mode-expansion-and-the-sign-problem).

#### Exercises

**Exercise 7.7.** Derive `ℋ = ψ†(−iα·∇ + βm)ψ` from `ℒ` and `π = iψ†`.

<details><summary>Answer</summary>

`ℋ = π∂₀ψ − ℒ = iψ†∂₀ψ − iψ†γ⁰γ⁰∂₀ψ − iψ̄γ^i∂_iψ + mψ̄ψ`. The first two terms cancel since `(γ⁰)² = 1`, and with `ψ̄ = ψ†γ⁰` the rest is `ψ†(−iγ⁰γ^i∂_i + γ⁰m)ψ = ψ†(−iα·∇ + βm)ψ`.

</details>

**Exercise 7.8.** `ℒ` is not real. Show that `ℒ − ℒ* = i∂_μ(ψ̄γ^μψ)`, so that the action is real for fields that vanish at infinity, and write a manifestly real form.

<details><summary>Answer</summary>

`(ψ̄γ^μ∂_μψ)* = (∂_μψ†)γ^μ†γ⁰ψ = (∂_μψ̄)γ^μψ`, using `γ^μ†γ⁰ = γ⁰γ^μ`. So `ℒ* = −i(∂_μψ̄)γ^μψ − mψ̄ψ` and `ℒ − ℒ* = i∂_μ(ψ̄γ^μψ)`. The form `ℒ_s = (i/2)(ψ̄γ^μ∂_μψ − (∂_μψ̄)γ^μψ) − mψ̄ψ` is real and differs from `ℒ` by a total derivative.

</details>

### 7.2.2 Plane-Wave Spinors u and v

The free field will be a superposition of plane waves, so the spinors that multiply them are needed explicitly.

#### Solving for u

At rest, `(p̸ − m)u = m(γ⁰ − 1)u = 0` says that the lower components vanish: `u(0, s) = √(2m)(χ_s, 0)`, with `χ₀ = (1, 0)` (spin up along `z`) and `χ₁ = (0, 1)`. For a moving particle, boost the rest spinor (Example 7.5) or solve directly. In 2×2 blocks `p̸ = [[E, −σ·p], [σ·p, −E]]`, and the lower row gives the lower block in terms of the upper:

    u(p, s) = ( √(E + m) χ_s ,  (σ·p) χ_s/√(E + m) ).

With `(σ·p)² = E² − m²`, `ūu = (E + m) − (E − m) = 2m` and `u†u = (E + m) + (E − m) = 2E`. The ratio of the lower ("small") to the upper ("large") block is `|p|/(E + m)`, about `v/2` for a slow particle and tending to 1 for a fast one. `dirac_spinor_u` is a direct transcription:

```python
chi = np.eye(2, dtype=complex)[s]
sp = p3[0] * SIGMA_X + p3[1] * SIGMA_Y + p3[2] * SIGMA_Z
return np.concatenate([np.sqrt(e + m) * chi, sp @ chi / np.sqrt(e + m)])
```

**Example 7.12** (The positive-energy spinors). At the test momentum `√(E + m) = 1.5359`. The program prints both spinors and their two inner products:

```text
--- Example 7.12: The positive-energy spinors u(p, s)
u(p, 0) = (+1.5359+0.0000i, +0.0000+0.0000i, +0.7162+0.0000i, +0.1953-0.4558i)
u(p, 1) = (+0.0000+0.0000i, +1.5359+0.0000i, +0.1953+0.4558i, -0.7162+0.0000i)
ubar(p, r) u(p, s) = diag(1.600000, 1.600000), off-diagonal < 1e-13
u^dag(p, r) u(p, s) = diag(3.117691, 3.117691) = 2E, off-diagonal < 1e-13
|small|/|large| = |p|/(E + m) = 0.567188
```

The invariant `ūu` is `2m = 1.6`, the non-invariant `u†u` is `2E = 3.117691`, both diagonal in the spin label. At `|p|/m = 1.67` the small components are already 57% of the large ones.

#### Negative Frequencies and v

The wave `v e^{+ip·x}` oscillates as `e^{+iEt}`: negative frequency. Its equation `(p̸ + m)v = 0` gives the upper block in terms of the lower, `v = ((σ·p)η_s/√(E + m), √(E + m)η_s)`. The module picks `η₀ = (0, 1)`, `η₁ = (−1, 0)`, so that

    v(p, s) = iγ²u(p, s)*,

the charge conjugate of `u` ([§7.3.2](#732-charge-conjugation-parity-and-chirality)). The normalization is `v̄v = (E − m) − (E + m) = −2m` and `v†v = 2E`, and `ū(p, r)v(p, s) = 0`, because `0 = ū(p̸ + m)v = ū(p̸ − m)v + 2mūv` and `ū(p̸ − m) = 0`.

**Example 7.13** (The negative-energy spinors). The program prints both `v` spinors and checks the normalization, the orthogonality and the relation to `u`:

```text
--- Example 7.13: The negative-energy spinors v(p, s)
v(p, 0) = (+0.1953+0.4558i, -0.7162+0.0000i, +0.0000+0.0000i, +1.5359+0.0000i)
v(p, 1) = (-0.7162+0.0000i, -0.1953+0.4558i, -1.5359+0.0000i, +0.0000+0.0000i)
vbar(p, r) v(p, s) = diag(-1.600000, -1.600000), off-diagonal < 1e-13
max |ubar(p, r) v(p, s)| = < 1e-13;  max |i g^2 u(p, s)* - v(p, s)| = < 1e-13
```

The large components now sit below. `v(p, 0)` carries `η₀ = (0, 1)`, spin *down*, in its large block, yet it will describe a positron with spin *up* (Example 7.30): a missing spin-down negative-energy electron looks like a spin-up positron, as a missing debt looks like credit.

#### Helicity, Chirality and the Massless Limit

Helicity, the spin along the momentum `Σ·p̂`, commutes with the Hamiltonian (the advanced quantum mechanics book, §12.2.3). Take `χ` an eigenvector of `σ·p̂` with eigenvalue `h = ±1`; then `u = (√(E + m)χ, h|p|χ/√(E + m))`. The Dirac-representation `γ⁵` swaps the two blocks, so `P_Ru` has both blocks equal to `(E + m + h|p|)χ/(2√(E + m))`, and with `(E + m + h|p|)² = 2(E + m)(E + h|p|)` the right-handed fraction is

    |P_R u|²/|u|² = (E + h|p|)/(2E).

For a massless particle `E = |p|`: helicity `+1` is purely right-handed, `−1` purely left-handed, and chirality and helicity coincide. For a massive particle they differ at order `m/E`. This is why `π⁺ → e⁺ν` is suppressed: the weak interaction couples to left-handed chirality only, and the decay needs the "wrong" helicity, which costs a factor of order `m_e²`.

**Example 7.14** (Helicity and chirality). The program builds the helicity spinors at the test momentum, checks that they solve the Dirac equation and are helicity eigenstates, and measures their right-handed fraction; then it evaluates `(E + |p|)/2E` at higher momenta:

```text
--- Example 7.14: Helicity and chirality
|p| = 1.337909 GeV, E = 1.558846 GeV
helicity +1: Sigma.p_hat = +1.000000, right-handed fraction |P_R u|^2/|u|^2 = 0.929134 = (E + |p|)/2E
helicity -1: Sigma.p_hat = -1.000000, right-handed fraction |P_R u|^2/|u|^2 = 0.070866 = (E - |p|)/2E
  |p|/m =    1.25: (E + |p|)/2E = 0.890434
  |p|/m =   12.50: (E + |p|)/2E = 0.998408
  |p|/m =  125.00: (E + |p|)/2E = 0.999984
```

At `|p|/m = 1.67`, 93% of the helicity `+1` spinor is right-handed; at `|p|/m = 125`, all but `1.6 × 10⁻⁵`. The wrong-chirality fraction falls like `m²/(4p²)`.

#### Exercises

**Exercise 7.9.** Evaluate `Σ_s u(0, s)ū(0, s)` at rest and interpret it.

<details><summary>Answer</summary>

`u(0, s) = √(2m)(χ_s, 0)` and `ū = √(2m)(χ_s†, 0)`, so the sum is `2m diag(1, 1, 0, 0) = m(1 + γ⁰)`: `2m` times the projector onto the upper, positive-energy components at rest. It is `p̸ + m` at `p = (m, 0)`. The program finds `diag(2, 2, 0, 0)` for `m = 1`.

</details>

**Exercise 7.10.** Show that the wrong-chirality fraction `(E − |p|)/2E` tends to `m²/(4p²)` for `|p| ≫ m`, and evaluate it for an electron of momentum 1 GeV.

<details><summary>Answer</summary>

`E − |p| = m²/(E + |p|) ≈ m²/(2|p|)`, so `(E − |p|)/2E ≈ m²/(4p²)`. For `m_e = 0.51099895` MeV and `|p| = 1` GeV both give `6.528 × 10⁻⁸`, as the program checks.

</details>

### 7.2.3 Spin Sums and Completeness

In most experiments the incoming spins are not prepared and the outgoing ones not measured. The rate is then averaged over initial spins and summed over final ones, and one identity turns that sum into a trace.

#### Completeness Relations

`Σ_s u(p, s)ū(p, s)` is a 4×4 matrix of rank 2, annihilated from the left by `p̸ − m`. So is `p̸ + m`, since `(p̸ − m)(p̸ + m) = p² − m² = 0`. The two agree at rest (Exercise 7.9) and transform alike under boosts, so they are equal:

    Σ_s u(p, s)ū(p, s) = p̸ + m,     Σ_s v(p, s)v̄(p, s) = p̸ − m.

These *completeness relations* (spin sums), divided by `2m`, are the energy projectors `Λ± = (m ± p̸)/2m`: `Λ₊² = (m² + 2mp̸ + p̸²)/4m² = Λ₊` and `Λ₊Λ₋ = (m² − p̸²)/4m² = 0`. As `Σ|n⟩⟨n| = 1` removes a set of states from a formula, the spin sum removes the spinors.

**Example 7.15** (Completeness: the spin sums). `dirac_spin_sum(p3, m, kind)` adds the outer products `u ū` or `v v̄`. The program compares them with `p̸ ± m` at the test momentum and at 50 seeded random momenta and masses, and checks the projectors:

```text
--- Example 7.15: Completeness: the spin sums
max |sum_s u ubar - (pslash + m)| = < 1e-13,  max |sum_s v vbar - (pslash - m)| = < 1e-13
Lambda+- = (m +- pslash)/2m: Lambda+^2 = Lambda+ True, Lambda+ Lambda- = 0 True, Tr Lambda+ = 2.000000
50 seeded random (p, m): max deviation of either spin sum < 1e-12
```

`Λ₊` is idempotent with trace 2: it projects onto the two positive-energy states at momentum `p`.

#### From Spin Sums to Traces

A typical amplitude is `ū(q, r)Γu(p, s)` for some matrix `Γ` (in QED, a `γ^μ`). Its complex conjugate is `ū(p, s)Γ̄u(q, r)` with `Γ̄ = γ⁰Γ†γ⁰`, so the spin-summed square closes into a loop of indices:

    Σ_{r,s} |ū(q, r)Γu(p, s)|² = Tr[(q̸ + m)Γ(p̸ + m)Γ̄].

The spinors are gone; only gammas and momenta remain, and [§7.3.1](#731-the-trace-theorems) evaluates such traces in closed form. This is Casimir's trick, and every cross section of [Chapter 9](09-qed-tree-level.md) and [Chapter 10](10-compton-mott-bhabha.md) is computed with it.

**Example 7.16** (From a spin sum to a trace). Take a scalar vertex `Γ = 1`, as in Yukawa theory, and a second on-shell momentum `q = (E_q, 0.4, 0.1, −1.3)` GeV of the same mass, `E_q = √2.5`. The spin sum should be `Tr[(q̸ + m)(p̸ + m)] = 4(p·q + m²)`. The program computes it from the four explicit spinor products and from the trace, and repeats with `Γ = γ⁰`, for which the trace is `4(2E_pE_q − p·q + m²)`:

```text
--- Example 7.16: From a spin sum to a trace
q = (E_q, 0.4, 0.1, -1.3), E_q = 1.581139;  p.q = 3.844752
sum over 4 spin pairs |ubar(q, r) u(p, s)|^2 = 17.939006
Tr[(qslash + m)(pslash + m)] = 17.939006;  4(p.q + m^2) = 17.939006
with a g^0 vertex: explicit 6.899006, trace 6.899006, 4(2 E_p E_q - p.q + m^2) = 6.899006
```

The four products add up to the trace formula in every printed digit. A spin-summed rate needs no spinor at all.

#### Exercises

**Exercise 7.11.** Show that `Tr[(p̸ + m)(q̸ + m)] = 4(p·q + m²)`, and evaluate it for the test momentum `p`, `m = 0.8` GeV and the off-shell `q = (2, 0.4, 0.1, −1.3)`.

<details><summary>Answer</summary>

The terms linear in `m` have an odd number of gammas and vanish, so the trace is `Tr p̸q̸ + 4m² = 4(p·q + m²)`. With `p·q = 4.497691` (Example 7.3) it is `4(4.497691 + 0.64) = 20.5508`. The identity does not need `q` on shell.

</details>

**Exercise 7.12.** Show that `Σ_{r,s}|ū(q, r)v(p, s)|² = 4(p·q − m²)` and evaluate it for the two on-shell momenta of Example 7.16.

<details><summary>Answer</summary>

The sum is `Tr[(q̸ + m)(p̸ − m)] = 4p·q − 4m²`. With `p·q = 3.844752` it is `12.819006`, which the program reproduces from the explicit spinors.

</details>

## 7.3 Traces and Discrete Symmetries

Spin sums turn rates into traces of gamma matrices. This sub chapter derives the trace theorems from the Clifford algebra alone, and then the three discrete operations on spinors: charge conjugation, parity and chirality.

### 7.3.1 The Trace Theorems

Every trace of gammas reduces, by the Clifford algebra and cyclicity, to products of the metric.

#### Odd Traces Vanish

`Tr 1 = 4`, the dimension of spinor space. For a product of an odd number `n` of gammas, insert `1 = (γ⁵)²` in front, anticommute one `γ⁵` through all `n` gammas, and bring it back to the front by cyclicity:

    Tr(γ^{μ₁}⋯γ^{μ_n}) = Tr(γ⁵γ⁵γ^{μ₁}⋯γ^{μ_n}) = (−1)ⁿ Tr(γ⁵γ^{μ₁}⋯γ^{μ_n}γ⁵) = (−1)ⁿ Tr(γ^{μ₁}⋯γ^{μ_n}).

For odd `n` the trace equals minus itself and vanishes. In a trace such as `Tr[(q̸ + m)Γ(p̸ + m)Γ̄]`, every term with an odd number of gammas can be dropped on sight.

**Example 7.17** (Tr 1 = 4 and the odd traces). The program evaluates every trace of one, three and five gammas, 4 + 64 + 1024 index combinations, and repeats the three-gamma case in the Weyl representation:

```text
--- Example 7.17: Tr 1 = 4 and the odd traces
Tr 1 = 4;  Tr of 1 gamma (4): < 1e-13;  of 3 (64): < 1e-13;  of 5 (1024): < 1e-13
the same in the Weyl representation (3 gammas): < 1e-13
the trick: g5^2 = 1 (dev < 1e-13) and g5 g^mu = -g^mu g5
```

All 1092 odd traces vanish, in either representation.

#### Two and Four Gammas

By cyclicity `Tr γ^μγ^ν = ½Tr{γ^μ, γ^ν} = 4g^{μν}`. For four, anticommute `γ^μ` to the right step by step with `γ^μγ^α = 2g^{μα} − γ^αγ^μ`:

    γ^μγ^νγ^ργ^σ = 2g^{μν}γ^ργ^σ − 2g^{μρ}γ^νγ^σ + 2g^{μσ}γ^νγ^ρ − γ^νγ^ργ^σγ^μ.

The last term has the same trace as the left side, so

    Tr γ^μγ^νγ^ργ^σ = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ}).

It is a sum over the three ways of pairing four indices, the crossed pairing `(μρ)(νσ)` with a minus sign. Six gammas give `5 × 3 = 15` pairings (Exercise 7.14): this is Wick's theorem of [§5.2.2](05-feynman-diagrams.md#522-the-theorem-and-its-proof) again, a trace is a sum over contractions. Contracted with momenta, `Tr p̸q̸ = 4p·q`.

**Example 7.18** (Two and four gammas). The program checks both formulas for every index combination, counts the non-zero four-gamma traces, and evaluates `Tr p̸q̸` for the on-shell momenta of Example 7.16:

```text
--- Example 7.18: Two and four gammas
Tr g^mu g^nu = 4 g^mu nu (16 combinations): max dev < 1e-13
Tr g^mu g^nu g^rho g^sigma = 4(g^mn g^rs - g^mr g^ns + g^ms g^nr) (256): max dev < 1e-13
non-zero four-gamma traces: 40 of 256 (indices equal in pairs)
Tr pslash qslash = 15.379006 = 4 p.q = 15.379006
```

Only 40 of the 256 are non-zero: the 4 with all indices equal and the `3 × 12` in which two different indices each appear twice. An index that appears an odd number of times kills the trace.

#### Contraction Identities

When a gamma index is summed against another in the same product, the product simplifies without a trace. From `{γ^μ, γ^ν} = 2g^{μν}` and `g^μ_μ = 4`,

    γ^μγ_μ = 4,     γ^μp̸γ_μ = −2p̸,     γ^μp̸q̸γ_μ = 4p·q,     γ^μp̸q̸k̸γ_μ = −2k̸q̸p̸.

The second is `γ^μ(2p_μ − γ_μp̸) = 2p̸ − 4p̸`; each later one follows by anticommuting one more slash past `γ_μ`. Photon exchange produces exactly these strings, the propagator's `g_{μν}` contracting the `γ^μ` and `γ^ν` of two vertices ([Chapter 9](09-qed-tree-level.md)).

**Example 7.19** (Contraction identities). With a third vector `k = (0.9, 0.2, 0.5, −0.4)`, the program forms each sum `Σ_μ γ^μ⋯γ_μ` explicitly:

```text
--- Example 7.19: Contraction identities
g^mu g_mu = 4: True
g^mu pslash g_mu = -2 pslash: max dev < 1e-13
g^mu pslash qslash g_mu = 4 p.q: max dev < 1e-13
g^mu pslash qslash kslash g_mu = -2 kslash qslash pslash: max dev < 1e-13
```

The reversed order in the last identity, `p̸q̸k̸ → k̸q̸p̸`, is easy to forget.

#### Traces with γ⁵ and the Sign of ε

`γ⁵` is a product of four different gammas, so `Tr γ⁵ = 0`, and `Tr γ^μγ^νγ⁵ = 0` because at least two indices appear once. The first non-zero trace has four more gammas, and it must be totally antisymmetric in their indices:

    Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ},     ε^{0123} = +1,     γ⁵ = iγ⁰γ¹γ²γ³.

One case fixes the coefficient: `γ⁰γ¹γ²γ³ = −iγ⁵`, so `Tr γ⁰γ¹γ²γ³γ⁵ = −i Tr(γ⁵)² = −4i`. Books differ on the sign of `ε^{0123}` and sometimes on that of `γ⁵`, and a sign slip here reverses every parity-violating term computed with it. The safe habit is to evaluate the `0123` case directly in the convention in use. Lowering all four indices flips the sign, `ε_{0123} = −ε^{0123}`, since three of the four lowerings bring a minus sign.

**Example 7.20** (Traces with γ⁵ and the sign of ε). The program checks the vanishing traces, all 256 four-gamma `γ⁵` traces against the Levi-Civita symbol computed by counting inversions, the `0123` case directly, and the Weyl representation:

```text
--- Example 7.20: Traces with gamma5 and the sign of epsilon
Tr g5 = < 1e-13;  Tr g^mu g^nu g5 (16): < 1e-13
Tr g^mu g^nu g^rho g^sigma g5 = -4i eps^mu nu rho sigma, eps^0123 = +1 (256): max dev < 1e-13
directly: Tr g^0 g^1 g^2 g^3 g5 = +0.000000 -4.000000i
Weyl representation, same convention: max dev < 1e-13
```

The sign belongs to the convention, not to the representation.

#### Exercises

**Exercise 7.13.** Show that `Tr(γ^μp̸γ_μq̸) = −8p·q` and evaluate it for the momenta of Example 7.16.

<details><summary>Answer</summary>

`γ^μp̸γ_μ = −2p̸`, so the trace is `−2Tr p̸q̸ = −8p·q = −8 × 3.844752 = −30.758012`, as the program finds.

</details>

**Exercise 7.14.** How many terms does the trace of six gammas have? Check one case.

<details><summary>Answer</summary>

Pair the first index with any of the other five, then the first remaining index with any of the three left, then the last two: `5 × 3 × 1 = 15` pairings, each a product of three metrics with the sign of its crossings, times 4. For `Tr γ⁰γ⁰γ¹γ¹γ²γ²` only the adjacent pairing survives, `4g^{00}g^{11}g^{22} = +4`, as the program finds.

</details>

**Exercise 7.15.** Evaluate `Tr γ_0γ_1γ_2γ_3γ⁵`, with all indices lowered, in this chapter's convention.

<details><summary>Answer</summary>

`γ_0 = γ⁰` and `γ_i = −γ^i`, so `γ_0γ_1γ_2γ_3 = −γ⁰γ¹γ²γ³` and the trace is `+4i`. Written as `−4iε_{0123}`, this needs `ε_{0123} = −1`, consistent with lowering four indices of `ε^{0123} = +1`.

</details>

### 7.3.2 Charge Conjugation, Parity and Chirality

Three discrete operations act on spinors: exchanging particle and antiparticle, reflecting space, and splitting a spinor into left- and right-handed parts.

#### Charge Conjugation

Couple the field to a potential with charge `q`, `(iγ^μ(∂_μ + iqA_μ) − m)ψ = 0` ([Chapter 9](09-qed-tree-level.md) fixes the sign conventions; only the flip matters here). The complex conjugate, `(−iγ^{μ*}(∂_μ − iqA_μ) − m)ψ* = 0`, has the opposite charge but the wrong matrices, `−γ^{μ*}`. In the Dirac representation `γ⁰`, `γ¹`, `γ³` are real and anticommute with `γ²`, while `γ²` is imaginary, `γ^{2*} = −γ²`; in every case `γ²γ^{μ*} = −γ^μγ²`. Multiplying by `iγ²` and writing `γ²ψ* = −iψ^c` gives

    (iγ^μ(∂_μ − iqA_μ) − m)ψ^c = 0,     ψ^c = iγ²ψ* = Cψ̄^T,     C = iγ²γ⁰.

`ψ^c` obeys the Dirac equation with the opposite charge. The matrix `C` satisfies `Cγ^{μT}C⁻¹ = −γ^μ`; since `γ⁰` and `γ²` are symmetric, `C^T = iγ⁰γ² = −C`, and `C² = −γ²γ⁰γ²γ⁰ = (γ²)²(γ⁰)² = −1`. On plane waves, conjugation turns `u(p, s)e^{−ip·x}` into `iγ²u*e^{+ip·x} = v(p, s)e^{+ip·x}`: a positive-energy electron wave becomes the negative-frequency wave that, after quantization, describes the positron. That is why the module defines `v` through `iγ²u*`.

**Example 7.21** (Charge conjugation). The program builds `C`, checks its properties, and applies `ψ → iγ²ψ*` to the spinors in both directions:

```text
--- Example 7.21: Charge conjugation
C = i g^2 g^0: max |C g^mu^T C^-1 + g^mu| = < 1e-13
C^T = -C True, C^2 = -1 True, C^dag C = 1 True
psi^c = i g^2 psi*: u(p, s) -> v(p, s) (dev < 1e-13), v(p, s) -> u(p, s) (dev < 1e-13)
C psibar^T = i g^2 psi*: dev < 1e-13
```

Conjugation maps `u(p, s)` to `v(p, s)` and back with the same label `s`. In the quantized field it exchanges `a_p^s` and `b_p^s`: electron and positron of the same momentum and spin.

#### Parity

Under `x → −x` the field must transform as `ψ(t, x) → Pψ(t, −x)` with a matrix `P` that commutes with `γ⁰` and anticommutes with `γ^i`, so that the Dirac equation survives `∂_i → −∂_i`. `γ⁰` does both, so `P = η_Pγ⁰` with a phase `η_P`. On the spinors `γ⁰` flips the sign of the lower block, which is the sign of `σ·p`:

    γ⁰u(p, s) = u(−p, s),     γ⁰v(p, s) = −v(−p, s).

Parity reverses the momentum and keeps the spin, as it should for an axial vector, and the extra sign for `v` means that a fermion and its antiparticle have *opposite intrinsic parity*. This is observable: ground-state positronium (`l = 0`) has parity `−1`, which fixes the relative polarization of the two photons it decays into. Bilinears sort themselves by parity: `ψ̄ψ` is a scalar, `ψ̄iγ⁵ψ` a pseudoscalar.

**Example 7.22** (Parity). The program checks the spinor relations, and the scalar and pseudoscalar bilinears of a generic spinor `ψ = (1, 0.5i, −0.3, 0.2)` under `ψ → γ⁰ψ`:

```text
--- Example 7.22: Parity
g^0 u(p, s) = +u(-p, s): max dev < 1e-13;  g^0 v(p, s) = -v(-p, s): max dev < 1e-13
for psi = (1, 0.5i, -0.3, 0.2): psibar psi = +1.120000 -> +1.120000;  psibar i g5 psi = +0.200000 -> -0.200000
```

The pseudoscalar flips sign because `γ⁰` anticommutes with `γ⁵`; a Yukawa coupling `gφψ̄iγ⁵ψ` conserves parity only if `φ` is a pseudoscalar, like the pion.

#### Chirality and the Weak Interaction

Split `ψ = ψ_L + ψ_R` with `ψ_{L,R} = P_{L,R}ψ`. Because `P_Lγ⁰ = γ⁰P_R`, the adjoint of a left-handed spinor projects on the right, `ψ̄_L = ψ̄P_R`, and

    ψ̄γ^μψ = ψ̄_Lγ^μψ_L + ψ̄_Rγ^μψ_R,     ψ̄ψ = ψ̄_Lψ_R + ψ̄_Rψ_L.

The kinetic term and every vector coupling, the photon's included, keep the chiralities apart; only the mass term connects them. A massless Dirac field is two independent Weyl fields. In the Weyl representation `p̸ = [[0, p·σ], [p·σ̄, 0]]` with `σ^μ = (1, σ)`, `σ̄^μ = (1, −σ)`, and the massless equation splits into `(p·σ̄)ψ_L = 0` and `(p·σ)ψ_R = 0`. The weak interaction uses only `ψ̄γ^μP_Lψ = ψ̄_Lγ^μψ_L`, the "V − A" current, which is why it violates parity maximally. A mass term is the mirror a particle needs to turn from left- into right-handed.

**Example 7.23** (Chirality blocks of the bilinears). A bilinear `ψ̄Γψ = ψ†γ⁰Γψ` couples `ψ_L` to `ψ_R` through the block `P_Lγ⁰ΓP_R`. The program measures the largest entry of each block for `Γ = γ^μ` and `Γ = 1`, checks the V − A current, and the block structure of a massless `p̸` in the Weyl representation:

```text
--- Example 7.23: Chirality blocks of the bilinears
vector  psibar g^mu psi: L-R block < 1e-13, L-L block 0.500000 (non-zero)
mass    psibar psi:      L-L block < 1e-13, L-R block 0.500000 (non-zero)
psibar g^mu P_L psi = psibar_L g^mu psi_L: True
Weyl representation, massless k = (1, 0, 0, 1): pslash block-off-diagonal True, null vectors 2
```

The vector current has no left–right block and the mass term no left–left block. The massless `p̸` for `k = (1, 0, 0, 1)` has a two-dimensional null space: one left- and one right-handed solution.

#### Exercises

**Exercise 7.16.** Show that `ψ̄iγ⁵ψ` is real and that it changes sign under `ψ → γ⁰ψ`.

<details><summary>Answer</summary>

`(ψ†γ⁰iγ⁵ψ)* = −iψ†γ⁵γ⁰ψ = iψ†γ⁰γ⁵ψ`, using `γ⁵γ⁰ = −γ⁰γ⁵`, so it equals its conjugate. Under `ψ → γ⁰ψ`, `ψ̄ → ψ̄γ⁰`, and `ψ̄γ⁰iγ⁵γ⁰ψ = −ψ̄iγ⁵ψ`.

</details>

**Exercise 7.17.** Derive the Weyl equations `iσ̄^μ∂_μψ_L = 0` and `iσ^μ∂_μψ_R = 0` from the massless Dirac equation in the Weyl representation, and find the helicity of a left-handed plane wave.

<details><summary>Answer</summary>

In the Weyl representation `γ^μ = [[0, σ^μ], [σ̄^μ, 0]]` and `ψ = (ψ_L, ψ_R)`, so `iγ^μ∂_μψ = (iσ^μ∂_μψ_R, iσ̄^μ∂_μψ_L)`, and with `m = 0` each block vanishes separately. For `ψ_L ∝ e^{−ip·x}` the equation is `(E + σ·p)ψ_L = 0`; with `E = |p|`, `σ·p̂ = −1`: negative helicity.

</details>

## 7.4 Quantizing the Dirac Field

The classical Dirac field is now fully known. Quantizing it the way [Chapter 3](03-canonical-quantization.md) quantized the scalar field fails, and the way it fails is the central lesson of the chapter.

### 7.4.1 Mode Expansion and the Sign Problem

The recipe of [§3.2.1](03-canonical-quantization.md#321-the-mode-expansion-of-the-field) is to expand the field in plane waves, promote the coefficients to operators, and impose canonical relations on them. The first two steps carry over unchanged.

#### The Mode Expansion

A general solution is a superposition of positive-frequency waves `u e^{−ip·x}` and negative-frequency waves `v e^{+ip·x}`, two spins each:

    ψ(x) = ∫ d³p/((2π)³√(2E_p)) Σ_s ( a_p^s u(p, s) e^{−ip·x} + b_p^{s†} v(p, s) e^{+ip·x} ),

with `p⁰ = E_p`. As for the complex scalar, the coefficient of the negative-frequency wave is written as the creation operator `b†` of a second kind of particle; whether that is a good idea depends on the relations imposed next. Insert the expansion into `H = ∫d³x ψ†hψ`, with `h u e^{−ip·x} = E u e^{−ip·x}` and `h v e^{ip·x} = −E v e^{ip·x}` (Example 7.10). The `x`-integral sets the momenta of `ψ†` and `ψ` equal in the `a†a` and `bb†` terms and opposite in the cross terms, and the spinor products that remain are

    u†(p, r)u(p, s) = v†(p, r)v(p, s) = 2E_pδ^{rs},     u†(p, r)v(−p, s) = 0.

The first two cancel the `1/(2E_p)` of the measure, and the last kills the cross terms `a†b†` and `ba`. What is left is

    H = ∫ d³p/(2π)³ Σ_s E_p ( a_p^{s†}a_p^s − b_p^s b_p^{s†} ).

**Example 7.24** (Orthogonality for the mode expansion). The program checks the three spinor relations, and shows that the cross term would not vanish at the *same* momentum:

```text
--- Example 7.24: Orthogonality for the mode expansion
u^dag u = 2E delta: True;  v^dag v = 2E delta: True  (2E = 3.117691)
max |u^dag(p, r) v(-p, s)| = < 1e-13;  but |u^dag(p, r) v(+p, s)| reaches 2.200000 = 2|p_z|
```

The orthogonality holds between `u(p)` and `v(−p)`, the partners the `x`-integral pairs; `u†(p)v(p)` reaches `2|p_z|` in this basis.

#### Commutators Fail

Impose commutators, as for the scalar field: `[b_p^r, b_q^{s†}] = (2π)³δ³(p − q)δ^{rs}`. Then

    −E_p b b† = −E_p b†b − E_p(2π)³δ³(0).

The constant is a zero-point energy and can be dropped as in [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering); the operator cannot. Every b-quantum *lowers* the energy by `E_p`, the state `(b_p†)ⁿ|0⟩` has energy `−nE_p`, and since bosons pile into one mode without limit there is no lowest state. The scalar field escaped this because its Hamiltonian is a sum of squares; the Dirac Hamiltonian is first order and has the negative half of the spectrum of `h` built in. Swapping the roles of `b` and `b†` makes the energy positive but gives the states negative norm, so probabilities are lost: a bosonic Dirac field must give up either a stable vacuum or a positive norm.

**Example 7.25** (One mode, two statistics). Take one negative-frequency mode with `E = 1` and the operator `−E b b†`. With bosons truncated to occupations `n = 0…n_max`, the lowest eigenvalue falls as the truncation is raised; with a fermion, `b = [[0, 1], [0, 0]]`, there are two levels:

```text
--- Example 7.25: One mode, two statistics
  boson, -E b b^dag on n = 0..nmax:  nmax   lowest eigenvalue
                                       1   -1.000000
                                       2   -2.000000
                                       5   -5.000000
                                      10   -10.000000
                                      20   -20.000000
  fermion, -E b b^dag: eigenvalues -1.000000, +0.000000 = E b^dag b - E
```

The bosonic floor `−n_max E` is set by the truncation and disappears in the infinite space. The fermionic operator is `E b†b − E`: an occupied mode costs `+E`.

#### Anticommutators and the Pauli Principle

Impose instead

    {a_p^r, a_q^{s†}} = {b_p^r, b_q^{s†}} = (2π)³δ³(p − q)δ^{rs},

with all other anticommutators zero. Then `−bb† = +b†b − (2π)³δ³(0)`, and

    H = ∫ d³p/(2π)³ Σ_s E_p ( a_p^{s†}a_p^s + b_p^{s†}b_p^s ) + E₀.

Both kinds of quanta carry positive energy, and the vacuum, annihilated by every `a` and `b`, is the lowest state. Anticommutation also builds in the exclusion principle: `{b†, b†} = 0` means `(b†)² = 0`, so no mode holds two quanta, and `a_p†a_q†|0⟩ = −a_q†a_p†|0⟩` is antisymmetric, where the bosonic states of [§3.3.2](03-canonical-quantization.md#332-many-particles-and-bose-statistics) were symmetric. The quanta are fermions. The field obeys `{ψ_a(t, x), ψ_b†(t, y)} = δ_{ab}δ³(x − y)` (Exercise 7.19), the fermionic version of `[φ, π] = iδ³` with `π = iψ†`. Normal ordering for fermions carries a sign, `:bb†: = −b†b`, and drops `E₀`, which is negative: each fermionic oscillator contributes `−E/2`, the opposite of a boson's `+E/2` (Exercise 7.18).

Anticommuting operators can be written as matrices. For `n` modes the *Jordan–Wigner construction* acts on the `2ⁿ` occupation patterns with `c_j = Z ⊗ ⋯ ⊗ Z ⊗ a ⊗ 1 ⊗ ⋯ ⊗ 1`, where `a = |0⟩⟨1|` empties mode `j` and the string of `Z = σ_z` on the earlier modes supplies the sign that makes different modes anticommute. `jordan_wigner_annihilators(n_modes)` is one line:

```python
return [kron(*([SIGMA_Z] * j + [a] + [ident] * (n_modes - j - 1))) for j in range(n_modes)]
```

**Example 7.26** (Jordan–Wigner fermions). For four modes the program checks the anticommutation relations, the exclusion principle and the antisymmetry of a two-fermion state, then removes the `Z` strings:

```text
--- Example 7.26: Jordan-Wigner fermions
4 modes, Fock dimension 16: max |{c_i, c_j^dag} - delta_ij| = < 1e-13, max |{c_i, c_j}| = < 1e-13, max |(c_i^dag)^2| = < 1e-13
c_0^dag c_1^dag |0> = -c_1^dag c_0^dag |0>: True, norm 1.000000
without the Z strings: max |{a_0, a_1^dag}| = 2.000000 (they commute instead)
```

Without the strings, operators on different modes commute, and `{a₀, a₁†} = 2a₀a₁†` has entries 2.

#### Exercises

**Exercise 7.18.** Show that a fermionic mode `ε(c†c − ½)`, written symmetrically, has ground-state energy `−|ε|/2` whatever the sign of `ε`, and check that the six-mode sea of [§7.4.2](#742-a-dirac-sea-you-can-diagonalize) has `E₀ = −½Σ_i|ε_i|`. What is the zero-point energy per momentum of the Dirac field, and of a complex scalar?

<details><summary>Answer</summary>

For `ε > 0` the ground state is empty, at `−ε/2`; for `ε < 0` it is filled, at `ε/2 = −|ε|/2`. Over the levels `±0.802985` (twice) and `±0.5`, `−½Σ|ε_i| = −2.1059691 = E₀`, as the program checks. The Dirac field has four fermionic oscillators per momentum (two spins, particle and antiparticle), so `−2E_p`; a complex scalar has two bosonic ones, `+E_p`. A supersymmetric theory pairs each Dirac fermion with two complex scalars of the same mass, and the zero-point energies cancel.

</details>

**Exercise 7.19.** Show that the anticommutators of `a` and `b` give `{ψ_a(t, x), ψ_b†(t, y)} = δ_{ab}δ³(x − y)`.

<details><summary>Answer</summary>

Only `{a, a†}` and `{b†, b}` contribute: at equal times `{ψ(x), ψ†(y)} = ∫d³p/((2π)³2E_p)[Σ_s uu† e^{ip·(x−y)} + Σ_s vv† e^{−ip·(x−y)}]`. The spin sums give `Σuu† = (p̸ + m)γ⁰` and `Σvv† = (p̸ − m)γ⁰`. Change `p → −p` in the second term, where `p̸ − m` becomes `Eγ⁰ + p·γ − m`. The sum is `(Eγ⁰ − p·γ + m + Eγ⁰ + p·γ − m)γ⁰ = 2E`, which cancels the `2E_p`, and `∫d³p/(2π)³ e^{ip·(x−y)} = δ³(x − y)`.

</details>

### 7.4.2 A Dirac Sea You Can Diagonalize

Before field theory, Dirac's way out was to fill every negative-energy state and call the full sea the vacuum. With anticommuting operators the two pictures are the same, and a field with six modes shows it.

#### Six Modes and Sixty-Four States

In one space dimension the Dirac equation needs only two anticommuting matrices, `α = σ_x` and `β = σ_z`, so `h(k) = kσ_x + mσ_z`, with eigenvalues `±√(k² + m²)`. On a ring of length `L`, `k = 2πn/L`; keep `n = −1, 0, 1`. Two components each make six modes. `lattice_dirac_fock_hamiltonian(momenta, m)` builds `H = Σ_k Σ_{ab} c_{ka}†h(k)_{ab}c_{kb}` with Jordan–Wigner operators on the `2⁶ = 64` states:

```python
for i, k in enumerate(momenta):
    h = k * SIGMA_X + m * SIGMA_Z
    single.extend(np.linalg.eigvalsh(h))
    for a in range(2):
        for b in range(2):
            if h[a, b] != 0:
                ham += h[a, b] * dagger(c[2 * i + a]) @ c[2 * i + b]
```

This is the field in its original components, before anyone decides which states are "particles". `H` conserves the fermion number `N = Σc†c`.

**Example 7.27** (Six modes and sixty-four states). With `L = 10` and `m = 0.5`:

```text
--- Example 7.27: Six modes and sixty-four states
L = 10.0, m = 0.5, k = 2 pi n/L, n = -1, 0, 1: k = -0.628319, +0.000000, +0.628319
single-particle energies: -0.802985, -0.802985, -0.500000, +0.500000, +0.802985, +0.802985
Fock dimension 64;  max |{c_i, c_j^dag} - delta_ij| = < 1e-13;  [H, N] = 0: True
```

The levels are `±√(0.6283² + 0.25) = ±0.802985` (from `n = ±1`) and `±0.5` (from `n = 0`): three below zero, three above.

#### Fermions Have a Floor

Fermions fill levels one at a time, so the lowest energy with `N` fermions is the sum of the `N` lowest levels. It falls while negative levels are being filled and rises after: the minimum is at `N = 3`, every negative level full. That state is the Dirac sea. Bosons in the same modes could all sit in the lowest level, at `−0.803N`, without limit.

**Example 7.28** (Fermions have a floor, bosons do not). Exact diagonalization of the 64×64 matrix, sector by sector, against the sum of the `N` lowest levels and the bosonic `N × (lowest level)`:

```text
--- Example 7.28: Fermions have a floor, bosons do not
  N   fermions: min E   sum of N lowest   bosons: N x lowest level
  0       +0.0000000        +0.0000000         +0.0000000
  1       -0.8029845        -0.8029845         -0.8029845
  2       -1.6059691        -1.6059691         -1.6059691
  3       -2.1059691        -2.1059691         -2.4089536
  4       -1.6059691        -1.6059691         -3.2119382
  5       -0.8029845        -0.8029845         -4.0149227
  6       +0.0000000        +0.0000000         -4.8179073
ground state: N = 3, E_0 = -2.1059691;  -sum_k sqrt(k^2 + m^2) = -2.1059691
```

The fermionic column is a valley with its floor at `N = 3`, `E₀ = −(0.5 + 2 × 0.8029845) = −2.1059691`; the bosonic column falls in a straight line (the notebook plots both against `N`). This is the argument of [§7.4.1](#741-mode-expansion-and-the-sign-problem), computed.

#### Particles and Holes

Measure energies from the sea. Adding a fermion to an empty level `+ε` costs `ε`; removing one from a full level `−ε` also costs `+ε`, since the missing negative energy is a positive energy. So rename: for each negative level let `b = c†` (making a hole annihilates a fermion), for each positive level `a = c`. Then

    H = E₀ + Σ_{positive levels} ε a†a + Σ_{negative levels} |ε| b†b,

the anticommutator Hamiltonian of [§7.4.1](#741-mode-expansion-and-the-sign-problem) in miniature. The renaming is allowed because `{c, c†} = 1` is symmetric in `c` and `c†`. A hole carries the opposite charge, `Q = N − 3`: it is the antiparticle. Dirac's sea and the field theory with `a` and `b` are one theory in two languages; only the field language survives for bosons, where no sea can be filled.

**Example 7.29** (Particles and holes). If the picture is right, every eigenvalue of `H` is `E₀` plus the energies `|ε_i|` of some set of particles and holes. The program compares all 64 eigenvalues with the 64 subset sums:

```text
--- Example 7.29: Particles and holes
lowest excitation 0.500000 = m;  cheapest state with N = 2: +0.500000, N = 4: +0.500000 (one hole, one particle)
all 64 eigenvalues = E_0 + (sum of any subset of |eps_i|): max dev < 1e-12
charge Q = N - 3 takes the values [-3, -2, -1, 0, 1, 2, 3]; Q = 0 for the sea
```

Every eigenvalue is accounted for. The cheapest excitation, one particle (`N = 4`) or one hole (`N = 2`), costs `m = 0.5`, the mass gap: one quantum at rest.

#### Exercises

**Exercise 7.20.** In the six-mode model, what does the cheapest charge-neutral excitation cost?

<details><summary>Answer</summary>

A particle–hole pair at `k = 0`: empty the `−0.5` level and fill the `+0.5` level, at a cost of `2m = 1.0`. The program finds 1.000000 for the lowest excited state with `N = 3`: the threshold for making a pair.

</details>

**Exercise 7.21.** Keep five momenta, `n = −2 … 2`. Predict the ground-state `N`, `E₀` and the gap, and check with `lattice_dirac_fock_hamiltonian`.

<details><summary>Answer</summary>

Ten modes, five negative levels: the sea has `N = 5` and `E₀ = −Σ_{n=−2}^{2}√((2πn/10)² + 0.25) = −4.8108807`. The gap is still `m = 0.5`, from `k = 0`. The 1024×1024 diagonalization confirms all three.

</details>

### 7.4.3 Spin, Statistics and Causality

Two questions remain: what the quanta of `b†` are, and whether anticommuting fields are compatible with relativity.

#### The Charge and Spin of an Antiparticle

The charge `Q = ∫d³x ψ†ψ` of [§7.2.1](#721-the-lagrangian-and-the-hamiltonian) becomes, by the steps that gave `H`,

    Q = ∫ d³p/(2π)³ Σ_s ( a_p^{s†}a_p^s − b_p^{s†}b_p^s ) + const.

The reordering that made `H` positive makes `Q` count `b`-quanta negatively: they are antiparticles. Spin works the same way. At rest the spin is `∫ψ†(Σ_z/2)ψ`, and a `b†b` term enters with the opposite sign of the spinor matrix element. Since `v(0, 0)` has its large components along `η₀ = (0, 1)`, spin down, `b^{0†}|0⟩` has spin *up*: electron and positron with the same label `s` have the same spin, as charge conjugation (Example 7.21) requires.

**Example 7.30** (The charge and spin of an antiparticle). The program evaluates `w†(Σ_z/2)w/2m` for the rest spinors `w = u(0, s)` and `v(0, s)`, and the spin of the corresponding quanta:

```text
--- Example 7.30: The charge and spin of an antiparticle
  s   electron u(0, s)^dag (Sigma_z/2) u/2m   v(0, s)^dag (Sigma_z/2) v/2m   positron spin = minus that
  0   +0.500000                              -0.500000                          +0.500000
  1   -0.500000                              +0.500000                          -0.500000
off-diagonal v(0, 0)^dag Sigma_z v(0, 1) = 0.0; v(0, s)^dag v(0, s)/2m = 1 for both s
```

The positron column is the negative of the `v` column, as the reordering requires.

#### Causality and the Spin–Statistics Theorem

A measurement of `ψ(x)` itself would change the number of fermions by one; observables are bilinears, such as `ψ†ψ`. The identity `[AB, CD] = A{B, C}D − AC{B, D} + {A, C}DB − C{A, D}B` (Exercise 7.22) turns their commutators into anticommutators of fields, so causality requires `{ψ(x), ψ̄(y)} = 0` at spacelike separation. With the spin sums,

    {ψ(x), ψ̄(y)} = (i∂̸_x + m)[D(x − y) − D(y − x)],

with `D` the scalar two-point function of [§4.1.1](04-propagators.md#411-from-the-mode-expansion-to-dx--y). The bracket is the scalar commutator function of [§4.2.1](04-propagators.md#421-a-c-number-commutator), zero everywhere outside the light cone, and so are its derivatives. With commutators the same calculation gives `(i∂̸ + m)[D(x − y) + D(y − x)]`, and at spacelike separation both terms equal `D = mK₁(ms)/(4π²s)` at the invariant distance `s`: they add instead of cancelling. The Dirac field with commutators fails twice, on energy and on causality.

**Example 7.31** (Causality: the anticommutator vanishes outside the light cone). At the spacelike point `t = 0.5`, `r = 1` with `m = 1`, the program evaluates the regulated `D(t − iε, r) ∓ D(−t − iε, r)` from `wightman_function` for decreasing `ε` (cross-checking one value against the momentum integral of `pauli_jordan_numeric`), and compares a timelike point with the closed form in `pauli_jordan`:

```text
--- Example 7.31: Causality: the anticommutator vanishes outside the light cone
spacelike point t = 0.5, r = 1.0, m = 1.0: s = sqrt(r^2 - t^2) = 0.866025
   eps     D(t-ie) - D(-t-ie)   D(t-ie) + D(-t-ie)
   0.100   0.007316             0.042781
   0.010   0.000767             0.044553
   0.001   0.000077             0.044571
limits: 0 and 2 D(s) = 2 m K1(m s)/(4 pi^2 s) = 0.044571
timelike t = 1.5, r = 1.0: limit 0.033887i = i m J1(m sigma)/(4 pi sigma); regulated (eps = 1e-4) 0.033874i
```

The difference shrinks in proportion to `ε`; the sum tends to `2D(s) = 0.044571` at `s = 0.866`. Inside the light cone the difference tends to `i mJ₁(mσ)/(4πσ)`, the propagation of a real particle, which causality allows.

This is a case of the *spin–statistics theorem*, proved for free fields by Pauli (1940): in a Lorentz-invariant theory with positive energy and observables that commute at spacelike separation, fields of half-integer spin anticommute and fields of integer spin commute. Half-integer spin with commutators loses the positive energy, as here; integer spin with anticommutators loses causality. The exclusion principle behind the periodic table and the stability of matter follows from relativity and quantum mechanics together. In the path integral, fermions need anticommuting Grassmann variables, which a second course in quantum field theory develops.

#### Exercises

**Exercise 7.22.** Prove `[B, CD] = {B, C}D − C{B, D}`, deduce the four-term identity for `[AB, CD]`, and use it to show that `ψ̄(x)ψ(x)` and `ψ̄(y)ψ(y)` commute at spacelike separation.

<details><summary>Answer</summary>

Expand: `{B, C}D − C{B, D} = BCD + CBD − CBD − CDB = BCD − CDB`. Then `[AB, CD] = A[B, CD] + [A, CD]B`, and each commutator is replaced by the first identity. With `A = ψ̄(x)`, `B = ψ(x)`, `C = ψ̄(y)`, `D = ψ(y)`, every term contains `{ψ(x), ψ̄(y)}`, `{ψ̄(x), ψ(y)}`, or an anticommutator such as `{ψ(x), ψ(y)}` that vanishes identically; the first two vanish at spacelike separation.

</details>

**Exercise 7.23.** Why can't one decide to measure `ψ(x)`, as one measures `φ(x)` for a scalar?

<details><summary>Answer</summary>

`ψ(x)` changes the fermion number by one and anticommutes, rather than commutes, with `ψ(y)` at spacelike separation. As an observable it would let a measurement at `x` disturb one at `y` outside the light cone. Observables contain an even number of fermion fields, and no process changes the fermion number by an odd amount.

</details>

## Further reading

- P. A. M. Dirac, *The quantum theory of the electron*, Proceedings of the Royal Society of London A, 1928.
- P. Jordan and E. Wigner, *Über das Paulische Äquivalenzverbot*, Zeitschrift für Physik, 1928.
- W. Pauli, *The connection between spin and statistics*, Physical Review, 1940.
- H. Rauch, A. Zeilinger, G. Badurek, A. Wilfing, W. Bauspiess and U. Bonse, *Verification of coherent spinor rotation of fermions*, Physics Letters A, 1975.
- S. A. Werner, R. Colella, A. W. Overhauser and C. F. Eagen, *Observation of the phase shift of a neutron due to precession in a magnetic field*, Physical Review Letters, 1975.
- R. F. Streater and A. S. Wightman, *PCT, Spin and Statistics, and All That*, W. A. Benjamin, 1964.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
