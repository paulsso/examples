
## 12.2 The Dirac Equation

Dirac (1928) traced the trouble to the second time derivative and asked for an equation of first order in time whose solutions still obey `E² = p² + m²`.

### 12.2.1 Factoring the Square Root

The task is to write `p² + m²` as the square of something linear in `p`. Real numbers cannot factor `x² + y²` either; complex numbers can, `(x + iy)(x − iy)`, and matrices factor `p² + m²`.

#### Why Four Components

Dirac's ansatz is a Hamiltonian linear in momentum,

    i∂_tψ = Hψ,    H = α·p + βm,

with four constant coefficients `α₁, α₂, α₃, β`. Squaring it while keeping the order of products,

    H² = ½ Σ_ij {α_i, α_j} p_ip_j + m Σ_i {α_i, β} p_i + β²m²,

so `H² = p² + m²` for every `p` requires

    {α_i, α_j} = 2δ_ij,    {α_i, β} = 0,    β² = 1.

Numbers cannot anticommute, so these are matrices and `ψ` has several components. `H` is Hermitian, so each matrix is Hermitian with square 1 and eigenvalues `±1`. Each is also traceless: `Tr α_i = Tr(α_iββ) = −Tr(βα_iβ) = −Tr α_i`, by anticommuting and then using cyclicity. Equal numbers of `+1`s and `−1`s make the dimension even.

Could it be 2? The quantum mechanics book showed (its §8.2.2) that `{a·σ, b·σ} = 2(a·b)`. Every traceless Hermitian 2×2 matrix is some `c·σ`, so four mutually anticommuting ones would need four mutually perpendicular vectors in three dimensions. There is no room, and the smallest choice is 4×4.

**Example 12.7** (No 2×2 matrices will do). The program checks the anticommutator identity for random vectors, and then asks the question as linear algebra: what is the dimension of the space of matrices `M` with `{M, σ_i} = 0` for all three `σ_i`, and of 4×4 matrices with `{M, α_i} = 0`?

<<OUT 12.7>>

In 2×2 only `M = 0` works. In 4×4 there is a two-dimensional family, spanned by `β` and `βγ⁵` (with the `γ⁵` defined below). All the matrices are traceless.

#### The Gamma Matrices and the Clifford Algebra

The *Dirac representation* puts Pauli matrices into blocks:

    β = [[I, 0], [0, −I]],    α_i = [[0, σ_i], [σ_i, 0]].

`{α_i, α_j}` is block-diagonal with entries `{σ_i, σ_j} = 2δ_ij`, and `β` flips the sign of the lower row, so `βα_i = −α_iβ`. Any other solution is related to this one by a unitary change of basis (Pauli's fundamental theorem), so nothing physical depends on the choice.

To show the relativistic symmetry, multiply `i∂_tψ = (−iα·∇ + βm)ψ` by `β` and define `γ⁰ = β`, `γ^i = βα_i`:

    (iγ^μ∂_μ − m)ψ = 0,    {γ^μ, γ^ν} = 2g^{μν}.

This rule, the *Clifford algebra*, packs the three conditions on `α` and `β` into one line. `γ⁰` is Hermitian and the `γ^i` anti-Hermitian, summarized as `γ^μ† = γ⁰γ^μγ⁰`. The course builds the matrices with `dirac_gammas`, in the Dirac representation, `γ^i = [[0, σ_i], [−σ_i, 0]]`, or the Weyl one:

```python
gi = [np.block([[z2, s], [-s, z2]]) for s in PAULI]
if representation == "dirac":
    g0 = np.block([[SIGMA_0, z2], [z2, -SIGMA_0]])
elif representation == "weyl":
    g0 = np.block([[z2, SIGMA_0], [SIGMA_0, z2]])
```

and `dirac_hamiltonian(p, m)` assembles `α·p + βm` from them.

**Example 12.8** (The Clifford algebra in two representations). The program forms all 16 anticommutators in each representation and prints `β` and `α_z` row by row:

<<OUT 12.8>>

The entries are 0, ±1 and ±i, so the arithmetic is exact. `α_z` couples component 1 to 3 and 2 to 4 with the signs of `σ_z`. That pattern, upper spin-up to lower spin-up, makes the spin-up sector of a particle moving along `z` a 2×2 problem in Sub chapter 12.4.

#### Traces, γ⁵ and the Change of Representation

Calculations with the Dirac equation reduce to traces of gamma matrices, which follow from the Clifford algebra alone. A fifth matrix is useful,

    γ⁵ = iγ⁰γ¹γ²γ³.

In the *Weyl* (chiral) representation it is diagonal, and its eigenvalues `±1` split the spinor into two two-component *Weyl spinors* of opposite chirality, which decouple for a massless particle. The Dirac representation suits slow particles, where it separates large and small components. Changing representation is changing coordinates in the same room; the furniture, the algebra, stays put.

**Example 12.9** (Traces, γ⁵ and the change of representation). This is the theory text's first exercise: show `Tr(γ^μγ^ν) = 4g^{μν}`, `(γ⁵)² = 1`, `{γ⁵, γ^μ} = 0` and `Tr γ⁵ = 0`, and find the unitary from the Dirac to the Weyl representation.

By cyclicity `Tr(γ^μγ^ν) = ½Tr{γ^μ, γ^ν} = g^{μν}Tr I = 4g^{μν}`. For `(γ⁵)²`, sort the eight factors `γ⁰γ¹γ²γ³γ⁰γ¹γ²γ³` into pairs: the second `γ⁰` passes three gammas, the second `γ¹` two and the second `γ²` one, six swaps, so `(γ⁵)² = i²(γ⁰)²(γ¹)²(γ²)²(γ³)² = (−1)(1)(−1)³ = 1`. Each `γ^μ` anticommutes with three of the four factors of `γ⁵` and commutes with one, so `γ^μγ⁵ = −γ⁵γ^μ`. Finally `Tr γ⁵ = Tr(γ⁵γ⁰γ⁰) = −Tr(γ⁰γ⁵γ⁰) = −Tr γ⁵`, so `Tr γ⁵ = 0`. The map is

    U = (1/√2)[[I, −I], [I, I]],    γ_W^μ = Uγ_D^μU†.

The program checks each statement:

<<OUT 12.9>>

In the Dirac representation `γ⁵` is off-diagonal and swaps large and small components; after the change of basis it is `diag(−1, −1, 1, 1)`. `U` carries `γ⁵` along, since it is built from the `γ^μ`.

#### Exercises

**Exercise 12.7.** Prove that `β` is traceless, using only the anticommutation relations.

<details><summary>Answer</summary>

`Tr β = Tr(βα₁α₁) = Tr(α₁βα₁)` by cyclicity, and `α₁β = −βα₁` gives `Tr(α₁βα₁) = −Tr(βα₁α₁) = −Tr β`. So `Tr β = 0`: the argument for `α_i` with the roles of the matrices exchanged.

</details>

**Exercise 12.8.** Derive `(iγ^μ∂_μ − m)ψ = 0` from `i∂_tψ = (α·p + βm)ψ`, and show `γ^μ† = γ⁰γ^μγ⁰`.

<details><summary>Answer</summary>

With `p = −i∇`, `i∂_tψ + iα·∇ψ − βmψ = 0`. Multiplying by `β` and using `β² = 1` gives `iγ⁰∂₀ψ + iγ^i∂_iψ − mψ = 0`. For the adjoint, `γ⁰γ⁰γ⁰ = γ⁰ = γ⁰†`; and `γ^i† = α_iβ = −βα_i = −γ^i`, while `γ⁰γ^iγ⁰ = ββα_iβ = α_iβ = −γ^i`. The program checks `βα_i = γ^i`.

</details>

**Exercise 12.9.** Show that `Tr(γ^μγ^νγ^ργ^σ) = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ})`.

<details><summary>Answer</summary>

Move `γ^μ` to the right with `γ^μγ^ν = 2g^{μν} − γ^νγ^μ` three times:

    γ^μγ^νγ^ργ^σ = 2g^{μν}γ^ργ^σ − 2g^{μρ}γ^νγ^σ + 2g^{μσ}γ^νγ^ρ − γ^νγ^ργ^σγ^μ.

By cyclicity the last term has the same trace as the left side, so `2 Tr(γ^μγ^νγ^ργ^σ) = 8(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ})`. The program checks all 256 index combinations exactly.

</details>

### 12.2.2 Free Particles

For a free particle the equation is a 4×4 eigenvalue problem at each momentum.

#### The Spectrum ±√(p² + m²)

A plane wave `u e^{−i(Et − p·x)}` needs `H(p)u = Eu` with

    H(p) = [[m, σ·p], [σ·p, −m]].

By construction `H(p)² = (p² + m²)I`, so every eigenvalue is `±E_p = ±√(p² + m²)`, and `Tr H = 0` makes two of each: two bands separated by a gap `2m`, each doubly degenerate. The Dirac equation keeps the Klein–Gordon dispersion, and with it the negative energies; what it removes is the negative density.

**Example 12.10** (The free Dirac spectrum). The program diagonalizes `dirac_hamiltonian` for `p = 0.75 ẑ`, `m = 1`, then for 100 random momenta and masses (seeded), and checks `H² = E²` for `p = (0.3, −0.4, 1.2)`:

<<OUT 12.10>>

Every spectrum is `−E, −E, +E, +E` to `10⁻¹²`.

#### Large and Small Components

Write `u = (φ, χ)` in two-component blocks. The lower row of `Hu = Eu` gives `χ = σ·p φ/(E + m)`, so the positive-energy spinors are

    u₊ = (φ, σ·p φ/(E + m))

for any two-component `φ`. The lower block is smaller by `|p|/(E + m)`, the ratio in Example 12.2's `E − m = p²/(E + m)`. For a slow particle it is `p/2m = v/2`, so the lower components are a relativistic correction, the *small components*, and the upper ones the *large components*. For an ultrarelativistic particle the ratio tends to 1. A slow Dirac particle is a Pauli spinor with a faint shadow.

**Example 12.11** (Large and small components). The program diagonalizes the spin-up sector of `H` for `p` along `z` and prints the ratio of the third component to the first, against `p/(E + m)` and `v/2 = p/2E`:

<<OUT 12.11>>

At the hydrogen speed `p = αm` the small component is `α/2 = 0.0036` of the large one, which is why the two-component Pauli equation of [Chapter 9](09-atomic-structure.md#91-the-fine-structure-of-hydrogen) describes the atom so well. At `p = 0.75m` the ratio is exactly `1/3`, at `p = 10m` it is 0.905, and the slow-particle estimate `v/2` is then off by almost a factor 2.

#### A Positive Density

Multiply the Dirac equation by `ψ†`, its adjoint by `ψ`, and add. Because `α` and `β` are Hermitian the mass terms cancel and

    ∂_t(ψ†ψ) + ∇·(ψ†αψ) = 0.

The density `ρ = ψ†ψ = Σ|ψ_a|²` is positive for every state, of either sign of energy, and the Klein–Gordon problem is gone. The current is `j = ψ†αψ`, so `α` plays the role of velocity; covariantly `j^μ = ψ̄γ^μψ` with the *Dirac adjoint* `ψ̄ = ψ†γ⁰`. Inside the positive band, with projector `P₊ = (1 + H/E)/2` (Exercise 12.11), a short calculation gives `P₊αP₊ = (p/E)P₊`: there `α` acts as the classical velocity `p/E`. In the negative band it acts as `−p/E`.

**Example 12.12** (A positive density and the velocity of free states). For `p = (0.3, −0.4, 1.2)` the program prints the density and mean velocity of the four normalized eigenvectors, and checks `P₊αP₊ = (p/E)P₊` as a matrix identity:

<<OUT 12.12>>

All four states have `ρ = 1`, including the negative-energy ones. Positive-energy states move at the group velocity `p/E`; negative-energy states move against their momentum, like the Klein–Gordon waves of Example 12.3. The identity says nothing about `α` *between* the bands, and those matrix elements produce the Zitterbewegung of Example 12.26.

#### Exercises

**Exercise 12.10.** Find the negative-energy spinor for momentum `p ẑ` in the spin-up sector and check that it is orthogonal to `u₊`.

<details><summary>Answer</summary>

The upper row of `Hv = −Ev` gives `φ = −σ·pχ/(E + m)`, so `v = (−σ·pχ/(E + m), χ)`, with the *lower* block large. For spin up, `u₊ = (1, 0, p/(E + m), 0)` and `v = (−p/(E + m), 0, 1, 0)`, with inner product `−p/(E + m) + p/(E + m) = 0`. For `p = 0.75`, `p/(E + m) = 1/3`; the program confirms `Hv = −Ev` and `u·v = 0`.

</details>

**Exercise 12.11.** Show that `P± = (1 ± H/E)/2` are complementary orthogonal projectors of rank 2.

<details><summary>Answer</summary>

`P±² = (1 ± 2H/E + H²/E²)/4 = P±` since `H² = E²`; `P₊P₋ = (1 − H²/E²)/4 = 0`; `P₊ + P₋ = 1`. The rank is `Tr P± = (4 ± Tr H/E)/2 = 2`. The program checks `P₊P₋ = 0` and `Tr P₊ = 2`.

</details>

### 12.2.3 Spin, Helicity and Total Angular Momentum

Each band is doubly degenerate, but not by spin along a fixed axis, which is not conserved.

#### Spin Alone Is Not Conserved

The spin operator is `S = Σ/2` with `Σ_i = diag(σ_i, σ_i)`. It commutes with `β` but not with `α·p`: from `[α_x, Σ_z] = −2iα_y` and `[α_y, Σ_z] = 2iα_x`,

    [H, Σ_z] = 2i(p_yα_x − p_xα_y),

which vanishes only for `p` along `z`. The *helicity* `Σ·p̂`, spin along the motion, does commute with `H`: in block form `α·p = [[0, σ·p], [σ·p, 0]]` and `Σ·p = diag(σ·p, σ·p)` obviously commute. Its eigenvalues `±1` label the two states of each band.

**Example 12.13** (Spin is not conserved, helicity is). This is the theory text's third exercise: diagonalize `H(p)` for `p = (0.3, −0.4, 1.2)`, `m = 1`, and find which spin operators commute with `H`. Here `p² = 1.69`, so `E = ±√2.69 = ±1.640122`, each twice. Since `(p_yα_x − p_xα_y)² = p_⊥²I` with `p_⊥² = 0.25`, the Frobenius norm of the commutator, `√Tr(C†C)`, is `2√(4p_⊥²) = 4|p_⊥| = 2`:

<<OUT 12.13>>

Within the positive pair, helicity takes the values `−1` and `+1`. Spin along a fixed axis is not a good quantum number for a moving Dirac particle; spin along its motion is.

#### Rotations and J = L + Σ/2

`L = x × p` does not commute with `H` either: `[H, L_z] = −i(p_yα_x − p_xα_y)` (Exercise 12.12), exactly minus half of `[H, Σ_z]`. So

    [H, J] = 0,    J = L + Σ/2.

Nobody put spin into the Dirac equation. First order in time forced four components, and rotational invariance then forced `Σ/2` into the generator of rotations. Equivalently, a rotation by `θ` about `z` turns the momentum and multiplies the spinor by `exp(−iθΣ_z/2)`:

    U(θ) H(p) U(θ)† = H(R_z(θ)p),    U(θ) = exp(−iθΣ_z/2).

**Example 12.14** (Rotations act on momentum and spinor together). The program checks the identity for `θ = 0.7` and `p = (0.3, −0.4, 1.2)`, and evaluates `U` at `2π` and `4π`:

<<OUT 12.14>>

A rotation by `2π` multiplies every Dirac spinor by `−1`, the sign the quantum mechanics book met for Pauli spinors (its §8.4.3), and the reason time reversal squares to `−1` on spin ½ ([§2.3.2](02-time-reversal.md#232-time-reversal-with-spin)): the film must run backwards twice before a spinor returns to itself. In hydrogen, `J` and parity label the Dirac levels by `j` and by whether the large components have `l = j − ½` or `l = j + ½`, coupled with the Clebsch–Gordan coefficients of [§3.2.2](03-clebsch-gordan.md#322-racahs-closed-form).

#### Exercises

**Exercise 12.12.** Derive `[H, L_z] = −i(p_yα_x − p_xα_y)` and hence `[H, L_z + Σ_z/2] = 0`.

<details><summary>Answer</summary>

The matrices commute with `L_z = xp_y − yp_x`, so `[H, L_z] = α_x[p_x, L_z] + α_y[p_y, L_z]`. With `[p_x, x] = [p_y, y] = −i`, `[p_x, L_z] = −ip_y` and `[p_y, L_z] = ip_x`, so `[H, L_z] = −i(p_yα_x − p_xα_y)`. Adding `[H, Σ_z/2] = i(p_yα_x − p_xα_y)` gives zero.

</details>

**Exercise 12.13.** Show that for `p` along `z`, `Σ_z` commutes with `H`. Why does this not contradict Example 12.13?

<details><summary>Answer</summary>

With `p_x = p_y = 0` the commutator vanishes; the program finds `‖[H, Σ_z]‖ = 0` for `p = (0, 0, 1.3)`. Along the momentum, `Σ_z` *is* the helicity. Example 12.13 concerns spin perpendicular to the momentum. For `p` along `z`, as in Sub chapter 12.4, spin-up stays spin-up and the problem splits into two 2×2 blocks.

</details>
