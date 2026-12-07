
## 2.4 Kramers Degeneracy and Its Limits

The sign `Θ² = −1` produces a degeneracy that no unitary symmetry can: one that survives every T-invariant perturbation, with no group of operators behind it. This sub chapter proves Kramers' theorem, shows what happens when `Θ² = +1`, and ends with the mistakes of treating `Θ` as a matrix.

### 2.4.1 Kramers' Theorem

Kramers (1930) showed, from the structure of the wave equation of electrons with spin in an electric field, that paramagnetic ions with an odd number of electrons keep a twofold degeneracy of every level in a crystal, however low the symmetry of the site, while ions with an even number need not. Wigner (1932) traced the result to time reversal.

#### The Proof in Three Lines

For an antiunitary `Θ`, `⟨Θφ|Θχ⟩ = ⟨φ|χ⟩* = ⟨χ|φ⟩`. Put `φ = Θψ` and `χ = ψ`:

    ⟨Θ²ψ|Θψ⟩ = ⟨ψ|Θψ⟩.

If `Θ² = −1`, the left side is `−⟨ψ|Θψ⟩`. A number equal to its own negative is zero:

    ⟨ψ|Θψ⟩ = 0    for every ψ.

So `Θψ` is never a multiple of `ψ`. Now suppose `[H, Θ] = 0` and `Hψ = Eψ`. Then `H(Θψ) = ΘHψ = ΘEψ = E Θψ`, because `E` is real. The state `Θψ` has the same energy and is orthogonal to `ψ`. **Every level of a time-reversal-invariant system with `Θ² = −1`, that is with an odd number of electrons, is at least doubly degenerate.** The states `ψ, Θψ` form a *Kramers doublet*. Compare Section 2.2.1, where a group of operators (`S_±`) carried a state to its partners and breaking the group broke the degeneracy. Here one antiunitary operator does it, and electric fields, crystal fields of any symmetry and spin–orbit coupling, all T-even, cannot split the doublet. The protection depends on no size, only on a sign.

**Example 2.16** (Θv is orthogonal to v). The program draws 1000 random unit vectors (seed 3) for three systems with `Θ² = −1` and two with `Θ² = +1`, and records `|⟨v|Θv⟩|`:

@@OUT 2.16@@

For `Θ² = −1` the overlap is zero to rounding: Kramers' theorem before any Hamiltonian appears. For `Θ² = +1` it takes all values from nearly 0 to nearly 1; such systems have vectors with `Θv = v` (Section 2.4.2).

#### Kramers Pairs in Random Hamiltonians

To test that nothing but T-invariance is needed, `random_time_reversal_invariant_hamiltonian(U, rng)` averages a random Hermitian `A` with its time reverse:

```python
def random_time_reversal_invariant_hamiltonian(u, rng):
    d = u.shape[0]
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    a = (a + dagger(a)) / 2
    return (a + time_reverse_operator(u, a)) / 2
```

Since `Θ` applied twice to `A` gives `A` back (`(UU*) A (UU*)† = A` for `UU* = ±1`), the average commutes with `Θ`. `kramers_pair_splittings` then returns `E₂ − E₁, E₄ − E₃, …` of the sorted spectrum, which vanish when the levels come in pairs.

**Example 2.17** (Kramers pairs in random Hamiltonians). The program draws 200 random `Θ`-invariant Hamiltonians (seed 2) for each of six systems, three with `Θ² = −1` and three with `Θ² = +1`. For the half-integer systems it reports the largest splitting within the pairs; for the integer ones, the smallest spacing between any two levels in any sample:

@@OUT 2.17@@

With entries of order 1, a pair splitting below `10⁻¹²` is exact degeneracy. In 600 integer-spin samples the closest two levels come is 0.045. Three spins ½ give four doublets, two spins ½ none: the theorem counts half-integer spins, not dimensions.

#### Only a Magnetic Field Splits a Kramers Pair

A magnetic field couples to the T-odd `L + 2S`, so `H₀ + bS_z` is not T-invariant and the doublet may split; to first order, by degenerate perturbation theory (the quantum mechanics book, §11.3.1), diagonalize `bS_z` within the doublet. A T-even `V`, however large, cannot split it. Inside a doublet a T-even operator looks the same in both partners and does not connect them; a T-odd one has opposite values, like a compass needle and its reversed copy (Exercise 2.19).

**Example 2.18** (Only a magnetic field splits a Kramers pair). The program builds a random T-invariant `H₀` for spin ½ with three orbitals (seed 7), adds `bS_z` with `b = 10⁻³`, and compares the splitting of each doublet with the first-order prediction, the difference of the eigenvalues of `S_z` projected on the doublet. It then adds a T-even perturbation of strength 0.5:

@@OUT 2.18@@

The field splits each doublet linearly, with the slope (the doublet's effective `g` factor along `z`) predicted to six digits by degenerate perturbation theory. The T-even perturbation, half the size of `H₀`, moves every level and splits none. The notebook draws both as level curves.

#### Exercises

**Exercise 2.19.** Let `ψ, Θψ` be a Kramers pair and `A` Hermitian. Show that `⟨Θψ|A|Θψ⟩ = ⟨ψ|A|ψ⟩` if `A` is T-even and `−⟨ψ|A|ψ⟩` if `A` is T-odd, and that `⟨ψ|A|Θψ⟩ = 0` for T-even `A`. Check with a random T-even `A` and with `S_z`.

<details><summary>Answer</summary>

Let `ΘAΘ⁻¹ = εA` with `ε = ±1`, so `AΘ = εΘA`. Then `⟨Θψ|A|Θψ⟩ = ε⟨Θψ|ΘAψ⟩ = ε⟨Aψ|ψ⟩ = ε⟨ψ|A|ψ⟩`, using `⟨Θφ|Θχ⟩ = ⟨χ|φ⟩` and the Hermiticity of `A`. For the off-diagonal element with `ε = +1`, write `ψ = −Θ(Θψ)` (because `Θ² = −1`): `⟨ψ|AΘψ⟩ = ⟨ψ|ΘAψ⟩ = −⟨Θ(Θψ)|Θ(Aψ)⟩ = −⟨Aψ|Θψ⟩ = −⟨ψ|AΘψ⟩`. The element equals its own negative and vanishes. The program takes the lowest eigenvector of a random T-invariant `H` (seed 9) and finds `⟨A⟩ = −0.036768` in both partners for a random T-even `A`, and `⟨S_z⟩ = +0.063150` and `−0.063150`; the element `⟨ψ|A|Θψ⟩` is below `10⁻¹²`.

</details>

**Exercise 2.20.** An atom with one valence electron sits in an electric field of arbitrary direction and strength. How many-fold degenerate are its levels, at least? What changes if a second electron is added, and what if a weak magnetic field is switched on?

<details><summary>Answer</summary>

The electric field, Coulomb forces and spin–orbit coupling are T-even, and the atom has an odd number of electrons (closed shells hold pairs), so `Θ² = −1`: every level is at least a doublet. With two valence electrons `Θ² = +1` and nothing is protected. A magnetic field splits the doublets linearly, as in Example 2.18; that is the splitting electron-spin resonance measures.

</details>

### 2.4.2 Integer Spin: No Protection

When `Θ² = +1` there is no Kramers theorem. Time reversal still constrains such systems: it makes their Hamiltonians real.

#### Real Bases When Θ² = +1

If `Θ² = +1`, start from any vector `v` and form `w = v + Θv`. Then `Θw = Θv + Θ²v = w`, so `w` is invariant (if `w = 0`, use `iv` instead). Repeating in the orthogonal complement builds an orthonormal basis of invariant vectors, `Θe_k = e_k`. In such a basis `Θ` is just complex conjugation of the components: `Θ(Σ c_k e_k) = Σ c_k* e_k`. A T-invariant `H` then has a real matrix in this basis (Exercise 2.22): conjugating the components and applying `H` commute, which is only possible if the matrix elements are real.

For spin 1 the invariant basis is familiar from chemistry. `U = exp(−iπJ_y)` maps `|1⟩ → |−1⟩`, `|0⟩ → −|0⟩`, `|−1⟩ → |1⟩`, and the three vectors

    (|1⟩ + |−1⟩)/√2,    i|0⟩,    i(|1⟩ − |−1⟩)/√2

are invariant. Up to phases they are the Cartesian states that transform like `y`, `z` and `x`. Real `p_x, p_y, p_z` orbitals exist for the same reason.

**Example 2.19** (A real basis for integer spin). The program prints `U` for spin 1, checks the three invariant vectors, and transforms a random T-invariant Hamiltonian of spin 1 with two orbitals (seed 5) to the invariant basis:

@@OUT 2.19@@

Imaginary parts of order 1 in the `|m⟩` basis vanish in the invariant basis. With `Θ² = +1`, time reversal causes not degeneracy but reality.

#### Crystal Fields and Zero-Field Splitting

A spin-1 ion such as Ni²⁺ feels the crystal field of its neighbours through spin–orbit coupling, giving an effective Hamiltonian quadratic in `S`:

    H = D S_z² + E(S_x² − S_y²).

Each term contains two factors of `S`, so `S → −S` leaves it unchanged: `H` is T-even. In the basis `m = 1, 0, −1`, `S_z²` is `diag(1, 0, 1)`, and `S_x² − S_y² = (S_+² + S_−²)/2` connects only `|1⟩` and `|−1⟩`, with element 1. The levels are `0` (state `|0⟩`) and `D ± E` (states `(|1⟩ ± |−1⟩)/√2`). With `E = 0`, `|±1⟩` are degenerate by axial symmetry, not Kramers; a rhombic `E` splits them, as `Θ² = +1` allows. This is zero-field splitting.

**Example 2.20** (A spin-1 ion in a crystal field). For `D = 1`, `E = 0.2`, the program diagonalizes `H`, checks T-invariance with `time_reverse_operator`, and prints the eigenvectors and their `⟨S_z⟩`:

@@OUT 2.20@@

Every level has `⟨S_z⟩ = 0`: the crystal field has *quenched* the moment. A nondegenerate level with `Θ² = +1` can be chosen invariant, `Θψ = ψ`, and then every T-odd observable has `⟨ψ|A|ψ⟩ = −⟨ψ|A|ψ⟩ = 0` by the identity of Exercise 2.19. A Kramers doublet escapes this argument: its states are not Θ-invariant, and the two partners can carry opposite moments, as in Example 2.18.

#### Level Repulsion

Integer-spin levels also avoid each other. The non-crossing rule of the quantum mechanics book, §7.4.2, explains it: degeneracy of a real symmetric 2 × 2 matrix needs two conditions (`a = d`, `b = 0`), which a one-parameter path meets only by accident. For random real symmetric matrices the probability of a spacing `s` vanishes like `s` (Wigner's surmise), while uncorrelated levels have no such hole.

**Example 2.21** (Level repulsion along a T-even path). Following the notebook, the program takes two random T-invariant Hamiltonians (seed 7) and follows the levels of `H₁ cos λ + H₂ sin λ` over `λ ∈ [0, π]`, a T-even path. It then compares the fraction of small spacings in 2000 random spin-1 Hamiltonians with that of three independent Gaussian numbers:

@@OUT 2.21@@

For spin ½ the curves move in rigid pairs that never meet each other; for spin 1 the levels approach and turn away, never closer than 0.25. Among 2000 random spin-1 Hamiltonians, spacings below a tenth of the mean are about ten times rarer than for three uncorrelated numbers. Level repulsion is the statistical shadow of the non-crossing rule.

#### Exercises

**Exercise 2.21.** For spin 1, find three orthonormal vectors with `Θv = v`.

<details><summary>Answer</summary>

`U = exp(−iπJ_y)` maps `|1⟩ → |−1⟩`, `|0⟩ → −|0⟩` and `|−1⟩ → |1⟩` (the matrix printed in Example 2.19). Then `(|1⟩ + |−1⟩)/√2`, `i|0⟩` and `i(|1⟩ − |−1⟩)/√2` are invariant. The `i` is needed: `K` turns `i|0⟩` into `−i|0⟩`, and `U` turns that back into `+i|0⟩`; similarly `K` turns `i(|1⟩ − |−1⟩)` into `−i(|1⟩ − |−1⟩)` and `U` maps that to `−i(|−1⟩ − |1⟩) = i(|1⟩ − |−1⟩)`. The program confirms `Θv = v` to `10⁻¹⁵`. Up to phases these are the Cartesian states transforming like `y`, `z` and `x` (`|x⟩ ∝ (|−1⟩ − |1⟩)/√2`, `|y⟩ ∝ i(|1⟩ + |−1⟩)/√2`, `|z⟩ = |0⟩`): that is why real `p_x, p_y, p_z` orbitals exist.

</details>

**Exercise 2.22.** Let `e_k` be an orthonormal basis with `Θe_k = e_k`. Show that the matrix of a T-invariant `H` in this basis is real.

<details><summary>Answer</summary>

Using `⟨Θφ|Θχ⟩ = ⟨φ|χ⟩*` and `ΘH = HΘ`: `H_kl = ⟨e_k|He_l⟩ = ⟨Θe_k|ΘHe_l⟩* = ⟨Θe_k|HΘe_l⟩* = ⟨e_k|He_l⟩* = H_kl*`. So every element is real, and the Hermitian matrix is real symmetric. Example 2.19 finds imaginary parts below `10⁻¹⁵` after the change of basis.

</details>

**Exercise 2.23.** Add a field `bS_z` to the crystal-field Hamiltonian of Example 2.20. Find the levels, and say which move linearly and which quadratically in `b` for small `b`, with `E = 0.2` and with `E = 0`.

<details><summary>Answer</summary>

`bS_z` is diagonal, `diag(b, 0, −b)`. `|0⟩` is untouched at energy 0. In the `|±1⟩` block the matrix is `[[D + b, E], [E, D − b]]`, with eigenvalues `D ± √(E² + b²)`. For `E = 0.2` and small `b` the shift is quadratic, `±b²/(2E)`: at `b = 0.05` the program finds levels `0, 0.793845, 1.206155`, so the top level has moved by `0.006155`, close to `b²/(2E) = 0.00625`. For `E = 0` the levels are `D ± b`, linear. A quenched moment (`⟨S_z⟩ = 0` in each level) can only respond at second order, through the field mixing the two levels; an unquenched doublet responds at first order.

</details>

### 2.4.3 Where It Fails: Θ Is Not a Matrix

It is tempting to treat `Θ = UK` as the matrix `U`: to diagonalize it, or to say it commutes with `H` when `UH = HU`. Both are wrong.

#### Eigenvalues and Commutators of an Antiunitary Operator

The matrix `−iσ_y` has eigenvalues `±i`, which suggests "time-reversal eigenstates" with eigenvalues `±i`. But for an antilinear operator the phase of an eigenvalue means nothing. If `Θψ = λψ`, then for the same ray

    Θ(e^{iα}ψ) = e^{−iα} λψ = e^{−2iα} λ (e^{iα}ψ),

so multiplying the vector by a phase changes the "eigenvalue" by `e^{−2iα}`. Only `|λ|` is meaningful. And when `Θ² = −1` there are no eigenvectors at all: `Θψ = λψ` would give `Θ²ψ = Θ(λψ) = λ*Θψ = |λ|²ψ`, which cannot equal `−ψ`. Kramers' `⟨ψ|Θψ⟩ = 0` says the same thing more strongly.

The second mistake concerns commuting. `[H, Θ] = 0` means `ΘHψ = HΘψ` for all `ψ`, that is `U(Hψ)* = HUψ*`, or

    U H* U† = H,

not `UH = HU`. The two conditions agree only for real `H`. This is why the module builds its random Hamiltonians as `(A + UA*U†)/2`.

**Example 2.22** (Eigenvalues of the matrix U are not properties of Θ). The program diagonalizes the matrix `−iσ_y` and tests its eigenvectors against `Θ`; multiplies an invariant spin-1 vector by `e^{0.4i}` and computes its "eigenvalue"; and builds a Hamiltonian `H = A ⊗ 1 + B ⊗ σ_y` (seed 4) for spin ½ with three orbitals, which commutes with the matrix `U = 1 ⊗ (−iσ_y)`:

@@OUT 2.22@@

The eigenvectors of the matrix `U` satisfy `⟨e|Θe⟩ = 0` like every spinor. The phase `0.4` turns the invariant vector's eigenvalue into `e^{−0.8i}`. The Hamiltonian that commutes with the matrix `U` is far from T-invariant and has no Kramers pairs.

#### Dyson's Threefold Way

Time reversal sorts Hamiltonians into three classes, and Dyson (1962) called this the *threefold way*:

| symmetry | form of `H` | real parameters, `N = 2n` |
|---|---|---|
| no time reversal | complex Hermitian | `N²` |
| `Θ² = +1` | real symmetric | `N(N + 1)/2` |
| `Θ² = −1` | quaternion-real | `n(2n − 1)` |

For `Θ² = −1` there is no real basis, but there is the next best thing. In a basis of Kramers-paired spin-½ states, with `U = 1 ⊗ (−iσ_y)`, the condition `UH*U† = H` makes each 2 × 2 block of `H` take the form `a·1 + i(b·σ)` with real `a` and real `b`. Such matrices multiply like quaternions `a + b₁i + b₂j + b₃k`, so `H` is a Hermitian matrix of quaternions, and each quaternion eigenvalue is a Kramers doublet. The three classes are the three associative real division algebras, the real numbers, the complex numbers and the quaternions. In random-matrix theory they are the orthogonal, unitary and symplectic ensembles, with level repulsion of order 1, 2 and 4.

**Example 2.23** (Dyson's threefold way: counting parameters). The program computes the dimension of the real vector space of T-invariant Hermitian 6 × 6 matrices as the kernel of the real-linear map `H → UH*U† − H`, by singular-value decomposition, and checks the quaternion form of each block:

@@OUT 2.23@@

The counts `36, 21, 15` match the table, and the blocks are quaternion-real to rounding.

#### Exercises

**Exercise 2.24.** Prove that an antiunitary `Θ` with `Θ² = −1` has no eigenvectors, and that for any antiunitary operator the phase of an eigenvalue can be changed at will.

<details><summary>Answer</summary>

If `Θψ = λψ` with `ψ ≠ 0`, then `Θ²ψ = Θ(λψ) = λ*Θψ = λ*λψ = |λ|²ψ`. With `Θ² = −1` this says `−ψ = |λ|²ψ`, impossible since `|λ|² ≥ 0`. For the phase: `Θ(e^{iα}ψ) = e^{−iα}λψ = (e^{−2iα}λ)(e^{iα}ψ)`, so the vector `e^{iα}ψ`, which represents the same ray, has eigenvalue `e^{−2iα}λ`. Choosing `α = arg(λ)/2` makes the eigenvalue `|λ|`, which is why the invariant vectors of Section 2.4.2 could be chosen with eigenvalue exactly 1. Example 2.22 finds the phase `−0.8` for `α = 0.4`.

</details>

**Exercise 2.25.** Show that the T-invariant Hermitian matrices of `n` Kramers doublets form a real vector space of dimension `n(2n − 1)`, and that those with `Θ² = +1` in dimension `N` form one of dimension `N(N + 1)/2`.

<details><summary>Answer</summary>

`Θ² = +1`: in an invariant basis `H` is real symmetric, with `N` diagonal and `N(N − 1)/2` independent off-diagonal real entries, `N(N + 1)/2` in all. `Θ² = −1`: `H` is an `n × n` Hermitian matrix of quaternion blocks `a + i b·σ`. The `n` diagonal blocks must be Hermitian, which forces `b = 0` there (`i b·σ` is anti-Hermitian), leaving one real number each, `n` in all, the doublet energies. The `n(n − 1)/2` blocks above the diagonal are free, four real numbers each, and the blocks below follow by Hermiticity. Total `n + 2n(n − 1) = n(2n − 1)`. The program finds `1, 6, 15, 28` for `n = 1 … 4` by the kernel computation of Example 2.23, and `N(N + 1)/2` for the real case.

</details>

## Further reading

- E. P. Wigner, *Group Theory and Its Application to the Quantum Mechanics of Atomic Spectra*, Academic Press, 1959.
- E. Wigner, *Über die Operation der Zeitumkehr in der Quantenmechanik*, Nachrichten der Gesellschaft der Wissenschaften zu Göttingen, Math.-Phys. Klasse, 1932.
- H. A. Kramers, *Théorie générale de la rotation paramagnétique dans les cristaux*, Proceedings of the Royal Academy of Sciences Amsterdam, 1930.
- F. J. Dyson, *The threefold way. Algebraic structure of symmetry groups and ensembles in quantum mechanics*, Journal of Mathematical Physics, 1962.
- V. Bargmann, *Note on Wigner's theorem on symmetry operations*, Journal of Mathematical Physics, 1964.
- M. H. Stone, *On one-parameter unitary groups in Hilbert space*, Annals of Mathematics, 1932.
- E. Noether, *Invariante Variationsprobleme*, Nachrichten der Gesellschaft der Wissenschaften zu Göttingen, Math.-Phys. Klasse, 1918.
- O. Laporte, *Die Struktur des Eisenspektrums*, Zeitschrift für Physik, 1924.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- S. Weinberg, *The Quantum Theory of Fields, Volume I: Foundations*, Cambridge University Press, 1995.
- L. E. Ballentine, *Quantum Mechanics: A Modern Development*, World Scientific, 1998.
