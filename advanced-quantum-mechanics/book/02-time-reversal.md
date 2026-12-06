# Chapter 2 — Symmetries, Conservation Laws and Time Reversal

A symmetry is a change of point of view that the physics cannot detect. Rotate the laboratory, move it a metre to the left, look at it in a mirror, or play the film of an experiment backwards, and ask whether the laws still hold. When they do, quantum mechanics hands back three things at once: an operator that carries out the change, a quantity that does not change in time, and a pattern of degenerate energy levels. The first course met these one by one: the parity of the square-well states, the conservation of angular momentum in a central potential, the `(2l + 1)`-fold degeneracy of a rotationally invariant level. This chapter shows that they are one theorem seen from three sides, and it adds the symmetry the first course left out: time reversal.

Time reversal is the strangest of the symmetries, and the most useful. It cannot be represented by a unitary operator, as every other symmetry in this book is. It is *antiunitary*: it conjugates complex numbers as it acts. For a particle with half-integer spin its square is `−1`, so reversing time twice does not give back the state but its negative. From that minus sign follows Kramers' theorem: every energy level of a system with an odd number of electrons is at least doubly degenerate, whatever electric fields, crystal fields or spin–orbit forces act on it. Only a magnetic field can split such a pair. This one fact underlies paramagnetic salts, solid-state spin qubits and topological insulators.

After this chapter you will be able to say why Wigner's theorem allows only unitary and antiunitary symmetries, build translations and rotations from their generators, turn a symmetry into a conservation law, a degeneracy or a selection rule, construct `Θ = exp(−iπJ_y/ħ)K` for any spin, prove Kramers' theorem, and avoid treating `Θ` as if it were the matrix inside it. [Chapter 1](01-density-operators.md) gave the states; this chapter gives the transformations that act on them. [Chapter 3](03-clebsch-gordan.md) continues with the rotation group, adding angular momenta and proving the Wigner–Eckart theorem; [Chapter 9](09-atomic-structure.md#92-atoms-in-a-magnetic-field) splits Kramers doublets with a magnetic field in real atoms (the Zeeman effect); [Chapter 12](12-dirac.md#1223-spin-helicity-and-total-angular-momentum) builds the Dirac equation, whose spinors share the `2π` sign behind `Θ² = −1`.

The units are `ħ = 1` throughout: angular momenta in units of `ħ`, angles in radians, model Hamiltonians in arbitrary energy units; the grid examples use `ħ = m = ω = 1`, and the hydrogen matrix element is in atomic units. The operators come from the course module `aqm.py`. The program `book/examples/ch02.py` prints and checks every number below, and the notebook `notebooks/ch02-time-reversal.ipynb` plots the rotation characters, the level-spacing histograms and the level curves that this text describes in words.

## 2.1 Symmetry Operators and Wigner's Theorem

Before conservation laws or degeneracies, there is a more basic question: what kind of operator can a symmetry be? The answer, Wigner's theorem, is short to state and has one surprise in it. A symmetry must preserve probabilities. That requirement allows exactly two kinds of operator, unitary and antiunitary, and nothing else. This sub chapter sets up the two kinds, then builds the continuous symmetries, translations and rotations, from their generators.

### 2.1.1 What a Symmetry Is

A symmetry is a change of description that leaves every prediction unchanged. In quantum mechanics the predictions are probabilities, so this section starts there.

#### Rays and Transition Probabilities

A quantum state is a vector `|ψ⟩` in a Hilbert space, but not every feature of the vector is physical. Multiplying it by a phase, `|ψ⟩ → e^{iα}|ψ⟩`, changes no measurable number (the quantum mechanics book, §2.1.2). The physical state is the whole set `{e^{iα}|ψ⟩}` of phase multiples, called a *ray*; the density operator `|ψ⟩⟨ψ|` of [Chapter 1](01-density-operators.md#111-from-state-vectors-to-density-operators) is a convenient name for it.

What experiments measure, in the end, are *transition probabilities*: prepare the system in state `ψ`, test whether it is in state `φ`, and count how often the answer is yes. The Born rule gives

    P(ψ → φ) = |⟨φ|ψ⟩|²,

for normalized vectors, a number that depends only on the two rays.

A *symmetry* is a one-to-one map `ψ → ψ′` of rays onto rays that preserves every transition probability:

    |⟨φ′|ψ′⟩|² = |⟨φ|ψ⟩|²    for all ψ, φ.

Think of two observers who describe the same laboratory, one standing on the bench and one standing on the ceiling. They write different vectors for the same physical situation, but they must agree on every count in every detector. A symmetry is the dictionary that translates one observer's states into the other's.

The definition asks nothing about linearity, and the map acts on rays, not vectors. Wigner asked how much structure such a map is forced to have.

**Example 2.1** (What a symmetry must preserve). The program draws two random normalized states `φ, ψ` in `C³` and a random unitary matrix `U`. It compares `|⟨φ|ψ⟩|²` before and after four maps: `U`, complex conjugation of the components (`K`), conjugation followed by `U`, and separate random phases on the two kets. A fifth map, `S = diag(1, 2, 1)` followed by renormalization, is invertible and maps rays to rays, but it is not unitary:

```text
--- Example 2.1: What a symmetry must preserve
|<phi|psi>|^2                      = 0.30437516
after a random unitary U           = 0.30437516
after complex conjugation K        = 0.30437516
after U K                          = 0.30437516
after separate phases on each ket  = 0.30437516
after S = diag(1, 2, 1), renormed  = 0.57016423
```

The first four agree to every digit. `U` preserves the inner product, `K` conjugates it, and the phases cancel in the modulus. `S` stretches one axis, changes the angles between vectors, and nearly doubles the probability, so it is not a symmetry.

#### Unitary and Antiunitary Operators

Two kinds of map pass the test of Example 2.1. A *unitary* operator `U` is linear and preserves inner products,

    U(aψ + bφ) = aUψ + bUφ,     ⟨Uφ|Uψ⟩ = ⟨φ|ψ⟩.

An *antiunitary* operator `A` is *antilinear*, meaning that it conjugates the numbers it passes,

    A(aψ + bφ) = a* Aψ + b* Aφ,

and it replaces inner products by their complex conjugates,

    ⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩* = ⟨ψ|φ⟩.

The simplest antiunitary operator is complex conjugation `K` of the components in a chosen basis. Every antiunitary operator is a unitary matrix times `K`, `A = UK`, because `AK` is linear and preserves inner products (`K² = 1`). `K` depends on the basis, which matters in [Sub chapter 2.3](#23-time-reversal).

**Wigner's theorem** (proved in his 1931 book; English edition Wigner 1959) says that every symmetry, in the sense of the previous topic, is implemented by an operator on vectors that is either unitary or antiunitary, and that the operator is unique up to an overall phase. The proof is a patient piece of geometry (a clean version is Bargmann (1964), and another is in the first volume of Weinberg's *The Quantum Theory of Fields*); what matters here is the conclusion. There is no third kind. The phase freedom is real: `U` and `e^{iα}U` produce the same map of rays, which is why a rotation by `2π` can give `−1` on spinors without contradiction ([§2.1.2](#212-generators-translations-and-rotations)).

**Why continuous symmetries are unitary.** A symmetry that belongs to a continuous family, such as a rotation by angle `θ`, can be reached from the identity in small steps. Every member is the square of another member: a rotation by `θ` is two rotations by `θ/2`. Now square either kind of operator. A unitary squared is unitary. An antiunitary squared is linear, because the two conjugations cancel: `(UK)(UK)ψ = U(Uψ*)* = UU*ψ`, and `UU*` is a unitary matrix. So every member of a continuous family is unitary. Only *discrete* symmetries, ones that cannot be reached from the identity, have a chance to be antiunitary. Parity, a discrete symmetry, turns out to be unitary. Time reversal turns out to be antiunitary.

A picture: a unitary map rotates a photograph; an antiunitary map prints its mirror image, keeping every relation but reversing each phase. Two mirror images in a row give an ordinary picture again.

**Example 2.2** (Complex conjugation is antiunitary, and its square is linear). With the states of Example 2.1 and `c = e^{0.7i}`, the program checks the defining properties of `K` and of `Θ = UK`:

```text
--- Example 2.2: Complex conjugation is antiunitary, and its square is linear
<phi|psi>       = +0.14675570 -0.53182509 i
<K phi|K psi>   = +0.14675570 +0.53182509 i   (the complex conjugate)
K(c psi) - c* K psi: < 1e-15;  K(c psi) - c K psi: 0.791184  (c = e^0.7i)
(UK)^2 (c psi) - c (UK)^2 psi: < 1e-14;  (UK)^2 = the matrix U U*: < 1e-14
```

The conjugated states have the conjugate inner product. `K(cψ)` equals `c*Kψ`, and differs from `cKψ` by `|c − c*| max|ψ_i|`: `K` is not linear and is not a matrix. The square `(UK)²` is linear and equals the matrix `UU*`, the fact that will produce `Θ² = ±1` for time reversal.

#### Exercises

**Exercise 2.1.** Show that an antiunitary operator preserves every transition probability. Then show the converse half of the definition: if `A` is antilinear and preserves norms, `‖Aψ‖ = ‖ψ‖`, then `⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩*`.

<details><summary>Answer</summary>

`|⟨Aφ|Aψ⟩|² = |⟨φ|ψ⟩*|² = |⟨φ|ψ⟩|²`. For the converse use the polarization identity. For any vectors, `‖φ + ψ‖² = ‖φ‖² + ‖ψ‖² + 2 Re⟨φ|ψ⟩` and `‖φ + iψ‖² = ‖φ‖² + ‖ψ‖² + 2 Re⟨φ|iψ⟩ = ‖φ‖² + ‖ψ‖² − 2 Im⟨φ|ψ⟩`. Apply `A`. Antilinearity gives `A(φ + ψ) = Aφ + Aψ` and `A(φ + iψ) = Aφ − iAψ`. Norm preservation then gives `Re⟨Aφ|Aψ⟩ = Re⟨φ|ψ⟩` from the first identity, and from the second, `‖Aφ − iAψ‖² = ‖Aφ‖² + ‖Aψ‖² + 2 Im⟨Aφ|Aψ⟩`, so `Im⟨Aφ|Aψ⟩ = −Im⟨φ|ψ⟩`. Together, `⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩*`.

</details>

**Exercise 2.2.** Let `Θ_a = U_a K` and `Θ_b = U_b K` be two antiunitary operators. Show that `Θ_a Θ_b` is the unitary matrix `U_a U_b*`, and check it numerically.

<details><summary>Answer</summary>

`Θ_a Θ_b ψ = U_a (U_b ψ*)* = U_a U_b* ψ`. The two conjugations cancel, so the product is linear, and `U_a U_b*` is unitary because `U_b*` is (its columns are the conjugates of orthonormal columns). The program applies the composition to `cψ` for `c = e^{0.7i}` and finds it equal to `c` times the composition applied to `ψ`, and equal to the matrix `U_a U_b*` acting on `ψ`, both to `10⁻¹⁴`. The same argument shows that the product of a unitary and an antiunitary operator is antiunitary: the parity of the number of `K`'s decides.

</details>

**Exercise 2.3.** The map `S = diag(1, 2, 1)` of Example 2.1, followed by renormalization, is invertible and maps rays to rays. Why does Wigner's theorem not apply to it? Is there any non-unitary linear `S` that preserves all transition probabilities?

<details><summary>Answer</summary>

Wigner's theorem is about maps that preserve all transition probabilities, and `S` does not, as Example 2.1 shows (0.304 against 0.570). Suppose a linear `S`, followed by renormalization, did preserve them. Take an orthonormal basis `e_i`. Probability 0 is preserved, so the `Se_i` are orthogonal. The probability between `e_i` and `(e_i + e_j)/√2` is `½`; after the map it is `‖Se_i‖²/(‖Se_i‖² + ‖Se_j‖²)`, which equals `½` only if `‖Se_i‖ = ‖Se_j‖`. So `S` maps an orthonormal basis to an orthogonal basis of equal lengths `λ`, which means `S = λU` with `U` unitary, and the renormalization removes `λ`. No genuinely non-unitary linear map qualifies.

</details>

### 2.1.2 Generators: Translations and Rotations

A continuous symmetry is a family `U(s)` labelled by a real parameter, with `U(0) = 1` and `U(s)U(t) = U(s + t)`. Such a family is determined by its behaviour near `s = 0`, and that behaviour is described by a single Hermitian operator, the *generator*. The generators of translations and rotations are the momentum and the angular momentum.

#### Stone's Theorem and Translations

Expand `U(s)` for small `s`: `U(s) ≈ 1 − isG/ħ`. Unitarity, `U†U = 1`, gives `1 + is(G† − G)/ħ + O(s²) = 1`, so `G` must be Hermitian. The group law `U(s + ds) = U(ds)U(s)` gives the differential equation `dU/ds = −(i/ħ)GU`, whose solution is

    U(s) = exp(−isG/ħ).

Stone's theorem (Stone 1932) makes this rigorous: every strongly continuous one-parameter unitary group has this form, with a unique self-adjoint generator. Knowing the generator is knowing the family, as knowing the velocity field of a flow tells where every particle will be later.

For translations the generator is the momentum. Define `T(a)` by its action on wave functions, `(T(a)ψ)(x) = ψ(x − a)`: the packet moves to the right by `a`. Taylor's theorem in operator form reads `ψ(x − a) = Σ (−a)ⁿ ψ⁽ⁿ⁾(x)/n! = exp(−a d/dx) ψ(x)`. With `p = −iħ d/dx`, that is

    T(a) = exp(−i a p/ħ).

The momentum is the generator of translations. In momentum space `T(a)` multiplies by `e^{−ipa/ħ}`, which is why the fast Fourier transform translates a periodic grid function exactly.

**Example 2.3** (Translating a wave packet). A Gaussian packet `ψ(x) = π^{−1/4} exp(−(x − x₀)²/2 + ik₀x)` with `x₀ = −3`, `k₀ = 1` lives on a periodic grid of 512 points in a box of length 40. The program applies `T(5) = exp(−5ip)` in Fourier space, multiplying each Fourier coefficient by `e^{−5ik}`, and compares with `ψ(x − 5)` evaluated directly:

```text
--- Example 2.3: Translating a wave packet
<x>: -3.000000 -> +2.000000   <p>: 1.000000 -> 1.000000
max |T(a) psi(x) - psi(x - a)| = < 1e-12   (a = 5, 512 points)
```

The centre moves from `−3` to `+2`, the momentum stays `1` because `T(a)` commutes with `p`, and the result equals `ψ(x − a)` to rounding. A common mistake is to shift only the envelope and keep `e^{ik₀x}`, which differs by the phase `e^{−ik₀a}`: harmless for one packet, wrong in a superposition.

#### Rotations and Their Algebra

The rotations about a fixed unit axis `n` form a one-parameter group, and their generator is the component `n·J` of the angular momentum:

    R(n, θ) = exp(−iθ n·J/ħ).

Here the logic runs opposite to the first course: `J` *is* whatever generates rotations, and its properties follow from geometry. The key fact is that rotations about different axes do not commute; rotate a book by 90° about `x` then `y`, and in the other order, and it ends up differently.

The amount of non-commutativity is fixed by geometry, and it fixes the commutators of `J`. Take a small angle `ε` and consider the *group commutator*, the sequence "rotate about `x`, about `y`, back about `x`, back about `y`". For ordinary rotations of three-dimensional space this sequence is not the identity but a small rotation about `z`, by `ε²`:

    R_x(ε) R_y(ε) R_x(−ε) R_y(−ε) = R_z(ε²) + O(ε³).

Now insert the operator expansions `R_k(ε) = 1 − iεJ_k − ε²J_k²/2 + …` (with `ħ = 1`). Multiplying out to second order, all terms cancel except `−ε²[J_x, J_y]`, while the right side is `1 − iε²J_z`. Hence

    [J_x, J_y] = iJ_z,    and cyclically,    [J_i, J_j] = iε_ijk J_k.

The commutation relations are the composition law of rotations in infinitesimal form, obeyed by anything that represents rotations: orbital wave functions, spinors, polarizations. That is why the ladder analysis of the quantum mechanics book, §9.1.2, and its spectrum `j = 0, ½, 1, …` belong to rotations themselves.

The module's `angular_momentum_matrices(j)` builds `(J_x, J_y, J_z)` in the basis `m = j, j − 1, …, −j` with the Condon–Shortley convention of the quantum mechanics book, §9.1.3: `J_±` have real non-negative elements, so `J_x = (J_+ + J_−)/2` is real and `J_y = (J_+ − J_−)/2i` is imaginary. That reality pattern will matter in [§2.3.2](#232-time-reversal-with-spin). `rotation_operator(j, axis, angle)` exponentiates `−iθ n·J` with SciPy's matrix exponential:

```python
def rotation_operator(j, axis, angle):
    n = np.asarray(axis, dtype=float)
    n = n / np.linalg.norm(n)
    jx, jy, jz = angular_momentum_matrices(j)
    return linalg.expm(-1j * angle * (n[0] * jx + n[1] * jy + n[2] * jz))
```

**Example 2.4** (The group commutator of two rotations). The program checks the algebra for `j = ½ … 2`, then builds the group commutator for `j = 1` from `rotation_operator` and, independently, for ordinary 3 × 3 rotation matrices from Rodrigues' formula:

```text
--- Example 2.4: The group commutator of two rotations
angular_momentum_matrices(j), j = 1/2 ... 2: [J_x, J_y] = i J_z (cyclic) and J^2 = j(j+1): max error < 1e-13
eps = 0.02: |Rx Ry Rx^-1 Ry^-1 - Rz(eps^2)|: j = 1 matrices 4.000e-06, 3-d rotation matrices 4.000e-06
eps = 0.01: |Rx Ry Rx^-1 Ry^-1 - Rz(eps^2)|: j = 1 matrices 5.000e-07, 3-d rotation matrices 5.000e-07
halving eps divides the deviation by 8.00 (order eps^3)
```

The deviation from `R_z(ε²)` is the same for spin 1 and for the classical matrices (spin 1 is the vector representation), and halving `ε` divides it by 8: it is `O(ε³)`. The sign is not a convention: `R_z(−ε²)` would leave an error of `2ε²`, which the program also checks.

#### The Spinor Sign

A rotation by `2π` returns every object to its starting position, so it maps every ray to itself. Wigner's phase freedom allows the operator to be any phase times the identity, and the phase is not always `+1`.

About the `z` axis the calculation is immediate. `R_z(2π) = exp(−2πiJ_z)` is diagonal in the `|j m⟩` basis with entries `e^{−2πim}`. Since `j − m` is an integer, `2m` has the parity of `2j`, and every entry equals `(−1)^{2m} = (−1)^{2j}`. Every other axis is a rotated copy of `z`, so `R_n(2π) = W R_z(2π) W†` for some rotation `W`, and conjugation leaves a multiple of the identity unchanged. Therefore

    R(n, 2π) = (−1)^{2j} · 1.

For half-integer `j` a full turn is `−1`, and it takes `4π` to return to `+1`. The quantum mechanics book, §8.4.3, found this sign for spin ½ in Larmor precession and in neutron interferometry; here it depends only on whether `j` is an integer.

The classic demonstration is Dirac's belt trick, or the "plate trick": hold a plate flat on your palm and turn it through 360° without letting go. Your arm is twisted. Continue in the same direction through a second 360°, and your arm comes back untwisted. The plate's orientation returned after one turn; the plate-plus-arm system needed two. A spinor remembers the arm.

**Example 2.5** (A rotation by 2π). The program computes `rotation_operator(j, (1, 2, 3), 2π)` and `4π` for `j = ½, 1, 3/2, 2`, about the tilted axis of Exercise 2.4:

```text
--- Example 2.5: A rotation by 2 pi
axis (1, 2, 3):   j     D(2 pi)    D(4 pi)
                 0.5    -1.000000  +1.000000  x identity
                   1    +1.000000  +1.000000  x identity
                 1.5    -1.000000  +1.000000  x identity
                   2    +1.000000  +1.000000  x identity
max deviation from a multiple of the identity < 1e-12
```

The pattern is the parity of `2j`, with no dependence on the axis. The notebook plots the normalized trace `Tr R(θ)/(2j + 1)` against `θ` from 0 to `4π`: the integer spins come back to 1 at `θ = 2π`, the half-integer spins reach `−1` there and only return to 1 at `4π`.

#### Exercises

**Exercise 2.4.** Show that a rotation by `2π` about any axis is `(−1)^{2j}` times the identity, and confirm the values of Example 2.5.

<details><summary>Answer</summary>

About `z`, `R = exp(−2πiJ_z)` is diagonal with entries `e^{−2πim}`, `m = j, …, −j`. Write `e^{−2πim} = (e^{−iπ})^{2m} = (−1)^{2m}`; since `j − m` is an integer, `2m` and `2j` differ by an even number, so each entry is `(−1)^{2j}`. Any other axis `n` is `W ẑ` for some rotation `W`, and `n·J = W J_z W†` (this is the vector character of `J`), so `R(n, 2π) = W R_z(2π) W† = (−1)^{2j} W W† = (−1)^{2j}`. The program finds `−1, +1, −1, +1` for `j = ½, 1, 3/2, 2` about `(1, 2, 3)`, with deviations below `10⁻¹²`.

</details>

**Exercise 2.5.** The *character* of a rotation is its trace, `χ_j(θ) = Tr R(n, θ)`. Show that `χ_j(θ) = sin((2j + 1)θ/2)/sin(θ/2)`, independent of the axis, and evaluate it at `θ = 0.9` and at `θ = 2π`.

<details><summary>Answer</summary>

The trace is basis-independent, so take `n = ẑ`: `χ = Σ_{m=−j}^{j} e^{−imθ}`, a geometric series with ratio `e^{iθ}`. Summing, `χ = (e^{i(j+½)θ} − e^{−i(j+½)θ})/(e^{iθ/2} − e^{−iθ/2}) = sin((2j + 1)θ/2)/sin(θ/2)`. At `θ = 0.9` the program finds `χ = 1.800894, 2.243220, 2.238908, 1.788816` for `j = ½, 1, 3/2, 2`, equal to the formula. At `θ → 2π` the formula is `0/0`; the limit (or the direct sum) is `(2j + 1)(−1)^{2j}`, the trace of `(−1)^{2j}` times the `(2j + 1)`-dimensional identity. The program checks both.

</details>

**Exercise 2.6.** Translations along `x` and `y` commute, rotations about `x` and `y` do not. What does each statement imply about the generators? Why can `p_x` and `p_y` be measured together, but not `J_x` and `J_y`?

<details><summary>Answer</summary>

Expanding `T_x(a)T_y(b) = T_y(b)T_x(a)` to first order in each gives `[p_x, p_y] = 0`: common eigenvectors (plane waves) exist. The group commutator of rotations is a rotation about `z` by `ε²`, which forces `[J_x, J_y] = iJ_z ≠ 0`. By Robertson's inequality (the quantum mechanics book, §3.3.2), `ΔJ_x ΔJ_y ≥ |⟨J_z⟩|/2`, so the two cannot be sharp together unless `⟨J_z⟩ = 0`.

</details>

## 2.2 Conservation Laws and Parity

A symmetry of the Hamiltonian makes a quantity constant in time, labels the energy levels, and predicts which matrix elements vanish. This sub chapter derives the quantum Noether theorem, applies it to two coupled spins, and then studies parity.

### 2.2.1 Noether's Theorem in Quantum Mechanics

Classically, Noether's theorem (1918) ties each continuous symmetry of the action to a conserved quantity. Quantum mechanically the tie is shorter: the symmetry's generator *is* the conserved quantity.

#### Invariance Means Commuting

Suppose the Hamiltonian is unchanged by a continuous family of unitaries with generator `G`:

    U(s) H U(s)† = H    for all s.

Differentiate at `s = 0`: `U(s) ≈ 1 − isG` gives `−i[G, H] = 0`, so `[H, G] = 0`. Conversely, if `[H, G] = 0` then `H` commutes with every power of `G` and so with `exp(−isG)`. Invariance under the family and commuting with the generator are the same statement.

Three consequences follow:

- **Conservation.** `d⟨G⟩/dt = i⟨[H, G]⟩ = 0` in every state, by Ehrenfest's theorem (the quantum mechanics book, §3.3.1); indeed the whole distribution of `G` is constant (Exercise 2.7).
- **Good quantum numbers.** `H` and `G` have a common eigenbasis, so stationary states carry eigenvalues of `G` as labels that never change.
- **Degeneracy.** Several generators that do not commute with each other, like `J_x, J_y, J_z`, force degenerate levels (next topic).

Classically the theorem needs a Lagrangian and a variational principle; here it needs one line, because time evolution is itself generated by `H`, and commuting generators generate commuting transformations: translating then waiting is waiting then translating.

**Example 2.6** (Conserved and non-conserved spin in a dimer). Two spins ½ with an exchange coupling and a magnetic field along `z` have

    H = J S₁·S₂ + b S_z,    S = S₁ + S₂.

`S₁·S₂` is unchanged by simultaneous rotations of both spins, so it commutes with every component of `S`. The field term `bS_z` is unchanged only by rotations about `z`, so it commutes with `S_z` but not with `S_x`. The program builds `H` from `heisenberg_dimer` and the total spin from `aqm.kron`, evolves `|↑↓⟩` and `|→→⟩` (both spins along `+x`) with `aqm.evolve`, and compares with closed forms:

```text
--- Example 2.6: Conserved and non-conserved spin in a dimer
H = J S1.S2 + b S_z(total), J = 1.0, b = 0.3
   t     <S1z>(|ud>)  cos(Jt)/2    <Sz tot>(|ud>)  <Sx tot>(|rr>)  cos(bt)
  0.0    +0.500000    +0.500000    +0.000000       +1.000000       +1.000000
  1.0    +0.270151    +0.270151    +0.000000       +0.955336       +0.955336
  2.0    -0.208073    -0.208073    +0.000000       +0.825336       +0.825336
  3.0    -0.494996    -0.494996    +0.000000       +0.621610       +0.621610
max |[H, S_z tot]| < 1e-15,  max |[H, S_x tot]| = 0.150000 (= b/2)
```

`⟨S_z⟩` stays zero: it is conserved. The spin of one particle, `⟨S₁z⟩`, oscillates as `cos(Jt)/2`, because `|↑↓⟩ = (|T₀⟩ + |S⟩)/√2` mixes triplet and singlet, whose energies differ by `J`. The total `⟨S_x⟩` precesses as `cos(bt)`, since `[H, S_x] = ibS_y ≠ 0`. A component is conserved exactly when the corresponding rotation is a symmetry.

#### Good Quantum Numbers and Forced Degeneracy

At `b = 0`, `H = J S₁·S₂` commutes with all three components of `S`, which do not commute with each other. Let `|E, s, m⟩` be a common eigenstate of `H`, `S²` and `S_z`. Since `[H, S_±] = 0`, the state `S_−|E, s, m⟩` has energy `E` too, and it is nonzero unless `m = −s`. Climbing down and up the ladder (the quantum mechanics book, §9.1.2) produces all `2s + 1` states of the multiplet, every one at energy `E`. **A non-abelian symmetry forces each level to carry a whole multiplet.** An abelian symmetry, like rotations about one axis, gives good quantum numbers but no forced degeneracy.

The dimer spectrum follows from one identity. Squaring `S = S₁ + S₂` gives `S² = S₁² + S₂² + 2S₁·S₂`, and `S₁² = S₂² = ½(½ + 1) = 3/4`, so

    S₁·S₂ = [S(S + 1) − 3/2]/2.

This is `−3/4` for the singlet (`S = 0`) and `+1/4` for the triplet (`S = 1`).

**Example 2.7** (The Heisenberg dimer: good quantum numbers and a forced degeneracy). The program diagonalizes `heisenberg_dimer(1.0)`, checks the commutator with all three components of `S`, and then turns the field `b = 0.3` back on and lists `⟨S²⟩` and `⟨S_z⟩` for each eigenvector:

```text
--- Example 2.7: The Heisenberg dimer: good quantum numbers and a forced degeneracy
J S1.S2 (J = 1): eigenvalues [-0.750000, 0.250000, 0.250000, 0.250000]; max |[H, S_tot]| < 1e-15
with b = 0.3:   E          <S^2>      <S_z>
            -0.750000  0.000000  +0.000000
            -0.050000  2.000000  -1.000000
            +0.250000  2.000000  +0.000000
            +0.550000  2.000000  +1.000000
```

At `b = 0` the triplet is threefold degenerate and the singlet lies `J` below it. With the field, every eigenvector still has sharp `S(S + 1)` and `M` (the program checks that the variances vanish), but the triplet splits into `1/4 + bM`: the symmetry has shrunk to the abelian rotations about `z`. The degeneracy pattern is a fingerprint of the symmetry group; [Chapter 3](03-clebsch-gordan.md) develops the machinery for any two angular momenta.

#### Exercises

**Exercise 2.7.** Show that `d⟨G⟩/dt = i⟨[H, G]⟩` for a time-independent `G` (with `ħ = 1`). Show also that if `[H, G] = 0`, the probability of finding any given eigenvalue `g` of `G` is constant in time.

<details><summary>Answer</summary>

`⟨G⟩(t) = ⟨ψ|e^{iHt} G e^{−iHt}|ψ⟩`. Differentiating, `d⟨G⟩/dt = ⟨ψ(t)|(iHG − iGH)|ψ(t)⟩ = i⟨[H, G]⟩`. The probability of `g` is `⟨P_g⟩`, with `P_g` the projector on the `g` eigenspace. `P_g` is a function of `G` (a polynomial, for a finite spectrum), so it also commutes with `H`, and `d⟨P_g⟩/dt = 0`. The whole distribution of `G` is frozen, not only its mean.

</details>

**Exercise 2.8.** Find the spectrum of the Heisenberg dimer `H = J S₁·S₂` and name the symmetry behind its degeneracy. Which eigenvalue is the ground state for `J > 0` (antiferromagnetic coupling), and which for `J < 0`?

<details><summary>Answer</summary>

`S₁·S₂ = [S(S + 1) − S₁² − S₂²]/2 = [S(S + 1) − 3/2]/2`. The energies are `−3J/4` for the singlet and `+J/4` three times for the triplet, as Example 2.7 finds for `J = 1`. `H` is a function of `S²`, so `[H, S] = 0`; rotation invariance gives the triplet its `2S + 1 = 3` degeneracy. For `J > 0` the singlet is the ground state, separated by `J` from the triplet; for `J < 0` the ground state is the triplet, threefold degenerate. In a real magnet `J` is the exchange energy of the quantum mechanics book, §12.2.2.

</details>

**Exercise 2.9.** With `b ≠ 0`, the dimer of Example 2.7 has a nondegenerate spectrum. Does that contradict the statement that `H` is still invariant under rotations about `z`? What extra symmetry would restore a twofold degeneracy of the `M = ±1` levels?

<details><summary>Answer</summary>

No: rotations about one axis are abelian, with one-dimensional representations `e^{−iMθ}`, so they label states without forcing degeneracy. Pairing `M = ±1` needs an operation that reverses `S_z` and commutes with `H`, such as a rotation by `π` about `x`. The field term `bS_z` changes sign under it, so it is a symmetry only at `b = 0`.

</details>

### 2.2.2 Parity

Parity, or spatial inversion, sends every position vector to its negative. It is discrete, with no generator, and it is unitary with eigenvalues `±1`. Its main use is for *selection rules*: it says which matrix elements vanish without computing them.

#### The Parity Operator

The parity operator `Π` is defined by `Π|x⟩ = |−x⟩`, so that `(Πψ)(x) = ψ(−x)`. Its action on the basic operators is

    Π x Π† = −x,    Π p Π† = −p,    Π² = 1.

The second follows because `p = −i d/dx` changes sign under `x → −x` (Exercise 2.11). The commutator `[x, p] = i` is unchanged when both flip, so `Π` can be unitary. Since `Π² = 1`, its eigenvalues are `+1` (even states) and `−1` (odd states), and `Π = Π† = Π⁻¹`. Angular momentum `L = r × p` is the product of two flipping vectors, so `Π L Π = +L`: angular momentum is an *axial* vector, unchanged by inversion. Spin is taken to behave the same way, so `Π J Π = J`, and parity commutes with every rotation.

If `[H, Π] = 0`, every nondegenerate eigenstate is even or odd, like the square-well states of the quantum mechanics book, §4.2.1.

**Example 2.8** (Parity on a symmetric grid). The module's `grid(1200, 24.0)` places points symmetrically, `x_i = −x_{n+1−i}`, so inversion is the matrix that reverses the order of the points. The program builds it, the central-difference momentum `P`, and the oscillator Hamiltonian from `fd_hamiltonian`, and computes `⟨n|Π|n⟩` for the six lowest states:

```text
--- Example 2.8: Parity on a symmetric grid
grid: 1200 points, box of length 24, V = x^2/2
  Pi^2 = 1: < 1e-12;  Pi X Pi = -X: < 1e-12;  Pi P Pi = -P: < 1e-12;  [H, Pi] = 0: < 1e-12
  parities <n|Pi|n>, n = 0..5: +1.000000, -1.000000, +1.000000, -1.000000, +1.000000, -1.000000
```

On a symmetric grid parity is exact: reversing the points maps the difference stencils onto themselves, with a sign for `P`. The parities alternate, starting with the nodeless even ground state.

#### Parity Selection Rules

Suppose `|α⟩` and `|β⟩` have parities `π_α` and `π_β`, and `O` is *parity-odd*, `Π O Π = −O`. Insert `Π² = 1` twice:

    ⟨α|O|β⟩ = ⟨α|Π (ΠOΠ) Π|β⟩ = π_α π_β ⟨α|(−O)|β⟩.

If `π_α = π_β` the right side is `−⟨α|O|β⟩`, so the matrix element is zero. **An odd operator connects only states of opposite parity; an even operator only states of equal parity.** The argument uses nothing but the parities, so it holds exactly for every symmetric potential. Picture a checkerboard: write the matrix of `x` with states ordered by `n`, and parity declares every square of one colour zero.

**Example 2.9** (Parity selection rules for the oscillator). On the grid of Example 2.8, the program computes `⟨0|x|1⟩`, `⟨0|x|2⟩` and `⟨0|x²|2⟩`, and then the full 6 × 6 matrix of `|⟨m|x|n⟩|`:

```text
--- Example 2.9: Parity selection rules for the oscillator
|<0|x|1>| = 0.707089, |<0|x|2>| < 1e-10, |<0|x^2|2>| = 0.707080   (exact 1/sqrt2 = 0.707107, 0, sqrt2/2)
|<m|x|n>|, m, n = 0..5:
  0.0000  0.7071  0.0000  0.0000  0.0000  0.0000
  0.7071  0.0000  1.0000  0.0000  0.0000  0.0000
  0.0000  1.0000  0.0000  1.2247  0.0000  0.0001
  0.0000  0.0000  1.2247  0.0000  1.4141  0.0000
  0.0000  0.0000  0.0000  1.4141  0.0000  1.5809
  0.0000  0.0000  0.0001  0.0000  1.5809  0.0000
largest same-parity element < 1e-10;  largest |m - n| >= 3 element 6.8e-05
```

The exact values follow from `x = (a + a†)/√2` (the quantum mechanics book, §5.1.2). `⟨0|x|1⟩ = 1/√2`. `⟨0|x|2⟩ = 0`. `x² = (a² + a†² + 2a†a + 1)/2`, so `⟨0|x²|2⟩ = ⟨0|a²|2⟩/2 = √2/2`. The grid reproduces them to about `2×10⁻⁵`, the `O(h²)` error with `h = 0.02`, but the zero is at rounding level: parity forces it. The matrix shows the checkerboard, and a stronger pattern: only `⟨n|x|n + 1⟩ = √((n + 1)/2)` survives. That is the oscillator's ladder algebra, not parity, and on the grid it holds only approximately (`|⟨2|x|5⟩|` prints as `0.0001`). Parity zeros are exact; dynamical zeros inherit the discretization error.

#### Laporte's Rule

In three dimensions inversion sends `(r, θ, φ)` to `(r, π − θ, φ + π)`, and the spherical harmonics transform as

    Y_lm(π − θ, φ + π) = (−1)^l Y_lm(θ, φ).

A state of orbital angular momentum `l` has parity `(−1)^l`. The electric-dipole operator `−e r` is odd, so a dipole transition needs states of opposite parity: `Δl` must be odd. This is **Laporte's rule**, found by Laporte (1924) in the spectrum of iron. Rotational symmetry sharpens it to `Δl = ±1` ([§3.3](03-clebsch-gordan.md#33-tensor-operators-and-the-wignereckart-theorem)), but parity alone excludes every `s → s` or `p → p` dipole line.

**Example 2.10** (Laporte's rule in hydrogen). The program computes the angular integrals `⟨l′0|cos θ|l0⟩` with 40-point Gauss–Legendre quadrature over `cos θ` and SciPy's spherical harmonics, compares them with the closed form `(l + 1)/√((2l + 1)(2l + 3))` for `l′ = l + 1`, and multiplies by the radial integral `radial_dipole_integral(1, 0, 2, l)` to get hydrogen matrix elements of `z = r cos θ`:

```text
--- Example 2.10: Laporte's rule in hydrogen
<l'0|cos theta|l0>, l', l = 0..3:
  0.000000  0.577350  0.000000  0.000000
  0.577350  0.000000  0.516398  0.000000
  0.000000  0.516398  0.000000  0.507093
  0.000000  0.000000  0.507093  0.000000
<1s|z|2p0> = 0.744936 a0 (closed form 128 sqrt2/243 = 0.744936);  <1s|z|2s> = 0.000000
```

Again a checkerboard, sharpened to `l′ = l ± 1`. The `1s → 2p` element `128√2/243 a₀` is behind the Lyman-α line of [Chapter 4](04-golden-rule.md); `1s → 2s` vanishes by parity. The program also checks `Y_lm(−r) = (−1)^l Y_lm(r)` for `l ≤ 3`.

#### Exercises

**Exercise 2.10.** On a grid, compute `⟨0|x|1⟩`, `⟨0|x|2⟩` and `⟨0|x²|2⟩` for the oscillator `V = x²/2` (`ħ = m = ω = 1`), and explain the zero.

<details><summary>Answer</summary>

On the grid (1200 points, box of length 24) Example 2.9 finds `|⟨0|x|1⟩| = 0.707089`, `|⟨0|x|2⟩| < 10⁻¹⁰` and `|⟨0|x²|2⟩| = 0.707080`. With `x = (a + a†)/√2` the exact values are `1/√2 = 0.707107`, `0` and `√2/2 = 0.707107`. The differences are the `O(h²)` error of the grid eigenvectors. `⟨0|x|2⟩` vanishes by symmetry: both states are even and `x` is odd, so it is zero on any symmetric grid, however coarse.

</details>

**Exercise 2.11.** Derive `Π p Π = −p` from `Π x Π = −x` and the canonical commutator, using only that `Π` is unitary and that `p` is determined by `[x, p] = i` up to a function of `x`. Then show that `Π L Π = L`.

<details><summary>Answer</summary>

Conjugate `[x, p] = i` by `Π`: `[ΠxΠ, ΠpΠ] = ΠiΠ = i` (unitary, so it passes `i` through). With `ΠxΠ = −x` this is `[x, −ΠpΠ] = i`, so `−ΠpΠ` satisfies the same commutator as `p` and differs from it by a function `f(x)`. The extra requirement that `Π` maps the free Hamiltonian `p²/2` to itself (space is inversion symmetric) gives `f = 0`, so `ΠpΠ = −p`. Then `ΠLΠ = (ΠrΠ) × (ΠpΠ) = (−r) × (−p) = L`. Contrast time reversal in [Sub chapter 2.3](#23-time-reversal): there `x` is kept, `p` flips, and the commutator can only be saved by conjugating `i`.

</details>

**Exercise 2.12.** Show that a nondegenerate eigenstate of a parity-invariant Hamiltonian has no permanent electric dipole moment. Why does the `n = 2` level of hydrogen nevertheless show a linear Stark effect?

<details><summary>Answer</summary>

A nondegenerate eigenstate has parity `±1`, and `⟨ψ|r|ψ⟩` is an odd operator between equal parities, hence zero. Without a permanent dipole the Stark shift starts at second order. In hydrogen `2s` (even) and `2p₀` (odd) are degenerate in the nonrelativistic theory. Inside a degenerate level the energy eigenstates need not be parity eigenstates: the field selects the mixtures `(2s ± 2p₀)/√2`, which have permanent dipoles of size `3ea₀` and shift linearly (the quantum mechanics book, §11.3.2). The selection rule is not violated; the degeneracy lets the states escape it.

</details>

## 2.3 Time Reversal

Film a billiard shot and play it backwards: the balls retrace their paths with reversed velocities, a perfectly lawful collision. Newton's equations contain the second time derivative, which does not change sign under `t → −t`. This sub chapter shows why the quantum operator for this symmetry must be antiunitary, and builds it for particles with spin.

### 2.3.1 Why Time Reversal Is Antiunitary

Classically, positions stay and momenta flip. The canonical commutator decides what kind of quantum operator can do the same.

#### Playing the Film Backwards

Demand of `Θ` what the reversed film shows:

    Θ x Θ⁻¹ = x,    Θ p Θ⁻¹ = −p.

Apply both to the commutator `[x, p] = i`. The left side becomes `Θ[x, p]Θ⁻¹ = [x, −p] = −i`. The right side is `ΘiΘ⁻¹`. If `Θ` were linear this would be `i`, and the equation would read `−i = i`. The only way out is that `Θ` conjugates numbers:

    Θ i Θ⁻¹ = −i.

So `Θ` is antilinear, and by Wigner's theorem antiunitary: `Θ = UK` for some unitary `U` and complex conjugation `K` in a chosen basis. For a spinless particle in the position basis, the simplest choice works:

    Θ = K,    (Θψ)(x) = ψ*(x).

`x` is real, so `KxK = x`; `−i d/dx` contains an `i`, so `KpK = −p`.

There is a second, dynamical reason for antilinearity. If `H` is real, conjugating the Schrödinger equation `i∂_tψ = Hψ` gives `−i∂_tψ* = Hψ*`, which is the Schrödinger equation with `t → −t`. So `ψ*(x, −t)` is a solution whenever `ψ(x, t)` is. Time evolution backwards is "conjugate, evolve forwards, conjugate":

    Θ e^{−iHt} Θ⁻¹ = e^{+iHt}    when [H, Θ] = 0.

Without the conjugation, reversing the clock would need `H → −H`, and the spectrum would be unbounded below (Exercise 2.13).

**Example 2.11** (Running the film backwards). A packet starts at `x₀ = −1` with momentum `k₀ = 1.5` in the anharmonic well `V = x²/2 + 0.1x⁴`, on 800 grid points in a box of length 30. The program evolves it for `t = 3` with `aqm.evolve`, conjugates it, evolves for another `t = 3`, and conjugates again. For comparison it also evolves forward for `2t` without the conjugations:

```text
--- Example 2.11: Running the film backwards
V = x^2/2 + 0.1 x^4, packet x0 = -1, k0 = 1.5, t = 3
  start          <x> = -1.000000  <p> = +1.498685
  after U(t)     <x> = -0.430070  <p> = -1.859225
  then K         <x> = -0.430070  <p> = +1.859225
  K U(t) K U(t): distance from the start < 1e-10
  U(t) U(t) instead: |<start|U(2t) start>| = 0.359869
```

Conjugation keeps `⟨x⟩` and reverses `⟨p⟩`, as the reversed film requires, and evolving the reversed state forward for the same time brings the packet home: `K U(t) K U(t)` is the identity to rounding. Evolving forward twice instead leaves an overlap of only 0.36 with the start. (The starting `⟨p⟩` is not exactly 1.5 because the grid momentum is a central difference; see Example 2.12.)

#### The Commutator Forces Antilinearity

On a grid, `X` is real and diagonal, and the central-difference momentum `P = −iD` is `−i` times a real antisymmetric matrix, hence imaginary. Conjugation leaves `X` and flips `P`, and `[X, P]`, which is `i` times a real matrix, becomes `[X, −P]` consistently only because `K` flips the `i` too. A way to remember it: a unitary operator changes coordinates in Hilbert space but cannot change the sign of `i`, which is a number, not a vector. Reversing time must, because `i` sits next to `∂_t` in the Schrödinger equation.

**Example 2.12** (Complex conjugation reverses momentum, not position). On 400 points in a box of length 20, the program checks that `P* = −P` and `X* = X`, then takes a Gaussian packet with `k₀ = 2` and compares `⟨p⟩` and `⟨[X, P]⟩` in `ψ` and in `Kψ`:

```text
--- Example 2.12: Complex conjugation reverses momentum, not position
grid P = -i D (central difference): max |P* + P| < 1e-15, max |X* - X| < 1e-15
packet k0 = 2: <p> = +1.995444, <K psi|p|K psi> = -1.995444
<[X, P]> = 0.994410 i in psi and 0.994410 i in K psi;  grid closed forms: <p> = sin(k0 h) e^(-h^2/4)/h = 1.995444, <[X, P]> = i cos(k0 h) e^(-h^2/4) = 0.994410 i
```

`⟨p⟩` reverses exactly, while `⟨[X, P]⟩` is the same in both states: the flips of `P` and of `i` cancel. The grid values are the closed forms `sin(k₀h)e^{−h²/4}/h` and `cos(k₀h)e^{−h²/4}` instead of `2` and `1` (the factor `e^{−h²/4}` is the overlap of the Gaussian with itself shifted by one step), lattice artefacts (the quantum mechanics book, §3.4.2) that time reversal respects exactly.

#### Exercises

**Exercise 2.13.** Suppose time reversal were unitary, `Θ_U`, and that it reversed time evolution: `Θ_U e^{−iHt} Θ_U⁻¹ = e^{+iHt}` for all `t`. Show that `Θ_U H Θ_U⁻¹ = −H`, and explain why this is unacceptable for a free particle.

<details><summary>Answer</summary>

Differentiate at `t = 0`: `Θ_U(−iH)Θ_U⁻¹ = iH`. A unitary operator passes `i` through unchanged, so `Θ_U H Θ_U⁻¹ = −H`. Then if `|E⟩` has energy `E`, `Θ_U|E⟩` has energy `−E`. For a free particle the spectrum is `E = p²/2m ≥ 0`, so this would require negative kinetic energies, which do not exist; a spectrum bounded below cannot be symmetric about zero. With an antiunitary `Θ`, `Θ(−iH)Θ⁻¹ = iΘHΘ⁻¹`, and the condition becomes `ΘHΘ⁻¹ = H`: energy is preserved, as in a film played backwards.

</details>

**Exercise 2.14.** Let `H` be a real spinless Hamiltonian and `ψ` a nondegenerate bound state. Show that `ψ` is real up to a constant phase. What goes wrong for a degenerate level, such as the free-particle states `e^{±ikx}`?

<details><summary>Answer</summary>

`[H, K] = 0` because `H` is real, so `Kψ = ψ*` is an eigenstate with the same energy. Nondegeneracy forces `ψ* = cψ`, and normalization gives `|c| = 1`, say `c = e^{−2iα}`. Then `e^{iα}ψ` equals its own conjugate, so it is real. For a degenerate level, `ψ*` can be a different state of the same energy: `K e^{ikx} = e^{−ikx}`, the time-reversed plane wave moving the other way. A real basis (`cos kx`, `sin kx`) still exists, but individual states need not be real.

</details>

**Exercise 2.15.** Show that `Θ = K` in the position basis acts in momentum space as `φ(p) → φ*(−p)`. Is `K` in the momentum basis the same operator?

<details><summary>Answer</summary>

`φ(p) = (2π)^{−1/2} ∫ e^{−ipx} ψ(x) dx`. Replacing `ψ` by `ψ*` gives `(2π)^{−1/2} ∫ e^{−ipx} ψ*(x) dx = [(2π)^{−1/2} ∫ e^{+ipx} ψ(x) dx]* = φ*(−p)`. The program checks it with the FFT of the packet of Example 2.3 to `10⁻¹⁴` relative. Conjugation in the momentum basis would give `φ*(p)`, a different operator: it keeps `p` and flips `x`. `K` depends on the basis, and time reversal is conjugation in the basis in which position is real.

</details>

### 2.3.2 Time Reversal with Spin

Orbital angular momentum `r × p` has one even and one odd factor, so it flips, `ΘLΘ⁻¹ = −L`, like a spinning top filmed backwards. Spin must flip too, or `J = L + S` would have no definite behaviour. Which `U` in `Θ = UK` flips all three components?

#### Angular Momentum Must Flip

In the `|j m⟩` basis with the Condon–Shortley convention, `J_x` and `J_z` are real matrices and `J_y` is imaginary ([§2.1.2](#212-generators-translations-and-rotations)). Complex conjugation therefore flips `J_y` only:

    K (J_x, J_y, J_z) K = (J_x, −J_y, J_z).

Two of the three components still have the wrong sign. A rotation by `π` about the `y` axis repairs them: it reverses `J_x` and `J_z` and leaves `J_y` alone, as rotating a coordinate frame by half a turn about `y` does to the `x` and `z` axes. Combine the two:

    Θ = exp(−iπJ_y) K.

Then `ΘJΘ⁻¹ = −J`. This is Wigner's (1932) time-reversal operator, unique up to a phase; on wave functions its `K` is still conjugation in the position basis.

**Example 2.13** (Which components complex conjugation flips). For `j = 1` and `j = 3/2`, the program checks the three steps: `K` flips only `J_y`, the `π` rotation about `y` flips `J_x` and `J_z`, and `time_reverse_operator`, which computes `ΘAΘ⁻¹ = UA*U†`, flips all three:

```text
--- Example 2.13: Which components complex conjugation flips
j = 1: K J K = (J_x, -J_y, J_z) < 1e-15;  R_y(pi) J R_y(pi)^-1 = (-J_x, J_y, -J_z) < 1e-14;  Theta J Theta^-1 = -J < 1e-14
j = 1.5: K J K = (J_x, -J_y, J_z) < 1e-15;  R_y(pi) J R_y(pi)^-1 = (-J_x, J_y, -J_z) < 1e-14;  Theta J Theta^-1 = -J < 1e-14
```

The module's `time_reversal_unitary(j)` returns the matrix `U = exp(−iπJ_y)`, and for several spins the tensor product `⊗ exp(−iπJ_y)`:

```python
def time_reversal_unitary(*spins):
    return kron(*[rotation_operator(j, (0, 1, 0), np.pi) for j in spins])

def apply_antiunitary(u, psi):
    return np.asarray(u) @ np.conj(psi)
```

`apply_antiunitary` conjugates first, then multiplies by `U`; the other order gives `U*ψ*`, which differs unless `U` is real.

#### Θ for Spin One-Half

For spin ½, `J_y = σ_y/2`, and `exp(−iπσ_y/2) = cos(π/2) − iσ_y sin(π/2) = −iσ_y`. So

    Θ = −iσ_y K,    U = −iσ_y = [[0, −1], [1, 0]].

On the basis states, `Θ|↑⟩ = |↓⟩` and `Θ|↓⟩ = −|↑⟩`: a spin along `n` becomes a spin along `−n`.

**Example 2.14** (Θ for spin one-half). The program prints `U` and the matrix `UU*`, which is `Θ²` by Example 2.2, and applies `Θ` to a spin along `(θ, φ) = (0.7, 1.1)`:

```text
--- Example 2.14: Theta for spin one-half
spin 1/2: U = -i sigma_y = [[0.0, -1.0], [1.0, 0.0]], Theta^2 = U U* = [-1.0, -1.0]
spin along (theta, phi) = (0.7, 1.1): Bloch vector [0.292215, 0.574132, 0.764842]; after Theta [-0.292215, -0.574132, -0.764842]
```

The Bloch vector is reversed exactly, and the program checks that `Θ|n⟩` is `|−n⟩` up to a phase. The second printed matrix is the surprise: `Θ² = UU* = −1`. Time reversal applied twice to a spin ½ does not give back the state; it gives the state times `−1`.

#### Two Rewinds Are Not Enough

The sign generalizes. Because `J_y` is imaginary in the `|j m⟩` basis, `−iπJ_y` is a real matrix and so is `U = exp(−iπJ_y)`. Then

    Θ² = UKUK = UU* = U² = exp(−2πiJ_y) = (−1)^{2j},

the last step by Exercise 2.4: a rotation by `2π` about `y`. For integer `j`, `Θ² = +1`; for half-integer `j`, `Θ² = −1`. For several particles `Θ` is the tensor product of the single-particle operators, and `Θ²` is the product of the signs. The orbital factor contributes `K² = +1`. So for `N` electrons

    Θ² = (−1)^N.

The film analogy needs an amendment. For a spin ½, two rewinds give the original film times `−1`, invisible alone but not in a superposition with something that was not rewound. `Θ²` *is* a `2π` rotation, so four rewinds are needed, as the plate trick needs two full turns.

**Example 2.15** (Two rewinds are not enough). The program computes `UU*` for single spins `j = ½ … 2` and for products, and checks that `U` is real in each case:

```text
--- Example 2.15: Two rewinds are not enough
  system                     Theta^2
  spin 1/2                   -1 x identity
  spin 1                     +1 x identity
  spin 3/2                   -1 x identity
  spin 2                     +1 x identity
  2 spins 1/2                +1 x identity
  3 spins 1/2                -1 x identity
  4 spins 1/2                +1 x identity
  spin 1 x spin 1/2          -1 x identity
```

What matters is the parity of the number of half-integer spins, not the dimension: two spins ½ live in four dimensions, like one spin 3/2, yet have the opposite `Θ²`.

#### Exercises

**Exercise 2.16.** Show that `Θ² = (−1)^{2j}` for `Θ = exp(−iπJ_y)K`.

<details><summary>Answer</summary>

With `U = exp(−iπJ_y)`, `Θ²ψ = U(Uψ*)* = UU*ψ`, so `Θ² = UU*`. `J_y = (J_+ − J_−)/2i` with real `J_±`, so `J_y` is purely imaginary in the `|j m⟩` basis, `−iπJ_y` is real, and `U* = U`. Then `Θ² = U² = exp(−2πiJ_y) = R_y(2π) = (−1)^{2j}` by Exercise 2.4. The program finds `Θ² = −1, +1, −1, +1` for `j = ½, 1, 3/2, 2`, and checks that `U` is real and that `UU* = R_y(2π)`.

</details>

**Exercise 2.17.** Show that `Θ σ Θ⁻¹ = −σ` for spin ½. What is the most general time-reversal-invariant Hamiltonian of a single spin ½?

<details><summary>Answer</summary>

`Θσ_kΘ⁻¹ = (−iσ_y) σ_k* (iσ_y) = σ_y σ_k* σ_y`. Now `σ_x* = σ_x`, `σ_y* = −σ_y`, `σ_z* = σ_z`. For `k = y`: `σ_y(−σ_y)σ_y = −σ_y`. For `k = x, z`: `σ_y` anticommutes with `σ_k`, so `σ_yσ_kσ_y = −σ_k`. Every component flips. A general Hamiltonian `H = a·1 + b·σ` is then invariant only if `b = −b`, so `H = a·1`. The program symmetrizes a random 2 × 2 Hermitian matrix with `random_time_reversal_invariant_hamiltonian` and finds off-diagonal elements and a diagonal difference below `10⁻¹⁵`: a multiple of the identity. A lone spin ½ has nothing T-invariant to split its two levels: only a magnetic field `b·σ`, which is T-odd, can do it.

</details>

**Exercise 2.18.** An electron has orbital and spin degrees of freedom, and its time reversal is `Θ = (1 ⊗ (−iσ_y))K`, with `K` conjugating in the basis of position and `S_z`. Show that `Θ² = −1`, and that for `N` electrons `Θ² = (−1)^N`, whatever their orbital states.

<details><summary>Answer</summary>

`Θ² = (1 ⊗ −iσ_y)(1 ⊗ −iσ_y)* = 1 ⊗ (−iσ_y)(−iσ_y) = 1 ⊗ (−1) = −1`, since `−iσ_y` is real. The orbital factor of `U` is the identity, which is real and squares to 1. For `N` electrons `U` is the tensor product of `N` copies, and `UU* = (−1)^N`. Example 2.15 checks the spin factors for `N = 1 … 4`.

</details>

## 2.4 Kramers Degeneracy and Its Limits

The sign `Θ² = −1` produces a degeneracy that no unitary symmetry can: one that survives every T-invariant perturbation, with no group of operators behind it. This sub chapter proves Kramers' theorem, shows what happens when `Θ² = +1`, and ends with the mistakes of treating `Θ` as a matrix.

### 2.4.1 Kramers' Theorem

Kramers (1930) showed, from the structure of the wave equation of electrons with spin in an electric field, that paramagnetic ions with an odd number of electrons keep a twofold degeneracy of every level in a crystal, however low the symmetry of the site, while ions with an even number need not. Wigner (1932) traced the result to time reversal.

#### The Proof in Three Lines

For an antiunitary `Θ`, `⟨Θφ|Θχ⟩ = ⟨φ|χ⟩* = ⟨χ|φ⟩`. Put `φ = Θψ` and `χ = ψ`:

    ⟨Θ²ψ|Θψ⟩ = ⟨ψ|Θψ⟩.

If `Θ² = −1`, the left side is `−⟨ψ|Θψ⟩`. A number equal to its own negative is zero:

    ⟨ψ|Θψ⟩ = 0    for every ψ.

So `Θψ` is never a multiple of `ψ`. Now suppose `[H, Θ] = 0` and `Hψ = Eψ`. Then `H(Θψ) = ΘHψ = ΘEψ = E Θψ`, because `E` is real. The state `Θψ` has the same energy and is orthogonal to `ψ`. **Every level of a time-reversal-invariant system with `Θ² = −1`, that is with an odd number of electrons, is at least doubly degenerate.** The states `ψ, Θψ` form a *Kramers doublet*. Compare [§2.2.1](#221-noethers-theorem-in-quantum-mechanics), where a group of operators (`S_±`) carried a state to its partners and breaking the group broke the degeneracy. Here one antiunitary operator does it, and electric fields, crystal fields of any symmetry and spin–orbit coupling, all T-even, cannot split the doublet. The protection depends on no size, only on a sign.

**Example 2.16** (Θv is orthogonal to v). The program draws 1000 random unit vectors (seed 3) for three systems with `Θ² = −1` and two with `Θ² = +1`, and records `|⟨v|Θv⟩|`:

```text
--- Example 2.16: Theta v is orthogonal to v
max and min of |<v|Theta v>| over 1000 random unit vectors (seed 3):
  spin 1/2     Theta^2 = -1: max < 1e-15
  spin 3/2     Theta^2 = -1: max < 1e-15
  3 spins 1/2  Theta^2 = -1: max < 1e-15
  spin 1       Theta^2 = +1: max 0.9998, min 0.0277
  2 spins 1/2  Theta^2 = +1: max 0.9936, min 0.0226
```

For `Θ² = −1` the overlap is zero to rounding: Kramers' theorem before any Hamiltonian appears. For `Θ² = +1` it takes all values from nearly 0 to nearly 1; such systems have vectors with `Θv = v` ([§2.4.2](#242-integer-spin-no-protection)).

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

```text
--- Example 2.17: Kramers pairs in random Hamiltonians
random Theta-invariant Hamiltonians, 200 each (seed 2):
  spin 1/2 x 3 orbitals  dim 6, Theta^2 = -1: largest pair splitting < 1e-12 -> 3 Kramers doublets
  spin 3/2               dim 4, Theta^2 = -1: largest pair splitting < 1e-12 -> 2 Kramers doublets
  three spins 1/2        dim 8, Theta^2 = -1: largest pair splitting < 1e-12 -> 4 Kramers doublets
  spin 1 x 2 orbitals    dim 6, Theta^2 = +1: smallest level spacing 0.0579 -> no degeneracy
  two spins 1/2          dim 4, Theta^2 = +1: smallest level spacing 0.0452 -> no degeneracy
  spin 1                 dim 3, Theta^2 = +1: smallest level spacing 0.0591 -> no degeneracy
```

With entries of order 1, a pair splitting below `10⁻¹²` is exact degeneracy. In 600 integer-spin samples the closest two levels come is 0.045. Three spins ½ give four doublets, two spins ½ none: the theorem counts half-integer spins, not dimensions.

#### Only a Magnetic Field Splits a Kramers Pair

A magnetic field couples to the T-odd `L + 2S`, so `H₀ + bS_z` is not T-invariant and the doublet may split; to first order, by degenerate perturbation theory (the quantum mechanics book, §11.3.1), diagonalize `bS_z` within the doublet. A T-even `V`, however large, cannot split it. Inside a doublet a T-even operator looks the same in both partners and does not connect them; a T-odd one has opposite values, like a compass needle and its reversed copy (Exercise 2.19).

**Example 2.18** (Only a magnetic field splits a Kramers pair). The program builds a random T-invariant `H₀` for spin ½ with three orbitals (seed 7), adds `bS_z` with `b = 10⁻³`, and compares the splitting of each doublet with the first-order prediction, the difference of the eigenvalues of `S_z` projected on the doublet. It then adds a T-even perturbation of strength 0.5:

```text
--- Example 2.18: Only a magnetic field splits a Kramers pair
Theta S_z Theta^-1 = -S_z: < 1e-15;  Theta V Theta^-1 = V for the T-even V: < 1e-15
doublet       splitting/b at b = 1e-3    first-order prediction
  1             0.702234                  0.702234
  2             0.788031                  0.788031
  3             0.574583                  0.574583
H0 + 0.5 V (T-even): largest pair splitting < 1e-12
```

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

```text
--- Example 2.19: A real basis for integer spin
U for spin 1 = exp(-i pi J_y):
  +0.000000  +0.000000  +1.000000
  +0.000000  -1.000000  +0.000000
  +1.000000  +0.000000  +0.000000
random T-invariant H, spin 1 x 2 orbitals (seed 5): max |Im H| = 0.7895 in the |m> basis, < 1e-15 in the invariant basis
```

Imaginary parts of order 1 in the `|m⟩` basis vanish in the invariant basis. With `Θ² = +1`, time reversal causes not degeneracy but reality.

#### Crystal Fields and Zero-Field Splitting

A spin-1 ion such as Ni²⁺ feels the crystal field of its neighbours through spin–orbit coupling, giving an effective Hamiltonian quadratic in `S`:

    H = D S_z² + E(S_x² − S_y²).

Each term contains two factors of `S`, so `S → −S` leaves it unchanged: `H` is T-even. In the basis `m = 1, 0, −1`, `S_z²` is `diag(1, 0, 1)`, and `S_x² − S_y² = (S_+² + S_−²)/2` connects only `|1⟩` and `|−1⟩`, with element 1. The levels are `0` (state `|0⟩`) and `D ± E` (states `(|1⟩ ± |−1⟩)/√2`). With `E = 0`, `|±1⟩` are degenerate by axial symmetry, not Kramers; a rhombic `E` splits them, as `Θ² = +1` allows. This is zero-field splitting.

**Example 2.20** (A spin-1 ion in a crystal field). For `D = 1`, `E = 0.2`, the program diagonalizes `H`, checks T-invariance with `time_reverse_operator`, and prints the eigenvectors and their `⟨S_z⟩`:

```text
--- Example 2.20: A spin-1 ion in a crystal field
D Sz^2 + E(Sx^2 - Sy^2), D = 1, E = 0.2: eigenvalues [0.000000, 0.800000, 1.200000]; T-invariant: < 1e-14
  eigenvectors (m = 1, 0, -1) and <S_z>:
    E = 0.000000: [0.000000, 1.000000, 0.000000]  <S_z> = +0.000000
    E = 0.800000: [0.707107, 0.000000, -0.707107]  <S_z> = +0.000000
    E = 1.200000: [0.707107, 0.000000, 0.707107]  <S_z> = +0.000000
  E = 0: eigenvalues [0.000000, 1.000000, 1.000000] (axial symmetry, not Kramers)
```

Every level has `⟨S_z⟩ = 0`: the crystal field has *quenched* the moment. A nondegenerate level with `Θ² = +1` can be chosen invariant, `Θψ = ψ`, and then every T-odd observable has `⟨ψ|A|ψ⟩ = −⟨ψ|A|ψ⟩ = 0` by the identity of Exercise 2.19. A Kramers doublet escapes this argument: its states are not Θ-invariant, and the two partners can carry opposite moments, as in Example 2.18.

#### Level Repulsion

Integer-spin levels also avoid each other. The non-crossing rule of the quantum mechanics book, §7.4.2, explains it: degeneracy of a real symmetric 2 × 2 matrix needs two conditions (`a = d`, `b = 0`), which a one-parameter path meets only by accident. For random real symmetric matrices the probability of a spacing `s` vanishes like `s` (Wigner's surmise), while uncorrelated levels have no such hole.

**Example 2.21** (Level repulsion along a T-even path). Following the notebook, the program takes two random T-invariant Hamiltonians (seed 7) and follows the levels of `H₁ cos λ + H₂ sin λ` over `λ ∈ [0, π]`, a T-even path. It then compares the fraction of small spacings in 2000 random spin-1 Hamiltonians with that of three independent Gaussian numbers:

```text
--- Example 2.21: Level repulsion along a T-even path
H(lambda) = H1 cos(lambda) + H2 sin(lambda), 121 points on [0, pi] (seed 7)
  spin 1/2 x 3 orbitals: pair splitting < 1e-12 all along; closest approach of different doublets 0.9672
  spin 1 x 2 orbitals:   closest approach of any two levels 0.2504
spin 1, 2000 random T-invariant H (seed 11): spacings below 0.1 x mean: 0.0043; three independent Gaussian numbers: 0.0415
```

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

```text
--- Example 2.22: Eigenvalues of the matrix U are not properties of Theta
matrix -i sigma_y: eigenvalues [-1.0, 1.0] (times i); |<e|Theta e>| for its eigenvectors: < 1e-15
spin 1: Theta v = v; for e^(0.4 i) v the 'eigenvalue' is e^(-0.800000 i)
H = A x 1 + B x sigma_y (seed 4): max |[H, U]| < 1e-14, max |U H* U^-1 - H| = 1.9397
  smallest level spacing 0.0073: no Kramers pairs
```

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

```text
--- Example 2.23: Dyson's threefold way: counting parameters
Hermitian 6 x 6 matrices, real parameters:
  no time reversal           36   (N^2 = 36)
  Theta^2 = +1 (spin 1 x 2)  21   (real symmetric, N(N+1)/2 = 21)
  Theta^2 = -1 (spin 1/2 x 3) 15   (quaternion-real, n(2n-1) = 15, n = 3 doublets)
each 2 x 2 block of a random spin-1/2 T-invariant H is a + i(b.sigma) with real a, b: deviation < 1e-15
```

The counts `36, 21, 15` match the table, and the blocks are quaternion-real to rounding.

#### Exercises

**Exercise 2.24.** Prove that an antiunitary `Θ` with `Θ² = −1` has no eigenvectors, and that for any antiunitary operator the phase of an eigenvalue can be changed at will.

<details><summary>Answer</summary>

If `Θψ = λψ` with `ψ ≠ 0`, then `Θ²ψ = Θ(λψ) = λ*Θψ = λ*λψ = |λ|²ψ`. With `Θ² = −1` this says `−ψ = |λ|²ψ`, impossible since `|λ|² ≥ 0`. For the phase: `Θ(e^{iα}ψ) = e^{−iα}λψ = (e^{−2iα}λ)(e^{iα}ψ)`, so the vector `e^{iα}ψ`, which represents the same ray, has eigenvalue `e^{−2iα}λ`. Choosing `α = arg(λ)/2` makes the eigenvalue `|λ|`, which is why the invariant vectors of [§2.4.2](#242-integer-spin-no-protection) could be chosen with eigenvalue exactly 1. Example 2.22 finds the phase `−0.8` for `α = 0.4`.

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
