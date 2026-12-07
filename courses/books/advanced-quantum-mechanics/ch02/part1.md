# Chapter 2 — Symmetries, Conservation Laws and Time Reversal

A symmetry is a change of point of view that the physics cannot detect. Rotate the laboratory, move it a metre to the left, look at it in a mirror, or play the film of an experiment backwards, and ask whether the laws still hold. When they do, quantum mechanics hands back three things at once: an operator that carries out the change, a quantity that does not change in time, and a pattern of degenerate energy levels. The first course met these one by one: the parity of the square-well states, the conservation of angular momentum in a central potential, the `(2l + 1)`-fold degeneracy of a rotationally invariant level. This chapter shows that they are one theorem seen from three sides, and it adds the symmetry the first course left out: time reversal.

Time reversal is the strangest of the symmetries, and the most useful. It cannot be represented by a unitary operator, as every other symmetry in this book is. It is *antiunitary*: it conjugates complex numbers as it acts. For a particle with half-integer spin its square is `−1`, so reversing time twice does not give back the state but its negative. From that minus sign follows Kramers' theorem: every energy level of a system with an odd number of electrons is at least doubly degenerate, whatever electric fields, crystal fields or spin–orbit forces act on it. Only a magnetic field can split such a pair. This one fact underlies paramagnetic salts, solid-state spin qubits and topological insulators.

After this chapter you will be able to say why Wigner's theorem allows only unitary and antiunitary symmetries, build translations and rotations from their generators, turn a symmetry into a conservation law, a degeneracy or a selection rule, construct `Θ = exp(−iπJ_y/ħ)K` for any spin, prove Kramers' theorem, and avoid treating `Θ` as if it were the matrix inside it. Chapter 1 gave the states; this chapter gives the transformations that act on them. [Chapter 3](03-clebsch-gordan.md) continues with the rotation group, adding angular momenta and proving the Wigner–Eckart theorem; [Chapter 9](09-atomic-structure.md#92-atoms-in-a-magnetic-field) splits Kramers doublets with a magnetic field in real atoms (the Zeeman effect); Chapter 12 builds the Dirac equation, whose own parity and time-reversal operators follow the pattern set here.

The units are `ħ = 1` throughout: angular momenta in units of `ħ`, angles in radians, model Hamiltonians in arbitrary energy units; the grid examples use `ħ = m = ω = 1`, and the hydrogen matrix element is in atomic units. The operators come from the course module `aqm.py`. The program `book/examples/ch02.py` prints and checks every number below, and the notebook `notebooks/ch02-time-reversal.ipynb` plots the rotation characters, the level-spacing histograms and the level curves that this text describes in words.

## 2.1 Symmetry Operators and Wigner's Theorem

Before conservation laws or degeneracies, there is a more basic question: what kind of operator can a symmetry be? The answer, Wigner's theorem, is short to state and has one surprise in it. A symmetry must preserve probabilities. That requirement allows exactly two kinds of operator, unitary and antiunitary, and nothing else. This sub chapter sets up the two kinds, then builds the continuous symmetries, translations and rotations, from their generators.

### 2.1.1 What a Symmetry Is

A symmetry is a change of description that leaves every prediction unchanged. In quantum mechanics the predictions are probabilities, so this section starts there.

#### Rays and Transition Probabilities

A quantum state is a vector `|ψ⟩` in a Hilbert space, but not every feature of the vector is physical. Multiplying it by a phase, `|ψ⟩ → e^{iα}|ψ⟩`, changes no measurable number (the quantum mechanics book, §2.1.2). The physical state is the whole set `{e^{iα}|ψ⟩}` of phase multiples, called a *ray*; the density operator `|ψ⟩⟨ψ|` of Chapter 1 is a convenient name for it.

What experiments measure, in the end, are *transition probabilities*: prepare the system in state `ψ`, test whether it is in state `φ`, and count how often the answer is yes. The Born rule gives

    P(ψ → φ) = |⟨φ|ψ⟩|²,

for normalized vectors, a number that depends only on the two rays.

A *symmetry* is a one-to-one map `ψ → ψ′` of rays onto rays that preserves every transition probability:

    |⟨φ′|ψ′⟩|² = |⟨φ|ψ⟩|²    for all ψ, φ.

Think of two observers who describe the same laboratory, one standing on the bench and one standing on the ceiling. They write different vectors for the same physical situation, but they must agree on every count in every detector. A symmetry is the dictionary that translates one observer's states into the other's.

The definition asks nothing about linearity, and the map acts on rays, not vectors. Wigner asked how much structure such a map is forced to have.

**Example 2.1** (What a symmetry must preserve). The program draws two random normalized states `φ, ψ` in `C³` and a random unitary matrix `U`. It compares `|⟨φ|ψ⟩|²` before and after four maps: `U`, complex conjugation of the components (`K`), conjugation followed by `U`, and separate random phases on the two kets. A fifth map, `S = diag(1, 2, 1)` followed by renormalization, is invertible and maps rays to rays, but it is not unitary:

@@OUT 2.1@@

The first four agree to every digit. `U` preserves the inner product, `K` conjugates it, and the phases cancel in the modulus. `S` stretches one axis, changes the angles between vectors, and nearly doubles the probability, so it is not a symmetry.

#### Unitary and Antiunitary Operators

Two kinds of map pass the test of Example 2.1. A *unitary* operator `U` is linear and preserves inner products,

    U(aψ + bφ) = aUψ + bUφ,     ⟨Uφ|Uψ⟩ = ⟨φ|ψ⟩.

An *antiunitary* operator `A` is *antilinear*, meaning that it conjugates the numbers it passes,

    A(aψ + bφ) = a* Aψ + b* Aφ,

and it replaces inner products by their complex conjugates,

    ⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩* = ⟨ψ|φ⟩.

The simplest antiunitary operator is complex conjugation `K` of the components in a chosen basis. Every antiunitary operator is a unitary matrix times `K`, `A = UK`, because `AK` is linear and preserves inner products (`K² = 1`). `K` depends on the basis, which matters in Sub chapter 2.3.

**Wigner's theorem** (proved in his 1931 book; English edition Wigner 1959) says that every symmetry, in the sense of the previous topic, is implemented by an operator on vectors that is either unitary or antiunitary, and that the operator is unique up to an overall phase. The proof is a patient piece of geometry (a clean version is Bargmann (1964), and another is in the first volume of Weinberg's *The Quantum Theory of Fields*); what matters here is the conclusion. There is no third kind. The phase freedom is real: `U` and `e^{iα}U` produce the same map of rays, which is why a rotation by `2π` can give `−1` on spinors without contradiction (Section 2.1.2).

**Why continuous symmetries are unitary.** A symmetry that belongs to a continuous family, such as a rotation by angle `θ`, can be reached from the identity in small steps. Every member is the square of another member: a rotation by `θ` is two rotations by `θ/2`. Now square either kind of operator. A unitary squared is unitary. An antiunitary squared is linear, because the two conjugations cancel: `(UK)(UK)ψ = U(Uψ*)* = UU*ψ`, and `UU*` is a unitary matrix. So every member of a continuous family is unitary. Only *discrete* symmetries, ones that cannot be reached from the identity, have a chance to be antiunitary. Parity, a discrete symmetry, turns out to be unitary. Time reversal turns out to be antiunitary.

A picture: a unitary map rotates a photograph; an antiunitary map prints its mirror image, keeping every relation but reversing each phase. Two mirror images in a row give an ordinary picture again.

**Example 2.2** (Complex conjugation is antiunitary, and its square is linear). With the states of Example 2.1 and `c = e^{0.7i}`, the program checks the defining properties of `K` and of `Θ = UK`:

@@OUT 2.2@@

The conjugated states have the conjugate inner product. `K(cψ)` equals `c*Kψ`, and differs from `cKψ` by `|c − c*| max|ψ_i|`: `K` is not linear and is not a matrix. The square `(UK)²` is linear and equals the matrix `UU*`, the fact that will produce `Θ² = ±1` for time reversal.

#### Exercises

**Exercise 2.1.** Show that an antiunitary operator preserves every transition probability. Then show the converse half of the definition: if `A` is antilinear and preserves norms, `‖Aψ‖ = ‖ψ‖`, then `⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩*`.

<details><summary>Answer</summary>

`|⟨Aφ|Aψ⟩|² = |⟨φ|ψ⟩*|² = |⟨φ|ψ⟩|²`. For the converse use the polarization identity. For any vectors, `‖φ + ψ‖² = ‖φ‖² + ‖ψ‖² + 2 Re⟨φ|ψ⟩` and `‖φ + iψ‖² = ‖φ‖² + ‖ψ‖² + 2 Re⟨φ|iψ⟩ = ‖φ‖² + ‖ψ‖² + 2 Im⟨φ|ψ⟩`. Apply `A`. Antilinearity gives `A(φ + ψ) = Aφ + Aψ` and `A(φ + iψ) = Aφ − iAψ`. Norm preservation then gives `Re⟨Aφ|Aψ⟩ = Re⟨φ|ψ⟩` from the first identity, and from the second, `‖Aφ − iAψ‖² = ‖Aφ‖² + ‖Aψ‖² − 2 Im⟨Aφ|Aψ⟩`, so `Im⟨Aφ|Aψ⟩ = −Im⟨φ|ψ⟩`. Together, `⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩*`.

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

@@OUT 2.3@@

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

The module's `angular_momentum_matrices(j)` builds `(J_x, J_y, J_z)` in the basis `m = j, j − 1, …, −j` with the Condon–Shortley convention of the quantum mechanics book, §9.1.3: `J_±` have real non-negative elements, so `J_x = (J_+ + J_−)/2` is real and `J_y = (J_+ − J_−)/2i` is imaginary. That reality pattern will matter in Section 2.3.2. `rotation_operator(j, axis, angle)` exponentiates `−iθ n·J` with SciPy's matrix exponential:

```python
def rotation_operator(j, axis, angle):
    n = np.asarray(axis, dtype=float)
    n = n / np.linalg.norm(n)
    jx, jy, jz = angular_momentum_matrices(j)
    return linalg.expm(-1j * angle * (n[0] * jx + n[1] * jy + n[2] * jz))
```

**Example 2.4** (The group commutator of two rotations). The program checks the algebra for `j = ½ … 2`, then builds the group commutator for `j = 1` from `rotation_operator` and, independently, for ordinary 3 × 3 rotation matrices from Rodrigues' formula:

@@OUT 2.4@@

The deviation from `R_z(ε²)` is the same for spin 1 and for the classical matrices (spin 1 is the vector representation), and halving `ε` divides it by 8: it is `O(ε³)`. The sign is not a convention: `R_z(−ε²)` would leave an error of `2ε²`, which the program also checks.

#### The Spinor Sign

A rotation by `2π` returns every object to its starting position, so it maps every ray to itself. Wigner's phase freedom allows the operator to be any phase times the identity, and the phase is not always `+1`.

About the `z` axis the calculation is immediate. `R_z(2π) = exp(−2πiJ_z)` is diagonal in the `|j m⟩` basis with entries `e^{−2πim}`. Since `j − m` is an integer, `2m` has the parity of `2j`, and every entry equals `(−1)^{2m} = (−1)^{2j}`. Every other axis is a rotated copy of `z`, so `R_n(2π) = W R_z(2π) W†` for some rotation `W`, and conjugation leaves a multiple of the identity unchanged. Therefore

    R(n, 2π) = (−1)^{2j} · 1.

For half-integer `j` a full turn is `−1`, and it takes `4π` to return to `+1`. The quantum mechanics book, §8.4.3, found this sign for spin ½ in Larmor precession and in neutron interferometry; here it depends only on whether `j` is an integer.

The classic demonstration is Dirac's belt trick, or the "plate trick": hold a plate flat on your palm and turn it through 360° without letting go. Your arm is twisted. Continue in the same direction through a second 360°, and your arm comes back untwisted. The plate's orientation returned after one turn; the plate-plus-arm system needed two. A spinor remembers the arm.

**Example 2.5** (A rotation by 2π). The program computes `rotation_operator(j, (1, 2, 3), 2π)` and `4π` for `j = ½, 1, 3/2, 2`, about the tilted axis of Exercise 2.4:

@@OUT 2.5@@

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
