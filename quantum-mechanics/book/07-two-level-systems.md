# Chapter 7 — Dirac Notation and Two-Level Systems

The first six chapters described a particle by a wave function `ψ(x)`, a complex number at every point of space. That language hides a simpler structure. A wave function is a vector, the Hamiltonian is a matrix acting on it, a measurement projects the vector onto the eigenvectors of that matrix, and time evolution turns the vector without changing its length. Quantum mechanics is linear algebra with complex numbers, and the same few rules describe an electron in a box, the spin of a proton and two levels of an atom driven by a laser. Dirac (1939) gave the subject a notation that makes this structure visible, and this chapter teaches it.

The second half applies the notation to the simplest non-trivial quantum system, one with two states. A spin one-half has two, the ammonia maser works with two, and a qubit is two levels by definition. Atomic clocks and magnetic resonance imaging work by driving a transition between two levels with an oscillating field. The central result is Rabi's (1937) formula for how a drive moves the population from one level to the other. A second result, the avoided crossing, explains why two coupled levels almost never become degenerate when one parameter is tuned.

By the end of the chapter you will be able to write states as kets and bras and change basis, to use the spectral theorem, to build the time-evolution operator `U(t) = e^{−iHt/ħ}` from the eigenvectors of `H` and check it against an independent matrix exponential, to derive Rabi's formula, to explain level repulsion, and to compare eigenvectors from two solvers correctly. The last skill rests on a physical fact: an eigenvector is defined only up to a phase.

The chapter collects what [Chapter 2](02-schrodinger-equation.md) and [Chapter 3](03-uncertainty.md) used informally (the Born rule, Hermitian operators, the momentum representation) into one framework, on which [Chapter 8](08-spin.md), [Chapter 11](11-approximation-methods.md) and [Chapter 12](12-entanglement-and-bell.md) build. Units are `ħ = 1`, so that energies and angular frequencies share one unit, and two-level times are in `1/Ω`, where `Ω` is the Rabi frequency; one exercise works in SI. The module functions are `random_hermitian`, `unitary_propagator`, `rabi_hamiltonian`, `rabi_probability`, `two_level_energies` and `fix_eigenvector_gauge` in `qm.py`, together with the core's `evolve`, `eigenstates`, `dagger` and `expectation`. The notebook `ch07-two-level-systems.ipynb` draws the figures that this text describes in words, and the program `book/examples/ch07.py` prints and checks every number quoted below.

## 7.1 Kets, Bras and Bases

A quantum state is a vector in a complex vector space. [§7.1.1](#711-states-as-vectors) defines kets, bras and the inner product. [§7.1.2](#712-completeness-and-change-of-basis) introduces the completeness relation, which turns operator equations into matrix equations, and uses it to change basis. The wave function of [§2.1](02-schrodinger-equation.md#21-the-wave-function-and-the-born-rule) reappears as the components of a ket in one particular basis.

### 7.1.1 States as Vectors

A vector is an arrow, and its components are its projections onto a set of axes. A quantum state works the same way, except that the components are complex and the space can have any number of dimensions, even infinitely many.

#### Kets and the Inner Product

Dirac writes a state as `|ψ⟩`, read "ket psi". The symbol inside is only a label: `|ψ⟩`, `|g⟩` and `|3⟩` are all kets. Kets can be added and multiplied by complex numbers, which is the **superposition principle** of [§2.2.2](02-schrodinger-equation.md#222-linearity-and-superposition): if `|1⟩` and `|2⟩` are states, so is `a|1⟩ + b|2⟩`, once normalized.

The overlap of two states is measured by the **inner product** `⟨φ|ψ⟩`. For column vectors with `N` complex components it is

    ⟨φ|ψ⟩ = Σ_j φ_j* ψ_j,

with the left vector's components conjugated. Three properties define it:

1. It is *linear in the second slot*: `⟨φ|aψ + bχ⟩ = a⟨φ|ψ⟩ + b⟨φ|χ⟩`.
2. It is *conjugate symmetric*: `⟨φ|ψ⟩ = ⟨ψ|φ⟩*`.
3. It is *positive*: `⟨ψ|ψ⟩ > 0` unless `|ψ⟩ = 0`.

The second property forces the first slot to be *antilinear*: `⟨aφ|ψ⟩ = a*⟨φ|ψ⟩`. It also makes `⟨ψ|ψ⟩` real, so the **norm** `‖ψ‖ = √⟨ψ|ψ⟩` is a genuine length. A state is **normalized** if `⟨ψ|ψ⟩ = 1`, and two states are **orthogonal** if `⟨φ|ψ⟩ = 0`.

Why the conjugate? Without it the vector `(1, i)` would have "length" `1² + i² = 0`. The conjugate makes `⟨ψ|ψ⟩ = Σ|ψ_j|²`, a sum of non-negative numbers, which is the total probability of the Born rule. For wave functions the sum becomes the integral of [Chapter 2](02-schrodinger-equation.md), `⟨φ|ψ⟩ = ∫ φ*(x) ψ(x) dx`.

**Example 7.1** (Inner products in C^3). Take `|ψ⟩ = (1, i, 1 − i)/2` and `|φ⟩ = (1, 1, i)/√3`. By hand, `⟨ψ|ψ⟩ = (1 + 1 + 2)/4 = 1` and `⟨φ|φ⟩ = (1 + 1 + 1)/3 = 1`, so both are normalized. The overlap is

    ⟨φ|ψ⟩ = (1/(2√3)) [1·1 + 1·i + (−i)(1 − i)] = (1/(2√3)) [1 + i − i − 1] = 0,

where the third term uses `(i)* = −i`. The two states are orthogonal. The program computes the same numbers with `np.vdot`, which conjugates its first argument, and also shows what happens if the conjugate is forgotten:

```text
--- Example 7.1: Inner products in C^3
<psi|psi> = 1.00000000+0.00000000i   <phi|phi> = 1.00000000+0.00000000i
<phi|psi> = 0.00000000+0.00000000i   (orthogonal)
without the conjugate, sum phi_j psi_j = 0.57735027+0.57735027i
<3|psi> = 0.50000000-0.50000000i   <psi|3> = 0.50000000+0.50000000i
```

Without the conjugate, two orthogonal states appear to overlap by `(1 + i)/√3`. This is one of the most common bugs in quantum code: `np.dot(phi, psi)` and `phi @ psi` do not conjugate, while `np.vdot(phi, psi)` does. The last line, with `|3⟩ = (0, 0, 1)`, shows conjugate symmetry, and that the inner product with a basis vector picks out a component.

#### Bras as Row Vectors

The inner product `⟨φ|ψ⟩` can be read in two halves. The left half `⟨φ|`, read "bra phi", is a machine that eats a ket and returns the number `⟨φ|ψ⟩`. Together they make a **bracket**, hence Dirac's names. In components a ket is a column and a bra is a row, the **conjugate transpose** of the column:

    |ψ⟩ = (ψ_1, ψ_2, …, ψ_N)ᵀ,     ⟨ψ| = (ψ_1*, ψ_2*, …, ψ_N*).

The inner product is then an ordinary row-times-column product. Because the bra conjugates, the map from `|φ⟩` to `⟨φ|` is antilinear: the bra of `c|φ⟩` is `c*⟨φ|`.

A bra is like a measuring stick held along a fixed direction: lay any arrow against it, and it reports how much of the arrow points its way. Putting the halves the other way round gives something new. The **outer product** `|ψ⟩⟨φ|` is a column times a row, an `N × N` matrix. Applied to a ket it gives

    (|ψ⟩⟨φ|) |χ⟩ = |ψ⟩ ⟨φ|χ⟩,

the ket `|ψ⟩` times the number `⟨φ|χ⟩`. The notation does the bookkeeping: brackets that close become numbers. Every outer product has rank 1, because its output always points along `|ψ⟩`, and its trace is `Tr(|ψ⟩⟨φ|) = Σ_j ψ_j φ_j* = ⟨φ|ψ⟩`, a small identity that [§12.3.3](12-entanglement-and-bell.md#1233-density-matrices-and-the-partial-trace) uses often.

**Example 7.2** (Bras, antilinearity and the outer product). With `|χ⟩ = (1, 2i, 0)/√5` and `|ψ⟩` from Example 7.1, the bra `⟨χ| = (1, −2i, 0)/√5` gives

    ⟨χ|ψ⟩ = (1/(2√5)) [1·1 + (−2i)(i) + 0] = 3/(2√5) = 0.67082039.

Multiplying the ket by `c = 2i` multiplies the bra by `c* = −2i`, so `⟨2iχ|ψ⟩ = −2i · 0.67082039 = −1.34164079i`. The program checks these and the outer-product rules:

```text
--- Example 7.2: Bras, antilinearity and the outer product
<chi|psi> = 0.67082039+0.00000000i   hand: 3/(2 sqrt 5) = 0.67082039
<(2i)chi|psi> = 0.00000000-1.34164079i   = (2i)* <chi|psi>
|psi><chi| applied to |chi> gives |psi> to 1e-15: True
rank of |psi><chi| = 1,  Tr |psi><chi| = 0.67082039+0.00000000i
```

`|ψ⟩⟨χ|` sends `|χ⟩` to `|ψ⟩` and every ket orthogonal to `|χ⟩` to zero: it recognizes one direction and replaces it by another. When the two directions are the same, it is the projector of [§7.2.2](#722-the-spectral-theorem-and-functions-of-operators).

#### Rays and the Born Rule in Dirac Notation

[§2.1.1](02-schrodinger-equation.md#211-probability-from-the-wave-function) stated the Born rule for position. In Dirac notation it has one form for every observable: if `{|n⟩}` is the orthonormal basis of eigenvectors of the quantity measured, the probability of outcome `n` is

    P(n) = |⟨n|ψ⟩|²,

and the probabilities add to one because `|ψ⟩` is normalized ([§7.1.2](#712-completeness-and-change-of-basis) shows why). [§3.1.2](03-uncertainty.md#312-the-measurement-postulate) met this rule as the measurement postulate. Multiplying `|ψ⟩` by a **global phase** `e^{iα}` changes no probability, since `|⟨n|e^{iα}ψ⟩|² = |e^{iα}|²|⟨n|ψ⟩|² = |⟨n|ψ⟩|²`. All the vectors `e^{iα}|ψ⟩` describe the same physical state, and the state is really the whole set, called a **ray**. A **relative phase**, a phase on one component and not the others, is different. It changes the state, and some measurement can detect it, although measurements in the original basis cannot.

Picture a pair of clocks. A global phase turns both hands by the same angle, and nothing that compares the clocks can notice. A relative phase turns one hand only, and a comparison (an interference experiment, like the double slit of [§1.4.1](01-planck-and-photons.md#141-the-two-slit-pattern)) sees it.

**Example 7.3** (Global and relative phases). Take `|ψ⟩ = (1, i, 1 − i)/2` again. Its probabilities in the basis `|1⟩, |2⟩, |3⟩` are `1/4, 1/4, 1/2`. Multiplying by `e^{0.7i}` changes nothing. Flipping the sign of the second component's imaginary unit, `|ψ′⟩ = (1, −i, 1 − i)/2`, changes a relative phase: it leaves every `|ψ_j|²` alone, but the overlap with `|+i⟩ = (|1⟩ + i|2⟩)/√2` changes from `|1 + 1|²/8 = 1/2` to `|1 − 1|²/8 = 0`:

```text
--- Example 7.3: Global and relative phases
probabilities in the basis {|1>,|2>,|3>}:
  psi              0.2500 0.2500 0.5000
  e^(0.7i) psi     0.2500 0.2500 0.5000
  psi' (i -> -i)   0.2500 0.2500 0.5000
probability of |+i> = (|1> + i|2>)/sqrt2:
  psi 0.5000   e^(0.7i) psi 0.5000   psi' 0.0000
```

In the original basis `|ψ⟩` and `|ψ′⟩` look identical; along `|+i⟩` one gives the outcome half the time and the other never. [§7.4.3](#743-eigenvectors-have-no-phase) returns to this distinction: it is why eigenvectors from two programs can disagree while both are correct.

#### Exercises

**Exercise 7.1.** Show from conjugate symmetry alone that `⟨ψ|ψ⟩` is real, and from linearity in the second slot that `⟨aφ|ψ⟩ = a*⟨φ|ψ⟩`.

<details><summary>Answer</summary>

Put `φ = ψ` in `⟨φ|ψ⟩ = ⟨ψ|φ⟩*`: `⟨ψ|ψ⟩` equals its own conjugate, so it is real. For the second, `⟨aφ|ψ⟩ = ⟨ψ|aφ⟩* = (a⟨ψ|φ⟩)* = a*⟨ψ|φ⟩* = a*⟨φ|ψ⟩`.

</details>

**Exercise 7.2.** Normalize `|w⟩ = (1 + i, 2, −i)` and give the probabilities of the three basis outcomes.

<details><summary>Answer</summary>

`⟨w|w⟩ = |1 + i|² + 4 + |−i|² = 2 + 4 + 1 = 7`, so the normalized state is `|w⟩/√7`. The probabilities are `2/7 = 0.285714`, `4/7 = 0.571429` and `1/7 = 0.142857`. They add to one.

</details>

**Exercise 7.3.** Let `|ψ_α⟩ = (|1⟩ + e^{iα}|2⟩)/√2`. Find the probability of the outcome `|+⟩ = (|1⟩ + |2⟩)/√2` as a function of `α`. What does the answer say about relative phases?

<details><summary>Answer</summary>

`⟨+|ψ_α⟩ = (1 + e^{iα})/2`, so `P = |1 + e^{iα}|²/4 = (1 + cos α)/2`. It is 1, `1/2` and 0 at `α = 0, π/2, π`. In the basis `|1⟩, |2⟩` the probabilities are `1/2` for every `α`, yet the relative phase controls the outcome along `|+⟩` completely: two-path interference in its simplest form.

</details>

### 7.1.2 Completeness and Change of Basis

An arrow in a plane can be described along any pair of perpendicular axes; the arrow does not change, only the description. The tool that moves between descriptions of a quantum state is the completeness relation.

#### The Completeness Relation

An **orthonormal basis** of an `N`-dimensional space is a set of `N` kets `|n⟩` with `⟨m|n⟩ = δ_mn`. Every ket can be expanded in it, `|ψ⟩ = Σ_n c_n |n⟩`, and taking the inner product with `⟨m|` gives the coefficients: `⟨m|ψ⟩ = Σ_n c_n ⟨m|n⟩ = c_m`. Putting the coefficients back,

    |ψ⟩ = Σ_n |n⟩⟨n|ψ⟩ = (Σ_n |n⟩⟨n|) |ψ⟩.

This holds for every `|ψ⟩`, so the operator in brackets is the identity:

    Σ_n |n⟩⟨n| = 1.

This is the **completeness relation**, the most useful equation in Dirac notation: a `1` can be inserted anywhere, and inserting it turns abstract products into sums over components. The Born probabilities add to one because of it: `Σ_n |⟨n|ψ⟩|² = Σ_n ⟨ψ|n⟩⟨n|ψ⟩ = ⟨ψ|1|ψ⟩ = 1`.

A prism splits white light into colours, and a second prism recombines them. The operator `|n⟩⟨n|` picks out one colour, and the sum over all colours puts the beam back together. Block one colour and the beam is not restored: the relation needs the *whole* basis.

**Example 7.4** (Completeness in C^2). In two dimensions take the basis `|+⟩ = (1, 1)/√2`, `|−⟩ = (1, −1)/√2` and the state `|v⟩ = (0.6, 0.8i)`. By hand, `⟨+|v⟩ = (0.6 + 0.8i)/√2` and `⟨−|v⟩ = (0.6 − 0.8i)/√2`, each with modulus squared `(0.36 + 0.64)/2 = 1/2`.

```text
--- Example 7.4: Completeness in C^2
|+><+| + |-><-| = 1 to 1e-15: True
<+|v> = 0.42426407+0.56568542i   <-|v> = 0.42426407-0.56568542i
|<+|v>|^2 = 0.5000   |<-|v>|^2 = 0.5000   sum = 1.0000
rebuilt from both, to 1e-15: True;  from |+> alone: norm 0.707107
```

Keeping only `|+⟩⟨+|` gives a vector of norm `1/√2`: half the basis, half the probability. Nor is `|v⟩` "half `|+⟩` and half `|−⟩`" like a coin that is secretly one or the other; its components carry the phases `±53.13°`, which matter in yet another basis, as Example 7.3 showed.

#### Wave Functions as Components

The position basis is the continuous version. Let `|x⟩` be the particle sharply at `x`. These kets are not normalizable (position eigenfunctions are delta functions), but they are orthonormal, `⟨x|x′⟩ = δ(x − x′)`, and complete:

    ∫ |x⟩⟨x| dx = 1.

Expanding a state, `|ψ⟩ = ∫ |x⟩⟨x|ψ⟩ dx`, shows that its components in this basis are the numbers `⟨x|ψ⟩`. They are the wave function:

    ψ(x) = ⟨x|ψ⟩.

The wave function of [Chapter 2](02-schrodinger-equation.md) is the list of components of the state in the position basis, and `⟨φ|ψ⟩ = ∫ ⟨φ|x⟩⟨x|ψ⟩ dx` is the familiar integral. The momentum kets `|p⟩` have the position components `⟨x|p⟩ = e^{ipx/ħ}/√(2πħ)`, the plane waves of [§3.2.1](03-uncertainty.md#321-the-momentum-operator), and the components of `|ψ⟩` in this basis form the momentum wave function. Inserting the position completeness relation gives

    φ(p) = ⟨p|ψ⟩ = ∫ ⟨p|x⟩⟨x|ψ⟩ dx = (2πħ)^{−1/2} ∫ e^{−ipx/ħ} ψ(x) dx.

This is the Fourier transform of [§3.2.2](03-uncertainty.md#322-momentum-space), now with a meaning: a change of basis. A piece of music can be stored as a waveform or as a spectrum.

**Example 7.5** (The momentum wave function as a change of basis). For the packet `gaussian_packet(x, 1, 2)` of [§2.3.1](02-schrodinger-equation.md#231-solving-the-free-particle-in-fourier-space) (`σ₀ = 1`, `k₀ = 2`, `ħ = 1`), the program sums the change-of-basis integral over 1601 points on `[−20, 20]` with the kernel `⟨p|x_j⟩ = e^{−ipx_j}/√(2π)`, compares with the closed form `φ(p) = (2σ₀²/π)^{1/4} e^{−σ₀²(p − k₀)²}`, and also uses the FFT-based `momentum_distribution`:

```text
--- Example 7.5: The momentum wave function as a change of basis
Gaussian, sigma0 = 1, k0 = 2 (hbar = 1); phi(p) = sum_j <p|x_j> psi(x_j) h
  p = 1: sum 0.32860605+0.00000000i   closed form 0.32860605
  p = 2: sum 0.89324384+0.00000000i   closed form 0.89324384
  p = 3: sum 0.32860605+0.00000000i   closed form 0.32860605
FFT route (momentum_distribution): <p> = 2.000000   Delta p = 0.500000
```

The plain sum agrees with the closed form to `10⁻¹²`, and the FFT route gives `⟨p⟩ = ħk₀ = 2` and `Δp = ħ/(2σ₀) = 0.5`, as [Chapter 3](03-uncertainty.md) found.

#### Matrices of Operators and Change of Basis

An operator `A` turns kets into kets. Inserting completeness on both sides,

    A = 1·A·1 = Σ_m Σ_n |m⟩⟨m|A|n⟩⟨n| = Σ_mn A_mn |m⟩⟨n|,

shows that `A` is described by its **matrix elements** `A_mn = ⟨m|A|n⟩`. Products of operators are products of matrices, `(AB)_mn = ⟨m|A·1·B|n⟩ = Σ_k A_mk B_kn`. Operator algebra has become matrix algebra, which is why [§5.2.2](05-harmonic-oscillator.md#522-position-and-momentum-as-matrices) could write the ladder operators as matrices.

The matrices depend on the basis. Given a second orthonormal basis `{|n′⟩}`, define the matrix `S_mn = ⟨m′|n⟩`, the overlap of the new basis vectors with the old. The new components of a state are

    ψ′_m = ⟨m′|ψ⟩ = Σ_n ⟨m′|n⟩⟨n|ψ⟩ = Σ_n S_mn ψ_n,   that is,   ψ′ = Sψ,

and the new matrix of an operator is

    A′_mk = ⟨m′|A|k′⟩ = Σ_n Σ_l ⟨m′|n⟩ A_nl ⟨l|k′⟩,   that is,   A′ = S A S†,

since `⟨l|k′⟩ = ⟨k′|l⟩* = (S†)_lk`. The matrix `S` is **unitary**, `S†S = SS† = 1` (Exercise 7.4), which is what keeps lengths and probabilities the same in both descriptions. Expectation values are the same in any basis, because `ψ′†A′ψ′ = ψ†S†SAS†Sψ = ψ†Aψ`.

**Example 7.6** (σ_z seen from the |+>, |-> basis). The Pauli matrix `σ_z = diag(1, −1)` (`qm.SIGMA_Z`) measures which of `|g⟩ = (1, 0)` and `|e⟩ = (0, 1)` a two-level system is in. In the basis `|±⟩ = (|g⟩ ± |e⟩)/√2` the change-of-basis matrix has the bras `⟨+|` and `⟨−|` as its rows:

```text
--- Example 7.6: sigma_z seen from the |+>, |-> basis
S = (1/sqrt2) [[1, 1], [1, -1]],  S sigma_z S^dagger =
  [[0, 1], [1, 0]]  (= sigma_x)
S^dagger S = 1 to 1e-15: True
<sigma_z> for v = (0.6, 0.8i): old basis -0.2800, new basis -0.2800
```

In the new basis `σ_z` has become `σ_x`: the operator did not change, only the axes. It now flips `|+⟩` into `|−⟩`, because `|+⟩` is not an eigenvector of `σ_z`. The expectation value for `|v⟩` is `0.36 − 0.64 = −0.28` in both bases.

#### Exercises

**Exercise 7.4.** Use the completeness of both bases to show that `S_mn = ⟨m′|n⟩` is unitary.

<details><summary>Answer</summary>

`(SS†)_mk = Σ_n ⟨m′|n⟩⟨n|k′⟩ = ⟨m′|k′⟩ = δ_mk` by completeness of the old basis, and `(S†S)_nl = Σ_m ⟨n|m′⟩⟨m′|l⟩ = δ_nl` by that of the new.

</details>

**Exercise 7.5.** Using `⟨x|p⟩ = e^{ipx/ħ}/√(2πħ)` and position completeness, show that `⟨p|p′⟩ = δ(p − p′)`.

<details><summary>Answer</summary>

`⟨p|p′⟩ = ∫ ⟨p|x⟩⟨x|p′⟩ dx = (2πħ)^{−1} ∫ e^{i(p′ − p)x/ħ} dx`. With `u = x/ħ` the integral is `ħ ∫ e^{i(p′ − p)u} du = 2πħ δ(p′ − p)`, so `⟨p|p′⟩ = δ(p − p′)`. The factor `1/√(2πħ)` in `⟨x|p⟩` is chosen to make this come out with coefficient 1.

</details>

**Exercise 7.6.** Find the matrix of `σ_y = [[0, −i], [i, 0]]` in the basis `|±⟩` of Example 7.6. Predict it before you compute it.

<details><summary>Answer</summary>

`Sσ_yS† = −σ_y`. With `S = (1/√2)[[1, 1], [1, −1]]`, `Sσ_y = (1/√2)[[i, −i], [−i, −i]]`, and multiplying by `S† = S` gives `[[0, i], [−i, 0]] = −σ_y`. The change of basis swaps `σ_z` and `σ_x` and reverses `σ_y`, like a 180° rotation about the axis halfway between x and z. [§8.4.2](08-spin.md#842-rotations-of-spinors) explains this picture.

</details>

## 7.2 Hermitian Operators and the Spectral Theorem

[§3.1](03-uncertainty.md#31-observables-are-hermitian-operators) postulated that observables are Hermitian operators. This sub chapter explains why they are the right objects: their eigenvalues are real, so they can be measurement results, and their eigenvectors form an orthonormal basis, the **spectral theorem**. [§7.2.1](#721-hermitian-operators) proves the first fact. [§7.2.2](#722-the-spectral-theorem-and-functions-of-operators) states the theorem and uses it to define functions of operators, of which the time-evolution operator of [§7.3](#73-time-evolution-and-unitary-operators) is the most important.

### 7.2.1 Hermitian Operators

The test matrix for this sub chapter is `random_hermitian(6, seed=7)`, built from a random complex matrix `M` as `(M + M†)/2`:

```python
def random_hermitian(n, seed=0):
    rng = np.random.default_rng(seed)
    m = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (m + dagger(m)) / 2
```

A random matrix has no special structure, so a result that holds for it holds because of Hermiticity alone.

#### The Adjoint and Hermiticity

The **adjoint** `A†` of an operator `A` is defined by moving `A` from one side of an inner product to the other:

    ⟨φ|Aψ⟩ = ⟨A†φ|ψ⟩   for all |φ⟩, |ψ⟩.

In an orthonormal basis `(A†)_mn = A_nm*`, the conjugate transpose, which `qm.dagger` computes. The rules are `(AB)† = B†A†` (Exercise 7.7), `(cA)† = c*A†` and `(|ψ⟩⟨φ|)† = |φ⟩⟨ψ|`; the bra of `A|ψ⟩` is `⟨ψ|A†`.

An operator is **Hermitian** if `A† = A`: its diagonal is real, and each entry below the diagonal is the conjugate of its mirror above. [§3.1.1](03-uncertainty.md#311-operators-and-expectation-values) used the integral form, `∫ f*(Ag) dx = ∫ (Af)* g dx`, for `x`, `p = −iħ d/dx` and `H`. The `i` in `p` is needed: `d/dx` alone is anti-Hermitian (integration by parts moves it across with a minus sign). A `2 × 2` Hermitian matrix `[[a, b], [b*, d]]` has four real parameters and can be written `c₀·1 + c_x σ_x + c_y σ_y + c_z σ_z` with real `c`'s, which is why the Pauli matrices appear in every two-level problem.

**Example 7.7** (The adjoint and a Hermitian test matrix). The program checks the defining identity of the adjoint for a random, non-Hermitian complex `6 × 6` matrix `A` and two random vectors, and then checks that the course's test matrix is Hermitian:

```text
--- Example 7.7: The adjoint and a Hermitian test matrix
random A: <f|Ag> = <A^dagger f|g> to 1e-12: True   (A is not Hermitian: max|A - A^dagger| = 3.802)
random_hermitian(6, seed=7): H - H^dagger = 0 exactly: True
diagonal of H: +0.0012 +1.3402 -0.0293 -0.2351 -0.0485 -0.8075
Im H_nn = 0 exactly: True
```

The adjoint identity holds for any matrix; Hermiticity is the extra condition `A† = A`. The construction `(M + M†)/2` makes `H` Hermitian exactly, to the last bit. Entry `(j, i)` is computed as `m_ji + conj(m_ij)`, which is the exact conjugate of entry `(i, j)`, `m_ij + conj(m_ji)`, because floating-point addition is commutative and conjugation only flips a sign. The diagonal is real for the same reason: `m_ii + conj(m_ii)` has zero imaginary part.

#### Real Eigenvalues and Orthogonal Eigenvectors

Two properties make Hermitian operators fit to be observables. Let `A|n⟩ = a_n|n⟩` and `A|m⟩ = a_m|m⟩`. Compute `⟨m|A|n⟩` in two ways: letting `A` act to the right gives `a_n⟨m|n⟩`, and letting it act to the left (using `A† = A`, so the bra of `A|m⟩` is `a_m*⟨m|`) gives `a_m*⟨m|n⟩`. Subtracting,

    (a_n − a_m*) ⟨m|n⟩ = 0.

- With `m = n`, `⟨n|n⟩ > 0`, so `a_n = a_n*`: **every eigenvalue is real.**
- With `a_m ≠ a_n` (and both now known to be real), the bracket is non-zero, so `⟨m|n⟩ = 0`: **eigenvectors of distinct eigenvalues are orthogonal.**

A meter reads real numbers, and distinct outcomes must be perfectly distinguishable: in the eigenstate `|n⟩`, the probability of finding `|m⟩` is `|⟨m|n⟩|² = 0`. Compare the rotation `[[0, 1], [−1, 0]]`, which turns every real arrow by 90° and has eigenvalues `±i`, or a non-symmetric matrix whose eigenvectors overlap. Hermiticity rules out both failures.

**Example 7.8** (Real eigenvalues and orthogonal eigenvectors). The program uses `np.linalg.eigvals`, a general solver free to return complex numbers, and contrasts two non-Hermitian matrices:

```text
--- Example 7.8: Real eigenvalues and orthogonal eigenvectors
eigenvalues (general solver): -3.7781 -2.3690 -0.1787 +0.9220 +2.2881 +3.3366
max |Im E| < 1e-13: True;  sum E_n = +0.221067,  Tr H = +0.221067
eigenvector matrix: V^dagger V = 1 to 1e-13: True
non-Hermitian [[1,1],[0,2]]: eigenvalues 1, 2;  |<v1|v2>| = 0.70710678
real antisymmetric [[0,1],[-1,0]]: eigenvalues 0.00000000-1.00000000i, 0.00000000+1.00000000i
```

The general solver finds real eigenvalues, which add up to the trace, `0.221067` (Exercise 7.10). The eigenvectors from `eigenstates` (`scipy.linalg.eigh`) form a unitary matrix `V`. The triangular matrix has eigenvectors `(1, 0)` and `(1, 1)/√2` at 45° to each other, and the rotation has imaginary eigenvalues. Neither could represent a measurement.

#### Expectation Values and Measurement

The measurement postulate of [Chapter 3](03-uncertainty.md) now reads cleanly. Measuring `A` on the state `|ψ⟩` gives the eigenvalue `a_n` with probability `|⟨n|ψ⟩|²`, and the average over many identically prepared copies is

    ⟨A⟩ = Σ_n a_n |⟨n|ψ⟩|² = Σ_n ⟨ψ|n⟩ a_n ⟨n|ψ⟩ = ⟨ψ|A|ψ⟩.

The middle step uses `Σ_n a_n|n⟩⟨n| = A`, the spectral theorem of the next section. The "sandwich" `⟨ψ|A|ψ⟩` needs no eigenvectors, so it is the formula of choice in calculations (`qm.expectation`). The eigenvalue form describes the experiment, a histogram of outcomes `a_n` with heights `|⟨n|ψ⟩|²`; the sandwich is a fast way to its mean, as a class average can be computed from all the marks or from how many students got each mark. The spread `ΔA = √(⟨A²⟩ − ⟨A⟩²)` is the standard deviation of the outcomes.

**Example 7.9** (An expectation value, computed and measured). For the uniform state `|u⟩ = (1, 1, 1, 1, 1, 1)/√6` the sandwich has the closed form `⟨u|H|u⟩ = (1/6) Σ_ij H_ij`. The program computes the probabilities, the mean in both forms, and simulates 100,000 measurements (seed 2026):

```text
--- Example 7.9: An expectation value, computed and measured
P(E_n) = |<n|u>|^2: 0.7396 0.1168 0.0071 0.0083 0.0229 0.1053   sum 1.000000
<H> = sum E_n P(E_n) = -2.660662   <u|H|u> = -2.660662   (sum of all H_ij)/6 = -2.660662
Delta H = 2.330904;  mean of 100000 simulated measurements = -2.6671
```

The three routes to `⟨H⟩` agree. The simulated mean differs from it by `0.0064`, less than one standard error, `ΔH/√N = 2.33/316 = 0.0074`. A sample of this size should miss by about that much. Each measurement gives one of the six eigenvalues, never `−2.66` itself: 74% of the time the lowest level `−3.7781`. The spread `ΔH = 2.33` is a property of the state, not of the apparatus.

#### Exercises

**Exercise 7.7.** Prove `(AB)† = B†A†`. Show that the product of two Hermitian operators is Hermitian exactly when they commute, and check this with `σ_x σ_z`.

<details><summary>Answer</summary>

`⟨φ|ABψ⟩ = ⟨A†φ|Bψ⟩ = ⟨B†A†φ|ψ⟩`, so `(AB)† = B†A†`. For Hermitian `A`, `B` this is `BA`, which equals `AB` exactly when `[A, B] = 0`. Direct multiplication gives `σ_x σ_z = [[0, −1], [1, 0]] = −iσ_y`. Its adjoint is `+iσ_y = σ_zσ_x`, so the product is anti-Hermitian, because `σ_x` and `σ_z` anticommute.

</details>

**Exercise 7.8.** Show that for Hermitian `A` and `B` the commutator `[A, B]` is anti-Hermitian, so its eigenvalues are purely imaginary, and that `i[A, B]` is Hermitian. Check this numerically with `random_hermitian(6, seed=7)` and `random_hermitian(6, seed=8)`. Where did this fact matter in [Chapter 3](03-uncertainty.md)?

<details><summary>Answer</summary>

`[A, B]† = (AB − BA)† = BA − AB = −[A, B]`. If `C† = −C`, then `iC` is Hermitian, with real eigenvalues `λ`, so `C` has eigenvalues `−iλ`. The program confirms both. In [§3.3.2](03-uncertainty.md#332-robertsons-inequality), Robertson's inequality contains `|⟨[A, B]⟩|`, which is the modulus of a purely imaginary number. For `x` and `p`, `[x, p] = iħ`, and `i[x, p] = −ħ` is a real multiple of the identity.

</details>

**Exercise 7.9.** For the state `|u⟩` of Example 7.9, what is the probability of measuring the lowest energy? Compute `ΔH` from the probabilities, `ΔH² = Σ_n E_n² P_n − ⟨H⟩²`, and compare with `qm.operator_spread`.

<details><summary>Answer</summary>

`P(E_1) = 0.7396`. Both routes give `ΔH = 2.330904`. The eigenvalue form of the variance follows from `⟨H²⟩ = Σ_n E_n² |⟨n|u⟩|²`, since `H²|n⟩ = E_n²|n⟩`.

</details>

### 7.2.2 The Spectral Theorem and Functions of Operators

The spectral theorem adds that a Hermitian operator on an `N`-dimensional space has `N` orthonormal eigenvectors, a complete basis. Every Hermitian operator is then a weighted sum of projectors, and functions of operators are easy to define.

#### The Spectral Decomposition

**The spectral theorem.** If `A = A†`, there is an orthonormal basis `{|n⟩}` of eigenvectors of `A`, with real eigenvalues `a_n`, and

    A = Σ_n a_n |n⟩⟨n|.

The formula follows from completeness: `A = A·1 = Σ_n A|n⟩⟨n| = Σ_n a_n|n⟩⟨n|`. The hard part is the existence of the basis, proved by induction on the dimension: `A` has at least one eigenvector (its characteristic polynomial has a root), a Hermitian `A` maps the subspace orthogonal to it into itself, and the argument repeats there. Within a degenerate eigenspace the eigenvectors can be chosen orthogonal by Gram–Schmidt; [§7.4.3](#743-eigenvectors-have-no-phase) returns to the freedom in that choice.

In matrix language `A = VDV†`, with `D = diag(a_1, …, a_N)` and the eigenvectors as the columns of the unitary `V`. A graphic equalizer is a good picture: it splits sound into frequency bands (the eigenvectors), multiplies each band by its own gain (the eigenvalue), and adds the bands back together.

**Example 7.10** (The spectral theorem for the 6x6 matrix). This is the worked example of the course text. The program builds `Σ_n |n⟩⟨n|` and `Σ_n E_n|n⟩⟨n|` from the eigenvectors of the test matrix:

```text
--- Example 7.10: The spectral theorem for the 6x6 matrix
random Hermitian 6x6 (seed 7): eigenvalues -3.7781 -2.3690 -0.1787 +0.9220 +2.2881 +3.3366
completeness  max |sum |n><n| - 1| < 1e-13: True
spectral theorem  max |sum E_n |n><n| - H| < 1e-13: True
```

Six rank-one outer products add up to the identity; weighted by the eigenvalues, they rebuild `H` to round-off.

#### Projectors

The operator `P_n = |n⟩⟨n|` built from a normalized ket is a **projector**: it keeps the component of a state along `|n⟩` and discards the rest. Its properties follow from `⟨n|n⟩ = 1`:

- `P_n² = |n⟩⟨n|n⟩⟨n| = P_n`. Projecting twice is the same as projecting once.
- `P_n† = P_n`. It is Hermitian, with eigenvalues 1 (along `|n⟩`) and 0 (perpendicular).
- `P_m P_n = 0` for `m ≠ n`. Projections onto perpendicular directions annihilate each other.
- `Tr P_n = 1`, the dimension of the subspace it projects onto.

`P_n` answers the yes/no question "is the system in `|n⟩`?", and `⟨ψ|P_n|ψ⟩ = |⟨n|ψ⟩|²` is the probability of "yes". Every observable is a weighted sum of such questions, weighted by the values the meter displays. For a degenerate eigenvalue the projector onto the whole eigenspace replaces `|n⟩⟨n|`. A shadow is a familiar projector: the shadow of the shadow is the shadow, and a stick standing straight up casts none.

**Example 7.11** (Projectors and probabilities). For the six eigenvectors of the test matrix:

```text
--- Example 7.11: Projectors and probabilities
P_n^2 = P_n: True   P_n^dagger = P_n: True   P_m P_n = 0 (m != n): True
Tr P_n: 1.000000 1.000000 1.000000 1.000000 1.000000 1.000000
<u|P_n|u>: 0.7396 0.1168 0.0071 0.0083 0.0229 0.1053
```

The expectation values of the projectors in the uniform state `|u⟩` are exactly the probabilities of Example 7.9. A probability in quantum mechanics is always the expectation value of a projector.

#### Functions of an Operator

For a Hermitian operator the spectral theorem defines `e^A`, `√A` or any other function: apply it to each eigenvalue and keep the eigenvectors,

    f(A) = Σ_n f(a_n) |n⟩⟨n|.

In the equalizer picture, `f` changes each gain from `a_n` to `f(a_n)`. For polynomials and power series it agrees with the obvious definition, since `A² = Σ_n a_n²|n⟩⟨n|` (the cross terms vanish because `P_mP_n = 0`). One special case matters most. If `B² = 1`, the only eigenvalues are `±1`, and the spectral theorem gives, for any function,

    f(B) = f(1) (1 + B)/2 + f(−1) (1 − B)/2,

since `(1 ± B)/2` are the projectors onto the two eigenspaces. For `f(b) = e^{iθb}` this is `e^{iθB} = cos θ · 1 + i sin θ · B`, a matrix version of Euler's formula. The Pauli matrices square to 1, and so does the `n̂·σ` of [§7.4.1](#741-rabi-oscillations), so this identity will produce the Rabi propagator there and the spin rotations of [§8.4.2](08-spin.md#842-rotations-of-spinors).

**Example 7.12** (Functions of an operator). The program computes `e^{0.8iσ_x}` from the spectral formula, the closed form and 39 Taylor terms, shows the trap of `np.exp` applied entry by entry, and takes the square root of `A = H − (E_1 − 1)·1`, whose eigenvalues are at least 1:

```text
--- Example 7.12: Functions of an operator
exp(i 0.8 sigma_x): spectral = closed form to 1e-15: True; Taylor series too: True
  entries: 0.69670671+0.00000000i on the diagonal, 0.00000000+0.71735609i off it
elementwise np.exp: diagonal 1.00000000+0.00000000i  (wrong: should be cos 0.8 = 0.69670671)
square root of A = H - (E_1 - 1): sqrt(A)^2 = A to 1e-13: True
```

The three routes agree. The entry-by-entry exponential gives `e⁰ = 1` on the diagonal, where the true one has `cos 0.8 = 0.697`. A function of a matrix is not the function of its entries, except for diagonal matrices, which is what the spectral theorem reduces every Hermitian matrix to. `scipy.linalg.expm` and `sqrtm` are matrix functions; `np.exp` and `np.sqrt` work entry by entry.

#### Exercises

**Exercise 7.10.** Use the spectral theorem to show that `Tr A = Σ_n a_n` and `det A = Π_n a_n`. Check both for the test matrix.

<details><summary>Answer</summary>

`A = VDV†` with `V` unitary, so `Tr A = Tr(DV†V) = Tr D = Σ a_n` (the trace is cyclic), and `det A = det V · det D · det V† = |det V|² Π a_n = Π a_n`. For the test matrix `Tr H = 0.221067` and `det H = −11.257710`, negative because three of the six eigenvalues are negative.

</details>

**Exercise 7.11.** Find a square root of `σ_x`, a matrix `R` with `R² = σ_x`, using the spectral theorem with `√1 = 1` and `√(−1) = i`. Is `R` unitary?

<details><summary>Answer</summary>

`σ_x` has eigenvalues `±1` with eigenvectors `|±⟩`, so `R = |+⟩⟨+| + i|−⟩⟨−| = (1/2)[[1 + i, 1 − i], [1 − i, 1 + i]]`. Then `R² = |+⟩⟨+| − |−⟩⟨−| = σ_x`. `R` is unitary, because its eigenvalues `1` and `i` have modulus 1. Quantum computing calls it the square root of NOT. Other sign choices give three more square roots.

</details>

**Exercise 7.12.** Compute `e^{σ_x}` with the identity for `B² = 1` and compare with `np.exp(qm.SIGMA_X)`.

<details><summary>Answer</summary>

With `f(b) = e^b`, `e^{σ_x} = cosh 1 · 1 + sinh 1 · σ_x = [[1.5430806, 1.1752012], [1.1752012, 1.5430806]]`, which `scipy.linalg.expm` confirms. The entry-by-entry `np.exp` gives `[[1, e], [e, 1]] = [[1, 2.7182818], [2.7182818, 1]]`, which is not even close.

</details>

## 7.3 Time Evolution and Unitary Operators

Time evolution is described by a unitary operator, which turns the state vector without changing its length. [§7.3.1](#731-unitary-operators-and-the-propagator) shows that the Schrödinger equation is solved by `U(t) = e^{−iHt/ħ}`, builds it from the spectral theorem as `unitary_propagator` does, and checks it against an independent algorithm. [§7.3.2](#732-dynamics-in-the-energy-basis) looks at the dynamics in the energy basis, and at what happens when the evolution is chopped into time steps.

### 7.3.1 Unitary Operators and the Propagator

A rotation keeps lengths and angles. Unitary operators are the rotations of a complex vector space, and since length means total probability and angle means overlap, they keep every probability the same.

#### Unitarity Preserves Probability

An operator `U` is **unitary** if `U†U = UU† = 1`, that is, if its inverse is its adjoint. Then for any two states

    ⟨Uφ|Uψ⟩ = ⟨φ|U†U|ψ⟩ = ⟨φ|ψ⟩,

so all inner products, and with them all norms and all transition probabilities `|⟨φ|ψ⟩|²`, are unchanged. In a basis, the columns of a unitary matrix are orthonormal, and so are its rows. The change-of-basis matrix `S` of [§7.1.2](#712-completeness-and-change-of-basis) is unitary for this reason: its rows are the bras of an orthonormal basis.

Unitary and Hermitian operators are close relatives. Both are diagonalized by an orthonormal basis, and their eigenvalues lie on the unit circle and on the real line respectively. If `A` is Hermitian, `e^{iA}` is unitary, as a real angle generates the rotation `e^{iθ}` of the complex plane.

**Example 7.13** (The eigenvector matrix as a unitary change of basis). The eigenvector matrix `V` of the test matrix is unitary. Its adjoint `S = V†` has the eigenvector bras as rows, so it changes basis to the **energy basis**, where `H` is diagonal:

```text
--- Example 7.13: The eigenvector matrix as a unitary change of basis
S^dagger S = 1 to 1e-13: True
S H S^dagger = diag(E_1, ..., E_6) to 1e-13: True
<Sa|Sb> = <a|b> to 1e-12: True;  |Sa| = 3.11256376, |a| = 3.11256376
```

Diagonalizing a Hermitian matrix is finding the unitary change of basis to its eigenvectors. Inner products and norms are the same in both bases.

#### The Propagator from the Spectral Theorem

The Schrödinger equation of [§2.2.1](02-schrodinger-equation.md#221-from-plane-waves-to-a-wave-equation), written for kets, is

    iħ d|ψ(t)⟩/dt = H|ψ(t)⟩.

For a time-independent `H` it is solved most easily in the energy basis. Write `c_n(t) = ⟨n|ψ(t)⟩` for the components and take the inner product of the equation with `⟨n|`. Because `⟨n|H = E_n⟨n|`, the equations decouple:

    iħ dc_n/dt = E_n c_n,    so    c_n(t) = e^{−iE_n t/ħ} c_n(0).

Each component keeps its modulus and turns its phase at the rate `E_n/ħ`. Putting the components back together with completeness,

    |ψ(t)⟩ = Σ_n e^{−iE_n t/ħ} |n⟩⟨n|ψ(0)⟩ = U(t)|ψ(0)⟩,
    U(t) = e^{−iHt/ħ} = Σ_n e^{−iE_n t/ħ} |n⟩⟨n|.

The **propagator** `U(t)` is the function `f(E) = e^{−iEt/ħ}` of `H`, in the sense of [§7.2.2](#722-the-spectral-theorem-and-functions-of-operators). Its properties follow directly from the formula:

- **Unitary.** `U†U = Σ_n |e^{−iE_n t/ħ}|² |n⟩⟨n| = Σ_n |n⟩⟨n| = 1`, because the `E_n` are real. This is why `H` must be Hermitian: total probability is conserved.
- **Group property.** `U(t₁)U(t₂) = U(t₁ + t₂)`, since the exponentials multiply. Evolving for `t₁` and then for `t₂` is evolving for `t₁ + t₂`.
- **Time reversal.** `U(−t) = U(t)† = U(t)⁻¹`. Running the clock backward undoes the evolution exactly.

The course builds `U(t)` exactly this way:

```python
def unitary_propagator(hamiltonian, t, hbar=1.0):
    w, v = linalg.eigh(hamiltonian)
    return (v * np.exp(-1j * w * t / hbar)) @ dagger(v)
```

`v * np.exp(...)` multiplies column `n` of `v` by `e^{−iE_n t/ħ}`, and the product with `v†` performs the sum over `n`. The core `evolve(H, ψ, t)` does the same for one vector: into the energy basis with `v†`, multiply by the phases, and back.

The picture to keep is an orchestra of clocks. In the energy basis each component is a clock hand of fixed length, turning at its own rate `E_n/ħ`, and time evolution only winds the clocks. All the apparent complexity of quantum dynamics (populations sloshing between sites, a packet moving and spreading) comes from viewing the clocks from another basis, where their phases interfere.

**Example 7.14** (U(t) two ways). The program builds `U(2.5)` from the eigendecomposition and compares it with `scipy.linalg.expm(−iHt)`, an independent algorithm: it halves the matrix `s` times until it is small, approximates its exponential by a ratio of polynomials (a Padé approximant), and squares the result `s` times. It then checks unitarity, the group property, time reversal, and the core `evolve`:

```text
--- Example 7.14: U(t) two ways
U(2.5) from the eigendecomposition = scipy expm(-iHt) to 1e-12: True
U^dagger U = 1 to 1e-13: True
U(1) U(1.5) = U(2.5) to 1e-12: True
U(-2.5) = U(2.5)^dagger to 1e-12: True
core evolve(H, psi, t) = U(t) psi to 1e-12: True
```

Two algorithms with nothing in common except the matrix agree to `10⁻¹²`. Eigenvalue algorithms for symmetric matrices, such as Jacobi rotations, are described in the computational-physics book, §2.4.1.

#### Eigenvalues on the Unit Circle

A unitary operator has eigenvalues of modulus 1. If `U|u⟩ = λ|u⟩`, then `⟨u|u⟩ = ⟨Uu|Uu⟩ = |λ|²⟨u|u⟩`, so `|λ| = 1`. For the propagator this is visible directly: its eigenvalues are `e^{−iE_n t/ħ}`, points on the unit circle at angles `−E_n t/ħ`. Its determinant, the product of the eigenvalues, is therefore

    det U(t) = Π_n e^{−iE_n t/ħ} = e^{−i (Σ_n E_n) t/ħ} = e^{−i Tr H t/ħ},

a single phase, as a rigid rotation preserves the volume of a box.

**Example 7.15** (Eigenvalues and determinant of U(2.5)). The program computes the eigenvalues and determinant of `U(2.5)`:

```text
--- Example 7.15: Eigenvalues and determinant of U(2.5)
every eigenvalue of U has |lambda| = 1 to 1e-13: True
det U = 0.85112745-0.52495910i   exp(-i Tr H t) = 0.85112745-0.52495910i   (Tr H = +0.221067)
```

The phase of `det U` is `−0.221067 × 2.5 = −0.5527` rad, and `cos(0.5527) = 0.8511`, `sin(0.5527) = 0.5250`. The program also checks that the eigenphases of `U` are the numbers `−E_n t` reduced modulo `2π`. Exercise 7.13 asks what would go wrong if `H` had a complex eigenvalue.

#### Exercises

**Exercise 7.13.** Show that `det U(t) = e^{−i Tr H t/ħ}` and that `U(t)` is unitary for every real `t`. What goes wrong if `H` has a complex eigenvalue? Illustrate with `H = diag(1, 2 − 0.1i)` at `t = 3` (`ħ = 1`).

<details><summary>Answer</summary>

In the eigenbasis `U` is diagonal with entries `e^{−iE_n t/ħ}`, whose product is `e^{−iΣE_n t/ħ} = e^{−i Tr H t/ħ}`, and whose moduli are 1 for real `E_n`. A complex `E_n` gives a factor of modulus `e^{Im E_n t/ħ} ≠ 1`, and the norm grows or decays. For `E_2 = 2 − 0.1i` the probability in the second state after `t = 3` is `e^{−0.6} = 0.548812`. Such non-Hermitian Hamiltonians model levels that decay out of the system, and probability is not conserved.

</details>

**Exercise 7.14.** Show that eigenvectors of a unitary operator with distinct eigenvalues are orthogonal. (Hint: compute `⟨v|U†U|u⟩` two ways.)

<details><summary>Answer</summary>

Let `U|u⟩ = λ|u⟩`, `U|v⟩ = μ|v⟩`. Then `⟨v|u⟩ = ⟨v|U†U|u⟩ = μ*λ⟨v|u⟩`. Since `|μ| = 1`, `μ* = 1/μ`, so `(1 − λ/μ)⟨v|u⟩ = 0`, and `λ ≠ μ` forces `⟨v|u⟩ = 0`. For the propagator this is no surprise: its eigenvectors are those of `H`.

</details>

### 7.3.2 Dynamics in the Energy Basis

If every energy component only turns its phase, what changes in time? And how should the evolution be computed at many times?

#### Stationary States and Bohr Frequencies

If `|ψ(0)⟩ = |n⟩`, only one clock runs: `|ψ(t)⟩ = e^{−iE_n t/ħ}|n⟩` changes by a global phase, and every measurable quantity is constant. [§2.2.3](02-schrodinger-equation.md#223-stationary-states) called such states **stationary**.

Motion needs at least two clocks. For a superposition `|ψ⟩ = Σ_n c_n|n⟩`, the expectation value of any observable `A` is

    ⟨A⟩(t) = Σ_m Σ_n c_m* c_n A_mn e^{i(E_m − E_n)t/ħ},     A_mn = ⟨m|A|n⟩.

The diagonal terms are constant, and each off-diagonal pair oscillates at a **Bohr frequency** `ω_mn = (E_m − E_n)/ħ`. Only energy differences appear, so the zero of energy is arbitrary. Bohr's rule that an atom emits light at `(E_m − E_n)/h` says that its charge oscillates at the Bohr frequencies of its superposition; [§10.3](10-hydrogen.md#103-real-atoms-reduced-mass-and-spectral-lines) reads the hydrogen spectrum this way.

For two levels the formula has one oscillating term. With `|ψ⟩ = (|1⟩ + |2⟩)/√2`,

    ⟨A⟩(t) = (A_11 + A_22)/2 + Re(A_12 e^{−iω t}),    ω = (E_2 − E_1)/ħ,

an oscillation of amplitude `|A_12|`, like the beat of two tuning forks at the difference of their pitches.

**Example 7.16** (Stationary states and a Bohr frequency). The program evolves the lowest eigenstate of the test matrix, then the superposition of the two lowest, comparing the population of the first basis vector `e_1` (`A = |e_1⟩⟨e_1|`) with the formula, and last starts from `e_1` itself:

```text
--- Example 7.16: Stationary states and a Bohr frequency
eigenstate |1>: |<j|psi(t)>|^2 unchanged over t in [0, 20] to 1e-13: True
superposition (|1>+|2>)/sqrt2: Bohr frequency E_2 - E_1 = 1.409106, period 4.458986
  <A>(t) = (A_11+A_22)/2 + Re(A_12 e^(-i w t)) matches evolution at 401 times to 1e-12: True
  A = |e_1><e_1|: <A> swings between (A_11+A_22)/2 -+ |A_12| = 0.0001 and 0.2958
start in basis vector e_1: populations add to 1 at all 401 times to 1e-13: True
```

The Bohr frequency is `E_2 − E_1 = −2.3690 − (−3.7781)`, and the population of `e_1` repeats with period `2π/1.409106 = 4.458986`, swinging from almost 0 (the two components nearly cancel on `e_1`) to 0.296. Started in `e_1`, all six components are present, fifteen Bohr frequencies appear, and the populations slosh irregularly; the notebook stacks them in a plot that always fills exactly `[0, 1]`.

#### Many Time Steps: Reusing the Propagator

`evolve` diagonalizes `H` on every call. For many times it is cheaper to build `U(Δt)` once and apply it repeatedly, which the group property makes exact: `U(Δt)^N = U(NΔt)`. Each step is a matrix-vector product, `O(N²)` against the `O(N³)` of a diagonalization, and round-off does not grow systematically, because each step is unitary.

Compare the simplest time-stepping scheme, the explicit Euler step from the Taylor expansion `|ψ(t + Δt)⟩ ≈ (1 − iHΔt/ħ)|ψ(t)⟩`. In the energy basis it multiplies each component by `1 − iE_nΔt/ħ`, a complex number of modulus

    |1 − iE_nΔt/ħ| = √(1 + (E_nΔt/ħ)²) > 1.

Every component grows at every step, whatever `Δt`: the eigenvalues of `−iH/ħ` lie on the imaginary axis, outside Euler's stability region. The computational-physics book derives this in §12.1.2, and its §12.2.1 gives the cure used for large grids, the exactly unitary Crank–Nicolson step (Exercise 7.16).

**Example 7.17** (Reusing one propagator, and the Euler step that cannot). Starting from `e_1`, the program applies `U(0.05)` 400 times and compares with `U(20)` applied once. It then takes 400 Euler steps of the same size and compares the squared norm with the prediction `Σ_n |c_n|²(1 + E_n²Δt²)^{400}`, where `c_n = ⟨n|e_1⟩`:

```text
--- Example 7.17: Reusing one propagator, and the Euler step that cannot
U(0.05) applied 400 times = U(20) psi to 1e-12: True;  norm = 1 to 1e-13: True
Euler 1 - iH dt, 400 steps: norm^2 = 1.7735062e+05   closed form sum |c_n|^2 (1 + E_n^2 dt^2)^400 = 1.7735062e+05
```

The reused propagator reproduces the one-shot result. The Euler state has a "total probability" of about 177,000, and the closed form predicts it exactly: each energy component was multiplied by its growth factor 400 times. A step that looks harmless (`EΔt ≈ 0.19` for the fastest component) destroys the solution, because the error is a systematic growth.

#### Exercises

**Exercise 7.15.** In Example 7.17, which energy component grows fastest under the Euler step, and by what factor in amplitude after 400 steps? How much of the final squared norm does it account for?

<details><summary>Answer</summary>

The component with the largest `|E_n|`, here the lowest level `E_1 = −3.7781` (not the highest, `E_6 = 3.3366`). Its factor is `(1 + (3.7781 × 0.05)²)^{200} = 1110.5`. Its initial weight is `|⟨1|e_1⟩|² = 0.143624`, so it contributes `0.1436 × 1110.5² ≈ 1.771 × 10⁵`, practically all of the `1.7735 × 10⁵`.

</details>

**Exercise 7.16.** The Crank–Nicolson step is `(1 + iHΔt/2ħ)⁻¹(1 − iHΔt/2ħ)`. Show that it is unitary for Hermitian `H`, and find the phase it gives to an energy component. Run it for 400 steps of `Δt = 0.05` from `e_1` and compare with `U(20)e_1`.

<details><summary>Answer</summary>

In the energy basis the step multiplies component `n` by `(1 − ix)/(1 + ix)` with `x = E_nΔt/2ħ`. Numerator and denominator are complex conjugates, so the modulus is exactly 1, and the phase is `−2 arctan x` instead of the exact `−2x`. The norm is conserved (the program confirms unitarity to `10⁻¹³`), but the phases lag by about `(E_nΔt/ħ)³/12` per step. After 400 steps the state differs from the exact one by `‖ψ_CN − ψ‖ = 0.0924`. The method is stable and conserves probability, but it is not exact: its error is a phase error.

</details>

## 7.4 The Driven Two-Level System

With two states the spectral theorem can be carried out by hand. [§7.4.1](#741-rabi-oscillations) drives a transition with an oscillating field and derives Rabi's formula. [§7.4.2](#742-avoided-crossings) couples two levels with a static term and finds that they refuse to cross. [§7.4.3](#743-eigenvectors-have-no-phase) deals with a fact the first two lean on: an eigenvector is defined only up to a phase.

### 7.4.1 Rabi Oscillations

An atom with a ground state `|g⟩` and an excited state `|e⟩`, separated by `ħω₀`, is driven by a field oscillating at `ω`, which couples the states through the atom's dipole moment. How does the population move from `|g⟩` to `|e⟩`?

#### The Rotating Frame and the Rotating-Wave Approximation

In the basis `(|g⟩, |e⟩)`, with the energy of `|g⟩` set to zero, the Hamiltonian is

    H(t) = ħω₀ |e⟩⟨e| + ħΩ cos(ωt) (|g⟩⟨e| + |e⟩⟨g|).

The coupling `ħΩ` is the dipole moment times the field amplitude, and `Ω` is the **Rabi frequency**. The **detuning** is `Δ = ω − ω₀`. Because `H` depends on time, two steps are needed before the propagator of [§7.3](#73-time-evolution-and-unitary-operators) applies. The first is a **rotating frame**: write the state as `|ψ⟩ = c_g|g⟩ + c_e e^{−iωt}|e⟩`, taking out of the excited amplitude a phase that turns at the drive frequency. Substituting into the Schrödinger equation and using `cos ωt = (e^{iωt} + e^{−iωt})/2` gives

    i dc_g/dt = (Ω/2)(1 + e^{−2iωt}) c_e,
    i dc_e/dt = −Δ c_e + (Ω/2)(1 + e^{2iωt}) c_g.

A wheel spinning at 50 turns per second looks still under a lamp flashing 50 times per second. In the rotating frame, the part of the drive that turns with the atom looks still too, leaving a constant coupling `Ω/2` and an offset `−Δ`, the mismatch between strobe and wheel.

The second step is the **rotating-wave approximation** (RWA). The terms `e^{±2iωt}` come from the part of the field that turns the other way; in the rotating frame they spin at `2ω`, far faster than anything else when `Ω, |Δ| ≪ ω`, and average to almost nothing. A hand pushing against a swing helps for one instant, hinders the next, and on average does nothing. Dropping these terms, and adding the constant `ħΔ/2` to both diagonal entries (a shift of the zero of energy, which only multiplies the state by a global phase), leaves a time-independent Hamiltonian:

    H = (ħ/2)(Ω σ_x + Δ σ_z) = (ħ/2) [[Δ, Ω], [Ω, −Δ]],

in the basis `(|g⟩, |e⟩)` with `σ_z|g⟩ = |g⟩`. This is `qm.rabi_hamiltonian(rabi, detuning)`. Its eigenvalues are `±ħW/2`, with the **generalized Rabi frequency** `W = √(Ω² + Δ²)`.

**Example 7.18** (The rotating-wave approximation against the full drive). The program prints the Hamiltonian for `Ω = 1`, `Δ = 0.5`, then integrates the equations above for a resonant drive with the `e^{±2iωt}` terms kept, using SciPy's adaptive Runge–Kutta `solve_ivp` (tolerance `10⁻¹¹`), and compares with the RWA result `sin²(Ωt/2)`:

```text
--- Example 7.18: The rotating-wave approximation against the full drive
rabi_hamiltonian(1.0, 0.5) = (1/2)[[0.5, 1], [1, -0.5]];  eigenvalues -0.559017, +0.559017  (+-W/2, W = sqrt(1.25))
resonant drive, Omega = 1, without the RWA (ODE solver) against Rabi's formula, 0 <= t <= 2 pi:
  omega/Omega   max |P_full - P_RWA|   1 - P_full(pi)   (Omega/(4 omega))^2
           10                 0.0258         6.29e-04              6.25e-04
           20                 0.0127         1.56e-04              1.56e-04
           40                 0.0060         3.91e-05              3.91e-05
```

The neglected terms cause fast wiggles of amplitude close to `Ω/(4ω)`, and spoil the inversion at `t = π` by `(Ω/4ω)²`, which is what a detuning of `Ω²/(4ω)` would do: the counter-rotating terms shift the resonance, the Bloch–Siegert shift (Bloch and Siegert 1940). For an optical transition `ω/Ω` is `10⁵` or more, and the RWA is excellent. It fails only for drives as strong as the transition frequency.

#### Rabi's Formula

The rotating-frame Hamiltonian has the form `(ħW/2) n̂·σ` with the unit vector `n̂ = (Ω, 0, Δ)/W` and `n̂·σ = n_xσ_x + n_yσ_y + n_zσ_z`. Squaring the matrix directly,

    (n̂·σ)² = (1/W²) [[Δ, Ω], [Ω, −Δ]]² = ((Δ² + Ω²)/W²) · 1 = 1,

so `n̂·σ` is one of the operators with `B² = 1` of [§7.2.2](#722-the-spectral-theorem-and-functions-of-operators). With `θ = −Wt/2` the identity `e^{iθB} = cos θ + i sin θ B` gives the propagator in closed form:

    U(t) = e^{−iHt/ħ} = cos(Wt/2) · 1 − i sin(Wt/2) n̂·σ.

Starting in `|g⟩`, the excited amplitude is the lower-left matrix element, `⟨e|U|g⟩ = −i sin(Wt/2) (n̂·σ)_eg = −i(Ω/W) sin(Wt/2)`. Its square is **Rabi's formula** (Rabi 1937):

    P_e(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2).

`qm.rabi_probability(t, rabi, detuning)` evaluates it. On resonance the population oscillates completely, as `sin²(Ωt/2)`: a **π pulse**, `t = π/Ω`, inverts it, and a **π/2 pulse** makes an equal superposition (Exercise 7.19). Off resonance the oscillation is faster, at `W`, and incomplete, with maximum `P_max = Ω²/(Ω² + Δ²)`.

Two identical pendulums joined by a weak spring are the classical model: the motion passes completely to the second pendulum and back. Make one a little longer and the exchange becomes faster and incomplete. In the slowly varying limit the equations are the same:

| Coupled pendulums | Driven two-level atom |
|---|---|
| swing amplitude of pendulum 1, 2 | amplitude `c_g`, `c_e` |
| spring coupling | Rabi frequency `Ω` |
| difference of natural frequencies | detuning `Δ` |
| complete energy exchange for equal pendulums | π pulse on resonance |
| faster, partial exchange when detuned | `P_max = Ω²/(Ω² + Δ²)` at frequency `W` |

The pendulums trade energy. The atom trades probability: a measurement finds it in `|g⟩` or `|e⟩`, never halfway, and `P_e(t)` is the fraction of identically prepared atoms found excited.

**Example 7.19** (Rabi's formula against numerical evolution). With `Ω = 1` and `Δ = 0.5`, the program evolves `|g⟩` with the core's `evolve` at 401 times in `[0, 20]` and compares with `rabi_probability`. It also checks the closed-form `U(t)` against `unitary_propagator`:

```text
--- Example 7.19: Rabi's formula against numerical evolution
Omega = 1, Delta = 0.5: W = sqrt(Omega^2+Delta^2) = 1.118034, P_max = Omega^2/W^2 = 0.8000 at t = pi/W = 2.809926
numerical evolution = Rabi formula on 401 times to 1e-12: True
evolved P at t = pi/W: 0.80000000
on resonance, a pi pulse (Omega t = pi): P = 1.00000000
```

Detuned by half the Rabi frequency, the drive transfers at most 80% of the population and cycles at `1.118Ω`. The match at all 401 times tests `rabi_hamiltonian` and `evolve` together: a wrong sign or factor of 2 would change the frequency or the amplitude.

#### The Chevron and Power Broadening

`P_e` against time and detuning forms a **chevron**, which the notebook draws: stripes of full inversion at `Ωt = π, 3π, …` on resonance, bending toward shorter times and fading away from it. The maximum

    P_max(Δ) = Ω²/(Ω² + Δ²) = 1/(1 + (Δ/Ω)²)

is a **Lorentzian** in the detuning with full width at half maximum `2Ω`. This is **power broadening**: a stronger drive excites a wider range of frequencies, so precise spectroscopy drives weakly, with longer pulses. Averaged over many cycles, `sin²` gives `1/2`, so the mean population is `P_max/2`.

**Example 7.20** (The chevron: P_max is a Lorentzian of width 2 Omega). The program samples `rabi_probability` over 20 periods for five detunings, and finds the half-maximum detuning for three drive strengths with a root finder:

```text
--- Example 7.20: The chevron: P_max is a Lorentzian of width 2 Omega
  Delta/Omega   P_max   1/(1 + (Delta/Omega)^2)   time average over 20 periods
          0.0   1.0000                    1.0000   0.5000
          0.5   0.8000                    0.8000   0.4000
          1.0   0.5000                    0.5000   0.2500
          2.0   0.2000                    0.2000   0.1000
          3.0   0.1000                    0.1000   0.0500
  Omega   detuning where P_max = 1/2 (root finder)   FWHM
    0.5                                   0.500000   1.000000
    1.0                                   1.000000   2.000000
    2.0                                   2.000000   4.000000
```

The width doubles with the drive. Real atoms add spontaneous emission, which damps the oscillations and gives the line a width even for a weak drive; open two-level systems belong to a second course.

#### Exercises

**Exercise 7.17.** For `Δ = Ω = 1`, find the largest excited-state probability and the first time it is reached.

<details><summary>Answer</summary>

`P_max = Ω²/(Ω² + Δ²) = 0.5`, first reached when `Wt/2 = π/2`, at `t = π/W = π/√2 = 2.221441`. A grid search of `rabi_probability` finds the same.

</details>

**Exercise 7.18.** A resonant drive has `Ω/2π = 1 MHz`. How long is a π pulse? Check by evolving in SI units with `hbar = qm.HBAR`.

<details><summary>Answer</summary>

`t = π/Ω = π/(2π × 10⁶ s⁻¹) = 0.500 μs`. `rabi_hamiltonian(Ω, 0, hbar=qm.HBAR)` gives `H` in joules, and `evolve` with the same `hbar` gives `P = 1` to `10⁻¹²`: `Ωt` is a pure number.

</details>

**Exercise 7.19.** Show that a resonant π/2 pulse turns `|g⟩` into `(|g⟩ − i|e⟩)/√2`.

<details><summary>Answer</summary>

On resonance `n̂·σ = σ_x` and `U = cos(Ωt/2) − i sin(Ωt/2)σ_x`. At `Ωt = π/2`, `U = (1 − iσ_x)/√2`, and `U|g⟩ = (|g⟩ − i|e⟩)/√2`. Both populations are `1/2`, with the relative phase `−i`. Atomic clocks use two such pulses separated by a waiting time (Ramsey's method).

</details>

**Exercise 7.20.** What does a resonant 2π pulse do to `|g⟩`? Is the system "back where it started"?

<details><summary>Answer</summary>

At `Ωt = 2π`, `U = cos π · 1 = −1`, so `|g⟩ → −|g⟩`. The probabilities are back, but the state has changed sign. Alone the sign is a global phase; if only part of a superposition is driven, it becomes a relative phase and can be measured. [§8.4.3](08-spin.md#843-the-4π-story-and-laboratory-frequencies) meets the same sign when a spin is rotated by 360°.

</details>

### 7.4.2 Avoided Crossings

Two states whose energies depend on a parameter, coupled by a constant matrix element, show one of the most widespread effects in quantum physics, from molecules to qubits.

#### Level Repulsion

Take the Hamiltonian

    H(ε) = [[ε/2, V], [V, −ε/2]]

with a real parameter `ε` (an applied field, a distance between atoms) and a coupling `V`. Without coupling, the energies `±ε/2` of the **diabatic** states `|1⟩`, `|2⟩` cross at `ε = 0`. With it, the trace (zero) and the determinant (`−ε²/4 − V²`) give

    E_± = ±√(ε²/4 + V²),     E_+ − E_− = √(ε² + 4V²).

The gap has its minimum `2|V|` at `ε = 0` and approaches `|ε|` far away. The eigenvalues trace a hyperbola whose asymptotes are the crossing lines. This is **level repulsion**, and the near-miss is an **avoided crossing**. `qm.two_level_energies(e1, e2, coupling)` gives the eigenvalues of the general matrix `[[E₁, V], [V*, E₂]]`, `(E₁ + E₂)/2 ∓ √(((E₁ − E₂)/2)² + |V|²)`.

The Rabi Hamiltonian is the same matrix with `ε = ħΔ` and `V = ħΩ/2`. Resonance is the avoided crossing of the rotating-frame levels, and `Ω` is the minimum gap over `ħ`: the population beats between the diabatic states at the Bohr frequency of the two eigenstates ([§7.3.2](#732-dynamics-in-the-energy-basis)). Classically, the normal-mode frequencies of two coupled pendulums repel in the same way when one length is varied.

**Example 7.21** (An avoided crossing, V = 0.3). The program evaluates `two_level_energies(ε/2, −ε/2, 0.3)` at 4001 values of `ε` in `[−2, 2]` and checks it against `np.linalg.eigvalsh` of the matrix:

```text
--- Example 7.21: An avoided crossing, V = 0.3
avoided crossing, V = 0.3: minimum gap 0.600000 at eps = +0.0000; gap at eps = +-2: 2.088061, 2.088061
closed form E+ - E- = eigvalsh gap on all 4001 points to 1e-12: True
gap / |eps| at eps = 2: 1.044031
```

The minimum gap is `2|V| = 0.6`. At `ε = ±2` the gap `√(4 + 4 × 0.09) = 2.088061` is within 5% of `|ε|`: the coupling matters only within a few `|V|` of the crossing.

#### The Eigenstates Change Character

The eigenvectors tell a more dramatic story than the eigenvalues. Define a **mixing angle** `θ` by `tan θ = 2V/ε`, with `0 < θ < π`. The eigenvectors (Exercise 7.21 uses them) are

    |−⟩ = −sin(θ/2)|1⟩ + cos(θ/2)|2⟩,    |+⟩ = cos(θ/2)|1⟩ + sin(θ/2)|2⟩,

so the weight of the lower eigenstate on `|2⟩` is `cos²(θ/2) = (1 + ε/√(ε² + 4V²))/2`. Far to the left (`ε ≪ −|V|`, `θ → π`) the lower state is almost pure `|1⟩`. Far to the right (`θ → 0`) it is almost pure `|2⟩`. At the crossing it is an equal mixture. The lower eigenstate changes its identity across the avoided crossing while its energy stays smooth. These smoothly changing eigenstates are the **adiabatic** states.

**Example 7.22** (The lower eigenstate changes character). The program diagonalizes `H(ε)` with `eigenstates` at five values of `ε`:

```text
--- Example 7.22: The lower eigenstate changes character
   eps     weight on |2>  (eigh)   (1 + eps/sqrt(eps^2 + 4V^2))/2   mixing angle theta (deg)
   -2.0                 0.021087                          0.021087                     163.30
   -0.6                 0.146447                          0.146447                     135.00
   +0.0                 0.500000                          0.500000                      90.00
   +0.6                 0.853553                          0.853553                      45.00
   +2.0                 0.978913                          0.978913                      16.70
```

The character changes over a window of a few `|V|`. Swept slowly through it, the system follows the adiabatic state from `|1⟩` to `|2⟩`; swept fast, it stays diabatic and jumps the gap, with the Landau–Zener probability of a second course. The notebook colours the lower curve by this weight.

#### The Non-Crossing Rule

A real symmetric `[[a, b], [b, d]]` is degenerate only if `a = d` and `b = 0`: two conditions, which one parameter meets only by luck. For a complex Hermitian matrix, `b = 0` is two real conditions, three in all. This is the **non-crossing rule** of von Neumann and Wigner (1929): levels of the same symmetry do not cross when one parameter is varied. States that differ in a conserved quantity (parity, angular momentum) have `b = 0` identically, and their levels cross freely.

**Example 7.23** (Crossings need a symmetry: the non-crossing rule). The program builds `H(λ) = A + λB` from two uncoupled `2 × 2` blocks of random real symmetric matrices (seed 3), a stand-in for two symmetry classes, and finds where levels of different blocks cross. It then couples the blocks by `c·C`. Near a crossing only the two crossing states `|a⟩`, `|b⟩` matter, forming an `H(ε)` with `V = c⟨a|C|b⟩`, so the minimum gap should be `2c|⟨a|C|b⟩|`:

```text
--- Example 7.23: Crossings need a symmetry: the non-crossing rule
two uncoupled 2x2 blocks, H(lambda) = A + lambda B, lambda in [-3, 3]: 2 true crossings
  lambda = -1.1793255: gap < 1e-12: True
    coupled, c = 0.01: minimum gap 0.003682   2c|<a|C|b>| = 0.003683
    coupled, c = 0.04: minimum gap 0.014726   2c|<a|C|b>| = 0.014730
  lambda = +0.8778056: gap < 1e-12: True
    coupled, c = 0.01: minimum gap 0.020280   2c|<a|C|b>| = 0.020280
    coupled, c = 0.04: minimum gap 0.081117   2c|<a|C|b>| = 0.081120
```

With the symmetry the levels cross exactly; any coupling opens a gap, given to 0.1% by the two-level formula. Reducing a problem near a degeneracy to a `2 × 2` matrix is the degenerate perturbation theory of [§11.3](11-approximation-methods.md#113-degenerate-perturbation-theory).

#### Exercises

**Exercise 7.21.** For `H(ε)` at `ε = 2V`, what is the weight of the lower eigenstate on the diabatic state `|2⟩`?

<details><summary>Answer</summary>

`(1 + ε/√(ε² + 4V²))/2 = (1 + 2V/√(8V²))/2 = (1 + 1/√2)/2 = 0.853553`, independent of `V`. The mixing angle is 45°.

</details>

**Exercise 7.22.** Put a complex coupling `V = 0.3i` into Example 7.21. What changes?

<details><summary>Answer</summary>

The matrix must be `[[ε/2, V], [V*, −ε/2]]` to be Hermitian. The eigenvalues depend only on `|V|`, so the gap is unchanged, with minimum 0.6; the eigenvectors acquire a relative phase `±i`.

</details>

**Exercise 7.23.** Show that far from the crossing the gap exceeds `|ε|` by about `2V²/|ε|`, and check at `ε = 10`, `V = 0.3`.

<details><summary>Answer</summary>

`√(ε² + 4V²) = |ε|√(1 + 4V²/ε²) ≈ |ε|(1 + 2V²/ε²) = |ε| + 2V²/|ε|`. At `ε = 10` the exact excess is `0.017984` against the estimate `0.018`. Each level is pushed away from the other by `V²/|ε|`, the second-order perturbation shift of [§11.1.2](11-approximation-methods.md#1112-second-order-and-the-recursion).

</details>

### 7.4.3 Eigenvectors Have No Phase

Library eigenvectors carry an arbitrary phase, and code that forgets it fails in confusing ways.

#### Eigenvectors Are Rays

If `H|v⟩ = E|v⟩`, then also `H(e^{iφ}|v⟩) = E(e^{iφ}|v⟩)` for any real `φ`. The eigenvalue equation fixes a ray, not a vector, as the Born rule did in [§7.1.1](#711-states-as-vectors). A solver returns one member of the ray by a convention of its own, which can differ between `eig` and `eigh`, LAPACK builds or library versions, and a test on raw eigenvectors can fail after an upgrade for no physical reason. Compare phase-independent quantities instead: overlaps `|⟨u|v⟩|`, projectors `|v⟩⟨v|` and expectation values. The axis of a spinning wheel is well defined, but nothing says which spoke points up.

**Example 7.24** (Eigenvectors are rays: an arbitrary phase changes nothing physical). The program multiplies the eigenvectors of the test matrix by the phases `e^{ik/2}`, `k = 0, …, 5`, and compares `eigh` with `numpy.linalg.eig` through gauge-invariant quantities:

```text
--- Example 7.24: Eigenvectors are rays: an arbitrary phase changes nothing physical
columns multiplied by e^(i k/2), k = 0..5: still eigenvectors (max |Hv - Ev| < 1e-13: True)
  but max |v_rot - v| = 1.069844  (= |1 - e^(2.5i)| times the largest entry of column 6)
scipy eigh vs numpy eig: |<v_eigh|v_eig>| = 1 for every column to 1e-12: True
projectors |v><v| agree to 1e-12 (gauge invariant): True
```

The phased vectors are good eigenvectors, yet differ from the originals by more than 1 in some entries. Both solvers return the same rays and projectors. On the platform used for this book their raw columns differ, so a direct comparison would fail. On another platform they might agree, which is no better: an accident of convention.

#### Fixing the Gauge

To plot eigenfunctions with consistent signs or compare columns directly, one fixes the **gauge**: a rule picking one member of each ray. `fix_eigenvector_gauge` multiplies each column by the phase that makes its largest component real and positive:

```python
v = np.array(vectors, dtype=complex)
mag = np.abs(v)
scale = np.maximum(mag.max(axis=0), np.finfo(float).tiny)
idx = np.argmax(mag / scale - 1e-9 * np.arange(v.shape[0])[:, None], axis=0)
pivots = v[idx, np.arange(v.shape[1])]
return v * (np.abs(pivots) / pivots)
```

The factor `|p|/p` turns the pivot `p` onto the positive real axis. The term `−10⁻⁹ × index` breaks ties in favour of the first component, on magnitudes scaled by the column's largest, so the norm does not matter. The largest component is used because the first may be zero (Exercise 7.25).

**Example 7.25** (Fixing the gauge). After gauge fixing, the `eigh` vectors, the `eig` vectors and the phased copies of Example 7.24 all agree:

```text
--- Example 7.25: Fixing the gauge
after fix_eigenvector_gauge: eigh = eig to 1e-12: True;  eigh = phased copy to 1e-12: True
largest component of each column: 0.5832 0.6541 0.5245 0.5642 0.5913 0.5637  (all real: True)
sigma_x (tie broken toward the first component): (0.7071, -0.7071), (0.7071, +0.7071); eigh = eig: True
```

For `σ_x` both components have magnitude `1/√2`, and the tie rule makes the first positive. The weakness of any gauge rule: when two components are nearly equal in size, a tiny change in the matrix can switch the pivot and with it the phase of the whole column. Gauge-invariant comparisons have none.

#### Degenerate Eigenvalues

If `|u⟩` and `|w⟩` share the eigenvalue `E`, so does every combination, and a solver may return any orthonormal pair in the eigenspace. Only the eigenspace is defined, with its projector `P = |u⟩⟨u| + |w⟩⟨w|`, the same for every orthonormal basis. For a round table any two perpendicular diameters are principal axes of inertia; only their plane is determined.

**Example 7.26** (A degenerate eigenvalue: only the projector is defined). The program builds `H = Q diag(1, 1, 2, 3, 4, 5) Q†` with a random unitary `Q`, takes the two `eigh` eigenvectors of `E = 1`, and replaces them by a rotated and phased pair:

```text
--- Example 7.26: A degenerate eigenvalue: only the projector is defined
eigenvalues: 1.000000 1.000000 2.000000 3.000000 4.000000 5.000000
a rotated basis of the E = 1 eigenspace: still eigenvectors (max |Hv - v| < 1e-13: True)
  gauge-fixed columns differ from eigh's by more than 0.1: True
  projector onto the eigenspace agrees to 1e-13: True;  its trace = 2.000000
```

The rotated pair are valid eigenvectors, and no phase convention can make it agree with the original: a rotation mixes the magnitudes. The projector agrees, with trace 2, the degeneracy. In a degenerate problem, compare projectors.

#### Exercises

**Exercise 7.24.** For a regression test of a function that returns the eigenvectors of a Hamiltonian, list three comparisons that are safe across library versions and one that is not.

<details><summary>Answer</summary>

Safe: `|⟨u_n|v_n⟩| = 1` for non-degenerate levels; the projectors `|v_n⟩⟨v_n|`; expectation values `⟨v_n|A|v_n⟩`; gauge-fixed columns, if no two components are nearly equal in size. Not safe: raw columns. For a degenerate level only the eigenspace projector is safe.

</details>

**Exercise 7.25.** Gauge-fix `(0, 0.6, 0.8i)`. Why would a rule "make the first component real and positive" fail here?

<details><summary>Answer</summary>

The largest component is `0.8i`, and multiplying by `|0.8i|/(0.8i) = −i` gives `(0, −0.6i, 0.8)`. The first component is zero: it has no phase to fix, and `|p|/p` would be `0/0`.

</details>

**Exercise 7.26.** Use Example 7.22 to explain why eigenvectors are hard to compute when two eigenvalues are nearly degenerate, even though the eigenvalues are easy.

<details><summary>Answer</summary>

Near an avoided crossing the lower eigenvector turns from `|1⟩` to `|2⟩` while `ε` changes by a few `|V|`. When the gap `2|V|` is tiny, a perturbation of size `δ` turns the eigenvectors by an angle of order `δ/|V|` but moves the eigenvalues by only about `δ`. As `V → 0` the turn becomes a jump: at an exact degeneracy only the eigenspace is defined.

</details>

## Further reading

- P. A. M. Dirac, *A new notation for quantum mechanics*, Proceedings of the Cambridge Philosophical Society, 1939.
- P. A. M. Dirac, *The Principles of Quantum Mechanics*, 4th ed., Oxford University Press, 1958.
- I. I. Rabi, *Space quantization in a gyrating magnetic field*, Physical Review, 1937.
- F. Bloch and A. Siegert, *Magnetic resonance for nonrotating fields*, Physical Review, 1940.
- J. von Neumann and E. P. Wigner, *Über das Verhalten von Eigenwerten bei adiabatischen Prozessen*, Physikalische Zeitschrift, 1929.
- L. Allen and J. H. Eberly, *Optical Resonance and Two-Level Atoms*, Wiley, 1975.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 1, Wiley, 1977.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
