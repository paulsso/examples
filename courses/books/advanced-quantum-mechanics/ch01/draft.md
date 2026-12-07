# Chapter 1 — Density Operators and the Structure of Quantum Theory

A first course describes a quantum system by a state vector `|ψ⟩`. That description is complete for a single, carefully prepared particle, but it does not reach far enough. A beam of silver atoms from an oven, one electron of a pair whose partner has flown away, a qubit in a noisy laboratory, a spin in a sample at room temperature: none of these is described by any state vector. Each is described by a *density operator* `ρ`, an object that holds both the quantum uncertainty that is built into `|ψ⟩` and the ordinary, classical uncertainty about which `|ψ⟩` was prepared. Density operators are the language of statistical mechanics, of open systems and decoherence (Chapter 10), and of quantum information (Chapter 11). This chapter sets them up properly and uses them to look at the structure of quantum theory from a little further back than a first course does.

Four questions organize the chapter. What is a quantum state, once we allow for ignorance? Sub chapter 1.1 answers that it is a positive operator of unit trace, and it measures how mixed the state is by its purity and its von Neumann entropy. For a qubit, the states fill a ball. How much does `ρ` remember about how it was made? Sub chapter 1.2 shows that the answer is surprisingly little: many different ensembles give the same `ρ`, and no experiment can tell them apart. What is the state of a part of a larger system? Sub chapter 1.3 introduces the partial trace, the Schmidt decomposition and purification, and finds that mixedness and entanglement are two faces of one thing. What, finally, is a measurement? Sub chapter 1.4 explains why probabilities have the form `Tr(ρA)` (Gleason's theorem), generalizes projective measurements to positive-operator-valued measures (POVMs), and shows that every POVM is an ordinary projective measurement on a larger space (Naimark's theorem).

After the chapter you will be able to build a density operator from an ensemble or from a larger pure state, test whether a matrix is a state, compute its purity, entropy and Bloch vector, find the Schmidt form and entanglement entropy of a bipartite pure state, purify a mixed state, test a two-qubit mixed state for entanglement with the partial transpose, and design and analyse a POVM, including the information it extracts. Every one of these computations runs through functions of the course module `aqm.py`. The chapter's program `book/examples/ch01.py` reproduces every number below, and the notebook `notebooks/ch01-density-operators.ipynb` draws the pictures that this text describes in words.

The prerequisites are the quantum mechanics book's treatment of Dirac notation (the quantum mechanics book, §7.1 and §7.2), the Bloch sphere (the quantum mechanics book, §8.3), and entanglement, where the Schmidt decomposition and the reduced density matrix first appeared (the quantum mechanics book, §12.3). That book met the density matrix as a tool. Here it becomes the central object. All quantities in this chapter are dimensionless: states are complex vectors, density operators complex matrices, and entropies are in nats (natural logarithms) unless bits are stated.

## 1.1 States as Operators

A state vector carries information that no experiment can see, the global phase, and it cannot carry information that every real experiment has, the experimenter's ignorance. Replacing the vector by an operator fixes both defects at once. This sub chapter defines the density operator, characterizes it by three properties, introduces two numbers that measure how mixed a state is, and draws the complete state space of a qubit.

### 1.1.1 From State Vectors to Density Operators

The construction starts with a single pure state and then admits classical uncertainty about which pure state is present.

#### The Global Phase and the Projector

Two state vectors that differ by a phase, `|ψ⟩` and `e^{iα}|ψ⟩`, describe the same physics. Every prediction is a squared modulus `|⟨φ|ψ⟩|²` or an expectation value `⟨ψ|A|ψ⟩`, and in each of these the phase appears once as `e^{iα}` and once as `e^{−iα}`. The quantum mechanics book, §7.1.1, said that a state is a *ray*, the set of all vectors `c|ψ⟩` with `c ≠ 0`, rather than a vector. A ray is an awkward object to compute with. The projector

    ρ = |ψ⟩⟨ψ|,    ⟨ψ|ψ⟩ = 1,

is a far more convenient representative. Replace `|ψ⟩` by `e^{iα}|ψ⟩` and the bra becomes `e^{−iα}⟨ψ|`, so the phases cancel in `ρ`. The projector is in one-to-one correspondence with the ray: it projects onto the line that the ray spans.

The projector also gives every prediction. The expectation value of an observable `A` can be rewritten with the trace, the sum of the diagonal elements in any orthonormal basis `{|n⟩}`:

    ⟨ψ|A|ψ⟩ = Σ_n ⟨ψ|A|n⟩⟨n|ψ⟩ = Σ_n ⟨n|ψ⟩⟨ψ|A|n⟩ = Tr(ρA).

The middle step inserts the completeness relation `Σ_n |n⟩⟨n| = I` and then reorders two numbers. In particular, the probability of finding the system in a state `|φ⟩` is `|⟨φ|ψ⟩|² = Tr(ρ P_φ)` with `P_φ = |φ⟩⟨φ|`. Nothing is lost by the change of representation, and something useless, the phase, is gone.

The course module builds the projector in `pure_density_matrix`, which normalizes its argument first:

```python
def pure_density_matrix(psi):
    """ρ = |ψ⟩⟨ψ| for a state vector ψ (normalized here). Dimensionless."""
    psi = np.asarray(psi, dtype=complex)
    psi = psi / np.linalg.norm(psi)
    return np.outer(psi, psi.conj())
```

`np.outer(psi, psi.conj())` is the matrix with entries `ψ_i ψ_j*`, which is `|ψ⟩⟨ψ|` written in components.

**Example 1.1** (A global phase drops out of the projector). Take the qubit state `|ψ⟩ = (|0⟩ + (1 + i)|1⟩)/√3`. Its norm is `(1 + |1 + i|²)/3 = (1 + 2)/3 = 1`. By hand, `ρ_00 = 1/3`, `ρ_11 = |1 + i|²/3 = 2/3` and `ρ_01 = ψ_0 ψ_1* = (1 − i)/3`. The expectation values of the Pauli matrices follow from the components: `⟨σ_x⟩ = 2 Re(ψ_0* ψ_1) = 2/3`, `⟨σ_y⟩ = 2 Im(ψ_0* ψ_1) = 2/3` and `⟨σ_z⟩ = |ψ_0|² − |ψ_1|² = −1/3`. The program builds `ρ`, multiplies `ψ` by `e^{0.7i}` and builds it again, and computes each expectation value both from the vector and as `Tr(ρσ)` with the module's `expectation`, which accepts either a vector or a matrix:

@@OUT 1.1@@

The two projectors agree to rounding, and the two routes to each expectation value agree exactly. The Bloch vector `(2/3, 2/3, −1/3)` has length 1, as it must for a pure state; §1.1.3 returns to this.

#### Ensembles and the Trace Rule

Now admit ignorance. Suppose a source prepares `|ψ_1⟩` with probability `p_1`, `|ψ_2⟩` with probability `p_2`, and so on. The states `|ψ_k⟩` need not be orthogonal, and there may be more of them than the dimension of the space. Such a list of states with probabilities is an *ensemble*. The source might be an oven that emits atoms with randomly oriented spins, or a colleague who flips a coin before choosing what to prepare and does not tell you the result. On each run the system is in one definite pure state, but you do not know which.

The expectation value of `A` over many runs is the probability-weighted average of the quantum expectation values,

    ⟨A⟩ = Σ_k p_k ⟨ψ_k|A|ψ_k⟩ = Σ_k p_k Tr(|ψ_k⟩⟨ψ_k| A) = Tr(ρA),

with the **density operator**

    ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|.

The second step used the result of the previous topic for each member, and the third used the linearity of the trace. The formula is worth reading as a statement about what we need to know. To predict every expectation value of every observable, we do not need the list of states and probabilities. We need only one matrix, `ρ`, the weighted sum of the projectors. A state with one term in its ensemble, `ρ = |ψ⟩⟨ψ|`, is called *pure*; any other is *mixed*.

The parameters of this book suggest an analogy that is worth keeping in mind for the whole chapter. A pure state is a single card that you hold face up. A mixed state is a deck of cards, shuffled, with a known number of copies of each card in it: the next card drawn is uncertain for a reason that has nothing to do with quantum mechanics. Two layers of chance are at work in a mixed state. One is the draw from the deck (classical), the other is the quantum measurement on the card that was drawn. The density operator merges both into a single object. As §1.2 shows, the merging is so thorough that the composition of the deck cannot be recovered from `ρ`.

The module computes the ensemble sum directly:

```python
def ensemble_density_matrix(probabilities, states):
    """ρ = Σ_k p_k |ψ_k⟩⟨ψ_k| for an ensemble of (normalized) state vectors."""
    return sum(p * pure_density_matrix(s) for p, s in zip(probabilities, states))
```

**Example 1.2** (An ensemble average two ways). A source emits `|0⟩` with probability 0.5, `|+⟩ = (|0⟩ + |1⟩)/√2` with probability 0.3, and `|+i⟩ = (|0⟩ + i|1⟩)/√2` with probability 0.2. The three states point along `+z`, `+x` and `+y` on the Bloch sphere, so each Pauli matrix has expectation 1 in exactly one of them and 0 in the other two. The ensemble averages are therefore `⟨σ_x⟩ = 0.3`, `⟨σ_y⟩ = 0.2` and `⟨σ_z⟩ = 0.5`. The program computes them both ways:

@@OUT 1.2@@

The matrix can be checked by hand. The diagonal is `ρ_00 = 0.5·1 + 0.3·½ + 0.2·½ = 0.75`. The off-diagonal element collects `0.3·½` from `|+⟩` and `0.2·(−i/2)` from `|+i⟩`, which gives `0.15 − 0.1i`. Three states and three probabilities, five independent real numbers in all, have been compressed into the three real numbers that a 2 × 2 Hermitian matrix of unit trace holds. This loss of information is the subject of §1.2.

#### The Three Defining Properties

Every density operator built from an ensemble has three properties:

    ρ† = ρ,     ρ ≥ 0,     Tr ρ = 1.

*Hermiticity* holds because each projector is Hermitian and the weights are real. *Positivity*, written `ρ ≥ 0`, means `⟨φ|ρ|φ⟩ ≥ 0` for every vector `|φ⟩`; it holds because `⟨φ|ρ|φ⟩ = Σ_k p_k |⟨φ|ψ_k⟩|²` is a sum of non-negative terms. For a Hermitian matrix this is the same as having no negative eigenvalue. *Unit trace* holds because each projector has trace 1 and the weights sum to 1. Each property has a meaning. Hermiticity makes every `Tr(ρA)` with Hermitian `A` real. Positivity makes every probability `Tr(ρP)` non-negative. Unit trace makes the probabilities of a complete set of outcomes add up to 1.

The converse is the important direction: *every* operator with these three properties is a density operator of some ensemble. The proof takes one line. A Hermitian `ρ` has a spectral decomposition `ρ = Σ_i λ_i |i⟩⟨i|` (the quantum mechanics book, §7.2.2). Positivity gives `λ_i ≥ 0` and unit trace gives `Σ λ_i = 1`, so the eigenvalues are probabilities and the eigenvectors are states, and the spectral decomposition is itself an ensemble. The three properties therefore *define* the set of quantum states. This is the first answer to the chapter's first question: a quantum state is a positive operator of unit trace.

A density operator is pure if and only if `ρ² = ρ`. If `ρ = |ψ⟩⟨ψ|` then `ρ² = |ψ⟩⟨ψ|ψ⟩⟨ψ| = ρ`. Conversely, `ρ² = ρ` forces every eigenvalue to satisfy `λ² = λ`, so each is 0 or 1, and unit trace leaves exactly one eigenvalue equal to 1. The module's `is_density_matrix` tests the three properties numerically, with a tolerance for rounding:

```python
def is_density_matrix(rho, tol=1e-12):
    """True if ρ is Hermitian, has trace 1 and no eigenvalue below −tol."""
    rho = np.asarray(rho)
    hermitian = np.allclose(rho, dagger(rho), atol=tol)
    unit_trace = abs(np.trace(rho) - 1) <= tol
    positive = np.min(linalg.eigvalsh((rho + dagger(rho)) / 2)) >= -tol
    return bool(hermitian and unit_trace and positive)
```

**Example 1.3** (Which matrices are states?). Four candidates are tested: the matrix of Example 1.2; the Hermitian matrix `[[0.5, 0.6], [0.6, 0.5]]`, whose eigenvalues are `0.5 ± 0.6`; the matrix `[[0.5, 0.5], [−0.5, 0.5]]`, which is not Hermitian; and `diag(0.6, 0.5)`, whose trace is 1.1. The table prints the real part of the smallest eigenvalue. The last line tests `ρ² = ρ` for Examples 1.1 and 1.2:

@@OUT 1.3@@

Each failed candidate breaks exactly one property. The second matrix looks innocent, with positive entries and trace 1, but it would assign the probability `⟨−|ρ|−⟩ = 0.5 − 0.6 = −0.1` to the state `|−⟩ = (|0⟩ − |1⟩)/√2`. Positive entries do not make a positive operator. Example 1.2's state passes and is mixed: `(ρ² − ρ)_00 = 0.75² + |0.15 − 0.1i|² − 0.75 = −0.155`.

#### Exercises

**Exercise 1.1.** Derive `Σ_k p_k ⟨ψ_k|A|ψ_k⟩ = Tr(ρA)` by writing the trace in an orthonormal basis, without using the single-state result. Where do you use that the `p_k` are numbers and not operators?

<details><summary>Answer</summary>

`Tr(ρA) = Σ_n ⟨n|ρA|n⟩ = Σ_n Σ_k p_k ⟨n|ψ_k⟩⟨ψ_k|A|n⟩`. Each `p_k` and each matrix element is a complex number, so the factors can be reordered: `Σ_k p_k Σ_n ⟨ψ_k|A|n⟩⟨n|ψ_k⟩ = Σ_k p_k ⟨ψ_k|A|ψ_k⟩`, using completeness `Σ_n |n⟩⟨n| = I` in the last step. The reordering is where the scalar nature of `p_k` and of the matrix elements is used.

</details>

**Exercise 1.2.** Show directly from `ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|` that `ρ ≥ 0`, and explain why the eigenvalues of `ρ` lie in `[0, 1]`.

<details><summary>Answer</summary>

`⟨φ|ρ|φ⟩ = Σ_k p_k ⟨φ|ψ_k⟩⟨ψ_k|φ⟩ = Σ_k p_k |⟨φ|ψ_k⟩|² ≥ 0`. For a normalized eigenvector `|i⟩`, `λ_i = ⟨i|ρ|i⟩ ≥ 0`. The eigenvalues are non-negative and sum to `Tr ρ = 1`, so none can exceed 1.

</details>

**Exercise 1.3.** Is `ρ = [[0.7, 0.3i], [−0.3i, 0.3]]` a state? Find its eigenvalues and `Tr ρ²`. Is it pure?

<details><summary>Answer</summary>

It is Hermitian (`ρ_10 = ρ_01* = −0.3i`) and has trace 1. The eigenvalues of a 2 × 2 Hermitian matrix are `(Tr ρ ± √((ρ_00 − ρ_11)² + 4|ρ_01|²))/2 = (1 ± √(0.16 + 0.36))/2 = (1 ± 0.721110)/2`, that is `0.860555` and `0.139445`. Both are positive, so it is a state. `Tr ρ² = Σ |ρ_ij|² = 0.49 + 0.09 + 0.09 + 0.09 = 0.76 < 1`, so it is mixed. Its Bloch vector is `(0, −0.6, 0.4)` (Section 1.1.3), of length `√0.52 = 0.721110 < 1`.

</details>

### 1.1.2 Measuring Mixedness: Purity and Entropy

A pure state and the completely random state are the two extremes. Between them lies a continuum, and two numbers place a state on it. Both depend only on the eigenvalues of `ρ`, so both are unchanged by any change of basis, `ρ → UρU†`.

#### Purity

The **purity** is

    Tr ρ² = Σ_i λ_i² = Σ_ij |ρ_ij|².

The first form comes from the eigenvalues, the second from the matrix elements in any basis (write `Tr ρ² = Σ_ij ρ_ij ρ_ji` and use `ρ_ji = ρ_ij*`). Its range follows from the eigenvalues. Since `0 ≤ λ_i ≤ 1`, we have `λ_i² ≤ λ_i`, so `Tr ρ² ≤ Σ λ_i = 1`, with equality only when every eigenvalue is 0 or 1, that is, for a pure state. At the other end, the Cauchy–Schwarz inequality `(Σ λ_i)² ≤ d Σ λ_i²` gives `Tr ρ² ≥ 1/d` in dimension `d`, with equality when all eigenvalues are equal, `ρ = I/d`. This state is called **maximally mixed**: it gives every outcome of every measurement in every basis the same probability `1/d`. The purity is the probability that two systems drawn independently from the same source are found in the same eigenstate of `ρ`, which is why a sharply peaked distribution has a high purity and a flat one a low purity.

The module's `purity` is one line, `np.real(np.trace(rho @ rho))`.

**Example 1.4** (Purity from pure to maximally mixed). The program computes the purity of `I/d` for `d = 2, 3, 4`, and the purity of a random pure state and a random mixed state in `d = 4`, by all three formulas. The mixed state is `ρ = GG†/Tr(GG†)` with `G` a seeded random complex matrix, a standard way to produce a matrix that is automatically positive:

@@OUT 1.4@@

The three formulas agree, the maximally mixed states sit at the bottom of the range `[1/d, 1]`, and the random mixed state sits in between.

#### Von Neumann Entropy

The second measure is the **von Neumann entropy**

    S(ρ) = −Tr ρ ln ρ = −Σ_i λ_i ln λ_i,

with the convention `0 ln 0 = 0`. The logarithm of an operator is defined through its eigenvalues, so the trace form and the eigenvalue form are the same thing. `S(ρ)` is the Shannon entropy of the probability distribution formed by the eigenvalues; the computational-physics book, §9.1.1, develops Shannon entropy and its interpretation as the average number of yes-or-no questions needed to identify an outcome. With natural logarithms the unit is the nat; dividing by `ln 2` gives bits.

The entropy runs from 0 for a pure state, where one eigenvalue is 1 and the rest are 0, to `ln d` for `I/d`. The upper bound is Gibbs' inequality applied to the eigenvalue distribution and the uniform distribution (Exercise 1.4). In bits, a maximally mixed qubit carries exactly one bit of entropy: it is as uncertain as a fair coin.

Why the eigenvalues, and not, say, the diagonal of `ρ` in some basis? Because the eigenbasis is the one in which the state looks least random. The diagonal of `ρ` in any other basis is a probability distribution that is *more* spread out, and its Shannon entropy is at least `S(ρ)` (a result due to Schur and to von Neumann). The von Neumann entropy is the ignorance that remains after the best possible choice of measurement basis.

The module computes it from the eigenvalues and drops those below `10⁻¹⁵`, so that rounding errors in a zero eigenvalue cannot produce the logarithm of a tiny negative number:

```python
def von_neumann_entropy(rho, base=np.e):
    p = linalg.eigvalsh((np.asarray(rho) + dagger(rho)) / 2)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)) / np.log(base))
```

**Example 1.5** (Von Neumann entropy in nats and bits). The entropy of `I/d` is `ln d`; that of `diag(0.9, 0.1)` is `−0.9 ln 0.9 − 0.1 ln 0.1 = 0.094824 + 0.230259 = 0.325083` nats; a pure state has entropy 0:

@@OUT 1.5@@

In bits, `I/2`, `I/3` and `I/4` carry 1, `log₂ 3 = 1.585` and 2 bits: two maximally mixed qubits together are as random as two fair coins. The 90/10 state carries less than half a bit, because one outcome dominates.

#### Two Measures Compared

For a qubit, purity and entropy carry the same information: the two eigenvalues are `λ` and `1 − λ`, and either measure fixes `λ` up to the swap `λ ↔ 1 − λ`. In higher dimensions they are genuinely different, because a spectrum has more than one free parameter. The purity weights the large eigenvalues heavily, through `λ²`. The entropy counts the effective number of occupied states, `e^{S}`, and is more sensitive to many small eigenvalues.

| | purity `Tr ρ²` | entropy `S(ρ)` |
|---|---|---|
| pure state | 1 | 0 |
| `I/d` | `1/d` | `ln d` |
| algebra | polynomial, no diagonalization needed | needs the eigenvalues |
| combines over a product `ρ_A ⊗ ρ_B` | multiplies | adds |
| meaning | chance two copies agree | information missing |

The polynomial form is the purity's practical advantage: `Tr ρ²` can be measured on two copies of a state, with no tomography (full reconstruction of `ρ`). The entropy's advantage is that it is the quantity that enters information theory and thermodynamics.

**Example 1.6** (Same purity, different entropy). Two qutrit states with spectra `(½, ½, 0)` and `(2/3, 1/6, 1/6)` both have purity `½`: `¼ + ¼ = ½` and `4/9 + 1/36 + 1/36 = 18/36 = ½`. Their entropies are `ln 2 = 0.693147` and `(2/3) ln(3/2) + (1/3) ln 6 = 0.270310 + 0.597253 = 0.867563` nats:

@@OUT 1.6@@

The second spectrum has a larger dominant eigenvalue but spreads the rest over two states, and the entropy, which counts states, ranks it as more mixed. Neither number is "the" mixedness. The ordering of states by mixedness is only partial, and in the theory of entanglement (Chapter 11) this partial order, called majorization, is what decides which states can be converted into which.

#### Exercises

**Exercise 1.4.** Prove `S(ρ) ≤ ln d` from Gibbs' inequality `Σ p_i ln(p_i/q_i) ≥ 0` (the computational-physics book, §9.2.1).

<details><summary>Answer</summary>

Take `p_i = λ_i` and the uniform `q_i = 1/d`. Then `0 ≤ Σ λ_i ln(λ_i d) = −S(ρ) + ln d`, so `S(ρ) ≤ ln d`. Equality holds only when `p = q`, that is, `ρ = I/d`.

</details>

**Exercise 1.5.** Show that `−ln Tr ρ² ≤ S(ρ)`, and check it for the qubit with eigenvalues `0.75, 0.25`.

<details><summary>Answer</summary>

`ln` is concave, so by Jensen's inequality `ln(Σ λ_i λ_i) ≥ Σ λ_i ln λ_i`: the log of an average is at least the average of the log, with weights `λ_i` and values `λ_i`. Thus `ln Tr ρ² ≥ −S` and `−ln Tr ρ² ≤ S`. The left side is the Rényi entropy of order 2. For the example, `Tr ρ² = 0.5625 + 0.0625 = 0.625`, so `−ln 0.625 = 0.470004 ≤ S = 0.562335`.

</details>

**Exercise 1.6.** A qubit has purity 0.68. Find its eigenvalues and entropy.

<details><summary>Answer</summary>

`λ² + (1 − λ)² = 0.68` gives `λ = (1 ± √(2·0.68 − 1))/2 = (1 ± 0.6)/2`, that is `0.8` and `0.2`. Then `S = −0.8 ln 0.8 − 0.2 ln 0.2 = 0.500402` nats. (In §1.1.3 language, the Bloch vector has length `|r| = √(2 Tr ρ² − 1) = 0.6`.)

</details>

### 1.1.3 The Bloch Ball

For one qubit the whole set of states can be drawn. This section turns the three defining properties into geometry.

#### Bloch Vector and Eigenvalues

The four matrices `I, σ_x, σ_y, σ_z` form a basis of the 2 × 2 matrices, orthogonal in the sense `Tr(σ_a σ_b) = 2δ_ab` and `Tr σ_a = 0` (the quantum mechanics book, §8.2.1). Any Hermitian matrix of unit trace can therefore be written as

    ρ = (I + r·σ)/2,     r = Tr(ρσ) = (⟨σ_x⟩, ⟨σ_y⟩, ⟨σ_z⟩),

with a real vector `r`, the **Bloch vector**. The coefficient of `I` is fixed at ½ by the trace condition, and `r_a = Tr(ρσ_a)` follows from multiplying by `σ_a` and taking the trace. Hermiticity and unit trace are now built in. Positivity is the only condition left, and it constrains the length of `r`. Because `(r·σ)² = |r|² I`, the matrix `r·σ` has eigenvalues `±|r|`, and so

    eigenvalues of ρ = (1 ± |r|)/2.

Positivity, `(1 − |r|)/2 ≥ 0`, is therefore `|r| ≤ 1`. The states of a qubit fill the unit ball, the **Bloch ball**. The pure states, with eigenvalues 1 and 0, are exactly those with `|r| = 1`, on the surface; this surface is the Bloch sphere of the quantum mechanics book, §8.3.1. The maximally mixed state `I/2` is the centre. Both measures of mixedness depend only on `|r|`: the purity is `Tr ρ² = ((1 + |r|)² + (1 − |r|)²)/4 = (1 + |r|²)/2`, and the entropy is the binary entropy of `(1 + |r|)/2`. Every state at the same depth below the surface is equally mixed. The notebook plots both measures along a radius.

The module converts in both directions with `bloch_vector` and `density_from_bloch`.

**Example 1.7** (A qubit with Bloch vector (0.3, 0, 0.4)). This is THEORY.md's first exercise. The length is `|r| = √(0.09 + 0.16) = 0.5`, so the purity is `(1 + 0.25)/2 = 0.625`, the eigenvalues are `(1 ± 0.5)/2 = 0.75, 0.25`, and the entropy is `−0.75 ln 0.75 − 0.25 ln 0.25 = 0.215762 + 0.346574 = 0.5623351` nats:

@@OUT 1.7@@

The state sits halfway between the centre and the surface. In bits its entropy is 0.811: a little less random than a fair coin, a good deal more random than a pure state. The direction of `r` plays no role in these numbers; it only says which measurement axis gives the most predictable outcome. Along `r̂ = (0.6, 0, 0.8)` the probability of `+` is `(1 + |r|)/2 = 0.75`, the larger eigenvalue.

#### Convexity: Mixtures Are Chords

The Bloch vector is linear in `ρ`. If `ρ = wρ_1 + (1 − w)ρ_2`, then `r = w r_1 + (1 − w) r_2`, because `r = Tr(ρσ)` is linear. Geometrically, a mixture of two states lies on the straight segment, the *chord*, between them, at the point that divides it in the ratio of the weights. The probability `w` acts like a lever arm: the mixture sits closer to the state with the larger weight.

This makes the state space **convex**: any mixture of states is a state. A point of a convex set that is not a mixture of two other points of the set is called *extreme*. In the Bloch ball the extreme points are exactly the points of the surface, the pure states. A point inside lies on many chords and is a mixture in many ways; a point on the surface of a ball lies in the interior of no chord. This is the geometric root of the ambiguity of §1.2. In every dimension the state space is convex and its extreme points are the pure states (Exercise 1.9), although for `d ≥ 3` the set is no longer a ball.

**Example 1.8** (Mixtures lie on chords). Mix `|0⟩` (Bloch vector `ẑ`) with `|+⟩` (Bloch vector `x̂`) with weights `1 − w` and `w`. The Bloch vector moves along the chord `r = (1 − w)ẑ + wx̂`:

@@OUT 1.8@@

At the midpoint the chord passes closest to the centre, at depth `|r| = 1/√2 = 0.707107`, and the mixture is most mixed there. The table is symmetric about `w = ½` because the two end points are at the same distance from the centre. The eigenvalues follow `(1 ± |r|)/2` at every point. The chord never leaves the ball: a mixture of states is always a state.

#### Exercises

**Exercise 1.7.** `density_from_bloch` accepts any vector. Feed it `r = (0.6, 0.6, 0.6)`. Is the result a state? What goes wrong physically?

<details><summary>Answer</summary>

`|r| = √1.08 = 1.039230 > 1`, so the smaller eigenvalue is `(1 − 1.039230)/2 = −0.019615` and `is_density_matrix` returns False. The matrix would give a negative probability `−0.019615` to the pure state pointing along `−r̂`.

</details>

**Exercise 1.8.** Derive the eigenvalues `(1 ± |r|)/2` from the identity `(a·σ)(b·σ) = (a·b)I + iσ·(a × b)`.

<details><summary>Answer</summary>

With `a = b = r` the cross product vanishes, so `(r·σ)² = |r|² I`. An eigenvalue `μ` of `r·σ` therefore satisfies `μ² = |r|²`, so `μ = ±|r|`. Both signs occur because `Tr(r·σ) = 0` forces them to sum to zero. The eigenvalues of `ρ = (I + r·σ)/2` are `(1 ± |r|)/2`.

</details>

**Exercise 1.9.** Show that a pure state cannot be written as `wρ_1 + (1 − w)ρ_2` with `0 < w < 1` unless `ρ_1 = ρ_2 = |ψ⟩⟨ψ|`. Thus pure states are extreme points in every dimension.

<details><summary>Answer</summary>

Let `|ψ⟩⟨ψ| = wρ_1 + (1 − w)ρ_2` and take any `|φ⟩` orthogonal to `|ψ⟩`. Then `0 = w⟨φ|ρ_1|φ⟩ + (1 − w)⟨φ|ρ_2|φ⟩`, a sum of two non-negative terms, so both vanish. A positive operator with `⟨φ|ρ_1|φ⟩ = 0` has `ρ_1|φ⟩ = 0` (write `ρ_1 = B†B`, then `‖B|φ⟩‖² = 0`). So `ρ_1` annihilates the whole orthogonal complement of `|ψ⟩`, which leaves `ρ_1 = c|ψ⟩⟨ψ|`, and unit trace gives `c = 1`. The same holds for `ρ_2`.

</details>

## 1.2 Mixtures, Ensembles and Their Ambiguity

The density operator was built from an ensemble. This sub chapter asks how much of the ensemble survives in `ρ`. Two lessons emerge, and both run against intuition. A mixture of states is a different thing from a superposition of the same states, even when the two give identical statistics for one observable. And a given `ρ` can be produced by infinitely many different ensembles, which no experiment can distinguish.

### 1.2.1 A Mixture Is Not a Superposition

"The spin is up or down with probability ½ each" can describe two different physical situations. Telling them apart requires measuring along a second axis.

#### Coherences

Consider the equal mixture of `|0⟩` and `|1⟩`, and the superposition `|+⟩ = (|0⟩ + |1⟩)/√2`. In the basis `{|0⟩, |1⟩}`,

    ρ_mix = ½|0⟩⟨0| + ½|1⟩⟨1| = [[½, 0], [0, ½]],
    ρ_sup = |+⟩⟨+| = [[½, ½], [½, ½]].

The diagonals agree. The diagonal elements `ρ_00` and `ρ_11` are the probabilities of the outcomes of a `σ_z` measurement, so the two states give identical `σ_z` statistics: up or down, half the time each. The off-diagonal elements differ. They are called **coherences**, because they record the definite phase relation between the `|0⟩` and `|1⟩` components that a superposition has and a mixture lacks. Coherences are invisible to a measurement in the basis in which they are written, and they decide everything about measurements in other bases. For a qubit, `⟨σ_x⟩ = 2 Re ρ_01` and `⟨σ_y⟩ = −2 Im ρ_01`, so the coherence is exactly the transverse part of the Bloch vector.

The difference is easy to say in the deck-of-cards picture. The mixture is a deck with equal numbers of "up" cards and "down" cards. The superposition is a deck in which every card is the same card, `|+⟩`, and that card happens to give a random answer when asked the `σ_z` question. Ask the `σ_x` question instead and the first deck still answers at random, because both of its card types are unbiased along `x`, while every card of the second deck answers `+`.

**Example 1.9** (A mixture against a superposition). The program computes the statistics of both states along `z` and `x`, with the coherence and the purity:

@@OUT 1.9@@

The `z` columns are identical and the `x` columns are as different as they can be. The quantum mechanics book, §8.3.2, made the same comparison for an atomic beam; here the difference is located in a single matrix element. In the Bloch ball the mixture is the centre and the superposition is a point on the surface, at the end of the `x` axis.

#### Dephasing Kills Coherences

Coherences are fragile. A qubit that interacts with its surroundings in a way that depends on whether it is `|0⟩` or `|1⟩` acquires a random relative phase between the two components. Averaging over that phase multiplies the coherence by a factor `λ` with `|λ| ≤ 1` and leaves the populations alone. This process is called **dephasing**, and it is the simplest form of decoherence, the subject of Chapter 10. Starting from `|+⟩`,

    ρ(λ) = [[½, λ/2], [λ/2, ½]],     r = (λ, 0, 0),     Tr ρ² = (1 + λ²)/2.

The Bloch vector shrinks along the `x` axis toward the centre. The book's parameters suggest a picture for decoherence that fits here: a whisper lost in a crowd. The coherent phase relation is a whisper between the two components, and each random kick from the environment is one more voice in the crowd. The populations, the loud part of the signal, are still heard perfectly; the subtle part is drowned.

**Example 1.10** (Dephasing shrinks the coherence). The program scales the off-diagonal elements of `|+⟩⟨+|` by `λ = 1, 0.6, 0.2, 0` and reports the coherence, `⟨σ_x⟩`, the purity and the entropy. The eigenvalues are `(1 ± λ)/2`, so the entropy is the binary entropy of `(1 + λ)/2`:

@@OUT 1.10@@

At `λ = 0.6` the eigenvalues are 0.8 and 0.2, the purity is 0.68 and the entropy 0.500402 nats, the state of Exercise 1.6. At `λ = 0` the superposition has become the mixture of Example 1.9. Dephasing turns a superposition into a mixture continuously, with no jump at any point. The `σ_z` statistics never change along the way: an observer who measures only `σ_z` cannot see decoherence happen.

#### Exercises

**Exercise 1.10.** Show that positivity of a qubit density matrix implies `|ρ_01|² ≤ ρ_00 ρ_11`, with equality only for a pure state. Check it for Example 1.2.

<details><summary>Answer</summary>

For a 2 × 2 Hermitian matrix with positive trace, positivity is equivalent to `det ρ ≥ 0`, that is `ρ_00 ρ_11 − |ρ_01|² ≥ 0`. The determinant is the product of the eigenvalues, which vanishes only if one eigenvalue is zero; with unit trace the other is then 1 and the state is pure. For Example 1.2, `|ρ_01|² = 0.15² + 0.1² = 0.0325 ≤ ρ_00 ρ_11 = 0.75 · 0.25 = 0.1875`. The coherence of a state is bounded by its populations: a state that is almost certainly `|0⟩` cannot have a large coherence.

</details>

**Exercise 1.11.** Coherences depend on the basis. Show that `I/2` has no coherence in any basis, and that `|+⟩` has none in the basis `{|+⟩, |−⟩}`. What then is basis-independent about the difference between a mixture and a superposition?

<details><summary>Answer</summary>

`U(I/2)U† = I/2` for every unitary `U`, so `I/2` is diagonal in every basis. In the basis `{|+⟩, |−⟩}` the state `|+⟩⟨+|` is `diag(1, 0)`. "Coherent" and "incoherent" are statements about a state *relative to a chosen basis*. What is basis-independent is the spectrum: `|+⟩⟨+|` has eigenvalues `(1, 0)` and `I/2` has `(½, ½)`. Purity, entropy and the length of the Bloch vector express the difference without reference to any basis.

</details>

### 1.2.2 One Density Operator, Many Ensembles

Every prediction is `Tr(ρA)`, so two ensembles with the same `ρ` predict the same statistics for every measurement. This section shows that such ensembles exist, finds all of them, and states the consequence.

#### Two Ensembles for diag(3/4, 1/4)

Take the ensemble `{|0⟩, |1⟩}` with weights `3/4, 1/4`, which obviously gives `ρ = diag(3/4, 1/4)`. Now take the two states

    |a⟩ = (√3|0⟩ + |1⟩)/2,     |b⟩ = (√3|0⟩ − |1⟩)/2,

each with weight ½. They are not orthogonal: `⟨a|b⟩ = (√3/2)² − (½)² = ¾ − ¼ = ½`. Expanding the projectors,

    |a⟩⟨a| = ¾|0⟩⟨0| + (√3/4)(|0⟩⟨1| + |1⟩⟨0|) + ¼|1⟩⟨1|,
    |b⟩⟨b| = ¾|0⟩⟨0| − (√3/4)(|0⟩⟨1| + |1⟩⟨0|) + ¼|1⟩⟨1|.

In the equal mixture `½|a⟩⟨a| + ½|b⟩⟨b|` the cross terms cancel and what remains is `¾|0⟩⟨0| + ¼|1⟩⟨1|`. Two different ensembles, one of orthogonal states with unequal weights and one of non-orthogonal states with equal weights, give the same density operator.

The Bloch ball shows this at a glance. `|0⟩` and `|1⟩` are the north and south poles, and the 3 : 1 mixture is the point `(0, 0, ½)` on the vertical diameter. `|a⟩` and `|b⟩` have Bloch vectors `(±√3/2, 0, ½)`: two points on the surface at height ½, and the midpoint of the horizontal chord between them is again `(0, 0, ½)`. Two chords cross at one point, and that point is the state. The notebook draws the two chords in the `x–z` slice of the ball.

**Example 1.11** (Two ensembles, one density operator). The program reproduces the overlap, the cross terms, the Bloch vectors and both density operators:

@@OUT 1.11@@

The cross terms of the two projectors are `±√3/4 = ±0.433013` and cancel in the sum. In the deck-of-cards picture, one deck has three "up" cards for every "down" card; the other has equal numbers of two tilted cards. Shuffle either deck, draw a card and measure it, and the statistics are the same for every possible measurement.

#### The Hughston–Jozsa–Wootters Theorem

Which ensembles give the same `ρ`? Hughston, Jozsa and Wootters (1993) gave the complete answer. Write each ensemble as a list of *unnormalized* vectors that carry the weights, `|ψ̃_i⟩ = √p_i |ψ_i⟩`, so that `ρ = Σ_i |ψ̃_i⟩⟨ψ̃_i|`. Then two ensembles `{|ψ̃_i⟩}` and `{|φ̃_j⟩}` give the same `ρ` if and only if

    |φ̃_j⟩ = Σ_i u_ji |ψ̃_i⟩

for a unitary matrix `u`. If the lists have different lengths, the shorter one is padded with zero vectors until both have the same length.

The "if" direction is a one-line computation:

    Σ_j |φ̃_j⟩⟨φ̃_j| = Σ_j Σ_i Σ_i′ u_ji u_ji′* |ψ̃_i⟩⟨ψ̃_i′| = Σ_i Σ_i′ (u†u)_i′i |ψ̃_i⟩⟨ψ̃_i′| = Σ_i |ψ̃_i⟩⟨ψ̃_i|.

The unitarity of `u`, `u†u = I`, is exactly what makes the cross terms cancel. The "only if" direction takes a little more work. Expand both lists in the weighted eigenvectors `√λ_k |k⟩` of `ρ`. The condition `Σ_i |ψ̃_i⟩⟨ψ̃_i| = Σ_k λ_k |k⟩⟨k|` says that the matrix of expansion coefficients has orthonormal columns, and the same holds for the second list. Two matrices with orthonormal columns are related by a unitary, once both are padded to the same square size.

The theorem turns "same `ρ`" into "related by a unitary mixing of the weighted vectors". It also gives a recipe for producing new ensembles: pick any unitary and apply it. The weights of the new ensemble are the squared norms `q_j = ⟨φ̃_j|φ̃_j⟩` and its states are the normalized vectors `|φ_j⟩ = |φ̃_j⟩/√q_j`. There are infinitely many unitaries, so there are infinitely many ensembles, with any number of members from the rank of `ρ` upward.

**Example 1.12** (Hughston–Jozsa–Wootters: ensembles from a unitary). The Hadamard matrix `H = [[1, 1], [1, −1]]/√2` maps `√(3/4)|0⟩, √(1/4)|1⟩` to `(√(3/4)|0⟩ ± √(1/4)|1⟩)/√2 = √½ |a⟩, √½ |b⟩`: weights ½ and the states of Example 1.11. The 3 × 3 discrete Fourier matrix `F_ji = ω^{ij}/√3` with `ω = e^{2πi/3}`, applied to the padded list `√(3/4)|0⟩, √(1/4)|1⟩, 0`, gives `|φ̃_j⟩ = (√(3/4)|0⟩ + ω^j √(1/4)|1⟩)/√3`. Each has weight `(¾ + ¼)/3 = ⅓`:

@@OUT 1.12@@

The three new states lie on the circle of height `z = ½` and radius `√3/2` on the Bloch sphere, at azimuths 0°, 120° and 240°. Their Bloch vectors average to `(0, 0, ½)`, and the three-member ensemble gives the same `ρ` again. Geometrically, the HJW theorem says: any set of points on the sphere whose weighted centre of mass is `r` is an ensemble for the state with Bloch vector `r`, and the unitary is the bookkeeping that reaches every such set.

#### No Experiment Can Tell

Since every statistic of every measurement is a function of `ρ`, the ensembles of Example 1.12 are indistinguishable by any experiment on the systems they produce. This is not a limitation of current technology. It is a theorem of quantum mechanics.

**Example 1.13** (No measurement tells the ensembles apart). The program draws 1000 random observables (Hermitian matrices with Gaussian entries, seeded) and computes each ensemble's average `Σ_k p_k ⟨ψ_k|A|ψ_k⟩` without forming `ρ`. It also measures each ensemble in a random orthonormal basis:

@@OUT 1.13@@

The three averages agree to rounding for every observable. The measurement probabilities are identical as well.

This fact has teeth. Suppose that someone in another laboratory could choose, by some remote action, whether your source emits ensemble 1 or ensemble 2. If ensembles with the same `ρ` were distinguishable, you could read that choice from your own data, and a message would have travelled without any signal. Section 1.3.1 shows that this is exactly what an entangled partner can do: by choosing the basis in which to measure the far half of an entangled pair, the partner chooses which ensemble the near half is drawn from. The ensembles differ; the density operator does not. That indistinguishability is why entanglement cannot be used to send signals (the quantum mechanics book, §12.4.3).

It also changes what "the state" means. If two preparations can never be distinguished, physics has no reason to call them different states. The density operator is the state; the ensemble is a story about how it was made, and many stories fit the same state.

#### Exercises

**Exercise 1.12.** Show with the HJW theorem that the ensembles `{|0⟩, |1⟩}` and `{|+⟩, |−⟩}`, each with weights ½, give the same state. Which state, and which unitary?

<details><summary>Answer</summary>

The weighted vectors are `|ψ̃_0⟩, |ψ̃_1⟩ = |0⟩/√2, |1⟩/√2` and `|φ̃_0⟩, |φ̃_1⟩ = |+⟩/√2, |−⟩/√2`. The Hadamard matrix mixes the first list into the second: `(|ψ̃_0⟩ + |ψ̃_1⟩)/√2 = (|0⟩ + |1⟩)/2 = |+⟩/√2` and `(|ψ̃_0⟩ − |ψ̃_1⟩)/√2 = |−⟩/√2`. The common state is `I/2`. Its spectrum is degenerate, so every orthonormal basis, with equal weights, is an ensemble for it: in the Bloch ball, every diameter passes through the centre.

</details>

**Exercise 1.13.** Find an ensemble of two pure states with weights ½ each for the state of Example 1.7, `r = (0.3, 0, 0.4)`.

<details><summary>Answer</summary>

The state must be the midpoint of a chord whose ends lie on the sphere. Take a direction `u` perpendicular to `r`, for example `u = ŷ`, and the end points `r ± t u`. They lie on the sphere when `|r|² + t² = 1`, so `t = √(1 − 0.25) = 0.866025`. The two pure states have Bloch vectors `(0.3, ±0.866025, 0.4)`, each of length `√(0.09 + 0.75 + 0.16) = 1`. Every direction `u ⊥ r` gives another such pair.

</details>

**Exercise 1.14.** Use the 4 × 4 Fourier matrix `F_ji = i^{ij}/2` to build a four-member ensemble for `diag(3/4, 1/4)`. Where are its states on the Bloch sphere?

<details><summary>Answer</summary>

Apply `F` to `√(3/4)|0⟩, √(1/4)|1⟩, 0, 0`. Then `|φ̃_j⟩ = (√(3/4)|0⟩ + i^j √(1/4)|1⟩)/2`, each with weight `(¾ + ¼)/4 = ¼`. The normalized states are `√(3/4)|0⟩ + i^j √(1/4)|1⟩`, with Bloch vectors at height `z = ½` and azimuths 0°, 90°, 180° and 270°: four points at the corners of a square on the circle of Example 1.12. Their centre of mass is `(0, 0, ½)`, and the program confirms that the mixture is `diag(3/4, 1/4)`.

</details>

## 1.3 Composite Systems: Partial Trace, Schmidt and Purification

So far the ignorance in a mixed state has been classical: someone flipped a coin and did not tell us the result. There is a second, purely quantum source of mixedness. When a system is entangled with another, the system on its own is in a mixed state even though the pair is in a pure state and nobody is ignorant of anything about the pair. This sub chapter makes that precise. It defines the state of a part, decomposes bipartite pure states into their simplest form, tests mixed states for entanglement, and finally shows that every mixed state can be read as part of a pure one.

### 1.3.1 The Partial Trace

Two systems `A` and `B` together have the state space `H_A ⊗ H_B`, the tensor product (the quantum mechanics book, §12.3.1). The question is what state to assign to `A` alone.

#### Defining the State of a Part

An experimenter who has access only to `A` can measure only observables of the form `X ⊗ I`, where `X` acts on `A` and the identity acts on `B`. The state of `A` must predict all of these, so the natural definition is: the state of `A` is the operator `ρ_A` on `H_A` with

    Tr(ρ_A X) = Tr(ρ (X ⊗ I))     for every operator X on H_A.

This determines `ρ_A` uniquely, because the expectation values of all `X` fix a matrix completely. In a product basis `|i⟩|k⟩` the condition gives the explicit formula, the **partial trace** over `B`:

    ρ_A = Tr_B ρ,     (ρ_A)_ij = Σ_k ρ_(ik),(jk).

To see it, write `Tr(ρ (X ⊗ I)) = Σ_{i,k,j,k′} ρ_(ik),(jk′) X_ji δ_k′k = Σ_ij (Σ_k ρ_(ik),(jk)) X_ji`, and compare with `Tr(ρ_A X) = Σ_ij (ρ_A)_ij X_ji`. The partial trace sums over the index of the system that is thrown away, with its row and column index set equal. It is the matrix version of computing a *marginal* distribution in probability, `p(i) = Σ_k p(i, k)`; in fact, the diagonal of `ρ_A` is exactly the marginal of the diagonal of `ρ`.

The module's `partial_trace` reshapes the `d_A d_B × d_A d_B` matrix into a tensor with one row index and one column index per subsystem, and traces over the pairs to be removed. The quantum mechanics book, §12.3.3, listed the same function. It works for any number of subsystems and any dimensions.

**Example 1.14** (The partial trace by its defining property). The program builds a random mixed state on `ℂ² ⊗ ℂ³` (seeded), computes `ρ_A` and `ρ_B` with `partial_trace`, compares `ρ_A` with the index formula evaluated by explicit loops, and tests the defining property on 100 random observables `X`:

@@OUT 1.14@@

The reduced states have the right sizes and are themselves density matrices; this is guaranteed, since `ρ_A` inherits Hermiticity, positivity and unit trace from `ρ` through the defining property. A useful sanity check of any partial-trace code is that it gives `ρ_A ⊗ ρ_B ↦ ρ_A` (Exercise 1.15).

#### The Singlet: Pure Whole, Mixed Parts

Apply the partial trace to the singlet `|Ψ⁻⟩ = (|01⟩ − |10⟩)/√2`. Its density matrix has four non-zero elements: `ρ_(01),(01) = ρ_(10),(10) = ½` and `ρ_(01),(10) = ρ_(10),(01) = −½`. The partial trace over `B` sums over the second index:

    (ρ_A)_00 = ρ_(00),(00) + ρ_(01),(01) = ½,
    (ρ_A)_11 = ρ_(10),(10) + ρ_(11),(11) = ½,
    (ρ_A)_01 = ρ_(00),(10) + ρ_(01),(11) = 0.

So `ρ_A = I/2`, the maximally mixed state. The pair is in a pure state, known completely, and each half is in the most random state a qubit can have. In classical physics, complete knowledge of a whole implies complete knowledge of each part. In quantum mechanics it does not: the information is in the correlations between the parts, and none is left for either part alone. Schrödinger (1935) called this the characteristic trait of quantum mechanics.

**Example 1.15** (The singlet: a pure whole with mixed parts). The program computes the purity and entropy of the singlet, its two reduced states, their purity and entropy, and the Schmidt coefficients of §1.3.2:

@@OUT 1.15@@

The entropy of the whole is 0 and the entropy of each part is `ln 2`, one bit. Entropy is therefore not additive over parts for quantum states: `S(ρ_AB) = 0 < S(ρ_A) + S(ρ_B) = 2 ln 2`. Classically the entropy of a whole is at least the entropy of each of its parts. The singlet violates that classical rule maximally, and the violation is a signature of entanglement.

#### What Bob Does Cannot Change Alice's State

Let Alice hold `A` and Bob hold `B`. Whatever Bob does to his half, unitary evolution or measurement, Alice's `ρ_A` does not change. For a unitary `U_B`, the defining property gives `Tr((I ⊗ U_B)ρ(I ⊗ U_B†)(X ⊗ I)) = Tr(ρ (X ⊗ U_B†U_B)) = Tr(ρ (X ⊗ I))`, by the cyclic property of the trace. For a measurement whose outcome Bob keeps to himself, Alice's state is the average over his outcomes, and that average is again `ρ_A`.

What *does* change when Bob measures is the ensemble from which Alice's state is drawn. Each outcome of Bob's leaves Alice with a definite conditional state; Bob's choice of measurement basis decides which ensemble of conditional states Alice holds. Every such ensemble averages to the same `ρ_A`. This is §1.2.2's indistinguishability of ensembles at work, and it is why there is no signalling.

**Example 1.16** (What Bob does cannot change Alice's state). Take `cos θ|00⟩ + sin θ|11⟩` with `θ = π/8`. Alice's state is `diag(cos²θ, sin²θ) = diag(0.853553, 0.146447)`, with Bloch vector `(0, 0, cos 2θ)`. Bob first applies a random unitary; then, instead, he measures `σ_x`. An outcome `±` projects his qubit on `|±⟩`, and Alice's conditional state is `cos θ|0⟩ ± sin θ|1⟩`, a pure state with Bloch vector `(±sin 2θ, 0, cos 2θ)`:

@@OUT 1.16@@

Each outcome gives Alice a pure state, and the two pure states are the end points of a horizontal chord at height `cos(π/4) = 0.707107`. Their equal-weight mixture is Alice's unchanged `ρ_A`. Had Bob measured `σ_z` instead, Alice's ensemble would have been `|0⟩` and `|1⟩` with weights `cos²θ` and `sin²θ`, the vertical chord through the same point. Bob chooses the chord; Alice sees only the point.

#### Exercises

**Exercise 1.15.** Show that `Tr_B(ρ_A ⊗ ρ_B) = ρ_A`, and that `Tr_B` is linear. What is `Tr_B(|ψ⟩⟨φ| ⊗ |χ⟩⟨ω|)`?

<details><summary>Answer</summary>

In components `(ρ_A ⊗ ρ_B)_(ik),(jk′) = (ρ_A)_ij (ρ_B)_kk′`, so `Σ_k (ρ_A)_ij (ρ_B)_kk = (ρ_A)_ij Tr ρ_B = (ρ_A)_ij`. Linearity is clear from the index formula. In general `Tr_B(|ψ⟩⟨φ| ⊗ |χ⟩⟨ω|) = ⟨ω|χ⟩ |ψ⟩⟨φ|`: the partial trace closes the `B` bracket and leaves the `A` operator.

</details>

**Exercise 1.16.** For `cos θ|00⟩ + sin θ|11⟩`, find `ρ_A` and its entropy at `θ = π/8`. At what `θ` is the entropy largest?

<details><summary>Answer</summary>

`ρ_A = diag(cos²θ, sin²θ)`. At `θ = π/8` the eigenvalues are `0.853553` and `0.146447`, and `S = −Σ λ ln λ = 0.416496` nats, or `0.600876` bits. The entropy is largest, `ln 2`, when `cos²θ = sin²θ = ½`, at `θ = π/4`, where the state is the Bell state `(|00⟩ + |11⟩)/√2`.

</details>

**Exercise 1.17.** Alice and Bob share a singlet. Bob measures `σ_z` and does not tell Alice the result. What is Alice's state? What is it if Bob tells her that he found `+`? Does either answer depend on whether Bob measured before or after Alice's own measurement?

<details><summary>Answer</summary>

Without the message, Alice's state is `I/2`, as before Bob measured. With the message "Bob found `+`", the singlet's perfect anticorrelation along `z` gives Alice `|1⟩` (in the convention `|0⟩ = ↑`). The message is classical information, which travels no faster than light; until it arrives Alice must use `I/2`. Neither answer depends on the time order of the two measurements, which is just as well, since for spacelike-separated measurements the order depends on the observer's reference frame.

</details>

### 1.3.2 The Schmidt Decomposition

The partial trace works for any state. For a *pure* state of two systems there is a much sharper tool, which reduces any such state to a canonical form with a single sum.

#### From the SVD to the Schmidt Form

Write a pure state of `A` and `B` in product bases, `|ψ⟩ = Σ_ij c_ij |i⟩|j⟩`. The coefficients form a `d_A × d_B` matrix `c`. Its singular-value decomposition is `c = U s V†`, with `U` and `V` unitary and `s` a rectangular diagonal matrix of non-negative singular values `s_k` (the quantum mechanics book, §12.3.2, took the same route). Substituting,

    |ψ⟩ = Σ_ij Σ_k U_ik s_k V_jk* |i⟩|j⟩ = Σ_k s_k |a_k⟩|b_k⟩,

with `|a_k⟩ = Σ_i U_ik |i⟩` and `|b_k⟩ = Σ_j V_jk* |j⟩`. The `|a_k⟩` are orthonormal, because `U` is unitary, and so are the `|b_k⟩`. This is the **Schmidt decomposition**. The **Schmidt coefficients** satisfy `s_k ≥ 0` and `Σ_k s_k² = 1`, the latter from the normalization of `|ψ⟩`. Their number is at most `min(d_A, d_B)`, and the number of non-zero ones is the **Schmidt rank**.

A general state of two qubits needs four product terms `|i⟩|j⟩`; the Schmidt form needs at most two, and they are "diagonal": the `k`-th vector of `A` is paired with the `k`-th vector of `B` and with no other. Each party can choose a basis in which the state looks as simple as possible, and the SVD finds those bases. The analogy from the book's parameters, Clebsch–Gordan coefficients as a change of coordinates between two bases of the same room (Chapter 3), fits here too: the Schmidt bases are the coordinates in which the joint state lines up along a diagonal.

The partial traces follow at once. `ρ_A = c c† = U(s s†)U†` and `ρ_B = (c†c)*`, so both reduced states have the eigenvalues `s_k²`, with eigenvectors `|a_k⟩` and `|b_k⟩`. The two halves of a pure state are always exactly equally mixed, whatever their dimensions. The state is a **product state**, `|ψ⟩ = |a⟩|b⟩`, if and only if its Schmidt rank is 1. Rank 2 or more is the definition of an entangled pure state.

The module's `schmidt_decomposition` is a reshape followed by `np.linalg.svd`:

```python
def schmidt_decomposition(psi, dims):
    m = np.asarray(psi, dtype=complex).reshape(dims)
    u, s, vh = np.linalg.svd(m)
    return s, u[:, : s.size], vh[: s.size, :].T
```

**Example 1.17** (Schmidt rank: a product in disguise). Whether a state is entangled is not always visible in its components. `(|00⟩ + |01⟩ + |10⟩ + |11⟩)/2` has four terms but equals `|+⟩|+⟩`; its coefficient matrix `[[1, 1], [1, 1]]/2` has rank 1. Changing one sign gives `(|00⟩ + |01⟩ + |10⟩ − |11⟩)/2`, whose coefficient matrix is the Hadamard matrix divided by `√2`, with two equal singular values `1/√2`:

@@OUT 1.17@@

The program also rebuilds each state from its Schmidt form and checks it. The second state is as entangled as two qubits can be; it is the Bell state `(|0⟩|+⟩ + |1⟩|−⟩)/√2` written in a mixed basis.

**Example 1.18** (The golden-ratio state (|00⟩ + |01⟩ + |10⟩)/√3). This is THEORY.md's third exercise. The coefficient matrix is `c = [[1, 1], [1, 0]]/√3`, so

    ρ_A = c c† = [[2, 1], [1, 1]]/3.

Its eigenvalues solve `λ² − λ + (2 − 1)/9 = 0`, that is `λ = (1 ± √(1 − 4/9))/2 = (3 ± √5)/6 = 0.872678, 0.127322`. With the golden ratio `φ = (1 + √5)/2`, which satisfies `φ² = φ + 1 = (3 + √5)/2`, these are `φ²/3` and `1/(3φ²)`. The Schmidt coefficients are `s_1 = φ/√3 = 0.9341724` and `s_2 = 1/(φ√3) = 0.3568221`, and the entanglement entropy (next topic) is `−Σ λ ln λ = 0.3812641` nats:

@@OUT 1.18@@

The matrix `[[1, 1], [1, 0]]` is the Fibonacci matrix, whose eigenvalues are `φ` and `−1/φ`; since it is symmetric, its singular values are their absolute values, which explains the golden ratio. The state is entangled, but well short of a Bell state: just over half a bit.

#### Entanglement Entropy

For a pure state of `AB`, the common entropy of the two halves is the **entanglement entropy**

    S_E = S(ρ_A) = S(ρ_B) = −Σ_k s_k² ln s_k².

It is 0 for a product state and at most `ln min(d_A, d_B)`, reached when all Schmidt coefficients are equal. The entanglement entropy is the accepted measure of entanglement for pure bipartite states: it counts how many Bell pairs the state is worth when many copies are converted by local operations and classical communication (Bennett, Bernstein, Popescu and Schumacher, 1996). The module's `entanglement_entropy` computes it from the Schmidt coefficients.

How entangled is a typical state? Draw a pure state of `AB` at random, uniformly over the unit sphere of `ℂ^{d_A d_B}`. Page (1993) conjectured, and later authors proved, that the average entanglement entropy for `d_A ≤ d_B` is

    ⟨S_E⟩ = Σ_{k = d_B + 1}^{d_A d_B} 1/k − (d_A − 1)/(2d_B).

For two qubits this is `1/3 + 1/4 − 1/4 = 1/3` nats, about 0.48 bit. Random states are entangled, and almost never products.

**Example 1.19** (Entanglement entropy from product to Bell state). The program follows `cos θ|00⟩ + sin θ|11⟩` from `θ = 0` to `π/4`, where `S_E` is the binary entropy of `cos²θ` in bits. It then samples 20000 random two-qubit states, Gaussian complex vectors normalized to 1, which are uniformly distributed on the sphere:

@@OUT 1.19@@

The entanglement grows smoothly from 0 to one bit; it is already 0.6 bit at `θ = π/8`, a quarter of the way in angle, because the binary entropy is steep near 0. The sample mean agrees with Page's `1/3` within its standard error, and fewer than one random state in a hundred has less than 0.01 nat of entanglement. The notebook plots the histogram of the random sample.

#### Mixed-State Entanglement: the Peres Test

For mixed states the Schmidt decomposition does not apply, and entanglement must be defined differently. A mixed state of `AB` is **separable** if it is a mixture of product states, `ρ = Σ_k p_k ρ_A^(k) ⊗ ρ_B^(k)`; such a state can be prepared by two parties who share only classical randomness. Any state that is not separable is **entangled**. Deciding which is the case is hard in general, but Peres (1996) found a simple necessary condition.

The **partial transpose** `ρ^{T_B}` transposes only the `B` indices: `(ρ^{T_B})_(ik),(jl) = ρ_(il),(jk)`. For a product `ρ_A ⊗ ρ_B` it gives `ρ_A ⊗ ρ_Bᵀ`, and `ρ_Bᵀ` is again a density matrix (the transpose of a positive matrix has the same eigenvalues). So a separable state has a positive partial transpose. If `ρ^{T_B}` has a negative eigenvalue, `ρ` is entangled. For two qubits, and for a qubit and a qutrit, the converse also holds (Horodecki, Horodecki and Horodecki, 1996): a positive partial transpose implies separability. In larger dimensions there are entangled states with a positive partial transpose. The module's `partial_transpose` swaps the two `B` axes of the reshaped tensor.

The test case is the **Werner state**, the singlet mixed with white noise:

    ρ_W = p|Ψ⁻⟩⟨Ψ⁻| + (1 − p) I/4.

Its eigenvalues are `(1 + 3p)/4` (on the singlet) and `(1 − p)/4` three times (on the three triplet states), so its purity is

    Tr ρ_W² = ((1 + 3p)² + 3(1 − p)²)/16 = (1 + 3p²)/4.

The partial transpose `ρ_W^{T_B}` has the eigenvalues `(1 + p)/4` three times and `(1 − 3p)/4` once; Exercise 1.19 derives them in a few lines with the swap operator. The last eigenvalue is negative exactly when `p > 1/3`.

**Example 1.20** (The Werner state and the Peres test). This is THEORY.md's seventh exercise. At `p = ½` the purity is `(1 + 3/4)/4 = 0.4375` and the smallest eigenvalue of the partial transpose is `(1 − 3/2)/4 = −0.125`. The program tabulates several `p` and brackets the threshold:

@@OUT 1.20@@

Below `p = 1/3` the Werner state is separable, above it entangled; at `p = ½` it is entangled even though its purity, 0.4375, is less than that of a single maximally mixed qubit, ½. Mixedness and entanglement are different properties: the singlet component survives the noise as a correlation that no mixture of products can mimic. The notebook plots the smallest eigenvalue against `p` and shows the sign change.

#### Exercises

**Exercise 1.18.** On `ℂ² ⊗ ℂ³`, what is the largest possible Schmidt rank and entanglement entropy? Find the Schmidt coefficients of `(|0⟩|0⟩ + |1⟩|1⟩ + |1⟩|2⟩)/√3`.

<details><summary>Answer</summary>

The rank is at most `min(2, 3) = 2`, so `S_E ≤ ln 2`. The coefficient matrix is `c = [[1, 0, 0], [0, 1, 1]]/√3`, and `c c† = diag(1/3, 2/3)`. The Schmidt coefficients are `√(2/3) = 0.816497` and `√(1/3) = 0.577350`, and `S_E = −(2/3) ln(2/3) − (1/3) ln(1/3) = 0.636514` nats. In Schmidt form, `|ψ⟩ = √(2/3)|1⟩(|1⟩ + |2⟩)/√2 + √(1/3)|0⟩|0⟩`.

</details>

**Exercise 1.19.** Find the purity and the von Neumann entropy of the Werner state at the threshold `p = 1/3`. Then derive the spectrum of `ρ_W^{T_B}`. (Hint: the swap operator `F|ij⟩ = |ji⟩` has eigenvalue −1 on the singlet and +1 on the three triplet states, and `F^{T_B} = Σ_ij |ii⟩⟨jj| = 2|Φ⁺⟩⟨Φ⁺|` with `|Φ⁺⟩ = (|00⟩ + |11⟩)/√2`.)

<details><summary>Answer</summary>

At `p = 1/3` the eigenvalues are `(1 + 3p)/4 = ½` and `(1 − p)/4 = 1/6` three times. The purity is `¼ + 3/36 = 1/3`, and `S = ½ ln 2 + 3·(1/6) ln 6 = ½(ln 2 + ln 6) = 1.242453` nats.

For the spectrum, `(I − F)/2` is the projector onto the antisymmetric subspace, which for two qubits is the singlet alone, so `|Ψ⁻⟩⟨Ψ⁻| = (I − F)/2`. Then

    ρ_W = p(I − F)/2 + (1 − p)I/4 = ((1 + p)I − 2pF)/4,

which has eigenvalue `(1 + 3p)/4` on the singlet (`F = −1`) and `(1 − p)/4` on the triplet (`F = +1`), as stated. The identity is unchanged by partial transposition, so

    ρ_W^{T_B} = ((1 + p)I − 4p|Φ⁺⟩⟨Φ⁺|)/4.

Its eigenvalue on `|Φ⁺⟩` is `(1 + p − 4p)/4 = (1 − 3p)/4`, and on the three states orthogonal to `|Φ⁺⟩` it is `(1 + p)/4`. The first is negative for `p > 1/3`.

</details>

### 1.3.3 Purification

The singlet showed that a pure state of two systems can have mixed parts. Purification reads that statement backwards: every mixed state is the part of some pure state.

#### Every Mixed State Is Half of a Pure One

Let `ρ = Σ_i p_i |i⟩⟨i|` be the spectral decomposition of a state on `H`. Introduce a second system `R`, a *reference* or *ancilla*, with a copy of the same space and an orthonormal basis `|i⟩_R`, and define

    |Ψ⟩ = Σ_i √p_i |i⟩|i⟩_R.

This is a Schmidt decomposition with coefficients `√p_i`, so `Tr_R |Ψ⟩⟨Ψ| = Σ_i p_i |i⟩⟨i| = ρ`. The pure state `|Ψ⟩` is a **purification** of `ρ`. Its entanglement entropy is `−Σ p_i ln p_i = S(ρ)`: the mixedness of `ρ` is exactly the entanglement of the purification. The ancilla needs only as many dimensions as `ρ` has non-zero eigenvalues (Exercise 1.22).

Purification is the reason one often hears, half seriously, of the "church of the larger Hilbert space": any mixed state, whatever its origin, can be treated as a pure state of a bigger system, and many proofs in quantum information are simplest in that form. The classical ignorance of §1.1 and the quantum entanglement of §1.3.1 cannot be told apart from inside the system. A mixed state does not say whether its mixedness comes from a coin flip or from a partner it is entangled with.

The module's `purify` follows the formula: it diagonalizes `ρ` with `eigh` and sums `√p_i |i⟩ ⊗ |i⟩`, with the standard basis as `|i⟩_R`.

**Example 1.21** (Purifying a mixed state). The program purifies `diag(3/4, 1/4)` and the state of Example 1.2, traces the ancilla out again, and compares the entanglement entropy of the purification with the von Neumann entropy of the state. For Example 1.2, `|r| = √(0.09 + 0.04 + 0.25) = √0.38 = 0.616441`, so the eigenvalues are `0.808221` and `0.191779`:

@@OUT 1.21@@

Both purifications return their state exactly, and in both cases `S_E(Ψ) = S(ρ)`. The first purification is `√(3/4)|00⟩ + √(1/4)|11⟩`, with entropy 0.5623351 nats, the value of Example 1.7, since the eigenvalues are the same.

#### Purifications Differ by a Unitary on the Ancilla

A purification is not unique. Applying any unitary `U_R` to the ancilla changes `|Ψ⟩` but not `Tr_R |Ψ⟩⟨Ψ|`, by the argument of Example 1.16. The converse is the purification form of the HJW theorem: any two purifications of the same `ρ` on the same ancilla are related by a unitary on the ancilla,

    |Ψ_2⟩ = (I ⊗ U_R)|Ψ_1⟩.

The two theorems are one. If the ancilla of `|Ψ⟩ = Σ_j √q_j |φ_j⟩|j⟩_R` is measured in the basis `|j⟩_R`, the system is left in the state `|φ_j⟩` with probability `q_j`: every purification, measured in some basis of the ancilla, hands the system an ensemble. Rotating the ancilla before measuring it changes the ensemble, by exactly the unitary mixing of §1.2.2.

**Example 1.22** (Two purifications differ by a Hadamard on the ancilla). This is THEORY.md's fourth exercise. Purify `diag(3/4, 1/4)` as `|Ψ_1⟩ = √(3/4)|00⟩ + √(1/4)|11⟩` and as `|Ψ_2⟩ = (|a⟩|0⟩ + |b⟩|1⟩)/√2`, with the states of Example 1.11. Expanding `|a⟩` and `|b⟩`,

    |Ψ_2⟩ = (√3/(2√2))|0⟩(|0⟩ + |1⟩) + (1/(2√2))|1⟩(|0⟩ − |1⟩) = √(3/4)|0⟩|+⟩ + √(1/4)|1⟩|−⟩ = (I ⊗ H)|Ψ_1⟩.

The program finds the ancilla unitary without guessing. Writing each purification as a matrix `M` with the system index for rows and the ancilla index for columns, `(I ⊗ U)|Ψ⟩` corresponds to `M Uᵀ`, so `Uᵀ = M_1⁻¹ M_2`:

@@OUT 1.22@@

The unitary is the Hadamard. Measuring the ancilla of `|Ψ_1⟩` in the basis `{|0⟩, |1⟩}` leaves the system in `|0⟩` or `|1⟩` with weights `¾, ¼`; measuring the ancilla of `|Ψ_2⟩` in the same basis leaves it in `|a⟩` or `|b⟩` with weights `½, ½`. The two ensembles of Example 1.11 are two ways of reading one purification.

#### Exercises

**Exercise 1.21.** Purify `I/2`. How entangled is the purification, and is it unique?

<details><summary>Answer</summary>

`|Ψ⟩ = (|00⟩ + |11⟩)/√2`, a Bell state, with `S_E = ln 2`, one bit. Every purification on a qubit ancilla is `(I ⊗ U)` applied to it, and all of them are maximally entangled. Because `I/2` is degenerate, `purify` may use any eigenbasis; the program checks only that its result has Schmidt coefficients `(1/√2, 1/√2)`.

</details>

**Exercise 1.22.** Show that the ancilla of a purification needs at least `rank ρ` dimensions, and that this many suffice.

<details><summary>Answer</summary>

`Tr_R |Ψ⟩⟨Ψ|` has rank equal to the Schmidt rank of `|Ψ⟩`, which is at most `dim H_R`. So `dim H_R ≥ rank ρ`. The construction `Σ_i √p_i |i⟩|i⟩_R` uses only the `i` with `p_i > 0`, so `rank ρ` dimensions suffice. A pure state needs no ancilla at all (a one-dimensional one).

</details>

**Exercise 1.23.** For the purification of Example 1.2's state built by `purify`, find the reduced state of the ancilla, `ρ_R = Tr_A |Ψ⟩⟨Ψ|`. How is it related to `ρ`?

<details><summary>Answer</summary>

`|Ψ⟩ = Σ_i √p_i |i⟩|i⟩_R` has `ρ_R = Σ_i p_i |i⟩_R⟨i|_R`: diagonal in the standard basis of the ancilla, with the eigenvalues of `ρ`. For Example 1.2 these are `(1 ± 0.616441)/2 = 0.808221, 0.191779`. The ancilla has the same spectrum as the system, as the Schmidt decomposition requires, but in its own basis: the ancilla knows how mixed the system is, not which way its Bloch vector points.

</details>

## 1.4 Measurement: Gleason, POVMs and Naimark

Every prediction in this chapter has had the form `Tr(ρA)`, and every measurement has been a projective one: a complete set of orthogonal projectors, one per outcome. This sub chapter asks two structural questions about measurement. Why should probabilities be given by a trace at all? And is a complete set of orthogonal projectors the most general measurement? The first answer is Gleason's theorem, which derives the trace rule from a single assumption. The second is no: the general measurement is a positive-operator-valued measure, and Naimark's theorem shows that it is nothing more exotic than a projective measurement on a larger space.

### 1.4.1 Why the Trace Rule: Gleason's Theorem

A first course postulates the Born rule. Gleason (1957) showed that, for spaces of dimension three or more, the rule is the only one consistent with a natural assumption about how probabilities attach to outcomes.

#### Probability Assignments on Projectors

Each outcome of a projective measurement corresponds to a projector `P`, and a complete measurement is a set of mutually orthogonal projectors that sum to the identity. Suppose a state assigns to every projector a number `μ(P) ∈ [0, 1]`, the probability of that outcome. The one structural requirement is

    Σ_k μ(P_k) = 1     for every set of orthogonal projectors with Σ_k P_k = I.

Such a `μ` is called a *frame function*. The requirement contains a hidden assumption. A given projector `P` belongs to many different complete sets: in three dimensions, the projector onto `ẑ` can be completed by any pair of orthogonal directions in the `x–y` plane. The requirement assigns `P` the same probability whichever completion is measured alongside it. This is **non-contextuality**: the probability of an outcome does not depend on the other outcomes of the measurement that contains it.

Gleason's theorem states that in dimension `d ≥ 3` every frame function has the form

    μ(P) = Tr(ρP)

for a unique density operator `ρ`. The trace rule, and with it the whole structure of density operators, follows from non-contextual additivity alone. The proof is long, but its spirit can be described. Additivity over every basis, together with the many ways in which bases share members in three dimensions, forces `μ` to be continuous, and then a quadratic form in the vector onto which `P` projects. A quadratic form is `⟨ψ|ρ|ψ⟩` for some operator `ρ`, and the constraints `μ ≥ 0` and `μ(I) = 1` make `ρ` a density operator.

A corollary is the Kochen–Specker theorem (Kochen and Specker, 1967). A deterministic hidden-variable theory would assign to each projector the value 0 or 1, outcome absent or present. A function taking only the values 0 and 1 cannot be continuous on the connected set of one-dimensional projectors unless it is constant, and a constant cannot sum to 1 over every basis. So in `d ≥ 3` no non-contextual assignment of definite outcomes exists.

**Example 1.23** (The trace rule is additive; its square is not). The program draws a random qutrit state and 1000 random orthonormal bases of `ℂ³` (seeded), and evaluates two candidate rules on each basis: `μ(P) = Tr(ρP)` and the non-linear `μ(P) = Tr(ρP)²`:

@@OUT 1.23@@

The trace rule sums to 1 on every basis, as Exercise 1.24 proves. The squared rule does not: its sum over a basis wanders between 0.33 and 0.56 and depends on the basis. The lower end is no accident. By the Cauchy–Schwarz inequality, three numbers that sum to 1 have squares that sum to at least `1/3`. Gleason's theorem says that no cleverer non-linear rule does better than this one: in `d ≥ 3` additivity on every basis allows the trace rule and nothing else.

#### Why d = 2 Is Different

In two dimensions the theorem fails. A complete set of orthogonal projectors on `ℂ²` is a pair `{P, I − P}` with `P = (I + n·σ)/2`, a pair of antipodal points on the Bloch sphere. Two different bases share no member. The frame-function requirement therefore says only `μ(P_n) + μ(P_{−n}) = 1`, separately for each axis, and links nothing to anything else. Any function on the sphere with `μ(n) + μ(−n) = 1` is a frame function, and almost none of them have the form `(1 + n·r)/2`.

This is why hidden-variable models of a single qubit exist (Bell, 1966; Kochen and Specker, 1967). One such model is simple enough to write down. The hidden variable is a unit vector `λ`. A state with Bloch vector `m` (a pure state, `|m| = 1`) is a probability distribution for `λ` over the hemisphere `λ·m ≥ 0`, with density `(λ·m)/π`. A measurement along `n` gives `+` if `λ·n > 0` and `−` otherwise. For each value of `λ` every outcome is predetermined, and the outcomes along `n` and `−n` are always opposite, so each `λ` defines a frame function with values 0 and 1. Averaging over `λ` gives

    P(+ along n) = (1/π) ∫_{λ·m > 0, λ·n > 0} (λ·m) dΩ = (1 + cos θ)/2,

where `θ` is the angle between `m` and `n`. The integral has a pleasant geometric evaluation. The weight `(λ·m) dΩ` is the area element of the projection of the hemisphere onto the disc perpendicular to `m`, which has area `π`. The region where `λ·n < 0` projects onto half of the disc minus half of an ellipse with semi-axes 1 and `cos θ`, of area `(π/2)(1 − cos θ)`. What remains has area `(π/2)(1 + cos θ)`.

**Example 1.24** (A hidden-variable model of one qubit). The program samples 200000 hidden variables with density `(λ·ẑ)/π` (seeded; points uniform on the unit disc, lifted to the upper hemisphere) and counts how often `λ·n > 0` for measurement axes at several angles from `m = ẑ`:

@@OUT 1.24@@

The model reproduces the quantum probabilities `cos²(θ/2) = (1 + cos θ)/2` within the sampling error of about 0.001, and the outcomes along `n` and `−n` are exactly complementary for every sample. One qubit, measured alone, can be described by definite values that exist before measurement. The models fail in three or more dimensions by the Kochen–Specker theorem, and for two separated qubits they fail by Bell's theorem (the quantum mechanics book, §12.4.2). One qubit is the only quantum system too small to be non-classical in this sense.

#### Exercises

**Exercise 1.24.** Show that `μ(P) = Tr(ρP)` is a frame function: it takes values in `[0, 1]` and sums to 1 over every complete set of orthogonal projectors.

<details><summary>Answer</summary>

`Tr(ρP) = Tr(PρP) ≥ 0`, because `PρP` is positive (`⟨φ|PρP|φ⟩ = ⟨Pφ|ρ|Pφ⟩ ≥ 0`). Also `Tr(ρP) = 1 − Tr(ρ(I − P)) ≤ 1`, since `I − P` is a projector too. Additivity is linearity: `Σ_k Tr(ρP_k) = Tr(ρ Σ_k P_k) = Tr ρ = 1`.

</details>

**Exercise 1.25.** The model of Example 1.24 is deterministic for fixed `λ`. Why does it not contradict Gleason's theorem? Could a model like it describe a qutrit?

<details><summary>Answer</summary>

Gleason's theorem holds only for `d ≥ 3`. On a qubit, every basis is an antipodal pair that shares no projector with any other basis, so the value assignment `+` if `λ·n > 0` only has to make the two members of each pair opposite, which it does. For a qutrit the bases interlock: each projector belongs to infinitely many bases. A 0/1 assignment would have to be additive on all of them at once, and the Kochen–Specker theorem shows that this is impossible. Any hidden-variable model of a qutrit must be contextual: the value it assigns to `P` must depend on the rest of the measurement.

</details>

### 1.4.2 POVMs and the Trine

A projective measurement on a qubit has at most two outcomes. Yet a measurement with three outcomes on a qubit is easy to imagine: couple the qubit to a second system, measure the pair, and record one of three results. Such measurements are described by positive operators that need not be projectors.

#### Positive-Operator-Valued Measures

A **positive-operator-valued measure** (POVM) is a set of operators `E_k`, one per outcome, with

    E_k ≥ 0,     Σ_k E_k = I,     p_k = Tr(ρE_k).

Positivity makes every probability non-negative, and completeness makes them sum to 1 for every state. The `E_k` are called the *effects* or *POVM elements*. They need not be projectors (`E_k² ≠ E_k` is allowed), they need not be orthogonal, and there may be more of them than the dimension of the space. A projective measurement is the special case in which the `E_k` are orthogonal projectors. The POVM elements give the probabilities only; the state after the measurement depends on how the measurement is carried out, and is described by operators `M_k` with `E_k = M_k†M_k` (Nielsen and Chuang, 2000).

Why bother? Because measurements that real apparatus performs are often of this kind: a photodetector with efficiency below one, a measurement along an axis that is itself uncertain, a measurement that discriminates among more states than the dimension. And because, as Example 1.29 shows, a POVM can extract more information than any projective measurement can.

The canonical example is the **trine** POVM on a qubit. Take the three states

    |ψ_k⟩ = cos(θ_k/2)|0⟩ + sin(θ_k/2)|1⟩,     θ_k = 2πk/3,   k = 0, 1, 2,

whose Bloch vectors `n_k = (sin θ_k, 0, cos θ_k)` lie 120° apart on the `x–z` great circle, like the three spokes of a Mercedes star. Define `E_k = (2/3)|ψ_k⟩⟨ψ_k|`. With `|ψ_k⟩⟨ψ_k| = (I + n_k·σ)/2` and `Σ_k n_k = 0` (three unit vectors at 120° sum to zero),

    Σ_k E_k = (2/3)·(3I + (Σ_k n_k)·σ)/2 = I.

The probabilities in a state with Bloch vector `r` are

    p_k = (2/3)·Tr(ρ(I + n_k·σ))/2 = (1 + r·n_k)/3.

The module builds the three states in `trine_states`, the POVM in `trine_povm`, and evaluates `Tr(ρE_k)` in `povm_probabilities`, which accepts a vector or a density matrix.

**Example 1.25** (The trine POVM). The program checks completeness, prints the eigenvalues and Bloch directions of the three elements, and evaluates the probabilities for `|0⟩ = |ψ_0⟩` and for `I/2`. For `|0⟩`, `r = ẑ` and `r·n_k = cos θ_k = 1, −½, −½`, so `p = (2/3, 1/6, 1/6)`:

@@OUT 1.25@@

Each element has eigenvalues `0` and `2/3`: it is two thirds of a projector, not a projector. The trine does not answer "is the state `|ψ_k⟩`?" with certainty even when it is: the input `|ψ_0⟩` gives outcome 0 only two times in three. The maximally mixed state gives each outcome a third of the time, as symmetry demands.

#### More Outcomes Than Dimensions

A projective measurement on `ℂ^d` has at most `d` outcomes with non-zero projectors, because orthogonal projectors have orthogonal ranges whose dimensions add up to `d`. The trine has three outcomes on `ℂ²`. That alone proves it is not a projective measurement, and it is not a projective measurement in disguise either: no relabelling or grouping of the outcomes of a projective qubit measurement can reproduce the probabilities `(1 + r·n_k)/3` for every `r` (Exercise 1.27).

**Example 1.26** (Three outcomes on the state |+⟩). This is THEORY.md's fifth exercise. For `|+⟩`, `r = x̂` and `r·n_k = sin θ_k = 0, √3/2, −√3/2`, so `p_k = (1 + sin θ_k)/3 = 1/3, 0.622008, 0.044658`. The program also checks the general formula for two mixed inputs:

@@OUT 1.26@@

The state `|+⟩` is close to outcome 1 (its Bloch vector is 30° from `n_1`) and nearly opposite to outcome 2 (150° from `n_2`), and the probabilities reflect those angles. The input `r = (0, 0.8, 0)` is perpendicular to the whole `x–z` plane, so `r·n_k = 0` for all three outcomes, and the trine learns nothing about it: it is blind to the `y` component of the Bloch vector. The notebook plots the three probabilities as an input runs around the `x–z` circle.

#### The Anti-Trine

Replacing each trine state by its orthogonal partner gives a second POVM, the **anti-trine**,

    E_k^⊥ = (2/3)|ψ_k^⊥⟩⟨ψ_k^⊥| = (2/3)(I − n_k·σ)/2,

which is complete for the same reason. It has a striking property: `⟨ψ_k|E_k^⊥|ψ_k⟩ = 0`, so outcome `k` *never* occurs when the input is `|ψ_k⟩`. The trine guesses which state was sent; the anti-trine rules one out. Its probabilities on a general state are `(1 − r·n_k)/3`.

**Example 1.27** (The anti-trine never fires on its own state). The program builds the anti-trine with `trine_povm(anti=True)` and prints the conditional probabilities `p(k|j) = ⟨ψ_j|E_k|ψ_j⟩` for both POVMs:

@@OUT 1.27@@

The trine's table has `2/3` on the diagonal and `1/6` off it. The anti-trine's has `0` on the diagonal and `½` off it. These two tables are the channels whose information content Example 1.29 compares. A table that looks less informative at first sight, never naming the right state, turns out to be the better one: certainty about what the state is *not* is worth more here than a two-in-three guess about what it is.

#### Exercises

**Exercise 1.26.** The tetrahedron POVM has four elements `E_k = ½|ψ_k⟩⟨ψ_k|` whose Bloch vectors `n_k` point to the corners of a regular tetrahedron, `n_0 = ẑ`, `n_1 = (2√2/3, 0, −1/3)`, `n_2 = (−√2/3, √(2/3), −1/3)`, `n_3 = (−√2/3, −√(2/3), −1/3)`. Show that it is complete and find its probabilities for `|0⟩`.

<details><summary>Answer</summary>

`Σ E_k = ½ Σ (I + n_k·σ)/2 = I + (Σ n_k)·σ/4 = I`, because the four corners of a regular tetrahedron centred at the origin sum to zero (check: the `z` components give `1 − 3·(1/3) = 0`, and the `x` and `y` components cancel). The probabilities are `p_k = (1 + r·n_k)/4`. For `|0⟩`, `r·n_k = 1, −1/3, −1/3, −1/3`, so `p = (½, 1/6, 1/6, 1/6)`. This POVM is *informationally complete*: the four probabilities determine `r` uniquely, so one measurement repeated on many copies suffices for tomography.

</details>

**Exercise 1.27.** Show that no projective measurement on a qubit, with any grouping or relabelling of outcomes, can reproduce the trine's probabilities for every input.

<details><summary>Answer</summary>

A projective qubit measurement has at most two non-trivial outcomes, `P = (I + m·σ)/2` and `I − P`, with probabilities `(1 ± r·m)/2`. Any rule that turns its result into one of three labels, possibly at random, gives each label a probability of the form `α + β r·m`: all three depend on `r` only through the single number `r·m`. Two inputs with the same `r·m` therefore get the same three probabilities. The trine's probabilities `(1 + r·n_k)/3` determine the whole `x–z` component of `r`, because the `n_k` span the `x–z` plane. Now pick two different unit vectors `r ≠ r′` in the `x–z` plane with `r·m = r′·m`; they exist for every `m` (if `m = ±ŷ`, every vector of the plane has `r·m = 0`; otherwise reflect `r` across the projection of `m` on the plane). The trine distinguishes them and the projective measurement cannot, so no such rule works.

</details>

**Exercise 1.28.** Find the trine probabilities for the input `|1⟩`. Which outcome never occurs, and why?

<details><summary>Answer</summary>

`r = −ẑ`, so `p_k = (1 − cos θ_k)/3 = 0, ½, ½`. Outcome 0 never occurs because `|1⟩` is orthogonal to `|ψ_0⟩ = |0⟩`, and `E_0 ∝ |0⟩⟨0|`. On the Bloch sphere, `−ẑ` is antipodal to `n_0`.

</details>

### 1.4.3 Naimark Dilation and Information

POVMs look like a generalization of quantum measurement. Naimark's theorem shows that they are the ordinary kind seen from a smaller space, and information theory shows that they are needed.

#### Every POVM Is a Projective Measurement Somewhere Bigger

Naimark's theorem says that every POVM on `H` is a projective measurement on a larger space into which `H` is embedded. For rank-one elements `E_k = |e_k⟩⟨e_k|` (unnormalized vectors `|e_k⟩`; for the trine, `|e_k⟩ = √(2/3)|ψ_k⟩`) the construction takes one line. With `n` outcomes, define the map from `H` into `ℂⁿ`

    V = Σ_k |k⟩⟨e_k|,     V†V = Σ_k |e_k⟩⟨e_k| = Σ_k E_k = I.

The condition `V†V = I` says that `V` preserves inner products: it is an **isometry**, a length-preserving embedding of the small space into the large one. Measure the standard basis `{|k⟩⟨k|}` of `ℂⁿ` on the embedded state `V|ψ⟩`. The probability of outcome `k` is

    |⟨k|V|ψ⟩|² = |⟨e_k|ψ⟩|² = ⟨ψ|E_k|ψ⟩,

exactly the POVM probability. The POVM's non-orthogonal elements are the shadows, in `H`, of orthogonal projectors in `ℂⁿ`. The image of a set of orthonormal axes of a room, projected onto a plane, is a set of non-orthogonal vectors in the plane; Naimark's theorem runs the projection backwards.

A physical isometry is realized by a unitary on the large space, applied to the state padded with zeros. In the trine's case the qubit is embedded in a qutrit, as the first two levels of a three-level system, `(ψ_0, ψ_1, 0)`, and a unitary `U` on `ℂ³` whose first two columns are `V` maps it to `V|ψ⟩`. The module's `naimark_isometry` builds `V` row by row from the top eigenvector of each `E_k`, and `complete_to_unitary` adds orthonormal columns by a QR factorization:

```python
def complete_to_unitary(isometry):
    v = np.asarray(isometry, dtype=complex)
    n, d = v.shape
    q, _ = np.linalg.qr(np.hstack([v, np.eye(n)]))
    u = q[:, :n].copy()
    u[:, :d] = v
    return u
```

The QR factorization orthonormalizes the columns of `[V, I]` in order. The first `d` columns of `q` span the same space as `V`, and the next `n − d` are orthonormal to them, so replacing the first `d` columns by `V` itself leaves a unitary.

**Example 1.28** (Naimark dilation of the trine). The program builds `V` and `U`, prints the rows of `V` with each row's arbitrary eigenvector phase removed, and compares the POVM probabilities with the projective probabilities of `U(ψ, 0)` for two inputs:

@@OUT 1.28@@

`V` is `3 × 2` and an isometry; `U` is unitary; and the rows of `V` are `√(2/3)⟨ψ_k|`, the vectors `(√(2/3), 0)`, `(1/√6, 1/√2)` and `(−1/√6, 1/√2)`. Its two columns are orthonormal vectors in `ℂ³` even though its three rows are not orthogonal in `ℂ²`. The two ways of computing the probabilities agree to rounding. In a laboratory the third level might be a third path of a photon or a third atomic level, and the unitary a network of beam splitters or a sequence of laser pulses.

#### How Much Can a Measurement Learn?

Suppose Alice sends one of the three trine states, each with probability ⅓, and Bob measures. How much does he learn? The answer is the **mutual information** between Alice's label `X` and Bob's outcome `Y` (the computational-physics book, §9.1.2):

    I(X;Y) = H(Y) − H(Y|X),

the entropy of Bob's outcomes minus the entropy that remains when Alice's label is known. It is measured in bits. The module's `povm_mutual_information` computes it from the priors, the states and the POVM.

The quantum limit is the **Holevo bound** (Holevo, 1973). For any measurement on an ensemble `{p_x, ρ_x}`,

    I(X;Y) ≤ χ = S(ρ̄) − Σ_x p_x S(ρ_x),     ρ̄ = Σ_x p_x ρ_x.

For pure states the second term vanishes and `χ = S(ρ̄)`. A qubit has `S ≤ 1` bit, so one qubit can never convey more than one bit to a receiver who measures it, however many states the sender uses. The largest `I(X;Y)` over all measurements is the *accessible information*; it can lie strictly below `χ`.

**Example 1.29** (How much a measurement learns about the trine). This is THEORY.md's sixth exercise. The average state is `ρ̄ = Σ_k (1/3)(I + n_k·σ)/2 = I/2`, so `χ = 1` bit. For the trine POVM, the conditional table of Example 1.27 has rows `(2/3, 1/6, 1/6)` up to order. Bob's outcomes are uniform, so `H(Y) = log₂ 3`, and `H(Y|X) = H(2/3, 1/6, 1/6) = (2/3) log₂(3/2) + (1/3) log₂ 6`. Writing `log₂(3/2) = log₂ 3 − 1` and `log₂ 6 = log₂ 3 + 1`, the `log₂ 3` terms cancel and

    I = log₂ 3 − (2/3)(log₂ 3 − 1) − (1/3)(log₂ 3 + 1) = 2/3 − 1/3 = 1/3 bit,

exactly. For the anti-trine the rows are `(0, ½, ½)` up to order, so `H(Y|X) = 1` bit, the outcomes are still uniform, and `I = log₂ 3 − 1 = log₂(3/2) = 0.5849625` bit:

@@OUT 1.29@@

The anti-trine learns 75% more than the trine, and it is known to be the optimal measurement for this ensemble: `log₂(3/2)` is the accessible information of the trine states. Even the optimum stays well below the Holevo bound of one bit. The reason is that the three states are not orthogonal: no measurement can tell them apart reliably, and the best one can do is eliminate one of the three. The last line of the output answers a natural question: how well does the best *projective* measurement do? The program scans measurement axes over the sphere. The best axis is one of the trine directions `±n_k`, say `n_0`. State 0 then gives `+` with certainty and states 1 and 2 give `+` with probability `(1 − ½)/2 = ¼`, so the outcomes are equally likely overall, `H(Y) = 1`, and `I = 1 − (2/3) h(¼) = 0.459148` bit, where `h(¼) = 0.811278` is the binary entropy. A two-outcome measurement cannot match the three-outcome anti-trine. The trine ensemble is one of the cleanest cases in which a POVM is genuinely needed.

#### Exercises

**Exercise 1.29.** Show that the Naimark isometry of a rank-one POVM with `n` outcomes on `ℂ^d` needs `n ≥ d`. What are the dimensions of `V` for the tetrahedron POVM of Exercise 1.26?

<details><summary>Answer</summary>

`V†V = I_d` means that the `d` columns of the `n × d` matrix `V` are orthonormal vectors in `ℂⁿ`, which requires `n ≥ d`. Equivalently, `Σ_k E_k = I_d` with rank-one `E_k` needs at least `d` terms to reach rank `d`. For the tetrahedron, `n = 4` and `d = 2`, so `V` is `4 × 2`, and the dilation is a projective measurement on `ℂ⁴`, for example on two qubits.

</details>

**Exercise 1.30.** Compute the Holevo quantity `χ` for the ensemble `{|0⟩, |+⟩}` with weights ½ each. Compare it with the one bit that two orthogonal states would carry.

<details><summary>Answer</summary>

`ρ̄` is the midpoint of the chord of Example 1.8, with `|r| = 1/√2` and eigenvalues `(1 ± 1/√2)/2 = 0.853553, 0.146447`. So `χ = S(ρ̄) = 0.600876` bit, the same number as `S_E` at `θ = π/8` in Example 1.19, because the spectra are the same. Non-orthogonal states carry less than a bit: the more they overlap, the closer `ρ̄` is to pure and the smaller `χ`.

</details>

**Exercise 1.31.** Alice uses the three trine states to send one of three messages, `log₂ 3 = 1.585` bits per qubit if the messages could be read perfectly. Explain, using the Holevo bound and Example 1.27, why Bob cannot read them perfectly with any measurement.

<details><summary>Answer</summary>

Perfect reading would give `I(X;Y) = H(X) = log₂ 3 = 1.585` bits, but the Holevo bound caps `I(X;Y)` at `χ = S(I/2) = 1` bit. Directly: perfect discrimination would need three POVM elements with `⟨ψ_j|E_k|ψ_j⟩ = δ_jk`, and for pure states this forces the elements to be orthogonal projectors onto the three states, which would have to be mutually orthogonal; three mutually orthogonal states do not fit in `ℂ²`. The best Bob can do is the anti-trine of Example 1.27, which rules out one message with certainty and leaves him guessing between the other two.

</details>

## Further reading

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- L. E. Ballentine, *Quantum Mechanics: A Modern Development*, World Scientific, 1998.
- A. Peres, *Quantum Theory: Concepts and Methods*, Kluwer Academic Publishers, 1993.
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press, 2000.
- A. M. Gleason, *Measures on the closed subspaces of a Hilbert space*, Journal of Mathematics and Mechanics, 1957.
- L. P. Hughston, R. Jozsa and W. K. Wootters, *A complete classification of quantum ensembles having a given density matrix*, Physics Letters A, 1993.
- A. Peres, *Separability criterion for density matrices*, Physical Review Letters, 1996.
- D. N. Page, *Average entropy of a subsystem*, Physical Review Letters, 1993.
- A. S. Holevo, *Bounds for the quantity of information transmitted by a quantum communication channel*, Problems of Information Transmission, 1973.
