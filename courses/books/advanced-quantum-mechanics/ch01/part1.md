# Chapter 1 — Density Operators and the Structure of Quantum Theory

A first course describes a quantum system by a state vector `|ψ⟩`. That is complete for a single, carefully prepared particle, but it does not reach far enough. A beam of silver atoms from an oven, one electron of a pair whose partner has flown away, a qubit in a noisy laboratory: none of these has a state vector. Each is described by a *density operator* `ρ`, which holds both the quantum uncertainty built into `|ψ⟩` and the ordinary, classical uncertainty about which `|ψ⟩` was prepared. Density operators are the language of statistical mechanics, of open systems and decoherence ([Chapter 10](10-open-systems.md)), and of quantum information ([Chapter 11](11-quantum-information.md)).

Four questions organize the chapter. What is a quantum state, once we allow for ignorance? Sub chapter 1.1 answers that it is a positive operator of unit trace, measures how mixed it is, and draws the states of a qubit as a ball. How much does `ρ` remember about how it was made? Sub chapter 1.2 shows that many different ensembles give the same `ρ`, and that no experiment can tell them apart. What is the state of a part of a larger system? Sub chapter 1.3 introduces the partial trace, the Schmidt decomposition and purification, and finds that mixedness and entanglement are two faces of one thing. What is a measurement? Sub chapter 1.4 explains why probabilities have the form `Tr(ρA)` (Gleason's theorem), generalizes projective measurements to positive-operator-valued measures, and shows that these are projective measurements on a larger space (Naimark's theorem).

Afterwards you will be able to build and test density operators, compute purity, entropy and Bloch vectors, find Schmidt forms and entanglement entropies, purify a mixed state, test a two-qubit state for entanglement with the partial transpose, and analyse a POVM and the information it extracts. Every computation runs through the course module `aqm.py`; the program `book/examples/ch01.py` reproduces every number below, and the notebook `notebooks/ch01-density-operators.ipynb` draws the pictures described here in words. The prerequisites are Dirac notation (the quantum mechanics book, §7.1 and §7.2), the Bloch sphere (the quantum mechanics book, §8.3) and the first look at entanglement (the quantum mechanics book, §12.3). All quantities are dimensionless; entropies are in nats (natural logarithms) unless bits are stated.

## 1.1 States as Operators

A state vector carries information that no experiment can see, the global phase, and it cannot carry information that every real experiment has, the experimenter's ignorance. Replacing the vector by an operator fixes both defects.

### 1.1.1 From State Vectors to Density Operators

The construction starts with one pure state and then admits classical uncertainty about which pure state is present.

#### The Global Phase and the Projector

The vectors `|ψ⟩` and `e^{iα}|ψ⟩` describe the same physics: in every prediction, `|⟨φ|ψ⟩|²` or `⟨ψ|A|ψ⟩`, the phase appears once as `e^{iα}` and once as `e^{−iα}`. A state is therefore a *ray* rather than a vector (the quantum mechanics book, §7.1.1). The projector

    ρ = |ψ⟩⟨ψ|,    ⟨ψ|ψ⟩ = 1,

represents the ray without ambiguity, since the phases of ket and bra cancel. It also gives every prediction. Inserting a complete basis `Σ_n |n⟩⟨n| = I`,

    ⟨ψ|A|ψ⟩ = Σ_n ⟨ψ|A|n⟩⟨n|ψ⟩ = Σ_n ⟨n|ψ⟩⟨ψ|A|n⟩ = Tr(ρA),

and the probability of finding `|φ⟩` is `Tr(ρP_φ)` with `P_φ = |φ⟩⟨φ|`. Nothing physical is lost, and the useless phase is gone. The module builds the projector in `pure_density_matrix`:

```python
def pure_density_matrix(psi):
    """ρ = |ψ⟩⟨ψ| for a state vector ψ (normalized here). Dimensionless."""
    psi = np.asarray(psi, dtype=complex)
    psi = psi / np.linalg.norm(psi)
    return np.outer(psi, psi.conj())
```

**Example 1.1** (A global phase drops out of the projector). Take `|ψ⟩ = (|0⟩ + (1 + i)|1⟩)/√3`, normalized because `1 + |1 + i|² = 3`. By hand, `ρ_00 = 1/3`, `ρ_11 = 2/3` and `ρ_01 = ψ_0 ψ_1* = (1 − i)/3`, and the Pauli expectation values are `⟨σ_x⟩ = 2 Re(ψ_0* ψ_1) = 2/3`, `⟨σ_y⟩ = 2 Im(ψ_0* ψ_1) = 2/3` and `⟨σ_z⟩ = |ψ_0|² − |ψ_1|² = −1/3`. The program rebuilds `ρ` after multiplying `ψ` by `e^{0.7i}`, and computes each expectation value from the vector and as `Tr(ρσ)` with the module's `expectation`, which accepts either:

@@OUT 1.1@@

The Bloch vector `(2/3, 2/3, −1/3)` has length 1, as it must for a pure state (§1.1.3).

#### Ensembles and the Trace Rule

Now admit ignorance. A source prepares `|ψ_k⟩` with probability `p_k`; the states need not be orthogonal, and there may be more of them than the dimension. Such a list is an *ensemble*. On each run the system is in one definite pure state, but we do not know which. Averaging the quantum expectation values over the runs,

    ⟨A⟩ = Σ_k p_k ⟨ψ_k|A|ψ_k⟩ = Σ_k p_k Tr(|ψ_k⟩⟨ψ_k| A) = Tr(ρA),

with the **density operator**

    ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|.

To predict every expectation value of every observable we need neither the list of states nor the probabilities, only one matrix. A state with a single term, `ρ = |ψ⟩⟨ψ|`, is *pure*; any other is *mixed*. The module's `ensemble_density_matrix` evaluates the sum.

A pure state is like a single card held face up; a mixed state is a shuffled deck with a known number of copies of each card. Two layers of chance act in a mixed state: the draw from the deck, which is classical, and the quantum measurement of the card drawn. The density operator merges them, so thoroughly, as Sub chapter 1.2 shows, that the composition of the deck cannot be recovered from `ρ`.

**Example 1.2** (An ensemble average two ways). A source emits `|0⟩`, `|+⟩ = (|0⟩ + |1⟩)/√2` and `|+i⟩ = (|0⟩ + i|1⟩)/√2` with probabilities 0.5, 0.3 and 0.2. The three states point along `+z`, `+x` and `+y`, so each Pauli matrix has expectation 1 in one of them and 0 in the other two: `⟨σ_x⟩ = 0.3`, `⟨σ_y⟩ = 0.2`, `⟨σ_z⟩ = 0.5`.

@@OUT 1.2@@

By hand, `ρ_00 = 0.5 + 0.3·½ + 0.2·½ = 0.75`, and `ρ_01` collects `0.3·½` from `|+⟩` and `0.2·(−i/2)` from `|+i⟩`. Five independent real numbers (three states, three weights summing to 1) have been compressed into the three that a 2 × 2 Hermitian matrix of unit trace holds.

#### The Three Defining Properties

Every density operator built from an ensemble satisfies

    ρ† = ρ,     ρ ≥ 0,     Tr ρ = 1.

Hermiticity holds because each projector is Hermitian and the weights are real; it makes every `Tr(ρA)` real. Positivity, `⟨φ|ρ|φ⟩ ≥ 0` for every `|φ⟩` (equivalently, no negative eigenvalue), holds because `⟨φ|ρ|φ⟩ = Σ_k p_k |⟨φ|ψ_k⟩|²`; it makes every probability non-negative. Unit trace holds because the weights sum to 1; it makes the probabilities of a complete set of outcomes sum to 1.

The converse is the important direction: *every* operator with these properties is a state. Its spectral decomposition `ρ = Σ_i λ_i |i⟩⟨i|` (the quantum mechanics book, §7.2.2) has `λ_i ≥ 0` and `Σ λ_i = 1`, so it is itself an ensemble. The three properties therefore *define* the quantum states. A state is pure if and only if `ρ² = ρ`: a projector squares to itself, and conversely `ρ² = ρ` forces each eigenvalue to be 0 or 1, with unit trace leaving exactly one equal to 1. The module's `is_density_matrix` tests the three properties with a tolerance for rounding.

**Example 1.3** (Which matrices are states?). Four candidates: the matrix of Example 1.2; the Hermitian `[[0.5, 0.6], [0.6, 0.5]]`, with eigenvalues `0.5 ± 0.6`; the non-Hermitian `[[0.5, 0.5], [−0.5, 0.5]]`; and `diag(0.6, 0.5)`, of trace 1.1. The table shows the real part of the smallest eigenvalue, and the last line tests `ρ² = ρ`:

@@OUT 1.3@@

Each failed candidate breaks one property. The second looks innocent, with positive entries and unit trace, yet it assigns the probability `⟨−|ρ|−⟩ = 0.5 − 0.6 = −0.1` to `|−⟩ = (|0⟩ − |1⟩)/√2`: positive entries do not make a positive operator. Example 1.2's state is mixed. For any qubit `ρ² − ρ = −(det ρ) I`, by the Cayley–Hamilton theorem, and here `det ρ = 0.1875 − 0.0325 = 0.155`.

#### Exercises

**Exercise 1.1.** Show directly from `ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|` that `ρ ≥ 0`, and explain why the eigenvalues of `ρ` lie in `[0, 1]`.

<details><summary>Answer</summary>

`⟨φ|ρ|φ⟩ = Σ_k p_k ⟨φ|ψ_k⟩⟨ψ_k|φ⟩ = Σ_k p_k |⟨φ|ψ_k⟩|² ≥ 0`. For a normalized eigenvector `|i⟩`, `λ_i = ⟨i|ρ|i⟩ ≥ 0`. The eigenvalues are non-negative and sum to `Tr ρ = 1`, so none exceeds 1.

</details>

**Exercise 1.2.** Is `ρ = [[0.7, 0.3i], [−0.3i, 0.3]]` a state? Find its eigenvalues and `Tr ρ²`. Is it pure?

<details><summary>Answer</summary>

It is Hermitian (`ρ_10 = ρ_01* = −0.3i`) with unit trace. Its eigenvalues are `(1 ± √((ρ_00 − ρ_11)² + 4|ρ_01|²))/2 = (1 ± √0.52)/2 = (1 ± 0.721110)/2`, that is `0.860555` and `0.139445`. Both are positive, so it is a state. `Tr ρ² = Σ |ρ_ij|² = 0.49 + 3·0.09 = 0.76 < 1`, so it is mixed. In the language of §1.1.3 its Bloch vector is `(0, −0.6, 0.4)`, of length `0.721110`.

</details>

### 1.1.2 Measuring Mixedness: Purity and Entropy

Between a pure state and the completely random state lies a continuum. Two numbers place a state on it. Both depend only on the eigenvalues of `ρ`, so neither changes under a change of basis `ρ → UρU†`.

#### Purity

The **purity** is

    Tr ρ² = Σ_i λ_i² = Σ_ij |ρ_ij|².

Since `0 ≤ λ_i ≤ 1`, `λ_i² ≤ λ_i` and so `Tr ρ² ≤ 1`, with equality only for a pure state. The Cauchy–Schwarz inequality `(Σ λ_i)² ≤ d Σ λ_i²` gives `Tr ρ² ≥ 1/d`, with equality for `ρ = I/d`, the **maximally mixed** state, which gives every outcome of every measurement the probability `1/d`. The purity is the probability that two independent copies, measured in the eigenbasis of `ρ`, agree: high for a peaked spectrum, low for a flat one. Its practical advantage is that it is a polynomial in `ρ`: it can be measured on two copies of a state without reconstructing `ρ`.

**Example 1.4** (Purity from pure to maximally mixed). The program computes the purity of `I/d` for `d = 2, 3, 4`, and of a random pure and a random mixed state in `d = 4`, by all three formulas. The mixed state is `ρ = GG†/Tr(GG†)` with `G` a seeded random complex matrix, a standard way to produce a positive matrix:

@@OUT 1.4@@

The three formulas agree, and every value lies in `[1/d, 1]`.

#### Von Neumann Entropy

The **von Neumann entropy** is

    S(ρ) = −Tr ρ ln ρ = −Σ_i λ_i ln λ_i,     0 ln 0 = 0,

the Shannon entropy of the eigenvalue distribution (the computational-physics book, §9.1.1). It runs from 0 for a pure state to `ln d` for `I/d` (Exercise 1.3). Dividing by `ln 2` gives bits; a maximally mixed qubit carries exactly one bit, as much as a fair coin. Why the eigenvalues, and not the diagonal of `ρ` in some other basis? The diagonal in any basis is a probability distribution at least as spread out as the spectrum (a theorem of Schur on Hermitian matrices), so its Shannon entropy is at least `S(ρ)`. The von Neumann entropy is the ignorance that remains after the best choice of measurement basis. The module's `von_neumann_entropy` diagonalizes `ρ` and drops eigenvalues below `10⁻¹⁵`, so that rounding cannot produce the logarithm of a tiny negative number.

For a qubit, purity and entropy carry the same information, since one eigenvalue fixes the other. In higher dimensions they differ: the spectra `(½, ½, 0)` and `(2/3, 1/6, 1/6)` both have purity ½, but entropies `ln 2 = 0.693` and `0.868` nats. The purity weights the largest eigenvalues; the entropy counts the effective number of occupied states, `e^S`. Over a product `ρ_A ⊗ ρ_B` the purity multiplies and the entropy adds.

**Example 1.5** (Von Neumann entropy in nats and bits). The entropy of `I/d` is `ln d`; that of `diag(0.9, 0.1)` is `0.094824 + 0.230259 = 0.325083` nats; a pure state has none:

@@OUT 1.5@@

Two maximally mixed qubits (`I/4`) are as random as two fair coins. The 90/10 state carries less than half a bit, because one outcome dominates.

#### Exercises

**Exercise 1.3.** Prove `S(ρ) ≤ ln d` from Gibbs' inequality `Σ p_i ln(p_i/q_i) ≥ 0` (the computational-physics book, §9.2.1).

<details><summary>Answer</summary>

Take `p_i = λ_i` and the uniform `q_i = 1/d`. Then `0 ≤ Σ λ_i ln(λ_i d) = −S(ρ) + ln d`. Equality requires `p = q`, that is `ρ = I/d`.

</details>

**Exercise 1.4.** Show that `−ln Tr ρ² ≤ S(ρ)`, and check it for the qubit with eigenvalues `0.75, 0.25`.

<details><summary>Answer</summary>

`ln` is concave, so Jensen's inequality with weights `λ_i` and values `λ_i` gives `ln(Σ λ_i λ_i) ≥ Σ λ_i ln λ_i`, that is `ln Tr ρ² ≥ −S`. The left side of the claim is the Rényi entropy of order 2. For the example, `Tr ρ² = 0.5625 + 0.0625 = 0.625`, and `−ln 0.625 = 0.470004 ≤ S = 0.562335`.

</details>

### 1.1.3 The Bloch Ball

For one qubit the whole set of states can be drawn.

#### Bloch Vector and Eigenvalues

The matrices `I, σ_x, σ_y, σ_z` are a basis of the 2 × 2 matrices, with `Tr(σ_a σ_b) = 2δ_ab` and `Tr σ_a = 0` (the quantum mechanics book, §8.2.1). A Hermitian matrix of unit trace is therefore

    ρ = (I + r·σ)/2,     r = Tr(ρσ) = (⟨σ_x⟩, ⟨σ_y⟩, ⟨σ_z⟩),

with a real **Bloch vector** `r`. Hermiticity and trace are built in; positivity constrains `|r|`. Because `(r·σ)² = |r|² I`, the matrix `r·σ` has eigenvalues `±|r|`, and

    eigenvalues of ρ = (1 ± |r|)/2.

So `ρ ≥ 0` if and only if `|r| ≤ 1`: the qubit states fill the unit **Bloch ball**. The pure states, with eigenvalues 1 and 0, form the surface, the Bloch sphere of the quantum mechanics book, §8.3.1; `I/2` is the centre. Both measures of mixedness depend only on the depth: `Tr ρ² = (1 + |r|²)/2`, and `S` is the binary entropy of `(1 + |r|)/2`. The module converts with `bloch_vector` and `density_from_bloch`, and the notebook plots both measures along a radius.

**Example 1.6** (A qubit with Bloch vector (0.3, 0, 0.4)). This is THEORY.md's first exercise. `|r| = √(0.09 + 0.16) = 0.5`, so the purity is `(1 + 0.25)/2 = 0.625`, the eigenvalues are `(1 ± 0.5)/2 = 0.75, 0.25`, and `S = 0.215762 + 0.346574 = 0.5623351` nats:

@@OUT 1.6@@

The state sits halfway between centre and surface, a little less random than a fair coin. The direction of `r` does not enter these numbers; it says only which axis, here `r̂ = (0.6, 0, 0.8)`, gives the most predictable outcome, with probability `(1 + |r|)/2 = 0.75` for `+`.

#### Convexity: Mixtures Are Chords

The Bloch vector is linear in `ρ`: if `ρ = wρ_1 + (1 − w)ρ_2` then `r = wr_1 + (1 − w)r_2`. A mixture of two states lies on the straight chord between them, nearer the one with the larger weight, like the balance point of a lever. The state space is therefore **convex**. A point of a convex set that is not a mixture of two other points is *extreme*; in the Bloch ball the extreme points are the surface, the pure states. An interior point lies on many chords and is a mixture in many ways, which is the geometric root of Sub chapter 1.2. In every dimension the states form a convex set whose extreme points are the pure states (Exercise 1.6), but for `d ≥ 3` the set is not a ball.

**Example 1.7** (Mixtures lie on chords). Mix `|0⟩` (Bloch vector `ẑ`) and `|+⟩` (Bloch vector `x̂`) with weights `1 − w` and `w`:

@@OUT 1.7@@

The chord passes closest to the centre at its midpoint, at depth `1/√2 = 0.707107`, where the mixture is most mixed. The eigenvalues follow `(1 ± |r|)/2` everywhere, and the chord never leaves the ball.

#### Exercises

**Exercise 1.5.** `density_from_bloch` accepts any vector. Feed it `r = (0.6, 0.6, 0.6)`. Is the result a state?

<details><summary>Answer</summary>

`|r| = √1.08 = 1.039230 > 1`, so the smaller eigenvalue is `(1 − 1.039230)/2 = −0.019615` and `is_density_matrix` returns False. The matrix would give the negative probability `−0.019615` to the pure state along `−r̂`.

</details>

**Exercise 1.6.** Show that a pure state cannot be written as `wρ_1 + (1 − w)ρ_2` with `0 < w < 1` unless `ρ_1 = ρ_2 = |ψ⟩⟨ψ|`. Thus pure states are extreme points in every dimension.

<details><summary>Answer</summary>

Let `|ψ⟩⟨ψ| = wρ_1 + (1 − w)ρ_2` and take `|φ⟩ ⊥ |ψ⟩`. Then `0 = w⟨φ|ρ_1|φ⟩ + (1 − w)⟨φ|ρ_2|φ⟩`, a sum of non-negative terms, so both vanish. For a positive `ρ_1 = B†B`, `⟨φ|ρ_1|φ⟩ = ‖B|φ⟩‖² = 0` gives `ρ_1|φ⟩ = 0`. So `ρ_1` annihilates the orthogonal complement of `|ψ⟩`, which leaves `ρ_1 = c|ψ⟩⟨ψ|`, and unit trace gives `c = 1`. Likewise for `ρ_2`.

</details>

