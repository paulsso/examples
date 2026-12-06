# Chapter 1 — Density Operators and the Structure of Quantum Theory

A first course describes a quantum system by a state vector `|ψ⟩`. That is complete for a single, carefully prepared particle, but it does not reach far enough. A beam of silver atoms from an oven, one electron of a pair whose partner has flown away, a qubit in a noisy laboratory: none of these has a state vector. Each is described by a *density operator* `ρ`, which holds both the quantum uncertainty built into `|ψ⟩` and the ordinary, classical uncertainty about which `|ψ⟩` was prepared. Density operators are the language of statistical mechanics, of open systems and decoherence ([Chapter 10](10-open-systems.md)), and of quantum information ([Chapter 11](11-quantum-information.md)).

Four questions organize the chapter. What is a quantum state, once we allow for ignorance? [Sub chapter 1.1](01-density-operators.md#11-states-as-operators) answers that it is a positive operator of unit trace, measures how mixed it is, and draws the states of a qubit as a ball. How much does `ρ` remember about how it was made? [Sub chapter 1.2](01-density-operators.md#12-mixtures-ensembles-and-their-ambiguity) shows that many different ensembles give the same `ρ`, and that no experiment can tell them apart. What is the state of a part of a larger system? [Sub chapter 1.3](01-density-operators.md#13-composite-systems-partial-trace-schmidt-and-purification) introduces the partial trace, the Schmidt decomposition and purification, and finds that mixedness and entanglement are two faces of one thing. What is a measurement? [Sub chapter 1.4](01-density-operators.md#14-measurement-gleason-povms-and-naimark) explains why probabilities have the form `Tr(ρA)` (Gleason's theorem), generalizes projective measurements to positive-operator-valued measures, and shows that these are projective measurements on a larger space (Naimark's theorem).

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

```text
--- Example 1.1: A global phase drops out of the projector
psi = (1, 1+i)/sqrt 3; rho_00 = 0.333333, rho_11 = 0.666667, rho_01 = 0.333333 -0.333333i
multiply psi by exp(0.7i): max |rho' - rho| < 1e-14
  <sigma_x>: <psi|s|psi> = +0.666667, Tr(rho s) = +0.666667
  <sigma_y>: <psi|s|psi> = +0.666667, Tr(rho s) = +0.666667
  <sigma_z>: <psi|s|psi> = -0.333333, Tr(rho s) = -0.333333
```

The Bloch vector `(2/3, 2/3, −1/3)` has length 1, as it must for a pure state ([§1.1.3](01-density-operators.md#113-the-bloch-ball)).

#### Ensembles and the Trace Rule

Now admit ignorance. A source prepares `|ψ_k⟩` with probability `p_k`; the states need not be orthogonal, and there may be more of them than the dimension. Such a list is an *ensemble*. On each run the system is in one definite pure state, but we do not know which. Averaging the quantum expectation values over the runs,

    ⟨A⟩ = Σ_k p_k ⟨ψ_k|A|ψ_k⟩ = Σ_k p_k Tr(|ψ_k⟩⟨ψ_k| A) = Tr(ρA),

with the **density operator**

    ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|.

To predict every expectation value of every observable we need neither the list of states nor the probabilities, only one matrix. A state with a single term, `ρ = |ψ⟩⟨ψ|`, is *pure*; any other is *mixed*. The module's `ensemble_density_matrix` evaluates the sum.

A pure state is like a single card held face up; a mixed state is a shuffled deck with a known number of copies of each card. Two layers of chance act in a mixed state: the draw from the deck, which is classical, and the quantum measurement of the card drawn. The density operator merges them, so thoroughly, as [Sub chapter 1.2](01-density-operators.md#12-mixtures-ensembles-and-their-ambiguity) shows, that the composition of the deck cannot be recovered from `ρ`.

**Example 1.2** (An ensemble average two ways). A source emits `|0⟩`, `|+⟩ = (|0⟩ + |1⟩)/√2` and `|+i⟩ = (|0⟩ + i|1⟩)/√2` with probabilities 0.5, 0.3 and 0.2. The three states point along `+z`, `+x` and `+y`, so each Pauli matrix has expectation 1 in one of them and 0 in the other two: `⟨σ_x⟩ = 0.3`, `⟨σ_y⟩ = 0.2`, `⟨σ_z⟩ = 0.5`.

```text
--- Example 1.2: An ensemble average two ways
ensemble {|0>: 0.5, |+>: 0.3, |+i>: 0.2}
rho = [[0.750000, 0.150000-0.100000i], [0.150000+0.100000i, 0.250000]]
  <sigma_x>: sum_k p_k <psi_k|s|psi_k> = 0.300000, Tr(rho s) = 0.300000
  <sigma_y>: sum_k p_k <psi_k|s|psi_k> = 0.200000, Tr(rho s) = 0.200000
  <sigma_z>: sum_k p_k <psi_k|s|psi_k> = 0.500000, Tr(rho s) = 0.500000
```

By hand, `ρ_00 = 0.5 + 0.3·½ + 0.2·½ = 0.75`, and `ρ_01` collects `0.3·½` from `|+⟩` and `0.2·(−i/2)` from `|+i⟩`. Eight independent real numbers (two for each of the three pure states, two for the three weights summing to 1) have been compressed into the three that a 2 × 2 Hermitian matrix of unit trace holds.

#### The Three Defining Properties

Every density operator built from an ensemble satisfies

    ρ† = ρ,     ρ ≥ 0,     Tr ρ = 1.

Hermiticity holds because each projector is Hermitian and the weights are real; it makes every `Tr(ρA)` real. Positivity, `⟨φ|ρ|φ⟩ ≥ 0` for every `|φ⟩` (equivalently, no negative eigenvalue), holds because `⟨φ|ρ|φ⟩ = Σ_k p_k |⟨φ|ψ_k⟩|²`; it makes every probability non-negative. Unit trace holds because the weights sum to 1; it makes the probabilities of a complete set of outcomes sum to 1.

The converse is the important direction: *every* operator with these properties is a state. Its spectral decomposition `ρ = Σ_i λ_i |i⟩⟨i|` (the quantum mechanics book, §7.2.2) has `λ_i ≥ 0` and `Σ λ_i = 1`, so it is itself an ensemble. The three properties therefore *define* the quantum states. A state is pure if and only if `ρ² = ρ`: a projector squares to itself, and conversely `ρ² = ρ` forces each eigenvalue to be 0 or 1, with unit trace leaving exactly one equal to 1. The module's `is_density_matrix` tests the three properties with a tolerance for rounding.

**Example 1.3** (Which matrices are states?). Four candidates: the matrix of Example 1.2; the Hermitian `[[0.5, 0.6], [0.6, 0.5]]`, with eigenvalues `0.5 ± 0.6`; the non-Hermitian `[[0.5, 0.5], [−0.5, 0.5]]`; and `diag(0.6, 0.5)`, of trace 1.1. The table shows the real part of the smallest eigenvalue, and the last line tests `ρ² = ρ`:

```text
--- Example 1.3: Which matrices are states?
candidate                    Hermitian  trace     min eigenvalue  state?
  Example 1.2                True       1.000000  +0.191779       True
  [[0.5, 0.6], [0.6, 0.5]]   True       1.000000  -0.100000       False
  [[0.5, 0.5], [-0.5, 0.5]]  False      1.000000  +0.500000       False
  diag(0.6, 0.5)             True       1.100000  +0.500000       False
pure test rho^2 = rho: Example 1.1 max |rho^2 - rho| < 1e-14, Example 1.2 max |rho^2 - rho| = 0.155000
```

Each failed candidate breaks one property. The second looks innocent, with positive entries and unit trace, yet it assigns the probability `⟨−|ρ|−⟩ = 0.5 − 0.6 = −0.1` to `|−⟩ = (|0⟩ − |1⟩)/√2`: positive entries do not make a positive operator. Example 1.2's state is mixed. For any qubit `ρ² − ρ = −(det ρ) I`, by the Cayley–Hamilton theorem, and here `det ρ = 0.1875 − 0.0325 = 0.155`.

#### Exercises

**Exercise 1.1.** Show directly from `ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|` that `ρ ≥ 0`, and explain why the eigenvalues of `ρ` lie in `[0, 1]`.

<details><summary>Answer</summary>

`⟨φ|ρ|φ⟩ = Σ_k p_k ⟨φ|ψ_k⟩⟨ψ_k|φ⟩ = Σ_k p_k |⟨φ|ψ_k⟩|² ≥ 0`. For a normalized eigenvector `|i⟩`, `λ_i = ⟨i|ρ|i⟩ ≥ 0`. The eigenvalues are non-negative and sum to `Tr ρ = 1`, so none exceeds 1.

</details>

**Exercise 1.2.** Is `ρ = [[0.7, 0.3i], [−0.3i, 0.3]]` a state? Find its eigenvalues and `Tr ρ²`. Is it pure?

<details><summary>Answer</summary>

It is Hermitian (`ρ_10 = ρ_01* = −0.3i`) with unit trace. Its eigenvalues are `(1 ± √((ρ_00 − ρ_11)² + 4|ρ_01|²))/2 = (1 ± √0.52)/2 = (1 ± 0.721110)/2`, that is `0.860555` and `0.139445`. Both are positive, so it is a state. `Tr ρ² = Σ |ρ_ij|² = 0.49 + 3·0.09 = 0.76 < 1`, so it is mixed. In the language of [§1.1.3](01-density-operators.md#113-the-bloch-ball) its Bloch vector is `(0, −0.6, 0.4)`, of length `0.721110`.

</details>

### 1.1.2 Measuring Mixedness: Purity and Entropy

Between a pure state and the completely random state lies a continuum. Two numbers place a state on it. Both depend only on the eigenvalues of `ρ`, so neither changes under a change of basis `ρ → UρU†`.

#### Purity

The **purity** is

    Tr ρ² = Σ_i λ_i² = Σ_ij |ρ_ij|².

Since `0 ≤ λ_i ≤ 1`, `λ_i² ≤ λ_i` and so `Tr ρ² ≤ 1`, with equality only for a pure state. The Cauchy–Schwarz inequality `(Σ λ_i)² ≤ d Σ λ_i²` gives `Tr ρ² ≥ 1/d`, with equality for `ρ = I/d`, the **maximally mixed** state, which gives every outcome of every measurement the probability `1/d`. The purity is the probability that two independent copies, measured in the eigenbasis of `ρ`, agree: high for a peaked spectrum, low for a flat one. Its practical advantage is that it is a polynomial in `ρ`: it can be measured on two copies of a state without reconstructing `ρ`.

**Example 1.4** (Purity from pure to maximally mixed). The program computes the purity of `I/d` for `d = 2, 3, 4`, and of a random pure and a random mixed state in `d = 4`, by all three formulas. The mixed state is `ρ = GG†/Tr(GG†)` with `G` a seeded random complex matrix, a standard way to produce a positive matrix:

```text
--- Example 1.4: Purity from pure to maximally mixed
  I/2: purity 0.500000  (1/d = 0.500000)
  I/3: purity 0.333333  (1/d = 0.333333)
  I/4: purity 0.250000  (1/d = 0.250000)
  random pure state, d = 4: Tr rho^2 = 1.000000, sum lambda^2 = 1.000000, sum |rho_ij|^2 = 1.000000
  random mixed state, d = 4: Tr rho^2 = 0.418893, sum lambda^2 = 0.418893, sum |rho_ij|^2 = 0.418893
```

The three formulas agree, and every value lies in `[1/d, 1]`.

#### Von Neumann Entropy

The **von Neumann entropy** is

    S(ρ) = −Tr ρ ln ρ = −Σ_i λ_i ln λ_i,     0 ln 0 = 0,

the Shannon entropy of the eigenvalue distribution (the computational-physics book, §9.1.1). It runs from 0 for a pure state to `ln d` for `I/d` (Exercise 1.3). Dividing by `ln 2` gives bits; a maximally mixed qubit carries exactly one bit, as much as a fair coin. Why the eigenvalues, and not the diagonal of `ρ` in some other basis? The diagonal in any basis is a probability distribution at least as spread out as the spectrum (a theorem of Schur on Hermitian matrices), so its Shannon entropy is at least `S(ρ)`. The von Neumann entropy is the ignorance that remains after the best choice of measurement basis. The module's `von_neumann_entropy` diagonalizes `ρ` and drops eigenvalues below `10⁻¹⁵`, so that rounding cannot produce the logarithm of a tiny negative number.

For a qubit, purity and entropy carry the same information, since one eigenvalue fixes the other. In higher dimensions they differ: the spectra `(½, ½, 0)` and `(2/3, 1/6, 1/6)` both have purity ½, but entropies `ln 2 = 0.693` and `0.868` nats. The purity weights the largest eigenvalues; the entropy counts the effective number of occupied states, `e^S`. Over a product `ρ_A ⊗ ρ_B` the purity multiplies and the entropy adds.

**Example 1.5** (Von Neumann entropy in nats and bits). The entropy of `I/d` is `ln d`; that of `diag(0.9, 0.1)` is `0.094824 + 0.230259 = 0.325083` nats; a pure state has none:

```text
--- Example 1.5: Von Neumann entropy in nats and bits
  I/2: S = 0.693147 nats = 1.000000 bits  (ln d = 0.693147)
  I/3: S = 1.098612 nats = 1.584963 bits  (ln d = 1.098612)
  I/4: S = 1.386294 nats = 2.000000 bits  (ln d = 1.386294)
  diag(0.9, 0.1): S = 0.325083 nats = 0.468996 bits
  pure state of Example 1.1: S = 0.000000
```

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

**Example 1.6** (A qubit with Bloch vector (0.3, 0, 0.4)). This is Exercise 1 of the course's theory companion. `|r| = √(0.09 + 0.16) = 0.5`, so the purity is `(1 + 0.25)/2 = 0.625`, the eigenvalues are `(1 ± 0.5)/2 = 0.75, 0.25`, and `S = 0.215762 + 0.346574 = 0.5623351` nats:

```text
--- Example 1.6: A qubit with Bloch vector (0.3, 0, 0.4)
|r| = 0.500000, purity 0.625000 = (1 + |r|^2)/2 = 0.625000
eigenvalues [0.750000, 0.250000], S = 0.5623351 nats = 0.8112781 bits
Bloch vector recovered: [0.300000, 0.000000, 0.400000]
```

The state sits halfway between centre and surface, a little less random than a fair coin. The direction of `r` does not enter these numbers; it says only which axis, here `r̂ = (0.6, 0, 0.8)`, gives the most predictable outcome, with probability `(1 + |r|)/2 = 0.75` for `+`.

#### Convexity: Mixtures Are Chords

The Bloch vector is linear in `ρ`: if `ρ = wρ_1 + (1 − w)ρ_2` then `r = wr_1 + (1 − w)r_2`. A mixture of two states lies on the straight chord between them, nearer the one with the larger weight, like the balance point of a lever. The state space is therefore **convex**. A point of a convex set that is not a mixture of two other points is *extreme*; in the Bloch ball the extreme points are the surface, the pure states. An interior point lies on many chords and is a mixture in many ways, which is the geometric root of [Sub chapter 1.2](#12-mixtures-ensembles-and-their-ambiguity). In every dimension the states form a convex set whose extreme points are the pure states (Exercise 1.6), but for `d ≥ 3` the set is not a ball.

**Example 1.7** (Mixtures lie on chords). Mix `|0⟩` (Bloch vector `ẑ`) and `|+⟩` (Bloch vector `x̂`) with weights `1 − w` and `w`:

```text
--- Example 1.7: Mixtures lie on chords
  w    r = (1-w) z + w x          |r|        purity     eigenvalues
  0.00 (0.000000, 0.000000, 1.000000)  1.000000   1.000000   [1.000000, 0.000000]
  0.25 (0.250000, 0.000000, 0.750000)  0.790569   0.812500   [0.895285, 0.104715]
  0.50 (0.500000, 0.000000, 0.500000)  0.707107   0.750000   [0.853553, 0.146447]
  0.75 (0.750000, 0.000000, 0.250000)  0.790569   0.812500   [0.895285, 0.104715]
  1.00 (1.000000, 0.000000, 0.000000)  1.000000   1.000000   [1.000000, 0.000000]
```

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

## 1.2 Mixtures, Ensembles and Their Ambiguity

How much of the ensemble survives in `ρ`? Two lessons run against intuition. A mixture of states differs from a superposition of the same states, even when the two agree on one observable. And one `ρ` comes from infinitely many ensembles that no experiment can distinguish.

### 1.2.1 A Mixture Is Not a Superposition

"Up or down with probability ½ each" can describe two different physical situations. Telling them apart takes a measurement along a second axis.

#### Coherences

Compare the equal mixture of `|0⟩` and `|1⟩` with the superposition `|+⟩ = (|0⟩ + |1⟩)/√2`:

    ρ_mix = ½|0⟩⟨0| + ½|1⟩⟨1| = [[½, 0], [0, ½]],     ρ_sup = |+⟩⟨+| = [[½, ½], [½, ½]].

The diagonals, which are the probabilities of the `σ_z` outcomes, agree. The off-diagonal elements, the **coherences**, differ. They record the definite phase relation between the `|0⟩` and `|1⟩` components that a superposition has and a mixture lacks. Coherences are invisible to a measurement in the basis in which they are written, and they decide everything about measurements in other bases: for a qubit `⟨σ_x⟩ = 2 Re ρ_01` and `⟨σ_y⟩ = −2 Im ρ_01`, so the coherence is the transverse part of the Bloch vector.

In the deck-of-cards picture, the mixture is a deck with equal numbers of "up" and "down" cards. The superposition is a deck of identical cards, each `|+⟩`, that answer the `σ_z` question at random. Ask the `σ_x` question and the first deck still answers at random, while every card of the second answers `+`.

**Example 1.8** (A mixture against a superposition). The statistics along `z` and `x`, with the coherence and the purity:

```text
--- Example 1.8: A mixture against a superposition
                     <sigma_z>   P(+z)      <sigma_x>   P(+x)      rho_01     purity
  mixture |0>,|1>    +0.000000   0.500000   +0.000000   0.500000   0.000000   0.500000
  superposition |+>  +0.000000   0.500000   +1.000000   1.000000   0.500000   1.000000
```

The `z` columns are identical and the `x` columns as different as possible. The quantum mechanics book, §8.3.2, made this comparison for an atomic beam; here the difference sits in one matrix element. In the Bloch ball the mixture is the centre and the superposition the end of the `x` axis.

#### Dephasing Kills Coherences

A qubit whose surroundings respond differently to `|0⟩` and `|1⟩` acquires a random relative phase between its components. Averaging over that phase multiplies the coherence by a factor `λ` with `|λ| ≤ 1` and leaves the populations alone. This is **dephasing**, the simplest form of decoherence ([§10.3.1](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit)). Starting from `|+⟩`,

    ρ(λ) = [[½, λ/2], [λ/2, ½]],     r = (λ, 0, 0),     Tr ρ² = (1 + λ²)/2,

and the Bloch vector shrinks along `x` toward the centre. A picture this book returns to in [Chapter 10](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit) fits: a whisper lost in a crowd. The phase relation is a whisper between the two components, each random kick from the environment one more voice in the crowd; the populations, the loud part of the signal, are still heard perfectly.

**Example 1.9** (Dephasing shrinks the coherence). The off-diagonal elements of `|+⟩⟨+|` are scaled by `λ = 1, 0.6, 0.2, 0`. The eigenvalues are `(1 ± λ)/2`, so the entropy is the binary entropy of `(1 + λ)/2`:

```text
--- Example 1.9: Dephasing shrinks the coherence
  lambda   rho_01     <sigma_x>   purity     S (nats)
  1.0      0.500000   1.000000    1.000000   0.000000
  0.6      0.300000   0.600000    0.680000   0.500402
  0.2      0.100000   0.200000    0.520000   0.673012
  0.0      0.000000   0.000000    0.500000   0.693147
```

At `λ = 0` the superposition has become the mixture of Example 1.8, continuously, with no jump. The `σ_z` statistics never change: an observer who measures only `σ_z` cannot see decoherence happen.

#### Exercises

**Exercise 1.7.** Show that positivity of a qubit density matrix implies `|ρ_01|² ≤ ρ_00 ρ_11`, with equality only for a pure state. Check it for Example 1.2.

<details><summary>Answer</summary>

For a 2 × 2 Hermitian matrix of positive trace, positivity is equivalent to `det ρ = ρ_00 ρ_11 − |ρ_01|² ≥ 0`. The determinant is the product of the eigenvalues; it vanishes only if one eigenvalue is 0, and then the other is 1 and the state is pure. For Example 1.2, `|ρ_01|² = 0.15² + 0.1² = 0.0325 ≤ 0.75 · 0.25 = 0.1875`. A state that is almost certainly `|0⟩` cannot have a large coherence.

</details>

**Exercise 1.8.** Coherences depend on the basis. Show that `I/2` has none in any basis and `|+⟩` has none in the basis `{|+⟩, |−⟩}`. What is basis-independent about the difference between a mixture and a superposition?

<details><summary>Answer</summary>

`U(I/2)U† = I/2` for every unitary `U`, and in the basis `{|+⟩, |−⟩}` the state `|+⟩⟨+|` is `diag(1, 0)`. "Coherent" is a statement relative to a chosen basis. The spectrum is basis-independent: `(1, 0)` for `|+⟩⟨+|` and `(½, ½)` for `I/2`. Purity, entropy and `|r|` express the difference without reference to a basis.

</details>

### 1.2.2 One Density Operator, Many Ensembles

Every prediction is `Tr(ρA)`, so two ensembles with the same `ρ` predict the same statistics for every measurement. This section shows that such ensembles exist, finds all of them, and states the consequence.

#### Two Ensembles for diag(3/4, 1/4)

The ensemble `{|0⟩, |1⟩}` with weights `3/4, 1/4` gives `ρ = diag(3/4, 1/4)`. So do the states

    |a⟩ = (√3|0⟩ + |1⟩)/2,     |b⟩ = (√3|0⟩ − |1⟩)/2,

with weights ½ each. They are not orthogonal, `⟨a|b⟩ = ¾ − ¼ = ½`, and their projectors are

    |a⟩⟨a|, |b⟩⟨b| = ¾|0⟩⟨0| ± (√3/4)(|0⟩⟨1| + |1⟩⟨0|) + ¼|1⟩⟨1|.

In the equal mixture the cross terms cancel and `¾|0⟩⟨0| + ¼|1⟩⟨1|` remains. In the Bloch ball, `|0⟩` and `|1⟩` are the poles and the 3 : 1 mixture is the point `(0, 0, ½)` on the vertical diameter; `|a⟩` and `|b⟩` sit at `(±√3/2, 0, ½)`, the ends of a horizontal chord with the same midpoint. Two chords cross at one point, and that point is the state. The notebook draws them.

**Example 1.10** (Two ensembles, one density operator).

```text
--- Example 1.10: Two ensembles, one density operator
<a|b> = 0.500000; cross terms <0|.|1> of |a><a| and |b><b|: +0.433013, -0.433013
Bloch vectors: |a> [0.866025, 0.000000, 0.500000], |b> [-0.866025, 0.000000, 0.500000], mixture [0.000000, 0.000000, 0.500000]
ensemble 1 rho = diag[0.750000, 0.250000], ensemble 2 rho = diag[0.750000, 0.250000], max |rho1 - rho2| < 1e-14
```

One deck has three "up" cards for every "down" card; the other has equal numbers of two tilted cards. Shuffled, they are the same deck for every purpose.

#### The Hughston–Jozsa–Wootters Theorem

Hughston, Jozsa and Wootters (1993) found all ensembles with a given `ρ`. Carry the weights in unnormalized vectors, `|ψ̃_i⟩ = √p_i |ψ_i⟩`, so that `ρ = Σ_i |ψ̃_i⟩⟨ψ̃_i|`. Two ensembles `{|ψ̃_i⟩}` and `{|φ̃_j⟩}` give the same `ρ` if and only if

    |φ̃_j⟩ = Σ_i u_ji |ψ̃_i⟩

for a unitary matrix `u`, after padding the shorter list with zero vectors. The "if" direction is one line:

    Σ_j |φ̃_j⟩⟨φ̃_j| = Σ_{i,i′} (Σ_j u_ji u_ji′*) |ψ̃_i⟩⟨ψ̃_i′| = Σ_{i,i′} (u†u)_i′i |ψ̃_i⟩⟨ψ̃_i′| = Σ_i |ψ̃_i⟩⟨ψ̃_i|.

Unitarity is exactly what cancels the cross terms. For "only if", expand both lists in the weighted eigenvectors `√λ_k |k⟩` of `ρ`; the condition `Σ_i |ψ̃_i⟩⟨ψ̃_i| = Σ_k λ_k |k⟩⟨k|` says that each coefficient matrix has orthonormal columns, and two such matrices are related by a unitary. The theorem is also a recipe: apply any unitary, and read off the weights `q_j = ⟨φ̃_j|φ̃_j⟩` and states `|φ_j⟩ = |φ̃_j⟩/√q_j`. There are infinitely many ensembles, with any number of members from the rank of `ρ` upward.

**Example 1.11** (Hughston–Jozsa–Wootters: ensembles from a unitary). The Hadamard matrix `H = [[1, 1], [1, −1]]/√2` maps `√(3/4)|0⟩, √(1/4)|1⟩` to `√½|a⟩, √½|b⟩`. The 3 × 3 Fourier matrix `F_ji = ω^{ij}/√3`, `ω = e^{2πi/3}`, applied to `√(3/4)|0⟩, √(1/4)|1⟩, 0`, gives `|φ̃_j⟩ = (√(3/4)|0⟩ + ω^j √(1/4)|1⟩)/√3`, each of weight `⅓`:

```text
--- Example 1.11: Hughston-Jozsa-Wootters: ensembles from a unitary
Hadamard: weights q = [0.500000, 0.500000], states [0.866025, 0.500000] and [0.866025, -0.500000]
3x3 Fourier matrix: weights q = [0.333333, 0.333333, 0.333333]
  phi_0: Bloch vector [0.866025, 0.000000, 0.500000], azimuth 0.0 deg
  phi_1: Bloch vector [-0.433013, 0.750000, 0.500000], azimuth 120.0 deg
  phi_2: Bloch vector [-0.433013, -0.750000, 0.500000], azimuth 240.0 deg
three-member ensemble: max |rho - diag(3/4, 1/4)| < 1e-14
```

The three states lie on the circle of height ½ on the Bloch sphere, 120° apart, and their centre of mass is again `(0, 0, ½)`. Geometrically: any set of points on the sphere whose weighted centre of mass is `r` is an ensemble for the state `r`, and the unitary is the bookkeeping that reaches every such set.

#### No Experiment Can Tell

Every statistic is a function of `ρ`, so these ensembles are indistinguishable by any experiment on the systems they produce. This is a theorem, not a limitation of technology.

**Example 1.12** (No measurement tells the ensembles apart). The program draws 1000 seeded random observables and computes each ensemble's average `Σ_k p_k ⟨ψ_k|A|ψ_k⟩` without forming `ρ`, then measures each ensemble in a random orthonormal basis:

```text
--- Example 1.12: No measurement tells the ensembles apart
1000 random observables, ensemble averages sum_k p_k <psi_k|A|psi_k>: largest spread between the three ensembles < 1e-14
a random orthonormal-basis measurement: probabilities [0.743157, 0.256843], [0.743157, 0.256843], [0.743157, 0.256843]
```

The fact has teeth. If a distant partner could choose remotely which of two ensembles with the same `ρ` your source emits, and the ensembles were distinguishable, you could read the choice from your data and a message would travel without a signal. [§1.3.1](01-density-operators.md#131-the-partial-trace) shows that an entangled partner can make exactly this choice; the indistinguishability is why entanglement cannot signal (the quantum mechanics book, §12.4.3). It also changes what "the state" means. Preparations that can never be told apart are the same state; the ensemble is a story about how `ρ` was made, and many stories fit.

#### Exercises

**Exercise 1.9.** Find an ensemble of two pure states, with weights ½ each, for the state of Example 1.6, `r = (0.3, 0, 0.4)`.

<details><summary>Answer</summary>

The state must be the midpoint of a chord with both ends on the sphere. Take a direction `u ⊥ r`, say `u = ŷ`, and end points `r ± tu`, on the sphere when `|r|² + t² = 1`: `t = √0.75 = 0.866025`. The pure states have Bloch vectors `(0.3, ±0.866025, 0.4)`, of length `√(0.09 + 0.75 + 0.16) = 1`. Every `u ⊥ r` gives another pair.

</details>

**Exercise 1.10.** Use the 4 × 4 Fourier matrix `F_ji = i^{ij}/2` to build a four-member ensemble for `diag(3/4, 1/4)`. Where are its states on the Bloch sphere?

<details><summary>Answer</summary>

Applied to `√(3/4)|0⟩, √(1/4)|1⟩, 0, 0` it gives `|φ̃_j⟩ = (√(3/4)|0⟩ + i^j √(1/4)|1⟩)/2`, each of weight `(¾ + ¼)/4 = ¼`. The states `√(3/4)|0⟩ + i^j √(1/4)|1⟩` have Bloch vectors at height ½ and azimuths 0°, 90°, 180° and 270°, the corners of a square on the circle of Example 1.11. Their centre of mass is `(0, 0, ½)`, and the program confirms the mixture.

</details>

## 1.3 Composite Systems: Partial Trace, Schmidt and Purification

So far the ignorance in a mixed state has been classical: someone flipped a coin and kept the result. There is a second, purely quantum source of mixedness. A system entangled with another is in a mixed state on its own, although the pair is pure and nobody is ignorant of anything about the pair. This sub chapter defines the state of a part, reduces bipartite pure states to a canonical form, tests mixed states for entanglement, and shows that every mixed state is part of a pure one.

### 1.3.1 The Partial Trace

Two systems `A` and `B` together live in the tensor product `H_A ⊗ H_B` (the quantum mechanics book, §12.3.1). What state should `A` alone be given?

#### Defining the State of a Part

An experimenter with access only to `A` measures observables `X ⊗ I`. The state of `A` must predict all of them, so it is defined as the operator `ρ_A` with

    Tr(ρ_A X) = Tr(ρ (X ⊗ I))     for every operator X on H_A.

The expectation values of all `X` fix a matrix, so `ρ_A` is unique. In a product basis `|i⟩|k⟩`, writing out both sides, `Tr(ρ (X ⊗ I)) = Σ_ij (Σ_k ρ_(ik),(jk)) X_ji` and `Tr(ρ_A X) = Σ_ij (ρ_A)_ij X_ji`, gives the **partial trace** over `B`:

    ρ_A = Tr_B ρ,     (ρ_A)_ij = Σ_k ρ_(ik),(jk).

It sums over the discarded system's index with row and column index set equal: the matrix version of a marginal distribution, `p(i) = Σ_k p(i, k)`. The module's `partial_trace` reshapes `ρ` into a tensor with one row and one column index per subsystem and traces out the unwanted pairs, for any number of subsystems; the quantum mechanics book, §12.3.3, lists the code.

**Example 1.13** (The partial trace by its defining property). A seeded random mixed state on `ℂ² ⊗ ℂ³`; `ρ_A` from `partial_trace` against the index formula evaluated by loops, and the defining property tested on 100 random `X`:

```text
--- Example 1.13: The partial trace by its defining property
random state on C^2 x C^3: rho_A is 2x2 with trace 1.000000, rho_B is 3x3 with trace 1.000000
  |partial_trace - index sum sum_k rho_(ik),(jk)| < 1e-14
  100 random X: max |Tr(rho_A X) - Tr(rho (X x I))| < 1e-14
  both reduced states are density matrices: True
```

The reduced states inherit Hermiticity, positivity and unit trace from `ρ` through the defining property, so they are always states.

#### The Singlet: Pure Whole, Mixed Parts

For the singlet `|Ψ⁻⟩ = (|01⟩ − |10⟩)/√2` the non-zero elements of `ρ` are `ρ_(01),(01) = ρ_(10),(10) = ½` and `ρ_(01),(10) = ρ_(10),(01) = −½`. The partial trace gives `(ρ_A)_00 = ρ_(01),(01) = ½`, `(ρ_A)_11 = ρ_(10),(10) = ½` and `(ρ_A)_01 = ρ_(00),(10) + ρ_(01),(11) = 0`, so `ρ_A = I/2`. The pair is known completely, and each half is in the most random state a qubit can have. Classically, complete knowledge of a whole implies complete knowledge of its parts. Here the information is entirely in the correlations, with none left for either part; Schrödinger (1935) called this the characteristic trait of quantum mechanics.

**Example 1.14** (The singlet: a pure whole with mixed parts).

```text
--- Example 1.14: The singlet: a pure whole with mixed parts
singlet: Tr rho^2 = 1.000000, S(rho) = 0.000000
  rho_A = diag[0.500000, 0.500000], off-diagonal |.| < 1e-14; rho_B = diag[0.500000, 0.500000]
  reduced purity 0.500000, S(rho_A) = 0.693147 nats = 1.000000 bit
  Schmidt coefficients [0.70710678, 0.70710678]
```

The entropy of the whole is 0 and of each part `ln 2`. Classically, a whole is at least as uncertain as each of its parts; the singlet violates that rule maximally, and the violation is a signature of entanglement.

#### What Bob Does Cannot Change Alice's State

Let Alice hold `A` and Bob `B`. A unitary `U_B` on Bob's side leaves `ρ_A` unchanged, because `Tr((I ⊗ U_B)ρ(I ⊗ U_B†)(X ⊗ I)) = Tr(ρ (X ⊗ U_B†U_B))` by the cyclic property of the trace. A measurement whose result Bob keeps leaves Alice with the average over his outcomes, which is again `ρ_A`. What Bob's measurement does change is the *ensemble* from which Alice's state is drawn: each outcome leaves her a conditional state, and his choice of basis chooses the ensemble. All the ensembles average to the same `ρ_A`. This is [§1.2.2](01-density-operators.md#122-one-density-operator-many-ensembles) at work, and it is why there is no signalling.

**Example 1.15** (What Bob does cannot change Alice's state). For `cos θ|00⟩ + sin θ|11⟩` with `θ = π/8`, `ρ_A = diag(cos²θ, sin²θ)`, with Bloch vector `(0, 0, cos 2θ)`. Bob applies a random unitary; alternatively he measures `σ_x`, and outcome `±` leaves Alice with `cos θ|0⟩ ± sin θ|1⟩`, of Bloch vector `(±sin 2θ, 0, cos 2θ)`:

```text
--- Example 1.15: What Bob does cannot change Alice's state
cos(pi/8)|00> + sin(pi/8)|11>: rho_A = diag[0.853553, 0.146447], Bloch z = 0.707107
  after a random unitary on B: max |change of rho_A| < 1e-14
  Bob measures sigma_x, outcome +: probability 0.500000, Alice's state Bloch vector [0.707107, 0.000000, 0.707107], purity 1.000000
  Bob measures sigma_x, outcome -: probability 0.500000, Alice's state Bloch vector [-0.707107, 0.000000, 0.707107], purity 1.000000
  averaged over Bob's outcomes: max |rho_A - before| < 1e-14
```

Bob's `σ_x` measurement hands Alice the two ends of a horizontal chord at height `cos(π/4) = 0.707107`; a `σ_z` measurement would hand her `|0⟩` and `|1⟩` with weights `cos²θ, sin²θ`, the vertical chord through the same point. Bob chooses the chord; Alice sees only the point.

#### Exercises

**Exercise 1.11.** Show that `Tr_B(ρ_A ⊗ ρ_B) = ρ_A`. What is `Tr_B(|ψ⟩⟨φ| ⊗ |χ⟩⟨ω|)`?

<details><summary>Answer</summary>

In components `(ρ_A ⊗ ρ_B)_(ik),(jk′) = (ρ_A)_ij (ρ_B)_kk′`, so the sum over `k = k′` gives `(ρ_A)_ij Tr ρ_B = (ρ_A)_ij`. In general `Tr_B(|ψ⟩⟨φ| ⊗ |χ⟩⟨ω|) = ⟨ω|χ⟩ |ψ⟩⟨φ|`: the partial trace closes the `B` bracket.

</details>

**Exercise 1.12.** For `cos θ|00⟩ + sin θ|11⟩`, find the entropy of `ρ_A` at `θ = π/8`. Where is it largest?

<details><summary>Answer</summary>

`ρ_A = diag(cos²θ, sin²θ)`, with eigenvalues `0.853553` and `0.146447` at `θ = π/8`, so `S = 0.416496` nats, or `0.600876` bits. It is largest, `ln 2`, at `θ = π/4`, the Bell state `(|00⟩ + |11⟩)/√2`.

</details>

### 1.3.2 The Schmidt Decomposition

For a *pure* state of two systems there is a sharper tool than the partial trace: a canonical form with a single sum.

#### From the SVD to the Schmidt Form

Write `|ψ⟩ = Σ_ij c_ij |i⟩|j⟩` and take the singular-value decomposition of the `d_A × d_B` coefficient matrix, `c = U s V†`, with `U`, `V` unitary and non-negative singular values `s_k`. Then

    |ψ⟩ = Σ_ij Σ_k U_ik s_k V_jk* |i⟩|j⟩ = Σ_k s_k |a_k⟩|b_k⟩,

with orthonormal `|a_k⟩ = Σ_i U_ik |i⟩` and `|b_k⟩ = Σ_j V_jk* |j⟩`. This is the **Schmidt decomposition**; the quantum mechanics book, §12.3.2, took the same route. The **Schmidt coefficients** satisfy `s_k ≥ 0` and `Σ s_k² = 1`, there are at most `min(d_A, d_B)` of them, and the number of non-zero ones is the **Schmidt rank**. A general two-qubit state has four product terms; in Schmidt form it has at most two, paired diagonally, each vector of `A` with one vector of `B`. Each party picks the basis in which the state looks simplest, and the SVD finds those bases.

The reduced states follow at once: `ρ_A = cc† = U(ss†)U†` and `ρ_B = (c†c)*`, so both have the eigenvalues `s_k²`. The two halves of a pure state are always equally mixed, whatever their dimensions. The state is a product `|a⟩|b⟩` if and only if its Schmidt rank is 1; rank 2 or more defines an entangled pure state. Entanglement is not always visible in the components: `(|00⟩ + |01⟩ + |10⟩ + |11⟩)/2` has four terms but is `|+⟩|+⟩`, with rank 1. The module's `schmidt_decomposition` is a reshape followed by `np.linalg.svd`.

**Example 1.16** (The golden-ratio state (|00⟩ + |01⟩ + |10⟩)/√3). This is Exercise 3 of the course's theory companion. The coefficient matrix is `c = [[1, 1], [1, 0]]/√3`, so `ρ_A = cc† = [[2, 1], [1, 1]]/3`, with `λ² − λ + 1/9 = 0` and `λ = (3 ± √5)/6 = 0.872678, 0.127322`. With the golden ratio `φ = (1 + √5)/2`, for which `φ² = φ + 1 = (3 + √5)/2`, these are `φ²/3` and `1/(3φ²)`. So `s_1 = φ/√3 = 0.9341724`, `s_2 = 1/(φ√3) = 0.3568221`, and the entanglement entropy (next topic) is `0.3812641` nats:

```text
--- Example 1.16: The golden-ratio state (|00> + |01> + |10>)/sqrt 3
rho_A = c c^dag = [[0.666667, 0.333333], [0.333333, 0.333333]]
Schmidt coefficients [0.9341724, 0.3568221]; phi/sqrt 3 = 0.9341724, 1/(phi sqrt 3) = 0.3568221
lambda = s^2 = [0.8726780, 0.1273220]; (3 +- sqrt 5)/6 = 0.8726780, 0.1273220
S_E = 0.3812641 nats = 0.5500478 bit; S(rho_A) = 0.3812641 nats
```

The golden ratio enters because `[[1, 1], [1, 0]]` is the Fibonacci matrix, with eigenvalues `φ` and `−1/φ`; it is symmetric, so its singular values are their absolute values. The state is entangled, but at just over half a bit, well short of a Bell state.

#### Entanglement Entropy

For a pure state the common entropy of the halves is the **entanglement entropy**

    S_E = S(ρ_A) = S(ρ_B) = −Σ_k s_k² ln s_k²,

zero for a product and at most `ln min(d_A, d_B)`, reached when all `s_k` are equal. It is the accepted measure of pure-state entanglement: it counts the Bell pairs, or ebits ([§11.2.2](11-quantum-information.md#1122-bell-states-and-the-ebit)), a state is worth when many copies are converted by local operations and classical communication (Bennett, Bernstein, Popescu and Schumacher, 1996). For a state drawn uniformly at random, with `d_A ≤ d_B`, Page (1993) found the average

    ⟨S_E⟩ = Σ_{k = d_B + 1}^{d_A d_B} 1/k − (d_A − 1)/(2d_B),

which is `1/3 + 1/4 − 1/4 = 1/3` nats for two qubits.

**Example 1.17** (Entanglement entropy from product to Bell state). `cos θ|00⟩ + sin θ|11⟩` from `θ = 0` to `π/4`, then 20000 random two-qubit states (normalized Gaussian complex vectors, which are uniform on the sphere):

```text
--- Example 1.17: Entanglement entropy from product to Bell state
  theta      s_1        s_2        S_E (bits)
  0pi/16    1.000000   0.000000   0.000000
  1pi/16    0.980785   0.195090   0.233327
  2pi/16    0.923880   0.382683   0.600876
  3pi/16    0.831470   0.555570   0.891619
  4pi/16    0.707107   0.707107   1.000000
  20000 random two-qubit states (seed 6): mean S_E = 0.3329 +- 0.0013 nats; Page's formula 1/3 + 1/4 - 1/4 = 0.3333
  fraction with S_E < 0.01 nats: 0.0080
```

The entropy is already 0.6 bit at `θ = π/8`, halfway in angle, because the binary entropy is steep near 0. The sample mean agrees with Page's `1/3` within its standard error, and fewer than one random state in a hundred has less than 0.01 nat of entanglement: random states are entangled. The notebook plots the histogram.

#### Mixed-State Entanglement: the Peres Test

For mixed states, `ρ` is **separable** if it is a mixture of products, `Σ_k p_k ρ_A^(k) ⊗ ρ_B^(k)`, which two parties can prepare with shared classical randomness alone; otherwise it is **entangled**. Peres (1996) found a simple test. The **partial transpose** transposes only the `B` indices, `(ρ^{T_B})_(ik),(jl) = ρ_(il),(jk)`. It maps a product `ρ_A ⊗ ρ_B` to `ρ_A ⊗ ρ_Bᵀ`, and `ρ_Bᵀ` is again a state, so a separable `ρ` has a positive partial transpose. A negative eigenvalue of `ρ^{T_B}` proves entanglement. For two qubits, and for a qubit and a qutrit, the converse holds too (Horodecki, Horodecki and Horodecki, 1996); in larger dimensions some entangled states pass the test. The module's `partial_transpose` swaps the two `B` axes of the reshaped tensor.

The test case is the **Werner state**, the singlet in white noise:

    ρ_W = p|Ψ⁻⟩⟨Ψ⁻| + (1 − p) I/4.

Its eigenvalues are `(1 + 3p)/4` on the singlet and `(1 − p)/4` on the three triplet states, so `Tr ρ_W² = ((1 + 3p)² + 3(1 − p)²)/16 = (1 + 3p²)/4`. Its partial transpose has eigenvalues `(1 + p)/4` three times and `(1 − 3p)/4` once (Exercise 1.14), negative for `p > 1/3`.

**Example 1.18** (The Werner state and the Peres test). This is Exercise 7 of the course's theory companion. At `p = ½` the purity is `(1 + 3/4)/4 = 0.4375` and the smallest partial-transpose eigenvalue `(1 − 3/2)/4 = −0.125`:

```text
--- Example 1.18: The Werner state and the Peres test
  p        purity     eigenvalues of rho_W           min eigenvalue of rho_W^T_B
  0.000000 0.250000   [0.250000, 0.250000, 0.250000, 0.250000]   +0.250000
  0.250000 0.296875   [0.437500, 0.187500, 0.187500, 0.187500]   +0.062500
  0.333333 0.333333   [0.500000, 0.166667, 0.166667, 0.166667]   +0.000000
  0.500000 0.437500   [0.625000, 0.125000, 0.125000, 0.125000]   -0.125000
  1.000000 1.000000   [1.000000, 0.000000, 0.000000, 0.000000]   -0.500000
  p = 1/2: rho_W^T_B eigenvalues [-0.125000, 0.375000, 0.375000, 0.375000]
  at p = 1/3 - 1e-6 the minimum is +7.50e-07, at p = 1/3 + 1e-6 it is -7.50e-07
```

At `p = ½` the state is entangled although its purity, 0.4375, is below that of a maximally mixed qubit. Mixedness and entanglement are different properties: the singlet survives the noise as a correlation no mixture of products can mimic. The notebook plots the sign change.

#### Exercises

**Exercise 1.13.** On `ℂ² ⊗ ℂ³`, what are the largest Schmidt rank and entanglement entropy? Find the Schmidt coefficients of `(|0⟩|0⟩ + |1⟩|1⟩ + |1⟩|2⟩)/√3`.

<details><summary>Answer</summary>

The rank is at most `min(2, 3) = 2`, so `S_E ≤ ln 2`. Here `c = [[1, 0, 0], [0, 1, 1]]/√3` and `cc† = diag(1/3, 2/3)`, so the coefficients are `√(2/3) = 0.816497` and `√(1/3) = 0.577350`, and `S_E = −(2/3) ln(2/3) − (1/3) ln(1/3) = 0.636514` nats. In Schmidt form, `|ψ⟩ = √(2/3)|1⟩(|1⟩ + |2⟩)/√2 + √(1/3)|0⟩|0⟩`.

</details>

**Exercise 1.14.** Find the purity and entropy of the Werner state at `p = 1/3`, and derive the spectrum of `ρ_W^{T_B}`. (Hint: the swap `F|ij⟩ = |ji⟩` is −1 on the singlet and +1 on the triplet, and `F^{T_B} = Σ_ij |ii⟩⟨jj| = 2|Φ⁺⟩⟨Φ⁺|` with `|Φ⁺⟩ = (|00⟩ + |11⟩)/√2`.)

<details><summary>Answer</summary>

At `p = 1/3` the eigenvalues are `½` and `1/6` three times, so the purity is `¼ + 3/36 = 1/3` and `S = ½ ln 2 + ½ ln 6 = 1.242453` nats. Since `(I − F)/2` projects onto the antisymmetric subspace, which for two qubits is the singlet alone, `|Ψ⁻⟩⟨Ψ⁻| = (I − F)/2` and

    ρ_W = ((1 + p)I − 2pF)/4.

The identity is unchanged by partial transposition, so `ρ_W^{T_B} = ((1 + p)I − 4p|Φ⁺⟩⟨Φ⁺|)/4`, with eigenvalue `(1 − 3p)/4` on `|Φ⁺⟩` and `(1 + p)/4` on its orthogonal complement.

</details>

### 1.3.3 Purification

The singlet showed that a pure whole can have mixed parts. Purification reads this backwards: every mixed state is part of a pure one.

#### Every Mixed State Is Half of a Pure One

Let `ρ = Σ_i p_i |i⟩⟨i|` and introduce a *reference* or *ancilla* system `R` with orthonormal states `|i⟩_R`. The state

    |Ψ⟩ = Σ_i √p_i |i⟩|i⟩_R

is in Schmidt form with coefficients `√p_i`, so `Tr_R |Ψ⟩⟨Ψ| = ρ`: `|Ψ⟩` is a **purification** of `ρ`, and its entanglement entropy is `S(ρ)`. The ancilla needs only `rank ρ` dimensions. Any mixed state can be treated as a pure state of a bigger system (the "church of the larger Hilbert space"), and the classical ignorance of [§1.1](01-density-operators.md#11-states-as-operators) cannot be told apart, from inside the system, from entanglement with a partner. The module's `purify` diagonalizes `ρ` and sums `√p_i |i⟩ ⊗ |i⟩`.

**Example 1.19** (Purifying a mixed state). `diag(3/4, 1/4)` and the state of Example 1.2, whose Bloch vector has `|r| = √0.38 = 0.616441`, so its eigenvalues are `0.808221, 0.191779`; each purification is traced back and its `S_E` compared with `S(ρ)`:

```text
--- Example 1.19: Purifying a mixed state
  diag(3/4, 1/4): |Psi| = 1.000000, max |Tr_R |Psi><Psi| - rho| < 1e-14, S_E(Psi) = 0.5623351, S(rho) = 0.5623351 nats
  Example 1.2: |Psi| = 1.000000, max |Tr_R |Psi><Psi| - rho| < 1e-14, S_E(Psi) = 0.4887927, S(rho) = 0.4887927 nats
```

The first purification is `√(3/4)|00⟩ + √(1/4)|11⟩`, up to the signs `eigh` chooses for the eigenvectors, with the entropy of Example 1.6, since the eigenvalues are the same.

#### Purifications Differ by a Unitary on the Ancilla

A unitary on the ancilla changes `|Ψ⟩` but not `ρ`, as in Example 1.15. Conversely, any two purifications of `ρ` on the same ancilla satisfy `|Ψ_2⟩ = (I ⊗ U_R)|Ψ_1⟩`; this is the HJW theorem in another form. Measuring the ancilla of `Σ_j √q_j |φ_j⟩|j⟩_R` in the basis `|j⟩_R` leaves the system in `|φ_j⟩` with probability `q_j`. Every purification read in some ancilla basis is an ensemble, and rotating the ancilla first is the unitary mixing of [§1.2.2](01-density-operators.md#122-one-density-operator-many-ensembles).

**Example 1.20** (Two purifications differ by a Hadamard on the ancilla). This is Exercise 4 of the course's theory companion. Take `|Ψ_1⟩ = √(3/4)|00⟩ + √(1/4)|11⟩` and `|Ψ_2⟩ = (|a⟩|0⟩ + |b⟩|1⟩)/√2` with the states of Example 1.10. Expanding,

    |Ψ_2⟩ = (√3/(2√2))|0⟩(|0⟩ + |1⟩) + (1/(2√2))|1⟩(|0⟩ − |1⟩) = √(3/4)|0⟩|+⟩ + √(1/4)|1⟩|−⟩ = (I ⊗ H)|Ψ_1⟩.

The program finds the unitary without guessing: with the system index for rows and the ancilla index for columns, `(I ⊗ U)|Ψ⟩` is the matrix `MUᵀ`, so `Uᵀ = M_1⁻¹M_2`:

```text
--- Example 1.20: Two purifications differ by a Hadamard on the ancilla
Psi_1 = sqrt(3/4)|00> + sqrt(1/4)|11>, Psi_2 = (|a>|0> + |b>|1>)/sqrt 2
  both reduce to diag(3/4, 1/4): True
  ancilla unitary from M_2 = M_1 U^T: [[0.707107, 0.707107], [0.707107, -0.707107]]
  |(I x H) Psi_1 - Psi_2| < 1e-14
```

Measuring the ancilla of `|Ψ_1⟩` in `{|0⟩, |1⟩}` gives the ensemble `|0⟩, |1⟩` with weights `¾, ¼`; doing so for `|Ψ_2⟩` gives `|a⟩, |b⟩` with weights `½, ½`. The two ensembles of Example 1.10 are two readings of one purification.

#### Exercises

**Exercise 1.15.** Purify `I/2`. How entangled is the purification, and is it unique?

<details><summary>Answer</summary>

`(|00⟩ + |11⟩)/√2`, a Bell state with `S_E = ln 2`, one bit. Every purification on a qubit ancilla is `(I ⊗ U)` applied to it, and all are maximally entangled. Since `I/2` is degenerate, `purify` may use any eigenbasis; the program checks that its result has Schmidt coefficients `(1/√2, 1/√2)`.

</details>

**Exercise 1.16.** For the purification of Example 1.2's state built by `purify`, find `ρ_R = Tr_A |Ψ⟩⟨Ψ|`. How is it related to `ρ`?

<details><summary>Answer</summary>

`|Ψ⟩ = Σ_i √p_i |i⟩|i⟩_R` gives `ρ_R = Σ_i p_i |i⟩_R⟨i|_R`, diagonal in the ancilla's standard basis with the eigenvalues of `ρ`, here `(1 ± 0.616441)/2 = 0.808221, 0.191779`. The ancilla has the same spectrum, as the Schmidt form requires, but in its own basis: it knows how mixed the system is, not which way its Bloch vector points.

</details>

## 1.4 Measurement: Gleason, POVMs and Naimark

Every prediction so far has had the form `Tr(ρA)`, and every measurement has been projective: orthogonal projectors, one per outcome, summing to the identity. Two structural questions remain. Why should probabilities be traces at all? And are projective measurements the most general kind? The first answer is Gleason's theorem. The second is no: the general measurement is a positive-operator-valued measure, which Naimark's theorem shows to be a projective measurement on a larger space.

### 1.4.1 Why the Trace Rule: Gleason's Theorem

A first course postulates the Born rule. Gleason (1957) showed that in dimension three or more it is the only rule consistent with one natural assumption.

#### Probability Assignments on Projectors

Each outcome of a projective measurement is a projector `P`. Suppose a state assigns to every projector a probability `μ(P) ∈ [0, 1]`, subject to

    Σ_k μ(P_k) = 1     for every set of orthogonal projectors with Σ_k P_k = I.

Such a `μ` is a *frame function*. The requirement hides an assumption. A projector belongs to many complete sets (in `ℂ³`, the projector onto `ẑ` can be completed by any orthogonal pair in the `x–y` plane), and `μ(P)` is the same whichever completion is measured alongside it. This is **non-contextuality**. Gleason's theorem states that for `d ≥ 3` every frame function is

    μ(P) = Tr(ρP)

for a unique density operator `ρ`. The trace rule, and with it the structure of this chapter, follows from non-contextual additivity alone. The proof is long, but its spirit is simple: the way bases interlock in three dimensions forces `μ` to be continuous and then a quadratic form `⟨ψ|ρ|ψ⟩` in the vector onto which `P` projects, and `μ ≥ 0`, `μ(I) = 1` make `ρ` a state. A corollary is the Kochen–Specker theorem (Kochen and Specker, 1967): an assignment of definite outcomes, `μ(P) ∈ {0, 1}`, would have to be continuous on the connected set of one-dimensional projectors and hence constant, which cannot sum to 1 over a basis. In `d ≥ 3` no non-contextual hidden-variable theory exists.

**Example 1.21** (The trace rule is additive; its square is not). A seeded random qutrit state and 1000 random orthonormal bases of `ℂ³`; the rules `Tr(ρP)` and `Tr(ρP)²` are summed over each basis:

```text
--- Example 1.21: The trace rule is additive; its square is not
random qutrit rho, 1000 random orthonormal bases:
  mu(P) = Tr(rho P): all values in [0.0735, 0.7232], max |sum over basis - 1| < 1e-14
  mu(P) = Tr(rho P)^2: sum over a basis ranges from 0.3334 to 0.5646
```

The trace rule sums to 1 on every basis (Exercise 1.17). The squared rule does not; its sums wander between 0.33 and 0.56, never below `1/3`, since three numbers that sum to 1 have squares summing to at least `1/3` by the Cauchy–Schwarz inequality. Gleason's theorem says no cleverer non-linear rule does better.

#### Why d = 2 Is Different

On `ℂ²` a complete set of orthogonal projectors is a pair `{P_n, P_{−n}}` with `P_n = (I + n·σ)/2`, two antipodal points of the Bloch sphere. Different bases share no member, so the frame-function condition says only `μ(n) + μ(−n) = 1`, axis by axis, and links nothing to anything else. Almost no such function has the form `(1 + n·r)/2`. This is why hidden-variable models of one qubit exist (Bell, 1966; Kochen and Specker, 1967). Here is one. The hidden variable is a unit vector `λ`; a pure state with Bloch vector `m` is a distribution of `λ` over the hemisphere `λ·m ≥ 0` with density `(λ·m)/π`; a measurement along `n` gives `+` if `λ·n > 0`. Each `λ` predetermines every outcome, and opposite axes always give opposite results. On average,

    P(+ along n) = (1/π) ∫_{λ·m > 0, λ·n > 0} (λ·m) dΩ = (1 + cos θ)/2,

with `θ` the angle between `m` and `n`. The weight `(λ·m) dΩ` is the area element of the hemisphere projected onto the unit disc perpendicular to `m` (area `π`). The region `λ·n < 0` projects onto half the disc minus half an ellipse with semi-axes 1 and `cos θ`, of area `(π/2)(1 − cos θ)`, and the rest has area `(π/2)(1 + cos θ)`.

**Example 1.22** (A hidden-variable model of one qubit). 200000 seeded samples of `λ` (uniform on the unit disc, lifted to the upper hemisphere, which gives density `(λ·ẑ)/π`), and the frequency of `λ·n > 0` for axes at several angles from `m = ẑ`:

```text
--- Example 1.22: A hidden-variable model of one qubit
200000 hidden variables lambda, density (lambda.m)/pi on the hemisphere about m = z (seed 8)
  angle   frequency of +   quantum (1 + cos)/2   frequency of + for -n
    0     1.0000           1.0000                0.0000
   60     0.7508           0.7500                0.2492
   90     0.4997           0.5000                0.5003
  120     0.2490           0.2500                0.7510
  180     0.0000           0.0000                1.0000
```

The model reproduces `cos²(θ/2)` within the sampling error of about 0.001, with definite values that exist before measurement. It cannot be extended to three or more dimensions (Kochen–Specker), nor to two separated qubits (Bell's theorem, the quantum mechanics book, §12.4.2). One qubit is the only quantum system too small to be non-classical in this sense.

#### Exercises

**Exercise 1.17.** Show that `μ(P) = Tr(ρP)` is a frame function.

<details><summary>Answer</summary>

`Tr(ρP) = Tr(PρP) ≥ 0`, because `⟨φ|PρP|φ⟩ = ⟨Pφ|ρ|Pφ⟩ ≥ 0`, and `Tr(ρP) = 1 − Tr(ρ(I − P)) ≤ 1`, since `I − P` is a projector too. Additivity is linearity: `Σ_k Tr(ρP_k) = Tr(ρ Σ_k P_k) = Tr ρ = 1`.

</details>

**Exercise 1.18.** The model of Example 1.22 is deterministic for fixed `λ`. Why does it not contradict Gleason's theorem, and could a model like it describe a qutrit?

<details><summary>Answer</summary>

Gleason's theorem needs `d ≥ 3`. On a qubit each basis is an antipodal pair sharing no projector with other bases, and the rule "`+` if `λ·n > 0`" makes the two members of each pair opposite, which is all additivity asks. On a qutrit each projector belongs to infinitely many interlocking bases, and by the Kochen–Specker theorem no 0/1 assignment is additive on all of them. A hidden-variable model of a qutrit must be contextual: the value it gives `P` must depend on the rest of the measurement.

</details>

### 1.4.2 POVMs and the Trine

A projective measurement on a qubit has at most two outcomes. A measurement with three outcomes is still easy to imagine: couple the qubit to another system, measure the pair, and record one of three results.

#### Positive-Operator-Valued Measures

A **positive-operator-valued measure** (POVM) is a set of operators `E_k`, one per outcome, with

    E_k ≥ 0,     Σ_k E_k = I,     p_k = Tr(ρE_k).

Positivity makes the probabilities non-negative and completeness makes them sum to 1. The *POVM elements* need not be projectors or orthogonal, and there may be more of them than the dimension; a projective measurement is the special case of orthogonal projectors. The `E_k` fix only the probabilities; the state after the measurement depends on how it is carried out, through operators `M_k` with `E_k = M_k†M_k` (Nielsen and Chuang, 2000), the Kraus operators of [§10.1.1](10-open-systems.md#1011-from-a-unitary-on-two-systems-to-a-map-on-one). Real detectors with efficiency below one, or measurement axes that are themselves uncertain, are POVMs, and Example 1.27 shows that a POVM can extract more information than any projective measurement.

The canonical example is the **trine**. The states

    |ψ_k⟩ = cos(θ_k/2)|0⟩ + sin(θ_k/2)|1⟩,     θ_k = 2πk/3,   k = 0, 1, 2,

have Bloch vectors `n_k = (sin θ_k, 0, cos θ_k)`, 120° apart on the `x–z` great circle like the spokes of a three-pointed star. With `E_k = (2/3)|ψ_k⟩⟨ψ_k| = (I + n_k·σ)/3` and `Σ_k n_k = 0`,

    Σ_k E_k = I,     p_k = (1 + r·n_k)/3.

The module builds these with `trine_states` and `trine_povm`, and `povm_probabilities` evaluates `Tr(ρE_k)` for a vector or a density matrix.

**Example 1.23** (The trine POVM). For `|0⟩ = |ψ_0⟩`, `r·n_k = 1, −½, −½`, so `p = (2/3, 1/6, 1/6)`; for `I/2`, `p_k = ⅓`:

```text
--- Example 1.23: The trine POVM
max |sum E_k - I| < 1e-14
  E_0: eigenvalues [0.000000, 0.666667], Bloch vector n_0 = [0.000000, 0.000000, 1.000000], E^2 = E? False
  E_1: eigenvalues [0.000000, 0.666667], Bloch vector n_1 = [0.866025, 0.000000, -0.500000], E^2 = E? False
  E_2: eigenvalues [0.000000, 0.666667], Bloch vector n_2 = [-0.866025, 0.000000, -0.500000], E^2 = E? False
input |0>: p = [0.666667, 0.166667, 0.166667];  input I/2: p = [0.333333, 0.333333, 0.333333]
```

Each element has eigenvalues 0 and `2/3`: two thirds of a projector. Even when the input is `|ψ_0⟩`, the trine names it only two times in three.

#### More Outcomes Than Dimensions

Orthogonal projectors have orthogonal ranges whose dimensions add up to `d`, so a projective measurement on `ℂ^d` has at most `d` non-zero outcomes. The trine has three on `ℂ²`. Nor is it a projective measurement with relabelled outcomes: any processing of a two-outcome measurement along `m` gives probabilities that depend on `r` only through `r·m`, whereas the trine's probabilities determine the whole `x–z` part of `r`.

**Example 1.24** (Three outcomes on the state |+⟩). This is Exercise 5 of the course's theory companion. For `|+⟩`, `r = x̂` and `r·n_k = sin θ_k`, so `p_k = (1 + sin θ_k)/3 = 1/3, 0.622008, 0.044658`. Two mixed inputs test the general formula:

```text
--- Example 1.24: Three outcomes on the state |+>
input |+> (r = x): p = [0.333333, 0.622008, 0.044658];  (1 + sin theta_k)/3 = [0.333333, 0.622008, 0.044658]
input r = (0.3, 0, 0.4): p = [0.466667, 0.353269, 0.180064];  (1 + r.n_k)/3 = [0.466667, 0.353269, 0.180064]
input r = (0, 0.8, 0): p = [0.333333, 0.333333, 0.333333];  (1 + r.n_k)/3 = [0.333333, 0.333333, 0.333333]
```

`|+⟩` lies 30° from `n_1` and 150° from `n_2`, and the probabilities follow. The input `r = (0, 0.8, 0)` has `r·n_k = 0` for all `k`: the trine is blind to the `y` component of the Bloch vector. The notebook plots the probabilities around the `x–z` circle.

#### The Anti-Trine

Replacing each trine state by its orthogonal partner gives the **anti-trine**, `E_k^⊥ = (2/3)|ψ_k^⊥⟩⟨ψ_k^⊥| = (I − n_k·σ)/3`, complete for the same reason. Since `⟨ψ_k|E_k^⊥|ψ_k⟩ = 0`, outcome `k` *never* occurs for input `|ψ_k⟩`: the trine guesses which state was sent, the anti-trine rules one out.

**Example 1.25** (The anti-trine never fires on its own state). The conditional probabilities `p(k|j) = ⟨ψ_j|E_k|ψ_j⟩`, built with `trine_povm(anti=True)` for the anti-trine:

```text
--- Example 1.25: The anti-trine never fires on its own state
  p(outcome k | state j)   trine POVM                  anti-trine POVM
  state 0:                [0.666667, 0.166667, 0.166667]    [0.000000, 0.500000, 0.500000]
  state 1:                [0.166667, 0.666667, 0.166667]    [0.500000, 0.000000, 0.500000]
  state 2:                [0.166667, 0.166667, 0.666667]    [0.500000, 0.500000, 0.000000]
```

The trine's table has `2/3` on the diagonal and `1/6` off it; the anti-trine's has 0 and ½. The table that never names the right state turns out, in Example 1.27, to carry more information: certainty about what the state is *not* is worth more here than a two-in-three guess about what it is.

#### Exercises

**Exercise 1.19.** The tetrahedron POVM has `E_k = ½|ψ_k⟩⟨ψ_k|` with Bloch vectors `n_0 = ẑ`, `n_1 = (2√2/3, 0, −1/3)`, `n_2 = (−√2/3, √(2/3), −1/3)`, `n_3 = (−√2/3, −√(2/3), −1/3)`, the corners of a regular tetrahedron. Show that it is complete and find its probabilities for `|0⟩`.

<details><summary>Answer</summary>

`Σ_k E_k = ¼ Σ_k (I + n_k·σ) = I + (Σ_k n_k)·σ/4 = I`, because the corners sum to zero (the `z` components give `1 − 3·⅓ = 0`; the `x` and `y` components cancel). So `p_k = (1 + r·n_k)/4`, and for `|0⟩`, with `r·n_k = 1, −⅓, −⅓, −⅓`, `p = (½, 1/6, 1/6, 1/6)`. The four probabilities determine `r` completely, so this one measurement, repeated on many copies, suffices to reconstruct any qubit state.

</details>

**Exercise 1.20.** Find the trine probabilities for `|1⟩`. Which outcome never occurs, and why?

<details><summary>Answer</summary>

`r = −ẑ`, so `p_k = (1 − cos θ_k)/3 = 0, ½, ½`. Outcome 0 never occurs because `|1⟩` is orthogonal to `|ψ_0⟩ = |0⟩` and `E_0 ∝ |0⟩⟨0|`; on the Bloch sphere `−ẑ` is antipodal to `n_0`.

</details>

### 1.4.3 Naimark Dilation and Information

POVMs look like a generalization of quantum measurement. Naimark's theorem shows that they are the ordinary kind seen from a smaller space, and information theory shows that they are needed.

#### Every POVM Is a Projective Measurement Somewhere Bigger

For a POVM with rank-one elements `E_k = |e_k⟩⟨e_k|` (for the trine `|e_k⟩ = √(2/3)|ψ_k⟩`) and `n` outcomes, define

    V = Σ_k |k⟩⟨e_k|,     V†V = Σ_k |e_k⟩⟨e_k| = Σ_k E_k = I.

`V` maps `H` into `ℂⁿ` and preserves inner products: it is an **isometry**. Measuring the standard basis of `ℂⁿ` on `V|ψ⟩` gives outcome `k` with probability `|⟨k|V|ψ⟩|² = |⟨e_k|ψ⟩|² = ⟨ψ|E_k|ψ⟩`, the POVM probability. The non-orthogonal elements are the shadows, in `H`, of orthogonal projectors in `ℂⁿ`, much as three orthogonal axes of a room, projected onto the floor, become three non-orthogonal vectors in a plane. Naimark's theorem runs the projection backwards. Physically, the qubit becomes the first two levels of a qutrit, `(ψ_0, ψ_1, 0)`, and a unitary `U` on `ℂ³` whose first two columns are `V` performs the embedding. The module's `naimark_isometry` builds `V` from the top eigenvector of each `E_k`, and `complete_to_unitary` adds orthonormal columns with a QR factorization of `[V, I]`. The same construction, with the outcomes replaced by an environment, turns every quantum channel into a unitary on a larger space ([§10.1.2](10-open-systems.md#1012-complete-positivity-and-the-choi-test)).

**Example 1.26** (Naimark dilation of the trine). `V` and `U`, the rows of `V` with each row's arbitrary eigenvector phase removed, and the POVM probabilities against the projective probabilities of `U(ψ, 0)`:

```text
--- Example 1.26: Naimark dilation of the trine
V is 3x2: max |V^dag V - I| < 1e-14; U is 3x3: max |U^dag U - I| < 1e-14
  row 0 of V (phase fixed): (+0.816497, +0.000000) = sqrt(2/3) <psi_0|
  row 1 of V (phase fixed): (+0.408248, +0.707107) = sqrt(2/3) <psi_1|
  row 2 of V (phase fixed): (-0.408248, +0.707107) = sqrt(2/3) <psi_2|
  input |0>: POVM [0.666667, 0.166667, 0.166667], projective on U(psi, 0) [0.666667, 0.166667, 0.166667]
  input |+>: POVM [0.333333, 0.622008, 0.044658], projective on U(psi, 0) [0.333333, 0.622008, 0.044658]
```

The rows of `V` are `√(2/3)⟨ψ_k|`: `(√(2/3), 0)`, `(1/√6, 1/√2)` and `(−1/√6, 1/√2)`. Its three rows are not orthogonal in `ℂ²`, but its two columns are orthonormal in `ℂ³`. In a laboratory the third level might be a third path of a photon or a third atomic level, and `U` a network of beam splitters or a sequence of pulses.

#### How Much Can a Measurement Learn?

Alice sends one of the three trine states, each with probability ⅓, and Bob measures. What he learns is the **mutual information** between Alice's label `X` and his outcome `Y` (the computational-physics book, §9.1.2),

    I(X;Y) = H(Y) − H(Y|X),

in bits, computed by the module's `povm_mutual_information`. The quantum limit is the **Holevo bound** (Holevo, 1973): for any measurement on an ensemble `{p_x, ρ_x}`,

    I(X;Y) ≤ χ = S(ρ̄) − Σ_x p_x S(ρ_x),     ρ̄ = Σ_x p_x ρ_x.

For pure states `χ = S(ρ̄)`, so one qubit never conveys more than one bit. The largest `I(X;Y)` over all measurements, the *accessible information*, can lie strictly below `χ`.

**Example 1.27** (How much a measurement learns about the trine). This is Exercise 6 of the course's theory companion. The average state is `ρ̄ = Σ_k (I + n_k·σ)/6 = I/2`, so `χ = 1` bit. For the trine, the rows of Example 1.25's table are `(2/3, 1/6, 1/6)` up to order and the outcomes are uniform, so with `log₂(3/2) = log₂ 3 − 1` and `log₂ 6 = log₂ 3 + 1`,

    I = log₂ 3 − (2/3)(log₂ 3 − 1) − (1/3)(log₂ 3 + 1) = 2/3 − 1/3 = 1/3 bit.

For the anti-trine the rows are `(0, ½, ½)`, so `H(Y|X) = 1` and `I = log₂ 3 − 1 = log₂(3/2) = 0.5849625` bit:

```text
--- Example 1.27: How much a measurement learns about the trine
average state: max |rho_bar - I/2| < 1e-14, Holevo chi = S(rho_bar) = 1.0000000 bit
  trine POVM:      I(X;Y) = 0.3333333 bit;  log2 3 - H(2/3, 1/6, 1/6) = 0.3333333
  anti-trine POVM: I(X;Y) = 0.5849625 bit;  log2 3 - 1 = log2(3/2) = 0.5849625
  best projective measurement (axes on a 1 deg x 5 deg grid): I = 0.459148 bit, axis at polar angle 0 deg (n_0);  1 - (2/3) h(1/4) = 0.459148
```

The anti-trine learns about 75% more than the trine, and it is known to be optimal: `log₂(3/2)` is the accessible information of the trine states. Even so it stays well below the Holevo bound, because three non-orthogonal states cannot be told apart reliably; the best one can do is eliminate one. The last line answers a natural question. Over all projective measurements, the best axis is one of the `±n_k`, say `n_0`: state 0 then gives `+` with certainty and states 1 and 2 with probability `(1 − ½)/2 = ¼`, so the outcomes are equally likely and `I = 1 − (2/3)h(¼) = 0.459148` bit, with `h(¼) = 0.811278` the binary entropy. A two-outcome measurement cannot match the anti-trine; the trine ensemble is one of the cleanest cases where a POVM is genuinely needed.

#### Exercises

**Exercise 1.21.** Show that the Naimark isometry of a rank-one POVM with `n` outcomes on `ℂ^d` requires `n ≥ d`. What are the dimensions of `V` for the tetrahedron POVM of Exercise 1.19?

<details><summary>Answer</summary>

`V†V = I_d` says that the `d` columns of the `n × d` matrix `V` are orthonormal in `ℂⁿ`, which needs `n ≥ d`; equivalently, rank-one terms summing to `I_d` must number at least `d`. For the tetrahedron, `V` is `4 × 2`, and the dilation is a projective measurement on `ℂ⁴`, for example on two qubits.

</details>

**Exercise 1.22.** Compute the Holevo quantity `χ` for the ensemble `{|0⟩, |+⟩}` with weights ½ each, and compare it with the one bit two orthogonal states carry.

<details><summary>Answer</summary>

`ρ̄` is the midpoint of the chord of Example 1.7, with `|r| = 1/√2` and eigenvalues `0.853553, 0.146447`, so `χ = S(ρ̄) = 0.600876` bit, the value of `S_E` at `θ = π/8` in Example 1.17, since the spectra coincide. The more two states overlap, the closer `ρ̄` is to pure and the less they can carry.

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
