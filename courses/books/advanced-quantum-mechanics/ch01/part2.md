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

@@OUT 1.8@@

The `z` columns are identical and the `x` columns as different as possible. The quantum mechanics book, §8.3.2, made this comparison for an atomic beam; here the difference sits in one matrix element. In the Bloch ball the mixture is the centre and the superposition the end of the `x` axis.

#### Dephasing Kills Coherences

A qubit whose surroundings respond differently to `|0⟩` and `|1⟩` acquires a random relative phase between its components. Averaging over that phase multiplies the coherence by a factor `λ` with `|λ| ≤ 1` and leaves the populations alone. This is **dephasing**, the simplest form of decoherence ([§10.3.1](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit)). Starting from `|+⟩`,

    ρ(λ) = [[½, λ/2], [λ/2, ½]],     r = (λ, 0, 0),     Tr ρ² = (1 + λ²)/2,

and the Bloch vector shrinks along `x` toward the centre. The book's image for decoherence fits: a whisper lost in a crowd. The phase relation is a whisper between the two components, each random kick from the environment one more voice in the crowd; the populations, the loud part of the signal, are still heard perfectly.

**Example 1.9** (Dephasing shrinks the coherence). The off-diagonal elements of `|+⟩⟨+|` are scaled by `λ = 1, 0.6, 0.2, 0`. The eigenvalues are `(1 ± λ)/2`, so the entropy is the binary entropy of `(1 + λ)/2`:

@@OUT 1.9@@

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

@@OUT 1.10@@

One deck has three "up" cards for every "down" card; the other has equal numbers of two tilted cards. Shuffled, they are the same deck for every purpose.

#### The Hughston–Jozsa–Wootters Theorem

Hughston, Jozsa and Wootters (1993) found all ensembles with a given `ρ`. Carry the weights in unnormalized vectors, `|ψ̃_i⟩ = √p_i |ψ_i⟩`, so that `ρ = Σ_i |ψ̃_i⟩⟨ψ̃_i|`. Two ensembles `{|ψ̃_i⟩}` and `{|φ̃_j⟩}` give the same `ρ` if and only if

    |φ̃_j⟩ = Σ_i u_ji |ψ̃_i⟩

for a unitary matrix `u`, after padding the shorter list with zero vectors. The "if" direction is one line:

    Σ_j |φ̃_j⟩⟨φ̃_j| = Σ_{i,i′} (Σ_j u_ji u_ji′*) |ψ̃_i⟩⟨ψ̃_i′| = Σ_{i,i′} (u†u)_i′i |ψ̃_i⟩⟨ψ̃_i′| = Σ_i |ψ̃_i⟩⟨ψ̃_i|.

Unitarity is exactly what cancels the cross terms. For "only if", expand both lists in the weighted eigenvectors `√λ_k |k⟩` of `ρ`; the condition `Σ_i |ψ̃_i⟩⟨ψ̃_i| = Σ_k λ_k |k⟩⟨k|` says that each coefficient matrix has orthonormal columns, and two such matrices are related by a unitary. The theorem is also a recipe: apply any unitary, and read off the weights `q_j = ⟨φ̃_j|φ̃_j⟩` and states `|φ_j⟩ = |φ̃_j⟩/√q_j`. There are infinitely many ensembles, with any number of members from the rank of `ρ` upward.

**Example 1.11** (Hughston–Jozsa–Wootters: ensembles from a unitary). The Hadamard matrix `H = [[1, 1], [1, −1]]/√2` maps `√(3/4)|0⟩, √(1/4)|1⟩` to `√½|a⟩, √½|b⟩`. The 3 × 3 Fourier matrix `F_ji = ω^{ij}/√3`, `ω = e^{2πi/3}`, applied to `√(3/4)|0⟩, √(1/4)|1⟩, 0`, gives `|φ̃_j⟩ = (√(3/4)|0⟩ + ω^j √(1/4)|1⟩)/√3`, each of weight `⅓`:

@@OUT 1.11@@

The three states lie on the circle of height ½ on the Bloch sphere, 120° apart, and their centre of mass is again `(0, 0, ½)`. Geometrically: any set of points on the sphere whose weighted centre of mass is `r` is an ensemble for the state `r`, and the unitary is the bookkeeping that reaches every such set.

#### No Experiment Can Tell

Every statistic is a function of `ρ`, so these ensembles are indistinguishable by any experiment on the systems they produce. This is a theorem, not a limitation of technology.

**Example 1.12** (No measurement tells the ensembles apart). The program draws 1000 seeded random observables and computes each ensemble's average `Σ_k p_k ⟨ψ_k|A|ψ_k⟩` without forming `ρ`, then measures each ensemble in a random orthonormal basis:

@@OUT 1.12@@

The fact has teeth. If a distant partner could choose remotely which of two ensembles with the same `ρ` your source emits, and the ensembles were distinguishable, you could read the choice from your data and a message would travel without a signal. §1.3.1 shows that an entangled partner can make exactly this choice; the indistinguishability is why entanglement cannot signal (the quantum mechanics book, §12.4.3). It also changes what "the state" means. Preparations that can never be told apart are the same state; the ensemble is a story about how `ρ` was made, and many stories fit.

#### Exercises

**Exercise 1.9.** Find an ensemble of two pure states, with weights ½ each, for the state of Example 1.6, `r = (0.3, 0, 0.4)`.

<details><summary>Answer</summary>

The state must be the midpoint of a chord with both ends on the sphere. Take a direction `u ⊥ r`, say `u = ŷ`, and end points `r ± tu`, on the sphere when `|r|² + t² = 1`: `t = √0.75 = 0.866025`. The pure states have Bloch vectors `(0.3, ±0.866025, 0.4)`, of length `√(0.09 + 0.75 + 0.16) = 1`. Every `u ⊥ r` gives another pair.

</details>

**Exercise 1.10.** Use the 4 × 4 Fourier matrix `F_ji = i^{ij}/2` to build a four-member ensemble for `diag(3/4, 1/4)`. Where are its states on the Bloch sphere?

<details><summary>Answer</summary>

Applied to `√(3/4)|0⟩, √(1/4)|1⟩, 0, 0` it gives `|φ̃_j⟩ = (√(3/4)|0⟩ + i^j √(1/4)|1⟩)/2`, each of weight `(¾ + ¼)/4 = ¼`. The states `√(3/4)|0⟩ + i^j √(1/4)|1⟩` have Bloch vectors at height ½ and azimuths 0°, 90°, 180° and 270°, the corners of a square on the circle of Example 1.11. Their centre of mass is `(0, 0, ½)`, and the program confirms the mixture.

</details>

