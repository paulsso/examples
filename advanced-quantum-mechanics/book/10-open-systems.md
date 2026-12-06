# Chapter 10 — Open Quantum Systems and Decoherence

Every system in a laboratory is open. An atom in a trap emits into the vacuum electromagnetic field; a superconducting qubit feels every stray defect in its chip; a cavity photon leaks through the mirrors. The Schrödinger equation of the earlier chapters is exact only for a system so well isolated that its surroundings can be forgotten. When they cannot, the system alone has no wave function. It has a density operator, which evolves by a rule that is not unitary: populations relax, coherences die, and pure states become mixed.

This chapter starts from the one thing that is certainly true, that the system and its environment together evolve unitarily, and asks what that implies for the system alone. The answer has two layers. The first is the **quantum channel**: every physical map of states can be written as `Σ_k K_k ρ K_k†`, and such maps are characterised exactly by a property called complete positivity. The second is dynamics: when the environment forgets quickly, the channels of successive time steps compose, and their generator takes one universal shape, the **Lindblad master equation**. With it the chapter computes the relaxation times `T₁` and `T₂` of a qubit, the power-broadened line of a driven atom, the death of a Schrödinger cat in a leaky cavity, and the quantum Zeno effect.

After the chapter you will be able to derive a channel from a model of its environment, test a map for complete positivity with the Choi matrix, solve a Lindblad equation for a few-level system, explain why `T₂ ≤ 2T₁`, and estimate how fast a macroscopic superposition decoheres. The chapter rests on the density operator and partial trace of [Chapter 1](01-density-operators.md#131-the-partial-trace) and on the golden rule of [Chapter 4](04-golden-rule.md), which supplies the rates, and it prepares the noisy channels of [Chapter 11](11-quantum-information.md). The quantum mechanics book introduced the reduced density matrix in its §12.3.3 and the driven two-level system in its §7.4.1; both reappear here with dissipation added.

Units are `ħ = 1`, with rates and times in any consistent unit (usually `Γ = 1` or `T₁ = 1`), except in Example 10.9, which is in SI. The qubit convention is the module's: `|0⟩` is the ground state, `|1⟩` the excited state, `σ₋ = |0⟩⟨1|`, and `σ_z = diag(1, −1)`, so the ground state has Bloch component `r_z = +1`. The chapter uses its own block of functions in `aqm.py`, from `apply_kraus` and `choi_matrix` to `lindblad_evolve` and `zeno_survival`. The notebook `ch10-open-systems.ipynb` draws the figures described here in words, and the program `book/examples/ch10.py` prints and checks every number quoted below.

## 10.1 Quantum Channels

A quantum channel is the most general thing that can happen to a state between preparation and measurement: a unitary, a measurement whose result is discarded, a photon lost to a mirror. This sub chapter shows that every channel comes from a unitary on a larger space, and identifies the property, complete positivity, that separates physical maps from impostors.

### 10.1.1 From a Unitary on Two Systems to a Map on One

The starting point is a system `S` with Hilbert space of dimension `d` and an environment `E`, prepared separately, then allowed to interact, then separated again. Only `S` is observed.

#### Tracing Out the Environment

Let the initial state be the product `ρ_S ⊗ |e⟩⟨e|`, with the environment in a fixed pure state `|e⟩`. A joint unitary `U` acts, and afterwards only the system is measured. Every statistic of a measurement on `S` alone is computed from the reduced density operator, the partial trace over `E` that [Chapter 1](01-density-operators.md#131-the-partial-trace) introduced:

    ρ_S′ = Tr_E[U(ρ_S ⊗ |e⟩⟨e|)U†].

Take the partial trace in an orthonormal basis `{|k⟩}` of the environment. Each term `⟨k|_E U |e⟩_E` is an operator on the system alone: it takes a system ket, attaches `|e⟩`, applies `U`, and projects the environment onto `|k⟩`. Call it `K_k`. Then

    ρ_S′ = Σ_k ⟨k|U|e⟩ ρ_S ⟨e|U†|k⟩ = Σ_k K_k ρ_S K_k†,      K_k = ⟨k|_E U |e⟩_E.

This is the **Kraus representation**, and the `K_k` are the **Kraus operators**. They obey one constraint, which comes from the unitarity of `U`:

    Σ_k K_k†K_k = Σ_k ⟨e|U†|k⟩⟨k|U|e⟩ = ⟨e|U†U|e⟩ = I.

The completeness of the environment basis, `Σ_k |k⟩⟨k| = I_E`, did the work. The constraint is what keeps the trace: `Tr ρ_S′ = Tr(Σ_k K_k†K_k ρ_S) = Tr ρ_S`.

A useful reading: suppose somebody measures the environment in the basis `{|k⟩}`. Outcome `k` occurs with probability `p_k = Tr(K_k ρ K_k†)` and leaves the system in `K_k ρ K_k†/p_k`. Nobody tells us the result, so we average over it, and the average is the Kraus sum. In the language of [Chapter 1](01-density-operators.md#111-from-state-vectors-to-density-operators), the final state is a weighted deck of cards, one card per record the environment may hold. Whether anyone reads the environment makes no difference to the system, which is the no-signalling theorem of the quantum mechanics book, §12.4.3, in another guise.

**Example 10.1** (Kraus operators of a beam splitter). A two-level atom in its excited state `|1⟩` can hand its excitation to an initially empty mode of the environment, `|0⟩_E`. Model this with the "beam-splitter" unitary

    |0⟩|0⟩_E → |0⟩|0⟩_E,      |1⟩|0⟩_E → √(1−p) |1⟩|0⟩_E + √p |0⟩|1⟩_E,

completed to a unitary on the four-dimensional space by rotating the pair `{|10⟩, |01⟩}` and leaving `|11⟩` alone. The Kraus operators are the blocks `⟨k|U|0⟩_E`. Reading off the coefficients of `|0⟩_E` gives `K₀ = |0⟩⟨0| + √(1−p)|1⟩⟨1|`, and the coefficient of `|1⟩_E` gives `K₁ = √p |0⟩⟨1|`. The program builds `U` with `p = 0.3`, extracts the Kraus operators with `kraus_from_unitary(u, env_state, d_sys, d_env)`, and checks the Kraus sum against the explicit partial trace of the dilation for the input `|+⟩⟨+|`, `|+⟩ = (|0⟩ + |1⟩)/√2`:

```text
--- Example 10.1: Kraus operators of a beam splitter
p = 0.3: K0 = diag(1.000000, 0.836660), K1 = 0.547723 |0><1|
sum K^+ K = I: True
Tr_E[U(rho (x) |0><0|)U^+] for rho = |+><+|:
    0.650000  0.418330
    0.418330  0.350000
partial trace = Kraus sum to 1e-15: True
```

`K₀ = diag(1, 0.836660)` and `K₁ = 0.547723 |0⟩⟨1|`, as predicted. The final state has ground population `(1 + p)/2 = 0.65` and coherence `√(1−p)/2 = 0.418330`.

#### Amplitude Damping as a Channel

The channel of Example 10.1 is **amplitude damping**, the model of energy loss: a spontaneously emitting atom, a photon leaking from a cavity, a superconducting qubit relaxing. With `K₀` and `K₁` as above (the module's `kraus_amplitude_damping(p)`), a general qubit state

    ρ = [[ρ₀₀, ρ₀₁], [ρ₁₀, ρ₁₁]]

goes to

    ρ′ = [[ρ₀₀ + pρ₁₁, √(1−p) ρ₀₁], [√(1−p) ρ₁₀, (1−p)ρ₁₁]].

The excited population is reduced by the factor `1 − p` and moved to the ground state. The coherence is reduced only by `√(1−p)`. The reason is that `ρ₀₁` is a product of two amplitudes, `c₀c₁*`, and only one of them, `c₁`, is damped. This "half rate for coherences" will reappear as `T₂ = 2T₁` in [§10.3.1](#1031-relaxation-and-dephasing-of-a-qubit).

The Bloch picture is the clearest. Write `ρ = (I + r·σ)/2` as in the quantum mechanics book, §8.3.1, with our convention that the ground state sits at the north pole `r_z = +1`. The transformation above reads

    (r_x, r_y, r_z) → (√(1−p) r_x, √(1−p) r_y, p + (1−p) r_z).

It is an affine map: a squeeze toward the `z` axis, by `√(1−p)` sideways and `1 − p` vertically, then a shift of `p` toward the north pole. The ball becomes an ellipsoid that touches the sphere only at the ground state, the one state the channel leaves alone.

**Example 10.2** (Amplitude damping shrinks the Bloch ball). The program applies the channel with `p = 0.3` to five states and compares the Bloch vectors with the affine formula:

```text
--- Example 10.2: Amplitude damping shrinks the Bloch ball
p = 0.3:   state      r before               r after
          |0>    ( 0.000,  0.000,  1.000)   ( 0.000,  0.000,  1.000)
          |1>    ( 0.000,  0.000, -1.000)   ( 0.000,  0.000, -0.400)
          |+>    ( 1.000,  0.000,  0.000)   ( 0.837,  0.000,  0.300)
          |+i>   ( 0.000,  1.000,  0.000)   ( 0.000,  0.837,  0.300)
          I/2    ( 0.000,  0.000,  0.000)   ( 0.000,  0.000,  0.300)
```

The excited state moves from the south pole to `r_z = −0.4`, not to the centre, and `I/2` is pushed up to `r_z = 0.3`. Equatorial states shrink sideways by `0.837` and rise by `0.3`. Repeating the channel drives every state to the north pole: a system in contact with a zero-temperature environment ends in its ground state.

#### The Freedom in the Kraus Operators

The Kraus operators of a channel are not unique. Measuring the environment in a different basis changes the individual `K_k` (each is now a different combination of the old ones) but not the averaged result. Concretely, if `W` is any unitary matrix, the operators `K′_j = Σ_k W_jk K_k` give

    Σ_j K′_j ρ K′_j† = Σ_{k,l} (Σ_j W_jk W*_jl) K_k ρ K_l† = Σ_k K_k ρ K_k†,

because `Σ_j W_jk W*_jl = (W†W)_lk = δ_kl`. The converse is also true: two Kraus sets describe the same channel only if they are related this way, with the shorter list padded by zero operators. This is the same freedom that [Chapter 1](01-density-operators.md#122-one-density-operator-many-ensembles) found for ensembles: many decks of cards give the same density matrix, and they are related by a unitary mixing of their (unnormalised) states.

**Example 10.3** (Two Kraus sets, one channel). Pure dephasing destroys coherence without moving populations. Two natural models are (A) "with probability `q` a random `σ_z` kick", with Kraus operators `√(1−q) I` and `√q σ_z`, and (B) "the environment learns whether the qubit is excited, with partial reliability", with `diag(1, √(1−λ))` and `diag(0, √λ)`. Both leave populations alone and multiply the coherence by a factor: `1 − 2q` for (A), because the `σ_z` kick flips its sign, and `√(1−λ)` for (B). They agree when `(1 − 2q)² = 1 − λ`. For `q = 0.1` that means `λ = 0.36`. The program checks the two channels on 20 random states and finds the unitary that mixes one set into the other:

```text
--- Example 10.3: Two Kraus sets, one channel
set A: sqrt(1-q) I, sqrt(q) sigma_z with q = 0.1
set B: diag(1, sqrt(1-lambda)), diag(0, sqrt(lambda)) with lambda = 0.36
same output on 20 random states (to 1e-15): True
coherence factor of both: 0.8000 (= 1 - 2q = sqrt(1 - lambda))
mixing matrix W: 0.9487  0.3162  0.3162  -0.9487
```

The mixing matrix is `W = [[√0.9, √0.1], [√0.1, −√0.9]]`, a reflection. Random kicks and a partial measurement are different stories about the environment, but nothing done to the qubit alone can tell them apart. The physics is in the channel, not in the story.

#### Exercises

**Exercise 10.1.** The **depolarizing channel** replaces the state by `I/2` with probability `p`: `Φ(ρ) = (1 − p)ρ + p I/2`. Show that `K₀ = √(1 − 3p/4) I`, `K_i = √(p/4) σ_i` (`i = x, y, z`) is a Kraus representation, and find the action on the Bloch vector. Check numerically for `p = 0.4`.

<details><summary>Answer</summary>

Completeness: `Σ K†K = (1 − 3p/4)I + 3(p/4)I = I`, since each `σ_i² = I`. The identity `Σ_i σ_i ρ σ_i = 2 Tr(ρ) I − ρ` (check it on `I` and on each `σ_j`: `Σ_i σ_iσ_jσ_i = σ_j − 2σ_j = −σ_j`) gives `Φ(ρ) = (1 − 3p/4)ρ + (p/4)(2I − ρ) = (1 − p)ρ + pI/2`. On the Bloch vector, `r → (1 − p) r`: a uniform shrink of the ball toward its centre. For `p = 0.4`, `r → 0.6 r`, which the program confirms on a test vector.

</details>

**Exercise 10.2.** In model (A) of Example 10.3, what value of `q` destroys the coherence completely? Give the environment's interpretation, and explain why the populations are untouched for every `q`.

<details><summary>Answer</summary>

The coherence factor `1 − 2q` vanishes at `q = ½`, where the channel is `ρ → (ρ + σ_zρσ_z)/2 = diag(ρ₀₀, ρ₁₁)`. In model (B) the same channel is `λ = 1`: the environment learns with certainty whether the qubit is excited, which is a complete measurement of `σ_z` whose result is discarded. Populations are diagonal elements in the `σ_z` basis, and every Kraus operator in both models commutes with `σ_z`, so `⟨0|Φ(ρ)|0⟩ = Σ_k |⟨0|K_k|0⟩|² ρ₀₀ = ρ₀₀`. A measurement of `σ_z` cannot change the statistics of `σ_z`.

</details>

**Exercise 10.3.** (a) Show that a map `ρ → Σ_k K_k ρ K_k†` preserves the trace of every `ρ` if and only if `Σ_k K_k†K_k = I`. (b) Argue that any channel on a `d`-dimensional system can be written with at most `d²` Kraus operators, so that an environment of dimension `d²` always suffices.

<details><summary>Answer</summary>

(a) `Tr Φ(ρ) = Tr(Mρ)` with `M = Σ_k K_k†K_k`. This equals `Tr ρ` for all `ρ` exactly when `Tr((M − I)ρ) = 0` for all `ρ`; density matrices span the Hermitian matrices, so `M = I`. (b) Form the Gram matrix `G_kl = Tr(K_k†K_l)`. Its rank is at most `d²`, the dimension of the space of `d × d` matrices. Diagonalise it with a unitary `W`: the operators `K′_j = Σ_k W_jk K_k` are orthogonal, and those belonging to zero eigenvalues have zero norm. At most `d²` survive, and by the unitary freedom they give the same channel; one environment state per Kraus operator suffices. [§10.1.2](#1012-complete-positivity-and-the-choi-test) sharpens the count to the rank of the Choi matrix.

</details>

### 10.1.2 Complete Positivity and the Choi Test

Not every linear map on density matrices is a channel. The Kraus form guarantees two properties: the trace is kept, and positive matrices are sent to positive matrices. A subtler third property turns out to be essential, and it is this property that the Kraus form captures exactly.

#### Positive Is Not Enough

A linear map `Φ` is **positive** if `Φ(ρ) ≥ 0` whenever `ρ ≥ 0`. Positivity and trace preservation seem to be all a physical map needs. But the system may be entangled with a **bystander** `B` that the map does not touch, and then `id_B ⊗ Φ` must also send states to states. A map for which `id_n ⊗ Φ` is positive for every `n` is **completely positive** (CP); a channel is a **completely positive, trace-preserving (CPTP)** map.

The standard counterexample is the transpose, `T(ρ) = ρᵀ`. It is positive, since a matrix and its transpose have the same eigenvalues. On the Bloch sphere it sends `(r_x, r_y, r_z)` to `(r_x, −r_y, r_z)`, a mirror reflection, which maps the ball onto itself. But a reflection is not a rotation, and the mismatch shows once entanglement is present. A mirror image of a right glove is a perfectly good left glove; but if it was chained to a left glove that the mirror does not see, the pair becomes two left gloves, which no rotation of the original pair can produce.

**Example 10.4** (Transposing half of a Bell state). Let `|Φ⁺⟩ = (|00⟩ + |11⟩)/√2` and apply the transpose to the second qubit only. In components, `(id ⊗ T)` sends `|i⟩⟨j| ⊗ |k⟩⟨l|` to `|i⟩⟨j| ⊗ |l⟩⟨k|`. Since `|Φ⁺⟩⟨Φ⁺| = ½ Σ_ij |i⟩⟨j| ⊗ |i⟩⟨j|`, the result is `½ Σ_ij |i⟩⟨j| ⊗ |j⟩⟨i|`, which is `SWAP/2`. The SWAP operator has eigenvalue `+1` on the three symmetric states and `−1` on the singlet:

```text
--- Example 10.4: Transposing half of a Bell state
transpose of 1000 random qubit states: spectrum unchanged: True
(id (x) T)|Phi+><Phi+| eigenvalues: -0.5000  0.5000  0.5000  0.5000
```

A "density matrix" with eigenvalue `−½` would assign probability `−½` to the singlet. The transpose is positive but not CP, and so it is not a channel. The same computation is the Peres test for entanglement of [Chapter 1](01-density-operators.md#132-the-schmidt-decomposition) (Peres 1996), which works precisely because the transpose is positive but not CP.

#### The Choi Matrix

Complete positivity seems to require checking every bystander dimension. Choi's theorem reduces it to one finite test. Define the **Choi matrix** of a linear map `Φ` on `d × d` matrices,

    J(Φ) = Σ_ij |i⟩⟨j| ⊗ Φ(|i⟩⟨j|),

a `d² × d²` matrix. It is `(id ⊗ Φ)` applied to the unnormalised maximally entangled state `|Ω⟩⟨Ω|`, `|Ω⟩ = Σ_i |ii⟩`. **Choi's theorem**: `Φ` is completely positive if and only if `J(Φ) ≥ 0`.

One direction is immediate: if `Φ` is CP, `id ⊗ Φ` maps the positive `|Ω⟩⟨Ω|` to something positive. Conversely, suppose `J ≥ 0` and write `J = Σ_k |v_k⟩⟨v_k|` with unnormalised eigenvectors `|v_k⟩ = √λ_k |u_k⟩`. Each `|v_k⟩` can be written as `(I ⊗ K_k)|Ω⟩` for a unique matrix `K_k`, namely `⟨a|K_k|i⟩ = (⟨i| ⊗ ⟨a|)|v_k⟩`. Then `J = Σ_k (I ⊗ K_k)|Ω⟩⟨Ω|(I ⊗ K_k†)`, and comparing the blocks `|i⟩⟨j| ⊗ ·` gives `Φ(|i⟩⟨j|) = Σ_k K_k|i⟩⟨j|K_k†`. By linearity `Φ(ρ) = Σ_k K_k ρ K_k†`, a Kraus form, hence CP. One entangled input, correlated with every input basis at once, exposes any failure of complete positivity.

The module builds `J` exactly as defined, by feeding the map the matrix units `|a⟩⟨b|`:

```python
def choi_matrix(channel, d):
    j = np.zeros((d * d, d * d), dtype=complex)
    for a in range(d):
        for b in range(d):
            e = np.zeros((d, d), dtype=complex)
            e[a, b] = 1
            j += np.kron(e, channel(e))
    return j
```

**Example 10.5** (Choi matrices of amplitude damping and the transpose). For amplitude damping, `J = Σ_k (I ⊗ K_k)|Ω⟩⟨Ω|(I ⊗ K_k)†`. The two vectors are `(I ⊗ K₀)|Ω⟩ = |00⟩ + √(1−p)|11⟩`, with squared norm `2 − p`, and `(I ⊗ K₁)|Ω⟩ = √p |10⟩`, with squared norm `p`. They are orthogonal, so they are eigenvectors of `J` with eigenvalues `2 − p` and `p`, and the other two eigenvalues vanish. For the transpose, `J = Σ_ij |i⟩⟨j| ⊗ |j⟩⟨i| = SWAP`, with eigenvalues `{−1, 1, 1, 1}`. The program confirms both with `choi_matrix`:

```text
--- Example 10.5: Choi matrices of amplitude damping and the transpose
amplitude damping, p = 0.3: Choi eigenvalues 0.0000  0.0000  0.3000  1.7000
transpose:                  Choi eigenvalues -1.0000  1.0000  1.0000  1.0000
```

For `p = 0.3` the eigenvalues `{0, 0, 0.3, 1.7}` are all non-negative, so amplitude damping is CP, as it must be, having been built from a unitary. The transpose fails by one eigenvalue. Note also that `Tr J = d = 2` for the trace-preserving map: `Tr J = Σ_i Tr Φ(|i⟩⟨i|) = Σ_i 1`.

#### Stinespring's Dilation

Example 10.1 went from a unitary to a channel. Stinespring's theorem says the road runs both ways: every CPTP map is the reduced dynamics of some unitary on the system and an environment. The proof is a construction. Given Kraus operators `K_1, …, K_r` with `Σ K_k†K_k = I`, define the map

    V|ψ⟩ = Σ_k K_k|ψ⟩ ⊗ |k⟩_E

from the system into system ⊗ environment, with an `r`-dimensional environment. It is an **isometry**: `V†V = Σ_k K_k†K_k = I`, so it preserves inner products. An isometry is a unitary restricted to the subspace where the environment starts in `|0⟩_E`; completing it to a full unitary is the column completion of [Chapter 1](01-density-operators.md#143-naimark-dilation-and-information) used there for Naimark's theorem. Tracing out the environment gives `Tr_E(VρV†) = Σ_k K_k ρ K_k†`.

Together with Choi's theorem, this closes a circle of equivalences:

| Description | What it is |
|---|---|
| unitary dilation (Stinespring) | `ρ → Tr_E[U(ρ ⊗ ρ_E)U†]`, `ρ_E` pure |
| Kraus form | `ρ → Σ_k K_kρK_k†`, `Σ K_k†K_k = I` |
| Choi matrix | `J ≥ 0`, `Tr_out J = I` |
| abstract property | completely positive and trace preserving |

Each line implies the others. The quantum channel is the open-system counterpart of the unitary operator: the most general physically allowed evolution.

**Example 10.6** (Kraus operators recovered from a Choi matrix). The program diagonalises the Choi matrix of Example 10.5, keeps the eigenvectors with non-zero eigenvalue, reshapes each `√λ_k |u_k⟩` into a `2 × 2` matrix as in the proof of Choi's theorem, and assembles the Stinespring isometry `V = Σ_k K_k ⊗ |k⟩`:

```text
--- Example 10.6: Kraus operators recovered from a Choi matrix
rank of J = 2 -> 2 Kraus operators
  K'_0 = 0.000000  0.547723  0.000000  0.000000 (moduli)
  K'_1 = 1.000000  0.000000  0.000000  0.836660 (moduli)
same channel on 20 random states: True;  V^+V = I: True  (V is 4 x 2)
```

The rank of `J` is 2, so two Kraus operators suffice, and the recovered ones are `√p |0⟩⟨1|` and `diag(1, √(1−p))` up to phases, in the order the eigenvalue solver chose. The isometry is a `4 × 2` matrix with `V†V = I`. The minimal environment for any channel has the dimension of the rank of its Choi matrix.

#### Exercises

**Exercise 10.4.** Consider the family `Φ_λ(ρ) = λρ + (1 − λ) Tr(ρ) I/2` for real `λ`. (a) For which `λ` is `Φ_λ` positive? (b) Compute the eigenvalues of its Choi matrix and find the range of `λ` for which it is CP. (c) The **universal NOT**, `λ = −1`, sends every Bloch vector `r` to `−r`. Is it a channel?

<details><summary>Answer</summary>

(a) On the Bloch vector, `r → λr`, which stays in the ball for every state exactly when `|λ| ≤ 1`. (b) `J = λ Σ_ij |i⟩⟨j| ⊗ |i⟩⟨j| + (1 − λ) I ⊗ I/2 = 2λ|Φ⁺⟩⟨Φ⁺| + (1 − λ)I/2`. On `|Φ⁺⟩` the eigenvalue is `2λ + (1 − λ)/2 = (1 + 3λ)/2`; on the three states orthogonal to it, `(1 − λ)/2`. Both are non-negative for `−1/3 ≤ λ ≤ 1`. (c) At `λ = −1` the eigenvalues are `−1, 1, 1, 1`: the universal NOT is positive but not CP, and no physical device implements it. It is the point reflection of the ball, which, like the mirror reflection of the transpose, is not a rotation. The program checks the eigenvalues for `λ = −1, −1/3, ½`.

</details>

**Exercise 10.5.** Show that for any trace-preserving map, `Tr_out J = I`, where `Tr_out` traces over the second (output) factor, and that `Tr_in J = Φ(I)`. Evaluate both for amplitude damping with `p = 0.3`.

<details><summary>Answer</summary>

`Tr_out J = Σ_ij |i⟩⟨j| Tr Φ(|i⟩⟨j|) = Σ_ij |i⟩⟨j| δ_ij = I`, using `Tr Φ(X) = Tr X`. `Tr_in J = Σ_i Φ(|i⟩⟨i|) = Φ(I)`. For amplitude damping `Φ(I) = diag(1 + p, 1 − p) = diag(1.3, 0.7)`: the channel is not **unital** (it does not keep `I/2` fixed), because it pushes everything toward the ground state. The program checks both partial traces.

</details>

**Exercise 10.6.** Why is a single entangled input, `|Ω⟩ = Σ_i |ii⟩`, enough to detect any failure of complete positivity, while no unentangled input can detect it?

<details><summary>Answer</summary>

By Choi's theorem, `J ≥ 0` already implies complete positivity for every bystander, so if any input reveals a negative eigenvalue, `|Ω⟩⟨Ω|` does too: it correlates a bystander index with every matrix unit `|i⟩⟨j|` at once. A product input `σ ⊗ ρ` goes to `σ ⊗ Φ(ρ)`, which is positive whenever `Φ` is merely positive. Complete positivity concerns how the map treats correlations, and only correlated inputs probe it.

</details>

## 10.2 The Lindblad Master Equation

A channel describes one interval of time; dynamics needs a family `Φ_t` and an equation that generates it. This sub chapter derives that equation, shows how the module solves it exactly, and shows what goes wrong when its one essential condition, non-negative rates, is violated.

### 10.2.1 From Kraus Steps to a Generator

The derivation rests on one physical assumption about the environment and one mathematical step: expanding a short-time channel to first order.

#### The Markov Approximation

An environment carries information away from the system. If it is large and its correlations decay fast, the information never comes back, and what the system does next depends only on its present state. This is the **Markov approximation**: the environment is a river that carries away whatever falls in, not a pond whose ripples return. Then evolving for `t` and then for `s` is the same as evolving for `t + s`:

    Φ_{t+s} = Φ_s ∘ Φ_t,      Φ₀ = id.

A family with this property is a **dynamical semigroup** ("semi" because `Φ_t` has no inverse channel), and its members are exponentials of one generator, `Φ_t = e^{𝓛t}`, as unitaries are `e^{−iHt}`. The requirement is that the environment's correlation time be short compared with `1/γ`. Breuer and Petruccione (2002) derive the master equation from microscopic models under these conditions (the Born–Markov and rotating-wave approximations).

**Example 10.7** (The semigroup law for amplitude damping). Two amplitude-damping channels with decay probabilities `p₁` and `p₂` multiply the excited population by `(1 − p₁)(1 − p₂)` and the coherence by the square root of that, so their composition is amplitude damping with `1 − p = (1 − p₁)(1 − p₂)`. A semigroup with this law must have `1 − p = e^{−γt}`. The program checks the composition, then compares the Lindblad propagator for `L = σ₋` at `γt = −ln(1 − p)` with the Kraus channel of Example 10.1:

```text
--- Example 10.7: The semigroup law for amplitude damping
p = 0.3 then p = 0.5: one channel with p = 0.65  (1 - p = 0.7 x 0.5)
Lindblad, L = sigma_-, gamma t = -ln(1 - p) = 0.356675: exp(L t) = Kraus superoperator to 1e-13: True
```

The beam-splitter unitary of Example 10.1, with `p = 0.3`, is the exact one-step channel of continuous decay over `γt = 0.356675`. Decay probability per step compounds, exactly as radioactive survival probabilities multiply.

#### Deriving the Lindblad Form

Consider one short step `dt` of a semigroup. The channel differs from the identity by `O(dt)`, so one Kraus operator is close to `I` and the others are small. Write the most general such set as

    K₀ = I − (iH + ½ Σ_k γ_k L_k†L_k) dt,      K_k = √(γ_k dt) L_k   (k ≥ 1),

with `H` Hermitian. The square roots in `K_k` are forced: `K_k ρ K_k†` must be of order `dt`, so `K_k` is of order `√dt`. The anti-Hermitian part of `K₀`'s correction is called `−iH dt`, and its Hermitian part is fixed by completeness: `K₀†K₀ + Σ_k K_k†K_k = I − Σγ_k L_k†L_k dt + Σγ_k L_k†L_k dt + O(dt²) = I + O(dt²)`. Applying the step to `ρ` and keeping first order,

    ρ + dρ = K₀ρK₀† + Σ_k K_kρK_k†
           = ρ − i[H, ρ]dt − ½Σ_k γ_k{L_k†L_k, ρ}dt + Σ_k γ_k L_kρL_k† dt.

Dividing by `dt` gives the **Lindblad** or **GKSL master equation** (ħ = 1):

    dρ/dt = −i[H, ρ] + Σ_k γ_k (L_k ρ L_k† − ½{L_k†L_k, ρ}).

The first term is the von Neumann equation; `H` may include energy shifts caused by the environment (the Lamb shift is one). The `L_k` are the **jump operators** and the `γ_k ≥ 0` their rates. The term `L_kρL_k†` is the "jump": `σ₋` takes `|1⟩` to `|0⟩`. The anticommutator is the "no-jump" backaction: seeing no jump slightly reduces the weight of the states from which jumps occur. Picture a leaky bucket: water leaves through the hole (the jump term) and the level drops accordingly (the anticommutator), two entries in the books for the same water, which is why the trace is conserved.

Gorini, Kossakowski and Sudarshan and, independently, Lindblad proved the converse: a semigroup `e^{𝓛t}` is CPTP for all `t ≥ 0` if and only if its generator can be written in this form with all `γ_k ≥ 0`.

**Example 10.8** (One Kraus step of length dt). For `H = σ_x/2` and `L = σ₋` (`γ = 1`), write `M = iH + ½L†L`, so `K₀ = I − M dt`. The program applies the two-operator step to `|+⟩⟨+|` and compares with the exact propagator `e^{𝓛 dt}` for three step sizes. It also measures how badly the step violates completeness:

```text
--- Example 10.8: One Kraus step of length dt
    dt      |step - exact|   ratio   |sum K^+K - I| / dt^2
   0.100   3.747e-03              0.500000
   0.050   9.373e-04        4.00  0.500000
   0.025   2.344e-04        4.00  0.500000
```

The one-step error falls by 4 when `dt` halves: it is `O(dt²)`, and the Kraus step is a first-order method. The completeness defect is exactly `M†M dt²`, so the step is a channel only to first order. This is why the module exponentiates the generator instead, as [§10.2.2](#1022-the-superoperator-and-its-exponential) explains.

#### Rates from the Golden Rule

The rates `γ_k` are not free parameters: for weak coupling they are the golden-rule rates of [§4.3.1](04-golden-rule.md#431-from-a-probability-to-a-rate), `Γ = 2π|V|²ρ(E)`, the rate at which the bucket leaks into a continuum. For spontaneous emission the continuum is the photon modes, and the rate is the Einstein coefficient

    A = ω³|d|²/(3πε₀ħc³),      d = e⟨f|r|i⟩   (SI).

**Example 10.9** (The rate of a Lindblad term from the golden rule). For hydrogen `2p → 1s`, `ħω = (3/8)E_h` and `|⟨1s|r|2p m⟩|² = 2¹⁵/3¹⁰ a₀²` for each `m`, which collapses to `A = (2/3)⁸α⁵m_ec²/ħ`. The program evaluates `spontaneous_emission_rate` with the radial integral from `radial_dipole_integral`:

```text
--- Example 10.9: The rate of a Lindblad term from the golden rule
hydrogen 2p -> 1s: gamma = 6.2683e+08 s^-1, T1 = 1/gamma = 1.595 ns
natural linewidth gamma/2pi = 99.76 MHz, transition frequency omega/2pi = 2.4674e+15 Hz
omega/gamma = 2.47e+07  (the bath forgets in ~1/omega, the atom decays in 1/gamma)
```

The Lindblad description of hydrogen `2p` is `L = σ₋` with `γ = 6.2683 × 10⁸ s⁻¹`, `T₁ = 1.595 ns`. The ratio `ω/γ = 2.47 × 10⁷` justifies the Markov approximation: the vacuum field forgets in about an optical period, `1/ω`, ten million times faster than the atom decays. The same ratio makes the rotating-wave approximation excellent.

#### Exercises

**Exercise 10.7.** Show that the Lindblad generator is unchanged by the shift `L → L + c` (`c` a complex number) together with `H → H − (iγ/2)(c*L − cL†)`. What does this say about the split between "Hamiltonian" and "dissipative" parts?

<details><summary>Answer</summary>

Expand both pieces. The jump term gains `c*Lρ + cρL† + |c|²ρ`, and the anticommutator term loses `½(cL†ρ + cρL† + c*Lρ + c*ρL) + |c|²ρ`. The difference is `½c*(Lρ − ρL) − ½c(L†ρ − ρL†) = ½[c*L − cL†, ρ]`. Multiplied by `γ`, this is `−i[ΔH, ρ]` with `ΔH = (iγ/2)(c*L − cL†)`, a Hermitian operator, and the shifted Hamiltonian `H − ΔH` cancels it. So the split of a generator into a commutator and a dissipator is not unique; only the whole generator is physical, and a jump operator can always be made traceless by such a shift. The program checks the invariance for a random `3 × 3` example.

</details>

**Exercise 10.8.** Show directly from the master equation that `d Tr ρ/dt = 0` and that `ρ` stays Hermitian.

<details><summary>Answer</summary>

`Tr[H, ρ] = 0`, and by cyclicity `Tr(LρL†) = Tr(L†Lρ) = ½Tr{L†L, ρ}`, so each dissipator is traceless. For Hermiticity, take the adjoint of the right-hand side: `(−i[H, ρ])† = −i[H, ρ]` when `H` and `ρ` are Hermitian, `(LρL†)† = LρL†`, and `{L†L, ρ}† = {L†L, ρ}`. With real rates the right-hand side is Hermitian, so `ρ` remains so. Neither property needs `γ_k ≥ 0`; positivity does, as [§10.2.3](#1023-when-a-generator-is-not-lindblad) shows.

</details>

**Exercise 10.9.** What is the probability that a hydrogen atom prepared in `2p` is still excited after 1 ns? When would a Markovian description of this decay fail?

<details><summary>Answer</summary>

`e^{−γt} = e^{−1/1.595} = 0.5343`. The Markov description fails when the environment's spectrum varies on the scale of the linewidth: at times shorter than an optical period (where decay starts quadratically, [§10.4.2](#1042-the-quantum-zeno-effect)), or in a high-finesse cavity whose mode is narrower than `γ`, where the photon returns and the decay oscillates (vacuum Rabi oscillations).

</details>

### 10.2.2 The Superoperator and Its Exponential

The master equation is linear in `ρ`. A linear equation for a matrix is a linear equation for the vector of its entries, so it can be solved with the matrix exponential.

#### Vectorizing the Density Matrix

Stack the `d²` entries of `ρ` row by row into a vector, `vec(ρ) = ρ.reshape(-1)`. For row-major stacking, a product `AρB` becomes `(A ⊗ Bᵀ)vec(ρ)`: the row index of `ρ` is acted on by `A`, the column index by `Bᵀ`. Every term of the master equation is of this form, so

    vec(dρ/dt) = 𝓛 vec(ρ),
    𝓛 = −i(H ⊗ I − I ⊗ Hᵀ) + Σ_k γ_k [L_k ⊗ L_k* − ½ L_k†L_k ⊗ I − ½ I ⊗ (L_k†L_k)ᵀ].

The matrix `𝓛` is the **Liouvillian** or **superoperator**, of size `d² × d²`. The module's `lindblad_superoperator` is these lines:

```python
sup = -1j * (np.kron(h, eye) - np.kron(eye, h.T))
for g, l in zip(rates, jump_ops):
    ll = dagger(l) @ l
    sup += g * (np.kron(l, l.conj()) - 0.5 * np.kron(ll, eye) - 0.5 * np.kron(eye, ll.T))
```

Trace preservation has a neat form: `Tr ρ = vec(I)ᵀvec(ρ)`, so `d Tr ρ/dt = 0` for all `ρ` means `vec(I)ᵀ𝓛 = 0`. The vectorised identity is a left null vector of the Liouvillian, and a steady state is a right null vector.

**Example 10.10** (Superoperator against the direct right-hand side). The program checks the vec identity on random matrices, and then compares `𝓛 vec(ρ)` with `lindblad_rhs`, which evaluates the master equation directly on matrices, for a random four-level model (a random Hamiltonian and three random jump operators):

```text
--- Example 10.10: Superoperator against the direct right-hand side
vec(A X B) = (A (x) B^T) vec(X) to 1e-12: True
random 4-level model: L is 16 x 16; L vec(rho) = rhs: True; vec(I)^T L = 0: True
```

The two forms agree to rounding, and `vec(I)ᵀ𝓛` vanishes. The `16 × 16` Liouvillian of a four-level system is small; the superoperator of a 24-level cavity is `576 × 576`, still easy.

#### Exact Exponential Versus Runge–Kutta

The solution is `vec ρ(t) = e^{𝓛t} vec ρ(0)`. The module's `lindblad_propagator` computes `e^{𝓛t}` with SciPy's `expm`, and `lindblad_evolve` applies it at a list of times, reusing one propagator for equal steps. Because `e^{𝓛t}` is exactly the channel `Φ_t`, the result is CPTP for every step size. A Runge–Kutta step replaces `e^{𝓛h}` by a polynomial (for RK4, the degree-4 Taylor polynomial). It keeps the trace exactly, since every power of `𝓛` is annihilated by `vec(I)ᵀ`, but it is a channel only approximately.

**Example 10.11** (Two hundred exact steps of a random model). The random model of Example 10.10 starts in a random pure state and runs 200 steps of `dt = 0.05` with `lindblad_evolve`. The program monitors trace, Hermiticity and the smallest eigenvalue, compares the endpoint with SciPy's adaptive integrator `solve_ivp` applied to `lindblad_rhs`, and compares it with the steady state:

```text
--- Example 10.11: Two hundred exact steps of a random model
200 steps of dt = 0.05: max|Tr rho - 1| < 1e-12: True, max|rho - rho^+| < 1e-12: True
smallest eigenvalue along the path = 0.0025; purity 1 -> 0.3175
```

The trace stays 1 and `ρ` Hermitian to `10⁻¹²`; the smallest eigenvalue never goes below zero (its minimum over the run is `0.0025`). The purity falls from 1 to 0.3175, the purity of the model's unique steady state: the random environment has erased all memory of the initial state.

**Example 10.12** (An RK4 step that leaves the state space). For pure decay from `|1⟩` with `L = σ₋`, `γ = 1`, one RK4 step of size `x = γ dt` multiplies the excited population by `R(−x) = 1 − x + x²/2 − x³/6 + x⁴/24` instead of `e^{−x}`, and puts the rest in the ground state:

```text
--- Example 10.12: An RK4 step that leaves the state space
  gamma dt   RK4 rho_11   RK4 rho_00   exact rho_11   trace
    0.1      0.904838     0.095162     0.904837    1.000000
    1.0      0.375000     0.625000     0.367879    1.000000
    2.0      0.333333     0.666667     0.135335    1.000000
    3.0      1.375000    -0.375000     0.049787    1.000000
RK4 keeps rho_00 >= 0 only while gamma dt <= 2.785294
```

At `x = 0.1` RK4 is accurate to `10⁻⁷`; at `x = 1` and `2` it is inaccurate but still a state. At `x = 3`, `R = 1.375`: the excited population exceeds 1 and the ground population is `−0.375`, with the trace still exactly 1. The step leaves the state space as soon as `R(−x) > 1`, beyond the RK4 stability limit `x = 2.785294` found in the computational-physics book, §3.2.1. The exact exponential has no such limit, which matters for stiff problems with fast and slow rates.

#### Exercises

**Exercise 10.10.** How large is the superoperator for the cavity of [§10.4.1](#1041-a-cat-in-a-leaky-cavity) with `n_max = 24` Fock states, and how much memory does it take as a dense complex matrix? What happens at `n_max = 100`?

<details><summary>Answer</summary>

`d² = 576`, so `𝓛` is `576 × 576` with `576² = 331,776` complex entries of 16 bytes: 5.3 MB. At `n_max = 100` it is `10⁴ × 10⁴`, or 1.6 GB, and its dense exponential costs about `10¹²` operations. Large open systems are therefore simulated with sparse methods or with stochastic wave functions (quantum trajectories), which store only a `d`-vector.

</details>

**Exercise 10.11.** Evaluate the RK4 factor at `γ dt = 2.5`, and show that `R(−x) > 0` for all `x`, so that in Example 10.12 the excited population never becomes negative, only the ground population.

<details><summary>Answer</summary>

`R(−2.5) = 1 − 2.5 + 3.125 − 2.604167 + 1.627604 = 0.6484375`. `R(−x)` is the degree-4 Taylor polynomial of `e^{−x}`; by Taylor's theorem with remainder, `e^{−x} = R(−x) − e^{−ξ}x⁵/120` for some `ξ` between 0 and `x`, so `R(−x) > e^{−x} > 0` for `x > 0`, and for `x < 0` every term is positive. The ground population `1 − R(−x)` becomes negative exactly when `R(−x) > 1`, beyond `x = 2.785294`. The program checks the value and the positivity on a grid.

</details>

**Exercise 10.12.** Show that a steady state `ρ_ss` satisfies `𝓛 vec(ρ_ss) = 0`, and explain how `lindblad_steady_state` finds it when `𝓛` is singular.

<details><summary>Answer</summary>

`dρ/dt = 0` means `𝓛 vec(ρ) = 0`. Since `vec(I)ᵀ𝓛 = 0`, `𝓛` is always singular. The module appends the row `vec(I)ᵀ` with right-hand side 1 (the condition `Tr ρ = 1`), solves the stacked system by least squares and symmetrises the result. For a unique steady state the stacked matrix has full column rank and the solution is exact.

</details>

### 10.2.3 When a Generator Is Not Lindblad

The theorem of Gorini, Kossakowski, Sudarshan and Lindblad has two halves, and the second half, that a generator not of Lindblad form gives non-physical evolution, deserves examples. Hermiticity and unit trace are not enough.

#### A Negative Rate

The function `lindblad_superoperator` accepts any real rates, so it can build generators that are not Lindblad. The simplest has one jump operator `σ_x` with rate `−1`. For `ρ = (I + zσ_z)/2`, `σ_xρσ_x = (I − zσ_z)/2` and `σ_x†σ_x = I`, so the dissipator gives `γ(σ_xρσ_x − ρ) = −γzσ_z`, that is `ż = −2γz`. With `γ = −1`, `ż = +2z`: the Bloch vector grows.

**Example 10.13** (A negative rate pushes an eigenvalue below zero). Starting from `|0⟩⟨0|` (`z = 1`) for `t = 0.1`:

```text
--- Example 10.13: A negative rate pushes an eigenvalue below zero
rate +1: eigenvalues 0.090635, 0.909365;  r_z = 0.818731
rate -1: eigenvalues -0.110701, 1.110701;  r_z = 1.221403;  Tr rho = 1.000000
```

With rate `+1`, `z = e^{−0.2} = 0.818731` and both eigenvalues `(1 ± z)/2` are positive. With rate `−1`, `z = e^{0.2} = 1.221403` and the eigenvalues are `1.110701` and `−0.110701`, although the trace is 1 and `ρ` Hermitian. The Bloch vector has left the ball. A pure state sits on the boundary, so any outward push is immediately fatal; a mixed state has some room (Exercise 10.13).

#### Positive but Not Completely Positive

A subtler failure occurs when a negative rate is hidden among positive ones. Take the three Pauli jump operators with rates `(γ_x, γ_y, γ_z)`. Since `σ_iσ_jσ_i = −σ_j` for `i ≠ j`, the Bloch components decay independently, at

    Γ_x = 2(γ_y + γ_z),   Γ_y = 2(γ_x + γ_z),   Γ_z = 2(γ_x + γ_y).

With `γ = (−0.3, 1, 1)` all three decay rates are positive, `(4, 1.4, 1.4)`. The ball is squeezed into an ellipsoid inside itself, so every qubit state goes to a state: the evolution is positive. Is it a channel?

**Example 10.14** (Positive but not completely positive). The program propagates for `t = 0.1`, samples 2000 pure input states, and computes the Choi matrix and the action on half of a Bell state:

```text
--- Example 10.14: Positive but not completely positive
rates (gamma_x, gamma_y, gamma_z) = (-0.3, 1.0, 1.0), t = 0.1
Bloch-axis decay rates 4.0  1.4  1.4 -> factors 0.670320  0.869358  0.869358
2000 random pure states: smallest output eigenvalue 0.0653 (a positive map)
Choi eigenvalues -0.0342  0.1648  0.1648  1.7045
on half of |Phi+>: smallest eigenvalue -0.0171
```

Every single-qubit input gives a valid output, yet the Choi matrix has eigenvalue `−0.0342` and half a Bell pair goes to a matrix with eigenvalue `−0.0171`. These are `2p_x` and `p_x`, with the Pauli-channel weight `p_x = (1 + λ_x − λ_y − λ_z)/4`, `λ_i = e^{−Γ_i t}`. The map is positive but not CP. The CP condition is a triangle inequality on the decay rates, `Γ_x ≤ Γ_y + Γ_z` and permutations, which is exactly `γ_x ≥ 0` (Exercise 10.14). The environment of a qubit cannot know whether the qubit is entangled with something else, so its dynamics must be CP.

This is not an academic worry. Approximate master equations that are not of Lindblad form, such as the high-temperature Caldeira–Leggett equation of quantum Brownian motion, can drive `ρ` slightly out of the positive cone at short times. They remain useful in their regime, but a negative eigenvalue in a simulation is then a symptom of the approximation, not physics.

#### Exercises

**Exercise 10.13.** Repeat Example 10.13 from the mixed state `z(0) = 0.5`. When does the smallest eigenvalue reach zero?

<details><summary>Answer</summary>

`z(t) = 0.5 e^{2t}`, and the smallest eigenvalue `(1 − z)/2` vanishes when `z = 1`, at `t = ln 2/2 = 0.346574`. A mixed state survives a negative rate for a while, because it starts inside the ball; a pure state fails immediately. The program checks the eigenvalue at that time.

</details>

**Exercise 10.14.** For the Pauli generator of Example 10.14, show that the triangle inequalities `Γ_i ≤ Γ_j + Γ_k` hold for all permutations if and only if all `γ_i ≥ 0`. Why does positivity of the map only require `Γ_i ≥ 0`?

<details><summary>Answer</summary>

`Γ_y + Γ_z − Γ_x = 2(γ_x + γ_z) + 2(γ_x + γ_y) − 2(γ_y + γ_z) = 4γ_x`, and cyclically, so the inequalities hold exactly when all `γ_i ≥ 0`, the GKSL condition. Positivity needs only that the ellipsoid with semi-axes `e^{−Γ_i t}` fit in the ball, that is every `Γ_i ≥ 0`. The gap between the two conditions holds the positive but not CP evolutions. The program checks three rate triples.

</details>

## 10.3 Relaxation, Dephasing and the Driven Atom

The qubit is the simplest open system and the most measured one. Two numbers, `T₁` and `T₂`, summarise how any qubit, from a nuclear spin to a superconducting circuit, loses its quantum state. Adding a drive turns the same equations into the optical Bloch equations of a laser-driven atom.

### 10.3.1 Relaxation and Dephasing of a Qubit

This section solves the master equation of a qubit with decay and dephasing, explains the inequality `T₂ ≤ 2T₁`, and adds a finite-temperature bath.

#### Energy Relaxation

With `H = 0` and one jump operator `L = σ₋`, rate `γ = 1/T₁`, the master equation in components reads

    ρ̇₁₁ = −γρ₁₁,   ρ̇₀₀ = +γρ₁₁,   ρ̇₀₁ = −(γ/2)ρ₀₁.

The first line follows from `σ₋ρσ₊ = ρ₁₁|0⟩⟨0|` and `σ₊σ₋ = |1⟩⟨1|`. The excited population decays as `e^{−t/T₁}`, and the coherence decays at half that rate, as in the discrete channel of Example 10.2; `T₁` is the **energy relaxation time** (or longitudinal relaxation time, a name from nuclear magnetic resonance, where `z` is along the field).

**Example 10.15** (Fitting T₁). The program evolves `|1⟩⟨1|` with `lindblad_evolve` at 40 times between 0.1 and 4, and fits a straight line to `ln ρ₁₁`:

```text
--- Example 10.15: Fitting T1
L = sigma_-/sqrt(T1), T1 = 1: rho_11 at t = 1, 2, 4: 0.367879, 0.135335, 0.018316
fitted T1 = 1.000000
```

The populations are `e^{−1}, e^{−2}, e^{−4}` to 12 digits, and the fit returns `T₁ = 1` exactly, as it must for a pure exponential.

#### Pure Dephasing

A second process scrambles the phase without exchanging energy: a fluctuating level splitting, a collision that leaves the atom in its level but kicks its phase. It is modelled by `L₂ = √(γ_φ/2) σ_z`. Its dissipator is `(γ_φ/2)(σ_zρσ_z − ρ)`, which leaves the diagonal alone and multiplies the coherence by `−2 × γ_φ/2 = −γ_φ`. With both processes, the coherence decays at

    1/T₂ = 1/(2T₁) + γ_φ,

where `T₂` is the **coherence** or transverse relaxation time. Dephasing is a whisper lost in a crowd: the message (the relative phase) is still there in each copy, but every listener in the crowd hears it with a different random delay, and the average over the crowd is silence.

**Example 10.16** (Fitting T₂ with pure dephasing). With `T₁ = 1` and `γ_φ = 0.3`, the program fits the excited population starting from `|1⟩` and `|ρ₀₁|` starting from `|+⟩`:

```text
--- Example 10.16: Fitting T2 with pure dephasing
L1 = sqrt(1/T1) sigma_-, L2 = sqrt(gamma_phi/2) sigma_z, T1 = 1, gamma_phi = 0.3
fitted T1 = 1.000000, T2 = 1.250000  (1/T2 = 1/(2 T1) + gamma_phi)
```

`T₁` is untouched by dephasing, and `T₂ = 1/(0.5 + 0.3) = 1.25`.

#### Why T₂ Cannot Exceed 2T₁

Without pure dephasing, `T₂ = 2T₁`. Dephasing can only shorten `T₂`. Could some other environment lengthen it? No, and the reason is positivity. Start in `|+⟩` and let the qubit relax to its ground state. The Bloch vector is `(e^{−t/T₂}, 0, 1 − e^{−t/T₁})`, and its length must not exceed 1:

    |r|² = e^{−2t/T₂} + (1 − e^{−t/T₁})² ≤ 1.

At late times `|r|² ≈ 1 − 2e^{−t/T₁} + e^{−2t/T₂}`, and this stays below 1 only if `e^{−2t/T₂}` falls at least as fast as `2e^{−t/T₁}`, that is `2/T₂ ≥ 1/T₁`. A coherence that outlived half the population decay would push the Bloch vector out through the north pole.

For a general qubit generator with phase-covariant form (jumps `σ₋` and `σ₊` at rates `γ↓`, `γ↑`, and dephasing `γ_φ`), the population relaxes at `1/T₁ = γ↓ + γ↑` and the coherence at `1/T₂ = (γ↓ + γ↑)/2 + γ_φ`. Each Lindblad term with non-negative rate adds a non-negative amount to `1/T₂ − 1/(2T₁)`, so `T₂ ≤ 2T₁` holds for every Lindblad qubit of this form. It is the triangle inequality of Example 10.14 in another guise.

**Example 10.17** (T₂ = 2T₁ without dephasing, and why not more). The program fits `T₂` with `L = σ₋` alone, then tabulates `|r|²` for the real `T₂ = 2T₁` and for a hypothetical `T₂ = 2.5T₁`:

```text
--- Example 10.17: T2 = 2 T1 without dephasing, and why not more
gamma_phi = 0: fitted T2 = 2.000000 T1
  t/T1    |r|^2 (T2 = 2 T1)   |r|^2 (T2 = 2.5 T1)
   1.0    0.767456            0.848905
   3.0    0.952692            0.993623
   5.0    0.993307            1.004885
   8.0    0.999665            1.000991
T2 = 2.5 T1 would leave the Bloch ball at t = 3.3799 T1
```

For `T₂ = 2T₁`, `|r|² = 1 − e^{−t} + e^{−2t} < 1` at all times. The hypothetical qubit with `T₂ = 2.5T₁` crosses the sphere at `t = 3.3799 T₁` (the root of `e^{0.2t} = 2 − e^{−t}`, found by two methods) and is unphysical afterwards. A real qubit with `T₂` close to `2T₁` is one whose pure dephasing has been nearly eliminated.

#### A Qubit in a Thermal Bath

At temperature `T` the bath can also give energy to the qubit. With mean thermal photon number `n̄ = 1/(e^{ħω/kT} − 1)` at the qubit frequency, the golden-rule rates are `γ(n̄ + 1)` for emission (spontaneous plus stimulated) and `γn̄` for absorption, so `L₁ = √(γ(n̄+1)) σ₋` and `L₂ = √(γn̄) σ₊`.

**Example 10.18** (A qubit in a thermal bath). The steady state balances the two flows, `γ(n̄ + 1)ρ₁₁ = γn̄ρ₀₀`, which is **detailed balance**, and gives `ρ₁₁ = n̄/(2n̄ + 1)`. The coherences decay at half the total rate, `γ(2n̄ + 1)/2`, and the population difference at `γ(2n̄ + 1)`. For `n̄ = 0.5`, `γ = 1`:

```text
--- Example 10.18: A qubit in a thermal bath
nbar = 0.5, gamma = 1.0: steady rho_11 = 0.250000, rho_11/rho_00 = 0.333333
eigenvalues of -L: 0.0000  1.0000  1.0000  2.0000
hbar omega / k T = ln((nbar + 1)/nbar) = 1.098612
```

The steady population is 0.25, and `ρ₁₁/ρ₀₀ = n̄/(n̄ + 1) = 1/3 = e^{−ħω/kT}`, the Boltzmann factor at `ħω/kT = ln 3`. The eigenvalues of `−𝓛` are the decay rates: 0 for the steady state, 1 twice for the coherences, 2 for the populations. Heat speeds up relaxation, but to a mixed state.

#### Exercises

**Exercise 10.15.** A superconducting qubit has `T₁ = 100 μs` and `T₂ = 150 μs`. Find the pure dephasing rate and time `T_φ = 1/γ_φ`.

<details><summary>Answer</summary>

`γ_φ = 1/T₂ − 1/(2T₁) = 1/150 − 1/200 = 1/600 μs⁻¹ = 0.001667 μs⁻¹`, so `T_φ = 600 μs`. The bound `T₂ ≤ 2T₁ = 200 μs` is respected.

</details>

**Exercise 10.16.** A 5 GHz qubit sits at 50 mK. Find `ħω/kT`, `n̄` and the thermal excited population.

<details><summary>Answer</summary>

`hf/kT = 6.626 × 10⁻³⁴ × 5 × 10⁹/(1.381 × 10⁻²³ × 0.05) = 4.7992`. Then `n̄ = 1/(e^{4.7992} − 1) = 0.00830` and `ρ₁₁ = n̄/(2n̄ + 1) = 0.00817`, the same as the two-level Boltzmann population `e^{−x}/(1 + e^{−x})`. About 0.8% of the time the qubit is found excited before any operation, which is why such qubits are often actively reset.

</details>

**Exercise 10.17.** Derive the Bloch equations of a relaxing, dephasing qubit, `ṙ_x = −r_x/T₂`, `ṙ_y = −r_y/T₂`, `ṙ_z = −(r_z − 1)/T₁`, and solve them from `|+⟩`. Check against the master equation with `T₁ = 1`, `γ_φ = 0.3` at `t = 0.7`.

<details><summary>Answer</summary>

`r_x + i r_y = 2ρ₁₀` decays at `1/T₂`, and `r_z = 1 − 2ρ₁₁` with `ρ̇₁₁ = −ρ₁₁/T₁` gives `ṙ_z = (1 − r_z)/T₁`. From `|+⟩`: `r_x = e^{−t/T₂}`, `r_y = 0`, `r_z = 1 − e^{−t/T₁}`. At `t = 0.7` these are `e^{−0.56}` and `1 − e^{−0.7}`, which the program confirms with `lindblad_evolve`.

</details>

### 10.3.2 The Optical Bloch Equations

A laser drives a two-level atom while the atom decays by spontaneous emission. The quantum mechanics book, §7.4.1, solved the driven atom without decay and found Rabi oscillations; adding the decay gives damped Rabi oscillations and a steady state.

#### The Driven, Damped Atom

In the frame rotating at the laser frequency, with Rabi frequency `Ω` and detuning `Δ = ω_L − ω₀`, the module's `driven_two_level_ops(rabi, detuning, gamma)` returns

    H = −Δ|1⟩⟨1| + (Ω/2)σ_x,      L = √Γ σ₋.

In terms of `u = 2 Re ρ₀₁`, `v = 2 Im ρ₀₁` and the inversion `w = ρ₁₁ − ρ₀₀`, the master equation becomes the **optical Bloch equations**,

    u̇ = −(Γ/2)u + Δv,
    v̇ = −(Γ/2)v − Δu − Ωw,
    ẇ = −Γ(w + 1) + Ωv.

They are the Bloch equations of a spin precessing about the field `(Ω, 0, −Δ)` and relaxing toward `w = −1` (the ground state), with `T₁ = 1/Γ` and `T₂ = 2/Γ`.

**Example 10.19** (Damped Rabi oscillations). With `Ω = 5Γ` on resonance, the program evolves `|0⟩` with `lindblad_evolve` and, as an independent check, integrates the three Bloch equations above with `solve_ivp`:

```text
--- Example 10.19: Damped Rabi oscillations
Omega = 5.0, Delta = 0, Gamma = 1.0, from |0>:
   t     rho_11 (exp L t)   rho_11 (Bloch ODE)   sin^2(Omega t/2)
   0.2   0.208512           0.208512             0.229849
   0.6   0.792664           0.792664             0.994996
   1.0   0.459312           0.459312             0.358169
   2.0   0.591472           0.591472             0.919536
   4.0   0.476375           0.476375             0.295959
   8.0   0.490818           0.490818             0.833469
  40.0   0.490196           0.490196             0.256406
steady state (Omega^2/4)/(Omega^2/2 + Gamma^2/4) = 0.490196
Omega = Gamma: rho_11(t = 40) = 0.333333
```

The two methods agree to `10⁻⁸`. For the first fraction of a Rabi period the population follows the undamped `sin²(Ωt/2)`, reaching 0.79 instead of 0.99 at `t = 0.6`; afterwards the oscillations are damped at a rate of order `3Γ/4` and the atom settles at `ρ₁₁ = 0.490196`, half-excited. At `Ω = Γ` the same evolution ends at `1/3` by `t = 40`.

#### The Steady State

Set the time derivatives to zero. The first two equations give `u` and `v` in terms of `w`; inserting `v` in the third and solving gives

    ρ₁₁ = (Ω²/4) / (Δ² + Ω²/2 + Γ²/4).

**Example 10.20** (The steady-state line). The program compares `lindblad_steady_state` with this formula and with the null vector of the `3 × 3` Bloch system:

```text
--- Example 10.20: The steady-state line
driven two-level atom, Gamma = 1:
  Omega =  1.0, Delta = 0.0: rho_11 = 0.333333   formula 0.333333
  Omega =  1.0, Delta = 1.0: rho_11 = 0.142857   formula 0.142857
  Omega = 10.0, Delta = 0.0: rho_11 = 0.497512   formula 0.497512
  Omega =  0.1, Delta = 0.0: rho_11 = 0.009804   formula 0.009804
```

On resonance with `Ω = Γ` the atom spends a third of its time excited; a detuning of one linewidth `Γ` reduces that to `1/7 = 0.142857`. At `Ω = 10Γ` it is within 0.5% of saturation, and at `Ω = 0.1Γ` the population is `0.009804`, close to the weak-drive estimate `Ω²/Γ² = 0.01`.

#### Saturation and Power Broadening

As `Ω → ∞` the population tends to `½`: a strong drive cycles the atom so fast that it is equally likely to be in either level. A two-level atom cannot be inverted in steady state, which is why lasers need three or four levels. The line `ρ₁₁(Δ)` is a Lorentzian reaching half its maximum at `Δ² = Ω²/2 + Γ²/4`, so its full width at half maximum is

    FWHM = Γ√(1 + 2Ω²/Γ²),

wider than the natural width `Γ`. This is **power broadening** (Allen and Eberly 1975): a strong drive shortens the time the atom spends in either level and so blurs the energy.

**Example 10.21** (Saturation and power broadening). The program finds the steady state at `Ω = 1000Γ` and locates the half-maximum points by root finding:

```text
--- Example 10.21: Saturation and power broadening
Omega = 1000 Gamma: rho_11 = 0.49999975
   Omega   FWHM (root of rho_11 = peak/2)   Gamma sqrt(1 + 2 Omega^2/Gamma^2)
    0.1   1.009950                         1.009950
    1.0   1.732051                         1.732051
    3.0   4.358899                         4.358899
   10.0   14.177447                         14.177447
```

At `Ω = 1000Γ`, `ρ₁₁ = 0.49999975`, which is `0.500000` to six digits. At `Ω = Γ` the width is `√3 Γ = 1.732051Γ`, and at `Ω = 10Γ` it is 14 times the natural width.

#### Exercises

**Exercise 10.18.** Show that for a weak drive, `Ω ≪ Γ`, the steady state is `ρ₁₁ ≈ Ω²/(Γ² + 4Δ²)`, a Lorentzian of width `Γ`. Compare with the exact values at `Ω = 0.1Γ`.

<details><summary>Answer</summary>

Drop `Ω²/2` from the denominator: `ρ₁₁ ≈ (Ω²/4)/(Δ² + Γ²/4) = Ω²/(Γ² + 4Δ²)`, FWHM `Γ`, the natural line. At `Ω = 0.1Γ`, `Δ = 0` the estimate is 0.01 and the exact value 0.009804; the relative error, `Ω²/(2(Δ² + Γ²/4)) = 2%`, shrinks with detuning. The program checks the 2% agreement at three detunings.

</details>

**Exercise 10.19.** Find the steady-state coherence `ρ₀₁` at `Ω = Γ`, `Δ = 0`, and show that the steady state is mixed. What is the maximum photon scattering rate?

<details><summary>Answer</summary>

On resonance the first Bloch equation gives `u = 0`, the second `v = −2Ωw/Γ`, and the third `w = −Γ²/(Γ² + 2Ω²) = −1/3`. So `v = 2/3` and `ρ₀₁ = (u + iv)/2 = i/3`, purely imaginary, as the program finds. Then `|ρ₀₁|² = 1/9`, while `ρ₀₀ρ₁₁ = (2/3)(1/3) = 2/9`; a pure state would have equality, so the steady state is mixed, with purity `Tr ρ² = 4/9 + 1/9 + 2/9 = 7/9`. The atom scatters photons at `Γρ₁₁`, at most `Γ/2` in saturation: about `3 × 10⁸` photons per second for the hydrogen `2p` level of Example 10.9.

</details>

**Exercise 10.20.** With additional dephasing `γ_φ`, the coherence decays at `Γ₂ = Γ/2 + γ_φ`. Show that the steady state is `ρ₁₁ = R/(Γ + 2R)` with pumping rate `R = Ω²Γ₂/(2(Δ² + Γ₂²))`, and evaluate it for `Ω = Γ`, `Δ = 0`, `γ_φ = Γ/2`.

<details><summary>Answer</summary>

Solve the coherence equation in steady state and insert it in the population equation; it becomes a rate equation, `ρ̇₁₁ = −Γρ₁₁ − R(ρ₁₁ − ρ₀₀)`, with `R` as given. Setting `ρ̇₁₁ = 0` with `ρ₀₀ = 1 − ρ₁₁` gives `ρ₁₁ = R/(Γ + 2R)`. At `γ_φ = 0` this reduces to the formula of Example 10.20. For `Ω = Γ = 1`, `Γ₂ = 1`, `R = ½` and `ρ₁₁ = 0.5/2 = 0.25`: dephasing broadens the line and lowers its peak from `1/3` to `1/4`. The program checks the formula at three parameter sets.

</details>

## 10.4 Decoherence and the Quantum Zeno Effect

The last sub chapter turns from rates to two consequences of openness that bear on the foundations of quantum mechanics. Decoherence explains why superpositions of macroscopically different states are never seen, without changing the Schrödinger equation. The Zeno effect shows that frequent observation, itself a kind of environment, can freeze a system's evolution.

### 10.4.1 A Cat in a Leaky Cavity

A single mode of light in a cavity with leaky mirrors is the cleanest model of decoherence: everything can be computed and much has been measured. With energy decay rate `γ`, the master equation has `H = 0` (in the frame of the mode) and `L = √γ a`, with `a` the annihilation operator of the quantum mechanics book, §5.1.2.

#### Coherent States Are Pointer States

A coherent state `|α⟩` is an eigenstate of `a` (the quantum mechanics book, §5.3.1). Under `L = √γ a` it stays coherent and pure, with a shrinking amplitude:

    |α⟩ → |α e^{−γt/2}⟩.

The reason is the beam splitter of Example 10.1 once more. A leaky mirror is a beam splitter between the cavity and the outside, and a coherent state on a beam splitter gives a product of coherent states, `|α⟩|0⟩_E → |α√(1−p)⟩|α√p⟩_E`, with `1 − p = e^{−γt}`. No entanglement is created, so the cavity stays pure. States that the environment leaves unentangled are the **pointer states** of Zurek (2003); the environment continually "measures" the system in their basis and selects them (einselection). They are the states that look classical: a definite field amplitude, losing energy smoothly like a damped classical oscillator.

**Example 10.22** (A coherent state stays coherent). The program evolves `|α = 2⟩` on a Fock space truncated at `n_max = 24` (built with `cavity_annihilation` and `cavity_coherent_state`) for `γt = 0.5`:

```text
--- Example 10.22: A coherent state stays coherent
|alpha = 2>, gamma t = 0.5: fidelity with |alpha e^(-gamma t/2)> = |1.557602> is 1.00000000
purity 1.00000000; mean photon number 2.426123 = 4 e^(-gamma t)
Fock-space truncation at n = 24: weight lost 9.9e-12
the cat |2> + |-2> after the same time: purity 0.501287
```

The fidelity with `|2e^{−0.25}⟩ = |1.557602⟩` and the purity are both 1 to eight digits, and the mean photon number is `4e^{−0.5}`. The truncation discards a weight `10⁻¹¹`. The last line is the contrast: a superposition of `|2⟩` and `|−2⟩`, after the same time, has purity 0.501, almost exactly that of an equal mixture of two orthogonal states.

#### The Interference Term of a Cat

Now superpose two coherent states of opposite phase, the "Schrödinger cat" `|α⟩ + |−α⟩` (normalised). By the beam-splitter picture each branch hands the environment its own coherent state:

    |α⟩ + |−α⟩ → |β⟩|ε⟩_E + |−β⟩|−ε⟩_E,      β = αe^{−γt/2},   ε = α√(1 − e^{−γt}).

Tracing out the environment, the cross terms `|β⟩⟨−β|` are multiplied by the overlap `⟨−ε|ε⟩ = e^{−2|ε|²}`. So the cavity state is, up to normalisation,

    ρ ∝ |β⟩⟨β| + |−β⟩⟨−β| + c(t)(|β⟩⟨−β| + |−β⟩⟨β|),
    c(t) = exp[−2|α|²(1 − e^{−γt})] ≈ exp(−2|α|²γt).

The environment has acquired a "which-branch" record: a few photons whose phase reveals whether the cavity field was `+α` or `−α`. As soon as these records are distinguishable, the interference between the branches is gone, even though the observer never looks at them.

To measure `c(t)`, the module's `cat_coherence(rho, alpha_t)` uses photon-number parity `P = (−1)^{a†a}`, which maps `|β⟩` to `|−β⟩`. With `e = ⟨β|−β⟩ = e^{−2β²}`, the parity of the state above is `R = (e + c)/(1 + ce)`, which is solved for `c`. Parity is also how the experiment of Brune et al. (1996) and its successors read out cat states: a stream of atoms probes the cavity field.

**Example 10.23** (Cat coherence for three sizes). The program evolves cats with `α = 1, 1.5, 2` for `γt = 0.1` with one propagator, extracts `c` from the parity, and confirms it with a second method, the matrix elements `⟨β|ρ|−β⟩` and `⟨β|ρ|β⟩`:

```text
--- Example 10.23: Cat coherence for three sizes
cat |alpha> + |-alpha>, L = a, gamma = 1, t = 0.1:
  alpha = 1.0: coherence 0.826690, mean rate 1.9033 (0.9516 x 2|alpha|^2)
  alpha = 1.5: coherence 0.651660, mean rate 4.2823 (0.9516 x 2|alpha|^2)
  alpha = 2.0: coherence 0.467059, mean rate 7.6130 (0.9516 x 2|alpha|^2)
energy decay factor in the same time: e^(-0.1) = 0.904837;  (1 - e^(-0.1))/0.1 = 0.9516
```

All three agree with `exp[−2α²(1 − e^{−0.1})]`. The mean decoherence rates are `2α²γ` times `(1 − e^{−0.1})/0.1 = 0.9516`, so doubling `α` quadruples the rate. In the same time the energy has fallen only to `e^{−0.1} = 0.905` of its initial value.

#### Decoherence Long Before Dissipation

The decoherence rate `2|α|²γ` can be written `γD²/2`, where `D = 2|α|` is the phase-space distance between the branches. It grows as the square of the separation, while energy decays at `γ` regardless. A superposition of macroscopically different states loses its coherence long before anything else happens. That is why superpositions of a live and a dead cat are never seen: not because quantum mechanics fails at large scales, but because a large object leaves a record in its environment almost instantly (Zurek 2003). A whisper is lost in a crowd, and the more the two versions of the message differ, the faster.

**Example 10.24** (Decoherence long before dissipation). For `α = 2`, the coherence falls to `1/e` when `2·4·(1 − e^{−γt}) = 1`:

```text
--- Example 10.24: Decoherence long before dissipation
alpha = 2: coherence falls to 1/e at gamma t = -ln(7/8) = 0.13353
coherence then 0.367879;  photon number kept 0.8750;  short-time estimate 1/(2|alpha|^2) = 0.12500
```

`γt = −ln(7/8) = 0.13353`, and at that moment the photon number has fallen only to `7/8 = 0.875` of its initial value. The short-time estimate `1/(2|α|²) = 0.125` is already close. With only four photons the cat decoheres about eight times faster than it loses energy; with `10²³` "photons" the ratio is astronomical.

#### Exercises

**Exercise 10.21.** A cavity has an energy lifetime `1/γ = 160 μs` and holds a cat with `|α|² = 10` photons. Estimate its decoherence time.

<details><summary>Answer</summary>

`1/(2|α|²γ) = 160 μs/20 = 8 μs`, twenty times shorter than the energy lifetime. Measuring decoherence requires probing the field on a time scale shorter than this, which is what the atom-by-atom parity measurements in a high-finesse microwave cavity achieve.

</details>

**Exercise 10.22.** Derive `c(t)` directly from the master equation, without the environment picture. Use the unnormalised coherent states `‖β⟩ = e^{βa†}|0⟩`, for which `a‖β⟩ = β‖β⟩`, and the ansatz `ρ = Σ_{s,s′=±} f_{ss′}(t) ‖sβ⟩⟨s′β‖` with `β(t) = αe^{−γt/2}`.

<details><summary>Answer</summary>

Since `d‖sβ⟩/dt = sβ̇ a†‖sβ⟩ = −(γ/2) a†a‖sβ⟩`, the time dependence of `β` produces exactly the terms `−(γ/2)(a†aρ + ρa†a)` of the master equation. What remains is the jump term, `γ aρa† = γ Σ ss′β² f_{ss′} ‖sβ⟩⟨s′β‖`. Hence `ḟ_{ss′} = γss′β² f_{ss′}`: the diagonal weights grow as `+γβ²`, the off-diagonal ones shrink as `−γβ²`. Converting to normalised states multiplies every term by the same factor `e^{β²}`, so the relative coherence `c = f_{+−}/f_{++}` obeys `ċ/c = −2γβ²(t) = −2γα²e^{−γt}`. Integrating, `ln c = −2α²(1 − e^{−γt})`, the result of the environment picture.

</details>

**Exercise 10.23.** How large must `|α|²` be for the coherence to drop to 1% while 99% of the energy remains?

<details><summary>Answer</summary>

99% of the energy means `1 − e^{−γt} = 0.01`. Then `exp(−2|α|² × 0.01) = 0.01` gives `|α|² = ln 100/0.02 = 230.26`. A field of a few hundred photons, small by everyday standards, already loses its quantum coherence while it has hardly lost any energy.

</details>

### 10.4.2 The Quantum Zeno Effect

"A watched pot never boils" is false for pots, but almost true for quantum systems. Repeated measurement can stop a quantum transition, an effect named after Zeno's paradox of the arrow (Misra and Sudarshan 1977).

#### Quadratic Survival at Short Times

Let a system start in `|ψ⟩` and evolve under `H`. The survival amplitude is `⟨ψ|e^{−iHt}|ψ⟩ = 1 − i⟨H⟩t − ½⟨H²⟩t² + …`, and its squared modulus is

    P(t) = 1 − (ΔH)²t² + O(t⁴),      (ΔH)² = ⟨H²⟩ − ⟨H⟩².

There is no linear term. Exponential decay `e^{−Γt}`, which starts linearly, is therefore never exact at the shortest times; it emerges after the environment's correlation time, as the golden rule of [Chapter 4](04-golden-rule.md) assumes.

**Example 10.25** (Quadratic survival at short times). For `H = (Ω/2)σ_x` and `|ψ⟩ = |0⟩`, `(ΔH)² = Ω²/4` and the exact survival is `cos²(Ωt/2) = 1 − Ω²t²/4 + Ω⁴t⁴/48 − …`:

```text
--- Example 10.25: Quadratic survival at short times
H = (Omega/2) sigma_x, Omega = 1, from |0>: (Delta H)^2 = 0.2500
    t     P(t)          1 - (Delta H)^2 t^2   difference / t^4
   0.05   0.9993751302   0.9993750000         0.020832
   0.10   0.9975020826   0.9975000000         0.020826
   0.20   0.9900332889   0.9900000000         0.020806
   0.40   0.9605304970   0.9600000000         0.020723
```

The difference from the quadratic formula scales as `t⁴`, with coefficient approaching `1/48 = 0.020833`.

#### An Interrupted Rabi Rotation

Now let a resonant drive perform a π-rotation, which would take `|0⟩` to `|1⟩`, but interrupt it with `N` projective measurements of `{|0⟩, |1⟩}` at equal intervals. After each interval of rotation angle `π/N`, the system survives in `|0⟩` with probability `cos²(π/2N)` and is projected back onto `|0⟩`. Each measurement resets the clock to the quadratic start. Thus

    P_N = cos^{2N}(π/2N) ≈ (1 − π²/(4N²))^N ≈ 1 − π²/(4N) → 1.

The module's `zeno_survival(n_measurements)` simulates exactly this: `N` rotations by `π/N` about `x`, each followed by the projector onto `|0⟩`.

**Example 10.26** (An interrupted Rabi π-rotation). The program compares the simulation with the closed form and the large-`N` estimate:

```text
--- Example 10.26: An interrupted Rabi pi-rotation
    N    P_N (simulated)   cos^(2N)(pi/2N)   1 - pi^2/(4N)
     1   0.000000          0.000000          -1.467401
     2   0.250000          0.250000          -0.233701
     5   0.605429          0.605429          0.506520
    10   0.780546          0.780546          0.753260
   100   0.975627          0.975627          0.975326
smallest N with P_N >= 0.99: 246;  estimate pi^2/(4 x 0.01) = 246.7
```

One measurement at the end finds the system in `|1⟩` with certainty. Ten measurements keep it in `|0⟩` with probability 0.780546, a hundred with 0.975627, close to `1 − π²/400 = 0.97533`. The smallest `N` with `P_N ≥ 0.99` is 246. The estimate `π²/(4 × 0.01) = 246.7` lands within one because the next term of the expansion, `+π⁴/(32N²)`, is positive. Itano et al. (1990) observed the effect with trapped ions, interrupting an RF transition with laser probe pulses.

#### Zeno from Strong Dephasing

Measurements whose results are discarded form a channel that dephases in the measured basis, and frequent measurement becomes, in the limit, continuous dephasing at a rate `γ_φ`. So the Zeno effect should appear for `H = (Ω/2)σ_x` and `L = √(γ_φ/2)σ_z`. In the Bloch variables of [§10.3.2](#1032-the-optical-bloch-equations) the equations are `v̇ = −γ_φv − Ωw` and `ẇ = Ωv`. When `γ_φ ≫ Ω`, the coherence follows the populations, `v ≈ −Ωw/γ_φ`, and the inversion obeys `ẇ = −(Ω²/γ_φ)w`: the transition rate `Ω²/γ_φ` falls as the measurement gets stronger. The exact slow eigenvalue of the `(v, w)` system is `(γ_φ − √(γ_φ² − 4Ω²))/2`.

**Example 10.27** (Zeno from strong dephasing). The program finds the slowest non-zero decay rate of `−𝓛` (built with `driven_two_level_ops(Ω, 0, 0, gamma_phi)`) and compares it with the closed form and the adiabatic estimate:

```text
--- Example 10.27: Zeno from strong dephasing
Omega = 1, L = sqrt(gamma_phi/2) sigma_z (coherence decay gamma_phi):
  gamma_phi   slowest rate of L   (g - sqrt(g^2 - 4 Omega^2))/2   Omega^2/gamma_phi
      5.0     0.208712            0.208712                    0.200000
     20.0     0.050126            0.050126                    0.050000
     50.0     0.020008            0.020008                    0.020000
    200.0     0.005000            0.005000                    0.005000
gamma_phi = 50, t = 10: rho_11 = 0.090503  (without dephasing sin^2(5) = 0.919536)
```

At `γ_φ = 50Ω` the transfer rate is `0.020008Ω` instead of an oscillation at `Ω`, and after `t = 10/Ω` the excited population is 0.0905 instead of the undamped `sin²(5) = 0.92`. Dephasing at fifty times the Rabi frequency nearly freezes the qubit. Population moves only through the coherence (`ẇ = Ωv`), and a coherence destroyed as fast as it builds up cannot carry population.

#### Exercises

**Exercise 10.24.** Generalise `P_N` to a total rotation angle `θ`, and evaluate it for `θ = π/2`, `N = 200`.

<details><summary>Answer</summary>

`P_N = cos^{2N}(θ/2N) ≈ 1 − θ²/(4N)`. For `θ = π/2`, `N = 200`: `P = cos⁴⁰⁰(π/800) = 0.996920`, against the estimate `1 − π²/3200 = 0.996916`. The program checks both with `zeno_survival(200, total_angle=π/2)`.

</details>

**Exercise 10.25.** In Example 10.27, for which `γ_φ` is the slowest decay rate largest, and what is it? Interpret the result.

<details><summary>Answer</summary>

For `γ_φ < 2Ω` the eigenvalues of the `(v, w)` block are complex with real part `γ_φ/2`, which grows with `γ_φ`; for `γ_φ > 2Ω` they are real and the slow one, `(γ_φ − √(γ_φ² − 4Ω²))/2`, decreases. The maximum is at critical damping, `γ_φ = 2Ω`, with rate `Ω`. Beyond it, more dephasing slows the dynamics: that is the Zeno regime. The program finds the maximum numerically at `γ_φ = 2.0000Ω`.

</details>

**Exercise 10.26.** Why does frequent observation not visibly slow down the spontaneous decay of hydrogen `2p`?

<details><summary>Answer</summary>

The quadratic regime lasts only about the inverse bandwidth of the continuum, for optical emission an optical period, `1/ω ~ 10⁻¹⁶ s`. Measurements would have to come faster than that, and they would themselves inject large energies. At intermediate rates the decay can even speed up (the anti-Zeno effect). The Zeno effect is seen in driven transitions like Example 10.26, where the quadratic regime lasts a whole Rabi period.

</details>

## Further reading

- H.-P. Breuer and F. Petruccione, *The Theory of Open Quantum Systems*, Oxford University Press, 2002.
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press, 2000.
- G. Lindblad, *On the generators of quantum dynamical semigroups*, Communications in Mathematical Physics, 1976.
- V. Gorini, A. Kossakowski and E. C. G. Sudarshan, *Completely positive dynamical semigroups of N-level systems*, Journal of Mathematical Physics, 1976.
- M.-D. Choi, *Completely positive linear maps on complex matrices*, Linear Algebra and Its Applications, 1975.
- L. Allen and J. H. Eberly, *Optical Resonance and Two-Level Atoms*, Wiley, 1975.
- W. H. Zurek, *Decoherence, einselection, and the quantum origins of the classical*, Reviews of Modern Physics, 2003.
- M. Brune et al., *Observing the progressive decoherence of the "meter" in a quantum measurement*, Physical Review Letters, 1996.
- B. Misra and E. C. G. Sudarshan, *The Zeno's paradox in quantum theory*, Journal of Mathematical Physics, 1977.
- W. M. Itano, D. J. Heinzen, J. J. Bollinger and D. J. Wineland, *Quantum Zeno effect*, Physical Review A, 1990.
