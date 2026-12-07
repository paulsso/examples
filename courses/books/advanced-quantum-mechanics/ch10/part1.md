# Chapter 10 — Open Quantum Systems and Decoherence

Every system in a laboratory is open. An atom in a trap emits into the vacuum electromagnetic field; a superconducting qubit feels every stray defect in its chip; a cavity photon leaks through the mirrors. The Schrödinger equation of the earlier chapters is exact only for a system so well isolated that its surroundings can be forgotten. When they cannot, the system alone has no wave function. It has a density operator, which evolves by a rule that is not unitary: populations relax, coherences die, and pure states become mixed.

This chapter starts from the one thing that is certainly true, that the system and its environment together evolve unitarily, and asks what that implies for the system alone. The answer has two layers. The first is the **quantum channel**: every physical map of states can be written as `Σ_k K_k ρ K_k†`, and such maps are characterised exactly by a property called complete positivity. The second is dynamics: when the environment forgets quickly, the channels of successive time steps compose, and their generator takes one universal shape, the **Lindblad master equation**. With it the chapter computes the relaxation times `T₁` and `T₂` of a qubit, the power-broadened line of a driven atom, the death of a Schrödinger cat in a leaky cavity, and the quantum Zeno effect.

After the chapter you will be able to derive a channel from a model of its environment, test a map for complete positivity with the Choi matrix, solve a Lindblad equation for a few-level system, explain why `T₂ ≤ 2T₁`, and estimate how fast a macroscopic superposition decoheres. The chapter rests on the density operator and partial trace of Chapter 1 and on the golden rule of [Chapter 4](04-golden-rule.md), which supplies the rates, and it prepares the noisy channels of [Chapter 11](11-quantum-information.md). The quantum mechanics book introduced the reduced density matrix in its §12.3.3 and the driven two-level system in its §7.4.1; both reappear here with dissipation added.

Units are `ħ = 1`, with rates and times in any consistent unit (usually `Γ = 1` or `T₁ = 1`), except in Example 10.9, which is in SI. The qubit convention is the module's: `|0⟩` is the ground state, `|1⟩` the excited state, `σ₋ = |0⟩⟨1|`, and `σ_z = diag(1, −1)`, so the ground state has Bloch component `r_z = +1`. The chapter uses the Chapter 10 functions of `aqm.py`, from `apply_kraus` and `choi_matrix` to `lindblad_evolve` and `zeno_survival`. The notebook `ch10-open-systems.ipynb` draws the figures described here in words, and the program `book/examples/ch10.py` prints and checks every number quoted below.

## 10.1 Quantum Channels

A quantum channel is the most general thing that can happen to a state between preparation and measurement: a unitary, a measurement whose result is discarded, a photon lost to a mirror. This sub chapter shows that every channel comes from a unitary on a larger space, and identifies the property, complete positivity, that separates physical maps from impostors.

### 10.1.1 From a Unitary on Two Systems to a Map on One

The starting point is a system `S` with Hilbert space of dimension `d` and an environment `E`, prepared separately, then allowed to interact, then separated again. Only `S` is observed.

#### Tracing Out the Environment

Let the initial state be the product `ρ_S ⊗ |e⟩⟨e|`, with the environment in a fixed pure state `|e⟩`. A joint unitary `U` acts, and afterwards only the system is measured. Every statistic of a measurement on `S` alone is computed from the reduced density operator, the partial trace over `E` that Chapter 1 introduced:

    ρ_S′ = Tr_E[U(ρ_S ⊗ |e⟩⟨e|)U†].

Take the partial trace in an orthonormal basis `{|k⟩}` of the environment. Each term `⟨k|_E U |e⟩_E` is an operator on the system alone: it takes a system ket, attaches `|e⟩`, applies `U`, and projects the environment onto `|k⟩`. Call it `K_k`. Then

    ρ_S′ = Σ_k ⟨k|U|e⟩ ρ_S ⟨e|U†|k⟩ = Σ_k K_k ρ_S K_k†,      K_k = ⟨k|_E U |e⟩_E.

This is the **Kraus representation**, and the `K_k` are the **Kraus operators**. They obey one constraint, which comes from the unitarity of `U`:

    Σ_k K_k†K_k = Σ_k ⟨e|U†|k⟩⟨k|U|e⟩ = ⟨e|U†U|e⟩ = I.

The completeness of the environment basis, `Σ_k |k⟩⟨k| = I_E`, did the work. The constraint is what keeps the trace: `Tr ρ_S′ = Tr(Σ_k K_k†K_k ρ_S) = Tr ρ_S`.

A useful reading: suppose somebody measures the environment in the basis `{|k⟩}`. Outcome `k` occurs with probability `p_k = Tr(K_k ρ K_k†)` and leaves the system in `K_k ρ K_k†/p_k`. Nobody tells us the result, so we average over it, and the average is the Kraus sum. In the language of Chapter 1, the final state is a weighted deck of cards, one card per record the environment may hold. Whether anyone reads the environment makes no difference to the system, which is the no-signalling theorem of the quantum mechanics book, §12.4.3, in another guise.

**Example 10.1** (Kraus operators of a beam splitter). A two-level atom in its excited state `|1⟩` can hand its excitation to an initially empty mode of the environment, `|0⟩_E`. Model this with the "beam-splitter" unitary

    |0⟩|0⟩_E → |0⟩|0⟩_E,      |1⟩|0⟩_E → √(1−p) |1⟩|0⟩_E + √p |0⟩|1⟩_E,

completed to a unitary on the four-dimensional space by rotating the pair `{|10⟩, |01⟩}` and leaving `|11⟩` alone. The Kraus operators are the blocks `⟨k|U|0⟩_E`. Reading off the coefficients of `|0⟩_E` gives `K₀ = |0⟩⟨0| + √(1−p)|1⟩⟨1|`, and the coefficient of `|1⟩_E` gives `K₁ = √p |0⟩⟨1|`. The program builds `U` with `p = 0.3`, extracts the Kraus operators with `kraus_from_unitary(u, env_state, d_sys, d_env)`, and checks the Kraus sum against the explicit partial trace of the dilation for the input `|+⟩⟨+|`, `|+⟩ = (|0⟩ + |1⟩)/√2`:

```text
@@10.1@@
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
@@10.2@@
```

The excited state moves from the south pole to `r_z = −0.4`, not to the centre, and `I/2` is pushed up to `r_z = 0.3`. Equatorial states shrink sideways by `0.837` and rise by `0.3`. Repeating the channel drives every state to the north pole: a system in contact with a zero-temperature environment ends in its ground state.

#### The Freedom in the Kraus Operators

The Kraus operators of a channel are not unique. Measuring the environment in a different basis changes the individual `K_k` (each is now a different combination of the old ones) but not the averaged result. Concretely, if `W` is any unitary matrix, the operators `K′_j = Σ_k W_jk K_k` give

    Σ_j K′_j ρ K′_j† = Σ_{k,l} (Σ_j W_jk W*_jl) K_k ρ K_l† = Σ_k K_k ρ K_k†,

because `Σ_j W_jk W*_jl = (W†W)_lk = δ_kl`. The converse is also true: two Kraus sets describe the same channel only if they are related this way, with the shorter list padded by zero operators. This is the same freedom that Chapter 1 found for ensembles: many decks of cards give the same density matrix, and they are related by a unitary mixing of their (unnormalised) states.

**Example 10.3** (Two Kraus sets, one channel). Pure dephasing destroys coherence without moving populations. Two natural models are (A) "with probability `q` a random `σ_z` kick", with Kraus operators `√(1−q) I` and `√q σ_z`, and (B) "the environment learns whether the qubit is excited, with partial reliability", with `diag(1, √(1−λ))` and `diag(0, √λ)`. Both leave populations alone and multiply the coherence by a factor: `1 − 2q` for (A), because the `σ_z` kick flips its sign, and `√(1−λ)` for (B). They agree when `(1 − 2q)² = 1 − λ`. For `q = 0.1` that means `λ = 0.36`. The program checks the two channels on 20 random states and finds the unitary that mixes one set into the other:

```text
@@10.3@@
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
@@10.4@@
```

A "density matrix" with eigenvalue `−½` would assign probability `−½` to the singlet. The transpose is positive but not CP, and so it is not a channel. The same computation is the Peres test for entanglement of Chapter 1 (Peres 1996), which works precisely because the transpose is positive but not CP.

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
@@10.5@@
```

For `p = 0.3` the eigenvalues `{0, 0, 0.3, 1.7}` are all non-negative, so amplitude damping is CP, as it must be, having been built from a unitary. The transpose fails by one eigenvalue. Note also that `Tr J = d = 2` for the trace-preserving map: `Tr J = Σ_i Tr Φ(|i⟩⟨i|) = Σ_i 1`.

#### Stinespring's Dilation

Example 10.1 went from a unitary to a channel. Stinespring's theorem says the road runs both ways: every CPTP map is the reduced dynamics of some unitary on the system and an environment. The proof is a construction. Given Kraus operators `K_1, …, K_r` with `Σ K_k†K_k = I`, define the map

    V|ψ⟩ = Σ_k K_k|ψ⟩ ⊗ |k⟩_E

from the system into system ⊗ environment, with an `r`-dimensional environment. It is an **isometry**: `V†V = Σ_k K_k†K_k = I`, so it preserves inner products. An isometry is a unitary restricted to the subspace where the environment starts in `|0⟩_E`; completing it to a full unitary is the column completion of Chapter 1 used there for Naimark's theorem. Tracing out the environment gives `Tr_E(VρV†) = Σ_k K_k ρ K_k†`.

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
@@10.6@@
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
