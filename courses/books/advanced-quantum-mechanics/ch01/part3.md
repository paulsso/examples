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

@@OUT 1.13@@

The reduced states inherit Hermiticity, positivity and unit trace from `ρ` through the defining property, so they are always states.

#### The Singlet: Pure Whole, Mixed Parts

For the singlet `|Ψ⁻⟩ = (|01⟩ − |10⟩)/√2` the non-zero elements of `ρ` are `ρ_(01),(01) = ρ_(10),(10) = ½` and `ρ_(01),(10) = ρ_(10),(01) = −½`. The partial trace gives `(ρ_A)_00 = ρ_(01),(01) = ½`, `(ρ_A)_11 = ρ_(10),(10) = ½` and `(ρ_A)_01 = ρ_(00),(10) + ρ_(01),(11) = 0`, so `ρ_A = I/2`. The pair is known completely, and each half is in the most random state a qubit can have. Classically, complete knowledge of a whole implies complete knowledge of its parts. Here the information is entirely in the correlations, with none left for either part; Schrödinger (1935) called this the characteristic trait of quantum mechanics.

**Example 1.14** (The singlet: a pure whole with mixed parts).

@@OUT 1.14@@

The entropy of the whole is 0 and of each part `ln 2`. Classically, a whole is at least as uncertain as each of its parts; the singlet violates that rule maximally, and the violation is a signature of entanglement.

#### What Bob Does Cannot Change Alice's State

Let Alice hold `A` and Bob `B`. A unitary `U_B` on Bob's side leaves `ρ_A` unchanged, because `Tr((I ⊗ U_B)ρ(I ⊗ U_B†)(X ⊗ I)) = Tr(ρ (X ⊗ U_B†U_B))` by the cyclic property of the trace. A measurement whose result Bob keeps leaves Alice with the average over his outcomes, which is again `ρ_A`. What Bob's measurement does change is the *ensemble* from which Alice's state is drawn: each outcome leaves her a conditional state, and his choice of basis chooses the ensemble. All the ensembles average to the same `ρ_A`. This is §1.2.2 at work, and it is why there is no signalling.

**Example 1.15** (What Bob does cannot change Alice's state). For `cos θ|00⟩ + sin θ|11⟩` with `θ = π/8`, `ρ_A = diag(cos²θ, sin²θ)`, with Bloch vector `(0, 0, cos 2θ)`. Bob applies a random unitary; alternatively he measures `σ_x`, and outcome `±` leaves Alice with `cos θ|0⟩ ± sin θ|1⟩`, of Bloch vector `(±sin 2θ, 0, cos 2θ)`:

@@OUT 1.15@@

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

**Example 1.16** (The golden-ratio state (|00⟩ + |01⟩ + |10⟩)/√3). This is THEORY.md's third exercise. The coefficient matrix is `c = [[1, 1], [1, 0]]/√3`, so `ρ_A = cc† = [[2, 1], [1, 1]]/3`, with `λ² − λ + 1/9 = 0` and `λ = (3 ± √5)/6 = 0.872678, 0.127322`. With the golden ratio `φ = (1 + √5)/2`, for which `φ² = φ + 1 = (3 + √5)/2`, these are `φ²/3` and `1/(3φ²)`. So `s_1 = φ/√3 = 0.9341724`, `s_2 = 1/(φ√3) = 0.3568221`, and the entanglement entropy (next topic) is `0.3812641` nats:

@@OUT 1.16@@

The golden ratio enters because `[[1, 1], [1, 0]]` is the Fibonacci matrix, with eigenvalues `φ` and `−1/φ`; it is symmetric, so its singular values are their absolute values. The state is entangled, but at just over half a bit, well short of a Bell state.

#### Entanglement Entropy

For a pure state the common entropy of the halves is the **entanglement entropy**

    S_E = S(ρ_A) = S(ρ_B) = −Σ_k s_k² ln s_k²,

zero for a product and at most `ln min(d_A, d_B)`, reached when all `s_k` are equal. It is the accepted measure of pure-state entanglement: it counts the Bell pairs, or ebits ([§11.2.2](11-quantum-information.md#1122-bell-states-and-the-ebit)), a state is worth when many copies are converted by local operations and classical communication (Bennett, Bernstein, Popescu and Schumacher, 1996). For a state drawn uniformly at random, with `d_A ≤ d_B`, Page (1993) found the average

    ⟨S_E⟩ = Σ_{k = d_B + 1}^{d_A d_B} 1/k − (d_A − 1)/(2d_B),

which is `1/3 + 1/4 − 1/4 = 1/3` nats for two qubits.

**Example 1.17** (Entanglement entropy from product to Bell state). `cos θ|00⟩ + sin θ|11⟩` from `θ = 0` to `π/4`, then 20000 random two-qubit states (normalized Gaussian complex vectors, which are uniform on the sphere):

@@OUT 1.17@@

The entropy is already 0.6 bit at `θ = π/8`, a quarter of the way in angle, because the binary entropy is steep near 0. The sample mean agrees with Page's `1/3` within its standard error, and fewer than one random state in a hundred has less than 0.01 nat of entanglement: random states are entangled. The notebook plots the histogram.

#### Mixed-State Entanglement: the Peres Test

For mixed states, `ρ` is **separable** if it is a mixture of products, `Σ_k p_k ρ_A^(k) ⊗ ρ_B^(k)`, which two parties can prepare with shared classical randomness alone; otherwise it is **entangled**. Peres (1996) found a simple test. The **partial transpose** transposes only the `B` indices, `(ρ^{T_B})_(ik),(jl) = ρ_(il),(jk)`. It maps a product `ρ_A ⊗ ρ_B` to `ρ_A ⊗ ρ_Bᵀ`, and `ρ_Bᵀ` is again a state, so a separable `ρ` has a positive partial transpose. A negative eigenvalue of `ρ^{T_B}` proves entanglement. For two qubits, and for a qubit and a qutrit, the converse holds too (Horodecki, Horodecki and Horodecki, 1996); in larger dimensions some entangled states pass the test. The module's `partial_transpose` swaps the two `B` axes of the reshaped tensor.

The test case is the **Werner state**, the singlet in white noise:

    ρ_W = p|Ψ⁻⟩⟨Ψ⁻| + (1 − p) I/4.

Its eigenvalues are `(1 + 3p)/4` on the singlet and `(1 − p)/4` on the three triplet states, so `Tr ρ_W² = ((1 + 3p)² + 3(1 − p)²)/16 = (1 + 3p²)/4`. Its partial transpose has eigenvalues `(1 + p)/4` three times and `(1 − 3p)/4` once (Exercise 1.14), negative for `p > 1/3`.

**Example 1.18** (The Werner state and the Peres test). This is THEORY.md's seventh exercise. At `p = ½` the purity is `(1 + 3/4)/4 = 0.4375` and the smallest partial-transpose eigenvalue `(1 − 3/2)/4 = −0.125`:

@@OUT 1.18@@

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

is in Schmidt form with coefficients `√p_i`, so `Tr_R |Ψ⟩⟨Ψ| = ρ`: `|Ψ⟩` is a **purification** of `ρ`, and its entanglement entropy is `S(ρ)`. The ancilla needs only `rank ρ` dimensions. Any mixed state can be treated as a pure state of a bigger system (the "church of the larger Hilbert space"), and the classical ignorance of §1.1 cannot be told apart, from inside the system, from entanglement with a partner. The module's `purify` diagonalizes `ρ` and sums `√p_i |i⟩ ⊗ |i⟩`.

**Example 1.19** (Purifying a mixed state). `diag(3/4, 1/4)` and the state of Example 1.2, whose Bloch vector has `|r| = √0.38 = 0.616441`, so its eigenvalues are `0.808221, 0.191779`; each purification is traced back and its `S_E` compared with `S(ρ)`:

@@OUT 1.19@@

The first purification is `√(3/4)|00⟩ + √(1/4)|11⟩`, up to the signs `eigh` chooses for the eigenvectors, with the entropy of Example 1.6, since the eigenvalues are the same.

#### Purifications Differ by a Unitary on the Ancilla

A unitary on the ancilla changes `|Ψ⟩` but not `ρ`, as in Example 1.15. Conversely, any two purifications of `ρ` on the same ancilla satisfy `|Ψ_2⟩ = (I ⊗ U_R)|Ψ_1⟩`; this is the HJW theorem in another form. Measuring the ancilla of `Σ_j √q_j |φ_j⟩|j⟩_R` in the basis `|j⟩_R` leaves the system in `|φ_j⟩` with probability `q_j`. Every purification read in some ancilla basis is an ensemble, and rotating the ancilla first is the unitary mixing of §1.2.2.

**Example 1.20** (Two purifications differ by a Hadamard on the ancilla). This is THEORY.md's fourth exercise. Take `|Ψ_1⟩ = √(3/4)|00⟩ + √(1/4)|11⟩` and `|Ψ_2⟩ = (|a⟩|0⟩ + |b⟩|1⟩)/√2` with the states of Example 1.10. Expanding,

    |Ψ_2⟩ = (√3/(2√2))|0⟩(|0⟩ + |1⟩) + (1/(2√2))|1⟩(|0⟩ − |1⟩) = √(3/4)|0⟩|+⟩ + √(1/4)|1⟩|−⟩ = (I ⊗ H)|Ψ_1⟩.

The program finds the unitary without guessing: with the system index for rows and the ancilla index for columns, `(I ⊗ U)|Ψ⟩` is the matrix `MUᵀ`, so `Uᵀ = M_1⁻¹M_2`:

@@OUT 1.20@@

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

