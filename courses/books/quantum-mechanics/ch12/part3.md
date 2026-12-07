## 12.3 Entanglement

The rest of the chapter turns to two *distinguishable* subsystems A and B, held by Alice and Bob: two spins flying apart, or two photons in separate fibres. The question is now how much of the pair's state belongs to either half. For most states the answer is: none of it. This sub chapter gives entanglement a test, a measure, and a description of each half.

### 12.3.1 Tensor Products

Two quantum systems together live in a space whose dimension is the *product* of theirs. This multiplication, where classical physics adds, is the source of entanglement.

#### Composite Systems

If A has an orthonormal basis `|i⟩` (`i = 1, …, d_A`) and B has `|j⟩` (`j = 1, …, d_B`), the pair has the basis of products `|i⟩|j⟩` (also `|i⟩ ⊗ |j⟩` or `|ij⟩`) and lives in the **tensor product** `H_A ⊗ H_B`, of dimension `d_A d_B`. A general state is

    |ψ⟩ = Σ_ij c_ij |i⟩|j⟩,      Σ_ij |c_ij|² = 1.

The two-particle wave function of Sub chapter 12.1 is the same thing with continuous labels: `ψ(x₁, x₂)` is the coefficient of `|x₁⟩|x₂⟩`. Operators act factor by factor, `(A ⊗ B)(|α⟩|β⟩) = (A|α⟩)(B|β⟩)`, and an operator on A alone is `A ⊗ 1`. In components the tensor product is the Kronecker product of the core function `kron`. For two qubits the module orders the basis `|00⟩, |01⟩, |10⟩, |11⟩`, with `|0⟩ = |↑⟩` and `|1⟩ = |↓⟩`, so `c_ij` sits at position `i·d_B + j`; reshaped into a `d_A × d_B` array, the state vector *is* the coefficient matrix `c`.

Compare classical physics: ten classical spins are ten directions, twenty angles, but ten quantum spins need `2¹⁰ = 1024` complex amplitudes, one for every pattern of ups and downs. That exponential growth is why many-particle quantum systems are hard to simulate classically.

**Example 12.12** (Building two-qubit states with kron). The program builds `|0⟩|+⟩`, with `|+⟩ = (|0⟩ + |1⟩)/√2`, applies `σ_x ⊗ σ_z` and compares with `(σ_x|0⟩)(σ_z|+⟩) = |1⟩|−⟩`. It then counts the real parameters of a general and a product state of `n` qubits:

@@OUT 12.12@@

The operator acts on each factor separately. In the table, `2ⁿ` complex amplitudes are `2^{n+1}` real numbers, less one for normalization and one for the unobservable overall phase, while a product needs two Bloch angles per qubit. At 20 qubits the ratio is 2,097,150 to 40.

#### Product States and Entangled States

A **product state** `|α⟩|β⟩` has `c_ij = α_i β_j`, so `c = αβᵀ` has **rank 1**, and every rank-1 matrix is such an outer product. Hence

> `|ψ⟩` is a product state exactly when its coefficient matrix has rank 1.

A state that is not a product is **entangled**. For two qubits the test is one number: `|ψ⟩` is a product when `det c = c₀₀c₁₁ − c₀₁c₁₀ = 0`. Entanglement is a property of the *state*, not of a force acting now: a pair entangled long ago stays entangled kilometres apart. Nor can it be judged by eye.

**Example 12.13** (Product or entangled? The rank test). The rank and determinant of the coefficient matrix for five states, with the product `s₁s₂` of the singular values introduced in Section 12.3.2:

@@OUT 12.13@@

`(|00⟩ + |01⟩ + |10⟩ + |11⟩)/2` looks like four terms, but `c = [[1, 1], [1, 1]]/2` has rank 1: it is `|+⟩|+⟩` in disguise. Flipping the sign of `|11⟩` gives `det c = −½`, as entangled as the singlet. The last column equals `|det c|`, which turns the yes-or-no test into a graded one, from 0 for products to ½ for the most entangled two-qubit states.

#### Exercises

**Exercise 12.13.** Factor `(|00⟩ + |01⟩ + |10⟩ + |11⟩)/2`. Show that `(|00⟩ + |01⟩ + |10⟩ − |11⟩)/2` is entangled and find its Schmidt coefficients with `schmidt_decomposition`.

<details><summary>Answer</summary>

`(|0⟩ + |1⟩)(|0⟩ + |1⟩)/2 = |+⟩|+⟩`. The second state has `det c = −½ ≠ 0`, Schmidt coefficients `(0.707107, 0.707107)` and entropy 1 bit, the maximum for two qubits. It is `(|0⟩|+⟩ + |1⟩|−⟩)/√2`.

</details>

**Exercise 12.14.** Show that a pure state of `n` qubits has `2^{n+1} − 2` real parameters and a product state `2n`. For which `n` are they equal?

<details><summary>Answer</summary>

`2ⁿ` complex amplitudes are `2^{n+1}` real numbers, less normalization and overall phase. A product is `n` points on the Bloch sphere, two angles each. The counts agree only for `n = 1`; from `n = 2` (6 against 4) the products are a thin subset, and almost every state is entangled.

</details>

### 12.3.2 The Schmidt Decomposition

The singular value decomposition brings any two-part state to a standard form with a single sum, whose coefficients measure the entanglement.

#### From the SVD to the Schmidt Form

Every complex `d_A × d_B` matrix has a **singular value decomposition** (SVD) `c = U S V†`, with `U`, `V` unitary and `S` diagonal with **singular values** `s₁ ≥ s₂ ≥ ⋯ ≥ 0`. Substituting `c_ij = Σ_k U_ik s_k V*_jk` and collecting the sums,

    |ψ⟩ = Σ_k s_k (Σ_i U_ik|i⟩)(Σ_j V*_jk|j⟩) = Σ_k s_k |a_k⟩|b_k⟩.

This is the **Schmidt decomposition**. The `|a_k⟩` (columns of `U`) are orthonormal in A, the `|b_k⟩` (conjugated columns of `V`) orthonormal in B, and `Σ s_k² = Σ|c_ij|² = 1` because unitaries preserve sums of squares. The number of nonzero `s_k`, the *Schmidt rank*, is the rank of `c`, at most `min(d_A, d_B)`.

A double sum has become a single sum of matched pairs: "if A is in `|a_k⟩`, then B is in `|b_k⟩`", with probability `s_k²`. The SVD finds the bases in which the correlations are one-to-one, as the principal axes of an ellipse are the coordinates without a cross term. The module does exactly this; `vh` is `V†`, so the columns of `vh.T` are the `|b_k⟩`:

```python
def schmidt_decomposition(psi, dims):
    u, s, vh = np.linalg.svd(np.asarray(psi).reshape(dims))
    return s, u, vh.T
```

**Example 12.14** (Schmidt coefficients from the SVD). Three states, with `Σs²` and a rebuild from `Σ_k s_k |a_k⟩ ⊗ |b_k⟩`:

@@OUT 12.14@@

The product has a single coefficient. `cos(π/8)|00⟩ + sin(π/8)|11⟩` is already in Schmidt form, with coefficients `cos(π/8) = 0.923880` and `sin(π/8) = 0.382683`. The singlet has two equal coefficients `1/√2`.

#### Entanglement Entropy

The `p_k = s_k²` form a probability distribution, and its Shannon entropy in bits,

    S = −Σ_k s_k² log₂ s_k²,

is the **entanglement entropy**: 0 for one term (a product), at most `log₂ min(d_A, d_B)`, which is 1 bit for two qubits, reached at `s₁ = s₂ = 1/√2`. One bit of entanglement, as in the singlet, is called an *ebit*. The entropy is the uncertainty about A when the whole pair is known exactly. Classically, complete knowledge of a whole includes complete knowledge of its parts. As Schrödinger observed, in quantum mechanics it does not: the singlet is a pure, completely specified state, and each half is as uncertain as a fair coin.

For `cos t|00⟩ + sin t|11⟩` the coefficients are `|cos t|`, `|sin t|`, so `S(t) = H₂(cos²t)`, the binary entropy `H₂(p) = −p log₂ p − (1 − p) log₂(1 − p)`, rising from 0 at `t = 0` to 1 bit at `t = π/4`.

**Example 12.15** (Entanglement entropy and purity along a family). `entanglement_entropy` against `H₂(cos²t)`, with the purity `Tr ρ_A²` of Section 12.3.3 against its closed form `cos⁴t + sin⁴t = 1 − ½ sin²2t`:

@@OUT 12.15@@

At `t = π/8` the entropy is already 0.600876 bits, although the larger coefficient carries 85% of the weight: `−p log₂ p` rises steeply near `p = 0`. The purity falls from 1 to ½ along the same path; entropy and purity are two measures of one spread.

#### The Singlet Has No Preferred Axis

The singlet has total spin zero, and a state with no angular momentum looks the same in every direction. Rotate both spins by `U = e^{−iϑ n̂·σ/2}` ([§8.4.2](08-spin.md#842-rotations-of-spinors)). The coefficient matrix becomes `U c Uᵀ`, and for the antisymmetric singlet matrix `c = [[0, 1], [−1, 0]]/√2`, `U c Uᵀ = det(U) c = c`, since a rotation has `det U = 1`. So `(U ⊗ U)|singlet⟩ = |singlet⟩`: up to a phase, the singlet is `(|+n̂, −n̂⟩ − |−n̂, +n̂⟩)/√2` in the basis of *any* axis `n̂`. Whatever axis Alice and Bob share, they find opposite results.

**Example 12.16** (The singlet looks the same along every axis). Three seeded random rotations applied to both spins, and the singlet rewritten in the `x` basis:

@@OUT 12.16@@

Every overlap is exactly 1. In the `x` basis the singlet has the same form with an overall sign `−1`, the determinant of the basis change from `z` to `x`, which is a reflection; an overall sign is unobservable.

#### Exercises

**Exercise 12.15.** Find the entanglement entropy of `cos t|00⟩ + sin t|11⟩` as a function of `t`, and evaluate it at `t = π/8`, `π/6` and `π/4`.

<details><summary>Answer</summary>

`S = H₂(cos²t) = −cos²t log₂cos²t − sin²t log₂sin²t`: 0.600876 bits at `π/8`, `H₂(¾) = 0.811278` bits at `π/6`, and 1 bit at `π/4`.

</details>

**Exercise 12.16.** A qubit A is entangled with a three-level system B. What is the largest possible entanglement entropy? Check with a random state.

<details><summary>Answer</summary>

The Schmidt rank is at most `min(2, 3) = 2`, so `S ≤ 1` bit. The program's seeded random 2 × 3 state has two Schmidt coefficients and `S = 0.533623` bits.

</details>

**Exercise 12.17.** Find the Schmidt coefficients of `cos t|00⟩ + sin t|11⟩` without the SVD, and show that the purity `Σ s_k⁴` is `1 − ½ sin²2t`. Evaluate it at `t = π/8`.

<details><summary>Answer</summary>

The state is already a sum of products with orthonormal partners on each side, so `s = |cos t|, |sin t|`. Then `cos⁴t + sin⁴t = (cos²t + sin²t)² − 2cos²t sin²t = 1 − ½ sin²2t`, which is 0.75 at `t = π/8`.

</details>

### 12.3.3 Density Matrices and the Partial Trace

The state of one half of an entangled pair is not a vector but a density matrix.

#### The Reduced Density Matrix

Alice can measure only observables `O_A ⊗ 1`, and in `|ψ⟩ = Σ c_ij|i⟩|j⟩`

    ⟨ψ|O_A ⊗ 1|ψ⟩ = Σ_{i,i′,j} c*_{i′j} ⟨i′|O_A|i⟩ c_ij = Tr(ρ_A O_A),      (ρ_A)_{ii′} = Σ_j c_ij c*_{i′j},

so `ρ_A = c c†`. This **reduced density matrix** gives every statistic Alice can measure. It is obtained from `ρ = |ψ⟩⟨ψ|` by summing over B's index, the **partial trace** `ρ_A = Tr_B ρ`. The core function reshapes `ρ` into one index pair per subsystem and traces out the unwanted ones:

```python
def partial_trace(rho, dims, keep):
    dims = list(dims)
    n = len(dims)
    rho = np.asarray(rho).reshape(dims + dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    for count, i in enumerate(sorted(trace_out, reverse=True)):
        m = n - count  # current number of subsystems
        rho = np.trace(rho, axis1=i, axis2=i + m)
    d = int(np.prod([dims[i] for i in keep]))
    return rho.reshape(d, d)
```

A density matrix is Hermitian, positive and of trace 1. With the SVD, `ρ_A = U SS† U†`: its eigenvectors are the `|a_k⟩` and its eigenvalues the `s_k²`. The **purity** `Tr ρ_A² = Σ s_k⁴` is 1 for a product, where `ρ_A` is a projector, and smaller otherwise. For the singlet `ρ_A = 𝟙/2`, the **maximally mixed** state, with purity ½.

**Example 12.17** (Reduced density matrices by the partial trace). For the states of Example 12.14 the program computes `ρ_A`, its eigenvalues against the `s_k²`, and the Bloch vector `Tr(ρ_A σ)` against `⟨ψ|σ ⊗ 1|ψ⟩` on the full state:

@@OUT 12.17@@

The eigenvalues are the squared Schmidt coefficients. Geometrically, the product's half sits on the Bloch sphere at the north pole, the partially entangled half inside at height `cos²(π/8) − sin²(π/8) = cos(π/4) = 0.7071`, and the singlet's half at the centre.

#### Mixed Is Not the Same as Superposed

[§8.3.2](08-spin.md#832-measuring-along-an-arbitrary-axis) wrote every spin state as `ρ = (1 + r·σ)/2` with `|r| ≤ 1`: pure states on the surface, mixed states inside. Picture the Bloch sphere as a globe. A pure state is a city on the surface, with a direction from the centre; a mixed state is underground; half a singlet is at the Earth's centre, with no direction at all.

"Up or down with probability ½" can mean two different things, as Example 8.17 found for an atomic beam. The superposition `|+x⟩ = (|↑⟩ + |↓⟩)/√2` is a pure state pointing along `+x`; the mixture `𝟙/2` points nowhere. Along `z` they agree. Along `x` the superposition gives `+1` every time, the mixture half the time. A mixture can also be made in many ways: a coin deciding between `|↑⟩` and `|↓⟩` gives `𝟙/2`, and so does a coin deciding between `|+x⟩` and `|−x⟩`. Since every statistic follows from `ρ`, *no measurement whatever* can tell these preparations apart. Section 12.4.3 rests on that fact.

**Example 12.18** (Mixed is not the same as superposed). `𝟙/2` against `|+⟩⟨+|`, and the two 50/50 mixtures:

@@OUT 12.18@@

Half a singlet is therefore not "really up or down, we just do not know which": the same `ρ_A = 𝟙/2` would equally be "really `+x` or `−x`", and the pair as a whole has nothing unknown about it. The mixedness of each half is the shadow, on one side, of correlations that belong to the pair.

#### Exercises

**Exercise 12.18.** Show that `ρ_A = c c†` has eigenvalues `s_k²` and purity `Σ s_k⁴`, and that `ρ_B = cᵀc*` has the same nonzero eigenvalues.

<details><summary>Answer</summary>

`c c† = U(SS†)U†` is a unitary similarity of `diag(s_k²)`, so the eigenvalues are `s_k²` and `Tr ρ_A² = Σ s_k⁴`. Tracing over A gives `(ρ_B)_{jj′} = Σ_i c_ij c*_{ij′}`, the matrix `cᵀc* = (c†c)*`; `c†c = V(S†S)V†` has the same nonzero eigenvalues, and conjugation leaves real eigenvalues unchanged. Both halves of a pure state are equally mixed.

</details>

**Exercise 12.19.** One source emits `|00⟩` or `|11⟩` at random; another emits `(|00⟩ + |11⟩)/√2`. Show that both give `ρ_A = 𝟙/2` and `⟨σ_z ⊗ σ_z⟩ = 1`. Which measurement tells them apart?

<details><summary>Answer</summary>

Both give equal `z` results every time and `ρ_A = ρ_B = 𝟙/2`. Along `x` the entangled state, which is also `(|++⟩ + |−−⟩)/√2`, has `⟨σ_x ⊗ σ_x⟩ = +1`, while the classical mixture has 0. Classical correlation lives in one basis; the entangled state is perfectly correlated or anticorrelated along every axis at once, which is what the Bell test of Sub chapter 12.4 exploits.

</details>

