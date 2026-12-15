# Chapter 11 — Quantum Information: Qubits, Gates and Algorithms

Every chapter so far has asked what quantum mechanics *is*. This chapter asks what it can *do*. A spin-½, a polarized photon or a pair of atomic levels stores one *qubit*, and a register of `n` qubits holds `2ⁿ` complex amplitudes. Unitary evolution processes all of them at once, and a measurement reads out a few bits. Quantum information theory asks what this arrangement allows and forbids, and what each task costs.

The answers surprise in both directions. An unknown quantum state cannot be copied, a restriction no classical bit suffers. Yet a shared entangled pair lets two parties move a qubit with two classical bits, or two bits with one qubit. One query to a black-box function settles a global property that a classical computer needs exponentially many queries to settle with certainty, and an unsorted list of `N` items can be searched in about `√N` steps. None of this needs new physics: two-level systems, tensor products, unitary evolution and the Born rule suffice. What is new is the point of view. A Hamiltonian becomes a *program*, and an entangled state a *resource* to be spent.

After this chapter you will be able to simulate `n`-qubit circuits with `aqm.py`, write any single-qubit gate as a rotation, explain why `{H, T, CNOT}` approximates every computation, prove the no-cloning theorem, run teleportation and superdense coding and account for their resources, and analyse Deutsch–Jozsa, Grover search and the quantum Fourier transform, including where each stops working. The chapter uses the density operators of [Chapter 1](01-density-operators.md), and the decoherence of [Chapter 10](10-open-systems.md) at one point: noise is the enemy of every protocol here.

The conventions follow the course module. Qubit 0 is the leftmost tensor factor and the most significant bit, so `|q₀q₁q₂⟩` is basis vector `4q₀ + 2q₁ + q₂`. States are NumPy vectors of length `2ⁿ`. All quantities are dimensionless (probabilities, fidelities, entropies in bits), and no `ħ` appears, because a gate is specified by its matrix rather than by the Hamiltonian that produces it. The program `book/examples/ch11.py` checks every number below, and the notebook `notebooks/ch11-quantum-information.ipynb` plots the Grover curves, the teleportation fidelities and the QFT spectra.

## 11.1 Qubits, Registers and Gates

A classical computer acts on bits with logic gates, a quantum computer on qubits with unitary matrices. This sub chapter sets up the state space and notation, introduces the standard gates, and ends with universality: a small fixed set of gates approximates any computation.

### 11.1.1 Qubits and Registers

The first course built the two-level system in full (the quantum mechanics book, §7.1 and §8.3). Here it gets a new name and a new job, and the new ingredient is bookkeeping: how to label `2ⁿ` amplitudes and act on a few qubits of a large register.

#### The Qubit as a Two-Level System

A *qubit* is any quantum system with state space `ℂ²` and a chosen orthonormal basis `{|0⟩, |1⟩}`, the *computational basis*: spin up and down, two polarizations, or two levels of an ion. The general pure state is `|ψ⟩ = α|0⟩ + β|1⟩` with `|α|² + |β|² = 1`, and a measurement in the computational basis gives the bit 0 with probability `|α|²` and 1 with probability `|β|²`. The overall phase is unobservable, so a pure state has two real parameters:

    |ψ(θ, φ)⟩ = cos(θ/2)|0⟩ + e^{iφ} sin(θ/2)|1⟩,   0 ≤ θ ≤ π,  0 ≤ φ < 2π.

The pair `(θ, φ)` is a point on the *Bloch sphere*, with Bloch vector `r = (sin θ cos φ, sin θ sin φ, cos θ) = ⟨σ⟩` (the quantum mechanics book, §8.3.1). [§1.1.3](01-density-operators.md#113-the-bloch-ball) extended the picture to mixed states, `ρ = (I + r·σ)/2` with `|r| ≤ 1`, which fill the ball.

A qubit is not "a bit that is 0 and 1 at the same time". A better picture is a compass needle that can point anywhere on the sphere but, asked a yes-or-no question about one axis, answers only "along" or "against", at random, with probabilities `cos²(Θ/2)` and `sin²(Θ/2)` set by the angle `Θ` between needle and axis. The continuous information in `θ` and `φ` is there to be *processed*, but at most one bit comes out per measurement. This tension runs through the whole chapter.

**Example 11.1** (A qubit on the Bloch sphere). Take `θ = π/3` and `φ = π/4`. The Bloch vector should be `(√6/4, √6/4, ½)`. The program builds the state, computes `⟨σ⟩` with `aqm.bloch_vector`, and also applies the Hadamard gate `H` of [§11.1.2](#1112-the-standard-gates) to `|0⟩`:

```text
--- Example 11.1: A qubit on the Bloch sphere
theta = pi/3, phi = pi/4: amplitudes (+0.8660+0.0000i, +0.3536+0.3536i)
  Bloch vector (0.612372, 0.612372, 0.500000), length 1.000000
H|0> = (+0.7071+0.0000i, +0.7071+0.0000i), Bloch vector (1.000000, 0.000000, 0.000000)
```

The vector has length 1, as for every pure state, and `√6/4 = 0.612372`. The state `|+⟩ = H|0⟩` points along `+x`. A measurement in the computational basis gives a fair coin, yet the state is completely definite: measured along `x`, it gives `+` every time.

#### n Qubits and the Ordering Convention

`n` qubits live in `ℂ^{2ⁿ}`, the tensor product of `n` copies of `ℂ²` (the quantum mechanics book, §12.3.1). The product basis states `|q₀⟩ ⊗ ⋯ ⊗ |q_{n−1}⟩` are written as bit strings `|q₀q₁…q_{n−1}⟩`, and the course module reads the string as a binary number with qubit 0 *most significant*:

    |q₀q₁…q_{n−1}⟩  ↔  basis index  i = Σ_k q_k 2^{n−1−k}.

This is the order `np.kron` produces when the factors are listed left to right, so `aqm.kron(a, b, c)` puts qubit 0 in `a`. A gate `G` on qubit `k` alone is `I ⊗ ⋯ ⊗ G ⊗ ⋯ ⊗ I` with `G` in slot `k`. Some textbooks and packages put qubit 0 at the *least* significant end instead. Neither is more correct, but mixing them is one of the commonest sources of wrong answers, so a convention should be stated and tested once, as here.

A general state has `2ⁿ` amplitudes, a product state only `n` Bloch vectors: `2^{n+1} − 2` real parameters against `2n` (the quantum mechanics book, Example 12.12). This exponential gap is the raw material of quantum computation, and the reason classical simulation runs out of memory so fast.

**Example 11.2** (Basis order: qubit 0 is the leftmost factor). The program locates `|011⟩`, `|101⟩` and `|110⟩` built with `aqm.kron`, and applies `X = σ_x`, the bit flip, to qubit 0 and to qubit 2 of `|011⟩` with `aqm.apply_gate`:

```text
--- Example 11.2: Basis order: qubit 0 is the leftmost factor
|011> = basis vector 3  (4 q0 + 2 q1 + q2 = 3)
|101> = basis vector 5  (4 q0 + 2 q1 + q2 = 5)
|110> = basis vector 6  (4 q0 + 2 q1 + q2 = 6)
X on qubit 0 of |011>: basis vector 7   X on qubit 2: basis vector 2
```

Flipping qubit 0 adds 4 to the index (`|011⟩ → |111⟩`). Flipping qubit 2 changes the last bit (`|011⟩ → |010⟩`). The program checks both against the matrices `X ⊗ I ⊗ I` and `I ⊗ I ⊗ X`.

#### Simulating Without the Big Matrix: apply_gate

Building the `2ⁿ × 2ⁿ` matrix of a one-qubit gate and multiplying is wasteful: the matrix is almost all zeros and needs the square of the state's memory. The course module reshapes the state into an array with one index of length 2 per qubit and contracts the gate with the indices it acts on:

```python
def apply_gate(state, gate, targets, n_qubits):
    k = len(targets)
    psi = np.asarray(state, dtype=complex).reshape([2] * n_qubits)
    g = np.asarray(gate, dtype=complex).reshape([2] * (2 * k))
    psi = np.tensordot(g, psi, axes=(list(range(k, 2 * k)), list(targets)))
    return np.moveaxis(psi, list(range(k)), list(targets)).reshape(-1)
```

After the reshape, `ψ_i` is addressed by its bits, `ψ[q₀, …, q_{n−1}]`. A `k`-qubit gate becomes `2k` indices, `k` outputs then `k` inputs. `tensordot` sums the inputs against the target qubits, and `moveaxis` puts the outputs back in the targets' slots. For CNOT the first target is the control. The cost is `O(2ⁿ2^k)` operations and no extra memory. In spreadsheet terms, a one-qubit gate mixes only pairs of cells that differ in one label, and `apply_gate` applies the same `2 × 2` recipe to each such pair instead of writing a recipe for every pair of cells.

**Example 11.3** (apply_gate against an explicit permutation). CNOT is a permutation of basis states. The program applies it with control qubit 3 and target qubit 1 to a random 5-qubit state (seed 1), compares with the permutation computed bit by bit, and tabulates the memory needed:

```text
--- Example 11.3: apply_gate against an explicit permutation
5 qubits, CNOT with control 3 and target 1: max |apply_gate - permutation| = 0.0e+00
  n   state vector      full 2^n x 2^n matrix   (complex128, 16 bytes each)
  10        16 KiB            16 MiB
  20        16 MiB            16 TiB
  30        16 GiB            16 EiB
```

The agreement is exact, since a permutation does no arithmetic. A 30-qubit state fits in a workstation; its unitary would need 16 exbibytes. The state vector doubles with every qubit, to 16 PiB at 50 (Exercise 11.2), which is why Feynman suggested in 1982 that quantum systems are best simulated by quantum systems.

#### Exercises

**Exercise 11.1.** Which basis vector is `|110⟩` in the course convention, and which if qubit 0 is the *least* significant bit? Which strings have the same index in both?

<details><summary>Answer</summary>

`4·1 + 2·1 + 0 = 6` in the course convention, and `1 + 2·1 + 4·0 = 3` in the reversed one, which reads the string backwards. The index agrees exactly for palindromes, `000, 010, 101, 111`, so a test on `|101⟩` alone would not catch a convention error.

</details>

**Exercise 11.2.** How much memory does a state vector of 30 qubits need in double-precision complex numbers? Of 50 qubits?

<details><summary>Answer</summary>

At 16 bytes per amplitude, `16 × 2³⁰ B = 16 GiB` for 30 qubits and `16 × 2⁵⁰ B = 16 PiB` for 50, more than the memory of the largest supercomputers. Brute-force simulation therefore stops near 45–50 qubits. Beyond that a classical simulation must exploit structure (little entanglement, few non-Clifford gates, or noise), which a generic quantum computation lacks.

</details>

**Exercise 11.3.** Show that `H^{⊗n}|x⟩ = 2^{−n/2} Σ_y (−1)^{x·y}|y⟩`, with `x·y = Σ_k x_k y_k mod 2`, so that `H^{⊗n}|0…0⟩` is the uniform superposition. Write out the signs for `x = 101`.

<details><summary>Answer</summary>

For one qubit, `H|x⟩ = (|0⟩ + (−1)^x|1⟩)/√2 = 2^{−1/2}Σ_y (−1)^{xy}|y⟩`. The tensor product of `n` factors is a sum over strings `y` with sign `Π_k (−1)^{x_k y_k} = (−1)^{x·y}`, all `+` for `x = 0…0`. For `x = 101` the sign of `|y⟩` is `(−1)^{y₀+y₂}`, which for `y = 000 … 111` gives `+ − + − − + − +`, as the program prints. The identity drives Deutsch–Jozsa and Bernstein–Vazirani ([§11.4.1](#1141-deutschjozsa)).

</details>

### 11.1.2 The Standard Gates

A *gate* is a unitary on one, two or a few qubits, and a handful of them, with standard names, form the instruction set of a quantum computer. This section introduces them, shows that every single-qubit gate is a rotation of the Bloch sphere, and works out how two-qubit gates move errors around.

#### Pauli, Hadamard, S and T

The Pauli matrices are gates: `X` flips the bit, `|0⟩ ↔ |1⟩`, `Z` flips the *phase*, `|1⟩ → −|1⟩`, and `Y = iXZ` does both. The other standard gates are

    H = (X + Z)/√2 = (1/√2)[[1, 1], [1, −1]],   S = diag(1, i),   T = diag(1, e^{iπ/4}).

The Hadamard swaps the computational basis with the *conjugate basis* `|±⟩ = (|0⟩ ± |1⟩)/√2`. It is Hermitian and unitary, so `H² = I`, and conjugating by it exchanges `X` and `Z`: a bit flip seen through Hadamard glasses is a phase flip. The phase gates form a tower, `T² = S`, `S² = Z`, `T⁸ = I`. The module defines them as `GATE_H`, `GATE_S` and `GATE_T`, with the Pauli matrices `SIGMA_X`, `SIGMA_Y`, `SIGMA_Z` shared with earlier chapters.

**Example 11.4** (Hadamard, S and T identities). The program multiplies the matrices and checks that the largest entry of each difference is below `10⁻¹⁵`:

```text
--- Example 11.4: Hadamard, S and T identities
  H^2 = I    max deviation < 1e-15: True
  H X H = Z  max deviation < 1e-15: True
  H Z H = X  max deviation < 1e-15: True
  H Y H = -Y max deviation < 1e-15: True
  T^2 = S    max deviation < 1e-15: True
  S^2 = Z    max deviation < 1e-15: True
  T^8 = I    max deviation < 1e-15: True
```

Every identity holds to a few units of `2⁻⁵² ≈ 2.2 × 10⁻¹⁶`. `HYH = −Y` follows from the others: `HYH = i(HXH)(HZH) = iZX = −Y`.

#### Single-Qubit Gates as Rotations

The rotation operator `R_n(θ) = e^{−iθ n·σ/2} = cos(θ/2) I − i sin(θ/2) n·σ` turns the Bloch vector by `θ` about the axis `n` (the quantum mechanics book, §8.2.2 and §8.4.2). Conversely, *every* `2 × 2` unitary is a rotation times a phase, `U = e^{iα} R_n(θ)`. Write `det U = e^{2iα}`. Then `V = e^{−iα}U` is in `SU(2)`, and every element of `SU(2)` is `a₀I − i a·σ` with real `a₀² + |a|² = 1`, so `a₀ = cos(θ/2)` and `a = sin(θ/2)n`. Traces read off the parameters: `cos(θ/2) = ½ Re Tr V` and `n_k sin(θ/2) = ½ Re(i Tr Vσ_k)`. The phase `α` is fixed only up to `π`, since `−V` is the same rotation with `θ → 2π − θ` and `n → −n`: the `SU(2)` double cover of the quantum mechanics book's §8.4.3. The program picks `cos(θ/2) ≥ 0`.

**Example 11.5** (Single-qubit gates as rotations). The program extracts `(α, θ, n)` from four gates and compares with the closed forms:

```text
--- Example 11.5: Single-qubit gates as rotations
  gate   alpha/pi   theta/pi   axis n
  H       0.5000     1.0000   (0.7071, 0.0000, 0.7071)
  S       0.2500     0.5000   (0.0000, 0.0000, 1.0000)
  T       0.1250     0.2500   (0.0000, 0.0000, 1.0000)
  X       0.5000     1.0000   (1.0000, 0.0000, 0.0000)
```

The Hadamard is a half-turn about the diagonal between `x` and `z`, which swaps `x` and `z` and reverses `y`: the geometry behind `HXH = Z` and `HYH = −Y`. `S` and `T` turn about `z` by `π/2` and `π/4`; `T = e^{iπ/8}R_z(π/4)` is why `T` is called the "`π/8` gate".

#### Two-Qubit Gates: CNOT, CZ, SWAP and Controlled Phase

The controlled-NOT flips the *target* (second qubit) if and only if the *control* (first) is `|1⟩`:

    CNOT = |0⟩⟨0| ⊗ I + |1⟩⟨1| ⊗ X,   CNOT|c, t⟩ = |c, t ⊕ c⟩.

On basis states it is the reversible XOR. On superpositions it does what no classical gate can: `CNOT|+⟩|0⟩ = (|00⟩ + |11⟩)/√2` is entangled. The controlled-Z, `CZ = diag(1, 1, 1, −1)`, is symmetric in its qubits, so "control" and "target" are words, not physics, and `CNOT = (I ⊗ H) CZ (I ⊗ H)` because `HZH = X`. The controlled phase `aqm.controlled_phase(φ) = diag(1, 1, 1, e^{iφ})` appears in the QFT, and `SWAP` exchanges two qubits.

**Example 11.6** (Two-qubit gates). The program checks these relations, builds SWAP from three CNOTs with `aqm.circuit_unitary`, and makes a Bell state:

```text
--- Example 11.6: Two-qubit gates
  (I x H) CZ (I x H) = CNOT: True
  SWAP CZ SWAP = CZ (control and target interchangeable): True
  three alternating CNOTs = SWAP: True
  CNOT |+>|0> = (+0.7071+0.0000i, +0.0000+0.0000i, +0.0000+0.0000i, +0.7071+0.0000i)
```

Three CNOTs swap two qubits for the same reason that three XORs swap two registers without a temporary: `a ← a ⊕ b`, `b ← b ⊕ a`, `a ← a ⊕ b`. The last line is the Bell state `|Φ⁺⟩` of [§11.2.2](#1122-bell-states-and-the-ebit).

#### Error Propagation Through CNOT

An accidental Pauli is the simplest model of an error: `X` is a bit flip, `Z` a phase flip. An error `P` just before a CNOT is equivalent to the error `CNOT P CNOT` just after it, because `CNOT·P = (CNOT P CNOT)·CNOT` and `CNOT² = I`.

**Example 11.7** (How CNOT moves Pauli errors). The program conjugates the four single-qubit Paulis:

```text
--- Example 11.7: How CNOT moves Pauli errors
  CNOT (X x I) CNOT = X x X: True
  CNOT (I x X) CNOT = I x X: True
  CNOT (Z x I) CNOT = Z x I: True
  CNOT (I x Z) CNOT = Z x Z: True
```

A bit flip on the control spreads *forward* to the target, as the XOR picture suggests. A phase flip on the target spreads *backward* to the control, which has no classical counterpart: it is the first rule seen through Hadamard glasses, since `(H ⊗ H) CNOT (H ⊗ H)` is a CNOT with the roles exchanged (Exercise 11.5). Error-correction circuits use exactly these rules, copying bit-flip parities forward onto ancillas and phase-flip parities backward.

#### Exercises

**Exercise 11.4.** Verify `HXH = Z`, `HZH = X`, `T² = S`, `S² = Z`, `CNOT = (I ⊗ H) CZ (I ⊗ H)`, `CNOT (X ⊗ I) CNOT = X ⊗ X` and `CNOT (I ⊗ Z) CNOT = Z ⊗ Z` by hand.

<details><summary>Answer</summary>

With `H = (X + Z)/√2`: `HXH = (X + Z)X(X + Z)/2 = (X + Z + Z + ZXZ)/2 = Z`, since `ZXZ = −X`; `HZH = X` likewise. `T² = diag(1, i) = S` and `S² = diag(1, −1) = Z`. With `P_c = |c⟩⟨c|`: `(I ⊗ H) CZ (I ⊗ H) = P₀ ⊗ I + P₁ ⊗ HZH = CNOT`. Next, `CNOT (X ⊗ I) CNOT = Σ_{ab} P_a X P_b ⊗ X^{a+b}`, and only `a ≠ b` survives, giving `(|0⟩⟨1| + |1⟩⟨0|) ⊗ X = X ⊗ X`. Finally `CNOT (I ⊗ Z) CNOT = Σ_c P_c ⊗ X^c Z X^c = P₀ ⊗ Z − P₁ ⊗ Z = Z ⊗ Z`. The program checks all seven. The last two say that CNOT copies `X` errors forward and `Z` errors backward, the starting point of error-correction circuits.

</details>

**Exercise 11.5.** Show that `(H ⊗ H) CNOT (H ⊗ H)` is a CNOT whose control is the *second* qubit.

<details><summary>Answer</summary>

Insert `CNOT = (I ⊗ H) CZ (I ⊗ H)`: the Hadamards on the second qubit cancel (`H² = I`), leaving `(H ⊗ I) CZ (H ⊗ I)`. CZ is symmetric, so this is a CNOT with control 1 and target 0, `SWAP·CNOT·SWAP`, as the program confirms. In the `|±⟩` basis control and target exchange roles: they describe a basis, not the interaction.

</details>

### 11.1.3 Universality

NAND gates alone build every Boolean function. Is there a finite instruction set for quantum computers? Single-qubit gates together with CNOT build any unitary *exactly*, but single-qubit gates form a continuum. A finite set such as `{H, T, CNOT}` approximates any unitary *to any accuracy*, at a cost that grows only polylogarithmically with the accuracy.

#### Exact Universality: Single-Qubit Gates plus CNOT

Barenco et al. (1995) proved that every `n`-qubit unitary is a product of CNOTs and single-qubit gates. A `2ⁿ × 2ⁿ` unitary factors into *two-level* unitaries, each acting on a pair of basis states, by zeroing one off-diagonal entry at a time as in Gaussian elimination, and each two-level unitary is a multiply-controlled single-qubit gate dressed with CNOTs. The construction uses `O(n²4ⁿ)` gates. A *generic* unitary cannot do much better, since `U(2ⁿ)` has `4ⁿ` real parameters and each gate supplies a few: efficient algorithms are rare unitaries with structure.

Each single-qubit gate, in turn, is a product of rotations about two fixed axes, the Euler decomposition familiar from rigid-body mechanics:

    U = e^{iα} R_z(β) R_y(γ) R_z(δ),   R_z(β)R_y(γ)R_z(δ) = [[e^{−i(β+δ)/2}c, −e^{−i(β−δ)/2}s], [e^{i(β−δ)/2}s, e^{i(β+δ)/2}c]],

with `c = cos(γ/2)` and `s = sin(γ/2)`. The magnitudes of the first column of `V = e^{−iα}U` fix `γ`, and its two phases fix `β + δ` and `β − δ`.

**Example 11.8** (Euler angles of a random unitary). The program draws a random unitary (QR decomposition of a complex Gaussian matrix, seed 8), extracts the angles and rebuilds the product:

```text
--- Example 11.8: Euler angles of a random unitary
  alpha = 0.999502, beta = -0.313317, gamma = 1.043934, delta = -5.823337 rad
  max |e^(i alpha) Rz(beta) Ry(gamma) Rz(delta) - U| = 3.1e-16
  n = 1: a general U(2^n) has 4 real parameters
  n = 2: a general U(2^n) has 16 real parameters
  n = 3: a general U(2^n) has 64 real parameters
```

Four angles reproduce the unitary to rounding. The count `4ⁿ = d²` is the dimension of `U(d)`. One parameter is the global phase, which becomes physical only when `U` is applied under the control of another qubit (Exercise 11.8).

#### A Finite Gate Set: H, T and an Irrational Angle

A real device performs only a finite menu of gates precisely, and an error-corrected one even fewer. The standard menu is `{H, T, CNOT}`. Why should two fixed single-qubit gates reach every rotation? `T = e^{iπ/8}R_z(π/4)` turns by `π/4` about `z`, and `HTH = e^{iπ/8}R_x(π/4)` does the same about `x`, because `H` swaps the axes. Their product is a rotation about a new axis `n` by an angle `θ` with (Exercise 11.6)

    cos(θ/2) = cos²(π/8).

This `θ` is an irrational multiple of `π`, so the powers `R_n(kθ)` never repeat and, by the pigeonhole principle, come arbitrarily close to every rotation about `n`. A second family about another axis, such as `H(T·HTH)H`, then gives all of `SU(2)` through Euler angles. Picture a clock hand that advances by an irrational fraction of a turn at each tick: it never returns to its start, and its positions sprinkle the dial ever more densely. `T` alone, advancing by `1/8` turn, visits only eight positions forever.

**Example 11.9** (The rotation T(HTH)). The program multiplies the matrices, removes the phase, and reads off angle and axis:

```text
--- Example 11.9: The rotation T(HTH)
  rotation angle theta = 1.096057 rad = 0.348886 pi
  cos(theta/2) = 0.853553;  cos^2(pi/8) = 0.853553
  axis n = (0.678598, 0.281085, 0.678598)
```

`cos(θ/2)` matches `cos²(π/8) = (2 + √2)/4`, and the axis is `(cos(π/8), sin(π/8), cos(π/8))/√(1 + cos²(π/8))`. That `θ/π` is irrational is a theorem, not something a computation can show, since every floating-point number is rational. The proof is short: `cos θ = 2cos⁴(π/8) − 1 = (2√2 − 1)/4`, so `x = 2cos θ` satisfies `4x² + 4x − 7 = 0`. For `θ = 2πp/q`, `x = ζ + ζ⁻¹` with `ζ = e^{2πip/q}` would be an *algebraic integer*, a root of a monic integer polynomial, but the minimal polynomial `x² + x − 7/4` of `x` is not integral.

#### Solovay–Kitaev and the Cost of Accuracy

Density settles *whether* every rotation can be approximated, not *how many* gates it takes. If the angles `kθ` are spread evenly, the best of the first `K` powers lies within about `π/K` of a target (the points are `2π/K` apart), so accuracy `ε` costs about `1/ε` gates. The Solovay–Kitaev theorem does exponentially better: any single-qubit unitary is reached to accuracy `ε` by `O(log^c(1/ε))` gates from any finite, inverse-closed set that generates a dense subgroup of `SU(2)`, with `c` close to 4 in the construction of Dawson and Nielsen (2006). The idea is a recursion. A group commutator `VWV†W†` of two rotations by angles of order `δ` is a rotation by an angle of order `δ²`, so each level squares the accuracy while multiplying the length by a constant. A counting argument (Exercise 11.7) shows that no method can beat `O(log(1/ε))`.

**Example 11.10** (Powers of T(HTH) fill the circle). The program searches the powers `k ≤ K` of the rotation of Example 11.9 for the one closest to a rotation by 1 rad about the same axis:

```text
--- Example 11.10: Powers of T(HTH) fill the circle
  powers k <= K   best k   |k theta - 1 rad| (mod 2 pi)
      10               1   9.61e-02
     100              64   3.26e-02
    1000             792   2.57e-03
   10000            7522   2.41e-04
```

Each factor of 10 in `K` buys roughly a factor of 10 in accuracy (less from 10 to 100, where the best approximants are irregular), the `1/K` law of an evenly sprinkled circle. The program confirms the last line by raising the matrix to the power 7522. This naive strategy costs `O(1/ε)` gates.

#### Exercises

**Exercise 11.6.** Derive `cos(θ/2) = cos²(π/8)` and the axis of `T·HTH` by multiplying the rotations by hand.

<details><summary>Answer</summary>

Write `c = cos(π/8)` and `s = sin(π/8)`. Up to the phase `e^{iπ/4}`, `T·HTH = R_z(π/4)R_x(π/4) = (c − isZ)(c − isX) = c² − isc(X + Z) − s²ZX`. With `ZX = iY` the last term is `−is²Y`, so

    T·HTH ∝ c² I − i (sc X + s² Y + sc Z).

Compare with `cos(θ/2) I − i sin(θ/2) n·σ`: `cos(θ/2) = c² = cos²(π/8) = 0.853553` and `n ∝ (sc, s², sc) ∝ (c, s, c)`, normalized by `√(2c² + s²) = √(1 + c²)`. Numerically `θ = 2 arccos(0.853553) = 1.096057 rad = 0.348886π`. To read `θ` from the matrix, remove the global phase by dividing by `√det`. The eigenvalues are then `e^{±iθ/2}`. The program checks the product formula against the module's matrices.

</details>

**Exercise 11.7.** Give a counting lower bound on the length `L` of sequences from a two-gate set that approximate every single-qubit unitary to accuracy `ε`. Evaluate it for `ε = 10⁻², 10⁻³, 10⁻⁶`.

<details><summary>Answer</summary>

There are at most `2^L` sequences of length `L`, and covering the three-dimensional `SU(2)` with balls of radius `ε` takes of order `ε⁻³` balls, each containing a sequence. So `2^L ≳ ε⁻³` and `L ≳ 3 log₂(1/ε)`: `19.93`, `29.90` and `59.79` (up to an additive constant). Solovay–Kitaev's `O(log^c(1/ε))` is polynomially longer than this bound but exponentially shorter than Example 11.10's `O(1/ε)`.

</details>

**Exercise 11.8.** Show that the *controlled* global phase `C(e^{iα}I)` equals `diag(1, e^{iα}) ⊗ I`. What is `C(−I)`?

<details><summary>Answer</summary>

`C(e^{iα}I) = |0⟩⟨0| ⊗ I + |1⟩⟨1| ⊗ e^{iα}I = diag(1, e^{iα}) ⊗ I`, a phase gate on the *control*, observable when the control is in superposition. For `α = π`, `C(−I) = Z ⊗ I`. A `2π` rotation (`−I` in `SU(2)`) is invisible alone but measurable under control, which is the neutron-interferometry experiment of the quantum mechanics book, §8.4.3, with the path as the control. The same mechanism is phase kickback ([§11.4.1](#1141-deutschjozsa)).

</details>

## 11.2 No Cloning and the Ebit

Classical information can be copied freely; quantum information cannot. This sub chapter proves the no-cloning theorem, shows what it protects, and introduces the resource that replaces copying in quantum protocols: the shared Bell pair, or *ebit*.

### 11.2.1 The No-Cloning Theorem

A *cloner* would be a fixed unitary `U` with `U|ψ⟩|0⟩ = |ψ⟩|ψ⟩` for every `|ψ⟩`, the second qubit being a blank. Wootters and Zurek (1982) showed that none exists. Two proofs, from linearity and from inner products, each teach something.

#### The Linearity Argument

Suppose `U` clones the basis states, `U|0⟩|0⟩ = |00⟩` and `U|1⟩|0⟩ = |11⟩`. Linearity then fixes its action on a superposition:

    U(a|0⟩ + b|1⟩)|0⟩ = a|00⟩ + b|11⟩,

while two copies would be `a²|00⟩ + ab|01⟩ + ab|10⟩ + b²|11⟩`. They agree only if `ab = 0`. A machine that copies `|0⟩` and `|1⟩` *entangles* a superposition with the blank instead of copying it. CNOT is such a machine, a perfect copier of classical bits.

**Example 11.11** (CNOT as a would-be cloner). For `|ψ⟩ = c|0⟩ + e^{iφ}s|1⟩`, with `c = cos(θ/2)` and `s = sin(θ/2)`, the overlap of `CNOT|ψ⟩|0⟩` with `|ψ⟩|ψ⟩` is `c³ + e^{−iφ}s³`. The *fidelity* `F = |⟨ψψ|out⟩|²`, the probability that the output passes a test for two perfect copies, is therefore `c⁶ + s⁶ + 2c³s³ cos φ`:

```text
--- Example 11.11: CNOT as a would-be cloner
  input     fidelity |<psi psi| CNOT |psi 0>|^2   formula c^6 + s^6 + 2 c^3 s^3 cos(phi)
  |0>       1.000000                               1.000000
  |1>       1.000000                               1.000000
  |+>       0.500000                               0.500000
  |+i>      0.250000                               0.250000
  |->       0.000000                               0.000000
```

The copier is perfect at the poles and fails on the equator. For `|+⟩` the output is `|Φ⁺⟩` and `|⟨++|Φ⁺⟩|² = ½`. For `|−⟩` the output `|Φ⁻⟩` is orthogonal to `|−−⟩`. Over the whole Bloch sphere the average is exactly ½ (Exercise 11.9).

#### The Inner-Product Argument

The second proof assumes nothing about which states are copied. If `U` clones `|ψ⟩` and `|φ⟩`, unitarity preserves the inner product of the inputs:

    ⟨φ|ψ⟩ = (⟨φ|⟨0|)U†U(|ψ⟩|0⟩) = (⟨φ|⟨φ|)(|ψ⟩|ψ⟩) = ⟨φ|ψ⟩².

A number equal to its square is 0 or 1. **Only mutually orthogonal states can be copied** by one machine. Adding an ancilla with a state-dependent output, `|E⟩ → |E_ψ⟩`, does not help (Exercise 11.10). The theorem is a face of a familiar limit: two states with overlap `s` cannot be distinguished with certainty, but many clones could be measured until they were.

**Example 11.12** (A copier for one basis fails on the other). `(H ⊗ H) CNOT (H ⊗ I)` copies `|±⟩` with a blank `|0⟩`: `H` turns `|±⟩` into a bit, CNOT copies it, and the Hadamards turn both bits back.

```text
--- Example 11.12: A copier for one basis fails on the other
  (H x H) CNOT (H x I) on |+>|0>: two-copy fidelity 1.000000
  (H x H) CNOT (H x I) on |->|0>: two-copy fidelity 1.000000
  (H x H) CNOT (H x I) on |0>|0>: two-copy fidelity 0.500000
  (H x H) CNOT (H x I) on |1>|0>: two-copy fidelity 0.000000
  overlap <0|+> = 0.707107; overlap of the copies <00|++> = 0.500000
```

The failure pattern mirrors Example 11.11: a copier for one basis is a measurement of that basis in disguise, and it scrambles the other. The last line is the inner-product proof in numbers: inputs with overlap 0.707107 would need outputs with overlap 0.5, and no unitary changes an overlap.

#### What No-Cloning Forbids and Allows

No-cloning protects relativity. Whatever axis Alice measures her half of a singlet along, Bob's half is left in `I/2` (the quantum mechanics book, §12.4.3), which is why her choice cannot signal. With a cloner it could. If Alice measures along `z`, Bob holds `|0⟩` or `|1⟩`; along `x`, `|+⟩` or `|−⟩`. One copy of either mixture is `I/2`, but clones of them differ.

**Example 11.13** (Copies would make mixtures distinguishable). The program forms the `N`-copy states `½(|0⟩⟨0|^{⊗N} + |1⟩⟨1|^{⊗N})` and `½(|+⟩⟨+|^{⊗N} + |−⟩⟨−|^{⊗N})` and their trace distance `D_N`, half the sum of the absolute eigenvalues of the difference. By Helstrom's theorem the best measurement tells two equally likely states apart with probability `(1 + D)/2`:

```text
--- Example 11.13: Copies would make mixtures distinguishable
  copies N   trace distance D_N   Helstrom success (1 + D_N)/2
     1       0.000000             0.500000
     2       0.500000             0.750000
     3       0.866025             0.933013
     4       0.933013             0.966506
```

With one copy Bob can only guess; with two clones he would be right 75% of the time. By hand: on `{|00⟩, |11⟩}` the difference is `¼[[1, −1], [−1, 1]]` (eigenvalues 0, ½), on `{|01⟩, |10⟩}` it is `−¼[[1, 1], [1, 1]]` (0, −½), so `D₂ = ½`. A cloner would turn entanglement into a telephone.

What remains allowed: known states can be prepared at will, orthogonal states (classical bits) copied, and unknown states cloned imperfectly, with fidelity at most `5/6` per copy for the optimal universal cloner of Bužek and Hillery. And quantum information can be *moved* without being copied, as teleportation does in [§11.3.1](#1131-teleportation), destroying the original.

#### Exercises

**Exercise 11.9.** Average the CNOT-cloning fidelity of Example 11.11 over the Bloch sphere.

<details><summary>Answer</summary>

Averaged over `φ`, the cross term of `F = c⁶ + s⁶ + 2c³s³ cos φ` vanishes. With `z = cos θ`, `c² = (1 + z)/2` and `s² = (1 − z)/2`, and the uniform measure on the sphere is uniform in `z ∈ [−1, 1]`, with `⟨z²⟩ = 1/3`. Then

    ⟨F⟩ = ⟨((1 + z)/2)³ + ((1 − z)/2)³⟩ = ⟨2 + 6z²⟩/8 = (2 + 2)/8 = ½.

The program obtains the average 0.500000 by Gauss–Legendre quadrature in `z` and a uniform grid in `φ`, exact for these polynomials.

</details>

**Exercise 11.10.** A cloner is allowed a third system that ends in a state depending on the input: `U|ψ⟩|0⟩|E⟩ = |ψ⟩|ψ⟩|E_ψ⟩`. Show that it still cannot clone `|0⟩` and `|+⟩`.

<details><summary>Answer</summary>

Inner products give `⟨0|+⟩ = ⟨0|+⟩²⟨E_0|E_+⟩`, so `⟨E_0|E_+⟩ = 1/⟨0|+⟩ = √2 = 1.414214`. But two unit vectors have an overlap of modulus at most 1 (Cauchy–Schwarz). The garbage cannot absorb the mismatch. For orthogonal inputs the equation reads `0 = 0` and imposes nothing, which is why bits can be copied.

</details>

### 11.2.2 Bell States and the Ebit

In the first course entanglement was the puzzle behind EPR and Bell's theorem (the quantum mechanics book, §12.4). Quantum information treats it as a *resource*, counted in *ebits*: one ebit is the entanglement of one maximally entangled pair of qubits.

#### The Bell Basis

The four *Bell states*

    |Φ^±⟩ = (|00⟩ ± |11⟩)/√2,   |Ψ^±⟩ = (|01⟩ ± |10⟩)/√2

form an orthonormal basis of two qubits. Each is maximally entangled: either reduced state is `I/2` and the entanglement entropy is 1 bit ([§1.3.2](01-density-operators.md#132-the-schmidt-decomposition)). Each is made by a two-gate circuit from a basis state,

    |B_{m₀m₁}⟩ = CNOT (H ⊗ I)|m₀m₁⟩,

where `m₀` sets the sign and `m₁` chooses `Φ` (equal bits) or `Ψ` (opposite bits). Run backwards, CNOT then `H ⊗ I` maps each Bell state to a basis state, so a *Bell measurement* is this inverse circuit followed by an ordinary measurement (Exercise 11.12).

The quantum mechanics book (§12.4.1) showed where the picture of a pair of gloves fails. A better picture of `|Φ⁺⟩` is a pair of compasses that agree along *every* axis, while each alone points nowhere. The information lives only in the relation between them: one ebit is one bit of pure correlation and no local information.

**Example 11.14** (The Bell basis from CNOT and H). The program runs the circuit on the four basis states and computes the entropy with `aqm.entanglement_entropy`:

```text
--- Example 11.14: The Bell basis from CNOT and H
  B_00 = (+0.7071+0.0000i, +0.0000+0.0000i, +0.0000+0.0000i, +0.7071+0.0000i) = Phi+  entropy 1.000000 bit
  B_01 = (+0.0000+0.0000i, +0.7071+0.0000i, +0.7071+0.0000i, +0.0000+0.0000i) = Psi+  entropy 1.000000 bit
  B_10 = (+0.7071+0.0000i, +0.0000+0.0000i, +0.0000+0.0000i, -0.7071+0.0000i) = Phi-  entropy 1.000000 bit
  B_11 = (+0.0000+0.0000i, +0.7071+0.0000i, -0.7071+0.0000i, +0.0000+0.0000i) = Psi-  entropy 1.000000 bit
```

`B₁₁ = |Ψ⁻⟩` is the singlet of the first course. The program also checks that the four are orthonormal and that each reduced state, from `aqm.partial_trace`, is `I/2`.

#### Local Operations Move Between Bell States

A Pauli on *one* qubit of `|Φ⁺⟩` reaches every other Bell state:

    (Z^{b₀}X^{b₁} ⊗ I)|Φ⁺⟩ = |B_{b₀b₁}⟩.

`X` turns `|00⟩ + |11⟩` into `|10⟩ + |01⟩`, and `Z` puts a minus sign on the term whose first qubit is 1. Four orthogonal global states are reached by acting on one half, yet the reduced state stays `I/2`: the change is written into the correlation. A useful identity slides operators between the halves, `(A ⊗ I)|Φ⁺⟩ = (I ⊗ Aᵀ)|Φ⁺⟩` (Exercise 11.11).

**Example 11.15** (Local Paulis walk through the Bell basis). The program applies the four products to the first qubit and tests the transpose identity on a random complex matrix (seed 15):

```text
--- Example 11.15: Local Paulis walk through the Bell basis
  (Z^0 X^0 x I)|Phi+> = Phi+
  (Z^0 X^1 x I)|Phi+> = Psi+
  (Z^1 X^0 x I)|Phi+> = Phi-
  (Z^1 X^1 x I)|Phi+> = Psi-
  random A: max |(A x I)Phi+ - (I x A^T)Phi+| = 0.0e+00
```

The operation `Z^{b₀}X^{b₁}` produces `B_{b₀b₁}`. This table is superdense coding ([§11.3.2](#1132-superdense-coding)) before any message is sent.

#### Exercises

**Exercise 11.11.** Prove `(A ⊗ I)|Φ⁺⟩ = (I ⊗ Aᵀ)|Φ⁺⟩`.

<details><summary>Answer</summary>

`|Φ⁺⟩ = Σ_i |ii⟩/√2`. Then `(A ⊗ I)|Φ⁺⟩ = Σ_{ij} A_{ji}|j⟩|i⟩/√2`. Exchange the names of the summation indices: `= Σ_{ij} A_{ij}|i⟩|j⟩/√2 = Σ_i |i⟩ ⊗ (Σ_j (Aᵀ)_{ji}|j⟩)/√2 = (I ⊗ Aᵀ)|Φ⁺⟩`. In matrix language: the coefficient matrix of `(A ⊗ B)|ψ⟩` is `A c Bᵀ`, and with `c = I/√2` both sides give `A/√2`.

</details>

**Exercise 11.12.** Show that CNOT followed by `H ⊗ I` maps `|B_{m₀m₁}⟩` to `|m₀m₁⟩`, so that a Bell measurement can be done with these two gates and a standard measurement.

<details><summary>Answer</summary>

`|B_{m₀m₁}⟩ = CNOT (H ⊗ I)|m₀m₁⟩`. Both CNOT and `H ⊗ I` are their own inverses, so `(H ⊗ I) CNOT |B_{m₀m₁}⟩ = (H ⊗ I)(H ⊗ I)|m₀m₁⟩ = |m₀m₁⟩`: first undo CNOT, then undo `H`. The program checks all four. For a general state `|χ⟩` the outcome `m₀m₁` has probability `|⟨B_{m₀m₁}|χ⟩|²`.

</details>

**Exercise 11.13.** CNOT applied to `|ψ⟩|0⟩` entangles. How much? Find the entanglement entropy of `CNOT|ψ⟩|0⟩` for `|ψ⟩ = cos(θ/2)|0⟩ + e^{iφ}sin(θ/2)|1⟩`, and evaluate it for `θ = π/3`.

<details><summary>Answer</summary>

`CNOT|ψ⟩|0⟩ = c|00⟩ + e^{iφ}s|11⟩` is already in Schmidt form, with Schmidt coefficients `c` and `s`. The entropy is the binary entropy `H₂(c²) = −c² log₂ c² − s² log₂ s²`. For `θ = π/3`, `c² = 3/4`, and `H₂(3/4) = 0.811278` bit, which `aqm.entanglement_entropy` reproduces. The entropy is 1 bit on the equator and 0 at the poles: the failed cloner of Example 11.11 is a successful *entangler* exactly where it fails as a copier.

</details>

## 11.3 Teleportation and Superdense Coding

Teleportation spends one ebit and two classical bits to move one qubit. Superdense coding spends one ebit and one qubit to move two bits. Together they fix the exchange rates between qubits, bits and ebits.

### 11.3.1 Teleportation

Alice holds an unknown `|ψ⟩` and wants Bob to have it. She cannot learn it from one copy, and she cannot copy it. Bennett et al. (1993) showed that a shared Bell pair and two classical bits suffice.

#### The Bell-Basis Expansion

Label Alice's qubit 0, and the pair qubits 1 (Alice) and 2 (Bob), in `|Φ⁺⟩₁₂`. The whole protocol is one identity, obtained by rewriting qubits 0 and 1 in the Bell basis:

    |ψ⟩₀|Φ⁺⟩₁₂ = ½ Σ_{m₀,m₁} |B_{m₀m₁}⟩₀₁ ⊗ X^{m₁}Z^{m₀}|ψ⟩₂.

To derive it, write `|ψ⟩ = a|0⟩ + b|1⟩`, expand the left side as `(a|000⟩ + a|011⟩ + b|100⟩ + b|111⟩)/√2`, and substitute `|00⟩ = (Φ⁺ + Φ⁻)/√2`, `|11⟩ = (Φ⁺ − Φ⁻)/√2`, `|01⟩ = (Ψ⁺ + Ψ⁻)/√2`, `|10⟩ = (Ψ⁺ − Ψ⁻)/√2` for qubits 0 and 1. The coefficient of `Φ⁺` is `(a|0⟩ + b|1⟩)/2 = |ψ⟩/2`, of `Φ⁻` it is `Z|ψ⟩/2`, of `Ψ⁺` it is `X|ψ⟩/2`, and of `Ψ⁻` it is `(a|1⟩ − b|0⟩)/2 = XZ|ψ⟩/2`.

Nothing has happened yet; the state is merely written in another basis. But Bob's qubit *already* holds `|ψ⟩` up to a Pauli fixed by the Bell state of Alice's two qubits. Alice only has to find out which, and tell him.

**Example 11.16** (The Bell-basis expansion of |psi>|Phi+>). For `|ψ⟩ = 0.6|0⟩ + 0.8i|1⟩` the program projects qubits 0 and 1 onto each Bell state:

```text
--- Example 11.16: The Bell-basis expansion of |psi>|Phi+>
  psi = 0.6|0> + 0.8i|1>
  <Phi+| on qubits 0,1 leaves Bob (+0.3000+0.0000i, +0.0000+0.4000i) = (1/2) X^0 Z^0 psi
  <Psi+| on qubits 0,1 leaves Bob (+0.0000+0.4000i, +0.3000+0.0000i) = (1/2) X^1 Z^0 psi
  <Phi-| on qubits 0,1 leaves Bob (+0.3000+0.0000i, +0.0000-0.4000i) = (1/2) X^0 Z^1 psi
  <Psi-| on qubits 0,1 leaves Bob (+0.0000-0.4000i, +0.3000+0.0000i) = (1/2) X^1 Z^1 psi
```

Each term is half of a Pauli-rotated `|ψ⟩`: swapped amplitudes for `X`, a flipped sign for `Z`.

#### The Protocol Step by Step

The recipe: (1) Alice performs a Bell measurement on qubits 0 and 1 (CNOT, `H`, measure), obtaining `m₀m₁`; (2) she sends the two bits to Bob; (3) Bob applies `X^{m₁}` and then `Z^{m₀}`, undoing `X^{m₁}Z^{m₀}`. The course's `aqm.teleport(psi)` returns all four branches:

```python
state = np.kron(np.asarray(psi, dtype=complex), bell)
state = apply_gate(state, GATE_CNOT, [0, 1], 3)
state = apply_gate(state, GATE_H, [0], 3)
for m0 in (0, 1):
    for m1 in (0, 1):
        bob = state.reshape(2, 2, 2)[m0, m1, :]
        prob = float(np.vdot(bob, bob).real)
        ...                        # normalize, then X^{m1}, then Z^{m0}
```

`[m0, m1, :]` is Bob's unnormalized state when Alice has found `m₀m₁`, and its squared norm is that outcome's probability.

**Example 11.17** (Teleportation branch by branch). For the same `|ψ⟩`:

```text
--- Example 11.17: Teleportation branch by branch
  m0 m1   prob    Bob's corrected state     fidelity
   0  0   0.2500  (+0.6000+0.0000i, +0.0000+0.8000i)   1.000000
   0  1   0.2500  (+0.6000+0.0000i, +0.0000+0.8000i)   1.000000
   1  0   0.2500  (+0.6000+0.0000i, +0.0000+0.8000i)   1.000000
   1  1   0.2500  (+0.6000+0.0000i, +0.0000+0.8000i)   1.000000
```

Every branch ends with Bob holding `|ψ⟩`. Each outcome has probability ¼ whatever `|ψ⟩` is, so the bits reveal nothing about the state. Alice is left with a Bell state unrelated to `|ψ⟩`: the original is gone, as no-cloning demands. And nothing outruns light: before the bits arrive, Bob's qubit is the average of the four branches, `I/2` for every `|ψ⟩` (Exercise 11.14). Teleportation is not a fax, which reads the original and keeps it, but closer to a one-time pad: the ebit is shared in advance, the Bell measurement locks the state with it, and the two bits are the key without which Bob's half is noise.

**Example 11.18** (Teleportation of 1000 random qubit states). The worked example of the course's theory companion teleports 1000 states with complex Gaussian amplitudes (seed 11), spread uniformly over the Bloch sphere:

```text
--- Example 11.18: Teleportation of 1000 random qubit states
4000 outcomes: min fidelity 1.000000000000, outcome probabilities in [0.250000000000, 0.250000000000]
```

All 4000 branches give fidelity 1 and probability ¼ to twelve digits.

#### When the Pair Is Noisy

A stored or transmitted pair suffers the decoherence of [Chapter 10](10-open-systems.md). A simple model is the Werner state of [§1.3.2](01-density-operators.md#132-the-schmidt-decomposition), rotated so that its pure part is `|Φ⁺⟩`: `ρ_p = p|Φ⁺⟩⟨Φ⁺| + (1 − p)I/4`. The perfect part teleports with `F = 1`, and the noise leaves Bob with `I/2`, fidelity ½, so

    F(p) = p + (1 − p)/2 = (1 + p)/2.

The benchmark is classical. Alice could measure `|ψ⟩` along `z` and report the result for Bob to re-prepare, with average fidelity `2/3` (Exercise 11.14), and no classical strategy does better (Massar and Popescu 1995). Teleportation beats every classical method exactly when `p > 1/3`, which is precisely where the Werner state becomes entangled by the partial-transpose test.

**Example 11.19** (Teleportation through a noisy pair). The program teleports with density matrices, using `aqm.werner_state` rotated from the singlet to `|Φ⁺⟩` by `XZ` on one qubit, and averages over the Bloch sphere:

```text
--- Example 11.19: Teleportation through a noisy pair
  Werner pair p|Phi+><Phi+| + (1-p) I/4: average fidelity vs (1 + p)/2
  p = 0.0000: F = 0.500000   (1 + p)/2 = 0.500000
  p = 0.3333: F = 0.666667   (1 + p)/2 = 0.666667
  p = 0.5000: F = 0.750000   (1 + p)/2 = 0.750000
  p = 0.8000: F = 0.900000   (1 + p)/2 = 0.900000
  p = 1.0000: F = 1.000000   (1 + p)/2 = 1.000000
```

At `p = 1/3` the protocol only matches measure-and-prepare. Entanglement buys every bit of fidelity above `2/3`, so decoherence has a direct operational cost: it turns ebits into classical correlation, which teleports no better than a description.

#### Exercises

**Exercise 11.14.** What is the average fidelity of teleportation if Bob ignores Alice's bits? Compare a classical strategy in which Alice measures `|ψ⟩` along `z` and Bob prepares the basis state she reports.

<details><summary>Answer</summary>

Averaged over the four outcomes, Bob's uncorrected state is `¼ Σ X^{m₁}Z^{m₀}|ψ⟩⟨ψ|Z^{m₀}X^{m₁}`. The four Paulis `I, X, Z, XZ` average every Bloch vector to zero (`X` reverses `y` and `z`, `Z` reverses `x` and `y`), so this is `I/2`, and `F = ⟨ψ|I/2|ψ⟩ = ½ = 0.500000`: a coin toss, carrying no signal. Measuring along `z` gives 0 with probability `cos²(θ/2)`, after which Bob prepares `|0⟩` with fidelity `cos²(θ/2)`, and similarly for 1. So `F = cos⁴(θ/2) + sin⁴(θ/2) = ((1 + z)/2)² + ((1 − z)/2)² = (1 + z²)/2`, which averages over the sphere to `(1 + ⅓)/2 = 2/3 = 0.666667`. This is the best any classical strategy can do (Massar and Popescu 1995). Teleportation's `F = 1` needs the ebit.

</details>

**Exercise 11.15.** Suppose the shared pair is `|Φ⁻⟩` instead of `|Φ⁺⟩`, and Alice follows the same protocol. What must Bob do?

<details><summary>Answer</summary>

`|Φ⁻⟩ = (I ⊗ Z)|Φ⁺⟩`, and an operator on Bob's qubit commutes with everything Alice does. So every branch carries an extra `Z` on Bob's side: he holds `Z X^{m₁}Z^{m₀}|ψ⟩`. He first applies `Z`, then `X^{m₁}`, then `Z^{m₀}`. The program checks this for two inputs and all four outcomes. Any Bell state works as a resource if both parties know which.

</details>

**Exercise 11.16.** Pure dephasing ([§10.3.1](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit)) acting on one qubit of `|Φ⁺⟩` multiplies its coherence `ρ_{00,11}` by `λ = e^{−t/T₂}` and produces `ρ = ½(1 + λ)|Φ⁺⟩⟨Φ⁺| + ½(1 − λ)|Φ⁻⟩⟨Φ⁻|`. Find the teleportation fidelity, and evaluate it at `t = T₂`.

<details><summary>Answer</summary>

With probability `(1 + λ)/2` the pair is `|Φ⁺⟩` and Bob ends with `|ψ⟩`. With probability `(1 − λ)/2` it is `|Φ⁻⟩`, and by Exercise 11.15 Bob ends with `Z|ψ⟩`, of fidelity `|⟨ψ|Z|ψ⟩|² = cos²θ`, whose sphere average is `⟨z²⟩ = 1/3`. So

    F = (1 + λ)/2 + (1 − λ)/6 = (2 + λ)/3.

At `t = T₂`, `λ = e^{−1}` and `F = 0.789293`. A fully dephased pair (`λ = 0`) gives `F = 2/3`, the classical limit: it is the classical mixture of `|00⟩` and `|11⟩`, worth a "measure along `z`" strategy and no more.

</details>

### 11.3.2 Superdense Coding

Teleportation trades two bits and an ebit for a qubit. Superdense coding, found a year earlier by Bennett and Wiesner (1992), runs the trade the other way.

#### Two Bits in One Qubit

Alice and Bob share `|Φ⁺⟩`. To send `b₀b₁`, Alice applies `Z^{b₀}X^{b₁}` to her half, turning the pair into `|B_{b₀b₁}⟩` (Example 11.15), and sends her qubit to Bob. He holds both qubits in one of four *orthogonal* states, and a Bell measurement reads `b₀b₁` with certainty. One qubit has carried two bits.

**Example 11.20** (Superdense coding). `aqm.superdense_probabilities()` runs all four encodings and Bob's decoding and returns `P[message, outcome]`:

```text
--- Example 11.20: Superdense coding
  message b0b1 -> P(outcome 00, 01, 10, 11)
  00  ->  1.000000  0.000000  0.000000  0.000000
  01  ->  0.000000  1.000000  0.000000  0.000000
  10  ->  0.000000  0.000000  1.000000  0.000000
  11  ->  0.000000  0.000000  0.000000  1.000000
```

Every message is decoded with certainty. In teleportation Bob's qubit was "`|ψ⟩` up to a Pauli" and two bits named the Pauli; here the pair is "`|Φ⁺⟩` up to a Pauli" and the Pauli *is* the message.

#### What the Travelling Qubit Carries

Holevo (1973) proved that one qubit carries at most one bit ([§1.4.3](01-density-operators.md#143-naimark-dilation-and-information)). The *Holevo quantity* of states `ρ_i` sent with probabilities `p_i`,

    χ = S(Σ_i p_i ρ_i) − Σ_i p_i S(ρ_i),

bounds the mutual information (the computational-physics book, §9.1.2) between message and measurement, and the von Neumann entropy `S` of a qubit is at most 1 bit. There is no contradiction: the two bits are carried by the *pair*, half of which reached Bob in advance.

**Example 11.21** (What the travelling qubit carries). The program computes `χ` for the four encoded pairs, for the travelling qubit alone, and for an encoding without entanglement (`Z^{b₀}X^{b₁}` applied to `|0⟩`):

```text
--- Example 11.21: What the travelling qubit carries
  travelling qubit alone: reduced state I/2 for all four messages: True
  Holevo chi of the pair (four orthogonal pure states): 2.000000 bits
  Holevo chi of the travelling qubit alone:             0.000000 bits
  Holevo chi without the ebit (encode on |0>):          1.000000 bits
```

Four orthogonal pure states give `χ = log₂ 4 = 2`. The travelling qubit alone is `I/2` whatever the message, so an eavesdropper who intercepts it learns nothing. Without the ebit, `Z` changes only a global phase and the four messages collapse to two, `χ = 1`. The exchange rates are therefore

    1 qubit + 1 ebit ≥ 2 bits     (superdense coding),
    2 bits + 1 ebit ≥ 1 qubit     (teleportation),

where `≥` means "can be used to achieve". Neither can be improved: Holevo's bound caps an unassisted qubit at one bit, and teleportation with fewer than two bits, chained with superdense coding, would deliver two bits of message for fewer than two bits sent, which shared entanglement alone cannot do.

#### Exercises

**Exercise 11.17.** Show that the four superdense-coding messages are decoded with certainty.

<details><summary>Answer</summary>

By Example 11.15, `Z^{b₀}X^{b₁}` on Alice's half maps `|Φ⁺⟩` to `|Φ⁺⟩`, `|Ψ⁺⟩`, `|Φ⁻⟩` and `|Ψ⁻⟩` for `b₀b₁ = 00, 01, 10, 11`. By Exercise 11.12, CNOT and then `H` map `|B_{b₀b₁}⟩` to `|b₀b₁⟩`. The probability matrix is therefore the 4×4 identity, as `aqm.superdense_probabilities()` confirms.

</details>

**Exercise 11.18.** Run superdense coding with the unentangled pair `|00⟩` in place of `|Φ⁺⟩`. Which messages can Bob tell apart?

<details><summary>Answer</summary>

Alice's qubit becomes `Z^{b₀}X^{b₁}|0⟩ = ±|b₁⟩`, and Bob's is `|0⟩`. CNOT gives `|b₁⟩|b₁⟩`, and `H` on the first qubit makes its value random. The decoding table, rows = messages and columns = outcomes 00, 01, 10, 11, is

    00: ½, 0, ½, 0      01: 0, ½, 0, ½      10: ½, 0, ½, 0      11: 0, ½, 0, ½.

The second outcome bit reproduces `b₁` with certainty, while `b₀` is lost: rows 00 and 10 are identical. One bit gets through, in agreement with Holevo's bound and with `χ = 1` in Example 11.21.

</details>

## 11.4 Quantum Algorithms

A quantum algorithm is a circuit whose final measurement answers a question with high probability. Three algorithms show the main ideas: interference that cancels every wrong answer at once (Deutsch–Jozsa), amplitude amplification by repeated reflection (Grover), and a Fourier transform that turns a period into a peak (the QFT of Shor's algorithm). Each has an honest limit.

### 11.4.1 Deutsch–Jozsa

The first algorithm with a provable quantum advantage solves an artificial problem, but holds the ingredients of the later ones in their simplest form.

#### Oracles and Phase Kickback

A function `f: {0,1}ⁿ → {0,1}` is given as a black box, an *oracle*, and an algorithm's cost is the number of queries. Quantum mechanics requires a unitary box, the *bit oracle* `U_f|x⟩|y⟩ = |x⟩|y ⊕ f(x)⟩`. With the target in `|−⟩ = (|0⟩ − |1⟩)/√2`, `f(x) = 1` turns it into `−|−⟩`, so

    U_f |x⟩|−⟩ = (−1)^{f(x)} |x⟩|−⟩.

The value of `f` has become a *phase* on the input register. This is *phase kickback*: `|−⟩` is an eigenvector of `X` with eigenvalue −1, and a controlled operation acting on its own eigenvector returns the eigenvalue to the control, as in Exercise 11.8. The target can then be forgotten, leaving the *phase oracle* `|x⟩ → (−1)^{f(x)}|x⟩`, which the course module implements directly.

**Example 11.22** (Deutsch's problem with a bit oracle and phase kickback). For `n = 1` there are four functions. The program builds each bit oracle as a permutation, checks the kickback phases, runs Deutsch's circuit (`H ⊗ H` on `|0⟩|1⟩`, `U_f`, `H` on qubit 0) and compares with the phase-oracle routine `aqm.deutsch_jozsa_zero_probability`:

```text
--- Example 11.22: Deutsch's problem with a bit oracle and phase kickback
  f           U_f|x>|-> phases   P(qubit 0 = 0)   phase-oracle P(0)
  f = 0       (+1, +1)           1.000000         1.000000
  f = 1       (-1, -1)           1.000000         1.000000
  f = x       (+1, -1)           0.000000         0.000000
  f = not x   (-1, +1)           0.000000         0.000000
```

One query decides "constant or balanced", that is `f(0) ⊕ f(1)`, which classically needs both values. The algorithm never learns `f(0)` or `f(1)` themselves, only the global property: that is the general pattern.

#### One Query Decides

Deutsch and Jozsa (1992) generalized this to `n` bits, with the promise that `f` is either constant or *balanced* (0 on exactly half of the inputs). The algorithm is `H^{⊗n}`, the phase oracle, `H^{⊗n}`, measure. From Exercise 11.3, the amplitude of `|0…0⟩` at the end is

    ⟨0…0| H^{⊗n} (−1)^{f} H^{⊗n} |0…0⟩ = 2⁻ⁿ Σ_x (−1)^{f(x)}.

For constant `f` every term has the same sign and the amplitude is `±1`, so the measurement returns `0…0` with certainty. For balanced `f` the `+1`s and `−1`s cancel exactly, the amplitude is zero, and `0…0` never appears. All `2ⁿ` paths interfere in a single run, constructively in one case and destructively in the other.

A deterministic classical algorithm can be fooled for a long time: after `2^{n−1}` equal answers `f` could still be balanced, so it needs `2^{n−1} + 1` queries in the worst case.

**Example 11.23** (Deutsch-Jozsa for n = 3). An exercise of the course's theory companion: one constant and three balanced functions on three bits:

```text
--- Example 11.23: Deutsch-Jozsa for n = 3
  constant f = 1       P(000) = 1.000000
  balanced 01010101    P(000) = 0.000000
  balanced 00111100    P(000) = 0.000000
  balanced 10010110    P(000) = 0.000000
  deterministic classical worst case: 2^(n-1) + 1 = 5 queries
```

One query against five. For `n = 50` the comparison is one query against `2⁴⁹ + 1 ≈ 5.6 × 10¹⁴`.

#### Bias, Promise and the Classical Comparison

Two qualifications put the separation in proportion. Without the promise, the circuit measures the *bias*: for `f` with `w` ones among `N = 2ⁿ` inputs, `P(0…0) = (1 − 2w/N)²`. And the classical worst case is pessimistic: `k` random queries are fooled by a balanced `f` with probability `2C(N/2, k)/C(N, k) ≈ 2^{1−k}`, so a randomized algorithm is nearly certain after a few.

**Example 11.24** (One query reads the bias). The program runs the circuit on random functions of weight `w` for `n = 5` (seed 3), and counts how often `k` distinct random queries of a balanced 3-bit function agree:

```text
--- Example 11.24: One query reads the bias
  n = 5, random f of Hamming weight w:  P(00000)   (1 - 2w/N)^2
  w =  0                               1.000000   1.000000
  w =  4                               0.562500   0.562500
  w =  8                               0.250000   0.250000
  w = 16                               0.000000   0.000000
  w = 24                               0.250000   0.250000
  w = 32                               1.000000   1.000000
  n = 3, balanced f, k distinct random queries: P(all answers equal)
  k = 1:     1 = 1.000000
  k = 2:   3/7 = 0.428571
  k = 3:   1/7 = 0.142857
  k = 4:  1/35 = 0.028571
  k = 5:     0 = 0.000000
```

The quantum probability depends only on `w`. Classically, three random queries already expose a balanced function six times in seven. Deutsch–Jozsa is a proof of principle that interference evaluates a global property in one step. Simon's algorithm applies the same structure to a problem where randomized classical algorithms provably need exponentially many queries, and Shor's algorithm builds on Simon's.

#### Exercises

**Exercise 11.19.** Run Deutsch–Jozsa for `n = 3` on a constant `f` and on three balanced `f`. How many classical queries does a deterministic algorithm need in the worst case?

<details><summary>Answer</summary>

Example 11.23 gives `P(000) = 1.000000` for the constant `f` and `0.000000` for each balanced one, as the amplitude `2⁻ⁿ Σ_x (−1)^{f(x)}` predicts. Classically, `2^{n−1} = 4` equal answers are still consistent with a balanced `f` (the program finds one among all 256 functions on 3 bits), so the worst case is `4 + 1 = 5` queries. The fifth decides: if it agrees with the first four, `f` cannot be balanced.

</details>

**Exercise 11.20.** (Bernstein–Vazirani.) Let `f(x) = a·x mod 2` for an unknown string `a`. Show that the Deutsch–Jozsa circuit outputs `|a⟩` with certainty, and check it for `a = 101`.

<details><summary>Answer</summary>

After the first `H^{⊗n}` and the phase oracle the state is `2^{−n/2} Σ_x (−1)^{a·x}|x⟩`. By Exercise 11.3 this is exactly `H^{⊗n}|a⟩`. The second `H^{⊗n}` undoes it (`H² = I`), leaving `|a⟩`. The program finds `P(101) = 1.000000`. A classical algorithm needs `n` queries (one for each bit of `a`, querying `x = 100…`, `010…`, …), the quantum one needs one.

</details>

### 11.4.2 Grover Search

Grover (1997) found a quadratic speed-up for unstructured search: find a marked item among `N`.

#### Two Reflections Make a Rotation

Let `M` of `N` items be marked, and start in the uniform superposition `|s⟩ = N^{−1/2}Σ_x|x⟩`. Split it as

    |s⟩ = sin θ |w⟩ + cos θ |r⟩,   sin θ = √(M/N),

with `|w⟩` and `|r⟩` the normalized uniform superpositions of marked and unmarked items. The oracle, which flips the sign of marked items, is a reflection about `|r⟩`. The *diffusion* `D = 2|s⟩⟨s| − I` is a reflection about `|s⟩`. Two mirrors at angle `θ` compose to a rotation by `2θ`, so each iteration `G = DO` turns the state by `2θ` towards `|w⟩`, and after `k` iterations

    p_k = sin²((2k + 1)θ).

In components, `D` sends `ψ_x → 2ψ̄ − ψ_x`: each amplitude is *inverted about the mean*. Think of a vote with amplitudes as tallies. The oracle makes the marked tally negative, pulling the mean down a little; inversion about the mean leaves the others just below it and throws the marked one, far below, equally far above. The module's loop is exactly this:

```python
for _ in range(iterations):
    psi = sign * psi                  # oracle: -1 on the marked items
    psi = 2 * psi.mean() - psi        # diffusion: inversion about the mean
```

**Example 11.25** (Grover with N = 4: one iteration suffices). For `N = 4`, `sin θ = ½`, `θ = π/6`, and `p₁ = sin²(3π/6) = 1`. Marked item 3, step by step:

```text
--- Example 11.25: Grover with N = 4: one iteration suffices
  start            [0.500 0.500 0.500 0.500]
  after oracle     [ 0.500  0.500  0.500 -0.500]  mean 0.250
  after diffusion  [0.000 0.000 0.000 1.000]
  grover_success(2, 3, 1) = 1.000000;  sin^2(3 pi/6) = 1.000000
```

Inversion about the mean `¼` sends `½ → 0` and `−½ → 1`: certainty after one query.

#### The Success Probability sin²((2k + 1)θ)

The best `k` brings `(2k + 1)θ` closest to `π/2`: the integer nearest `π/(4θ) − ½`, which is

    k_opt = ⌊π/(4θ)⌋ ≈ (π/4)√(N/M)

(Exercise 11.22). The final error is at most `sin²θ = M/N`, since the state lands within `θ` of the target. One marked item takes about `(π/4)√N` oracle calls, against `(N + 1)/2` on average for a classical search in random order. Bennett, Bernstein, Brassard and Vazirani (1997) proved that no quantum algorithm can do better than `Ω(√N)` with an oracle alone, so Grover's algorithm is optimal.

**Example 11.26** (Grover search, N = 1024, one marked item). The worked example of the course's theory companion: `aqm.grover_success` simulates the 1024-component state vector for marked item 377 and compares with the formula:

```text
--- Example 11.26: Grover search, N = 1024, one marked item
theta = asin(1/32) = 0.0312551; k_opt = floor(pi/(4 theta)) = 25; floor(pi sqrt(N)/4) = 25
  k =  1: p = 0.008766   sin^2((2k+1) theta) = 0.008766
  k =  6: p = 0.156205   sin^2((2k+1) theta) = 0.156205
  k = 12: p = 0.495979   sin^2((2k+1) theta) = 0.495979
  k = 25: p = 0.999461   sin^2((2k+1) theta) = 0.999461
  k = 37: p = 0.512062   sin^2((2k+1) theta) = 0.512062
  k = 50: p = 0.000230   sin^2((2k+1) theta) = 0.000230
```

The simulation matches `sin²((2k + 1)θ)` to `10⁻¹²` at every `k`. At the optimum, 25 iterations give `p = 0.999461`, against `(1024 + 1)/2 = 512.5` classical queries on average, 20.5 times more. The program confirms that `k = 25` maximizes `p` over `k = 0 … 50`.

#### Overshooting: More Search Makes It Worse

Here intuition fails. More classical queries never lower the chance of having found the item, but Grover's success probability is *periodic* in `k`, with period `π/(2θ)`, because the state keeps rotating past the target. At `k ≈ 2k_opt` it points along `−|r⟩` and `p` is back near zero. A Grover search must know when to stop, and so must know `M`.

**Example 11.27** (Overshooting, and the wrong number of marked items). The program continues the `N = 1024` search past the optimum, and repeats it with four marked items:

```text
--- Example 11.27: Overshooting, and the wrong number of marked items
  period of p in k: pi/(2 theta) = 50.2573 iterations
  M = 1, k =  50: p = 0.000230
  M = 1, k =  75: p = 0.999949
  M = 1, k = 100: p = 0.000001
  M = 4, k =  12: p = 0.999947
  M = 4, k =  25: p = 0.002301
```

At `k = 50`, twice the optimum, `p` has fallen to `2.3 × 10⁻⁴`; at `k = 75` it is back at 0.999949. With four marked items `θ` nearly doubles (to `arcsin(1/16)`), the optimum moves to `k = 12`, and the one-item schedule of 25 iterations leaves `p = 0.0023`. When `M` is unknown, one tries a growing random sequence of iteration counts, or estimates `M` first by *quantum counting*, phase estimation applied to `G`, whose eigenvalues are `e^{±2iθ}`. The notebook plots both curves.

#### Exercises

**Exercise 11.21.** Show that Grover finds one item in `N = 4` with certainty after one iteration. For `N = 1024` with `M = 4` marked items, find `k_opt` and `p`.

<details><summary>Answer</summary>

For `N = 4`, `θ = arcsin(½) = π/6` and `(2·1 + 1)θ = π/2`, so `p = 1.000000` (Example 11.25). For `M = 4`, `sin θ = √(4/1024) = 1/16`, so `θ = 0.0625408` and `k_opt = ⌊π/(4 × 0.0625408)⌋ = ⌊12.56⌋ = 12`, with `p = sin²(25θ) = 0.999947`. With `M` marked items the iteration count falls as `√(N/M)`: four times as many targets, half as many iterations.

</details>

**Exercise 11.22.** Show that `⌊π/(4θ)⌋` is exactly the `k` that maximizes `sin²((2k + 1)θ)` over the first rise, and find `k_opt` for `N = 1024`, `M = 3`. Compare with `(π/4)√(N/M)`.

<details><summary>Answer</summary>

`sin²((2k + 1)θ)` is largest when `(2k + 1)θ` is closest to `π/2`, that is, when `k` is closest to `x − ½` with `x = π/(4θ)`. Rounding `x − ½` to the nearest integer gives `⌊x⌋` (for non-half-integer `x`), so `k_opt = ⌊π/(4θ)⌋`. The program checks that this equals the brute-force maximizer for six pairs `(N, M)`. For `M = 3`, `θ = arcsin(√(3/1024))` and `k_opt = 14`, while `(π/4)√(N/M) = 14.51`. The approximation `θ ≈ sin θ` is excellent for small `M/N`, but the floor matters.

</details>

### 11.4.3 The Quantum Fourier Transform

The quantum Fourier transform (QFT), the discrete Fourier transform acting on amplitudes, is the engine of Shor's algorithm and of phase estimation. It shows both the power of quantum parallelism and its limit: amplitudes cannot be read out.

#### The Product Form

On `n` qubits, with `N = 2ⁿ`, the QFT is the unitary

    F|x⟩ = N^{−1/2} Σ_y e^{2πi xy/N}|y⟩,   F_{yx} = e^{2πi xy/N}/√N.

With `e^{+2πi}` in the exponent it equals `√N` times NumPy's *inverse* FFT, a sign convention to keep in mind. The key to an efficient circuit is that `F|x⟩` is a *product state*. Write `y = Σ_l y_l 2^{n−l}` with `y_l` the bit of qubit `l − 1`. Then `e^{2πixy/N} = Π_l e^{2πi x y_l/2^l}`, and the sum over `y` factorizes:

    F|x⟩ = ⊗_{l=1}^{n} (|0⟩ + e^{2πi x/2^l}|1⟩)/√2.

Factor `l` (qubit `l − 1`) carries the phase `x/2^l mod 1`, which depends only on the last `l` bits of `x`: `0.x_{n−1}` in binary for `l = 1`, `0.x_{n−2}x_{n−1}` for `l = 2`, and so on. Each factor is an equator state of the Bloch sphere, rotated by an angle set by a few bits of `x`.

**Example 11.28** (The product form of the QFT). For `n = 3` and `x = 5 = 101₂`, the factors carry the phases `5/2 mod 1 = 0.5`, `5/4 mod 1 = 0.25` and `5/8 = 0.625` turns:

```text
--- Example 11.28: The product form of the QFT
  factor l = 1 (qubit 0): (|0> + e^(2 pi i 0.500)|1>)/sqrt 2
  factor l = 2 (qubit 1): (|0> + e^(2 pi i 0.250)|1>)/sqrt 2
  factor l = 3 (qubit 2): (|0> + e^(2 pi i 0.625)|1>)/sqrt 2
  max |F|5> - product| = 6.3e-16
```

The column of `aqm.qft_matrix(3)` for `x = 5` agrees with the product to rounding. The phases `0.1`, `0.01` and `0.101` in binary are the last one, two and three bits of `x = 101` read after a binary point.

#### The Circuit

The product form tells how to build `F`. The factor `l = n` needs every bit, `0.x₀x₁…x_{n−1}`. `H` on qubit 0 gives `(|0⟩ + e^{2πi 0.x₀}|1⟩)/√2`, since `(−1)^{x₀} = e^{2πi x₀/2}`, and a phase `2π/2^{k+1}` controlled by each later qubit `k` adds the remaining bits. Qubit 0 now holds factor `n`. Nothing later needs `x₀`, so the same is done on qubit 1 with the bits after it (factor `n − 1`), and so on, with phases `2π/2^{k−j+1}` from qubit `k` onto qubit `j`. The factors come out in reversed order, which `⌊n/2⌋` swaps repair. The course's `aqm.qft_circuit`:

```python
for j in range(n_qubits):
    gates.append((GATE_H, [j]))
    for k in range(j + 1, n_qubits):
        gates.append((controlled_phase(2 * np.pi / 2 ** (k - j + 1)), [k, j]))
for j in range(n_qubits // 2):
    gates.append((GATE_SWAP, [j, n_qubits - 1 - j]))
```

That is `n` Hadamards, `n(n − 1)/2` controlled phases and `⌊n/2⌋` swaps, `O(n²)` gates in all. The classical FFT needs `O(n2ⁿ)` operations for the same transform on a `2ⁿ`-component vector, so the quantum circuit is exponentially shorter.

**Example 11.29** (The QFT circuit against the DFT matrix). The worked example of the course's theory companion: `aqm.circuit_unitary` multiplies out the gate list column by column, and the program compares the result with `√N·ifft` of the identity for `n = 1 … 6`:

```text
--- Example 11.29: The QFT circuit against the DFT matrix
  n = 1:  1 gates (1 H,  0 controlled phases, 0 swaps); |circuit - DFT| < 1e-12: True
  n = 2:  4 gates (2 H,  1 controlled phases, 1 swaps); |circuit - DFT| < 1e-12: True
  n = 3:  7 gates (3 H,  3 controlled phases, 1 swaps); |circuit - DFT| < 1e-12: True
  n = 4: 12 gates (4 H,  6 controlled phases, 2 swaps); |circuit - DFT| < 1e-12: True
  n = 5: 17 gates (5 H, 10 controlled phases, 2 swaps); |circuit - DFT| < 1e-12: True
  n = 6: 24 gates (6 H, 15 controlled phases, 3 swaps); |circuit - DFT| < 1e-12: True
```

The circuit equals the DFT matrix to `10⁻¹²` for every `n`, with `n(n + 1)/2 + ⌊n/2⌋` gates. The smallest phases, down to `2π/2ⁿ`, can be dropped for large `n` with negligible error, leaving `O(n log n)` gates.

#### Periods, Not Amplitudes

The catch: after the QFT the `2ⁿ` Fourier amplitudes sit in the register, but a measurement returns one `y` with probability `|F_y|²`. The amplitudes cannot be read out, and estimating them would cost as many runs as the advantage saved. The QFT is no fast FFT. It is useful when the *distribution* of `y` answers the question, above all for periodic states: amplitudes supported on `x₀, x₀ + r, x₀ + 2r, …` transform into peaks near multiples of `N/r`, and a few samples reveal `r`. In Shor's algorithm the periodic state comes from `x → aˣ mod L`, and its period yields the factors of `L`. Think of a diffraction grating: light through slits of spacing `r` emerges only in orders set by `1/r`, and each measurement is one photon landing in one bright order.

**Example 11.30** (The QFT finds a period). Exercise 8 of the course's theory companion applies the 4-qubit QFT to `½(|0⟩ + |4⟩ + |8⟩ + |12⟩)`, period `r = 4`; the notebook adds `r = 3`, which does not divide 16:

```text
--- Example 11.30: The QFT finds a period
  r = 4: peaks at y = [0, 4, 8, 12], each p = 0.250000
  r = 3 (does not divide 16): P(0) = 0.3750, P(5) = 0.2336, P(6) = 0.0356, P(10) = 0.0356, P(11) = 0.2336
  probability within 1 of 16k/3 (k = 0, 1, 2): 0.9133
  continued-fraction convergents of 5/16: 0, 1/3, 5/16  -> r = 3
```

For `r = 4` the amplitudes `Σ_k e^{2πi·4k·y/16}/8` vanish unless `y` is a multiple of `N/r = 4`, and the four peaks each have probability `1/r = 0.250000`. Sampling `y` and taking `gcd`s reveals `r`, the heart of Shor's algorithm. For `r = 3` the peaks near `16k/3 = 0, 5.33, 10.67` are smeared, but 91% of the probability lies within one step of them. A sample `y = 5` gives `5/16`, whose continued-fraction convergents include `1/3`, hence `r = 3`: the classical post-processing of Shor's algorithm.

#### Exercises

**Exercise 11.23.** How many gates does the QFT circuit need for `n = 10` and for `n = 20`? Compare with `n2ⁿ`. How is the inverse QFT built?

<details><summary>Answer</summary>

`n(n + 1)/2 + ⌊n/2⌋` gives `55 + 5 = 60` gates for `n = 10` (and `aqm.qft_circuit(10)` has 60 entries) and `210 + 10 = 220` for `n = 20`. The FFT needs of order `n2ⁿ = 10240` and `20971520` operations. The inverse `F†` runs the gate list backwards with each gate replaced by its adjoint (each phase `φ → −φ`; `H` and swaps unchanged). The program checks that this gives `F†`, NumPy's forward `fft` divided by `√N`, which phase estimation and Shor's algorithm use.

</details>

**Exercise 11.24.** Apply the 4-qubit QFT to the period-8 state `(|0⟩ + |8⟩)/√2`. Where are the peaks and how tall are they?

<details><summary>Answer</summary>

The amplitude of `y` is `(1 + e^{2πi·8y/16})/(√2·4) = (1 + (−1)^y)/(4√2)`. It vanishes for odd `y` and equals `1/(2√2)` for even `y`, so there are `r = 8` peaks at `y = 0, 2, …, 14`, each of probability `1/8 = 0.125000`. The peaks are at multiples of `N/r = 2`, as for `r = 4` in Example 11.30: a longer period gives more, closer, lower peaks, like a grating with wider slit spacing.

</details>

## Further reading

- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press, 2000.
- W. K. Wootters and W. H. Zurek, *A single quantum cannot be cloned*, Nature, 1982.
- C. H. Bennett, G. Brassard, C. Crépeau, R. Jozsa, A. Peres and W. K. Wootters, *Teleporting an unknown quantum state via dual classical and Einstein–Podolsky–Rosen channels*, Physical Review Letters, 1993.
- C. H. Bennett and S. J. Wiesner, *Communication via one- and two-particle operators on Einstein–Podolsky–Rosen states*, Physical Review Letters, 1992.
- D. Deutsch and R. Jozsa, *Rapid solution of problems by quantum computation*, Proceedings of the Royal Society of London A, 1992.
- L. K. Grover, *Quantum mechanics helps in searching for a needle in a haystack*, Physical Review Letters, 1997.
- A. Barenco et al., *Elementary gates for quantum computation*, Physical Review A, 1995.
- C. M. Dawson and M. A. Nielsen, *The Solovay–Kitaev algorithm*, Quantum Information and Computation, 2006.
- A. S. Holevo, *Bounds for the quantity of information transmitted by a quantum communication channel*, Problems of Information Transmission, 1973.
- P. W. Shor, *Polynomial-time algorithms for prime factorization and discrete logarithms on a quantum computer*, SIAM Journal on Computing, 1997.
