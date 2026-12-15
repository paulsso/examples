# Advanced Quantum Mechanics: Concepts and Exercises — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`aqm.py`](aqm.py) computes. This
companion explains **why**: the concepts behind each chapter, derived
compactly, and a larger set of exercises than usual, each with a full worked
solution whose numbers are checked by the program. Each chapter keeps the
course's numbering and has four parts: *Theory*, *Worked example(s)*,
*Exercises* (with answers) and *Test sketch*.

The reader: a third-year undergraduate or first-year graduate student who
has completed a first course (the quantum-mechanics course in this
repository): wave mechanics, Dirac notation, spin, angular momentum,
hydrogen and basic perturbation theory. Comfortable with linear algebra and
complex analysis.

Every number below is printed and checked by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import:

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

```text
=============================================
 theory scorecard: 386 / 386 checks passed
=============================================
```

The test sketch at the end of each chapter runs as written after
`import numpy as np` and `import aqm`, from this directory.

Platform for every number: x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17,
with CODATA 2022 constants from `scipy.constants`. The computations are
deterministic (seeded where random); results are printed to at most about
eight significant digits so they do not depend on the linear-algebra
library.

Every chapter is a concept plus a set of exercises worked in full: the
module computes the objects (operators, propagators, phases, cross sections)
and the theory program checks each exercise answer, so the exercises are
part of the tested text.

## Table of Contents

1. [Density Operators and the Structure of Quantum Theory](#chapter-1--density-operators-and-the-structure-of-quantum-theory)
2. [Symmetries, Conservation Laws and Time Reversal](#chapter-2--symmetries-conservation-laws-and-time-reversal)
3. [Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart](#chapter-3--adding-angular-momenta-clebschgordan-and-wignereckart)
4. [Time-Dependent Perturbation Theory and Fermi's Golden Rule](#chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule)
5. [Adiabatic Evolution and Geometric Phases](#chapter-5--adiabatic-evolution-and-geometric-phases)
6. [Scattering Theory in Three Dimensions](#chapter-6--scattering-theory-in-three-dimensions)
7. [The WKB Approximation and Semiclassical Physics](#chapter-7--the-wkb-approximation-and-semiclassical-physics)
8. [Path Integrals in Quantum Mechanics](#chapter-8--path-integrals-in-quantum-mechanics)
9. [Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects](#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects)
10. [Open Quantum Systems and Decoherence](#chapter-10--open-quantum-systems-and-decoherence)
11. [Quantum Information: Qubits, Gates and Algorithms](#chapter-11--quantum-information-qubits-gates-and-algorithms)
12. [Relativistic Quantum Mechanics: Klein–Gordon and Dirac](#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac)
13. [Further reading](#further-reading)

---

## Chapter 1 — Density Operators and the Structure of Quantum Theory

### Theory

**States as operators.** A state vector `|ψ⟩` carries an unobservable
global phase; the projector `ρ = |ψ⟩⟨ψ|` does not. A preparation that
produces `|ψ_k⟩` with probability `p_k` predicts
`⟨A⟩ = Σ_k p_k ⟨ψ_k|A|ψ_k⟩ = Tr(ρA)`, with the **density operator**

    ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|,     ρ = ρ†,   ρ ≥ 0,   Tr ρ = 1.

Conversely, every operator with these three properties is a state. It is
pure iff `ρ² = ρ`. Two scalars measure how mixed it is. The **purity**
`Tr ρ²` runs from `1/d` (for `ρ = I/d`) to 1 (pure). The **von Neumann
entropy** `S(ρ) = −Tr ρ ln ρ = −Σ λ_i ln λ_i` is the Shannon entropy of
the eigenvalues ([computational-physics, Chapter 9](../computational-physics/THEORY.md#chapter-9--information-theory-shannon-kl-free-energy)).
It runs from 0 (pure) to `ln d`. The first course's
[Chapter 7](../quantum-mechanics/THEORY.md#chapter-7--dirac-notation-and-two-level-systems)
covers the Dirac-notation machinery used here.

**The Bloch ball.** A qubit state is `ρ = (I + r·σ)/2` with
`r = Tr(ρσ)`. Its eigenvalues are `(1 ± |r|)/2`, so `ρ ≥ 0` iff `|r| ≤ 1`.
States fill a ball whose surface holds the pure states, and
`Tr ρ² = (1 + |r|²)/2`. A mixture of two states is a point on the chord
between them. The set of states is convex, and its extreme points are the
pure states.

**Where intuition fails: a mixture is not a superposition, and ρ forgets
its ensemble.** Take the equal mixture of `|0⟩` and `|1⟩`, and the
superposition `|+⟩ = (|0⟩ + |1⟩)/√2`. Both give `σ_z = ±1` with
probability ½, but `⟨σ_x⟩` is 0 for the mixture and 1 for `|+⟩`. The
off-diagonal elements (the coherences) make the difference. Conversely,
different ensembles can give the same `ρ`. One is `|0⟩, |1⟩` with weights
`3/4, 1/4`. The other is `|a⟩, |b⟩ = (√3|0⟩ ± |1⟩)/2` with weights ½
each. Both give `ρ = diag(3/4, 1/4)`. Every prediction is `Tr(ρA)`, so no
experiment can tell which ensemble was prepared. Hughston, Jozsa and
Wootters (1993) proved when two ensembles give the same `ρ`: the vectors
`√p_i |ψ_i⟩` and `√q_j |φ_j⟩` must be related by a unitary matrix,
`√q_j |φ_j⟩ = Σ_i u_ji √p_i |ψ_i⟩`.

**Partial trace.** On `H_A ⊗ H_B`, the state of A alone is the unique
`ρ_A` with `Tr(ρ_A X) = Tr(ρ (X ⊗ I))` for every observable `X` of A:

    ρ_A = Tr_B ρ,     (ρ_A)_ij = Σ_k ρ_(ik),(jk).

For the singlet `|Ψ⁻⟩ = (|01⟩ − |10⟩)/√2` the whole is pure but
`ρ_A = I/2`. Complete knowledge of the whole comes with maximal ignorance
of each part. This is the entanglement of the first course's
[Chapter 12](../quantum-mechanics/THEORY.md#chapter-12--identical-particles-entanglement-and-bells-theorem).

**Schmidt decomposition.** Write `|ψ⟩ = Σ c_ij |i⟩|j⟩` and take the
singular-value decomposition `c = U s V†`. Then

    |ψ⟩ = Σ_k s_k |a_k⟩|b_k⟩,     s_k ≥ 0,   Σ_k s_k² = 1.

So `ρ_A` and `ρ_B` share the nonzero eigenvalues `s_k²`. They have the same
entropy, the **entanglement entropy** `S_E = −Σ s_k² ln s_k²`, and the
state is a product iff a single `s_k` is nonzero.

**Purification.** Read backwards, every `ρ = Σ_i p_i |i⟩⟨i|` is the
reduced state of the pure `|Ψ⟩ = Σ_i √p_i |i⟩|i⟩_R` on a copy R. Any two
purifications on the same ancilla differ by a unitary on the ancilla
(Hughston–Jozsa–Wootters again). Mixedness can always be read as
entanglement with something unobserved.

**Gleason's theorem.** Why `Tr(ρA)`? Gleason (1957) proved that in
dimension `d ≥ 3` there is only one kind of probability assignment
`μ(P) ∈ [0, 1]` to projectors. If `μ` adds up to 1 over every set of
orthogonal projectors summing to `I`, it is `μ(P) = Tr(ρP)` for some
density operator. The Born rule follows from this non-contextual
additivity. In `d = 2` the theorem fails. There every orthonormal basis is
a pair `{P, I − P}` that shares no member with any other basis, so
additivity constrains nothing beyond `μ(P) + μ(I − P) = 1`. This is why hidden-variable models of a
single qubit exist.

**POVMs and Naimark dilation.** The most general measurement is a
**positive-operator-valued measure** (POVM; Nielsen and Chuang 2000). It has elements `E_k ≥ 0`
with `Σ_k E_k = I`, and `p_k = Tr(ρE_k)`. The `E_k` need not be
projectors, and there can be more than `d` of them. Naimark's theorem says
every POVM is a projective measurement on a larger space. For rank-one
elements `E_k = |e_k⟩⟨e_k|`, the map

    V = Σ_k |k⟩⟨e_k|,     V†V = Σ_k E_k = I,

is an isometry into `ℂⁿ`. Measuring `{|k⟩⟨k|}` on `V|ψ⟩` gives
`|⟨k|V|ψ⟩|² = |⟨e_k|ψ⟩|² = p_k`. The **trine POVM** on a qubit has
`E_k = (2/3)|ψ_k⟩⟨ψ_k|` for three states whose Bloch vectors `n_k` are
120° apart on a great circle. From `|ψ_k⟩⟨ψ_k| = (I + n_k·σ)/2` and
`Σ n_k = 0` we get `Σ E_k = I`. It is a three-outcome measurement on a
two-dimensional space, which no projective measurement can be. Its
probabilities are `p_k = (1 + r·n_k)/3`.

### Worked example

The module builds the objects above; the program checks them against
closed forms. First the singlet and the two ensembles:

```text
singlet: Tr rho^2 = 1.000000, reduced state diag = [0.5, 0.5], off-diagonal |.| < 1e-14
  reduced purity 0.500000, S(rho_A) = 0.693147 nats = 1.000000 bit, Schmidt coefficients [0.70710678, 0.70710678]
  [PASS] reduced state of the singlet is I/2
  [PASS] S(rho_A) = ln 2: got 0.6931471806, expected 0.6931471806 (tol 1e-12)
  [PASS] Schmidt coefficients 1/sqrt 2: got 0.7071067812, expected 0.7071067812 (tol 1e-12)
ensembles {|0>:3/4, |1>:1/4} and {|a>,|b>: 1/2 each}: max |rho1 - rho2| < 1e-14
  [PASS] both ensembles give diag(3/4, 1/4)
<sigma_x>: mixture of |0>,|1> 0.000000, superposition |+> 1.000000
  [PASS] mixture gives <sigma_x> = 0, superposition 1
  [PASS] purification traces back to diag(3/4, 1/4)
```

The singlet's entanglement entropy is `ln 2 = 0.693147` nats, exactly one
bit. Its two Schmidt coefficients are equal, `1/√2`. The two ensembles give
the same matrix to rounding, as Hughston–Jozsa–Wootters requires. In their
language, the Hadamard matrix maps the vectors `√(3/4)|0⟩, √(1/4)|1⟩` to
`√½|a⟩, √½|b⟩` (Exercise 4).

Then the trine POVM and its dilation. `naimark_isometry` returns the 3 × 2
`V`. `complete_to_unitary` adds a third orthonormal column, so the dilation
is a unitary `U` on `ℂ³` acting on `(ψ, 0)`, followed by a
computational-basis measurement:

```text
trine POVM: |sum E_k - I| < 1e-14, V is 3x2, |V^dag V - I| < 1e-14, |U^dag U - I| < 1e-14
  input |0>: POVM probabilities [0.666667, 0.166667, 0.166667], projective on U(|0>,0) [0.666667, 0.166667, 0.166667]
  [PASS] trine POVM is complete
  [PASS] Naimark V is an isometry and U unitary
  [PASS] probabilities (2/3, 1/6, 1/6) both ways
```

`|0⟩` is the first trine state, `n_0 = ẑ`. So `p_k = (1 + cos θ_k)/3`,
which gives `2/3, 1/6, 1/6`, and the projective measurement in `ℂ³`
reproduces it.

### Exercises

1. A qubit has Bloch vector `r = (0.3, 0, 0.4)`. Find its purity,
   eigenvalues and von Neumann entropy.
2. For the two ensembles of the Theory section, compute `⟨a|b⟩`. Then show
   directly that `½|a⟩⟨a| + ½|b⟩⟨b| = diag(3/4, 1/4)`.
3. Find the Schmidt coefficients and the entanglement entropy of
   `|ψ⟩ = (|00⟩ + |01⟩ + |10⟩)/√3`.
4. Purify `ρ = diag(3/4, 1/4)` in two ways: as `√(3/4)|00⟩ + √(1/4)|11⟩`,
   and as `(|a⟩|0⟩ + |b⟩|1⟩)/√2`. Find the unitary on the ancilla that maps
   one to the other.
5. Find the trine-POVM probabilities for the input `|+⟩`.
6. The three trine states are sent with probability ⅓ each. Compute the
   mutual information between the state sent and the outcome, (a) for the
   trine POVM and (b) for the anti-trine POVM `E_k = (2/3)|ψ_k^⊥⟩⟨ψ_k^⊥|`.
   Compare with the Holevo bound `χ = S(ρ̄)`.
7. The Werner state is `ρ_W = p|Ψ⁻⟩⟨Ψ⁻| + (1 − p) I/4`. Find its purity
   and the smallest eigenvalue of its partial transpose. For which `p` is it
   entangled (Peres 1996)?

<details><summary>Answers</summary>

1. `|r| = 0.5`, so `Tr ρ² = (1 + 0.25)/2 = 0.625`. The eigenvalues are
   `(1 ± 0.5)/2 = 0.75, 0.25`, and
   `S = −0.75 ln 0.75 − 0.25 ln 0.25 = 0.5623351` nats.
2. `⟨a|b⟩ = (√3/2)² − (1/2)² = 1/2`. The cross terms of the two
   projectors, `±(√3/4)(|0⟩⟨1| + |1⟩⟨0|)`, enter the mixture
   `½(|a⟩⟨a| + |b⟩⟨b|)` as `±√3/8` and cancel. What remains is
   `(3/4)|0⟩⟨0| + (1/4)|1⟩⟨1|`.
3. The coefficient matrix is `c = [[1, 1], [1, 0]]/√3`. Then
   `ρ_A = c c† = [[2, 1], [1, 1]]/3`, with eigenvalues
   `λ = (3 ± √5)/6 = 0.872678, 0.127322`. These are `φ²/3` and
   `1/(3φ²)`, with `φ` the golden ratio. So `s_1 = φ/√3 = 0.9341724`,
   `s_2 = 1/(φ√3) = 0.3568221`, and
   `S_E = −Σ λ ln λ = 0.3812641` nats.
4. Expand `|a⟩` and `|b⟩` to get
   `(|a⟩|0⟩ + |b⟩|1⟩)/√2 = √(3/4)|0⟩|+⟩ + √(1/4)|1⟩|−⟩`. This is
   `(I ⊗ H)(√(3/4)|00⟩ + √(1/4)|11⟩)`, so the unitary is the Hadamard `H`
   on the ancilla. The program finds the difference to be `< 1e-14`.
5. `r = x̂` and `n_k = (sin θ_k, 0, cos θ_k)` with `θ_k = 0, 2π/3, 4π/3`.
   Then `p_k = (1 + sin θ_k)/3 = 0.333333, 0.622008, 0.044658`.
6. (a) `p(k|j) = (2/3)|⟨ψ_k|ψ_j⟩|²`, which is `2/3` for `k = j` and
   `1/6` otherwise. The outcomes are uniform, so `H(Y) = log₂ 3`, and
   `H(Y|X) = H(2/3, 1/6, 1/6)`. Then
   `I = log₂ 3 − (2/3)log₂(3/2) − (1/3)log₂ 6 = 1/3` bit exactly.
   (b) Outcome `k` never occurs for state `k`, and the other two outcomes
   are equally likely. So `H(Y|X) = 1` bit and
   `I = log₂ 3 − 1 = log₂(3/2) = 0.5849625` bit. The average state is
   `I/2`, so `χ = 1` bit. Even the better measurement extracts well under
   the Holevo bound. The anti-trine is known to be the optimal measurement
   for this ensemble.
7. The eigenvalues of `ρ_W` are `(1 + 3p)/4` once and `(1 − p)/4` three
   times. So `Tr ρ_W² = (1 + 3p²)/4`, which is `0.4375` at `p = ½`. The
   partial transpose has eigenvalues `(1 + p)/4` (three times) and
   `(1 − 3p)/4`. That is `−0.125` at `p = ½`, so `ρ_W` is entangled for
   `p > 1/3`. For two qubits, a positive partial transpose is also
   sufficient for separability. The program brackets the sign change at
   `p = 1/3 ± 10⁻⁶`.
</details>

### Test sketch

```python
rho_a = aqm.partial_trace(aqm.pure_density_matrix(aqm.two_qubit_singlet()), [2, 2], keep=[0])
assert np.allclose(rho_a, np.eye(2) / 2) and abs(aqm.von_neumann_entropy(rho_a) - np.log(2)) < 1e-12
s, _, _ = aqm.schmidt_decomposition(np.array([1, 1, 1, 0]) / 3**0.5, (2, 2))
assert abs(s[0] - (1 + 5**0.5) / 2 / 3**0.5) < 1e-14
V = aqm.naimark_isometry(aqm.trine_povm())
assert V.shape == (3, 2) and np.allclose(V.conj().T @ V, np.eye(2))
assert abs(aqm.povm_mutual_information([1/3] * 3, aqm.trine_states(), aqm.trine_povm(anti=True))
           - np.log2(1.5)) < 1e-12
assert np.min(np.linalg.eigvalsh(aqm.partial_transpose(aqm.werner_state(0.5), (2, 2)))) < 0
```

---

## Chapter 2 — Symmetries, Conservation Laws and Time Reversal

### Theory

**Wigner's theorem.** A symmetry is a map of rays that preserves every
transition probability `|⟨φ|ψ⟩|²`. Wigner (1959) proved that every such
map comes from an operator, unique up to a phase, that is either
**unitary** or **antiunitary**. An antiunitary operator is antilinear,
`A(c|ψ⟩) = c* A|ψ⟩`, and satisfies `⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩*`. A symmetry
connected continuously to the identity is a square, and the square of
either kind is unitary, so all continuous symmetries are unitary. Only
discrete ones can be antiunitary, and time reversal is.

**Generators.** By Stone's theorem a strongly continuous one-parameter
group of unitaries has the form `U(s) = exp(−isG/ħ)` with a self-adjoint
generator `G`.
Translations `T(a) = exp(−i a·p/ħ)` shift `x → x + a`, and rotations are
`R(n, θ) = exp(−iθ n·J/ħ)`. The composition law of rotations forces
`[J_i, J_j] = iħ ε_ijk J_k`, the algebra of the first course's
[Chapter 9](../quantum-mechanics/THEORY.md#chapter-9--angular-momentum-in-three-dimensions).
A rotation by 2π is `(−1)^{2j}`, the sign that spinors pick up.

**Noether's theorem in quantum mechanics.** Suppose `U(s) H U(s)† = H` for
all `s`. Then `[H, G] = 0`, which has three consequences:
- `d⟨G⟩/dt = (i/ħ)⟨[H, G]⟩ = 0` in every state;
- `H` and `G` have a common eigenbasis, so the eigenvalues of `G` are good
  quantum numbers;
- a non-abelian symmetry forces degeneracy. If `[H, J] = 0`, each level
  carries a whole `(2j + 1)`-fold multiplet.

**Parity.** `Π x Π = −x`, `Π p Π = −p`, `Π² = 1`, and `Π` leaves `J`
unchanged. If `[H, Π] = 0`, eigenstates have parity ±1. Then
`⟨α|O|β⟩ = 0` for any parity-odd `O` between states of equal parity. With
`Π Y_lm = (−1)^l Y_lm`, electric-dipole transitions need `Δl` odd
(Laporte's rule).

**Time reversal.** We want `Θ x Θ⁻¹ = x` and `Θ p Θ⁻¹ = −p`. Apply this to
`[x, p] = iħ`: the left side becomes `[x, −p] = −iħ`, so `Θ i Θ⁻¹ = −i`.
Θ cannot be unitary; it is antiunitary, `Θ = U K`, with `K` complex
conjugation in a chosen basis. For a spinless particle in the position
basis, `Θ = K` and `ψ(x) → ψ*(x)`. Angular momentum must be odd,
`Θ J Θ⁻¹ = −J`. In the `|j m⟩` basis `J_x` and `J_z` are real and `J_y`
is imaginary, so `K` flips only `J_y`. A rotation by π about `y` then
flips `J_x` and `J_z`, which gives (Wigner 1932)

    Θ = exp(−iπ J_y/ħ) K,     spin ½:  Θ = −iσ_y K.

`exp(−iπJ_y/ħ)` is a real matrix, so

    Θ² = exp(−iπJ_y/ħ) exp(−iπJ_y/ħ)* = exp(−2πi J_y/ħ) = (−1)^{2j}.

For `N` electrons, `Θ² = (−1)^N`.

**Kramers degeneracy.** An antiunitary `Θ` satisfies
`⟨Θφ|Θχ⟩ = ⟨χ|φ⟩`. Put `φ = Θψ` and `χ = ψ`:

    ⟨Θ²ψ|Θψ⟩ = ⟨ψ|Θψ⟩.

If `Θ² = −1`, the left side is `−⟨ψ|Θψ⟩`, so `⟨ψ|Θψ⟩ = 0`. If also
`[H, Θ] = 0`, then `Θψ` is an eigenstate with the same energy, orthogonal
to `ψ`. **Every level of a time-reversal-invariant system with an odd
number of electrons is at least doubly degenerate** (Kramers 1930). This
holds whatever the electric fields, crystal fields or spin–orbit coupling.
Only a magnetic field, which is T-odd, lifts it. When `Θ² = +1` there is no
such constraint, and integer-spin systems in low-symmetry crystals have
non-degenerate levels.

**Where it fails: Θ is not the matrix U.** The matrix `−iσ_y` has
eigenvalues `±i`, which suggests "time-reversal eigenstates". But for an
antilinear operator the phase of an eigenvalue means nothing:
`Θ(e^{iα}ψ) = e^{−2iα}λ(e^{iα}ψ)`. With `Θ² = −1` there are no
eigenvectors at all. If `Θψ = λψ`, then `Θ²ψ = λ*Θψ = |λ|²ψ`, which cannot
equal `−ψ`. "Θ commutes with H" means `U H* U† = H`, not `UH = HU`. The
random Hamiltonians below are built that way, as `(A + U A* U†)/2`. When
`Θ² = +1`, a basis of Θ-invariant vectors exists. In that basis every
T-invariant Hamiltonian is real symmetric. When `Θ² = −1` it is instead
quaternion-real: this is Dyson's (1962) threefold way.

### Worked example

The program draws 200 random Θ-invariant Hamiltonians (seed 2) for each of
six systems: three with `Θ² = −1`, three with `Θ² = +1`. For the
half-integer systems it reports the largest splitting within the pairs
`(E₁, E₂), (E₃, E₄), …`. For the integer ones it reports the smallest level
spacing seen in any sample:

```text
spin 1/2: U = -i sigma_y = [[0.0, -1.0], [1.0, 0.0]], Theta^2 = U U* = [-1.0, -1.0]
  [PASS] Theta = -i sigma_y K for spin 1/2
random Theta-invariant Hamiltonians, 200 each (seed 2):
  spin 1/2 x 3 orbitals  dim 6, Theta^2 = -1: largest pair splitting < 1e-12 -> 3 Kramers doublets
  [PASS] spin 1/2 x 3 orbitals: Theta^2 = -1 and every level doubly degenerate
  spin 3/2               dim 4, Theta^2 = -1: largest pair splitting < 1e-12 -> 2 Kramers doublets
  [PASS] spin 3/2: Theta^2 = -1 and every level doubly degenerate
  three spins 1/2        dim 8, Theta^2 = -1: largest pair splitting < 1e-12 -> 4 Kramers doublets
  [PASS] three spins 1/2: Theta^2 = -1 and every level doubly degenerate
  spin 1 x 2 orbitals    dim 6, Theta^2 = +1: smallest level spacing 0.0579 -> no degeneracy
  [PASS] spin 1 x 2 orbitals: Theta^2 = +1 and spectra nondegenerate
  two spins 1/2          dim 4, Theta^2 = +1: smallest level spacing 0.0452 -> no degeneracy
  [PASS] two spins 1/2: Theta^2 = +1 and spectra nondegenerate
  spin 1                 dim 3, Theta^2 = +1: smallest level spacing 0.0591 -> no degeneracy
  [PASS] spin 1: Theta^2 = +1 and spectra nondegenerate
```

The matrices have O(1) entries, so a pair splitting below `10⁻¹²` is exact
degeneracy at rounding level. The integer-spin spectra are never
degenerate: in 600 samples the closest two levels come is 0.045. Note
"three spins ½" against "two spins ½": what matters is the parity of the
number of half-integer spins, not the dimension.

The "where it fails" check takes the eigenvectors of the matrix `−iσ_y`
and compares them with 1000 random spinors:

```text
matrix -i sigma_y has eigenvalues [-1.0, 1.0] (times i), yet max |<v|Theta v>|/<v|v> over 1000 random v: < 1e-15
  [PASS] eigenvalues of the matrix U are +-i
  [PASS] Theta v is orthogonal to v for every spin-1/2 v (no eigenvectors)
```

`Θv` is orthogonal to `v` for every spinor, including the eigenvectors of
the matrix `U`. That orthogonality is Kramers' theorem in its barest form.

### Exercises

1. Show that a rotation by 2π about any axis is `(−1)^{2j}` times the
   identity.
2. Show that `Θ² = (−1)^{2j}` for `Θ = exp(−iπJ_y/ħ)K`.
3. Show that `Θ σ Θ⁻¹ = −σ` for spin ½. What is the most general
   time-reversal-invariant Hamiltonian of a single spin ½?
4. On a grid, compute `⟨0|x|1⟩`, `⟨0|x|2⟩` and `⟨0|x²|2⟩` for the
   oscillator `V = x²/2` (`ħ = m = ω = 1`), and explain the zero.
5. Find the spectrum of the Heisenberg dimer `H = J S₁·S₂` and the symmetry
   behind its degeneracy.
6. A spin-1 ion in a low-symmetry crystal has
   `H = D S_z² + E(S_x² − S_y²)`. Show that `H` is T-invariant and find its
   levels for `D = 1`, `E = 0.2`.
7. For spin 1, find three orthonormal vectors with `Θv = v`.

<details><summary>Answers</summary>

1. About `z`, `R = exp(−2πi J_z)` is diagonal with entries `e^{−2πim}`.
   Since `j − m` is an integer, each entry is `(−1)^{2m} = (−1)^{2j}`. Any
   other axis is `W R_z W†` for some rotation `W`, and conjugation leaves a
   multiple of the identity unchanged. The program finds `−1, +1, −1, +1`
   for `j = ½, 1, 3/2, 2` about the axis `(1, 2, 3)`.
2. With `U = exp(−iπJ_y)`, `Θ² = U K U K = U U*`. `J_y` is purely
   imaginary in the `|j m⟩` basis, so `−iπJ_y` is real and `U* = U`. Then
   `Θ² = U² = exp(−2πiJ_y)`, which is `(−1)^{2j}` by Exercise 1. Checked
   for `j = ½ … 2`.
3. `Θ σ_k Θ⁻¹ = (−iσ_y) σ_k* (iσ_y) = σ_y σ_k* σ_y`. Now
   `σ_x* = σ_x`, `σ_y* = −σ_y`, `σ_z* = σ_z`, and `σ_y` anticommutes with
   `σ_x` and `σ_z`, so each case gives `−σ_k`. A general
   `H = a I + b·σ` is invariant only if `b = −b`, so `H = a I`. The program
   symmetrizes a random 2 × 2 matrix and finds a multiple of `I`. A lone
   spin ½ has nothing T-invariant to split it.
4. On the grid (1200 points, box of length 24) the results are
   `|⟨0|x|1⟩| = 0.707089`, `|⟨0|x|2⟩| < 10⁻¹⁰` and
   `|⟨0|x²|2⟩| = 0.707080`. With `x = (a + a†)/√2` the exact values are
   `1/√2`, `0` and `√2/2`. The difference is the `O(h²)` finite-difference
   error. `⟨0|x|2⟩` vanishes by symmetry, not by accident: both states are
   even and `x` is odd.
5. `S₁·S₂ = [S(S+1) − S₁² − S₂²]/2 = [S(S+1) − 3/2]/2`. The energies are
   `−3J/4` for the singlet and `+J/4` three times for the triplet. `H` is a
   function of `S²`, so `[H, S_tot] = 0`. Rotation invariance gives the
   triplet its `2S + 1 = 3` degeneracy.
6. `H` is quadratic in `S`, and `S → −S` leaves it unchanged, so it is
   T-even. In the basis `m = 1, 0, −1`,
   `S_x² − S_y² = (S_+² + S_−²)/2` couples only `|1⟩` and `|−1⟩`, with
   element 1. The levels are `0` (`|0⟩`) and `D ± E`, that is
   `0, 0.8, 1.2`. With `E = 0` the doublet `±1` is degenerate, but that is
   axial symmetry, not Kramers. A rhombic `E` splits it, as is allowed for
   `Θ² = +1`.
7. `U = exp(−iπJ_y)` maps `|1⟩ → |−1⟩`, `|0⟩ → −|0⟩` and
   `|−1⟩ → |1⟩`. Then `(|1⟩ + |−1⟩)/√2`, `i|0⟩` and `i(|1⟩ − |−1⟩)/√2`
   are invariant (the `i` is needed: `K` turns `i|0⟩` into `−i|0⟩`, and
   `U` turns that back into `+i|0⟩`). Up to
   phases these are, in the order listed, the Cartesian states
   `|y⟩, |z⟩, |x⟩` (with Condon–Shortley phases, `|x⟩ ∝ |−1⟩ − |1⟩` and
   `|y⟩ ∝ |1⟩ + |−1⟩`). That is why real
   `p_x, p_y, p_z` orbitals exist, and why spinless T-invariant Hamiltonians
   can be taken real.
</details>

### Test sketch

```python
U = aqm.time_reversal_unitary(0.5)
assert np.allclose(U, -1j * aqm.SIGMA_Y) and np.allclose(U @ U.conj(), -np.eye(2))
rng = np.random.default_rng(2)
H = aqm.random_time_reversal_invariant_hamiltonian(aqm.kron(np.eye(3), U), rng)
assert np.max(np.abs(aqm.kramers_pair_splittings(np.linalg.eigvalsh(H)))) < 1e-12
H1 = aqm.random_time_reversal_invariant_hamiltonian(aqm.time_reversal_unitary(1), rng)
assert np.min(np.diff(np.linalg.eigvalsh(H1))) > 1e-4
v = rng.normal(size=2) + 1j * rng.normal(size=2)
assert abs(np.vdot(v, aqm.apply_antiunitary(U, v))) < 1e-15
```

---

## Chapter 3 — Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart

### Theory

**Two bases.** Two angular momenta `J₁` (on `j₁`) and `J₂` (on `j₂`)
combine into `J = J₁ ⊗ I + I ⊗ J₂`. That `J` obeys the same algebra, as
the first course's
[Chapter 9](../quantum-mechanics/THEORY.md#chapter-9--angular-momentum-in-three-dimensions)
showed. The **uncoupled** basis `|j₁ m₁⟩|j₂ m₂⟩` diagonalizes `J₁z` and
`J₂z`. The **coupled** basis `|J M⟩` diagonalizes `J²` and `J_z`. `J`
runs over `|j₁ − j₂|, …, j₁ + j₂`, and the dimensions agree:
`Σ_J (2J + 1) = (2j₁ + 1)(2j₂ + 1)`. The change of basis

    |J M⟩ = Σ_{m₁ m₂} ⟨j₁ m₁; j₂ m₂|J M⟩ |j₁ m₁⟩|j₂ m₂⟩

defines the **Clebsch–Gordan coefficients**. They vanish unless
`m₁ + m₂ = M` and `(j₁, j₂, J)` obey the triangle rule. They form a real
orthogonal matrix.

**Computing them.** The top state is
`|j₁+j₂, j₁+j₂⟩ = |j₁ j₁⟩|j₂ j₂⟩`. Applying `J₋ = J₁₋ + J₂₋` generates
its multiplet. The next multiplet's top state is the vector orthogonal to
it in the `M = j₁ + j₂ − 1` subspace, and so on down. `coupled_basis` does
this numerically. For each `J` it diagonalizes `J²` restricted to the
`M = J` subspace, where the eigenvalue `J(J+1)` is non-degenerate, and
lowers the eigenvector with `J₋`. An eigenvector is fixed only up to sign,
so a **phase convention** is part of the definition. Condon and Shortley
take all coefficients real, `⟨j₁ j₁; j₂ J−j₁|J J⟩ > 0`, and lowering
operators with non-negative matrix elements. The program checks the result
against Racah's (1942) closed-form sum.

**3j symbols** make the symmetry manifest:

    ( j₁ j₂ j₃ ; m₁ m₂ m₃ ) = (−1)^{j₁−j₂−m₃} ⟨j₁ m₁; j₂ m₂|j₃ −m₃⟩ / √(2j₃ + 1).

A 3j symbol is unchanged under even permutations of its columns. Odd
permutations, and flipping all `m`, multiply it by `(−1)^{j₁+j₂+j₃}`.

**Tensor operators and Wigner–Eckart.** A rank-`k` spherical tensor has
`2k + 1` components `T_q` that transform like `|k q⟩`:

    [J_z, T_q] = q T_q,     [J_±, T_q] = √(k(k+1) − q(q±1)) T_{q±1}.

A vector operator has `V_{±1} = ∓(V_x ± iV_y)/√2` and `V₀ = V_z`. The
**Wigner–Eckart theorem** (Eckart 1930; Wigner 1959) states that all
`(2J+1)(2k+1)(2J'+1)` matrix elements are one number times a
Clebsch–Gordan coefficient:

    ⟨α′J′M′|T_q|αJM⟩ = ⟨J M; k q|J′ M′⟩ ⟨α′J′‖T‖αJ⟩ / √(2J′ + 1).

The geometry (the `M`, `M′`, `q` dependence) is universal. The physics is
in the reduced matrix element. The selection rules `M′ = M + q` and
`|J − k| ≤ J′ ≤ J + k` follow at once: an E1 operator (`k = 1`) cannot
connect `J = 0` to `J′ = 0`. For `k = 1` and `J′ = J` the theorem gives the
**projection theorem**: inside one multiplet every vector operator acts
like `J`,

    ⟨J M|V|J M′⟩ = ⟨V·J⟩ / [J(J+1)] · ⟨J M|J|J M′⟩.

**Landé g-factor.** The magnetic moment is
`μ = −μ_B(L + g_s S)/ħ`, with `g_s ≈ 2`. Inside an LS-coupled level, use
`L·J = (J² + L² − S²)/2` and `S·J = (J² + S² − L²)/2` in the projection
theorem. Then `L + 2S` acts as `g_J J`, with

    g_J = 1 + [J(J+1) + S(S+1) − L(L+1)] / [2J(J+1)].

For `²P₃/₂`, `g_J = 4/3`; for `²P₁/₂`, `g_J = 2/3`. These set the
anomalous Zeeman pattern of
[Chapter 9](#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects).

**Where it fails: conventions.** Three independent choices change signs
and factors:
- **The order of coupling.**
  `⟨j₂ m₂; j₁ m₁|J M⟩ = (−1)^{j₁+j₂−J} ⟨j₁ m₁; j₂ m₂|J M⟩`, so a ½ ⊗ 1
  table and a 1 ⊗ ½ table disagree in the sign of the `J = ½` column.
- **The phase of each multiplet.** Condon–Shortley is common but not
  universal.
- **The normalization of the reduced matrix element.** The convention here
  divides by `√(2J′+1)` of the bra and gives `⟨J‖J‖J⟩ = √(J(J+1)(2J+1))`.
  Sakurai and Napolitano (2011) divide by `√(2J+1)` of the ket, which
  differs from the convention here by `√((2J+1)/(2J′+1))` off the
  diagonal. Edmonds (1957) writes a phase `(−1)^{J′−M′}` and a 3j symbol,
  which looks different but defines the same reduced matrix element as
  here (its total phase `(−1)^{2J+2J′}` is `+1`).

Each choice is self-consistent. Mixing a coefficient table from one book
with reduced matrix elements from another gives wrong signs in
interference terms, with no warning. Only observables such as `|⟨…⟩|²` and
energies are convention-free.

### Worked example

First the coefficients. The program builds every table with
`j₁, j₂ ∈ {½, 1, 3/2, 2}` by diagonalization and compares all 2916 entries
with Racah's formula. It then checks the selected values against closed
forms and tests the order-of-coupling rule:

```text
CG matrices for j1, j2 in {1/2, 1, 3/2, 2}: max |C^T C - I| < 1e-13, max deviation from Racah's formula < 1e-13 over 2916 coefficients
  [PASS] CG matrices are orthogonal
  [PASS] diagonalized CGs equal Racah's closed form (Condon-Shortley phases)
  [PASS] <1 1; 1 -1|0 0>: got 0.5773502692, expected 0.5773502692 (tol 1e-13)
  [PASS] <1 0; 1 0|0 0>: got -0.5773502692, expected -0.5773502692 (tol 1e-13)
  [PASS] <0.5 0.5; 0.5 -0.5|1 0>: got 0.7071067812, expected 0.7071067812 (tol 1e-13)
  [PASS] <1 0; 0.5 0.5|1.5 0.5>: got 0.8164965809, expected 0.8164965809 (tol 1e-13)
order of coupling: <1 1; 1/2 -1/2|1/2 1/2> = +0.816497, <1/2 -1/2; 1 1|1/2 1/2> = -0.816497
  [PASS] swap rule <j2 m2; j1 m1|J M> = (-1)^(j1+j2-J) <j1 m1; j2 m2|J M>
```

`⟨1 1; 1 −1|0 0⟩ = 1/√3 = 0.577350`, as Exercise 1 derives. The sign flip
between the last two coefficients is the convention trap in one line.

Next, Wigner–Eckart. `L` acts on the first factor of `(l = 1) ⊗ (s = ½)`,
so it is a vector operator with respect to the total `J`. The program
divides every non-zero `⟨J′M′|L_q|JM⟩` by its Clebsch–Gordan coefficient
and checks that all the matrix elements the coefficients forbid vanish:

```text
Wigner-Eckart for L on (l=1) x (s=1/2): <J'||L||J> = (1.5,1.5) +2.581989, (1.5,0.5) +1.154701, (0.5,1.5) -1.154701, (0.5,0.5) +1.632993; spread of the ratios < 1e-13
  [PASS] <J' M'|L_q|J M> / CG is independent of M, M', q
  [PASS] <1.5||L||1.5> = (L.J/J(J+1)) sqrt(J(J+1)(2J+1)): got 2.581988897, expected 2.581988897 (tol 1e-12)
  [PASS] <0.5||L||0.5> = (L.J/J(J+1)) sqrt(J(J+1)(2J+1)): got 1.632993162, expected 1.632993162 (tol 1e-12)
```

In each `(J′, J)` block, the allowed matrix elements (4 to 10 of the 12
to 48 entries over the three components `q`; the rest vanish by the
selection rules) collapse to a single number.
The diagonal ones match the projection theorem: `(2/3)√15 = 2.581989` for
`J = 3/2` and `(4/3)√(3/2) = 1.632993` for `J = ½`. The two off-diagonal
blocks differ only in sign, as hermiticity of `L` requires in this
normalization.

Finally, Landé. Project `L_z + 2S_z` onto each multiplet and compare with
`J_z`:

```text
2P_3/2: projected (L_z + 2 S_z) = g J_z with g = 1.333333; Lande formula 1.333333
  [PASS] 2P_3/2: L_z + 2S_z is proportional to J_z in the multiplet
  [PASS] g_J(2P_3/2) numeric vs formula: got 1.333333333, expected 1.333333333 (tol 1e-13)
2P_1/2: projected (L_z + 2 S_z) = g J_z with g = 0.666667; Lande formula 0.666667
  [PASS] 2P_1/2: L_z + 2S_z is proportional to J_z in the multiplet
  [PASS] g_J(2P_1/2) numeric vs formula: got 0.6666666667, expected 0.6666666667 (tol 1e-13)
  [PASS] g_J(2P_3/2) = 4/3: got 1.333333333, expected 1.333333333 (tol 1e-15)
```

The whole block is proportional to `J_z`, not just its diagonal. That is
the projection theorem at work. `L_z + 2S_z` does not commute with `J²`,
but its blocks between different `J` drop out to first order in the field.

### Exercises

1. Construct the `J = 0` state of two spin-1 particles and read off
   `⟨1 1; 1 −1|0 0⟩`.
2. Write `|3/2, ½⟩` and `|½, ½⟩` of `1 ⊗ ½` in the uncoupled basis.
3. Use the exchange rule to find `⟨½ −½; 1 1|½ ½⟩`.
4. Evaluate the 3j symbol `(1 1 1; 1 −1 0)` and check the orthogonality sum
   `Σ_{m₁} (1 1 1; m₁ −m₁ 0)² = 1/3`.
5. Compute `⟨L_z⟩` and `⟨S_z⟩` in `|3/2, ½⟩` from Exercise 2, and recover
   `g_J`. Give `g_J` for `²P₁/₂` and `²S₁/₂`.
6. Find the Zeeman shift of the `²P₃/₂`, `m_J = 3/2` level at `B = 1 T`, in
   GHz. How much does the true `g_s = 2.0023193` change it?
7. Use Wigner–Eckart to predict the ratio
   `⟨3/2, −½|L₋₁|3/2, ½⟩ / ⟨3/2, 3/2|L₊₁|3/2, ½⟩` without computing any
   `L` matrix element.

<details><summary>Answers</summary>

1. Write `|0 0⟩ = a|1, −1⟩ + b|0, 0⟩ + c|−1, 1⟩` (labels `m₁, m₂`) and
   require `J₊|0 0⟩ = 0`. Both `J₊|0, 0⟩` and `J₊|−1, 1⟩` contain
   `√2|0, 1⟩` (for example), which forces `b = −c`, and likewise `a = −b`.
   Normalizing gives `|0 0⟩ = (|1, −1⟩ − |0, 0⟩ + |−1, 1⟩)/√3`. The
   Condon–Shortley sign makes `a > 0`, so
   `⟨1 1; 1 −1|0 0⟩ = 1/√3 = 0.577350`.
2. `|3/2, 3/2⟩ = |1, ↑⟩`, and lowering it gives
   `|3/2, ½⟩ = √(1/3)|1, ↓⟩ + √(2/3)|0, ↑⟩`. The orthogonal combination
   with a positive `|1, ↓⟩` coefficient is
   `|½, ½⟩ = √(2/3)|1, ↓⟩ − √(1/3)|0, ↑⟩`. The coefficients are
   `+0.577350, +0.816497, +0.816497, −0.577350`.
3. `(−1)^{1 + ½ − ½} = −1`, so `⟨½ −½; 1 1|½ ½⟩ = −√(2/3) = −0.816497`.
4. `(1 1 1; 1 −1 0) = (−1)^{1−1−0} ⟨1 1; 1 −1|1 0⟩/√3`. Since
   `⟨1 1; 1 −1|1 0⟩ = 1/√2`, the symbol is `1/√6 = 0.408248`. The three
   terms of the sum are `1/6, 0, 1/6`, so it equals `1/3 = 1/(2j₃ + 1)`.
   Racah's formula gives the same value.
5. From Exercise 2, `⟨L_z⟩ = (1/3)(1) + (2/3)(0) = 1/3` and
   `⟨S_z⟩ = (1/3)(−½) + (2/3)(½) = 1/6`. So
   `⟨L_z + 2S_z⟩ = 2/3 = g_J M` with `M = ½`, and `g_J = 4/3`. The formula
   gives `g(²P₁/₂) = 2/3`, and `g(²S₁/₂) = 2` (pure spin).
6. `ΔE/h = g_J m_J (μ_B/h) B` with `μ_B/h = 13.996245 GHz/T` (CODATA).
   For `g_J m_J = (4/3)(3/2) = 2` this is `27.9925 GHz`. With the true
   `g_s`, `g_J = 1 + (g_s − 1)/3 = 1.3341064`, and the shift is
   `28.0087 GHz`.
7. By Wigner–Eckart the ratio is
   `⟨3/2 ½; 1 −1|3/2 −½⟩ / ⟨3/2 ½; 1 1|3/2 3/2⟩`. The same ratio holds for
   `J` itself, whose elements are known: `⟨j m−1|J₋₁|j m⟩ = √(j(j+1) − m(m−1))/√2`
   and `⟨j m+1|J₊₁|j m⟩ = −√(j(j+1) − m(m+1))/√2`. At `j = 3/2`, `m = ½`
   these are `2/√2` and `−√3/√2`, so the ratio is `−2/√3 = −1.154701`. The
   program gets the same number from the `L` matrices and from the
   coefficients.
</details>

### Test sketch

```python
assert abs(aqm.clebsch_gordan(1, 1, 1, -1, 0, 0) - 1 / np.sqrt(3)) < 1e-13
C, labels = aqm.coupled_basis(1.5, 2)
assert np.allclose(C.T @ C, np.eye(C.shape[0]), atol=1e-13)
assert abs(aqm.clebsch_gordan(0.5, -0.5, 1, 1, 0.5, 0.5) + np.sqrt(2 / 3)) < 1e-13
assert abs(aqm.wigner_3j(1, 1, 1, 1, -1, 0) - 1 / np.sqrt(6)) < 1e-13
assert abs(aqm.lande_g_factor(1.5, 1, 0.5) - 4 / 3) < 1e-15
assert abs(aqm.lande_g_factor(0.5, 1, 0.5) - 2 / 3) < 1e-15
```

---

## Chapter 4 — Time-Dependent Perturbation Theory and Fermi's Golden Rule

### Theory

**Interaction picture and Dyson series.** Split `H = H₀ + V(t)` and remove
the known evolution:
`|ψ_I(t)⟩ = e^{iH₀t/ħ}|ψ(t)⟩` and `V_I(t) = e^{iH₀t/ħ} V(t) e^{−iH₀t/ħ}`.
Then `iħ ∂_t|ψ_I⟩ = V_I(t)|ψ_I⟩`. Iterating the integral form gives the
**Dyson series**:

    U_I(t) = 1 − (i/ħ)∫₀ᵗ dt₁ V_I(t₁) + (−i/ħ)² ∫₀ᵗ dt₁ ∫₀^{t₁} dt₂ V_I(t₁)V_I(t₂) + …
           = T exp(−(i/ħ)∫₀ᵗ V_I(t′) dt′).

The time ordering `T` is needed because `V_I` at different times does not
commute. To first order, starting in `|i⟩`, the amplitude in `|f⟩` is

    c_f(t) = −(i/ħ) ∫₀ᵗ ⟨f|V(t′)|i⟩ e^{iω_fi t′} dt′,     ω_fi = (E_f − E_i)/ħ.

This extends the stationary perturbation theory of the first course's
[Chapter 11](../quantum-mechanics/THEORY.md#chapter-11--approximation-methods-perturbation-theory-and-the-variational-principle).

**Harmonic perturbations and the sinc² line.** For
`V(t) = F e^{−iωt} + F† e^{iωt}`, the absorption term gives

    P_{i→f}(t) = |F_fi|²/ħ² · sin²(Δt/2)/(Δ/2)²,     Δ = ω_fi − ω.

As a function of detuning, this line has height `|F_fi|²t²/ħ²`, which grows
as `t²`. Its width, a full width at half maximum of `5.5662/t`, shrinks as
`1/t`. Its area, `2π|F_fi|²t/ħ²`, grows linearly. So
`sin²(Δt/2)/(Δ/2)² → 2πt δ(Δ)`, and a transition into a continuum with
density of states `ρ(E_f)` happens at a constant **rate**:

    Γ = (2π/ħ) |V_fi|² ρ(E_f).

This is **Fermi's golden rule**, derived by Dirac (1927) and named by
Fermi (1950). For a two-level system the exact answer is Rabi's formula
`P = (4|V|²/W²) sin²(Wt/2)` with `W = √(Δ² + 4|V|²)` (first course,
[Chapter 7](../quantum-mechanics/THEORY.md#chapter-7--dirac-notation-and-two-level-systems)).
The first-order result is its expansion to order `|V|²`.

**Where it fails.** First order is a small-`P` expansion. On resonance it
predicts `P = |V|²t²`, which passes 1 even though the exact
`sin²(|V|t)` stays below it. The golden rule needs more than small `P`:
- **a continuum.** The sum over final states must be smooth on the scale
  of the line width `~1/t`. A discrete spectrum with spacing `δ` looks
  continuous only before the Heisenberg time `2πħ/δ`.
- **short times.** For `t ≲ ħ/B`, with `B` the width of the band
  that couples, the decay is quadratic, `1 − P ≈ Σ_f |V_fi|² t²/ħ²`,
  not linear. This is the regime of the quantum Zeno effect of
  [Chapter 10](#chapter-10--open-quantum-systems-and-decoherence).

Between these limits, the decay of a level into a flat continuum is
exponential, `P_surv = e^{−Γt}`. That holds well past `Γt ~ 1`, where
first order breaks down, because the
exact resummation of the Dyson series is exponential (Weisskopf and Wigner
1930).

**Sudden and adiabatic limits.** Suppose `H` changes from `H_old` to
`H_new` over a time `τ`. If `τ` is short compared with `ħ/ΔE`, the state
has no time to respond (the **sudden** limit). It is then re-expanded:
`P_n = |⟨n_new|ψ_old⟩|²`. If `τ` is long compared with `ħ` over the
smallest gap, the state follows the instantaneous eigenstate (the
**adiabatic** limit of
[Chapter 5](#chapter-5--adiabatic-evolution-and-geometric-phases)). In
tritium β decay the nucleus changes from `Z = 1` to `Z = 2`, and the
keV electron leaves in a small fraction of an atomic time unit. With the
hydrogen-like 1s functions `ψ ∝ Z^{3/2}e^{−Zr}`,

    ⟨1s, Z′|1s, Z⟩ = (2√(ZZ′)/(Z + Z′))³ = 16√2/27,     P(1s) = 0.7023.

**Spontaneous emission.** The golden rule with the density of photon modes
of the quantized field
([quantum-field-theory, Chapter 8](../quantum-field-theory/THEORY.md#chapter-8--the-electromagnetic-field-and-photons))
gives the Einstein coefficient

    A = ω³ |d_fi|² / (3π ε₀ ħ c³),     d_fi = e⟨f|r|i⟩.

A classical driving field alone gives absorption and stimulated emission,
not this. For hydrogen 2p → 1s, `ħω = (3/8) E_h`, and the radial integral
is `∫R₁₀R₂₁r³dr = 128√6/243 a₀`. The angular factor is `1/3` for each `m`,
so `|⟨1s|r|2p m⟩|² = 2¹⁵/3¹⁰ a₀²`, and everything collapses to

    A = (2/3)⁸ α⁵ m_e c²/ħ = 6.27 × 10⁸ s⁻¹,     τ = 1/A = 1.60 ns.

### Worked example

Four computations, all against closed forms. First, a driven two-level
system (`ħ = 1`): first order, Rabi's formula, and an adaptive
integration of the time-dependent Schrödinger equation:

```text
V = 0.01, Delta = 0.3, t = 10: first order 0.004422, exact (Rabi) 0.004405, integrated TDSE 0.004405
  [PASS] Rabi formula = integrated TDSE to 1e-8 (Delta = 0.3)
V = 0.05, Delta = 0.0, t = 31.42: first order 2.467401, exact (Rabi) 1.000000, integrated TDSE 1.000000
  [PASS] Rabi formula = integrated TDSE to 1e-8 (Delta = 0.0)
  [PASS] on resonance at Vt = pi/2 first order gives pi^2/4: got 2.4674011, expected 2.4674011 (tol 1e-12)
```

With weak, detuned driving, first order is off by 0.4%.
At a π-pulse it predicts a probability of `π²/4 = 2.47`.

Second, the golden rule. A level at `E = 0` couples with `V = 0.03` to
801 levels spaced `δ = 0.025`. The band has width `B = Nδ ≈ 20` and
density `ρ = 1/δ = 40`. All times come from one diagonalization:

```text
ladder: 801 levels, spacing 0.025, V = 0.03: golden rule 2 pi V^2 rho = 0.226195, fitted decay rate (t in [2, 20]) 0.227836 (+0.73%)
  finite-band correction Gamma/(1 - 4V^2/(delta B)) = 0.227833; fit intercept ln Z^2 = 0.0145, -2 ln(1 - 4V^2/(delta B)) = 0.0144
  [PASS] fitted rate vs golden rule (relative): got 1.007255443, expected 1 (tol 0.01)
  [PASS] fitted rate vs band-corrected golden rule (relative): got 1.000012258, expected 1 (tol 0.0002)
  t = 0.05: 1 - P = 0.001789, quadratic N V^2 t^2 = 0.001802, golden rule Gamma t = 0.011310
  [PASS] short times are quadratic, not exponential: got 0.001788696045, expected 0.00180225 (tol 3e-05)
```

The decay is exponential at the golden-rule rate to 0.7%, and lies above
`e^{−Γt}` by the residue `Z² = e^{0.0144} = 1.0145`, because the decay
starts quadratically and loses less at first. Both are understood. The
levels missing beyond the band edges `±B/2` change the
self-energy `Σ(E) = Σ_k V²/(E − E_k)` near `E = 0` by `+4V²E/(δB)`. This
rescales `Γ` by `1/(1 − c)`, `c = 4V²/(δB)`, and the corrected rate matches
the fit to `1.2 × 10⁻⁵`; the residue is `Z² = 1/(1 − c)²`, `ln Z² = 0.0144`,
against the fit's intercept 0.0145. At `t = 0.05 = 1/B` the loss is the quadratic
`NV²t²`, six times smaller than the linear `Γt`: there is no rate yet.

Third and fourth, the sudden limit and the 2p lifetime, each by
quadrature against its closed form:

```text
tritium -> 3He+: <1s,Z=2|1s,Z=1> = 0.838052, P(1s) closed form 0.702332, quadrature 0.702332
  [PASS] overlap = 16 sqrt 2 / 27: got 0.8380524814, expected 0.8380524814 (tol 1e-15)
  [PASS] P(1s) quadrature vs (16 sqrt2/27)^2: got 0.7023319616, expected 0.7023319616 (tol 1e-11)
2p -> 1s: radial integral 1.290266 a0 (closed 128 sqrt6/243 = 1.290266), omega = 1.550302e+16 rad/s
  A = 6.2683e+08 s^-1, (2/3)^8 alpha^5 m c^2/hbar = 6.2683e+08 s^-1, lifetime 1.595 ns
  [PASS] radial integral = 128 sqrt 6 / 243: got 1.290266202, expected 1.290266202 (tol 1e-11)
  [PASS] A vs closed form (relative): got 1, expected 1 (tol 1e-10)
  [PASS] A = 6.27e8 s^-1 (units 1e8): got 6.26831503, expected 6.27 (tol 0.005)
  [PASS] lifetime 1.60 ns: got 1.595325052, expected 1.6 (tol 0.005)
```

In the remaining fraction `1 − 0.7023` of tritium decays, the daughter
ion is left excited or ionized.
`spontaneous_emission_rate` works in SI units, and its result agrees with
`(2/3)⁸α⁵m_ec²/ħ` to rounding. These numbers assume an infinite nuclear
mass; Exercise 6 adds the reduced mass.

### Exercises

1. Find the full width at half maximum of the sinc² line, and verify that
   its area is `2π|V|²t` (`ħ = 1`).
2. On resonance, at what `Vt` does first order overestimate `P` by 10%?
   What is the exact `P` there?
3. In the ladder model, what happens at the Heisenberg time `2π/δ`? Predict
   the height and time of the first revival.
4. Find the probability that tritium β decay leaves ³He⁺ in its 2s state.
5. Find the mean energy given to the electron in the sudden limit, in eV.
6. Find the natural linewidth `A/2π` and the wavelength of Lyman-α. Then
   correct `A` and `λ` for the finite proton mass.
7. An infinite well of width `L` suddenly expands to `2L`. Find the
   probabilities of the new `n = 1` and `n = 2` states. What happens if the
   expansion is slow?

<details><summary>Answers</summary>

1. With `x = Δt/2`, `P ∝ sin²x/x²`, which falls to ½ at
   `x = 1.39156`. So the FWHM is `4x/t = 5.5662/t`. Write
   `P = |V|²t² sin²x/x²` and use `dΔ = 2dx/t` and `∫ sin²x/x² dx = π`.
   The area is `|V|²t² (2/t) π = 2π|V|²t`. The program
   integrates `V = 0.01`, `t = 50` numerically and gets
   `0.031416 = 2π × 10⁻⁴ × 50`.
2. Solve `(Vt)²/sin²(Vt) = 1.1`, which gives `Vt = 0.5322`. The series
   `x²/sin²x ≈ 1 + x²/3` estimates `√0.3 = 0.5477`. The exact
   `P = sin²(0.5322) = 0.2575`. First order is already 10% off at
   `P ≈ ¼`.
3. Near the Heisenberg time `T = 2π/δ = 251.33` the discreteness becomes
   visible. For an infinite equally spaced ladder (Bixon and Jortner 1968),
   the self-energy is `(πV²/δ)cot(πE/δ)`. Expanding the cotangent in
   powers of `e^{2πiE/δ}` gives, for `T < t < 2T`, the amplitude
   `e^{−Γt/2} − Γ(t − T)e^{−Γ(t−T)/2}`. Its second term peaks at
   `t = T + 2/Γ = 260.17` with `P = (2/e)² = 0.5413`. The 801-level ladder
   gives `0.5493` at `t = 260.04`. The 1.5% difference is again the finite
   band, and it shrinks as the band widens.
4. In atomic units, `ψ_2s(Z = 2) = π^{−1/2}(1 − r)e^{−r}` and
   `ψ_1s(Z = 1) = π^{−1/2}e^{−r}`. The overlap is
   `4∫(1 − r)r²e^{−2r}dr = 4(1/4 − 3/8) = −½`, so `P(2s) = ¼`. Together
   `P(1s) + P(2s) = 0.952332`. The rest goes to higher `ns` states and the
   continuum. Only `s` states are reached, because the change of `Z`
   preserves `l` and `m`.
5. `⟨H′⟩ = ⟨T⟩ − 2⟨1/r⟩` in the old state. With `⟨T⟩ = ½` and
   `⟨1/r⟩ = 1` (both by quadrature), `⟨H′⟩ = −1.5 E_h`. The He⁺ ground
   state is `−2 E_h`, so the mean excitation is `½ E_h = 13.6057 eV`.
6. `A/2π = 99.76 MHz`. `λ = 2πc/ω = 4/(3R_∞) = 121.50 nm`. With the
   reduced mass `μ = m_e m_p/(m_e + m_p)`, energies scale as `μ` and
   `|r|²` as `1/μ²`, so `A ∝ ω³|r|² ∝ μ`. That gives
   `A = 6.2649 × 10⁸ s⁻¹` and `λ = 121.57 nm`, the observed Lyman-α
   wavelength to the digits shown.
7. In the new well, `φ₁ = L^{−1/2} sin(πx/2L)` and
   `φ₂ = L^{−1/2} sin(πx/L)`. The old ground state is
   `ψ = (2/L)^{1/2} sin(πx/L)` on `[0, L]`. Then
   `⟨φ₁|ψ⟩ = (√2/π)∫₀^π sin u sin(u/2) du = 4√2/(3π)`, so
   `P₁ = 32/(9π²) = 0.360253`. `ψ` is `√2 φ₂` restricted to `[0, L]`, so
   `⟨φ₂|ψ⟩ = 1/√2` and `P₂ = ½`. Finite-difference eigenvectors on a
   999-point grid give `0.360251` and `0.500000`. A slow expansion is
   adiabatic: the particle stays in `n = 1` with probability 1.
</details>

### Test sketch

```python
assert abs(aqm.first_order_transition_probability(0.05, 0.0, np.pi / 0.1) - np.pi**2 / 4) < 1e-12
H = aqm.discretized_continuum_hamiltonian(801, 0.025, 0.03); psi0 = np.eye(802)[0]
t = np.linspace(2, 20, 50); g = -np.polyfit(t, np.log(aqm.survival_probability(H, psi0, t)), 1)[0]
assert abs(g / aqm.golden_rule_rate(0.03, 40.0) - 1) < 0.01
assert abs(aqm.sudden_transition_probability(1, 1, 0, 2, 1) - (16 * 2**0.5 / 27) ** 2) < 1e-11
assert abs(aqm.sudden_transition_probability(2, 1, 0, 2, 1) - 0.25) < 1e-11
assert abs(aqm.radial_dipole_integral(1, 0, 2, 1) - 128 * 6**0.5 / 243) < 1e-11
```

---

## Chapter 5 — Adiabatic Evolution and Geometric Phases

### Theory

**The adiabatic theorem.** Let `H(R(t))` depend on slowly varied parameters
`R`, with instantaneous eigenstates `H|n(R)⟩ = E_n(R)|n(R)⟩`. Expand
`ψ(t) = Σ c_n(t) e^{iθ_n(t)}|n(t)⟩` with the dynamical phase
`θ_n = −(1/ħ)∫₀ᵗ E_n dt′`. The Schrödinger equation becomes

    ċ_m = −c_m⟨m|∂_t m⟩ − Σ_{n≠m} c_n e^{i(θ_n − θ_m)} ⟨m|Ḣ|n⟩/(E_n − E_m).

The off-diagonal terms oscillate at the Bohr frequencies; integrated by
parts, each feeds an amplitude `ħ|⟨m|Ḣ|n⟩|/(E_n − E_m)²` into level `m`. So
the adiabatic condition is

    ħ |⟨m|Ḣ|n⟩| ≪ (E_n − E_m)²   for all m ≠ n,

and a system that starts in `|n⟩` stays in `|n(t)⟩`, acquiring the dynamical
phase `θ_n` and a second phase `γ_n` with `γ̇_n = i⟨n|∂_t n⟩` (Born and Fock
1928). The condition fails wherever a gap closes.

**Landau–Zener.** The generic closing gap is the avoided crossing of
[QM Chapter 7](../quantum-mechanics/THEORY.md#chapter-7--dirac-notation-and-two-level-systems):
`H = (αt/2)σ_z + Vσ_x`. The diabatic energies `±αt/2` cross at `t = 0`, and the
adiabatic ones `±½√(α²t² + 4V²)` are separated by at least `2V`. The exact
solution, in parabolic-cylinder functions (Zener 1932), gives the
probability of jumping the gap, that is, of staying in the diabatic state:

    P = exp(−2πV²/(ħ|α|)).

At the crossing `⟨−|Ḣ|+⟩ = α/2` and the gap is `2V`, so the adiabatic
parameter is `η = ħα/(8V²)` and `P = e^{−π/(4η)}`. As `η → 0`, `P` vanishes faster
than any power of `η`, so no order of an expansion in the slowness captures
it. In the opposite, fast limit, first-order perturbation theory
([Chapter 4](#chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule))
gives `|(V/ħ)∫e^{iαt²/(2ħ)}dt|² = 2πV²/(ħα)` for the transition
probability `1 − P`. That is the first term of `1 − e^{−x}`, and it exceeds 1
in the adiabatic regime.

**Berry's phase.** Carry `R` around a closed loop `C`. If the motion is
adiabatic, `ψ(T) = e^{iθ_n(T)} e^{iγ_n(C)} ψ(0)`, with

    γ_n(C) = ∮_C A_n·dR,   A_n(R) = i⟨n(R)|∇_R n(R)⟩   (real),

the Berry connection (Berry 1984). A gauge change `|n⟩ → e^{iχ(R)}|n⟩`
sends `A_n → A_n − ∇χ` and `γ_n` by `−∮∇χ·dR`, a multiple of `2π` since `e^{iχ}`
is single-valued. By Stokes' theorem, `γ_n = ∫_S F_n·dS`
with the gauge-invariant curvature `F_n = ∇ × A_n`. The phase depends on
the path, not on the speed: it is geometric.

For spin ½ in `H = (ω₀/2) n̂·σ`, take `|+n̂⟩ = (cos θ/2, e^{iφ} sin θ/2)`.
Then `A_φ = i⟨+n̂|∂_φ +n̂⟩ = −sin²(θ/2)`, and the cone at fixed `θ` gives

    γ = −2π sin²(θ/2) = −π(1 − cos θ) = −Ω/2,

with `Ω` the solid angle the field direction encloses. In general
`F = −n̂/(2|R|²)` for the aligned state: a monopole of strength ½ at the
degeneracy `R = 0`. A spin-j state with projection `m` along the field
acquires `γ = −mΩ`.

**The discrete form.** For states `ψ₁ … ψ_N` around the loop, define

    γ_N = −arg ∏_{k=1}^{N} ⟨ψ_k|ψ_{k+1}⟩,   ψ_{N+1} ≡ ψ₁.

Each state appears once as a ket and once as a bra, so `γ_N` does not
depend on the phase of any of them. For spin ½ it equals −½ the solid
angle of the geodesic polygon through the points, which converges to `Ω`
as `O(1/N²)`. Products around the plaquettes of a Brillouin zone give the
integer Chern number of a band (Fukui, Hatsugai and Suzuki 2005).

**Beyond adiabaticity.** Aharonov and Anandan (1987) showed that any
cyclic evolution, `ψ(T) = e^{iϕ}ψ(0)`, carries the geometric phase
`β = ϕ + (1/ħ)∫⟨ψ|H|ψ⟩dt`, equal for spin ½ to −½ the solid angle traced by
the state's own Bloch vector. Let the field rotate about `z` at rate `ω`. In
the rotating frame the Hamiltonian is static, `(ω₀n̂ − ωẑ)·σ/2`, and its
eigenvector is an exactly cyclic state, tilted to the polar angle `θ′` with

    cos θ′ = (ω₀ cos θ − ω)/|ω₀n̂ − ωẑ|,   β = −π(1 − cos θ′) ≈ −Ω/2 − π(ω/ω₀) sin²θ.

**Aharonov–Bohm.** A charge `q` carried around a flux line `Φ` through a
region where `B = 0` acquires `γ = qΦ/ħ` (Aharonov and Bohm 1959), the Berry
phase of a boxed particle transported around the line. Fringes shift
with period `Φ₀ = h/e` in the enclosed flux.

**Where it fails.** The dynamical phase dominates: `−ET/ħ` exceeds `γ` by a
factor of order `ω₀/ω`, and `arg⟨ψ(0)|ψ(T)⟩` is known only mod `2π`. Extract `γ`
by subtracting `−∫⟨H⟩dt/ħ`, or by the overlap product, which never contains
it. Summing phase differences of eigenvectors from a numerical
eigensolver, each with an arbitrary phase, gives gauge noise.

### Worked examples

All in `ħ = 1` units. First, Landau–Zener: integrate the Schrödinger
equation with exact `2 × 2` exponentials at the midpoint of each step
(`landau_zener_numerical`), starting in the lower adiabatic state at
`t = −80`, and read off the upper adiabatic population at `t = +80`:

```text
Landau-Zener, H = (alpha t/2) sigma_z + V sigma_x, hbar = 1, alpha = 1,
t in [-80, 80], 160000 exact midpoint steps; P = upper adiabatic population:
     V    P numerical    exp(-2 pi V^2/alpha)
   0.1    0.93910144     0.93910137
  [PASS] V = 0.1: integrated P = exp(-2 pi V^2/alpha): got 0.93910144, expected 0.9391013674 (tol 1e-05)
   0.3    0.56808322     0.56808361
  [PASS] V = 0.3: integrated P = exp(-2 pi V^2/alpha): got 0.56808322, expected 0.5680836059 (tol 1e-05)
   0.5    0.20787805     0.20787958
  [PASS] V = 0.5: integrated P = exp(-2 pi V^2/alpha): got 0.20787805, expected 0.2078795764 (tol 1e-05)
```

In the diabatic basis the population still oscillates at `t = ±80`, with
an amplitude decaying only like `1/T`; hence the projection on adiabatic
states.

Second, the Bargmann product for spin ½ around the cone `θ = π/3`, where
`Ω = 2π(1 − cos θ) = π`:

```text
spin 1/2 around the cone theta = pi/3 (solid angle Omega = pi):
     N    gamma_N       gamma_N + pi/2   error ratio
     8   -1.50783609   +6.296e-02
    16   -1.55550959   +1.529e-02       4.119
    32   -1.56700224   +3.794e-03       4.029
    64   -1.56984952   +9.468e-04       4.007
   128   -1.57055973   +2.366e-04       4.002
  [PASS] N = 128: gamma = -Omega/2 = -pi/2: got -1.5705597, expected -1.570796327 (tol 0.0003)
  [PASS] error ratio for N 64 -> 128 (O(1/N^2) => 4): got 4.002, expected 4 (tol 0.01)
```

The error ratio of 4 is the `O(1/N²)` convergence of the polygon's solid
angle. Third, the full dynamics: a field `ω₀ = 1` rotating on the same
cone, the exactly cyclic state followed for one period, and the dynamical
phase subtracted from the total:

```text
field rotating on the cone theta = pi/3, omega0 = 1, one period of the cyclic state:
  omega   dynamical      total arg<psi0|psi_T>  geometric   -pi(1-cos theta')  geometric + pi/2
   0.10    -31.28620   -1.694550            -1.824279   -1.824279          -0.25348
  [PASS] omega = 0.1: total phase = pi - E'T (rotating frame): got -1.69455, expected -1.694549989 (tol 2e-05)
  [PASS] omega = 0.1: geometric = -pi(1 - cos theta') (Aharonov-Anandan): got -1.82428, expected -1.824279077 (tol 2e-05)
   0.03   -104.68335   +0.487724            -1.643079   -1.643080          -0.07228
  [PASS] omega = 0.03: total phase = pi - E'T (rotating frame): got 0.487724, expected 0.4877238798 (tol 2e-05)
  [PASS] omega = 0.03: geometric = -pi(1 - cos theta') (Aharonov-Anandan): got -1.64308, expected -1.643079774 (tol 2e-05)
   0.01   -314.14737   -1.582635            -1.594532   -1.594535          -0.02374
  [PASS] omega = 0.01: total phase = pi - E'T (rotating frame): got -1.58264, expected -1.582636276 (tol 2e-05)
  [PASS] omega = 0.01: geometric = -pi(1 - cos theta') (Aharonov-Anandan): got -1.59453, expected -1.594535271 (tol 2e-05)
  [PASS] omega = 0.01: geometric -> -Omega/2 = -pi/2 up to pi omega sin^2(theta): got -0.02374, expected -0.0235619449 (tol 0.001)
```

At `ω = 0.01` the dynamical phase is −314 rad and the geometric one −1.59
rad; the total, `−1.58 mod 2π`, says nothing by itself. The geometric phase
matches the Aharonov–Anandan solid angle to `2 × 10⁻⁵`, and its distance
from `−π/2` shrinks linearly in `ω`, as `πω sin²θ` predicts.

### Exercises

1. For `V = 0.2` and `α = 0.5` (`ħ = 1`), find the Landau–Zener probability, and
   the sweep rate at which the system ends up in either state with
   probability ½.
2. Show that `⟨−|Ḣ|+⟩ = α/2` at the crossing, so that the adiabatic
   parameter there is `η = ħα/(8V²)` and `P = e^{−π/(4η)}`. Evaluate `P` for
   `η = 0.5` and `η = 0.1`.
3. A spin-j coherent state `|j, m = j⟩` follows the field around the cone.
   Show that `γ = −jΩ`. Evaluate it for spin 1 at `θ = π/3`, and for spin ½ and
   spin 1 around the equator. Which of these is observable?
4. Prove that the Bargmann product is unchanged when every `ψ_k` is
   multiplied by its own phase `e^{iχ_k}`. Then check numerically, and say
   why the Berry connection itself cannot be computed this way.
5. A particle sits in the ground state of an infinite well of width `L`.
   The wall moves to `2L` either suddenly or adiabatically. Find the
   probability of ending in the new ground state in each case, and the
   final energy in the adiabatic case.
6. An electron encircles a ring of area 1 µm² threaded by `B = 1 mT`. Find
   the Aharonov–Bohm phase and the field period of the interference
   oscillations.
7. The two-band lattice model `H(k) = d(k)·σ` with
   `d = (sin k_x, sin k_y, m + cos k_x + cos k_y)` (Qi, Wu and Zhang 2006).
   Compute the Chern number `C = (1/2π) Σ_plaquettes arg ∏ ⟨u|u′⟩` of the
   lower band for `m = ±1` and `±3`, and relate it to the degree of the map
   `k ↦ d̂(k)`.

<details><summary>Answers</summary>

1. `P = exp(−2π·0.04/0.5) = e^{−0.503}` = **0.6049**. `P = ½` when
   `2πV²/(ħα) = ln 2`, so `α = 2πV²/ln 2` = **0.3626**. Integration of the
   Schrödinger equation confirms both (below).
2. At `t = 0`, `H = Vσ_x`, with eigenstates `|±⟩ = (|↑⟩ ± |↓⟩)/√2` and gap `2V`.
   `Ḣ = (α/2)σ_z` swaps them, so `|⟨−|Ḣ|+⟩| = α/2`. Then
   `η = ħ(α/2)/(2V)² = ħα/(8V²)`, and `2πV²/(ħα) = 2π/(8η) = π/(4η)`. At
   `η = 0.5` (`V = 0.5`, `α = 1`), `P = e^{−π/2}` = **0.2079**. At `η = 0.1`,
   `P = e^{−7.85}` = **3.88 × 10⁻⁴**, exponentially adiabatic.
3. The state `e^{−iφJ_z}e^{−iθJ_y}|j, j⟩` is not single-valued for
   half-integer `j`, since `e^{−2πiJ_z} = (−1)^{2j}`. Multiply it by `e^{ijφ}`:
   the component `m` then carries `e^{i(j−m)φ}`, an integer power, and the
   state is smooth at the north pole. With `∂_φ` acting as `i(j − J_z)`,
   `A_φ = i⟨∂_φ⟩ = ⟨J_z⟩ − j = −j(1 − cos θ)`, so `γ = −2πj(1 − cos θ)`
   `= −jΩ`. Spin 1 at `θ = π/3`: `γ = −π`, a sign flip. On the equator,
   `Ω = 2π`: spin ½ also gets `−π`; spin 1 gets `−2π ≡ 0`, which no
   interference experiment can see. The two `−π` cases are observable
   against an unrotated beam. The spin-½ flip is the spinor sign of
   [QM Chapter 8](../quantum-mechanics/THEORY.md#chapter-8--spin-one-half),
   met geometrically.
4. `⟨e^{iχ_k}ψ_k|e^{iχ_{k+1}}ψ_{k+1}⟩ = e^{i(χ_{k+1} − χ_k)}⟨ψ_k|ψ_{k+1}⟩`.
   Around the closed product the exponents telescope to
   `χ_{N+1} − χ₁ = 0`. The connection is a phase difference between
   *neighbouring* states, so it is gauge dependent; only closed loops (or
   plaquettes) are observable.
5. Sudden: the overlap is `∫₀^L √(2/L) sin(πx/L) √(1/L) sin(πx/2L) dx`
   `= 4√2/(3π)`, so `P = 32/(9π²)` = **0.36025**. Adiabatic: the quantum number
   `n = 1` is conserved, so `P = 1`, and `E = π²ħ²/(2m(2L)²)` drops by a factor
   of **4**, the work done on the moving wall.
6. `Φ = 10⁻³ T × 10⁻¹² m² = 10⁻¹⁵ Wb`. The phase is `eΦ/ħ = 2πΦ/(h/e)`
   = **1.5193 rad**. One flux quantum `h/e = 4.135667696 × 10⁻¹⁵ Wb` through
   the ring needs `ΔB = h/(eA)` = **4.1357 mT**.
7. For `m = +1`, `C` = **+1**; for `m = −1`, **−1**; for `|m| = 3`, **0**. As
   defined, `C` is minus the band's Berry flux over `2π`. The lower band is
   the state anti-aligned with `d̂`, whose curvature is +½ the solid-angle
   form of `d̂` (the aligned state has −½). Each covering of the sphere by
   `k ↦ d̂(k)` therefore contributes −1: `C = −deg(d̂)`, with
   `deg = (1/4π)∫ d̂·(∂_x d̂ × ∂_y d̂) d²k`, computed independently by a
   `400 × 400` midpoint rule. For `|m| > 2`, `d_z` never changes sign and the
   degree is 0. `C` can change only where `d(k) = 0`, at `m = 0` and `±2`: the
   gap must close to change a topological integer.

```text
  --- exercise answers
  1. V = 0.2, alpha = 0.5: P = 0.6049; P = 1/2 at alpha = 0.3626
  [PASS] 1. P(V = 0.2, alpha = 0.5) by integration: got 0.604922, expected 0.6049 (tol 5e-05)
  [PASS] 1. P = 1/2 at alpha = 2 pi V^2/ln 2 (integrated): got 0.5, expected 0.5 (tol 5e-05)
  [PASS] 1. alpha_1/2 = 0.3626: got 0.3625888113, expected 0.3626 (tol 5e-05)
  2. eta = |<-|dH/dt|+>|/(E+ - E-)^2 at t = 0: 0.5000 (hbar alpha/(8V^2) = 0.5000); exp(-pi/(4 eta)) = 0.2079, eta = 0.1: 3.882e-04
  [PASS] 2. eta = alpha/(8V^2) = 0.5: got 0.5, expected 0.5 (tol 1e-14)
  [PASS] 2. exp(-pi/(4 eta)) = exp(-2 pi V^2/alpha) = 0.2079: got 0.2078795764, expected 0.2079 (tol 5e-05)
  [PASS] 2. eta = 0.1: P = 3.88e-4: got 0.0003882032039, expected 0.000388 (tol 5e-07)
  3. N = 400: spin 1 at theta = pi/3: -3.14154; equator: spin 1/2 -3.14159, spin 1 +0.00000
  [PASS] 3. spin 1, theta = pi/3: gamma = -Omega = -pi (mod 2 pi)
  [PASS] 3. spin 1/2 on the equator: gamma = -pi = +pi (mod 2 pi)
  [PASS] 3. spin 1 on the equator: gamma = -2 pi = 0 (mod 2 pi)
  4. N = 64 loop: gamma = -1.56984952; after random phases on every state: -1.56984952
  [PASS] 4. random regauging leaves the Bargmann phase unchanged (1e-12)
  5. sudden L -> 2L: |<1'|1>|^2 = 0.36025 (32/(9 pi^2) = 0.36025); adiabatic: 1, E -> E/4
  [PASS] 5. sudden ground-state probability 32/(9 pi^2) (trapezoid overlap): got 0.3602531, expected 0.3602530974 (tol 1e-06)
  [PASS] 5. 32/(9 pi^2) = 0.36025: got 0.3602530974, expected 0.36025 (tol 5e-06)
  6. 1 mT through 1 um^2: e Phi/hbar = 1.5193 rad; field period h/(eA) = 4.1357 mT
  [PASS] 6. phase = 2 pi Phi/(h/e), h/e = 4.135667696e-15 Wb (exact SI): got 1.5192674, expected 1.519267448 (tol 1e-07)
  [PASS] 6. AB period h/(eA) = 4.1357 mT: got 4.135667697, expected 4.1357 (tol 5e-05)
  7. lower-band Chern number, 40 x 40 plaquettes: m = -3: +0, m = -1: -1, m = +1: +1, m = +3: +0
  [PASS] 7. m = -3: C = -(degree of the map d-hat) = +0: got 0, expected 0 (tol 1e-09)
  [PASS] 7. m = -1: C = -(degree of the map d-hat) = -1: got -1, expected -1 (tol 1e-09)
  [PASS] 7. m = +1: C = -(degree of the map d-hat) = +1: got 1, expected 1 (tol 1e-09)
  [PASS] 7. m = +3: C = -(degree of the map d-hat) = +0: got 0, expected 0 (tol 1e-09)
```
</details>

### Test sketch

```python
assert abs(aqm.landau_zener_numerical(0.5, 1.0, 80, 160000) - np.exp(-np.pi / 2)) < 1e-5
assert abs(aqm.berry_phase_cone(np.pi / 3, 128) + np.pi / 2) < 3e-4
tot, dyn, geo, c = aqm.rotating_field_phases(1.0, 0.01, np.pi / 3)
assert abs(geo + np.pi * (1 - c)) < 2e-5                 # Aharonov–Anandan
qwz = lambda kx, ky: (np.sin(kx), np.sin(ky), 1 + np.cos(kx) + np.cos(ky))
assert round(aqm.chern_number_lattice(qwz)) == 1          # lower band, m = 1
```

---

## Chapter 6 — Scattering Theory in Three Dimensions

### Theory

**Amplitude and cross section.** For a potential that falls faster than
`1/r`, a stationary scattering state at energy `E = ħ²k²/(2m)`, with `m` the
reduced mass, has the asymptotic form

    ψ⁺(r) → e^{ikz} + f(θ, φ) e^{ikr}/r,   dσ/dΩ = |f(θ, φ)|².

The ratio of scattered flux through `r²dΩ` to incident flux gives `dσ/dΩ`.
This chapter extends the one-dimensional reflection and transmission of
[QM Chapter 6](../quantum-mechanics/THEORY.md#chapter-6--scattering-in-one-dimension-steps-barriers-and-tunneling)
to three dimensions, where an angle replaces "left or right".

**Lippmann–Schwinger.** Write `(E − H₀)ψ = Vψ` and impose outgoing waves:

    ψ⁺ = φ_k + G₀⁺Vψ⁺,   G₀⁺(r, r′) = −(m/2πħ²) e^{ik|r−r′|}/|r − r′|.

Far away, `|r − r′| ≈ r − r̂·r′`, and the amplitude can be read off:

    f(k′, k) = −(m/2πħ²) ∫ e^{−ik′·r′} V(r′) ψ⁺(r′) d³r′,   k′ = k r̂.

**The first Born approximation** replaces `ψ⁺` by the plane wave. Then `f_B`
is the Fourier transform of `V` at the momentum transfer `q = k′ − k`,
`|q| = 2k sin(θ/2)`. For a central potential,

    f_B(q) = −(2m/ħ²q) ∫₀^∞ r V(r) sin(qr) dr.

For the Yukawa potential `V = g e^{−μr}/r` this gives
`f_B = −2mg/(ħ²(μ² + q²))`. As `μ → 0` with `g = Z₁Z₂e²`,

    dσ/dΩ = (Z₁Z₂e²/(4E))² / sin⁴(θ/2),

which is Rutherford's classical result (Rutherford 1911). That Born,
exact quantum mechanics and classical mechanics agree here is a
peculiarity of `1/r`: the exact Coulomb amplitude differs from `f_B` only by
a phase. Born needs the incident wave to be barely distorted inside the
potential. At low energy that means `(2m/ħ²)|∫₀^∞ rV dr| ≪ 1`, which is
`2m|g|/(ħ²μ) ≪ 1` for the Yukawa potential; the condition relaxes as the
energy rises.

**Partial waves.** For a central `V`, expand in Legendre polynomials (the
`m = 0` harmonics of
[QM Chapter 9](../quantum-mechanics/THEORY.md#chapter-9--angular-momentum-in-three-dimensions)).
The radial function `u_l = rR_l` obeys

    u_l″ = [l(l+1)/r² + 2mV/ħ² − k²] u_l,   u_l(0) = 0,

and beyond the range of `V`, `R_l ∝ cos δ_l j_l(kr) − sin δ_l y_l(kr)`. The
phase shifts `δ_l` carry everything:

    f(θ) = (1/k) Σ (2l+1) e^{iδ_l} sin δ_l P_l(cos θ),   σ = (4π/k²) Σ (2l+1) sin²δ_l.

Each wave is bounded by `4π(2l+1)/k²` (unitarity), and only `l ≲ kR`
contributes: the impact parameter is `b = l/k`.

**The optical theorem.** Set `θ = 0`, where `P_l = 1`:

    Im f(0) = (1/k) Σ (2l+1) sin²δ_l = kσ/(4π).

The flux the target removes from the beam is the interference of the
forward scattered wave with the incident one. The Born amplitude is real,
so it violates the theorem at order `V²`. The second Born term repairs it.

**Low energy and the scattering length.** For a potential that falls
faster than any power of `r` (a square well, a Yukawa), `δ_l ∝ k^{2l+1}`
as `k → 0`, so the s wave dominates. Writing `δ₀ → −ka` defines the scattering length
`a`, and then `σ → 4πa²`. For an attractive square well of depth
`V₀ = ħ²K₀²/(2m)` and radius `R`, matching at `R` gives
`tan(kR + δ₀) = (k/k′) tan(k′R)`, with `k′² = k² + K₀²`, and

    a = R[1 − tan(K₀R)/(K₀R)].

`a` diverges at `K₀R = π/2`, where a bound state reaches zero energy. Just
beyond that depth `a` is large and positive, and the new shallow bound state
has `E ≈ −ħ²/(2ma²)`. Born gives `a_B = (2m/ħ²)∫V r² dr = −K₀²R³/3`, which
sees none of this.

**The hard sphere.** Here `tan δ_l = j_l(ka)/y_l(ka)`. For `ka ≪ 1`,
`δ₀ = −ka` exactly and `σ → 4πa²`, four times the geometric cross section:
the wave is too long to see a shadow and scatters isotropically. For
`ka ≫ 1`, `σ → 2πa²`. Classical reflection supplies `πa²`. The other `πa²` is
diffraction into a forward peak of angular width `~1/(ka)`. That peak forms
the shadow by cancelling the incident wave behind the sphere, and the
optical theorem counts it (Nussenzveig 1992).

**Where it fails.** First, Born at low energy and strong coupling. Near
`K₀R = π/2` the exact `a` diverges while `a_B` stays at `−π²R/12`. Second, the
classical limit. At high energy the quantum `σ` tends to `2πa²`, not to the
classical `πa²`; it never approaches `πa²`. The diffraction peak narrows as `k` grows but never
disappears, and only a detector unable to resolve it would count `πa²`.

### Worked examples

Units `ħ = m = 1`, with lengths in units of the range (`R`, `1/μ` or `a`). The
module integrates the radial equation for all `l` at once with Numerov's
method (`h = 0.002`) and matches at two radii to `j_l` and `y_l`
(`radial_phase_shifts`). First the square well, against its closed
forms:

```text
square well K0 R = 1, kR = 1, Numerov h = 0.002: delta_0 = 0.3511300, delta_1 = 0.0218660
  [PASS] delta_0: tan(kR + delta) = (k/k') tan(k'R): got 0.35113, expected 0.3511299177 (tol 1e-06)
  [PASS] delta_1: matching j_1 inside to j_1, y_1 outside: got 0.02186599, expected 0.02186587516 (tol 1e-06)
```

Then the Yukawa potential at `k = μ`, weak (`g = −0.1`) and strong (`g = −1`):

```text
Yukawa V = g e^{-r}/r (hbar = m = mu = 1), k = 1, l <= 25:
     g     theta   dsigma/dOmega exact   Born     |  sigma: int|f|^2   (4pi/k)Im f(0)   Born
   -0.1      0      0.041556          0.040000  |  0.106901           0.106901         0.100531
   -0.1     90      0.004827          0.004444
   -0.1    180      0.001783          0.001600
  [PASS] g = -0.1: optical theorem, int|f|^2 dOmega = (4 pi/k) Im f(0): got 0.10690147, expected 0.1069014687 (tol 1.1e-08)
  [PASS] g = -0.1: Born sigma by quadrature = 16 pi m^2 g^2/(mu^2(mu^2 + 4k^2)): got 0.10053096, expected 0.1005309649 (tol 1e-08)
  [PASS] g = -0.1: Born within 15% of exact at 0, 90, 180 degrees
   -1.0      0      3.889862          4.000000  |  12.420324           12.420324         10.053096
   -1.0     90      0.671810          0.444444
   -1.0    180      0.405995          0.160000
  [PASS] g = -1.0: optical theorem, int|f|^2 dOmega = (4 pi/k) Im f(0): got 12.420324, expected 12.42032399 (tol 1.2e-06)
  [PASS] g = -1.0: Born sigma by quadrature = 16 pi m^2 g^2/(mu^2(mu^2 + 4k^2)): got 10.053096, expected 10.05309649 (tol 1e-06)
  [PASS] g = -1: Born off by more than a factor 2 at 180 degrees
  [PASS] numerical Born integral = -2mg/(mu^2 + q^2) at q = 0, sqrt 2, 2 (1e-9)
```

At `g = −0.1` Born is good to 15% at every angle. At `g = −1` it gets the
forward direction roughly right but misses the backward cross section by
more than a factor of 2. In both cases the total from integrating `|f|²` equals the optical
theorem's `(4π/k) Im f(0)` to round-off. The scattering length shows the
low-energy failure plainly:

```text
square-well scattering length a/R: closed form, -tan(delta_0)/k at kR = 0.001, Born -K0^2 R^2/3
  K0 R = 0.1:  -0.003347   -0.003347   -0.003333
  [PASS] K0 R = 0.1: a from the radial solver at k = 0.001: got -0.00334667, expected -0.003346720855 (tol 5e-05)
  K0 R = 1.0:  -0.557408   -0.557408   -0.333333
  [PASS] K0 R = 1.0: a from the radial solver at k = 0.001: got -0.557408, expected -0.5574077247 (tol 5.6e-05)
  K0 R = 1.5:  -8.400947   -8.400924   -0.750000
  [PASS] K0 R = 1.5: a from the radial solver at k = 0.001: got -8.40092, expected -8.400946631 (tol 0.00013)
```

At `K₀R = 1.5`, close to the threshold `π/2`, the exact length is `−8.40R` and
Born's is `−0.75R`. Finally the hard sphere, from `4πa²` to `2πa²`:

```text
hard sphere: sigma/(pi a^2) = (4/(ka)^2) sum (2l+1) sin^2 delta_l, l <= ka + 3(ka)^(1/3) + 15
      ka      sigma/(pi a^2)   (sigma/(2 pi a^2) - 1)(ka)^(2/3)
     0.01    3.999867         0.0464
  [PASS] ka = 0.01: sigma -> 4 pi a^2 (1 - (ka)^2/3): got 3.9998667, expected 3.999866667 (tol 1e-07)
      0.1    3.986816         0.2140
        1    3.382438         0.6912
       10    2.397229         0.9219
      100    2.090949         0.9797
     1000    2.019852         0.9926
  [PASS] ka = 1000: sigma -> 2 pi a^2 (within 1%): got 2.01985, expected 2 (tol 0.02)
  [PASS] the excess over 2 pi a^2 falls like (ka)^(-2/3): scaled excess flat to 2% from 100 to 1000
```

The last column is nearly flat at large `ka`: the excess over `2πa²` falls
like `(ka)^{−2/3}`, the scale of the penumbra.

### Exercises

1. Alpha particles of 5 MeV scatter on gold (`Z = 79`). Find `dσ/dΩ` at 90°,
   and the distance of closest approach in a head-on collision. Show that
   the Yukawa Born formula reproduces Rutherford as `μ → 0`.
2. Integrate the Yukawa Born cross section over angles to get the total
   cross section. Evaluate it for `g = −0.1` and `μ = k = 1` (`ħ = m = 1`).
3. Show that the Born amplitude of any real potential is real, so the
   optical theorem fails at first order. With exact phase shifts, compare
   `Im f(0)` with `kσ_B/(4π)` for the Yukawa potential at `g = −0.1` and `−0.01`.
4. Derive `δ₀ = −ka` for the hard sphere and `tan δ_l ≈ −(ka)^{2l+1}/[(2l+1)!!(2l−1)!!]`
   for `ka ≪ 1`. Evaluate `δ₀`, `δ₁` and `σ/(πa²)` at `ka = 0.1`.
5. Find the scattering length of the square well with `K₀R = 1.6`. Compare
   the exact bound-state energy with `−ħ²/(2ma²)`.
6. The neutron–proton scattering lengths are `a_t = 5.42 fm` (triplet) and
   `a_s = −23.7 fm` (singlet). Find the low-energy cross section for
   unpolarized neutrons on protons.
7. Find the shallowest attractive square well, deeper than the first
   bound state, with zero scattering length. What is `σ` at `k → 0`? Explain
   the result with Levinson's theorem.

<details><summary>Answers</summary>

1. `e² = αħc = 1.439965 MeV fm`, so `Z₁Z₂e²/(4E) = 158 × 1.44/20 = 11.38 fm`,
   and `dσ/dΩ = (11.38 fm)²/sin⁴45°` = **517.6 fm²/sr = 5.176 b/sr**. Head-on,
   the kinetic energy is all Coulomb energy at `d = Z₁Z₂e²/E` = **45.5 fm**,
   well outside the gold nucleus, so the potential the alphas see is pure
   Coulomb. Using `f_B = −2mg/(ħ²(μ² + q²))` with `m = m_α`, `ħc = 197.33 MeV fm`
   and `μ = 10⁻⁶ fm⁻¹` gives `|f_B|² = 517.628 fm²`, matching Rutherford to
   `10⁻⁴`. These numbers treat gold as fixed; with the reduced mass
   (`0.98 m_α`) and the centre-of-mass energy, 4.90 MeV, they change by
   about 2%.
2. Use `q² = 2k²(1 − cos θ)`, so `dΩ = 2π d(cos θ) = (π/k²) dq²`. Then
   `σ_B = (π/k²)(2mg/ħ²)² ∫₀^{4k²} dq²/(μ² + q²)²`
   `= 16πm²g²/(ħ⁴μ²(μ² + 4k²))`. For `g = −0.1` and `μ = k = 1`,
   `σ_B = 16π × 0.01/5` = **0.10053**. Gauss–Legendre quadrature of `|f_B|²`
   gives the same value.
3. For real `V`, `f_B(q) = −(2m/ħ²q)∫rV sin(qr) dr` is real, while `kσ/(4π)`
   is of order `V² > 0`. The order-`V²` term of `Im f(0)` comes from the second
   Born term, `Im ⟨k|VG₀⁺V|k⟩`, whose imaginary part is the on-shell
   delta function in `G₀⁺`. It equals `kσ_B/(4π)` exactly at that order. The
   exact ratio `Im f(0)/(kσ_B/4π)` is **1.0634** at `g = −0.1` and **1.0063**
   at `g = −0.01`: the correction is `O(g)`.
4. `j₀ = sin x/x` and `y₀ = −cos x/x`, so `tan δ₀ = −tan x` and `δ₀ = −ka` exactly.
   For small `x`, `j_l ≈ x^l/(2l+1)!!` and `y_l ≈ −(2l−1)!!/x^{l+1}`, which gives
   the stated `tan δ_l`. For `l = 1` that is `−(ka)³/3`. At `ka = 0.1`: `δ₀ = −0.1`,
   `δ₁` = **−3.3135 × 10⁻⁴** (against `−3.3333 × 10⁻⁴` from the leading
   term), and `σ/(πa²) = [4 sin²(0.1) + 12 sin²δ₁]/0.01` = **3.98682**.
5. `tan 1.6 = −34.23`, so `a = R(1 + 34.23/1.6)` = **22.395R**. The bound
   state solves `K cot(KR) = −κ` with `K² = K₀² − κ²`: `κR` = **0.04568**,
   against `R/a = 0.04465`, so `E_B` = **−1.0432 × 10⁻³** `ħ²/(mR²)` against
   `−1/(2a²) = −9.969 × 10⁻⁴`. The 2% offset in `κ` is the effective-range
   correction, `κ ≈ 1/a + r_eκ²/2`.
6. The spin weights are ¾ (triplet) and ¼ (singlet), so
   `σ = 4π(¾a_t² + ¼a_s²) = π(3a_t² + a_s²)` = **20.4 b**. The triplet part
   is only 2.77 b. The large negative `a_s` signals a singlet state just
   failing to bind (a virtual state), and it dominates low-energy n–p
   scattering.
7. `a = 0` needs `tan(K₀R) = K₀R`. The first nonzero root is **K₀R = 4.4934**,
   between the thresholds `π/2` and `3π/2`, so the well holds one s bound
   state. At `k → 0` the s wave is transparent: `δ₀ → π`, and the radial
   solver gives `|a| < 10⁻³R`. `σ` then comes mainly from the p wave: s and
   p are both `∝ k⁴` here, with `δ₀ ≈ (kR)³/6` and `δ₁ ≈ −(kR)³/3`, so the
   p wave carries 12/13 of `σ`, which vanishes as `k → 0`. Levinson's theorem, `δ₀(0) = πn_b`, places `δ₀` at `π`
   rather than 0. The same mechanism makes slow electrons pass through
   argon almost freely (the Ramsauer–Townsend effect).

```text
  --- exercise answers
  1. alpha + Au, 5 MeV, 90 deg: e^2 = 1.439965 MeV fm, dsigma/dOmega = 517.6 fm^2/sr = 5.176 b/sr; head-on closest approach 45.5 fm
  [PASS] 1. Yukawa Born with mu -> 0 reproduces Rutherford (fm^2/sr): got 517.62801, expected 517.6280148 (tol 0.0001)
  [PASS] 1. 517.6 fm^2/sr: got 517.6280148, expected 517.6 (tol 0.05)
  [PASS] 1. d = Z1 Z2 e^2/E = 45.5 fm: got 45.50287968, expected 45.5 (tol 0.05)
  2. g = -0.1, mu = k = 1: sigma_Born = 0.10053
  [PASS] 2. sigma_Born = 0.10053: got 0.1005309649, expected 0.10053 (tol 5e-06)
  3. Im f(0) / (k sigma_Born/4 pi): g = -0.1: 1.0634, g = -0.01: 1.0063
  [PASS] 3. g = -0.01: Im f(0) = k sigma_Born/(4 pi) to O(g): got 1.006, expected 1 (tol 0.01)
  [PASS] 3. the deviation shrinks ~10x when g does
  4. ka = 0.1: delta_0 = -0.100000, delta_1 = -3.3135e-04 (-(ka)^3/3 = -3.3333e-04), sigma/(pi a^2) = 3.98682
  [PASS] 4. delta_0 = -ka: got -0.1, expected -0.1 (tol 1e-12)
  [PASS] 4. delta_1 = -(ka)^3/3 to O((ka)^5): got -0.0003313475088, expected -0.0003333333333 (tol 3e-06)
  [PASS] 4. sigma/(pi a^2) = [4 sin^2(ka) + 12 sin^2(delta_1)]/(ka)^2, j_1, y_1 closed forms: got 3.98682, expected 3.986816181 (tol 2e-05)
  5. K0 R = 1.6: a = 22.395 R; bound state kappa R = 0.04568 (R/a = 0.04465), E_B = -1.0432e-03 vs -1/(2a^2) = -9.9691e-04
  [PASS] 5. a(K0 R = 1.6) = 22.395 R: got 22.39533296, expected 22.395 (tol 0.0005)
  [PASS] 5. kappa ~ 1/a to 5%: got 1.022935859, expected 1 (tol 0.05)
  6. n-p: sigma = pi(3 a_t^2 + a_s^2) = 20.4 b (triplet part 2.77 b)
  [PASS] 6. sigma_np = 4 pi (3/4 a_t^2 + 1/4 a_s^2) = 20.4 b: got 20.41467225, expected 20.4 (tol 0.05)
  7. tan(K0 R) = K0 R at K0 R = 4.4934; closed-form matching at kR = 0.001: delta_0 = +1.667e-10 (mod pi), delta_1 = -3.333e-10, sigma/(4 pi R^2) = 3.61e-13, p-wave share 0.923
  [PASS] 7. first nonzero root of tan x = x: 4.4934: got 4.493409458, expected 4.4934 (tol 5e-05)
  [PASS] 7. delta_0 = (kR)^3/6 at leading order (rel): got 0.9999994036, expected 1 (tol 1e-05)
  [PASS] 7. delta_1 = -(kR)^3/3 at leading order (rel): got 0.9999993257, expected 1 (tol 1e-05)
  [PASS] 7. p-wave share of sigma = 12/13: got 0.923076912, expected 0.9230769231 (tol 1e-05)
  [PASS] 7. at that depth the s wave is transparent: |a| < 1e-3 R
```
</details>

### Test sketch

```python
well = lambda r: np.where(r < 1, -0.5, np.where(np.abs(r - 1) < 1e-12, -0.25, 0.0))
d = aqm.radial_phase_shifts(well, 1.0, 3, r_max=20.0)
assert abs(d[0] - aqm.square_well_phase_shift(1.0, 1.0)) < 1e-6
amp = lambda th: aqm.partial_wave_amplitude(d, 1.0, th)
assert abs(aqm.integrated_cross_section(amp) - 4 * np.pi * amp(0.0).imag) < 1e-9
assert abs(aqm.partial_wave_cross_section(aqm.hard_sphere_phase_shifts(0.01, 15), 0.01) / np.pi - 4) < 1e-3
assert abs(aqm.square_well_scattering_length(1.0) + 0.5574077) < 1e-7
```

---

## Chapter 7 — The WKB Approximation and Semiclassical Physics

### Theory

**The WKB wave function.** Write `ψ = e^{iS(x)/ħ}` and expand
`S = S₀ + ħS₁ + …`. The Schrödinger equation gives `S₀′² = p(x)² = 2m(E − V)`
and `S₁ = (i/2) ln p`, so

    ψ(x) ≈ C₊ p^{−1/2} e^{(i/ħ)∫p dx} + C₋ p^{−1/2} e^{−(i/ħ)∫p dx}.

In a forbidden region `p = i|p|`, and the exponentials grow and decay. The
amplitude `|ψ|² ∝ 1/p` is the classical time spent per unit length. The
expansion needs `ħ|S₀″| ≪ S₀′²`, that is,

    |dƛ/dx| = ħm|V′|/p³ ≪ 1,   ƛ = ħ/p:

the wavelength must change little over one wavelength. At a turning
point `p = 0`, and this fails.

**Connection formulas.** Near a turning point `a`, `V ≈ V(a) + V′(a)(x − a)`.
The exact solution there is an Airy function on the length scale
`ℓ = (ħ²/(2m|V′|))^{1/3}`, and its asymptotic forms on the two sides fix how
WKB solutions continue through the turning point (Langer 1937; Bender and
Orszag 1978). For an allowed region to the left of `a`,

    (2/√p) cos((1/ħ)∫_x^a p dx′ − π/4)   ↔   (1/√|p|) exp(−(1/ħ)∫_a^x |p| dx′).

The `−π/4` is the phase a smooth turning point imposes: the Maslov phase.

**Bohr–Sommerfeld.** In a well with turning points `a < b`, the cosines
continued from the two ends must agree, which requires

    ∮ p dx = 2∫_a^b p dx = 2πħ(n + μ),   n = 0, 1, 2, …,

with `μ = ½` for two smooth turning points. A hard wall, where `ψ = 0`,
reflects with phase `π` instead of `π/2`: it adds `½` to `μ` instead of `¼`. For
the oscillator `∮p dx = 2πE/ω`, so `E = ħω(n + ½)`, exact (as for the Morse
potential). The radial hydrogen problem has a singular endpoint at `r = 0`.
Langer's replacement `l(l+1) → (l + ½)²` makes Bohr–Sommerfeld exact there
too. For `H = p²/2 + x⁴` (`ħ = m = 1`), `x = E^{1/4}u` gives
`∮p dx = 4√2 I E^{3/4}` with `I = ∫₀¹√(1 − u⁴)du = Γ(¼)²/(6√(2π))`, so

    E_n^{WKB} = [π(n + ½)/(2√2 I)]^{4/3}.

**Tunneling.** Under a barrier between turning points `a < b`, continuing
the decaying solution gives the transmission

    T ≈ e^{−2G},   G = (1/ħ)∫_a^b √(2m(V − E)) dx,

valid for `G ≫ 1`. The `O(1)` prefactor is not captured. For a rectangular
barrier the exact `T` carries an extra `16E(V₀ − E)/V₀²`
([QM Chapter 6](../quantum-mechanics/THEORY.md#chapter-6--scattering-in-one-dimension-steps-barriers-and-tunneling)).

**Gamow's alpha decay.** Gamow (1928) modelled an alpha particle in the
nucleus as hitting the Coulomb barrier `V = 2Ze²/r` (`Z` of the daughter)
outside the radius `R`. The outer turning point is `b = 2Ze²/Q`, and the
integral is elementary:

    2G = (2√(2μQ)/ħ) b [arccos√x − √(x(1 − x))],   x = R/b.

For `R ≪ b` the leading term is `2G₀ = 2π(2Ze²)/(ħv) = 4πZα c/v`, with
`v = √(2Q/μ)`. Then

    log₁₀ t½ ≈ 2G/ln 10 + const ≈ [4πα√(μc²/2)/ln 10] Z/√Q + const,

which is the Geiger–Nuttall law: the logarithm of the half-life is linear
in `Z/√Q`. A preformed alpha hitting the wall `v/(2R)` times a second gives
`t½ = ln 2 · (2R/v) e^{2G}`.

**Double-well splitting.** In a symmetric double well, tunneling splits
each pair of levels. The textbook WKB result is `ΔE = (ħω/π)e^{−θ}`, with
`θ = (1/ħ)∫|p|dx` between the inner turning points at `E = ħω/2` (Landau and
Lifshitz 1977). The instanton method treats the tunneling path as a
classical motion in imaginary time (see [Chapter 8](#chapter-8--path-integrals-in-quantum-mechanics)
and the instantons of
[QFD Chapter 11](../quantum-field-dynamics/THEORY.md#chapter-11--anomalies-instantons-and-topology)).
For `V = (x² − a²)²/(8a²)`, with `ω = 1` at the minima (`ħ = m = 1`), it gives

    ΔE = 2ħω √(mωd²/(πħ)) e^{−S₀/ħ} [1 − 71ħ/(72S₀) + …] = (4a/√π) e^{−2a²/3} […],

with `d = 2a` and `S₀ = ∫√(2mV)dx = 2a²/3` (Zinn-Justin 2002).

**Where it fails.** WKB fails near turning points and at low `n`. For the
quartic ground state it is 18% low. The `½` matters: without it every
oscillator level is off by `ħω/2`. The textbook splitting formula is worse.
It treats the harmonic bottom of each well semiclassically, where it is
not, and stays off by a factor `√(e/π) ≈ 0.93` even as `S₀ → ∞` (Garg 2000).

### Worked examples

Bohr–Sommerfeld is solved numerically (`bohr_sommerfeld_energies`):
brentq on `∮p dx − 2π(n + ½)`, with the action computed by Gauss–Legendre
after `x = (a+b)/2 + (b−a)/2·sin φ`, which smooths the square-root endpoints.
The exact levels come from the finite-difference Hamiltonian on two grids,
Richardson-extrapolated (`grid_energies`). Units `ħ = m = 1`:

```text
V = x^2/2 (hbar = m = omega = 1): Bohr-Sommerfeld E_0..E_5 = 0.5000000000 1.5000000000 2.5000000000 ...
  [PASS] oscillator: oint p dx = 2 pi (n + 1/2) gives n + 1/2 exactly (1e-12)
V = x^4: exact (grid, h = 0.004 and 0.002, Richardson) vs Bohr-Sommerfeld:
    n    exact          WKB            rel. error    rel. error x (n + 1/2)^2
    0      0.6679863      0.5462673   -1.822e-01    -0.0456
    1      2.3936440      2.3635614   -1.257e-02    -0.0283
    2      4.6967954      4.6705199   -5.594e-03    -0.0350
    5     13.3793366     13.3637642   -1.164e-03    -0.0352
   10     31.6594565     31.6493127   -3.204e-04    -0.0353
   20     77.2360828     77.2295847   -8.413e-05    -0.0354
  [PASS] grid E_0 = 2^(-2/3) x 1.0603620905 (ground state of p^2 + x^4): got 0.667986259, expected 0.6679862592 (tol 2e-08)
  [PASS] numerical Bohr-Sommerfeld = closed form [pi(n + 1/2)/(2 sqrt2 I)]^(4/3) (1e-11)
  [PASS] relative error falls like (n + 1/2)^-2: scaled error n = 20 vs n = 10: got 1.001, expected 1 (tol 0.01)
```

The last column settles near −0.035: the relative error falls like
`(n + ½)⁻²`, and by `n = 20` it is below 10⁻⁴. Next, the double well, where
the exact splitting is the difference of the two lowest eigenvalues:

```text
double well V = (x^2 - a^2)^2/(8a^2), omega = 1: splitting E_1 - E_0
    a    S_0      exact          instanton      naive WKB      exact/instanton
   2.0   2.667   1.729462e-01   3.136147e-01     (E = top)    0.5515
   3.0   6.000   1.354598e-02   1.678183e-02   1.643263e-02   0.8072
   4.0  10.667   1.895469e-04   2.104120e-04   2.025766e-04   0.9008
   5.0  16.667   6.117438e-07   6.519491e-07   6.217445e-07   0.9383
  [PASS] a = 5: exact/instanton = 1 - 71/(72 S_0) + O(S_0^-2): got 0.938331, expected 0.9408333333 (tol 0.005)
  a = 40 (S_0 = 1066.7): naive WKB / instanton = 0.93099; sqrt(e/pi) = 0.93019
  [PASS] the textbook WKB prefactor is off by sqrt(e/pi) as S_0 -> infinity: got 0.93099, expected 0.9301913671 (tol 0.001)
```

The instanton result approaches the exact one as `S₀` grows, at the rate
its `71/(72S₀)` correction predicts. At `a = 2` the energy `ħω/2` equals the
barrier top `a²/8`, so there is no forbidden region and the naive WKB
formula does not apply (`double_well_splitting_wkb` raises). From `a = 3`
on, at the sampled `a`, it is closer than the instanton result, but only
because its prefactor error offsets part of that correction. Its ratio to the instanton result tends to `√(e/π)`, so for
deep barriers it is 7% too small. Last, alpha decay in MeV
and fm. The radius is `R = 1.2(A_d^{1/3} + 4^{1/3})` fm, and the half-lives
and `Q` values are measured ones:

```text
alpha decay, R = 1.2 (A_d^(1/3) + 4^(1/3)) fm, assault rate v/(2R):
  nucleus   Q/MeV   Z_d/sqrt(Q)   2G/ln10   log10 t1/2: model   measured
  Th-232    4.082     43.556      38.70        +17.65         +17.65
  U-238     4.270     43.554      38.21        +17.16         +17.15
  [PASS] U-238: 2G closed form = Gauss-Legendre barrier integral: got 87.975343, expected 87.97534266 (tol 1e-06)
  Ra-226    4.871     38.966      31.60        +10.51         +10.70
  Po-210    5.407     35.264      26.58         +5.47          +7.08
  Rn-222    5.590     35.528      26.42         +5.30          +5.52
  Po-214    7.833     29.299      16.94         -4.26          -3.78
  measured half-lives span 21.4 decades; model - measured within -1.61 .. +0.01
  without Po-210 (N = 126): |model - measured| <= 0.47
  [PASS] one Gamow factor spans 21 decades of half-life: five within 0.5 decade, Po-210 within 1.7
```

The six half-lives range from 164 µs to 1.4 × 10¹⁰ years, and one
formula with no fitted parameter follows five of them to within half a
decade, Th-232 and U-238 almost exactly. The outlier is Po-210, which lives
1.6 decades longer than predicted: it has exactly 126 neutrons, a closed
shell, and the model's assumption that an alpha particle is preformed with
probability one fails there. Po-210 and Po-214, the same element, differ in
`Q` by 45% and in half-life by eleven decades: the exponential sensitivity
that puzzled experimenters before Gamow.

### Exercises

1. For `V = Fx` (`ħ = m = F = 1`), find where `|dƛ/dx| = 1`, and compare with the
   Airy length `ℓ`.
2. Show that radial Bohr–Sommerfeld with Langer's `(l + ½)²` gives the
   exact hydrogen energies `−1/(2n²)` hartree, `n = n_r + l + 1`.
3. For `H = p²/2 + x⁴`, evaluate `I` and the WKB constant `c` in
   `E_n ≈ c(n + ½)^{4/3}`. What is the relative error at `n = 0`?
4. Show that Bohr–Sommerfeld is exact for the Morse potential
   `V = D(1 − e^{−x})²`, `E_n = ω(n + ½) − ω²(n + ½)²/(4D)`, `ω = √(2D)`
   (`ħ = m = 1`). How many bound states does `D = 10` have?
5. A particle bounces on a hard floor in gravity, `V = mgx` for `x > 0`. Find
   the WKB levels with the correct Maslov index and compare with the
   exact Airy-zero levels.
6. Derive the Geiger–Nuttall slope `d(2G/ln 10)/d(Z/√Q)` from the leading
   Gamow term, for `μc²` of a daughter with `A_d = 218`.
7. For the double well with `a = 3`, evaluate the instanton splitting with
   and without its first correction, and compare with the exact value.

<details><summary>Answers</summary>

1. `p = √(2|x|)` in the allowed region, so `|dƛ/dx| = 1/(2|x|)^{3/2}`, which
   equals 1 at **|x| = ½**. The Airy length is `(½)^{1/3}` = **0.7937**.
   WKB therefore fails within about one `ℓ` of the turning point, the region
   the Airy function bridges.
2. With `V_eff = −1/r + (l + ½)²/(2r²)`, the radial action is the standard
   integral `∫_{r₁}^{r₂} √(2E + 2/r − (l + ½)²/r²) dr`
   `= π[1/√(−2E) − (l + ½)]`. Setting it equal to `π(n_r + ½)` gives
   `1/√(−2E) = n_r + l + 1`, so `E = −1/(2n²)`. The numerical solver
   reproduces this to 10⁻¹⁰ for `n_r, l ≤ 2`. With `l(l+1)` instead, every
   level is shifted.
3. `I` = **0.87402**, and `c = [π/(2√2 I)]^{4/3}` = **1.37651**. At `n = 0`, WKB
   gives 0.5463 against the exact 0.6680, an error of **−18.2%**. The
   ground-state wave function spans less than one wavelength, so there is
   no semiclassical region.
4. With `y = e^{−x}`, the action integral is elementary, and
   `∮p dx = 2π[√(2D) − √(2(D − E))]`. Setting this to `2π(n + ½)` and solving
   for `E` gives exactly the quoted `E_n`, as the numerical solver confirms to
   10⁻¹⁰. For `D = 10` the levels
   are **2.1111, 5.5832, 8.0553, 9.5275**. Bound levels need `n + ½ < √(2D)`,
   that is `n < 3.97`: **four** states. The grid's fifth level lies above `D`.
5. The floor is a hard wall (`½`) and the top a smooth turning point (`¼`), so
   `∮p dx = 2πħ(n − ¼)`, `n = 1, 2, …`. With `b = E/(mg)`,
   `∮p dx = (4/3)√(2m) E^{3/2}/(mg)`, so
   `E_n = (ħ²mg²/2)^{1/3} [3π(n − ¼)/2]^{2/3}`. The exact levels are
   `−a_n (ħ²mg²/2)^{1/3}`, with `a_n` the Airy zeros. In units of
   `(ħ²mg²/2)^{1/3}`: exact **2.3381**, WKB **2.3203**, error **−0.76%** at
   `n = 1`, and less above.
6. `2G₀ = 4πZαc/v` with `v = c√(2Q/μc²)`, so `2G₀/ln 10 = [4πα√(μc²/2)/ln 10] Z/√Q`.
   With `μc² = 4 × 218 × 931.494/222 = 3658.8` MeV the slope is
   **1.703 MeV^{1/2}**. A finite difference of the full Gamow exponent with
   `R → 0` agrees.
7. `S₀ = 6`, and the instanton gives `(12/√π)e^{−6}` = **0.016782**. With
   `(1 − 71/432)` it gives **0.01402**, against the exact **0.01355**: the
   correction removes most of the 24% error, and what remains (3.5%) is
   `O(S₀⁻²)`.

```text
  --- exercise answers
  1. |d lambda-bar/dx| = 1 at |x| = 0.5 (Airy length (hbar^2/2mF)^(1/3) = 0.7937)
  [PASS] 1. |d lambda-bar/dx| = 1 at |x| = 1/2: got 1, expected 1 (tol 1e-15)
  [PASS] 1. Airy length 0.7937: got 0.793700526, expected 0.7937 (tol 5e-05)
  2. Langer (l + 1/2)^2, n_r = 0..2, l = 0..2: max |E_BS + 1/(2n^2)| below 1e-10 hartree
  [PASS] 2. radial Bohr-Sommerfeld with Langer's l(l+1) -> (l+1/2)^2 is exact for hydrogen
  3. I = int_0^1 sqrt(1 - u^4) du = 0.87402, E_n ~ 1.37651 (n + 1/2)^(4/3); n = 0: 0.5463 vs 0.6680 (-18.2%)
  [PASS] 3. I = Gamma(1/4)^2/(6 sqrt(2 pi)) = 0.87402: got 0.8740191848, expected 0.8740191848 (tol 1e-14)
  [PASS] 3. c = 1.37651: got 1.376507403, expected 1.37651 (tol 5e-06)
  [PASS] 3. n = 0 relative error -18.2%: got -0.1822, expected -0.182 (tol 0.0005)
  4. Morse D = 10, a = 1: E_n = 2.1111, 5.5832, 8.0553, 9.5275; bound states n < sqrt(2D) - 1/2 = 3.972; grid E_4 = 10.002 > D
  [PASS] 4. Bohr-Sommerfeld = omega(n + 1/2) - omega^2 (n + 1/2)^2/(4D) (1e-10)
  [PASS] 4. grid eigenvalues agree (1e-6)
  [PASS] 4. four bound states: the grid's fifth level lies above D
  5. bouncer, units (hbar^2 m g^2/2)^(1/3): exact 2.3381, 4.0879, 5.5206; WKB n - 1/4: 2.3203, 4.0818, 5.5172; n = 1 error -0.76%
  [PASS] 5. n = 1: Airy zero 2.3381: got 2.33810741, expected 2.3381 (tol 5e-05)
  [PASS] 5. n = 1: WKB 2.3203: got 2.320250795, expected 2.3203 (tol 5e-05)
  [PASS] 5. n = 1 relative error -0.76%: got -0.00764, expected -0.0076 (tol 5e-05)
  6. R -> 0: d(2G/ln10)/d(Z_d/sqrt Q) = 1.7034 MeV^(1/2) (4 pi alpha sqrt(mu c^2/2)/ln10 = 1.7034, mu c^2 = 3658.8 MeV)
  [PASS] 6. slope 1.703: got 1.7034, expected 1.703398627 (tol 1e-05)
  [PASS] 6. slope = 1.703: got 1.703398627, expected 1.703 (tol 0.0005)
  7. a = 3: exact 0.01355, instanton 0.01678, with (1 - 71/(72 S_0)): 0.01402
  [PASS] 7. instanton (4a/sqrt pi) e^{-2a^2/3} = 0.016782: got 0.0167818339, expected 0.016782 (tol 5e-07)
  [PASS] 7. corrected 0.014024 within 4% of exact: got 1.035, expected 1 (tol 0.04)
```
</details>

### Test sketch

```python
ho = aqm.bohr_sommerfeld_energies(lambda x: 0.5 * x**2, 6, 0.0, -20, 20)
assert np.allclose(ho, np.arange(6) + 0.5, atol=1e-12)
assert abs(aqm.grid_energies(lambda x: x**4, 12.0, 3000, 1)[0] - 0.6679862592) < 2e-8
assert abs(aqm.gamow_exponent(2, 90, 4.270, 1.2 * (234**(1/3) + 4**(1/3)), 4 * 234 * 931.494 / 238)
           - 87.975343) < 1e-5
assert abs(aqm.double_well_splitting_instanton(3.0) - 0.016782) < 1e-6
```

---

## Chapter 8 — Path Integrals in Quantum Mechanics

### Theory

**Time slicing.** The propagator `K(x_b, t; x_a, 0) = ⟨x_b|e^{−iHt/ħ}|x_a⟩`
evolves any state, `ψ(x_b, t) = ∫K ψ(x_a, 0) dx_a`. Split `t` into `N` slices
of `ε = t/N` and insert `N − 1` complete sets of position states. Factorize
each slice symmetrically, `e^{−iεH/ħ} = e^{−iεV/2ħ} e^{−iεT/ħ} e^{−iεV/2ħ}`
`+ O(ε³)`, and use `⟨y|e^{−iεT/ħ}|x⟩ = √(m/(2πiħε)) e^{im(y−x)²/(2ħε)}`. Then

    K = lim_{N→∞} (m/(2πiħε))^{N/2} ∫dx₁ ⋯ dx_{N−1} exp{(i/ħ) Σ_k [m(x_{k+1} − x_k)²/(2ε) − ε(V(x_k) + V(x_{k+1}))/2]}.

The exponent is the action of a polygonal path, so `K = ∫Dx e^{iS[x]/ħ}`:
a sum over all paths, each weighted by a phase (Feynman 1948; Feynman and
Hibbs 1965).

**The free particle.** Gaussian kernels compose exactly:
`∫K₀(x_b, y; t − s) K₀(y, x_a; s) dy = K₀(x_b, x_a; t)`. The `N`-slice
integral therefore equals `K₀ = √(m/(2πiħt)) e^{im(x_b − x_a)²/(2ħt)}` for
every `N`.

**The oscillator.** For a quadratic Lagrangian, write `x = x_cl + η`. The
action is then `S_cl` plus a functional of `η` alone, with `η(0) = η(t) = 0`,
so `K = A(t) e^{iS_cl/ħ}`. For `V = mω²x²/2` this gives Mehler's kernel,

    K = √(mω/(2πiħ sin ωt)) exp{(imω/(2ħ sin ωt))[(x_a² + x_b²) cos ωt − 2x_a x_b]}.

The prefactor is the Van Vleck determinant, `|A|² = |∂²S_cl/∂x_a∂x_b|/(2πħ)`.
At `ωt = π` every path from `x_a` refocuses at `−x_a`: a caustic. Past it the
kernel gains a factor `e^{−iπ/2}` for each focal point (the Maslov index
`ν = ⌊ωt/π⌋`), the same phase as at the turning points of
[Chapter 7](#chapter-7--the-wkb-approximation-and-semiclassical-physics).

The time-sliced kernel can be evaluated exactly. Each symmetric slice is
itself the Mehler kernel of a lattice oscillator, with
`cos(ω̃ε) = 1 − ω²ε²/2` and mass `M = m sin(ω̃ε)/(ω̃ε)`. Composing `N` of them
gives `K_N = K_Mehler(ω̃, M; t)`. Since `ω̃ = ω(1 + ω²ε²/24 + …)`, the error of
the sliced path integral is `O(ε²)`.

**Imaginary time.** Put `t = −iτ`. Then `e^{−iHt/ħ}` becomes `e^{−Hτ/ħ}`, and
the weight becomes `e^{−S_E/ħ}` with the Euclidean action
`S_E = ∫[mẋ²/2 + V(x)]dτ`. This is positive, so the integral is real and
convergent: the Feynman–Kac formula. Closing the paths, `x(0) = x(βħ)`,
gives the partition function, from which the ground state follows:

    Z(β) = Tr e^{−βH} = ∮Dx e^{−S_E/ħ} = Σ_n e^{−βE_n},   E₀ = −lim_{β→∞} (1/β) ln Z.

On a lattice of spacing `Δτ` one slice is the transfer matrix

    T(x, y) = √(m/(2πħΔτ)) exp{−[m(x − y)²/(2Δτ) + Δτ(V(x) + V(y))/2]/ħ},

so `Z = Tr Tᴺ` and `E₀ = −(ħ/Δτ) ln λ_max` (Creutz and Freedman 1981). For
the oscillator, `T` is an exact Euclidean Mehler kernel with
`cosh(ω̃Δτ) = 1 + ω²Δτ²/2`, hence

    E₀(Δτ) = (ħ/(2Δτ)) arccosh(1 + ω²Δτ²/2) = ħω/2 − ħω³Δτ²/48 + O(Δτ⁴).

This is lattice field theory in one dimension, the starting point of
[QFD Chapter 1](../quantum-field-dynamics/THEORY.md#chapter-1--path-integrals-for-fields)
and of the statistical-mechanics dictionary of
[QFD Chapter 2](../quantum-field-dynamics/THEORY.md#chapter-2--euclidean-field-theory-and-statistical-mechanics).

**Stationary phase.** As `ħ → 0` the phase `e^{iS/ħ}` oscillates wildly
except near paths with `δS = 0`. The classical paths dominate, and
`K ≈ Σ_cl |A| e^{iS_cl/ħ − iπ/4 − iπν/2}`: the semiclassical (Van Vleck)
propagator, of which WKB is the fixed-energy form. For quadratic
Lagrangians it is exact.

**Where it fails.** First, `Dx` is not a measure. No countably additive
measure realizes the oscillating "Feynman measure" (Cameron 1960). The
real-time path integral is defined as the limit of its finite-dimensional
slices, while the Euclidean one is a genuine Wiener integral. Second,
discretization matters. Typical paths are rough, with `Δx ~ √(ħε/m)`, so
`(Δx)²` is `O(ε)` and terms quadratic in `Δx` survive the limit. A vector
potential term `qA·ẋ` must be evaluated at the midpoint of each slice. At
the prepoint, `λxΔx = λx̄Δx − λ(Δx)²/2`, and the extra piece leaves an `O(1)`
error (Exercise 6; Schulman 1981).

### Worked examples

Units `ħ = m = ω = 1`. The module composes the slices in closed form
(`time_sliced_kernel`): each intermediate Fresnel integral is done
exactly, with the principal square root, so no grid enters. First the
free particle, then the oscillator at `t = 1` against Mehler's kernel and
against the lattice oscillator's:

```text
free particle, x_a = 0.3, x_b = -0.5, t = 1 (hbar = m = 1): N-slice kernel / exact kernel - 1, N = 2..1000: max below 1e-12
  [PASS] free kernels compose exactly: K_N = K for every N (1e-12)
oscillator, omega = 1, t = 1: Mehler K = +0.38208135 -0.20773251i
     N    |K_N - K_Mehler|    ratio    |K_N - K_lattice|
    10    3.9708e-04                 below 1e-12
  [PASS] N = 10: K_N = Mehler kernel of the lattice oscillator (omega~, M) to 1e-12
    20    9.9232e-05        4.0015   below 1e-12
  [PASS] N = 20: K_N = Mehler kernel of the lattice oscillator (omega~, M) to 1e-12
    40    2.4806e-05        4.0004   below 1e-12
  [PASS] N = 40: K_N = Mehler kernel of the lattice oscillator (omega~, M) to 1e-12
    80    6.2012e-06        4.0001   below 1e-12
  [PASS] N = 80: K_N = Mehler kernel of the lattice oscillator (omega~, M) to 1e-12
   160    1.5503e-06        4.0000   below 1e-12
  [PASS] N = 160: K_N = Mehler kernel of the lattice oscillator (omega~, M) to 1e-12
  [PASS] error ratio N = 80 -> 160 (O(eps^2) => 4): got 4, expected 4 (tol 0.001)
```

The sliced kernel equals the lattice oscillator's Mehler kernel to
round-off, and it approaches the true one as `ε²`, with an error ratio of
4.000. In imaginary time the transfer matrix is evaluated on a
301-point grid. The kernel is a smooth Gaussian, so the rectangle rule is
spectrally accurate, and the only error left is `Δτ`'s:

```text
Euclidean transfer matrix, V = x^2/2, grid 301 points on [-8, 8]:
   dtau    E_0 = -ln(lambda_0)/dtau   arccosh(1 + dtau^2/2)/(2 dtau)   E_0 - 1/2    ratio
   0.40   0.4967252759               0.4967252759                   -3.2747e-03
  [PASS] dtau = 0.4: E_0 = lattice-oscillator closed form: got 0.4967252759, expected 0.4967252759 (tol 2e-10)
   0.20   0.4991703945               0.4991703945                   -8.2961e-04   3.9473
  [PASS] dtau = 0.2: E_0 = lattice-oscillator closed form: got 0.4991703945, expected 0.4991703945 (tol 2e-10)
   0.10   0.4997919007               0.4997919007                   -2.0810e-04   3.9866
  [PASS] dtau = 0.1: E_0 = lattice-oscillator closed form: got 0.4997919007, expected 0.4997919007 (tol 2e-10)
   0.05   0.4999479313               0.4999479313                   -5.2069e-05   3.9966
  [PASS] dtau = 0.05: E_0 = lattice-oscillator closed form: got 0.4999479313, expected 0.4999479313 (tol 2e-10)
  [PASS] dtau = 0.05: E_0 - 1/2 = -dtau^2/48 + O(dtau^4): got -5.2069e-05, expected -5.208333333e-05 (tol 5e-08)
  [PASS] error ratio dtau 0.1 -> 0.05 (O(dtau^2) => 4): got 3.997, expected 4 (tol 0.01)
```

The lowest eigenvalue of the transfer matrix gives the lattice
oscillator's `E₀(Δτ)` to ten digits. Its distance from `½` is the
`−Δτ²/48` of the expansion. The Euclidean computation is a matrix power
of positive numbers. On a grid, the real-time one would have to resolve
oscillations of wavelength `2πħε/(m|Δx|)` in `Δx`.

### Exercises

1. Find the classical action of the oscillator path from `x_a = 0` at `t = 0`
   to `x_b = 1` at `t = 1` (`ħ = m = ω = 1`). Check it by integrating the
   Lagrangian along the path.
2. Verify the Van Vleck formula for Mehler's kernel at t = 1:
   `|K|² = |∂²S_cl/∂x_a∂x_b|/(2πħ)`.
3. Show that `e^{−iHπ/ω} = −iP` for the oscillator, with `P` the parity, so
   `ψ(x, π/ω) = −iψ(−x)`. Confirm that the sliced kernel at `ωt = 4` carries
   the Maslov factor `e^{−iπ/2}`.
4. Compute `Z(β)` and `⟨E⟩` for the oscillator at `β = 2` (`ħω = 1`), and compare
   `Tr Tᴺ` at `Δτ = 0.01`.
5. Evaluate `E₀(Δτ)` for the lattice oscillator at `Δτ = 0.5`, exactly and
   from the `Δτ²` expansion.
6. In one dimension `A(x) = λx` is a pure gauge. Show that the midpoint
   rule gives the exact kernel `e^{iλ(x_b² − x_a²)/2}K₀`, while the prepoint
   rule multiplies its modulus by `(1 − λε)^{−(N−1)/2} → e^{λt/2}`. Evaluate
   both at `λ = t = 1` and `N = 1000`.
7. Show that `K_E(x, x; β)/Z(β) → |ψ₀(x)|²` as `β → ∞`. For the oscillator at
   `x = 0`, find the ratio at `β = 10` in closed form and from a transfer
   matrix.

<details><summary>Answers</summary>

1. `x_cl(s) = sin s/sin 1`. Integrating by parts and using `ẍ = −x`,
   `S = ∫(ẋ²/2 − x²/2)ds = [xẋ/2]₀¹ = cos 1/(2 sin 1) = cot(1)/2`
   = **0.32105**. The trapezoid rule along `x_cl` agrees to 10⁻⁸.
2. `S_cl = [(x_a² + x_b²) cos t − 2x_a x_b]/(2 sin t)`, so
   `∂²S_cl/∂x_a∂x_b = −1/sin 1` = **−1.18840** (finite differences agree).
   Then `|K|² = 1/(2π sin 1)` = **0.18914**, which is `|S_ab|/(2π)`, as Van
   Vleck requires.
3. `e^{−iHπ}` multiplies `|n⟩` by `e^{−iπ(n + ½)} = −i(−1)ⁿ`, and `(−1)ⁿ` is the
   parity of `|n⟩`. So `e^{−iHπ} = −iP`. On a grid (800 points, `evolve`), an
   arbitrary packet returns with overlap **1.00000** with `−iψ(−x)` and phase
   **−0.4996π**, where the residue is the grid's `O(h²)` level error. At
   `t = 4`, the sliced kernel passes through a negative quadratic coefficient
   as `ωt` crosses `π`. The principal square root then turns `e^{+iπ/4}` into
   `e^{−iπ/4}`, and `K_N` agrees with the `ν = 1` Mehler kernel to 6 × 10⁻⁶.
4. `Z = Σe^{−β(n+½)} = 1/(2 sinh(β/2))` = **0.42546**, and
   `⟨E⟩ = −∂ ln Z/∂β = ½ coth(β/2)` = **0.65652**. `Tr T²⁰⁰` is exactly
   `1/(2 sinh(βω̃/2))` of the lattice oscillator, 0.4254614, which differs
   from `Z` by `O(Δτ²)`.
5. `arccosh(1.125)` = **0.49493** = `E₀(0.5)`, against `½ − 0.25/48 = 0.494792`
   from the expansion. The `Δτ⁴` term is visible at this coarse spacing. The
   transfer matrix agrees with the closed form to 10⁻⁸.
6. Midpoint: `λx̄(y − x) = λ(y² − x²)/2` exactly, a total difference, so
   the phases telescope to `e^{iλ(x_b² − x_a²)/2}`. Prepoint:
   `λx(y − x) = λ(y² − x²)/2 − λ(y − x)²/2`. Each slice is then a free slice
   of mass `1 − λε` with the normalization of mass 1, and composing gives
   `(1 − λε)^{−N/2}` times the free kernel of mass `1 − λε`, whose modulus is
   `√(1 − λε)` times `K₀`'s. At `N = 1000` the ratio is **1.64831**, and the
   limit is `e^{1/2}` = **1.64872**. The prepoint error does not vanish as
   `ε → 0`.
7. `K_E(x, x; β) = Σe^{−βE_n}|ψ_n(x)|²` and `Z = Σe^{−βE_n}`, so the ratio
   tends to `|ψ₀(x)|²`. For the oscillator,
   `K_E(0, 0; β) = 1/√(2π sinh β)`, and the ratio is
   `2 sinh(β/2)/√(2π sinh β) = √(tanh(β/2)/π)` = **0.564164** at `β = 10`. The
   transfer matrix at `Δτ = 0.025` gives 0.564186. The limit is
   `1/√π` = **0.564190**.

```text
  --- exercise answers
  1. S_cl(x_a = 0, x_b = 1, t = 1) = cot(1)/2 = 0.32105; trapezoid along x_cl(t): 0.32105
  [PASS] 1. S_cl = cos 1/(2 sin 1) = 0.32105: got 0.321046308, expected 0.32105 (tol 5e-06)
  [PASS] 1. quadrature of L along the classical path: got 0.3210463, expected 0.321046308 (tol 1e-08)
  2. d^2 S/dx_a dx_b = -1.18840 = -1/sin 1; |K|^2 = 0.18914, |S_ab|/(2 pi) = 0.18914
  [PASS] 2. -1/sin(1) by finite differences: got -1.1884, expected -1.188395106 (tol 1e-05)
  [PASS] 2. |K|^2 = omega/(2 pi sin omega t) = 0.18914: got 0.1891389554, expected 0.18914 (tol 5e-06)
  [PASS] 2. Van Vleck |S_ab|/(2 pi hbar) = |K|^2: got 0.189139, expected 0.1891389554 (tol 1e-05)
  3. t = 4 > pi: |K_N - K_Mehler(nu = 1)| = 6.2e-06 (N = 400); psi(x, pi) vs psi(-x): overlap 1.00000, phase -0.4996 pi
  [PASS] 3. the sliced product carries the extra e^{-i pi/2} past t = pi (1e-4)
  [PASS] 3. psi(x, pi) = -i psi(-x): phase -pi/2: got -0.4996, expected -0.5 (tol 0.001)
  [PASS] 3. overlap |<-i psi(-x)|psi(pi)>| = 1: got 1, expected 1 (tol 0.001)
  4. beta = 2: Z = 1/(2 sinh 1) = 0.42546, Tr T^200 = 0.42546; <E> = coth(1)/2 = 0.65652
  [PASS] 4. Z = sum over levels: got 0.4254590641, expected 0.4254590641 (tol 1e-15)
  [PASS] 4. Tr T^200 = 1/(2 sinh(beta omega~/2)), the lattice oscillator: got 0.425461392, expected 0.4254613918 (tol 1e-08)
  [PASS] 4. ... = Z to O(dtau^2) (dtau = 0.01): got 0.4254614, expected 0.4254590641 (tol 1e-05)
  [PASS] 4. <E> = 0.65652: got 0.6565176427, expected 0.65652 (tol 5e-06)
  5. dtau = 0.5: E_0 = 0.49493, arccosh(1.125)/1 = 0.49493, 1/2 - dtau^2/48 = 0.494792
  [PASS] 5. transfer matrix = arccosh(1 + dtau^2/2)/(2 dtau): got 0.494932923, expected 0.4949329231 (tol 1e-08)
  [PASS] 5. E_0(0.5) = 0.49493: got 0.4949329231, expected 0.49493 (tol 5e-06)
  6. lambda = 1, t = 1, N = 1000: |K_mid/K - 1| = below 1e-10; |K_pre/K| = 1.64831 ((1 - eps)^(-(N-1)/2) = 1.64831, e^(1/2) = 1.64872)
  [PASS] 6. midpoint rule = gauge phase x free kernel (1e-10)
  [PASS] 6. prepoint factor (1 - lambda eps)^(-(N-1)/2): got 1.648309, expected 1.648309004 (tol 1e-08)
  [PASS] 6. -> e^(lambda t/2) = 1.64872: got 1.648721271, expected 1.64872 (tol 5e-06)
  7. beta = 10: K_E(0, 0)/Z = 0.564164 = sqrt(tanh 5/pi); transfer matrix 0.564186; beta -> inf: 1/sqrt(pi) = 0.564190
  [PASS] 7. K_E(0,0;beta)/Z = sqrt(tanh(beta/2)/pi): got 0.56416397, expected 0.56416397 (tol 1e-13)
  [PASS] 7. transfer matrix (dtau = 0.025) agrees to O(dtau^2): got 0.564186, expected 0.56416397 (tol 5e-05)
  [PASS] 7. 1/sqrt(pi) = 0.564190: got 0.5641895835, expected 0.56419 (tol 5e-07)
```
</details>

### Test sketch

```python
assert abs(aqm.time_sliced_kernel(-0.5, 0.3, 1.0, 100) / aqm.free_propagator(-0.5, 0.3, 1.0) - 1) < 1e-12
e = [abs(aqm.time_sliced_kernel(-0.5, 0.3, 1.0, n, omega=1.0) - aqm.mehler_kernel(-0.5, 0.3, 1.0))
     for n in (80, 160)]
assert abs(e[0] / e[1] - 4) < 1e-3
_, en = aqm.transfer_matrix_spectrum(lambda x: 0.5 * x**2, 0.1, k=1)
assert abs(en[0] - np.arccosh(1.005) / 0.2) < 1e-11
```

---

## Chapter 9 — Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects

### Theory

The Bohr levels `E_n = −Z²Ry/n²`, `Ry = α²mc²/2 = 13.606 eV`, are the
first term of an expansion in `Zα`
([quantum-mechanics, Chapter 10](../quantum-mechanics/THEORY.md#chapter-10--the-hydrogen-atom)).
The next terms form a hierarchy:

| Effect | Size | Origin |
|---|---|---|
| fine structure | `(Zα)⁴mc²` | relativity and spin |
| Lamb shift | `α(Zα)⁴mc² ln(1/α²)` | the quantized radiation field |
| hyperfine structure | `α(Zα)³mc² · g_p m/M` | the nuclear magnetic moment |

Each is first-order perturbation theory
([quantum-mechanics, Chapter 11](../quantum-mechanics/THEORY.md#chapter-11--approximation-methods-perturbation-theory-and-the-variational-principle))
in the basis that diagonalizes it. Energies are in eV and fields in SI;
the Stark parts use atomic units (`ħ = m = e = 4πε₀ = 1`).

**Three corrections of order α².** Expanding
`√(p²c² + m²c⁴)` and the Dirac equation
([Chapter 12](#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac))
to order `v²/c²` gives:

    H_rel = −p⁴/(8m³c²)                                ⟨⟩ = −(E_n²/2mc²)[4n/(l+½) − 3]
    H_SO  = (1/2m²c²)(1/r)(dV/dr) L·S                    ⟨⟩ = (E_n²/mc²) n[j(j+1) − l(l+1) − ¾]/[l(l+½)(l+1)]
    H_D   = (πħ²/2m²c²)(Ze²/4πε₀) δ³(r)                  ⟨⟩ = (E_n²/mc²) 2n δ_l0

The ½ in `H_SO` is Thomas precession: the electron's rest frame rotates.
The expectation values come from `⟨1/r⟩`, `⟨1/r²⟩`, `⟨1/r³⟩` and
`|ψ(0)|² = Z³/(πn³a₀³)`. Their sum depends on `j` alone:

    E_nj = E_n [1 + (Z²α²/n²)(n/(j+½) − ¾)].

For `l = 0` the spin–orbit term vanishes and the Darwin term takes its
place. The Darwin term comes from the electron's position being smeared
over a Compton wavelength `ħ/mc`. `L·S` is diagonal in `|l s j m_j⟩`,
so the coupled basis
([Chapter 3](#chapter-3--adding-angular-momenta-clebschgordan-and-wignereckart))
is the right zeroth-order basis.

**Zeeman effect.** A field `B ẑ` adds `μ_B B(L_z + g_s S_z)/ħ`, with
`g_s = 2` (Chapter 12 derives it). In weak fields (`μ_B B` much smaller
than the fine-structure splitting) `j` stays a good quantum number. The
Wigner–Eckart projection theorem then gives `ΔE = g_J μ_B B m_j`, with

    g_J = 1 + [j(j+1) + s(s+1) − l(l+1)] / [2j(j+1)]

(the anomalous Zeeman effect). In strong fields (Paschen–Back)
`m_l` and `m_s` become good quantum numbers, and
`ΔE = μ_B B(m_l + 2m_s)`. The crossover is at `B* = ΔE_fs/μ_B`. Between
the limits one diagonalizes `ξ L·S + μ_B B(L_z + 2S_z)` exactly. It is a
6×6 matrix for a p level, and it splits into blocks of fixed
`m_j = m_l + m_s`.

**Stark effect.** An electric field adds `eℰz`. Parity kills the
first-order shift of any nondegenerate level. The ground state shifts
only quadratically, `ΔE = −½α_d ℰ²`, with polarizability
`α_d = 9/2 a₀³` (in units of `4πε₀`). This exact value comes from
Dalgarno–Lewis: `ψ₁ = −(r + r²/2) cos θ ψ₀` solves the first-order
equation in closed form. For `n = 2`, `2s` and `2p₀` are degenerate and
have opposite parity, so `⟨2s|z|2p₀⟩ = −3a₀` mixes them. The levels then
shift linearly, by `±3eℰa₀`.

**Hyperfine structure and the 21 cm line.** The proton moment
`μ_p = g_p μ_N I/ħ`, with `g_p = 5.5857`, couples to the electron spin.
In an `s` state only the Fermi contact term survives:
`H = (2μ₀/3) g_e μ_B g_p μ_N (S·I/ħ²) δ³(r)`. The total spin
`F = 0, 1` diagonalizes it, and the splitting is

    ΔE = (4/3) g_p (m_e/m_p) α⁴ m_e c² / n³.

The reduced mass multiplies this by `(1 + m_e/m_p)⁻³`. The electron's
anomalous moment `a_e` multiplies it by `1 + a_e`. The transition
`F = 1 → 0` is the 21 cm line, first seen in the Galaxy by Ewen and
Purcell (1951).

**Where the naive picture fails.** The Dirac fine-structure formula
depends on `n` and `j` only, so `2s₁/₂` and `2p₁/₂` are exactly
degenerate. Lamb and Retherford (1947) found `2s₁/₂` higher by about
1 GHz. Today's value is 1057.8 MHz. Bethe (1947) explained most of it
by the electron's interaction with the zero-point fluctuations of the
radiation field, and so began modern QED
([quantum-field-theory, Chapter 11](../quantum-field-theory/THEORY.md#chapter-11--radiative-corrections-loops-regularization-and-running-α)).

### Worked examples

**(a) The n = 2 fine structure.** `fine_structure_terms(n, l, j)`
returns the three first-order shifts in eV. `fine_structure_energy(n, j)`
returns `E_nj`. The program checks each total against
`(E_n²/2mc²)(3 − 4n/(j+½))`. It also checks `E_nj` against the exact
Dirac energy, which agrees to `O(α⁶mc²)`.

```text
  (a) n = 2 fine structure, first-order pieces in micro-eV
  2s1/2: relativistic -147.1684  spin-orbit   0.0000  Darwin 90.5652  total -56.6032
  [PASS] 2s1/2 total in units of E_2^2/mc^2: got -2.5, expected -2.5 (tol 1e-12)
  [PASS] 2s1/2 formula vs exact Dirac, O(alpha^6 mc^2) (micro-eV): got -3401479.884, expected -3401479.886 (tol 0.01)
  2p1/2: relativistic  -26.4148  spin-orbit -30.1884  Darwin  0.0000  total -56.6032
  [PASS] 2p1/2 total in units of E_2^2/mc^2: got -2.5, expected -2.5 (tol 1e-12)
  [PASS] 2p1/2 formula vs exact Dirac, O(alpha^6 mc^2) (micro-eV): got -3401479.884, expected -3401479.886 (tol 0.01)
  2p3/2: relativistic  -26.4148  spin-orbit  15.0942  Darwin  0.0000  total -11.3206
  [PASS] 2p3/2 total in units of E_2^2/mc^2: got -0.5, expected -0.5 (tol 1e-12)
  [PASS] 2p3/2 formula vs exact Dirac, O(alpha^6 mc^2) (micro-eV): got -3401434.601, expected -3401434.601 (tol 0.01)
  2p3/2 - 2p1/2: 45.2826 micro-eV = 10.9493 GHz = 0.36523 cm^-1
  [PASS] 2p splitting (GHz) = alpha^4 mc^2/32: got 10.94928377, expected 10.94928377 (tol 1e-09)
  [PASS] 2p splitting from exact Dirac (GHz): got 10.94928377, expected 10.9496482 (tol 0.002)
```

`2s₁/₂` and `2p₁/₂` reach the same total by different routes: in `2s`
the Darwin term cancels part of a large kinetic correction, in `2p₁/₂`
the kinetic and spin–orbit terms add. The `2p` splitting is
`α⁴mc²/32 = 10.949 GHz = 0.36523 cm⁻¹`. The exact Dirac value differs
by 0.36 MHz, an `O(α⁶)` effect.

**(b) From Zeeman to Paschen–Back.** `zeeman_slopes(B, ξ)` diagonalizes
the 2p Hamiltonian with `ξ = 2ΔE_fs/3`. It returns each level's `dE/dB`
by Hellmann–Feynman, `⟨L_z + 2S_z⟩`, in units of `μ_B`.

```text
  (b) 2p in a field: H = xi L.S + mu_B B (L_z + 2 S_z), slopes dE/dB in mu_B
  [PASS] B = 0: lowest level / xi (j = 1/2: L.S = -1): got -1, expected -1 (tol 1e-12)
  [PASS] B = 0: highest level / xi (j = 3/2: L.S = +1/2): got 0.5, expected 0.5 (tol 1e-12)
  weak field  (1e-6 T): -0.3333 +0.3333 -2.0000 -0.6667 +0.6667 +2.0000
  strong field (1e3 T): -2.0000 -1.0000 +0.0000 -0.0000 +1.0000 +2.0000
  [PASS] weak-field slopes = g_J m_j (4/3 for 2p3/2, 2/3 for 2p1/2)
  [PASS] strong-field slopes = m_l + 2 m_s (Paschen-Back)
  crossover field B* = dE_fs / mu_B = 0.7823 T
  [PASS] B* (T) vs alpha^4 m_e c^2/32 over e hbar/(2 m_e) in SI: got 0.7823015269, expected 0.7823015268 (tol 1e-09)
```

The weak-field slopes are `g_J m_j`: ±2, ±2/3 for `2p₃/₂` and ±1/3 for
`2p₁/₂`. The strong-field slopes are the integers `m_l + 2m_s`, with
`m_l + 2m_s = 0` twice. Near `B* = 0.7823 T` neither picture holds.

**(c) The 21 cm line from g_p and α.**

```text
  (c) the 21 cm line
  g_p = 5.5856947: bare 1421.160 MHz, reduced mass 1418.840 MHz, with a_e 1420.485 MHz; measured 1420.406 MHz
  [PASS] bare formula vs Fermi contact term in SI (MHz): got 1421.159527, expected 1421.159527 (tol 1e-06)
  [PASS] corrected vs measured 1420.405751768 MHz (rel): got 1.000056111, expected 1 (tol 0.0001)
  wavelength 21.105 cm
  [PASS] wavelength (cm) vs c / 1420.405751768 MHz: got 21.10492984, expected 21.10611405 (tol 0.01)
```

The bare formula, 1421.16 MHz, equals the Fermi contact energy
evaluated in SI (`μ₀`, `μ_B`, `μ_N`, `a₀`).
The reduced mass and `a_e` bring it to 1420.485 MHz, 56 ppm above the
measured 1420.405751768 MHz. The remainder is a sum of smaller effects
that partly cancel: the relativistic Breit correction (`+79.9 ppm` for
1s, the largest), higher-order QED, recoil and the proton's finite size.

### Exercises

1. Compute the `n = 3` fine-structure intervals `3p₁/₂–3p₃/₂` and
   `3d₃/₂–3d₅/₂` in GHz, and their ratio.
2. Show that `⟨H_rel⟩ + ⟨H_SO⟩` is independent of `l` at fixed `j`
   (for `l > 0`), and that the Darwin term extends the result to `l = 0`.
3. Find `g_J` for `2s₁/₂`, `2p₁/₂` and `2p₃/₂`. How far does the
   `2p₃/₂, m_j = 3/2` level move in 0.1 T, in GHz?
4. In the `m_j = ½` block of the 2p manifold, with `x = μ_B B/ξ`, find
   the two levels in closed form and evaluate them at `B = B*`
   (`x = 3/2`).
5. Evaluate `⟨2s|z|2p₀⟩`. What is the linear Stark splitting of `n = 2`
   at `ℰ = 10⁵ V/m`, and why is the linear regime in real hydrogen
   limited by the Lamb shift?
6. Verify `α_d = 9/2` for 1s in three ways: Dalgarno–Lewis, the sum over
   a finite-difference pseudo-spectrum, and the sum over bound `p`
   states alone. What fraction do the bound states give?
7. Predict the `2s` hyperfine frequency from the measured 21 cm line.
8. Evaluate Bethe's leading-order estimate of the 2S Lamb shift, using
   the Bethe logarithm `ln(k₀/Ry) = 2.8118`.

<details><summary>Answers</summary>

1. With `E_n = −Ry/n²`, `ΔE = (α²Ry/n³)[1/(j₁+½) − 1/(j₂+½)]`. For
   `n = 3`, `j = ½ → 3/2` gives `α²Ry/54 = 3.2442 GHz`, and
   `j = 3/2 → 5/2` gives `α²Ry/162 = 1.0814 GHz`. The ratio is exactly
   3. The `3s₁/₂` level is degenerate with `3p₁/₂`, and `3p₃/₂` with
   `3d₃/₂`.
2. Write `j = l ± ½`. Then `j(j+1) − l(l+1) − ¾` equals `l` or
   `−(l+1)`, and the spin–orbit term becomes `(E_n²/mc²) n/((l+½)(l+1))`
   or `−(E_n²/mc²) n/(l(l+½))`. Add `−(E_n²/2mc²)·4n/(l+½)` and use
   `1/(l+½) − 1/(l+1) = ½·1/((l+½)(l+1))` (and the analogous identity
   for the lower sign). Both cases collapse to
   `(E_n²/2mc²)(3 − 4n/(j+½))`. For `l = 0` there is only
   `j = ½`, and `−(E_n²/2mc²)(8n − 3) + 2n E_n²/mc²` is the same
   expression. The worked example confirms −2.5, −2.5 and −0.5 in units
   of `E_2²/mc²`.
3. From `g_J = 1 + [j(j+1) + ¾ − l(l+1)]/[2j(j+1)]`: `2s₁/₂` gives 2,
   `2p₁/₂` gives 2/3 and `2p₃/₂` gives 4/3. The `m_j = 3/2` shift is
   `(4/3)(3/2)μ_B B = 2μ_B B`, which is 2.7992 GHz at 0.1 T, since
   `μ_B/h = 13.9962 GHz/T`. This is below the 10.95 GHz fine-structure
   splitting, so the weak-field formula holds.
4. The basis is `|m_l = 1, m_s = −½⟩, |0, +½⟩`, and
   `L·S = L_zS_z + ½(L₊S₋ + L₋S₊)`. The block is
   `ξ[[−½, 1/√2], [1/√2, x]]`, with eigenvalues
   `E/ξ = (x − ½)/2 ± √(((x + ½)/2)² + ½)`. At `x = 0` this gives ½ and
   −1, the `j = 3/2` and `j = ½` levels. At `x = 3/2` it gives
   `½ ± √(3/2) = 1.724745, −0.724745`, which the program checks against
   the diagonalized 6×6 matrix.
5. The radial integral is `∫R₂₀R₂₁r³dr = −3√3 a₀` and the angular factor
   is `1/√3`, so `⟨2s|z|2p₀⟩ = −3a₀`. The degenerate pair
   `(2s ± 2p₀)/√2` shifts by `∓3eℰa₀`, which is 3.8386 GHz each way at
   `10⁵ V/m`. The linear formula assumes the Stark coupling dominates the
   fine structure as well as the Lamb shift. In the fine-structure basis
   the `2s₁/₂`–`2p₁/₂` coupling is `√3 eℰa₀`: `3eℰa₀` equals the
   1.058 GHz Lamb splitting at `2.76×10⁴ V/m`, below which the shift is
   quadratic; from there up to `2.85×10⁵ V/m`, where `3eℰa₀` reaches the
   10.95 GHz fine structure, the pair splits as `±√3 eℰa₀`; only above
   that does the full `±3eℰa₀` return.
6. *Dalgarno–Lewis:*
   `α_d = −2⟨ψ₀|zψ₁⟩ = (2/3)⟨r² + r³/2⟩ = (2/3)(3 + 15/4) = 9/2`.
   *Pseudo-spectrum:* the `l = 1` radial Hamiltonian on 2000 points in a
   30 a₀ box gives 4.5008, with an `O(h²)` error. *Bound states:* using
   `|⟨1s|r|np⟩|² = 2⁸n⁷(n−1)^{2n−5}/(n+1)^{2n+5}` (Bethe and Salpeter
   1957), which the program
   checks against quadrature for n = 2..8, `2p` alone gives 2.9596 and
   all bound `p` states give 3.6633, that is 81.4%. The other 19% comes
   from the continuum. A sum over bound states alone is a classic
   error.
7. `|ψ_ns(0)|² ∝ 1/n³`, so `f(2s) = 1420.4058/8 = 177.551 MHz`. The
   measured value is 177.557 MHz. The 34 ppm difference is mostly the
   relativistic (Breit) factor `1 + (Zα)²(…)`, which is `3/2` for 1s and
   `17/8` for 2s: their ratio adds `(5/8)α² = 33 ppm`.
8. `ΔE = (4α⁵mc²/(3π·8))[ln α⁻² − 2.8118 + 19/30] = 1039.3 MHz`. The
   19/30 is 5/6 from self-energy minus 1/5 from vacuum polarization. The
   estimate is 1.8% below the measured 1057.8 MHz. Higher orders in
   `Zα`, the reduced mass and the `2p₁/₂` shift account for the rest.
</details>

### Test sketch

```python
xi = 2 * (aqm.fine_structure_energy(2, 1.5) - aqm.fine_structure_energy(2, 0.5)) / 3   # eV
rel, so, dar = aqm.fine_structure_terms(2, 1, 0.5)
assert abs((rel + so + dar) - sum(aqm.fine_structure_terms(2, 0, 0.5))) < 1e-15
assert np.allclose(sorted(aqm.zeeman_slopes(1e-6, xi)), [-2, -2/3, -1/3, 1/3, 2/3, 2], atol=1e-3)
assert abs(aqm.hydrogen_z_matrix_element(2, 0, 2, 1) + 3) < 1e-9
assert abs(aqm.polarizability_1s_pseudospectrum()[0] - 4.5) < 2e-3
assert abs(aqm.hydrogen_hyperfine_frequency(1) / 1420.405751768e6 - 1) < 1e-4
```

---

## Chapter 10 — Open Quantum Systems and Decoherence

### Theory

A system `S` coupled to an environment `E` evolves unitarily only as a
whole. The system's own state
([Chapter 1](#chapter-1--density-operators-and-the-structure-of-quantum-theory))
is the partial trace. With `E` starting in `|e⟩`:

    ρ_S(t) = Tr_E[U(ρ_S ⊗ |e⟩⟨e|)U†] = Σ_k K_k ρ_S K_k†,   K_k = ⟨k|_E U |e⟩_E,   Σ_k K_k†K_k = I.

This is the **Kraus representation**. Every map of this form is
trace-preserving and **completely positive**: `Φ ⊗ id` maps positive
operators to positive operators, even when `S` is entangled with a
bystander. Conversely, every completely positive trace-preserving
(CPTP) map has a unitary dilation. This is Stinespring's theorem. Choi's
theorem gives a finite test: `Φ` is completely positive if and only if
its Choi matrix `J = Σ_ij |i⟩⟨j| ⊗ Φ(|i⟩⟨j|)` is positive. The transpose
is the standard counterexample. It is positive, but its Choi matrix is
the SWAP operator, which has eigenvalue −1.

**The Lindblad equation.** If the environment forgets quickly (the
Markov approximation; Breuer and Petruccione 2002), `Φ_t = e^{𝓛t}`
forms a semigroup. Write the Kraus
operators of one step `dt` as `K₀ = I − (iH + ½Σ_k γ_k L_k†L_k)dt` and
`K_k = √(γ_k dt) L_k`. Keeping first order in `dt` gives

    dρ/dt = −i[H, ρ] + Σ_k γ_k (L_k ρ L_k† − ½{L_k†L_k, ρ})       (ħ = 1).

Gorini, Kossakowski and Sudarshan (1976) and Lindblad (1976) proved the
converse: a semigroup is CPTP for all `t ≥ 0` if and only if its
generator has this form with all `γ_k ≥ 0`. The rates come from Fermi's
golden rule
([Chapter 4](#chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule)).
The module builds 𝓛 as a `d² × d²` matrix and propagates with its exact
exponential. That propagator is CPTP by construction. An RK4 step is a
polynomial in 𝓛 and only approximately so, compare
[computational-physics, Chapter 3](../computational-physics/THEORY.md#chapter-3--ode-integrators-order-symplecticity-shadow-hamiltonians).

**T₁ and T₂.** Take a qubit (`|0⟩` ground, `|1⟩` excited). Amplitude
damping, `L = σ₋` with `γ = 1/T₁`, drains the excited population as
`e^{−t/T₁}`. It damps the coherence `ρ₀₁` at only half that rate,
because just one of the two amplitudes decays. Pure dephasing,
`L = √(γ_φ/2) σ_z`, flips the sign of `ρ₀₁` at random and damps it at
`γ_φ`. Together:

    1/T₂ = 1/(2T₁) + γ_φ   ⇒   T₂ ≤ 2T₁.

**Optical Bloch equations.** A two-level atom driven at Rabi frequency
`Ω`, detuning `Δ` and decay rate `Γ` has, in the rotating frame,
`H = −Δ|1⟩⟨1| + (Ω/2)σ_x` and `L = √Γ σ₋`. The steady state has

    ρ₁₁ = (Ω²/4) / (Δ² + Ω²/2 + Γ²/4).

The atom saturates at `½` and the line is power broadened to
`Γ√(1 + 2Ω²/Γ²)` (Allen and Eberly 1975).

**Decoherence of a cat.** In a cavity with energy decay rate `γ`
(`L = √γ a`), coherent states remain coherent, `|α⟩ → |αe^{−γt/2}⟩`.
They are the pointer states. A superposition `|α⟩ + |−α⟩` loses its
interference term by the factor

    c(t) = exp[−2|α|²(1 − e^{−γt})] ≈ exp(−2|α|²γt).

The decoherence rate `2|α|²γ = γD²/2` grows as the square of the
phase-space separation `D = 2|α|`. Cat coherence therefore dies long
before the energy does, which is why macroscopic superpositions are not
seen (Zurek 2003). Brune et al. (1996) watched this happen for a
few-photon field.

**The quantum Zeno effect.** Survival starts quadratically,
`1 − (ΔH)²t²`. Interrupting a Rabi π-rotation with `N` projective
measurements leaves the state in `|0⟩` with probability

    P_N = cos^{2N}(π/2N) ≈ 1 − π²/(4N) → 1

(Misra and Sudarshan 1977). Itano et al. (1990) observed it with
trapped ions.

**Where it fails.** A generator can preserve the trace and Hermiticity
and still fail to be Lindblad. Flip the sign of a rate, or use a
non-GKLS equation such as the high-temperature Caldeira–Leggett
equation. Such a generator can drive ρ out of the positive cone and
produce "probabilities" below zero. Hermiticity and unit trace are not
enough. Positivity of all `γ_k` is the condition.

### Worked examples

**(a) T₁, T₂ and positivity.** The program fits exponentials to the
excited population and to `|ρ₀₁|`, for `T₁ = 1` and `γ_φ = 0.3`. It then
runs a random 4-level model with three random jump operators for 200
steps, and checks trace, Hermiticity and the smallest eigenvalue at
every step.

```text
  (a) T1 and T2 of a qubit: L1 = sqrt(1/T1) sigma_-, L2 = sqrt(gamma_phi/2) sigma_z
  fitted T1 = 1.000000, T2 = 1.250000  (1/T2 = 1/(2 T1) + gamma_phi)
  [PASS] T1 fit: got 1, expected 1 (tol 1e-09)
  [PASS] T2 fit vs 1/(1/(2T1) + gamma_phi) = 1.25: got 1.25, expected 1.25 (tol 1e-09)
  random 4-level model, 200 steps: max|Tr rho - 1| < 1e-12: True, min eigenvalue = 0.0025
  [PASS] trace preserved to 1e-12
  [PASS] hermiticity preserved to 1e-12
  [PASS] rho stays positive (min eigenvalue > -1e-12)
  [PASS] superoperator = direct right-hand side
```

The fit returns `T₂ = 1/(0.5 + 0.3) = 1.25` exactly. The exponential of
the superoperator keeps `Tr ρ = 1` to better than `10⁻¹²`, and ρ stays
positive.

**(b) Optical Bloch steady state.** `lindblad_steady_state` finds the
null vector of 𝓛 with `Tr ρ = 1`.

```text
  (b) driven two-level atom: steady-state excited population (Gamma = 1)
  Omega =  1.0, Delta = 0.0: rho_ee = 0.333333
  [PASS] rho_ee vs (Omega^2/4)/(Delta^2 + Omega^2/2 + Gamma^2/4): got 0.3333333333, expected 0.3333333333 (tol 1e-12)
  Omega =  1.0, Delta = 1.0: rho_ee = 0.142857
  [PASS] rho_ee vs (Omega^2/4)/(Delta^2 + Omega^2/2 + Gamma^2/4): got 0.1428571429, expected 0.1428571429 (tol 1e-12)
  Omega = 10.0, Delta = 0.0: rho_ee = 0.497512
  [PASS] rho_ee vs (Omega^2/4)/(Delta^2 + Omega^2/2 + Gamma^2/4): got 0.4975124378, expected 0.4975124378 (tol 1e-12)
  Omega =  0.1, Delta = 0.0: rho_ee = 0.009804
  [PASS] rho_ee vs (Omega^2/4)/(Delta^2 + Omega^2/2 + Gamma^2/4): got 0.009803921569, expected 0.009803921569 (tol 1e-12)
  [PASS] evolution from |0> reaches the steady state by t = 40: got 0.3333333333, expected 0.3333333333 (tol 1e-12)
```

On resonance with `Ω = Γ` the atom spends a third of its time excited.
At `Ω = 10Γ` it is within 0.5% of saturation.

**(c) A cat in a leaky cavity.** The program evolves `|α⟩ + |−α⟩` in a
24-photon Fock space with `L = a` and `γ = 1`. It extracts `c(t)` from
the photon-number parity: with `β = αe^{−γt/2}` and `e = e^{−2β²}`, the
parity is `R = (e + c)/(1 + ce)`.

```text
  (c) a cat state (|a> + |-a>) in a cavity with energy decay rate gamma = 1
  alpha = 1.0: coherence at t = 0.1: 0.826690, mean rate 1.9033 (0.9516 x 2|alpha|^2)
  [PASS] coherence vs exp(-2 alpha^2 (1 - e^-t)), alpha = 1.0: got 0.8266902804, expected 0.8266902804 (tol 1e-09)
  alpha = 1.5: coherence at t = 0.1: 0.651660, mean rate 4.2823 (0.9516 x 2|alpha|^2)
  [PASS] coherence vs exp(-2 alpha^2 (1 - e^-t)), alpha = 1.5: got 0.6516604605, expected 0.6516604605 (tol 1e-09)
  alpha = 2.0: coherence at t = 0.1: 0.467059, mean rate 7.6130 (0.9516 x 2|alpha|^2)
  [PASS] coherence vs exp(-2 alpha^2 (1 - e^-t)), alpha = 2.0: got 0.4670585494, expected 0.4670585494 (tol 1e-09)
  [PASS] measured rate ratio alpha=2 : alpha=1 (separation^2 scaling): got 4, expected 4 (tol 1e-08)
```

The measured rates are `2|α|²γ(1 − e^{−0.1})/0.1`, so their ratios are
the ratio of `|α|²`. Doubling the separation quadruples the decoherence
rate, while the energy decays at `γ` regardless.

### Exercises

1. Build the "beam-splitter" unitary
   `|1⟩|0⟩_E → √(1−p)|1⟩|0⟩_E + √p|0⟩|1⟩_E` and derive its Kraus
   operators. What `γt` reproduces them from the Lindblad equation?
2. Compute the Choi matrix of amplitude damping with `p = 0.3`, and that
   of the transpose. Apply `id ⊗ T` to a Bell state.
3. Show that `T₂ = 2T₁` without pure dephasing, and that `T₂ > 2T₁` is
   impossible for any Lindblad qubit.
4. Find `ρ₁₁` at `Ω = 1000Γ`, and the full width at half maximum of
   `ρ₁₁(Δ)` at `Ω = Γ`.
5. A qubit in a thermal bath has `L₁ = √(γ(n̄+1)) σ₋` and
   `L₂ = √(γn̄) σ₊`. Find the steady state and the eigenvalues of 𝓛 for
   `n̄ = 0.5`, `γ = 1`.
6. For the `α = 2` cat, when has the coherence fallen to `1/e`, and what
   fraction of the photons is left then?
7. Evaluate `P_N` for `N = 1, 10, 100`, and find the smallest `N` with
   `P_N ≥ 0.99`.
8. Evolve `|0⟩⟨0|` for `t = 0.1` with jump operator `σ_x` and rate −1.
   What goes wrong?

<details><summary>Answers</summary>

1. The unitary is the identity on `|00⟩` and `|11⟩`, and a rotation on
   `{|10⟩, |01⟩}`. Then `K₀ = ⟨0|_E U|0⟩_E = diag(1, √(1−p))` and
   `K₁ = ⟨1|_E U|0⟩_E = √p|0⟩⟨1|`. For `p = 0.3` these are
   `diag(1, 0.836660)` and `0.547723`. `Σ K†K = I` holds. The Lindblad
   equation with `L = σ₋` gives an excited population `e^{−γt}`, so
   `1 − p = e^{−γt}` and `γt = −ln(1 − p)`. The program checks that
   the two maps agree on `|+⟩⟨+|`.
2. `(I ⊗ K₀)Σ|ii⟩ = |00⟩ + √(1−p)|11⟩` has squared norm `2 − p`, and
   `(I ⊗ K₁)Σ|ii⟩ = √p|10⟩` has `p`. These vectors are orthogonal, so `J`
   has eigenvalues `{0, 0, 0.3, 1.7}`, all at least 0, and the map is CP.
   The transpose gives `J = SWAP`, with eigenvalues `{−1, 1, 1, 1}`. On
   `|Φ⁺⟩`, the partial transpose `(id ⊗ T)|Φ⁺⟩⟨Φ⁺| = SWAP/2` has
   eigenvalue `−½`. Positivity of `Φ` alone is not enough once
   entanglement is allowed. (This is also the Peres test for
   entanglement.)
3. With `L = σ₋` only, `dρ₀₁/dt = −(γ/2)ρ₀₁`, so `T₂ = 2T₁`. The fit
   gives 2.000000. For a qubit relaxing to a pure ground state,
   positivity of ρ requires `|ρ₀₁|² ≤ ρ₀₀ρ₁₁`; at late times, when the
   populations of an initial `|+⟩` have nearly relaxed, this fails unless
   the coherence decays at least as fast as `Γ/2`. For a phase-covariant
   generator (jumps `σ₋`, `σ₊` and dephasing `σ_z`) every Lindblad term
   adds a nonnegative amount to `1/T₂ − 1/(2T₁)`, so `T₂ ≤ 2T₁`; a `σ_x`
   jump, which leaves `r_x` undamped, is not of this form.
4. `ρ₁₁ = (Ω²/4)/(Ω²/2 + ¼) → ½`. At `Ω = 1000` it is
   `0.49999975 = 0.500000` to six digits. At `Ω = Γ` the peak is `1/3`,
   and half of it is reached at `Δ² = (Ω²/2 + Γ²/4)`, i.e.
   `Δ = ±(√3/2)Γ`. The FWHM is therefore `√3 Γ = 1.732051Γ`, which equals
   `Γ√(1 + 2Ω²/Γ²)`. The program finds the root numerically.
5. Detailed balance, `γ(n̄+1)ρ₁₁ = γn̄ρ₀₀`, gives
   `ρ₁₁ = n̄/(2n̄+1) = 0.25`. The eigenvalues of `−𝓛` are 0 (the steady
   state), `γ(2n̄+1)/2 = 1` twice (the coherences) and `γ(2n̄+1) = 2`
   (the populations). Thermal excitation speeds up relaxation.
6. Set `2·4·(1 − e^{−γt}) = 1`, so `γt = −ln(7/8) = 0.13353`. The
   coherence is then `0.367879 = 1/e`, while the photon number has only
   fallen to `e^{−γt} = 7/8 = 0.8750`.
7. `P₁ = cos²(π/2) = 0`: one unobserved π-pulse empties `|0⟩`.
   `P₁₀ = 0.780546` and `P₁₀₀ = 0.975627`, close to
   `1 − π²/400 = 0.97533`. Solving `cos^{2N}(π/2N) ≥ 0.99` gives
   `N = 246`. The estimate `π²/(4·0.01) = 246.7` lands within one,
   because the next term of the expansion is positive. The simulated
   sequence of rotations and projections agrees with the closed form to
   `10⁻¹²`.
8. For `ρ = (I + zσ_z)/2`, `σ_xρσ_x − ρ = −zσ_z`, so a rate −1 gives
   `ż = +2z` and `z(0.1) = e^{0.2} = 1.2214`. The eigenvalues are
   `(1 ± z)/2 = 1.110701` and `−0.110701`. The trace is still 1, but ρ is
   no longer a state, and the Bloch vector has left the ball.
</details>

### Test sketch

```python
rho0 = np.diag([0.0, 1.0]).astype(complex)                      # excited state |1⟩
ks = aqm.kraus_amplitude_damping(0.3)
assert np.allclose(sum(aqm.dagger(k) @ k for k in ks), np.eye(2))
assert np.linalg.eigvalsh(aqm.choi_matrix(lambda r: aqm.apply_kraus(r, ks), 2)).min() > -1e-12
h, j = aqm.driven_two_level_ops(1.0, 0.0, 1.0)
assert abs(aqm.lindblad_steady_state(h, j)[1, 1] - 1/3) < 1e-12
assert abs(aqm.zeno_survival(10) - np.cos(np.pi / 20) ** 20) < 1e-12
assert np.linalg.eigvalsh(aqm.lindblad_evolve(rho0, h, j, [5.0])[0]).min() > -1e-12
```

---

## Chapter 11 — Quantum Information: Qubits, Gates and Algorithms

### Theory

A qubit is a two-level system
([quantum-mechanics, Chapter 7](../quantum-mechanics/THEORY.md#chapter-7--dirac-notation-and-two-level-systems)),
and `n` qubits span `ℂ^{2ⁿ}`. In this chapter qubit 0 is the leftmost
tensor factor. A computation is a unitary circuit followed by a
measurement in the computational basis (Nielsen and Chuang 2000). Entanglement
([quantum-mechanics, Chapter 12](../quantum-mechanics/THEORY.md#chapter-12--identical-particles-entanglement-and-bells-theorem))
is a resource. Decoherence
([Chapter 10](#chapter-10--open-quantum-systems-and-decoherence)) is
the enemy.

**Gates and universality.** The standard gates are

    H = (X + Z)/√2,   S = diag(1, i),   T = diag(1, e^{iπ/4}),   CNOT = |0⟩⟨0| ⊗ I + |1⟩⟨1| ⊗ X.

Every single-qubit unitary is `e^{iα}R_n(θ)`. Single-qubit gates
together with CNOT are exactly universal (Barenco et al. 1995). The
finite set `{H, T, CNOT}` is approximately universal. `T` and `HTH`
are π/4 rotations about `z` and `x`, and their product is a rotation by
an angle `θ` with `cos(θ/2) = cos²(π/8)`. That angle is an irrational
multiple of π, so powers of the product fill the circle densely. The
Solovay–Kitaev theorem then reaches any `U` to accuracy `ε` with
`O(log^c(1/ε))` gates (Dawson and Nielsen 2006).

**No cloning.** Suppose `U|ψ⟩|0⟩ = |ψ⟩|ψ⟩` for every `|ψ⟩`. On the
basis states this fixes `U|0⟩|0⟩ = |00⟩` and `U|1⟩|0⟩ = |11⟩`.
Linearity then forces `U(a|0⟩ + b|1⟩)|0⟩ = a|00⟩ + b|11⟩`. That is not
`(a|0⟩ + b|1⟩)^{⊗2}` unless `ab = 0`. Equivalently, unitarity preserves
inner products, and `⟨φ|ψ⟩ = ⟨φ|ψ⟩²` allows only 0 or 1. Only
orthogonal states can be copied (Wootters and Zurek 1982).

**Teleportation.** Expanding `|ψ⟩₀|Φ⁺⟩₁₂` in the Bell basis of qubits
0 and 1 gives

    |ψ⟩|Φ⁺⟩ = ½ Σ_{m₀,m₁} |B_{m₀m₁}⟩ ⊗ X^{m₁}Z^{m₀}|ψ⟩.

Alice measures in the Bell basis (CNOT, then H, then a measurement)
and sends the two bits `m₀m₁`. Bob undoes `X^{m₁}Z^{m₀}`. One ebit and
two classical bits move one qubit (Bennett et al. 1993). Each outcome
has probability ¼ whatever `|ψ⟩` is, so nothing travels faster than the
bits. **Superdense coding** reverses the trade. Alice applies one of
`I, X, Z, ZX` to her half of `|Φ⁺⟩`, which produces the four orthogonal
Bell states, so one qubit plus one ebit carries two bits (Bennett and
Wiesner 1992).

**Deutsch–Jozsa.** Let `f: {0,1}ⁿ → {0,1}` be either constant or
balanced. Apply `H^{⊗n}`, then the phase oracle `(−1)^{f(x)}`, then
`H^{⊗n}`. The amplitude of `|0…0⟩` is `2⁻ⁿ Σ_x (−1)^{f(x)}`, which is
±1 for constant `f` and 0 for balanced `f`. One query suffices. A
deterministic classical algorithm needs `2^{n−1} + 1` in the worst case
(Deutsch and Jozsa 1992).

**Grover search.** Take `N` items with `M` marked, and write
`sin θ = √(M/N)`. The oracle (a reflection about the unmarked subspace)
and the diffusion `2|s⟩⟨s| − I` (a reflection about the uniform state)
compose to a rotation by `2θ` in the plane spanned by `|s⟩` and the
marked states. After `k` iterations

    p_k = sin²((2k + 1)θ),   k_opt = ⌊π/(4θ)⌋ ≈ (π/4)√(N/M).

`p_k` is largest when `(2k + 1)θ` is closest to `π/2`, that is, when `k` is
the nearest integer to `π/(4θ) − ½`, which is `⌊π/(4θ)⌋` (for
non-half-integer `π/(4θ)`).

For `N = 1024` and `M = 1` this gives 25 iterations instead of about 512
classical queries. The `√N` scaling is optimal (Grover 1997; Bennett
et al. 1997). See also the Grover tie-in of
[algorithms, Binary Search](../algorithms/THEORY.md#1-binary-search).

**The quantum Fourier transform.** `F_jk = e^{2πijk/N}/√N`, with
`N = 2ⁿ`. It has a product form,

    F|x⟩ = ⊗_{l=1}^{n} (|0⟩ + e^{2πi x/2^l}|1⟩)/√2,

so `n` Hadamards and `n(n−1)/2` controlled phases, followed by `⌊n/2⌋`
swaps to reverse the order, implement it. That is `O(n²)` gates,
against `O(n2ⁿ)` operations for the FFT. The amplitudes cannot be read
out. Only sampling is possible, which is why the QFT is useful for
periodic states (Shor's period finding) and not as a fast FFT.

**Where intuition fails.** Grover's success probability is periodic in
`k`. It is not monotone. Running past `k_opt` rotates the state away
from the target, and at `k ≈ 2k_opt` the success probability is back
near zero. More "search" makes the result worse.

### Worked examples

**(a) Teleportation on random states.** `teleport(psi)` simulates the
three-qubit circuit and returns all four branches with Bob's corrected
state.

```text
  (a) teleportation of 1000 random qubit states (seed 11)
  4000 outcomes: min fidelity 1.000000000000, outcome probabilities in [0.250000000000, 0.250000000000]
  [PASS] fidelity 1 for every state and outcome (to 1e-12)
  [PASS] every outcome has probability 1/4 (to 1e-12)
```

**(b) Grover for N = 1024.** `grover_success` runs the oracle and the
inversion about the mean on the 1024-component state vector.

```text
  (b) Grover search, N = 1024, one marked item: simulation vs sin^2((2k+1) theta)
  optimal iterations floor(pi/(4 theta)) = 25; floor(pi sqrt(N)/4) = 25
  [PASS] k_opt = 25
  k =  1: p = 0.008766
  [PASS] k = 1 vs sin^2((2k+1) theta): got 0.008766189218, expected 0.008766189218 (tol 1e-12)
  k =  6: p = 0.156205
  [PASS] k = 6 vs sin^2((2k+1) theta): got 0.1562052477, expected 0.1562052477 (tol 1e-12)
  k = 12: p = 0.495979
  [PASS] k = 12 vs sin^2((2k+1) theta): got 0.4959790924, expected 0.4959790924 (tol 1e-12)
  k = 25: p = 0.999461
  [PASS] k = 25 vs sin^2((2k+1) theta): got 0.9994612447, expected 0.9994612447 (tol 1e-12)
  k = 37: p = 0.512062
  [PASS] k = 37 vs sin^2((2k+1) theta): got 0.5120616826, expected 0.5120616826 (tol 1e-12)
  k = 50: p = 0.000230
  [PASS] k = 50 vs sin^2((2k+1) theta): got 0.0002301502257, expected 0.0002301502257 (tol 1e-12)
  [PASS] k = 25 maximizes p over k = 0..50
```

The simulation matches `sin²((2k+1)θ)` to `10⁻¹²` at every `k`. At the
optimum, `p = 0.999461`. At `k = 50`, twice the optimum, `p` has fallen
to `2.3×10⁻⁴`.

**(c) The QFT circuit is the DFT.** `qft_circuit(n)` returns the gate
list. `circuit_unitary` assembles the gates column by column. The
program compares the result with `√N·ifft(I)`, which has the same sign
convention `e^{+2πijk/N}`.

```text
  (c) the QFT circuit vs the DFT matrix
  n = 1:  1 gates (H and controlled phases 1, swaps 0)
  [PASS] n = 1: circuit = sqrt(N) ifft to 1e-12, unitary
  [PASS] n = 1: qft_matrix = sqrt(N) ifft
  [PASS] n = 1: gate count n(n+1)/2 + floor(n/2)
  n = 2:  4 gates (H and controlled phases 3, swaps 1)
  [PASS] n = 2: circuit = sqrt(N) ifft to 1e-12, unitary
  [PASS] n = 2: qft_matrix = sqrt(N) ifft
  [PASS] n = 2: gate count n(n+1)/2 + floor(n/2)
  n = 3:  7 gates (H and controlled phases 6, swaps 1)
  [PASS] n = 3: circuit = sqrt(N) ifft to 1e-12, unitary
  [PASS] n = 3: qft_matrix = sqrt(N) ifft
  [PASS] n = 3: gate count n(n+1)/2 + floor(n/2)
  n = 4: 12 gates (H and controlled phases 10, swaps 2)
  [PASS] n = 4: circuit = sqrt(N) ifft to 1e-12, unitary
  [PASS] n = 4: qft_matrix = sqrt(N) ifft
  [PASS] n = 4: gate count n(n+1)/2 + floor(n/2)
  n = 5: 17 gates (H and controlled phases 15, swaps 2)
  [PASS] n = 5: circuit = sqrt(N) ifft to 1e-12, unitary
  [PASS] n = 5: qft_matrix = sqrt(N) ifft
  [PASS] n = 5: gate count n(n+1)/2 + floor(n/2)
  n = 6: 24 gates (H and controlled phases 21, swaps 3)
  [PASS] n = 6: circuit = sqrt(N) ifft to 1e-12, unitary
  [PASS] n = 6: qft_matrix = sqrt(N) ifft
  [PASS] n = 6: gate count n(n+1)/2 + floor(n/2)
```

### Exercises

1. Verify `HXH = Z`, `HZH = X`, `T² = S`, `S² = Z`, the identity
   `CNOT = (I ⊗ H) CZ (I ⊗ H)`, and the propagation rules
   `CNOT (X ⊗ I) CNOT = X ⊗ X` and `CNOT (I ⊗ Z) CNOT = Z ⊗ Z`.
2. Use CNOT as a would-be cloner, `|ψ⟩|0⟩ → ?`. Find the two-copy
   fidelity for `|+⟩`, and its average over the Bloch sphere.
3. Find the rotation angle of `T·HTH`.
4. What is the average fidelity of teleportation if Bob ignores Alice's
   bits? Compare a classical "measure in Z and re-prepare" strategy.
5. Show that the four superdense-coding messages are decoded with
   certainty.
6. Run Deutsch–Jozsa for `n = 3` on a constant `f` and on three
   balanced `f`. How many classical queries are needed in the worst
   case?
7. Show that Grover finds one item in `N = 4` with certainty after a
   single iteration. For `N = 1024` with `M = 4` marked items, find
   `k_opt` and `p`.
8. Apply the 4-qubit QFT to the period-4 state `½(|0⟩ + |4⟩ + |8⟩ + |12⟩)`.

<details><summary>Answers</summary>

1. All seven hold as matrix identities, and the program checks each.
   The last two say that CNOT copies `X` errors forward, from control to
   target, and `Z` errors backward, from target to control. This is the
   starting point of error-correction circuits.
2. `CNOT|ψ⟩|0⟩ = a|00⟩ + b|11⟩`. With `a = cos(θ/2)` and
   `b = e^{iφ}sin(θ/2)`, the overlap with `|ψ⟩|ψ⟩` is
   `|cos³ + e^{−iφ}sin³|²`. For `|+⟩` (θ = π/2, φ = 0) the fidelity is
   `|⟨++|Φ⁺⟩|² = 0.500000`. Averaged over φ the cross term vanishes.
   With `cos² = (1+z)/2`, `⟨((1+z)/2)³ + ((1−z)/2)³⟩ = ⟨2 + 6z²⟩/8 = ½`
   over the sphere. The program obtains 0.500000 by Gauss–Legendre
   quadrature. It copies basis states perfectly and fails on
   superpositions.
3. Remove the global phase (divide by `√det`). The eigenvalues are then
   `e^{±iθ/2}` with `θ = 1.096057 rad = 0.348886π`, and
   `cos(θ/2) = cos²(π/8) = 0.853553`. The irrationality of `θ/π` is a
   theorem, not something a computation can show.
4. Averaged over the four outcomes, Bob's uncorrected state is
   `¼ Σ X^{m₁}Z^{m₀}|ψ⟩⟨ψ|Z^{m₀}X^{m₁} = I/2`, so `F = ½ = 0.500000`.
   This is a coin toss and carries no signal. Measuring in Z and
   re-preparing gives `F = cos⁴(θ/2) + sin⁴(θ/2)`, which averages to
   `2/3 = 0.666667`. This is the best any classical strategy can do
   (Massar and Popescu 1995). Teleportation's `F = 1` needs the ebit.
5. `Z^{b₀}X^{b₁}` maps `|Φ⁺⟩` to `|Φ⁺⟩`, `|Ψ⁺⟩`, `|Φ⁻⟩`, `|Ψ⁻⟩`. CNOT
   and then H map these to `|b₀b₁⟩`. The probability matrix is the 4×4
   identity.
6. `P(000) = 1.000000` for constant `f` and `0.000000` for each
   balanced `f`. Classically, `2^{n−1} = 4` equal answers are still
   consistent with a balanced `f`, so a deterministic classical
   algorithm needs `4 + 1 = 5` queries.
7. For `N = 4`, `θ = π/6` and `(2·1 + 1)θ = π/2`, so `p = 1.000000`.
   For `M = 4`, `sin θ = 1/16`, so `θ = 0.0625408` and
   `k_opt = ⌊π/(4·0.0625408)⌋ = ⌊12.56⌋ = 12`, with
   `p = sin²(25θ) = 0.999947`. With `M` marked items the iteration count
   falls as `√(N/M)`.
8. The amplitudes `Σ_k e^{2πi·4k·y/16}/8` vanish unless `y` is a
   multiple of `N/r = 4`. The four peaks at 0, 4, 8 and 12 each have
   probability `1/r = 0.250000`. Sampling `y` and taking `gcd`s reveals
   `r`, which is the heart of Shor's algorithm.
</details>

### Test sketch

```python
psi = np.array([0.6, 0.8j])
for m0, m1, p, bob in aqm.teleport(psi):
    assert abs(p - 0.25) < 1e-12 and abs(abs(np.vdot(psi, bob)) - 1) < 1e-12
assert abs(aqm.grover_success(10, 377, 25) - np.sin(51 * np.arcsin(1/32))**2) < 1e-12
assert aqm.grover_optimal_iterations(1024) == 25
assert np.allclose(aqm.circuit_unitary(aqm.qft_circuit(4), 4), aqm.qft_matrix(4))
assert np.allclose(aqm.superdense_probabilities(), np.eye(4))
```

---

## Chapter 12 — Relativistic Quantum Mechanics: Klein–Gordon and Dirac

### Theory

This chapter uses natural units, `ħ = c = 1`, with metric
`g = diag(1, −1, −1, −1)`, and follows Bjorken and Drell (1964). Hydrogen energies are given as fractions of
`mc²` or in eV.

**Klein–Gordon.** Quantizing `E² = p² + m²` directly gives
`(∂_t² − ∇² + m²)φ = 0`. The conserved current is

    j^μ = (i/2m)(φ*∂^μφ − φ∂^μφ*),   ρ = (i/2m)(φ*∂_tφ − φ∂_tφ*).

For a plane wave `e^{−iEt}`, `ρ = (E/m)|φ|²`, and the equation admits
both signs of `E`. ρ is therefore not positive-definite and cannot be a
probability density. The equation is second order in time, so `φ` and
`∂_tφ` are independent data. In field theory ρ becomes a charge density
and the problem disappears. For a spin-0 particle in a Coulomb field the
equation is exactly solvable. Its fine structure goes as `n/(l + ½)`
where hydrogen has `n/(j + ½)`, which is wrong for the electron.

**Dirac.** Dirac (1928) demanded an equation first order in time,
`i∂_tψ = (α·p + βm)ψ`, whose square is Klein–Gordon. This requires

    {α_i, α_j} = 2δ_ij,   {α_i, β} = 0,   β² = 1,

and the smallest matrices with these properties are 4×4. With
`γ⁰ = β` and `γ^i = βα_i` the equation reads `(iγ^μ∂_μ − m)ψ = 0`, with

    {γ^μ, γ^ν} = 2g^{μν}.

The density `ρ = ψ†ψ ≥ 0` is positive, which solves the problem of
Klein–Gordon. Negative energies remain. `H(p)` has eigenvalues
`±√(p² + m²)`, each twice. The degeneracy is spin. The helicity `Σ·p̂`
commutes with `H`, and `Σ_z` alone does not. Only `J = L + Σ/2` is
conserved.

**g = 2.** Write `ψ = (φ, χ)` in a field, with `π = p − qA`. For
`E ≈ m` the small component is `χ ≈ (σ·π/2m)φ`, and the large one obeys
the Pauli equation:

    H = (σ·π)²/2m + qA⁰ = π²/2m − (q/2m)σ·B + qA⁰,

using `(σ·a)(σ·b) = a·b + iσ·(a×b)` and `π×π = iqB`. The magnetic
moment is `(q/2m)·2S`, so `g = 2` is a prediction, not an input. The
exact Dirac Landau levels make this explicit:

    E_n = √(m² + 2n|qB|),   n = n_L + ½ − σ/2,

with `σ = ±1` the spin along `qB`. Spin-down in Landau level `n_L` is
degenerate with spin-up in `n_L + 1`, and the `n = 0` level (spin up,
`n_L = 0`) is single, because the spin splitting equals the cyclotron spacing. QED
adds the anomaly `a_e = α/2π + …` (Schwinger 1948;
[quantum-field-theory, Chapter 11](../quantum-field-theory/THEORY.md#chapter-11--radiative-corrections-loops-regularization-and-running-α)).

**Hydrogen.** The Dirac–Coulomb problem is exactly solvable (Darwin
1928; Gordon 1928):

    E_nj = mc² [1 + (Zα/(n − δ_j))²]^{−1/2},   δ_j = j + ½ − √((j + ½)² − Z²α²).

Expanded in `Zα`, it gives `mc²`, the Bohr levels, and then exactly the
fine-structure formula of
[Chapter 9](#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects).
All of Chapter 9's α² corrections, including the Darwin term and the
Thomas ½, follow from one equation. The levels depend on `n` and `j`
only, so the Lamb shift lies outside Dirac theory. For `Zα > j + ½` the
square root turns imaginary: the point-nucleus `1s` level does not
exist beyond `Z = 137`.

**Klein paradox.** Send a particle of energy `E` at a step `V₀`. For
`V₀ > E + m`, the region beyond the step has `E − V₀ < −m`, which falls
inside its negative-energy continuum. An oscillating solution exists
there, and matching spinors gives

    r = (q/k)(E + m)/(E − V₀ + m),   R = ((1 − r)/(1 + r))²,   T = 4r/(1 + r)²,

with `R + T = 1`. If one picks `q > 0`, as for a phase velocity to the
right, then `r < 0`, so `R > 1` and `T < 0`. If one picks the sign that
makes the group velocity point to the right, `T > 0` survives even as
`V₀ → ∞` (Klein 1929). Either way a one-particle reading fails: the
transmitted wave lives in the negative-energy continuum. The resolution
is pair creation at the step, a many-particle process.

**Zitterbewegung.** The velocity operator `α` has eigenvalues ±1 and
does not commute with `H`. In a state that mixes positive and negative
energies, `⟨α⟩` oscillates at `2E`. For an electron at rest this is
`2mc²/ħ`, with an amplitude of order `ħ/2mc`. The particle cannot be
localized below its Compton wavelength without such mixing.

**Where it fails.** The Klein paradox, Zitterbewegung and the collapse
at `Zα = 1` all show that the one-particle interpretation of the Dirac
equation breaks down at the scale `ħ/mc` and at energies of order
`2mc²`. Reinterpreting the negative-energy solutions as antiparticles
requires a field. That is the starting point of
[quantum-field-theory, Chapter 7](../quantum-field-theory/THEORY.md#chapter-7--the-dirac-field)
(see also its [Chapter 1](../quantum-field-theory/THEORY.md#chapter-1--why-fields-relativity-causality-and-natural-units)).

### Worked examples

**(a) The Clifford algebra and the free spectrum.** `dirac_gammas`
builds both representations. `dirac_hamiltonian(p, m)` builds `α·p + βm`.

```text
  (a) Clifford algebra {g^mu, g^nu} = 2 g^{mu nu} and the free spectrum
  dirac representation: 16 anticommutators, max deviation < 1e-15: True
  [PASS] dirac: Clifford algebra holds exactly
  [PASS] dirac: gamma^0 Hermitian, gamma^i anti-Hermitian
  weyl  representation: 16 anticommutators, max deviation < 1e-15: True
  [PASS] weyl: Clifford algebra holds exactly
  [PASS] weyl: gamma^0 Hermitian, gamma^i anti-Hermitian
  100 random (p, m): eigenvalues = -E, -E, +E, +E with E = sqrt(p^2 + m^2)
  [PASS] free Dirac spectrum +-sqrt(p^2 + m^2), each twice (to 1e-12)
```

**(b) Dirac hydrogen vs Chapter 9.** `dirac_hydrogen_energy(n, j, Z,
binding=True)` returns `1 − E/mc²`. It uses `log1p`/`expm1`, because
the differences sought here are `10⁻¹⁴` of `mc²`, at the level of
rounding error in `E` itself.

```text
  (b) Dirac-Coulomb levels vs the fine-structure formula (Chapter 9)
  H 1s1/2        : binding 13.6058743 eV, Dirac - formula = -4.8229 neV
  [PASS] 1s1/2: binding vs 1 - [1 + (alpha/(n - j - 1/2 + sqrt((j + 1/2)^2 - alpha^2)))^2]^(-1/2) (rel): got 1, expected 1 (tol 1e-10)
  [PASS] 1s1/2: |Dirac - formula| < alpha^6 mc^2
  H 2s1/2 = 2p1/2: binding 3.4014799 eV, Dirac - formula = -1.5825 neV
  [PASS] 2s1/2 = 2p1/2: binding vs 1 - [1 + (alpha/(n - j - 1/2 + sqrt((j + 1/2)^2 - alpha^2)))^2]^(-1/2) (rel): got 1, expected 1 (tol 1e-10)
  [PASS] 2s1/2 = 2p1/2: |Dirac - formula| < alpha^6 mc^2
  H 2p3/2        : binding 3.4014346 eV, Dirac - formula = -0.0754 neV
  [PASS] 2p3/2: binding vs 1 - [1 + (alpha/(n - j - 1/2 + sqrt((j + 1/2)^2 - alpha^2)))^2]^(-1/2) (rel): got 1, expected 1 (tol 1e-10)
  [PASS] 2p3/2: |Dirac - formula| < alpha^6 mc^2
  1s: (Dirac - formula)/(Z alpha)^6 = -0.062502 (Z = 1), -0.062709 (Z = 10)
  [PASS] 1s alpha^6 coefficient vs sqrt(1 - x^2) = 1 - x^2/2 - x^4/8 - x^6/16: -1/16: got -0.06250206995, expected -0.0625 (tol 1e-05)
  [PASS] 1s: E = mc^2 sqrt(1 - alpha^2): got 0.999973374, expected 0.999973374 (tol 1e-15)
  2p3/2 - 2p1/2 (Dirac): 10.94965 GHz
  [PASS] 2p splitting vs alpha^4 mc^2/32 (GHz, to O(alpha^6)): got 10.9496482, expected 10.94928377 (tol 0.001)
```

The exact levels and the α⁴ formula differ by nano-eV. For 1s the
difference divided by `(Zα)⁶` tends to −1/16, the next term of
`√(1 − x²) = 1 − x²/2 − x⁴/8 − x⁶/16 − …`. `2s₁/₂` and `2p₁/₂` remain
exactly degenerate.

**(c) Landau levels and g = 2.** `dirac_landau_levels(m, qB)`
diagonalizes `α_xπ_x + α_yπ_y + βm` on a Fock space, using
`[π_x, π_y] = iqB`.

```text
  (c) Dirac Landau levels (m = 1, qB = 0.1): sqrt(m^2 + 2 n qB) and g = 2
  lowest positive levels: 1.00000000 1.09544512 1.09544512 1.18321596 1.18321596 1.26491106 1.26491106
  [PASS] levels = sqrt(1 + 0.2 n): n = 0 once, n >= 1 twice (to 1e-10)
  E_1 - m = 0.09544512; non-relativistic n qB/m = 0.1
  [PASS] E_1 - m vs sqrt(1.2) - 1: got 0.09544511501, expected 0.09544511501 (tol 1e-10)
```

The levels are `√(1 + 0.2n)`, with `n = 0` once and every other level
twice. That pairing is the statement `g = 2`. The non-relativistic
spacing `qB/m = 0.1` is the first term of `√(1.2) − 1 = 0.0954`.

**(d) The Klein step.** `dirac_step_coefficients` takes the spin-up
spinors from the 4×4 Hamiltonian on each side, matches them at
`z = 0`, and forms the currents `ψ†α_zψ`.

```text
  (d) the Klein step: m = 1, E = 2, V0 = 5 (Klein zone V0 > E + m)
  group velocity choice: R = 0.176571, T = 0.823429, R + T = 1.000000
  [PASS] group: R = ((1 - r)/(1 + r))^2, r = +2.4495: got 0.1765714881, expected 0.1765714881 (tol 1e-12)
  [PASS] group: R + T = 1: got 1, expected 1 (tol 1e-12)
  phase velocity choice: R = 5.663429, T = -4.663429, R + T = 1.000000
  [PASS] phase: R = ((1 - r)/(1 + r))^2, r = -2.4495: got 5.663428512, expected 5.663428512 (tol 1e-12)
  [PASS] phase: R + T = 1: got 1, expected 1 (tol 1e-12)
```

Both choices conserve current. With `r = ±√6`, the group-velocity
choice transmits 82% through a step higher than `E + m`. The
phase-velocity choice reflects more than it receives.

### Exercises

1. Verify `Tr(γ^μγ^ν) = 4g^{μν}`, `γ₅² = 1`, `{γ₅, γ^μ} = 0` and
   `Tr γ₅ = 0`. Find the unitary that maps the Dirac representation to
   the Weyl representation.
2. Show that the Klein–Gordon density is negative for `E < 0`. Find the
   Klein–Gordon `2p–2s` splitting of hydrogen.
3. Diagonalize `H(p)` for `p = (0.3, −0.4, 1.2)`, `m = 1`. Which spin
   operators commute with `H`?
4. Find the exact 1s binding energy of hydrogen and its difference from
   `Ry`.
5. Find the 1s binding energy of hydrogen-like uranium (`Z = 92`) in
   three approximations. What happens at `Z = 138`?
6. For `m = 1` and `E = 2`, find `R` for `V₀ = 0.5` and `V₀ = 2`. Where
   does the Klein zone begin?
7. Evolve `ψ(0) = (1, 0, 0, 0)` at momentum `p ẑ` and find `⟨v_z⟩(t)`.
   Give the frequency and length scales for an electron.
8. Compare the Dirac `g = 2` with experiment, using Schwinger's term and
   the two-loop coefficient −0.328479.

<details><summary>Answers</summary>

1. `Tr(γ^μγ^ν) = ½Tr{γ^μ, γ^ν} = g^{μν}Tr I = 4g^{μν}`. For `γ₅`,
   `γ₅² = 1` follows by anticommuting the four factors, and
   `Tr γ₅ = Tr(γ₅γ⁰γ⁰) = −Tr(γ⁰γ₅γ⁰) = −Tr γ₅`, so it vanishes. The map
   is `U = (1/√2)[[I, −I], [I, I]]`, with `γ_W^μ = Uγ_D^μU†`, and in the
   Weyl representation `γ₅ = diag(−1, −1, 1, 1)` separates the
   chiralities. The program checks each statement.
2. For `φ = e^{−i(Et − p·x)}`, `ρ = (i/2m)(−iE − iE)|φ|²` is
   `(E/m)|φ|²`, negative for `E < 0`. Klein–Gordon hydrogen has
   `E = mc²[1 + (Zα)²/(n − l − ½ + √((l+½)² − Z²α²))²]^{−1/2}`. To order
   α⁴ this is `E_n[1 + (α²/n²)(n/(l+½) − ¾)]`, so
   `E(2p) − E(2s) = (α²Ry/8)(2 − 2/3) = α²Ry/6`. The exact value is
   29.201 GHz, with 2s below 2p. Dirac, and nature up to the Lamb
   shift, put the two `j = ½` levels together.
3. `E = ±√2.69 = ±1.640122`, each twice. `[H, Σ·p̂] = 0`, but
   `[H, Σ_z] = 2i(p_yα_x − p_xα_y)`, and its
   Frobenius norm is `4|p_⊥| = 2.000000`. Spin along a fixed axis is not
   conserved for a moving Dirac particle. Helicity is.
4. `E_1s = mc²√(1 − α²)`, so the binding energy is
   `mc²(1 − √(1 − α²)) = 13.605874 eV`. That is `Ry` plus
   `α⁴mc²/8 + α⁶mc²/16 + … = 181.14 μeV`. The 1s level lies
   `α²Ry/4` below Bohr, which is the fine-structure formula with
   `n = 1`, `j = ½`.
5. Bohr gives `Z²Ry = 115.159 keV`. The α⁴ formula gives 128.135 keV.
   Dirac gives `mc²(1 − √(1 − (92α)²)) = 132.280 keV`. At `Zα = 0.67`
   the expansion fails, and the real ion, including QED and finite-size
   effects, is close to the Dirac value. For `Z > 1/α = 137.036` the
   point-nucleus 1s energy is complex. With a finite nucleus the level
   survives up to Z ≈ 170, where it dives into the negative continuum.
6. Write `k = √3`. For `V₀ = 0.5`, `q = √(1.5² − 1)` and
   `r = (q/k)(3/2.5)`, which give `R = 0.016133` and `T = 0.983867`. For
   `V₀ = 2`, `(E − V₀)² < m²`: the wave is evanescent and `R = 1`. The
   Klein zone begins at `V₀ = E + m = 3`, where oscillating solutions
   with `E − V₀ < −m` reappear.
7. In the spin-up sector `H = pσ_x + mσ_z` and `α_z → σ_x`, so the
   Bloch vector precesses about `(p, 0, m)/E` at `2E`. This gives
   `⟨v_z⟩ = (mp/E²)(1 − cos 2Et)` and
   `⟨z⟩ = (mp/E²)(t − sin(2Et)/2E)`, which the program reproduces with
   `evolve` to `10⁻¹²`. The amplitude `mp/2E³` is largest at
   `p = m/√2`, where it is `1/(3√3) = 0.192450` in units of `1/m`. For
   the electron, `2mc²/ħ = 1.5527×10²¹ rad/s` and
   `ħ/2mc = 1.9308×10⁻¹³ m`.
8. `α/2π = 0.00116141`, which is 0.15% above
   `a_e = 0.00115965`. Including `−0.328479(α/π)²` gives 0.00115964,
   within `2×10⁻⁸`. The Dirac value is the leading term of the most
   precisely tested prediction in physics.
</details>

### Test sketch

```python
g = aqm.dirac_gammas()
assert all(np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * aqm.MINKOWSKI_METRIC[a, b] * np.eye(4))
           for a in range(4) for b in range(4))
assert abs(aqm.dirac_hydrogen_energy(1, 0.5) - np.sqrt(1 - aqm.ALPHA**2)) < 1e-15
assert np.allclose(aqm.dirac_landau_levels(1.0, 0.1)[:3], np.sqrt([1, 1.2, 1.2]), atol=1e-10)
R, T = aqm.dirac_step_coefficients(2.0, 5.0, 1.0, "group")
assert abs(R + T - 1) < 1e-12 and T > 0
```

---

## Further reading

- Y. Aharonov and D. Bohm, "Significance of electromagnetic potentials in the quantum theory", *Physical Review* 115, 485–491 (1959).
- Y. Aharonov and J. Anandan, "Phase change during a cyclic quantum evolution", *Physical Review Letters* 58, 1593–1596 (1987).
- L. Allen and J. H. Eberly, *Optical Resonance and Two-Level Atoms*, Wiley, 1975.
- A. Barenco et al., "Elementary gates for quantum computation", *Phys. Rev. A* 52, 3457–3467 (1995).
- C. M. Bender and S. A. Orszag, *Advanced Mathematical Methods for Scientists and Engineers*, McGraw-Hill, 1978.
- C. H. Bennett, E. Bernstein, G. Brassard and U. Vazirani, "Strengths and weaknesses of quantum computing", *SIAM J. Comput.* 26, 1510–1523 (1997).
- C. H. Bennett and S. J. Wiesner, "Communication via one- and two-particle operators on Einstein–Podolsky–Rosen states", *Phys. Rev. Lett.* 69, 2881–2884 (1992).
- C. H. Bennett et al., "Teleporting an unknown quantum state via dual classical and Einstein–Podolsky–Rosen channels", *Phys. Rev. Lett.* 70, 1895–1899 (1993).
- M. V. Berry, "Quantal phase factors accompanying adiabatic changes", *Proceedings of the Royal Society of London A* 392, 45–57 (1984).
- H. A. Bethe, "The Electromagnetic Shift of Energy Levels", *Phys. Rev.* 72, 339–341 (1947).
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms*, Springer, 1957.
- M. Bixon and J. Jortner, "Intramolecular radiationless transitions", *J. Chem. Phys.* 48, 715–726 (1968).
- J. D. Bjorken and S. D. Drell, *Relativistic Quantum Mechanics*, McGraw-Hill, 1964.
- M. Born and V. Fock, "Beweis des Adiabatensatzes", *Zeitschrift für Physik* 51, 165–180 (1928).
- H.-P. Breuer and F. Petruccione, *The Theory of Open Quantum Systems*, Oxford University Press, 2002.
- M. Brune et al., "Observing the Progressive Decoherence of the 'Meter' in a Quantum Measurement", *Phys. Rev. Lett.* 77, 4887–4890 (1996).
- R. H. Cameron, "A family of integrals serving to connect the Wiener and Feynman integrals", *Journal of Mathematics and Physics* 39, 126–140 (1960).
- M. Creutz and B. Freedman, "A statistical approach to quantum mechanics", *Annals of Physics* 132, 427–462 (1981).
- C. G. Darwin, "The wave equations of the electron", *Proc. R. Soc. Lond. A* 118, 654–680 (1928).
- C. M. Dawson and M. A. Nielsen, "The Solovay–Kitaev algorithm", *Quantum Inf. Comput.* 6, 81–95 (2006).
- D. Deutsch and R. Jozsa, "Rapid solution of problems by quantum computation", *Proc. R. Soc. Lond. A* 439, 553–558 (1992).
- P. A. M. Dirac, "The quantum theory of the emission and absorption of radiation", *Proc. R. Soc. Lond. A* 114, 243–265 (1927).
- P. A. M. Dirac, "The quantum theory of the electron", *Proc. R. Soc. Lond. A* 117, 610–624 (1928).
- F. J. Dyson, "The threefold way. Algebraic structure of symmetry groups and ensembles in quantum mechanics", *J. Math. Phys.* 3, 1199–1215 (1962).
- C. Eckart, "The application of group theory to the quantum dynamics of monatomic systems", *Rev. Mod. Phys.* 2, 305–380 (1930).
- A. R. Edmonds, *Angular Momentum in Quantum Mechanics*, Princeton University Press, 1957.
- H. I. Ewen and E. M. Purcell, "Observation of a Line in the Galactic Radio Spectrum", *Nature* 168, 356 (1951).
- E. Fermi, *Nuclear Physics*, University of Chicago Press, 1950.
- R. P. Feynman, "Space-time approach to non-relativistic quantum mechanics", *Reviews of Modern Physics* 20, 367–387 (1948).
- R. P. Feynman and A. R. Hibbs, *Quantum Mechanics and Path Integrals*, McGraw-Hill, 1965.
- T. Fukui, Y. Hatsugai and H. Suzuki, "Chern numbers in discretized Brillouin zone: efficient method of computing (spin) Hall conductances", *Journal of the Physical Society of Japan* 74, 1674–1677 (2005).
- G. Gamow, "Zur Quantentheorie des Atomkernes", *Zeitschrift für Physik* 51, 204–212 (1928).
- A. Garg, "Tunnel splittings for one-dimensional potential wells revisited", *American Journal of Physics* 68, 430–437 (2000).
- A. M. Gleason, "Measures on the closed subspaces of a Hilbert space", *J. Math. Mech.* 6, 885–893 (1957).
- W. Gordon, "Die Energieniveaus des Wasserstoffatoms nach der Diracschen Quantentheorie des Elektrons", *Z. Phys.* 48, 11–14 (1928).
- V. Gorini, A. Kossakowski and E. C. G. Sudarshan, "Completely positive dynamical semigroups of N-level systems", *J. Math. Phys.* 17, 821–825 (1976).
- L. K. Grover, "Quantum mechanics helps in searching for a needle in a haystack", *Phys. Rev. Lett.* 79, 325–328 (1997).
- L. P. Hughston, R. Jozsa and W. K. Wootters, "A complete classification of quantum ensembles having a given density matrix", *Phys. Lett. A* 183, 14–18 (1993).
- W. M. Itano, D. J. Heinzen, J. J. Bollinger and D. J. Wineland, "Quantum Zeno effect", *Phys. Rev. A* 41, 2295–2300 (1990).
- O. Klein, "Die Reflexion von Elektronen an einem Potentialsprung nach der relativistischen Dynamik von Dirac", *Z. Phys.* 53, 157–165 (1929).
- H. A. Kramers, "Théorie générale de la rotation paramagnétique dans les cristaux", *Proc. Acad. Sci. Amsterdam* 33, 959–972 (1930).
- W. E. Lamb and R. C. Retherford, "Fine Structure of the Hydrogen Atom by a Microwave Method", *Phys. Rev.* 72, 241–243 (1947).
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- R. E. Langer, "On the connection formulas and the solutions of the wave equation", *Physical Review* 51, 669–676 (1937).
- G. Lindblad, "On the generators of quantum dynamical semigroups", *Commun. Math. Phys.* 48, 119–130 (1976).
- S. Massar and S. Popescu, "Optimal extraction of information from finite quantum ensembles", *Phys. Rev. Lett.* 74, 1259–1263 (1995).
- B. Misra and E. C. G. Sudarshan, "The Zeno's paradox in quantum theory", *J. Math. Phys.* 18, 756–763 (1977).
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press, 2000.
- H. M. Nussenzveig, *Diffraction Effects in Semiclassical Scattering*, Cambridge University Press, 1992.
- A. Peres, "Separability criterion for density matrices", *Phys. Rev. Lett.* 77, 1413–1415 (1996).
- X.-L. Qi, Y.-S. Wu and S.-C. Zhang, "Topological quantization of the spin Hall effect in two-dimensional paramagnetic semiconductors", *Physical Review B* 74, 085308 (2006).
- G. Racah, "Theory of complex spectra. II", *Phys. Rev.* 62, 438–462 (1942).
- E. Rutherford, "The scattering of α and β particles by matter and the structure of the atom", *Philosophical Magazine* 21, 669–688 (1911).
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 2nd ed., Addison-Wesley, 2011.
- L. S. Schulman, *Techniques and Applications of Path Integration*, Wiley, 1981.
- J. Schwinger, "On quantum-electrodynamics and the magnetic moment of the electron", *Phys. Rev.* 73, 416–417 (1948).
- V. Weisskopf and E. Wigner, "Berechnung der natürlichen Linienbreite auf Grund der Diracschen Lichttheorie", *Z. Phys.* 63, 54–73 (1930).
- E. P. Wigner, *Group Theory and Its Application to the Quantum Mechanics of Atomic Spectra*, Academic Press, 1959.
- E. Wigner, "Über die Operation der Zeitumkehr in der Quantenmechanik", *Nachr. Ges. Wiss. Göttingen, Math.-Phys. Kl.* 1932, 546–559 (1932).
- W. K. Wootters and W. H. Zurek, "A single quantum cannot be cloned", *Nature* 299, 802–803 (1982).
- C. Zener, "Non-adiabatic crossing of energy levels", *Proceedings of the Royal Society of London A* 137, 696–702 (1932).
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
- W. H. Zurek, "Decoherence, einselection, and the quantum origins of the classical", *Rev. Mod. Phys.* 75, 715–775 (2003).
