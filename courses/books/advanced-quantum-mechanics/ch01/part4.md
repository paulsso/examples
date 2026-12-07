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

@@OUT 1.21@@

The trace rule sums to 1 on every basis (Exercise 1.17). The squared rule does not; its sums wander between 0.33 and 0.56, never below `1/3`, since three numbers that sum to 1 have squares summing to at least `1/3` by the Cauchy–Schwarz inequality. Gleason's theorem says no cleverer non-linear rule does better.

#### Why d = 2 Is Different

On `ℂ²` a complete set of orthogonal projectors is a pair `{P_n, P_{−n}}` with `P_n = (I + n·σ)/2`, two antipodal points of the Bloch sphere. Different bases share no member, so the frame-function condition says only `μ(n) + μ(−n) = 1`, axis by axis, and links nothing to anything else. Almost no such function has the form `(1 + n·r)/2`. This is why hidden-variable models of one qubit exist (Bell, 1966; Kochen and Specker, 1967). Here is one. The hidden variable is a unit vector `λ`; a pure state with Bloch vector `m` is a distribution of `λ` over the hemisphere `λ·m ≥ 0` with density `(λ·m)/π`; a measurement along `n` gives `+` if `λ·n > 0`. Each `λ` predetermines every outcome, and opposite axes always give opposite results. On average,

    P(+ along n) = (1/π) ∫_{λ·m > 0, λ·n > 0} (λ·m) dΩ = (1 + cos θ)/2,

with `θ` the angle between `m` and `n`. The weight `(λ·m) dΩ` is the area element of the hemisphere projected onto the unit disc perpendicular to `m` (area `π`). The region `λ·n < 0` projects onto half the disc minus half an ellipse with semi-axes 1 and `cos θ`, of area `(π/2)(1 − cos θ)`, and the rest has area `(π/2)(1 + cos θ)`.

**Example 1.22** (A hidden-variable model of one qubit). 200000 seeded samples of `λ` (uniform on the unit disc, lifted to the upper hemisphere, which gives density `(λ·ẑ)/π`), and the frequency of `λ·n > 0` for axes at several angles from `m = ẑ`:

@@OUT 1.22@@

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

@@OUT 1.23@@

Each element has eigenvalues 0 and `2/3`: two thirds of a projector. Even when the input is `|ψ_0⟩`, the trine names it only two times in three.

#### More Outcomes Than Dimensions

Orthogonal projectors have orthogonal ranges whose dimensions add up to `d`, so a projective measurement on `ℂ^d` has at most `d` non-zero outcomes. The trine has three on `ℂ²`. Nor is it a projective measurement with relabelled outcomes: any processing of a two-outcome measurement along `m` gives probabilities that depend on `r` only through `r·m`, whereas the trine's probabilities determine the whole `x–z` part of `r`.

**Example 1.24** (Three outcomes on the state |+⟩). This is THEORY.md's fifth exercise. For `|+⟩`, `r = x̂` and `r·n_k = sin θ_k`, so `p_k = (1 + sin θ_k)/3 = 1/3, 0.622008, 0.044658`. Two mixed inputs test the general formula:

@@OUT 1.24@@

`|+⟩` lies 30° from `n_1` and 150° from `n_2`, and the probabilities follow. The input `r = (0, 0.8, 0)` has `r·n_k = 0` for all `k`: the trine is blind to the `y` component of the Bloch vector. The notebook plots the probabilities around the `x–z` circle.

#### The Anti-Trine

Replacing each trine state by its orthogonal partner gives the **anti-trine**, `E_k^⊥ = (2/3)|ψ_k^⊥⟩⟨ψ_k^⊥| = (I − n_k·σ)/3`, complete for the same reason. Since `⟨ψ_k|E_k^⊥|ψ_k⟩ = 0`, outcome `k` *never* occurs for input `|ψ_k⟩`: the trine guesses which state was sent, the anti-trine rules one out.

**Example 1.25** (The anti-trine never fires on its own state). The conditional probabilities `p(k|j) = ⟨ψ_j|E_k|ψ_j⟩`, built with `trine_povm(anti=True)` for the anti-trine:

@@OUT 1.25@@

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

@@OUT 1.26@@

The rows of `V` are `√(2/3)⟨ψ_k|`: `(√(2/3), 0)`, `(1/√6, 1/√2)` and `(−1/√6, 1/√2)`. Its three rows are not orthogonal in `ℂ²`, but its two columns are orthonormal in `ℂ³`. In a laboratory the third level might be a third path of a photon or a third atomic level, and `U` a network of beam splitters or a sequence of pulses.

#### How Much Can a Measurement Learn?

Alice sends one of the three trine states, each with probability ⅓, and Bob measures. What he learns is the **mutual information** between Alice's label `X` and his outcome `Y` (the computational-physics book, §9.1.2),

    I(X;Y) = H(Y) − H(Y|X),

in bits, computed by the module's `povm_mutual_information`. The quantum limit is the **Holevo bound** (Holevo, 1973): for any measurement on an ensemble `{p_x, ρ_x}`,

    I(X;Y) ≤ χ = S(ρ̄) − Σ_x p_x S(ρ_x),     ρ̄ = Σ_x p_x ρ_x.

For pure states `χ = S(ρ̄)`, so one qubit never conveys more than one bit. The largest `I(X;Y)` over all measurements, the *accessible information*, can lie strictly below `χ`.

**Example 1.27** (How much a measurement learns about the trine). This is THEORY.md's sixth exercise. The average state is `ρ̄ = Σ_k (I + n_k·σ)/6 = I/2`, so `χ = 1` bit. For the trine, the rows of Example 1.25's table are `(2/3, 1/6, 1/6)` up to order and the outcomes are uniform, so with `log₂(3/2) = log₂ 3 − 1` and `log₂ 6 = log₂ 3 + 1`,

    I = log₂ 3 − (2/3)(log₂ 3 − 1) − (1/3)(log₂ 3 + 1) = 2/3 − 1/3 = 1/3 bit.

For the anti-trine the rows are `(0, ½, ½)`, so `H(Y|X) = 1` and `I = log₂ 3 − 1 = log₂(3/2) = 0.5849625` bit:

@@OUT 1.27@@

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
