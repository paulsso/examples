## 1.3 Causality and the Light Cone

The sign of the interval `x·x` is the same in every frame. This sub chapter shows that it decides whether the time order of two events is absolute, and draws the consequence for quantum theory: observables at spacelike separation must commute.

### 1.3.1 Timelike, Lightlike, Spacelike

The light cone of an event divides spacetime into the events it can influence, the events that can influence it, and the rest.

#### The Light Cone

For an event at the origin and another at `x = (t, x)`, there are three cases.

- **Timelike**, `x·x > 0`: a signal slower than light connects them. In some frame both happen at the same place, and there the time between them is the *proper time* `τ = √(x·x)`, which a clock carried from one to the other shows.
- **Lightlike**, `x·x = 0`: only a light signal connects them.
- **Spacelike**, `x·x < 0`: no signal at or below light speed connects them. In some frame they are simultaneous, and there their distance is the *proper distance* `√(−x·x)`.

The lightlike events form the *light cone*. Events inside its forward half are the causal future of the origin, those inside the backward half its causal past, and those outside are "elsewhere". By Exercise 1.7, every observer agrees on the future and the past.

Think of a stone dropped in a still pond. The ripple spreads at a fixed speed, and a leaf cannot respond to the stone before the ripple arrives; in a `(t, x, y)` diagram the ripple's front is a cone. For light the cone is the same for every observer, because `c` is. For ripples it is not, because the water picks out a frame.

**Example 1.13** (Classifying intervals). The program evaluates `x·x` with `minkowski_dot` for five events, classifies each, and gives the proper time or distance:

@@EX 1.13@@

The event `(1, 0.6, 0.8, 0)` lies exactly on the cone. The classification needs a tolerance (`10⁻¹²`), because the lightlike case is an equality that rounding can spoil.

#### Time Order Depends on the Frame

An observer moving with velocity `v` along `x` assigns the time `t′ = γ(t − vx)`. For a timelike pair, `|x| < |t|`, so `|vx| < |t|` and `t′` has the sign of `t` for every observer. For a spacelike pair, `|x| > |t|`, and some `|v| < 1` makes `t − vx` take either sign.

**Example 1.14** (One spacelike event, two time orders). The program follows the timelike event `(1, 0.4)` and the spacelike event `(0.4, 1)` through a family of boosts `boost_matrix(η)`. In the passive reading of §1.2.2, the column `v = tanh η` belongs to an observer moving with velocity `−v`:

@@EX 1.14@@

The timelike event stays in the future for every observer. Its smallest time, `0.916515 = √0.84`, is its proper time, reached in its rest frame at `η = −atanh 0.4`. The spacelike event comes after the origin for some observers, before it for others, and at the same time for the observer moving at `+0.4 = t/x`. Both intervals stay fixed to `4 × 10⁻¹⁶`: each event slides along its own hyperbola, which the notebook draws.

#### A Faster-Than-Light Signal Runs Backwards

Suppose some signal travelled at speed `u > 1`, from the origin to the event `(1, u)`. The two events are spacelike, so some observers see the signal arrive before it is sent.

**Example 1.15** (A signal at twice the speed of light). A signal leaves the origin at `t = 0` and reaches `x = 2` at `t = 1`. The program finds the times of emission and arrival for observers moving along `x`:

@@EX 1.15@@

At `v = 0.5 = 1/u` the events are simultaneous; faster observers see the arrival first, at `t′ = 1.25(1 − 1.2) = −0.25` for `v = 0.6`. Relativity singles out no frame as right, so these observers may say the receiver signalled the transmitter. With two such signals a loop can return a reply before the question is sent (Exercise 1.14), the contradiction of every time-travel story. In a theory that respects relativity, nothing that carries information may leave the light cone.

#### Exercises

**Exercise 1.13.** For a spacelike event `(t, x)` with `0 < t < x`, find the velocity of the observer who sees it simultaneous with the origin, and the distance that observer measures. Check with `(0.4, 1)`.

<details><summary>Answer</summary>

`t′ = γ(t − vx) = 0` for `v = t/x`, and then `x′ = γ(x − vt) = γx(1 − t²/x²) = √(x² − t²)`, the proper distance. For `(0.4, 1)`: `v = 0.4` and `x′ = √0.84 = 0.916515`.

</details>

**Exercise 1.14.** Alice, at rest at `x = 0`, sends a signal at speed 2 to Bob at `x = 2`, which arrives at `t = 1`. Bob replies at once with a signal that travels back at speed 2 *in the frame of an observer moving with velocity* `v` along `x`. Find Alice's clock reading when the reply arrives, and show that for `v > 0.8` it arrives before she sent the first signal.

<details><summary>Answer</summary>

In the moving frame Bob receives at `t′_B = γ(1 − 2v)`, `x′_B = γ(2 − v)`, and Alice's world line is `x′ = −vt′`. The reply `x′ = x′_B − 2(t′ − t′_B)` meets her when `t′(2 − v) = x′_B + 2t′_B = γ(4 − 5v)`. On her world line `t′ = γt`, so `t = (4 − 5v)/(2 − v)`, negative for `v > 0.8`; at `v = 0.9`, `t = −5/11 = −0.4545`. Any speed above 1 allows such a loop, given a fast enough second frame.

</details>

### 1.3.2 Causality in Quantum Theory

In quantum theory, Alice influences Bob if something she does changes the probabilities of Bob's outcomes. Commuting observables rule this out, and interactions are what make operators stop commuting.

#### Commuting Observables Cannot Signal

Let Alice act with operators `A` and Bob with operators `B`. Alice applies a unitary `U_A = e^{iεA}`, and then Bob measures. His expectation value is

    Tr(U_A ρ U_A† B) = Tr(ρ U_A† B U_A),

which equals `Tr(ρB)` if `B` commutes with `U_A`. For a measurement whose result Alice forgets, with projectors `P_k`, the same steps give `Σ_k Tr(ρ P_k B P_k) = Tr(ρB Σ_k P_k) = Tr(ρB)`. If instead `[A, B] ≠ 0`, then

    Tr(ρ e^{−iεA} B e^{iεA}) = Tr(ρB) − iε Tr(ρ[A, B]) + O(ε²),

and Bob can read Alice's choice of `ε` from his average: a signal. In ordinary quantum mechanics Alice and Bob are separate tensor factors, so their operators commute automatically, `(A ⊗ 𝟙)(𝟙 ⊗ B) = (𝟙 ⊗ B)(A ⊗ 𝟙)`. This is the *no-signalling theorem* of the quantum mechanics book (its §12.4.3): entanglement correlates outcomes but carries no message.

**Example 1.16** (Local operations cannot signal). The program prepares the Bell state `(|↑↑⟩ + |↓↓⟩)/√2` and computes Bob's reduced density matrix with `partial_trace`, as in the quantum mechanics book's §12.3.3. Alice then rotates her qubit, or measures `σ_x` and forgets the result. Last, the program applies a *joint* gate, a CNOT that flips Bob's qubit if Alice's is down, to the product state `|+⟩|↑⟩`:

@@EX 1.16@@

Bob's state is `𝟙/2` before and after anything Alice does alone, and her rotation commutes with his `σ_z`. The joint gate changes his `⟨σ_z⟩` from +1 to 0. It is not an operation of Alice's alone: in spacetime terms it is an interaction, and that needs the two parties to meet.

A relativistic theory gives the question "which operators are Alice's?" a spacetime answer: those she can measure in a region around her. If her region and Bob's are spacelike to each other, Example 1.15 forbids influence, and the argument above says what that requires. Every observable `O₁(x)` at `x` must commute with every `O₂(y)` at `y`,

    [O₁(x), O₂(y)] = 0    whenever (x − y)² < 0.

This is *microcausality*. It says nothing about timelike separation, where the commutator can be nonzero because one event can influence the other. It is also a demand about operators at spacetime points, so it presupposes that such operators exist. The position and momentum of one particle do not supply them. A field `φ(x)` is, by construction, an operator at each point; Chapter 3 builds it and Chapter 4 proves that it commutes at spacelike separation.

#### Interactions Spread Commutators

Operators that commute at one time can fail to later. In the Heisenberg picture `A(t) = e^{iHt}A e^{−iHt}`, and if `H` couples Alice's system to Bob's, `A(t)` acquires parts that act on Bob's, so `[A(t), B]` grows. On a lattice of spins with nearest-neighbour couplings the growth proceeds at a finite speed, with only exponentially small tails ahead of a front (Lieb and Robinson (1972)). Think of a line of people passing buckets: a bucket reaches the tenth person only after nine handovers. Relativistic field theory sharpens "exponentially small" to exactly zero, with the light cone as the front.

**Example 1.17** (A commutator that grows). Two qubits with the coupling `H = J σ_x ⊗ σ_x`; Alice has `A = σ_z ⊗ 𝟙`, Bob has `B = 𝟙 ⊗ σ_z`. Since `σ_x ⊗ σ_x` anticommutes with `A`, `A(t) = A(cos 2Jt − i sin 2Jt σ_x ⊗ σ_x)`, and the commutator with `B` has norm `2|sin 2Jt|` (Exercise 1.16). The program evolves `A` with the exact propagator and computes the norm with `qft.commutator`:

@@EX 1.17@@

The commutator is zero at `t = 0`, grows linearly, and peaks at 2 when `Jt = π/4`, where `A(t) = −i(σ_zσ_x) ⊗ σ_x` acts on Bob's qubit with full weight. Two qubits have no space between them, so there is no delay. In a field theory, `A` and `B` at a distance `r` would commute exactly until `t = r`.

#### Exercises

**Exercise 1.15.** Show that `Tr_A[(U_A ⊗ 𝟙)ρ(U_A ⊗ 𝟙)†] = Tr_A ρ` for any `ρ` on `H_A ⊗ H_B` and unitary `U_A`.

<details><summary>Answer</summary>

In a product basis `(Tr_A X)_{bb′} = Σ_a X_{ab,ab′}`, and here `X_{ab,ab′} = Σ_{a′a″} U_{aa′}ρ_{a′b,a″b′}U*_{aa″}`. Summing over `a` gives `(U†U)_{a″a′} = δ_{a″a′}`, so `(Tr_A X)_{bb′} = Σ_{a′}ρ_{a′b,a′b′}`.

</details>

**Exercise 1.16.** Derive `‖[A(t), B]‖ = 2|sin 2Jt|` for Example 1.17.

<details><summary>Answer</summary>

`H` anticommutes with `A`, so `A(t) = Ae^{−2iHt}`, and `(σ_x ⊗ σ_x)² = 𝟙` gives `e^{−2iHt} = cos 2Jt − i sin 2Jt σ_x ⊗ σ_x`. The cosine part commutes with `B`; the rest gives `−i sin 2Jt (σ_zσ_x) ⊗ [σ_x, σ_z] = −i sin 2Jt (iσ_y) ⊗ (−2iσ_y) = −2i sin 2Jt σ_y ⊗ σ_y`, and `σ_y ⊗ σ_y` is unitary.

</details>

**Exercise 1.17.** Observables at spacelike separation can commute and still be correlated, `⟨AB⟩ ≠ ⟨A⟩⟨B⟩`. Why is that no violation of causality? Use the Bell state of Example 1.16.

<details><summary>Answer</summary>

There `⟨σ_z ⊗ σ_z⟩ = 1` while `⟨σ_z ⊗ 𝟙⟩ = ⟨𝟙 ⊗ σ_z⟩ = 0`. The correlation shows only when the two records are compared, which needs a signal at most at light speed; Bob's own statistics do not depend on Alice. Causality forbids influence, not correlation. The vacuum of a field is correlated at spacelike separation too (Example 1.24), while its commutator vanishes.

</details>

