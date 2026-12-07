## 1.3 Causality and the Light Cone

The interval `x·x` is the same in every frame, so its sign is a frame-independent property of a pair of events. This sub chapter shows that the sign decides whether the time order of the two events is absolute, and draws the consequence for quantum theory: observables at spacelike separation must commute.

### 1.3.1 Timelike, Lightlike, Spacelike

The light cone of an event divides spacetime into the events it can influence, the events that can influence it, and the rest.

#### The Light Cone

Take an event at the origin and another at `x = (t, x)`. There are three cases.

- **Timelike**, `x·x > 0`: `|x| < |t|`, so a signal slower than light can connect the two events. There is a frame in which both happen at the same place, and in it the time between them is the *proper time* `τ = √(x·x)`, the time a clock carried from one to the other would show.
- **Lightlike**, `x·x = 0`: only a light signal connects them.
- **Spacelike**, `x·x < 0`: `|x| > |t|`, so no signal at or below the speed of light connects them. There is a frame in which they are simultaneous, and in it their distance is the *proper distance* `√(−x·x)`.

The lightlike events form a double cone in the `(t, x)` diagram, the *light cone*, with the forward half `t > 0` and the backward half `t < 0`. Events inside the forward cone are the *causal future* of the origin, events inside the backward cone its *causal past*, and events outside are *elsewhere*. Exercise 1.8 showed that proper orthochronous transformations map the forward cone onto itself. So the future and the past of an event are the same for every observer.

The everyday analogy is a stone dropped in a still pond. The ripple spreads outwards at a fixed speed, and a leaf on the water cannot know about the stone until the ripple arrives. In the `(t, x, y)` diagram of the pond, the ripple's front traces a cone. A leaf that moves before the ripple reaches it cannot be moving because of the stone. For light the cone is the same for every observer, because `c` is the same in every frame; for water ripples it is not, because the water defines a preferred frame.

**Example 1.16** (Classifying intervals). The program evaluates `x·x` with `minkowski_dot` for five events, classifies each, and gives its proper time or proper distance:

@@EX 1.16@@

The first two events mirror each other: swapping `t` and `x` flips the sign of the interval. The event `(1, 0.6, 0.8, 0)` is at distance 1 at time 1, exactly on the cone. The event `(1, 1, 1, 1)` is at distance `√3` at time 1, outside it. The classification needs a tolerance (`10⁻¹²` here), because the lightlike case is an equality that rounding can spoil.

#### Time Order Depends on the Frame

For a spacelike pair, the sign of the time difference is not invariant. A boost changes the time coordinate to `t′ = γ(t − vx)` (for an observer moving with velocity `v` along `x`), and for `|x| > |t|` a velocity `|v| < 1` can make `t − vx` take either sign. For a timelike pair `|x| < |t|`, so `|vx| < |t|` and `t′` has the sign of `t` for every observer.

**Example 1.17** (One spacelike event, two time orders). The program follows a timelike event `(1, 0.4)` and a spacelike event `(0.4, 1)` through a family of boosts `boost_matrix(η)`. In the passive reading of §1.2.2 the column `v = tanh η` belongs to an observer moving with velocity `−v`:

@@EX 1.17@@

The timelike event stays in the future for every observer. Its smallest time coordinate, `0.916515`, occurs in its own rest frame, at `η = −atanh 0.4`, where it equals the proper time `√0.84` of Example 1.16. The spacelike event has `t′ > 0` for some observers, `t′ < 0` for others, and `t′ = 0` for the observer moving with velocity `+0.4 = t/x`. The interval `x·x = ±0.84` stays fixed to `4 × 10⁻¹⁶` along the whole family: each event slides along its own hyperbola. The notebook draws the two hyperbolas, with the spacelike one crossing the `x` axis.

#### A Faster-Than-Light Signal Runs Backwards

Why does this matter? Suppose some signal could travel faster than light, at speed `u > 1`. Send it from the origin to the event `(1, u)`. That pair of events is spacelike, so some observers see it arrive before it is sent. In their frame the cause follows the effect.

**Example 1.18** (A signal at twice the speed of light). A signal leaves the origin at `t = 0` and arrives at `x = 2` at `t = 1`. The program finds the emission and arrival times seen by observers moving along `x` at several speeds:

@@EX 1.18@@

For an observer moving at `v = 0.5 = 1/u` the two events are simultaneous, and for faster observers the arrival comes first: at `v = 0.6`, `t′ = 1.25 × (1 − 1.2) = −0.25`. Nothing in relativity singles out one frame as "right", so these observers would be entitled to say that the receiver sent the signal backwards to the transmitter. With two such signals one can build a loop that returns to the transmitter before it transmits (Exercise 1.16), and the logical contradiction is the same one as in every time-travel story. The conclusion is that, in a theory that respects relativity, nothing that carries information may travel outside the light cone.

#### Exercises

**Exercise 1.15.** For a spacelike event `(t, x)` with `0 < t < x`, find the velocity of the observer who sees it simultaneous with the origin, and the distance that observer measures. Check with the event `(0.4, 1)`.

<details><summary>Answer</summary>

`t′ = γ(t − vx) = 0` for `v = t/x`. Then `x′ = γ(x − vt) = γx(1 − t²/x²) = √(x² − t²)`, the proper distance. For `(0.4, 1)`: `v = 0.4` and `x′ = √0.84 = 0.916515`, as in Examples 1.16 and 1.17.

</details>

**Exercise 1.16.** Alice, at rest at `x = 0`, sends a signal at speed 2 to Bob, at `x = 2`, which arrives at `t = 1` (Example 1.18). Bob replies at once with a signal that travels back towards Alice at speed 2 *in the frame of an observer moving with velocity* `v` along `x`. Find the time on Alice's clock when the reply reaches her, and show that for `v > 0.8` it arrives before she sent the first signal.

<details><summary>Answer</summary>

In the moving frame, Bob receives at `t′_B = γ(1 − 2v)`, `x′_B = γ(2 − v)`, and Alice's world line is `x′ = −vt′`. The reply is `x′ = x′_B − 2(t′ − t′_B)`, and it meets Alice when `t′(2 − v) = x′_B + 2t′_B = γ(4 − 5v)`. On Alice's world line `t′ = γt`, so her clock reads `t = (4 − 5v)/(2 − v)`. This is negative for `v > 0.8`: at `v = 0.9`, `t = −5/11 = −0.4545`. The reply reaches Alice before she sends the message it answers. Any speed above 1 allows such a loop, given a fast enough second frame.

</details>

**Exercise 1.17.** Show that a lightlike event `(t, x)` with `t > 0` has `t′ > 0` in every frame, and that its time coordinate can be made as small as one wishes. What does this say about the frequency of a photon?

<details><summary>Answer</summary>

`t′ = γ(t − vx)` with `|x| = t` gives `t′ = γt(1 − v cos θ) > 0` for `|v| < 1`. Along the ray's direction, `t′ = t√((1 − v)/(1 + v)) → 0` as `v → 1`. Applied to a photon's four-momentum, this is the Doppler factor of Example 1.10: a photon's energy can be made arbitrarily small by an observer chasing it, but never zero or negative. A photon has no rest frame.

</details>

### 1.3.2 Causality in Quantum Theory

In quantum theory "influence" has a precise meaning. Alice influences Bob if something she does changes the probabilities of Bob's measurement outcomes. This section shows that commuting observables rule this out, and that interactions are what make operators stop commuting.

#### Commuting Observables Cannot Signal

Suppose Alice can act on a system with operators `A` and Bob with operators `B`. Alice may measure `A` and forget the result, or apply a unitary `U_A = e^{iεA}`. Bob then measures `B`. If every `A` commutes with every `B`, then nothing Alice does changes Bob's statistics. To see it for the unitary, write Bob's expectation value after Alice's operation as

    Tr(U_A ρ U_A† B) = Tr(ρ U_A† B U_A) = Tr(ρ B),

since `B` commutes with `U_A`. For a non-selective measurement, with projectors `P_k` onto Alice's outcomes, the same algebra gives `Σ_k Tr(P_k ρ P_k B) = Σ_k Tr(ρ P_k B P_k) = Tr(ρ B Σ_k P_k) = Tr(ρB)`. If, on the other hand, `[A, B] ≠ 0`, then to first order in `ε`

    Tr(ρ e^{−iεA} B e^{iεA}) = Tr(ρB) − iε Tr(ρ[A, B]) + O(ε²),

and Bob can see Alice's choice of `ε` in his average: that is a signal.

In ordinary quantum mechanics Alice and Bob are usually distinguishable subsystems, with the Hilbert space a tensor product `H_A ⊗ H_B`, and their operators commute automatically, since `(A ⊗ 𝟙)(𝟙 ⊗ B) = A ⊗ B = (𝟙 ⊗ B)(A ⊗ 𝟙)`. This is the *no-signalling theorem* of the quantum mechanics book (its §12.4.3): entanglement gives correlations, but those correlations cannot carry a message.

**Example 1.19** (Local operations cannot signal). The program prepares the Bell state `(|↑↑⟩ + |↓↓⟩)/√2` and computes Bob's reduced density matrix `ρ_B` with the module's `partial_trace`, the operation of the quantum mechanics book's §12.3.3. It then lets Alice rotate her qubit, or measure `σ_x` and forget the result, and recomputes `ρ_B`. Last, it applies a *joint* gate (a CNOT, which flips Bob's qubit if Alice's is down) to the product state `|+⟩|↑⟩`:

@@EX 1.19@@

Bob's state is `𝟙/2` and stays `𝟙/2` to rounding after anything Alice does on her own. The commutator of her rotation with Bob's `σ_z` is zero. The joint gate is different: it is not an operator of Alice's alone, and Bob's `⟨σ_z⟩` drops from +1 to 0. In spacetime terms a joint gate is an interaction, and an interaction needs the two parties to meet.

#### Microcausality

In a relativistic theory the question "which operators are Alice's?" has a spacetime answer. Alice's operators are those she can measure in a region of spacetime around her, Bob's those in a region around him. If the two regions are spacelike to each other, Example 1.18 says that no influence may pass between them, and the argument above says what this requires: every observable `O₁(x)` localized at `x` must commute with every observable `O₂(y)` localized at `y`,

    [O₁(x), O₂(y)] = 0    whenever (x − y)² < 0.

This is called *microcausality*, or *local commutativity*. Note that it says nothing about timelike separation. There the commutator can be, and usually is, nonzero, because then one event can influence the other.

Microcausality is a strong demand. It is about operators at spacetime points, and so it presupposes that there *are* operators at spacetime points. A theory whose only operators are the position and momentum of one particle has no natural way to say what "an observable at `x`" is. Sub chapter 1.4 shows that the obvious relativistic one-particle theory indeed violates causality. A field `φ(x)` is, by construction, an operator at each spacetime point. Chapter 3 builds the free field, and Chapter 4 proves that `[φ(x), φ(y)] = 0` at spacelike separation.

#### Interactions Spread Commutators

How can two operators that commute at one time fail to commute later? Through the time evolution. In the Heisenberg picture an operator evolves as `A(t) = e^{iHt}A e^{−iHt}`. If `H` couples Alice's system to Bob's, then `A(t)` picks up pieces that act on Bob's system, and `[A(t), B]` becomes nonzero. In a lattice of spins with nearest-neighbour couplings, this spreading proceeds at a finite speed, with only exponentially small tails ahead of a front (Lieb and Robinson (1972)). Relativistic field theory sharpens "exponentially small" to exactly zero: the front is the light cone, and nothing leaks ahead of it.

Picture a row of people passing buckets along a line. A bucket handed to the first person reaches the tenth only after nine handovers. The coupling to neighbours fixes a maximum speed for the buckets. Microcausality is the statement that in the field, the "handovers" happen at every point of space and never faster than light.

**Example 1.20** (A commutator that grows). Two qubits with the coupling `H = J σ_x ⊗ σ_x`. Alice's observable is `A = σ_z ⊗ 𝟙` and Bob's is `B = 𝟙 ⊗ σ_z`. Because `σ_x ⊗ σ_x` anticommutes with `A`, the Heisenberg operator is `A(t) = A e^{−2iHt} = A(cos 2Jt − i sin 2Jt σ_x ⊗ σ_x)`, and the commutator with `B` has the operator norm `2|sin 2Jt|` (Exercise 1.19). The program evolves `A` with the exact propagator and computes the norm with `qft.commutator`:

@@EX 1.20@@

At `t = 0` the commutator vanishes: `A` and `B` act on different qubits. As soon as the coupling acts, it grows, linearly at first, reaching its maximum 2 at `Jt = π/4`, where `A(t) = −i(σ_zσ_x) ⊗ σ_x` acts on Bob's qubit with full weight. With two qubits there is no space between them and no delay. In a field theory, `A` and `B` would be at points a distance `r` apart, and the commutator would stay exactly zero until `t = r`.

#### Exercises

**Exercise 1.18.** Show that for any density matrix `ρ` on `H_A ⊗ H_B` and any unitary `U_A` on `H_A`, `Tr_A[(U_A ⊗ 𝟙)ρ(U_A ⊗ 𝟙)†] = Tr_A ρ`.

<details><summary>Answer</summary>

In a product basis, `(Tr_A X)_{bb′} = Σ_a X_{ab,ab′}`. With `X = (U ⊗ 𝟙)ρ(U† ⊗ 𝟙)`, `X_{ab,ab′} = Σ_{a′a″} U_{aa′} ρ_{a′b,a″b′} U*_{aa″}`, and summing over `a` gives `Σ_a U*_{aa″}U_{aa′} = (U†U)_{a″a′} = δ_{a″a′}`. So `(Tr_A X)_{bb′} = Σ_{a′} ρ_{a′b,a′b′}`. This is the matrix form of Example 1.19.

</details>

**Exercise 1.19.** Derive `‖[A(t), B]‖ = 2|sin 2Jt|` for Example 1.20.

<details><summary>Answer</summary>

`H` anticommutes with `A`, so `e^{iHt}A = Ae^{−iHt}` and `A(t) = Ae^{−2iHt}`. Since `(σ_x ⊗ σ_x)² = 𝟙`, `e^{−2iHt} = cos 2Jt − i sin 2Jt σ_x ⊗ σ_x`. The `cos` part commutes with `B`. The rest gives `−i sin 2Jt [σ_zσ_x ⊗ σ_x, 𝟙 ⊗ σ_z] = −i sin 2Jt (σ_zσ_x) ⊗ [σ_x, σ_z]`, and `σ_zσ_x = iσ_y`, `[σ_x, σ_z] = −2iσ_y`, so the commutator is `−2i sin 2Jt σ_y ⊗ σ_y`. `σ_y ⊗ σ_y` is unitary, so the norm is `2|sin 2Jt|`.

</details>

**Exercise 1.20.** Two observables at spacelike separation that commute can still be correlated: `⟨AB⟩ ≠ ⟨A⟩⟨B⟩`. Explain why this does not contradict causality, using the Bell state of Example 1.19.

<details><summary>Answer</summary>

In the Bell state `⟨σ_z ⊗ σ_z⟩ = 1` while `⟨σ_z ⊗ 𝟙⟩ = ⟨𝟙 ⊗ σ_z⟩ = 0`: the outcomes are perfectly correlated. But the correlation is visible only when Alice's and Bob's records are compared, which needs a signal at most at the speed of light. Bob's own statistics, `ρ_B = 𝟙/2`, do not depend on Alice. Causality forbids influence, not correlation. In field theory the vacuum itself has correlations at spacelike separation (Example 1.27), while the commutator vanishes.

</details>

