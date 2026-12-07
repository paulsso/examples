# Chapter 5 — Interacting Fields, Wick's Theorem and Feynman Diagrams

Every field in this book so far has been free: a mattress of springs whose normal modes never talk to each other. A quantum put into one mode stays there forever and never scatters. Real particles collide, decay and create new particles, and that needs an *interaction*, a term in the Hamiltonian that couples the modes. This chapter adds the simplest one, a quartic self-interaction `(λ/4!)φ⁴`, and builds the machinery that turns it into numbers.

The plan is short. The interacting theory cannot be solved, but the free theory can, and the interaction-picture field *is* the free field. Every correlation function becomes a series of vacuum expectation values of time-ordered products of free fields. Wick's theorem evaluates each one as a sum over ways of pairing the fields, and each pair is the Feynman propagator `D_F` of [Chapter 4](04-propagators.md#432-retarded-feynman-and-advanced). A Feynman diagram is a picture of one class of pairings: diagrams are bookkeeping for Wick contractions, and they turn a combinatorial explosion into a short list of graphs.

After this chapter you will be able to derive the Gell-Mann–Low formula, prove and use Wick's theorem, draw the φ⁴ diagrams at low order, compute symmetry factors in two independent ways, and explain why vacuum bubbles drop out and why `ln Z` keeps only connected diagrams. The last sub chapter shrinks spacetime to a point. What is left is an ordinary integral whose series counts Feynman diagrams exactly and whose exact value we know, and it shows that the perturbation series of field theory does not converge: it is asymptotic, excellent at weak coupling and useless at strong coupling.

The module `qft.py` provides the zero-dimensional integral, its series and the diagram enumerator `phi4_wick_diagrams`. The book's program `book/examples/ch05.py` adds a second laboratory, one field mode as a matrix in a truncated Fock space, where every formula can be checked against exact quantum mechanics. Units are natural, the metric is `(+, −, −, −)`, and one-particle states are normalized as `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`, as in [§3.3.1](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states). The notebook `notebooks/ch05-feynman-diagrams.ipynb` draws the diagrams and plots the series.

## 5.1 The Interaction Picture and the Dyson Series

The first task is to write the evolution of an interacting theory in terms of free fields. The interaction picture splits it in two: the free part moves the operators, and what is left over moves the states. The left-over evolution is the Dyson series of the advanced quantum mechanics book, §4.1.2, now run from the infinite past to the infinite future.

### 5.1.1 The Free Part and the Interaction

This section sets up the theory, counts the dimensions of its coupling, and defines the field that perturbation theory works with.

#### The φ⁴ Theory

The Lagrangian density of a real scalar with a quartic self-interaction is

    ℒ = ½ ∂_μφ ∂^μφ − ½ m²φ² − (λ/4!) φ⁴.

The new term has no derivatives, so the canonical momentum is still `π = ∂_tφ` and the Hamiltonian is

    H = ∫d³x [ ½π² + ½(∇φ)² + ½m²φ² ] + ∫d³x (λ/4!) φ⁴ = H₀ + H_int.

`H₀` is the free Hamiltonian, a sum of oscillators ([Chapter 3](03-canonical-quantization.md)); `H_int` couples them. In the mattress picture each spring now stiffens when stretched far, in proportion to the fourth power of the stretch, and waves sent into the mattress scatter off each other.

Why this term? It is the lowest power that keeps the energy bounded below for `λ > 0` (a cubic term falls without limit for one sign of `φ`). It respects `φ → −φ`. And its coupling is dimensionless in four dimensions. In natural units the action is dimensionless, so `ℒ` has mass dimension `d` in `d` spacetime dimensions. The kinetic term then fixes `[φ] = (d − 2)/2`, and a coupling `g_n` of `φⁿ` has `[g_n] = d − n(d − 2)/2`. The `4!` is a convention that pays for itself: the four identical fields at a vertex can be attached to four lines in `4!` ways, and [§5.3.2](#532-symmetry-factors) shows the factor cancelling that count.

**Example 5.1** (The mass dimension of a coupling). The program tabulates `[φ]` and the dimensions of the couplings of `φ³`, `φ⁴` and `φ⁶`, and checks that each vanishes exactly at `d = 2n/(n − 2)`:

```text
--- Example 5.1: The mass dimension of a coupling
```

In `d = 4` the field has the dimension of a mass and `λ` is a pure number, so the expansion parameter is `λ` itself, with no energy scale attached. The `φ⁶` coupling has dimension `−2`: it must be written `1/M²`, its effects grow like `(E/M)²`, and the theory can only hold below the scale `M`, like Fermi's theory of the weak interaction.

#### The Interaction-Picture Field

Three pictures describe one evolution and differ in what carries the time dependence (the advanced quantum mechanics book, §4.1.1):

| Picture | States evolve with | Operators evolve with |
|---|---|---|
| Schrödinger | `H` | nothing |
| Heisenberg | nothing | `H` |
| interaction | `H_I(t)`, what `H₀` leaves | `H₀` |

With all three agreeing at `t = 0`, the interaction-picture field is

    φ_I(t, x) = e^{iH₀t} φ(0, x) e^{−iH₀t}.

Because `H₀` is free, `φ_I` is exactly the free field of [§3.2.1](03-canonical-quantization.md#321-the-mode-expansion-of-the-field), with its mode expansion, vacuum `|0⟩` and propagators. The true Heisenberg field is related to it by

    φ(t, x) = U†(t, 0) φ_I(t, x) U(t, 0),     U(t, 0) = e^{iH₀t} e^{−iHt}.

Differentiating, and inserting `1 = e^{−iH₀t}e^{iH₀t}`,

    i ∂_t U = e^{iH₀t}(H − H₀)e^{−iH₀t} · e^{iH₀t}e^{−iHt} = H_I(t) U,     H_I(t) = ∫d³x (λ/4!) φ_I(t, x)⁴.

The interaction-picture Hamiltonian is the interaction written with free fields, which is what makes perturbation theory computable. The interaction picture is a camera panning with a train: whatever motion it still sees is not the train's.

The program's laboratory is one field mode. A free field is a collection of oscillators, and a single mode of frequency `ω` is a field theory in `0 + 1` dimensions with field operator `x = (a + a†)/√(2ω)` and `H₀ = ω(a†a + ½)`. Adding `(λ/4!)x⁴` gives the anharmonic oscillator of the quantum mechanics book, §11.2, read as an interacting field theory.

**Example 5.2** (The interaction picture for one anharmonic mode). With `ω = λ = 1` in 60 number states, the program compares `x_I(t)` with the free solution `x cos ωt + (p/ω)sin ωt`, and tests `i∂_tU = H_I(t)U` by central differences of step `h`:

```text
--- Example 5.2: The interaction picture for one anharmonic mode
```

The interaction-picture coordinate oscillates exactly as a free one, although `H` is anharmonic. The residual of the equation for `U` is the `O(h²)` error of the difference quotient: it falls by exactly 4 when `h` halves.

#### Exercises

**Exercise 5.1.** Find the mass dimension of the couplings of `φ⁴` and `φ⁶` in three spacetime dimensions and of `φ³` in six. Which are dimensionless?

<details><summary>Answer</summary>

In `d = 3`, `[φ] = ½`, so `[g_4] = 3 − 2 = 1` and `[g_6] = 3 − 3 = 0`. In `d = 6`, `[φ] = 2` and `[g_3] = 6 − 6 = 0`. The `φ⁶` coupling in three dimensions and the `φ³` coupling in six are dimensionless, like `λ` in four.

</details>

**Exercise 5.2.** Show that `φ_I` obeys the free Klein–Gordon equation, while the Heisenberg field obeys `(□ + m²)φ = −(λ/3!)φ³`.

<details><summary>Answer</summary>

`φ_I` evolves with `H₀`, so `∂_tφ_I = i[H₀, φ_I] = π_I` and `∂_tπ_I = i[H₀, π_I] = ∇²φ_I − m²φ_I`, by `[φ(x), π(y)] = iδ³(x − y)`. The Heisenberg field evolves with `H`, and `i[H_int, π(x)] = −(λ/4!)·4φ³(x)` adds `−(λ/3!)φ³` to `∂_tπ`: the Euler–Lagrange equation of ℒ.

</details>

### 5.1.2 The Dyson Series

The equation `i∂_tU = H_I(t)U` is a Schrödinger equation with a time-dependent Hamiltonian. This section solves it as a series, tests the series on a mode driven by a source, and explains the time ordering.

#### Iterating the Equation for U

The evolution operator from `t₀` to `t` obeys `i∂_tU(t, t₀) = H_I(t)U(t, t₀)` with `U(t₀, t₀) = 1`, which integrates to `U(t, t₀) = 1 − i∫_{t₀}^{t}dt₁ H_I(t₁)U(t₁, t₀)`. Substituting the equation into itself again and again gives

    U(t, t₀) = 1 + (−i)∫_{t₀}^{t} dt₁ H_I(t₁) + (−i)² ∫_{t₀}^{t} dt₁ ∫_{t₀}^{t₁} dt₂ H_I(t₁)H_I(t₂) + … ,

with the factors at `t ≥ t₁ ≥ t₂ ≥ …`, latest on the left. The system evolves freely between kicks by the interaction, and the amplitude sums over all numbers and times of kicks.

The cleanest test is a mode driven by a classical source, `H_int = J(t)x`, the model of a current that radiates. The amplitude `⟨0|U(∞, −∞)|0⟩` that the vacuum survives is the *vacuum persistence amplitude*. Its odd orders vanish, since `⟨0|x_I|0⟩ = 0`. For `t₁ > t₂`, `⟨0|x_I(t₁)x_I(t₂)|0⟩ = e^{−iω(t₁−t₂)}/(2ω)`, so the second-order term is

    A = (−i)² ∫dt₁∫^{t₁}dt₂ J(t₁)J(t₂) e^{−iω(t₁−t₂)}/(2ω) = −½ ∫dt₁∫dt₂ J(t₁)J(t₂) G_F(t₁ − t₂),

with `G_F(t) = e^{−iω|t|}/(2ω)`, the one-mode Feynman propagator of [§4.4.1](04-propagators.md#441-exact-results-at-finite-ε).

**Example 5.3** (Dyson series for a mode driven by a source). With `J(t) = ½e^{−t²/2}` and `ω = 1`, the program integrates the Schrödinger equation from `t = −10` to `10` in 40 number states and compares the vacuum amplitude with the series:

```text
--- Example 5.3: Dyson series for a mode driven by a source
```

Second order is off by 0.04, fourth by 0.004, and `exp(A)` agrees to all digits. The fourth-order term is exactly `A²/2`, because Wick's theorem pairs four `x`'s in three ways ([§5.2.2](#522-the-theorem-and-its-proof)), and [§5.3.3](#533-connected-diagrams-and-vacuum-bubbles) shows that such exponentiation is general. The last line has a physical reading: the probability of emitting nothing is `e^{−N̄}` with `N̄ = |J̃(ω)|²/(2ω)`, where `J̃(ω) = ∫J(t)e^{iωt}dt`. The emitted quanta are Poisson distributed, as in a coherent state (the quantum mechanics book, §5.3): a classical current radiates a coherent state.

#### Time Ordering and the 1/n!

Each nested integral covers the simplex `t₁ ≥ t₂ ≥ … ≥ t_n`, one of `n!` congruent pieces of the cube `[t₀, t]ⁿ`. The *time-ordered product* `T{H_I(t₁)…H_I(t_n)}` rearranges the factors so that later times stand to the left. On each piece of the cube, `T` produces the same ordered integrand, so the cube integral of the `T`-product is `n!` times the simplex integral:

    U(t, t₀) = T exp(−i∫_{t₀}^{t}dt′ H_I(t′)) = Σ_n (−i)ⁿ/n! ∫dt₁…dt_n T{H_I(t₁)…H_I(t_n)}.

The `1/n!` is the price of integrating over the whole cube. It returns in [§5.3.2](#532-symmetry-factors), where it cancels against the `n!` labellings of the vertices of a diagram. With `H_I = ∫d³x ℋ_I`, the exponent is `−i∫d⁴x ℋ_I(x)`, an integral over spacetime. For spacelike separated points the time order depends on the frame, but there the densities commute ([§4.2.1](04-propagators.md#421-a-c-number-commutator)), so `T` is unambiguous.

If the `H_I(t)` commuted at different times, `T` could be dropped. They do not, and the difference is physical.

**Example 5.4** (Forgetting the time ordering). The program evaluates the second-order term of Example 5.3 without `T`, as `(−i)²/2·⟨0|(∫J x_I dt)²|0⟩`:

```text
--- Example 5.4: Forgetting the time ordering
```

The real parts agree: `−|J̃(ω)|²/(4ω)`, which fixes the emission probability. The difference is purely imaginary, and the program checks it against the integral of the commutator `[x_I(t₁), x_I(t₂)] = −i sin(ω(t₁ − t₂))/ω`. It is a phase, the energy shift of the vacuum while the source acts. Without `T`, the probability would be right and the energy wrong.

#### Exercises

**Exercise 5.3.** Check the `1/n!` for `n = 3`: into how many simplices does the cube `[0, t]³` divide, and why are their integrals equal after time ordering?

<details><summary>Answer</summary>

Into `3! = 6`, one per ordering of `t₁, t₂, t₃`. On the piece where, say, `t₂ > t₃ > t₁`, `T{H(t₁)H(t₂)H(t₃)} = H(t₂)H(t₃)H(t₁)`, and renaming the variables maps the piece and its integrand onto the standard simplex. Each piece gives the nested integral.

</details>

**Exercise 5.4.** For the source of Example 5.3, compute `N̄` and the probability of emitting exactly one quantum.

<details><summary>Answer</summary>

`J̃(ω) = J₀√(2π)τe^{−ω²τ²/2} = 0.5·2.5066·0.6065 = 0.7602`, so `N̄ = 0.7602²/2 = 0.2889`. The vacuum survives with `e^{−0.2889} = 0.7491`, as Example 5.3 prints, and one quantum is emitted with `N̄e^{−N̄} = 0.2164`.

</details>

### 5.1.3 The Interacting Vacuum and the Gell-Mann–Low Formula

Correlation functions are expectation values in the interacting vacuum `|Ω⟩`, the ground state of `H`, which we do not know; we know only the free vacuum `|0⟩`. This section turns one into the other and derives the formula on which perturbation theory rests.

#### Projecting onto |Ω⟩

Expand `|0⟩` in eigenstates of `H`:

    e^{−iHT}|0⟩ = e^{−iE_ΩT}|Ω⟩⟨Ω|0⟩ + Σ_{n≠Ω} e^{−iE_nT}|n⟩⟨n|0⟩.

For real `T` the excited terms oscillate forever. Let `T` run to infinity slightly below the real axis, `T → ∞(1 − iε)`. Every term gains `e^{−εE_nT}`, and the excited states die faster than the ground state, so

    |Ω⟩ = lim_{T→∞(1−iε)} e^{−iHT}|0⟩ / (e^{−iE_ΩT}⟨Ω|0⟩).

The `iε` is a small friction that damps everything except the slowest-decaying component, the ground state, and it is the same `iε` that picked the Feynman contour in [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced). Since `H₀|0⟩ = 0`, `e^{−iHT}|0⟩ = e^{−iHT}e^{iH₀T}|0⟩ = U(0, −T)|0⟩`: the projection is interaction-picture evolution from the far past (Gell-Mann and Low 1951). It needs only `⟨Ω|0⟩ ≠ 0`.

**Example 5.5** (Imaginary time projects onto the interacting vacuum). Rotating fully, `T = −iτ`, makes the factors pure decays `e^{−Hτ}`, as in the imaginary-time path integral of the advanced quantum mechanics book, §8.3. The program applies `e^{−Hτ}` to `|0⟩` for the anharmonic mode with `λ = 1` and measures what is not yet `|Ω⟩`:

```text
--- Example 5.5: Imaginary time projects onto the interacting vacuum
```

The free vacuum already overlaps the true one by 99.87 %. The rest dies by `e^{2(E₂ − E₀)} = 98.4` per unit of `τ`, set by the *second* excited level because `x⁴` is even and connects `|0⟩` only to even states. The first step falls faster, by 112, because higher even states die faster still.

#### The Correlation-Function Formula

For `x⁰ > y⁰`, write the Heisenberg fields as `φ(x) = U(0, x⁰)φ_I(x)U(x⁰, 0)` and insert the projection for `|Ω⟩` and `⟨Ω|`. With `U(t₁, t₂)U(t₂, t₃) = U(t₁, t₃)`,

    ⟨Ω|φ(x)φ(y)|Ω⟩ = ⟨0|U(T, x⁰) φ_I(x) U(x⁰, y⁰) φ_I(y) U(y⁰, −T)|0⟩ / (|⟨Ω|0⟩|² e^{−iE_Ω·2T}).

The operators stand in time order. The same projection applied to `⟨Ω|Ω⟩ = 1` gives `|⟨Ω|0⟩|²e^{−iE_Ω·2T} = ⟨0|U(T, −T)|0⟩`, which replaces the unknown denominator. Each `U` is a time-ordered exponential and the intervals are already in order, so the numerator is one time-ordered product. For any number of fields,

    ⟨Ω|T φ(x₁)…φ(x_k)|Ω⟩ = ⟨0|T φ_I(x₁)…φ_I(x_k) exp(−i∫d⁴z ℋ_I(z))|0⟩ / ⟨0|T exp(−i∫d⁴z ℋ_I(z))|0⟩,

with `T → ∞(1 − iε)`. This is the Gell-Mann–Low formula. Its right side contains only free fields and the free vacuum, and expanding the exponentials gives a series whose every term is a vacuum expectation value of a time-ordered product of free fields.

The denominator is the vacuum persistence amplitude `|⟨Ω|0⟩|²e^{−i(E_Ω − E₀)·2T}`, and it carries the vacuum energy in its phase.

**Example 5.6** (The denominator carries the vacuum energy). For the anharmonic mode with `λ = 1`, `T′ = T(1 − iε)` and `ε = 0.1`, the program evaluates `⟨0|U(T, −T)|0⟩` from the exact eigenvectors and extracts `(i/2T′)ln⟨0|U|0⟩`:

```text
--- Example 5.6: The denominator carries the vacuum energy
```

The estimate converges to the energy shift `E_Ω − ω/2`. What remains at large `T` is the overlap term `(i/2T′)ln|⟨Ω|0⟩|²`. With `ln 0.998665 = −0.0013354`, its real part is `0.0013354·ε/(2T|1 − iε|²) = 6.6×10⁻⁵/T` and its imaginary part `−6.6×10⁻⁴/T`: the `1.65×10⁻⁶` and `−1.65×10⁻⁵` left at `T = 40`. [§5.3.3](#533-connected-diagrams-and-vacuum-bubbles) computes the same energy from diagrams.

#### Exercises

**Exercise 5.5.** What goes wrong if `T` is sent to infinity along `(1 + iε)` instead?

<details><summary>Answer</summary>

Each term gets `e^{+εE_nT}`, so the highest energies grow fastest. The limit is dominated by the top of the spectrum, which in field theory does not exist, and it diverges. The sign of `iε` chooses the causal direction, as for the Feynman contour.

</details>

**Exercise 5.6.** Predict the estimate of Example 5.6 at `T = 80`. What must be done with the logarithm there?

<details><summary>Answer</summary>

The residuals scale as `1/T`: the real part should be `0.02773613 + 6.6×10⁻⁵/80 = 0.0277370` and the imaginary part `−8.3×10⁻⁶`, as the program confirms. But the phase of `⟨0|U|0⟩`, `−2(E_Ω − ω/2)T`, is `−4.44` rad, beyond `−π`. The principal branch of the logarithm jumps by `2πi` and gives `−0.011`; the logarithm must follow the phase continuously from small `T`.

</details>
