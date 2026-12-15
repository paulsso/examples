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
d = spacetime dimension; [phi] = (d - 2)/2; coupling of phi^n has [g_n] = d - n (d - 2)/2
   d   [phi]   [g_3]   [g_4]   [g_6]
   2       0       2       2       2
   3     1/2     3/2       1       0
   4       1       1       0      -2
   6       2       0      -2      -6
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
omega = 1.0, lam = 1.0, t = 0.7, 60 number states
  max |x_I(t) - (x cos wt + p sin wt / w)| < 1e-12   (x_I is the free field)
  i dU_I/dt - H_I(t) U_I by central differences, relative residual:
    h = 2e-4: 1.86e-05   h = 1e-4: 4.64e-06   ratio 4.000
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
J(t) = 0.5 exp(-t^2/2), omega = 1; <0|U_I(+10, -10)|0> by integrating the Schrodinger equation:
  exact (numerical)      +0.8409997735 +0.2044080299i
  second-order term A    -0.1444659187 +0.2384302735i
  1 + A                  +0.8555340813 +0.2384302735i
  1 + A + A^2/2          +0.8375447844 +0.2039852250i
  exp(A)                 +0.8409997735 +0.2044080299i
  |amplitude|^2 = 0.7490632617; exp(-|J(omega)|^2/(2 omega)) = 0.7490632617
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
second order with T:     -0.1444659187 +0.2384302735i
second order without T:  -0.1444659187 +0.0000000000i
difference: +0.0e+00 +0.2384302735i  (the commutator term)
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

The `iε` is a small friction that damps everything except the slowest-decaying component, the ground state, and it is the same `iε` that picked the Feynman contour in [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced). Since `H₀|0⟩ = E₀|0⟩` (zero for the normal-ordered field Hamiltonian, `ω/2` for the one-mode laboratory below), `e^{−iHT}|0⟩ = e^{−iE₀T}e^{−iHT}e^{iH₀T}|0⟩ = e^{−iE₀T}U(0, −T)|0⟩`: the projection is interaction-picture evolution from the far past (Gell-Mann and Low 1951). It needs only `⟨Ω|0⟩ ≠ 0`.

**Example 5.5** (Imaginary time projects onto the interacting vacuum). Rotating fully, `T = −iτ`, makes the factors pure decays `e^{−Hτ}`, as in the imaginary-time path integral of the advanced quantum mechanics book, §8.3. The program applies `e^{−Hτ}` to `|0⟩` for the anharmonic mode with `λ = 1` and measures what is not yet `|Ω⟩`:

```text
--- Example 5.5: Imaginary time projects onto the interacting vacuum
lam = 1: E_Omega = 0.5277361273, |<Omega|0>|^2 = 0.9986654370
  tau    1 - |<Omega|psi(tau)>|^2
  0.0    1.335e-03
  1.0    1.192e-05
  2.0    1.211e-07
  3.0    1.230e-09
  predicted factor per unit tau: exp(2(E_2 - E_0)) = 98.4
```

The free vacuum already overlaps the true one by 99.87 %. The rest dies by `e^{2(E₂ − E₀)} = 98.4` per unit of `τ`, set by the *second* excited level because `x⁴` is even and connects `|0⟩` only to even states. The first step falls faster, by 112, because higher even states die faster still.

#### The Correlation-Function Formula

For `x⁰ > y⁰`, write the Heisenberg fields as `φ(x) = U(0, x⁰)φ_I(x)U(x⁰, 0)` and insert the projection for `|Ω⟩` and `⟨Ω|`. With `U(t₁, t₂)U(t₂, t₃) = U(t₁, t₃)`,

    ⟨Ω|φ(x)φ(y)|Ω⟩ = ⟨0|U(T, x⁰) φ_I(x) U(x⁰, y⁰) φ_I(y) U(y⁰, −T)|0⟩ / (|⟨Ω|0⟩|² e^{−i(E_Ω − E₀)·2T}).

The operators stand in time order. The same projection applied to `⟨Ω|Ω⟩ = 1` gives `|⟨Ω|0⟩|²e^{−i(E_Ω − E₀)·2T} = ⟨0|U(T, −T)|0⟩`, which replaces the unknown denominator. Each `U` is a time-ordered exponential and the intervals are already in order, so the numerator is one time-ordered product. For any number of fields,

    ⟨Ω|T φ(x₁)…φ(x_k)|Ω⟩ = ⟨0|T φ_I(x₁)…φ_I(x_k) exp(−i∫d⁴z ℋ_I(z))|0⟩ / ⟨0|T exp(−i∫d⁴z ℋ_I(z))|0⟩,

with `T → ∞(1 − iε)`. This is the Gell-Mann–Low formula. Its right side contains only free fields and the free vacuum, and expanding the exponentials gives a series whose every term is a vacuum expectation value of a time-ordered product of free fields.

The denominator is the vacuum persistence amplitude `|⟨Ω|0⟩|²e^{−i(E_Ω − E₀)·2T}`, and it carries the vacuum energy in its phase.

**Example 5.6** (The denominator carries the vacuum energy). For the anharmonic mode with `λ = 1`, `T′ = T(1 − iε)` and `ε = 0.1`, the program evaluates `⟨0|U(T, −T)|0⟩` from the exact eigenvectors and extracts `(i/2T′)ln⟨0|U|0⟩`:

```text
--- Example 5.6: The denominator carries the vacuum energy
<0|U_I(T,-T)|0> with T -> T(1 - i eps), eps = 0.1; estimate (i/2T') ln<0|U|0>:
  T =  1: 0.02743603 -7.72e-04i
  T =  5: 0.02774037 -1.40e-04i
  T = 20: 0.02773943 -3.31e-05i
  T = 40: 0.02773778 -1.65e-05i
exact E_Omega - omega/2 = 0.02773613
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

## 5.2 Wick's Theorem

The Gell-Mann–Low formula reduces every correlator to vacuum expectation values `⟨0|T φ_I(x₁)…φ_I(x_k)|0⟩`, with four more fields at each order in `λ`. Wick's theorem evaluates them all with one rule: pair the fields in every possible way and replace each pair by a propagator. From here on all fields are interaction-picture fields, and the subscript `I` is dropped.

### 5.2.1 Normal Ordering and Contractions

The theorem compares two orderings of operators: by time, which the physics asks for, and by creation and annihilation parts, which makes vacuum expectation values trivial. This section defines the second and computes the difference for two fields.

#### Creation and Annihilation Parts

Split the free field into its annihilation and creation parts:

    φ⁺(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} a_p e^{−ip·x},     φ⁻(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} a_p† e^{ip·x},

so that `φ = φ⁺ + φ⁻`, `φ⁺|0⟩ = 0` and `⟨0|φ⁻ = 0`. The superscripts follow the frequency: `φ⁺` carries `e^{−iE_pt}`. A product is *normal ordered*, written `N{…}` or `:…:`, when every `φ⁻` stands left of every `φ⁺`. The vacuum expectation value of any normal-ordered product of fields is zero: each term has a `φ⁺` on the far right or a `φ⁻` on the far left.

Normal ordering removed the infinite zero-point energy from `H₀` in [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering). It does the same for any operator: it sets the zero of the scale. A bathroom scale reads zero with nobody on it because someone adjusted it; `:𝒪:` is `𝒪` adjusted to read zero in the vacuum. What is subtracted is built from c-number contractions, and Wick's theorem computes it.

**Example 5.7** (Normal ordering sets the zero). For one mode at `t = 0`, `φ⁺ = a/√(2ω)` and `φ⁻ = a†/√(2ω)`. The program builds `:x²:` and `:x⁴:` by writing every `a†` left of every `a`, and checks the equal-time identity `x⁴ = :x⁴: + 6G(0):x²: + 3G(0)²`, with `G(0) = ⟨0|x²|0⟩ = 1/(2ω)`, as matrices:

```text
--- Example 5.7: Normal ordering sets the zero
omega = 1: <0|x^2|0> = 0.5000   <0|:x^2:|0> = 0.0000
           <0|x^4|0> = 0.7500   <0|:x^4:|0> = 0.0000
x^4 = :x^4: + 6 G(0) :x^2: + 3 G(0)^2, G(0) = 1/(2 omega): max deviation < 1e-12
```

The `6` counts the ways to choose one pair out of four fields, and the `3` the ways to split four fields into two pairs. The vacuum value `3G(0)² = 0.75` is the first-order energy coefficient of the quantum mechanics book, §11.2.1. In field theory `G(0)` becomes `⟨0|φ(x)²|0⟩ = ∫d³p/((2π)³2E_p)`, which diverges quadratically. That is why the interaction is often written `(λ/4!):φ⁴:`, which discards the self-contractions at a vertex, the loops of [§5.3.1](#531-from-contractions-to-pictures).

#### The Contraction of Two Fields

Take `x⁰ > y⁰`, so that `T{φ(x)φ(y)} = φ(x)φ(y)`. Of its four terms, only `φ⁺(x)φ⁻(y)` is out of normal order. Reordering it costs a commutator,

    φ⁺(x)φ⁻(y) = φ⁻(y)φ⁺(x) + [φ⁺(x), φ⁻(y)],     [φ⁺(x), φ⁻(y)] = ∫ d³p/((2π)³ 2E_p) e^{−ip·(x−y)} = D(x − y),

a c-number by `[a_p, a_q†] = (2π)³δ³(p − q)`, and the two-point function of [§4.1.1](04-propagators.md#411-from-the-mode-expansion-to-dx--y). For `y⁰ > x⁰` the roles swap. So

    T{φ(x)φ(y)} = N{φ(x)φ(y)} + D_F(x − y),     D_F(x − y) = θ(x⁰ − y⁰)D(x − y) + θ(y⁰ − x⁰)D(y − x),

and [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced) showed that `D_F(x − y) = ∫d⁴p/(2π)⁴ i e^{−ip·(x−y)}/(p² − m² + iε)`. The c-number that time ordering adds to normal ordering is the *contraction* of the two fields, and it is the Feynman propagator. In the vacuum the normal-ordered part vanishes, and `⟨0|Tφ(x)φ(y)|0⟩ = D_F(x − y)` follows a second way.

**Example 5.8** (The contraction is the Feynman propagator). The program computes `⟨0|T x(t)x(0)|0⟩` with Fock-space matrices, compares it with `e^{−iω|t|}/(2ω)`, and evaluates the `k₀` integral of `i/(k₀² − ω² + iε)` numerically with the module's `mode_propagator_numeric` at `ε = 10⁻³`:

```text
--- Example 5.8: The contraction is the Feynman propagator
  t      <0|T x(t) x(0)|0> (matrices)   e^{-i|t|}/2              k0 integral, eps = 1e-3
  -2.5   -0.400572 -0.299236i   -0.400572 -0.299236i   -0.399922 -0.299062i
  -0.4   +0.460530 -0.194709i   +0.460530 -0.194709i   +0.460536 -0.194440i
  +0.0   +0.500000 +0.000000i   +0.500000 +0.000000i   +0.500000 +0.000250i
  +1.0   +0.270151 -0.420735i   +0.270151 -0.420735i   +0.270226 -0.420390i
  +3.0   -0.494996 -0.070560i   -0.494996 -0.070560i   -0.494219 -0.070701i
```

The time-ordered operator product and the contour integral are one function, for both signs of `t`. The numerical integral differs at the `10⁻³` level because `ε` is finite: the poles sit at `±√(ω² − iε)`, and the program checks the numerical values against the finite-`ε` closed form of `mode_propagator` to `10⁻⁹`. (The quadrature fails at `ε = 10⁻⁴` and below, where the integrand peaks too sharply; the matrices have no such limit.)

#### Exercises

**Exercise 5.7.** Write `:x²:` in terms of `a` and `a†`, and verify `x² = :x²: + G(0)` for one mode.

<details><summary>Answer</summary>

`x² = (a² + aa† + a†a + a†²)/(2ω)`. Normal ordering replaces `aa†` by `a†a`, so `:x²: = (a² + 2a†a + a†²)/(2ω)` and `x² − :x²: = [a, a†]/(2ω) = 1/(2ω)`.

</details>

**Exercise 5.8.** Wick's theorem writes `T{φ₁φ₂φ₃φ₄}` as `N{…}` of terms with zero, one and two contractions. How many of each are there?

<details><summary>Answer</summary>

One with none, `(4 choose 2) = 6` with one (the other two fields stay normal ordered), and 3 with two: 10 in all. Only the last 3 survive in the vacuum.

</details>

### 5.2.2 The Theorem and Its Proof

With two fields done, the general statement is: time ordering equals normal ordering plus every possible set of contractions. This section checks it on four and six fields and proves it by induction.

#### Four Fields by Hand

Wick's theorem (Wick 1950) states that

    T{φ(x₁)φ(x₂)…φ(x_k)} = N{φ(x₁)φ(x₂)…φ(x_k) + all ways of contracting pairs},

where every set of disjoint pairs, from none to a complete pairing, is included, each contracted pair replaced by its `D_F`. In the vacuum only *full contractions* survive. For four fields, with `D_ij = D_F(x_i − x_j)`,

    ⟨0|T φ₁φ₂φ₃φ₄|0⟩ = D₁₂D₃₄ + D₁₃D₂₄ + D₁₄D₂₃,

and an odd number of fields gives zero. Each term is the amplitude for two free quanta to be passed between the four points, a product because free quanta ignore each other.

**Example 5.9** (Four fields: three pairings). The program multiplies the one-mode matrices in time order at four times and compares with the three pairings:

```text
--- Example 5.9: Four fields: three pairings
times [0.3, -1.1, 2.0, 0.7]
  <0|T x x x x|0> by matrices: -0.6942463791 +0.0685466438i
  pairing (12)(34): -0.2260180355 -0.1068449701i
  pairing (13)(24): -0.2341141718 +0.0876958069i
  pairing (14)(23): -0.2341141718 +0.0876958069i
  sum of the three:       -0.6942463791 +0.0685466438i
```

The pairings reproduce the operator calculation to all digits, and three fields give zero. Two pairings coincide by an accident of the times: for one mode a product of two propagators depends only on the total time spanned, here `1.7 + 1.8 = 0.4 + 3.1`.

#### The Proof by Induction

Assume the theorem for `k − 1` fields, and label the `k` fields so that `x₁` is the latest. Then

    T{φ₁φ₂…φ_k} = φ₁ T{φ₂…φ_k} = (φ₁⁺ + φ₁⁻) N{φ₂…φ_k + all contractions among 2…k}.

The creation part `φ₁⁻` can stand at the far left of a normal-ordered product as it is. The annihilation part `φ₁⁺` must be moved right through each uncontracted field. Through a `φ_j⁺` it moves freely; through a `φ_j⁻` it leaves behind `[φ₁⁺, φ_j⁻] = D(x₁ − x_j)`, which is `D_F(x₁ − x_j)` because `x₁` is the latest. So

    φ₁⁺ N{φ₂…φ_k} = N{φ₁⁺φ₂…φ_k} + Σ_j D_F(x₁ − x_j) N{φ₂…φ̂_j…φ_k},

with the hat marking the removed field. Adding back `φ₁⁻` restores `N{φ₁φ₂…φ_k}`, and the sum adds every contraction of `φ₁` with another field. Applied to every term of the hypothesis, this produces each set of contractions of the `k` fields exactly once. The theorem is bookkeeping of commutators. For fermions each exchange also costs a sign ([§7.4.1](07-dirac-field.md#741-mode-expansion-and-the-sign-problem)).

**Example 5.10** (Wick's theorem as an operator identity). Vacuum values test only full contractions. For six fields the program compares the matrix product with all 15 pairings. For four fields it computes `⟨2|T x₁x₂x₃x₄|0⟩`, to which only the single-contraction terms contribute, each with `⟨2|:x_kx_l:|0⟩ = √2e^{iω(t_k + t_l)}/(2ω)`:

```text
--- Example 5.10: Wick's theorem as an operator identity
six fields: 15 pairings; matrices -0.4469369586 +1.0137805604i, Wick sum -0.4469369586 +1.0137805604i
<2|T x x x x|0>: matrices +0.1796495424 -0.2358974822i, six single-contraction terms +0.1796495424 -0.2358974822i
```

Both agree to all digits. The partly contracted terms are correct operators, not just terms with zero vacuum value; they matter when the external states are not the vacuum, as in scattering ([§6.2.2](06-scattering.md#622-the-reduction-formula)).

#### Exercises

**Exercise 5.9.** Show that `⟨0|T φ₁φ₂φ₃|0⟩ = 0` from Wick's theorem and from a symmetry of the free theory.

<details><summary>Answer</summary>

Three fields cannot be fully paired, so every term keeps a field inside `N{…}` and has zero vacuum value. Alternatively, the free theory is invariant under `φ → −φ`, implemented by a unitary that leaves `|0⟩` alone and flips the sign of the product of three fields.

</details>

**Exercise 5.10.** In the proof, why must `x₁` be the *latest* time? Could one use the earliest?

<details><summary>Answer</summary>

Only then is `T{φ₁…} = φ₁T{…}`, and only then does `[φ₁⁺, φ_j⁻] = D(x₁ − x_j)` equal `D_F(x₁ − x_j)`. With the earliest time, `φ₁` stands at the right; one moves `φ₁⁻` leftward instead, and the commutators `[φ_j⁺, φ₁⁻] = D(x_j − x₁)` are again `D_F`. A field with an intermediate time can be split off at neither end.

</details>

### 5.2.3 Counting Contractions

Wick's theorem replaces an operator problem by a counting problem. This section counts the full contractions and shows that the theorem is at heart a fact about Gaussian integrals.

#### Perfect Matchings

A full contraction of `2j` fields is a *perfect matching*, a split of `2j` objects into `j` unordered pairs. The first field has `2j − 1` possible partners, the first unpaired field after that `2j − 3`, and so on, so there are `(2j − 1)!!` matchings. The correlator `⟨0|T φ(x₁)…φ(x_E)(φ⁴)ⁿ|0⟩` contains `4n + E` fields and so `(4n + E − 1)!!` full contractions.

**Example 5.11** (Counting the contractions). The module's `phi4_wick_diagrams(n, E)` enumerates every full contraction and groups them into diagrams. The program prints the total count, the double factorial and the number of diagrams, and enumerates the 945 matchings of 10 objects with its own recursion:

```text
--- Example 5.11: Counting the contractions
  n   E   contractions   (4n + E - 1)!!   diagrams
  1   0              3                3          1
  1   2             15               15          2
  1   4            105              105         10
  2   0            105              105          3
  2   2            945              945          7
  3   0          10395            10395          7
  2   4          10395            10395         44
```

The contractions grow factorially; the diagrams grow far more slowly. The 10395 contractions of the three-vertex vacuum fall into 7 diagrams, because contractions that differ only in which of the identical fields at a vertex is used, or in how the vertices are labelled, give the same value. Grouping them is the job of the Feynman diagram; counting each group is the job of the symmetry factor ([§5.3.2](#532-symmetry-factors)).

#### Gaussian Moments: Wick's Theorem on One Point

Shrink spacetime to a point. The field is one real variable `x`, the free weight is the Gaussian `e^{−x²/2}/√(2π)`, and the propagator is the variance `⟨x²⟩₀ = 1`. Integration by parts, `∫x^{2j−1}·xe^{−x²/2}dx = (2j − 1)∫x^{2j−2}e^{−x²/2}dx`, gives

    ⟨x^{2j}⟩₀ = (2j − 1)⟨x^{2j−2}⟩₀ = (2j − 1)!!.

The recursion is the count of matchings: the first `x` picks one of the `2j − 1` others as partner, and the integration by parts contracts them. Wick's theorem says that a free field is a Gaussian random variable, an infinite-dimensional one, whose moments are all fixed by its covariance, the propagator.

**Example 5.12** (Gaussian moments are Wick's theorem on one point). The program computes the moments by quadrature:

```text
--- Example 5.12: Gaussian moments are Wick's theorem on one point
  2j   <x^2j>_0 (quadrature)   (2j - 1)!!
   2               1.00000000            1
   4               3.00000000            3
   6              15.00000000           15
   8             105.00000000          105
  10             945.00000000          945
  12           10395.00000000        10395
```

The moments are the matching counts of Example 5.11. In zero dimensions every propagator is 1 and nothing is integrated, so a correlator *is* its number of contractions; [§5.4.1](#541-a-field-theory-on-a-point) uses this to count diagrams exactly.

#### Exercises

**Exercise 5.11.** How many Wick contractions contribute to the four-point function at order `λ²`? Which Gaussian moment equals this number?

<details><summary>Answer</summary>

`4·2 + 4 = 12` fields give `11!! = 10395` contractions, which is `⟨x¹²⟩₀` (Example 5.12) and also the count for the three-vertex vacuum (Example 5.11).

</details>

**Exercise 5.12.** How many contractions does the four-point function have at order `λ⁴`, and at order `λ⁶`? How long would a computer checking `10⁹` contractions per second need for each?

<details><summary>Answer</summary>

At order `λ⁴` there are 20 fields and `19!! = 654 729 075` contractions, 0.65 s of work. At order `λ⁶` there are 28 fields and `27!! ≈ 2.1×10¹⁴`, about 2.5 days. Grouping into diagrams sidesteps the enumeration.

</details>

## 5.3 Feynman Diagrams

Each full contraction is a product of propagators integrated over the vertex positions. Drawing each propagator as a line and each vertex as a dot turns it into a graph, and contractions with the same graph have the same value. A Feynman diagram is the class of all contractions with one picture. This sub chapter derives the rules for a diagram's value, the symmetry factor that counts its class, and which diagrams survive in a correlator.

### 5.3.1 From Contractions to Pictures

This section works out the first-order two-point function by hand, turns the result into rules, and moves the rules to momentum space.

#### The First-Order Two-Point Function

To first order the numerator of the Gell-Mann–Low formula for `⟨Ω|Tφ(x)φ(y)|Ω⟩` is

    ⟨0|T φ(x)φ(y) (−iλ/4!)∫d⁴z φ(z)⁴|0⟩.

Its six fields have 15 full contractions in two groups. If `φ(x)` is contracted with `φ(y)`, the four `φ(z)` pair among themselves in 3 ways, giving `3D_F(x − y)D_F(0)²`. Otherwise `φ(x)` takes one of the four `φ(z)` (4 ways), `φ(y)` one of the remaining three (3 ways), and the last two pair up, giving `12D_F(x − z)D_F(y − z)D_F(0)`. So the numerator is

    D_F(x − y) · (−iλ/8) ∫d⁴z D_F(0)²  +  (−iλ/2) ∫d⁴z D_F(x − z) D_F(z − z) D_F(z − y).

The second term is a line from `x` to a vertex at `z`, on to `y`, with a loop from `z` back to itself: the *tadpole*. The first is the free line from `x` to `y` beside a figure-eight of two loops at one vertex, a *vacuum bubble*, a piece with no external point. The factors `1/2 = 12/4!` and `1/8 = 3/4!` are inverse symmetry factors ([§5.3.2](#532-symmetry-factors)).

**Example 5.13** (The first-order two-point function). The module's `phi4_wick_diagrams(1, 2)` enumerates and groups the 15 contractions. Its edge lists name the external points `e0, e1` and the vertex `v0`; `v0-v0` is a self-loop:

```text
--- Example 5.13: The first-order two-point function
<phi(x1) phi(x2) phi(z)^4>: 15 contractions
  12 contractions  1/S =  1/2  connected     e0-v0 e1-v0 v0-v0
   3 contractions  1/S =  1/8  disconnected  e0-e1 v0-v0 v0-v0
```

The two groups of the hand count appear, with weights `1/2` and `1/8`. [§5.3.3](#533-connected-diagrams-and-vacuum-bubbles) shows that the disconnected one cancels against the denominator.

#### Position-Space Rules

The example generalizes into the *Feynman rules in position space* for `⟨Ω|Tφ(x₁)…φ(x_E)|Ω⟩` in φ⁴ theory:

1. for each external point `x_i`, a point; for each vertex, a point `z` with four lines and the factor `(−iλ)∫d⁴z`;
2. for each line joining points `u` and `w`, the propagator `D_F(u − w)`;
3. divide by the symmetry factor `S`;
4. sum over all distinct diagrams without vacuum bubbles.

The rules can be tried on the anharmonic mode, where every integral can be done. The width `⟨Ω|x²|Ω⟩` of the ground state gets its first correction from the tadpole with both external points at `t = 0`:

    δ⟨x²⟩ = (−iλ/2) G_F(0) ∫dt G_F(t)²,     ∫dt G_F(t)² = ∫dt e^{−2iω|t|}/(4ω²) = 1/(4iω³),

where the integral converges only thanks to the `iε`, which damps `e^{−2iω|t|(1 − iε)}`. So `δ⟨x²⟩ = −λ/(16ω⁴)`. Rotating to imaginary time, `t = −iτ`, gives `G_E(τ) = e^{−ω|τ|}/(2ω)` and `dt = −idτ`, so the vertex `−iλ` becomes `−λ` and `δ⟨x²⟩ = −(λ/2)G_E(0)∫dτ G_E(τ)²`, an integral that converges without help.

**Example 5.14** (A tadpole in one dimension of time). The program evaluates the imaginary-time integral by quadrature and compares it with `d⟨x²⟩/dλ` at `λ = 0` from exact diagonalization, at two frequencies:

```text
--- Example 5.14: A tadpole in one dimension of time
omega = 1.0: d<x^2>/d lam at 0: diagram -0.06250000, exact diagonalization -0.06250001, -1/(16 omega^4) = -0.06250000
omega = 2.0: d<x^2>/d lam at 0: diagram -0.00390625, exact diagonalization -0.00390625, -1/(16 omega^4) = -0.00390625
```

One diagram reproduces exact quantum mechanics. The sign is physical: the quartic term stiffens the spring, so the ground state narrows.

#### Momentum-Space Rules

For scattering, momenta are better than positions. Insert the Fourier form of every propagator, `D_F(u − w) = ∫d⁴p/(2π)⁴ i e^{−ip·(u−w)}/(p² − m² + iε)`. Each vertex position then appears only in exponentials, and `∫d⁴z` gives `(2π)⁴δ⁴(Σp_in − Σp_out)`: four-momentum is conserved at every vertex. The rules become

1. each line of momentum `p`: `i/(p² − m² + iε)`;
2. each vertex: `−iλ`, with momentum conserved;
3. each external point: `e^{−ip·x}` ([§6.2.2](06-scattering.md#622-the-reduction-formula) strips these off);
4. each momentum not fixed by conservation: `∫d⁴ℓ/(2π)⁴`;
5. divide by `S`.

A connected diagram with `V` vertices and `I` internal lines has `I` momenta and `V` conservation laws, one of which is overall conservation of the external momenta. So `L = I − V + 1` momenta remain free: the *loop* momenta, one per independent closed loop. A diagram without loops is a *tree*, a product of propagators and couplings; a diagram with loops needs integrals, some divergent.

**Example 5.15** (Loops are momenta that conservation leaves free). For each connected diagram with up to two vertices, the program computes `I − V + 1` and, independently, `I` minus the rank of the matrix of conservation constraints. It also checks `4V = 2I + E`:

```text
--- Example 5.15: Loops are momenta that conservation leaves free
  diagram                                       V  I_int  I - V + 1  rank count
  v0-v0 v0-v0                                   1      2          2           2
  v0-v0 v0-v1 v0-v1 v1-v1                       2      4          3           3
  v0-v1 v0-v1 v0-v1 v0-v1                       2      4          3           3
  e0-v0 e1-v0 v0-v0                             1      1          1           1
  e0-v0 e1-v0 v0-v1 v0-v1 v1-v1                 2      3          2           2
  e0-v0 e1-v1 v0-v0 v0-v1 v1-v1                 2      3          2           2
  e0-v0 e1-v1 v0-v1 v0-v1 v0-v1                 2      3          2           2
  e0-v0 e1-v0 e2-v0 e3-v0                       1      0          0           0
  e0-v0 e1-v0 e2-v0 e3-v1 v0-v1 v1-v1           2      2          1           1
```

The counts agree everywhere. Combining `L = I − V + 1` with `4V = 2I + E` gives `L = V − E/2 + 1`: at a fixed number of external points, each extra power of `λ` adds exactly one loop. In φ⁴ theory the expansion in the coupling is the expansion in loops.

#### Exercises

**Exercise 5.13.** Derive `I = 2V − E/2` and `L = V − E/2 + 1` for connected φ⁴ diagrams, and check them on the tadpole, the sunset and the one-loop four-point diagram.

<details><summary>Answer</summary>

Each vertex has 4 leg ends; an internal line uses 2 and an external line 1, so `4V = 2I + E`. Then `L = I − V + 1 = V − E/2 + 1`. The tadpole (`V = 1`, `E = 2`) has `L = 1`, the sunset (`V = 2`, `E = 2`) `L = 2`, and the one-loop four-point diagram (`V = 2`, `E = 4`) `L = 1`.

</details>

**Exercise 5.14.** Write the tadpole in momentum space as a correction to a propagator of momentum `p`. Show that it does not depend on `p`, and say what it does.

<details><summary>Answer</summary>

Conservation at the vertex leaves `p` on both external lines, and `ℓ` runs round the loop: `D(p)·(−iλ/2)∫d⁴ℓ/(2π)⁴ i/(ℓ² − m² + iε)·D(p)` with `D(p) = i/(p² − m² + iε)`. The loop involves no `p`. Summing the chain `D + D(−iΔ)D + …` shifts `m²` by a constant: the tadpole changes the mass. The integral diverges quadratically, a matter for a second course in quantum field theory.

</details>

### 5.3.2 Symmetry Factors

The factors `1/2` and `1/8` above are inverse *symmetry factors*. This section shows where they come from, reads them off pictures, and applies them to the propagator at second order.

#### Counting Relabellings

At order `n` the numerator contains

    (1/n!) (−iλ/4!)ⁿ ∫d⁴z₁…d⁴z_n ⟨0|T φ(x₁)…φ(x_E) φ(z₁)⁴…φ(z_n)⁴|0⟩.

Take one contraction. Permuting the `n` integrated vertices (`n!` ways) and the four identical fields at each vertex (`(4!)ⁿ` ways) turns it into a contraction with the same value. If every one of these `n!(4!)ⁿ` relabellings gave a *different* contraction, the prefactor would cancel and the diagram would carry `(−iλ)ⁿ` and nothing else. But some relabellings give back the same contraction: flipping the two ends of a self-loop exchanges two fields that are contracted with each other. These relabellings form the symmetry group of the diagram, and by the orbit–stabilizer theorem the number of distinct contractions is `n!(4!)ⁿ` divided by the group's order, the *symmetry factor*:

    S = n!(4!)ⁿ / (number of Wick contractions that give the diagram).

A necklace that looks the same after a rotation is likewise counted fewer times than an asymmetric one.

The group can be read off the picture. For the diagrams of this chapter its order is the product of 2 for every self-loop, which can be flipped; `k!` for every `k` lines joining the same two points (and `k!·2ᵏ` for `k` self-loops on one vertex); and the number of vertex permutations that map the graph onto itself with each external point fixed. External points carry labels and are never permuted.

**Example 5.16** (Symmetry factors by counting and by symmetry). The program reads `S` for the figure-eight and the tadpole off the contraction counts, then computes `S` from the graph symmetries for every diagram the module enumerates, connected or not, and compares:

```text
--- Example 5.16: Symmetry factors by counting and by symmetry
  figure-eight:  3 of the contractions; S = 4!/count = 8
  tadpole     : 12 of the contractions; S = 4!/count = 2
  n  E  diagrams  S from counting = S from symmetries
  1  0         1    1 of 1 agree
  2  0         3    3 of 3 agree
  3  0         7    7 of 7 agree
  1  2         2    2 of 2 agree
  2  2         7    7 of 7 agree
  1  4        10   10 of 10 agree
  2  4        44   44 of 44 agree
```

The figure-eight has `S = 8`: each loop can be flipped (2·2) and the loops swapped (2). The tadpole has `S = 2`: one flippable loop. All 74 diagrams agree. In practice one draws the picture and finds its symmetries; counting is how the rule is proved.

#### The Order-λ² Corrections to the Propagator

At second order the two-point function has 945 contractions and three connected diagrams:

- the *double scoop*: both external lines meet at one vertex, joined by two lines to a second vertex with a self-loop; `S = 2!·2 = 4`;
- *two tadpoles in a row*: the line from `x₁` to `x₂` passes through both vertices, each with a self-loop; `S = 2·2 = 4` (swapping the vertices would move `x₁`, so it is no symmetry);
- the *sunset*: each external line meets its own vertex, and the vertices are joined by three lines; `S = 3! = 6`.

**Example 5.17** (The order-λ² corrections to the propagator). The enumeration of `phi4_wick_diagrams(2, 2)`:

```text
--- Example 5.17: The order-lam^2 corrections to the propagator
<phi(x1) phi(x2)> at order lam^2: 945 contractions, 7 diagrams; the connected ones:
  288 contractions  1/S = 1/4  e0-v0 e1-v0 v0-v1 v0-v1 v1-v1
  288 contractions  1/S = 1/4  e0-v0 e1-v1 v0-v0 v0-v1 v1-v1
  192 contractions  1/S = 1/6  e0-v0 e1-v1 v0-v1 v0-v1 v0-v1
```

The weights are the hand-derived `1/4, 1/4, 1/6`, with counts `1152/S`; the other four diagrams contain vacuum bubbles. Cutting the one line between the two tadpoles separates the second diagram: it is *one-particle reducible*, the first-order tadpole inserted twice. The other two are *one-particle irreducible* and contain new information. Only the sunset depends on the external momentum, which flows through its loops.

#### Exercises

**Exercise 5.15.** Show by direct counting that the sunset arises from `2·4·4·3! = 192` of the `9!! = 945` contractions, so `S = 4!²·2!/192 = 6`.

<details><summary>Answer</summary>

Choose the vertex that touches `x₁` (2 ways). `x₁` takes one of its four legs (4 ways), `x₂` one of the four legs of the other vertex (4 ways), and the remaining three legs on each side pair across in `3!` ways: `2·4·4·6 = 192`, and `S = 1152/192 = 6`.

</details>

**Exercise 5.16.** Find `S` for the first-order four-point diagram, a vertex with four external lines, and for the one-loop diagram in which `x₁, x₂` meet at one vertex, `x₃, x₄` at another, and the vertices are joined by two lines. How many such one-loop diagrams are there?

<details><summary>Answer</summary>

The cross has `S = 1`: all `4! = 24` attachments of four labelled points to four legs are distinct. The one-loop diagram has `S = 2` from its two parallel lines. There are three, one per split of the external points into pairs (the `s`, `t` and `u` channels of [§6.2.3](06-scattering.md#623-what-contributes-to-m)). With the four diagrams that carry a tadpole on one external line, the four-point function has seven connected diagrams at order `λ²`, as the enumeration confirms.

</details>

### 5.3.3 Connected Diagrams and Vacuum Bubbles

The first-order example produced a vacuum bubble, and the Gell-Mann–Low formula has a denominator. This section shows that the two cancel to all orders, and that the bubbles carry the energy of the vacuum.

#### Bubbles Factor Out

Every diagram of the numerator splits into a part attached to the external points and a collection of vacuum bubbles. Let `V₁, V₂, …` be the connected bubbles, each with its own symmetry factor. A diagram whose bubbles include `n_i` copies of `V_i` has the value

    (bubble-free part) × Π_i V_iⁿⁱ / n_i!.

The `n` labelled vertices are shared among the pieces, and the number of ways to assign labels to pieces is a multinomial coefficient that cancels the `1/n!` down to the factor each piece needs on its own. Permuting whole identical bubbles is counted in the multinomial but gives no new contraction; that overcount is the `1/n_i!`. Summing over all diagrams, the bubble-free part and the bubbles are chosen independently:

    numerator = (Σ bubble-free diagrams) × Σ_{n₁,n₂,…} Π_i V_iⁿⁱ/n_i! = (Σ bubble-free diagrams) × exp(Σ_i V_i).

**Example 5.18** (Bubbles factor out). In zero dimensions ([§5.2.3](#523-counting-contractions)) a diagram at order `n` is worth `(−λ)ⁿ/S`, so the factorization can be checked on the weights. The program sums all seven second-order two-point weights and compares with products of bubble-free parts and vacuum diagrams:

```text
--- Example 5.18: Bubbles factor out
order lam^2 of <phi phi (phi^4)^2>, weights summed over all 7 diagrams:
  all diagrams: 105/128 = <x^10>_0/(4!^2 2!) = 105/128
  bubble-free x vacuum: 2/3*1 + 1/2*1/8 + 1*35/384 = 105/128
```

The total is the ten-field moment divided by the prefactor. It splits as the three bubble-free second-order diagrams (`2/3`), plus the tadpole times the figure-eight (`1/2 × 1/8`), plus the free line times all second-order vacuum diagrams (`35/384`).

#### The Denominator Removes Them

The denominator is the numerator with no external points, `exp(Σ_i V_i)`, and the exponentials cancel:

    ⟨Ω|T φ(x₁)…φ(x_E)|Ω⟩ = sum of all diagrams with no vacuum bubbles.

That is rule 4. "No vacuum bubbles" is not "connected": the four-point function keeps `D_F(x₁ − x₂)D_F(x₃ − x₄)`, two lines each attached to external points. Only pieces that float free of every external point go. A vacuum fluctuation unconnected to the particles we watch cannot affect them; it only multiplies every amplitude by the vacuum persistence factor.

**Example 5.19** (The denominator removes the bubbles). In zero dimensions `⟨x²⟩_λ = ∫x²e^{−x²/2 − λx⁴/4!}dx / ∫e^{−x²/2 − λx⁴/4!}dx`. The program expands numerator and denominator in exact fractions, divides the series, compares the coefficients with the sums of connected two-point diagrams up to third order (using `phi4_wick_diagrams(3, 2)`), and checks the series against quadrature:

```text
--- Example 5.19: The denominator removes the bubbles
<x^2>_lam = 1 -1/2 lam + 2/3 lam^2 -11/8 lam^3 + ...  (ratio of the two series)
  connected diagrams: order 1: 1/2, order 2: 2/3, order 3: 11/8 (10 diagrams)
  lam = 0.01: quadrature 0.995065328205, series to lam^3 0.995065291667, difference +3.7e-08
  lam = 0.05: quadrature 0.976515039742, series to lam^3 0.976494791667, difference +2.0e-05
```

With alternating signs, the coefficients are exactly the connected sums: the tadpole `1/2`; `1/4 + 1/4 + 1/6 = 2/3`; and ten diagrams at third order, `11/8`. Before division the first-order numerator was `−15/24 = −(1/2 + 1/8)`; the denominator took the bubble's `1/8` away. The differences from quadrature are close to the next term, `(34/9)λ⁴`.

#### Exponentiation and the Vacuum Energy

With `Z = ⟨0|T exp(−i∫ℋ_I)|0⟩ = exp(Σ_i V_i)`,

    ln Z = Σ connected vacuum bubbles.

In field theory every connected bubble has one overall position integral, `(2π)⁴δ⁴(0) = V·2T`, the volume of space times the duration. So `ln Z = −iE_vac·2T` with `E_vac ∝ V`: the connected bubbles give the energy density of the interacting vacuum, the phase of Example 5.6.

**Example 5.20** (ln Z keeps the connected bubbles). The program takes the logarithm of the zero-dimensional series of [§5.4.1](#541-a-field-theory-on-a-point) in exact fractions:

```text
--- Example 5.20: ln Z keeps the connected bubbles
Z = 1 -1/8 lam + 35/384 lam^2 + ...;  ln Z = -1/8 lam + 1/12 lam^2 + ...
  c_2 - c_1^2/2 = 35/384 - 1/128 = 1/12
  connected two-vertex bubbles: 1/16 + 1/48 = 1/12
  the disconnected pair 1/128 = (1/8)^2/2!
```

The `λ²` coefficient of `ln Z` is the sum of the two connected two-vertex bubbles, the chain of a self-loop, a double line and a self-loop (`1/16`), and the *melon* of four lines (`1/48`). The disconnected pair of figure-eights is what the logarithm subtracts.

For the anharmonic mode, `ln⟨0|U(T, −T)|0⟩ → −i(E_Ω − ω/2)·2T`, and the connected bubbles give the energy shift. At first order the figure-eight gives `(−iλ/8)G_F(0)²·2T`, so `ΔE₁ = (λ/8)G(0)² = λ/(32ω²)`. At second order, in imaginary time,

    ΔE₂ = −λ² [ (1/16) G_E(0)² ∫dτ G_E(τ)² + (1/48) ∫dτ G_E(τ)⁴ ].

**Example 5.21** (The vacuum energy of the anharmonic mode from its bubbles). With `ω = 1`, `∫G_E² = 1/4` and `∫G_E⁴ = 1/32`. The program evaluates both by quadrature and compares the coefficients with derivatives of the exact ground energy, from diagonalization at `λ = ±10⁻³`:

```text
--- Example 5.21: The vacuum energy of the anharmonic mode from its bubbles
omega = 1, H = H0 + (lam/4!) x^4:  E_Omega = 1/2 + e1 lam + e2 lam^2 + ...
  e1: figure-eight (1/8) G(0)^2 = 1/32 = 0.03125000;  diagonalization 0.03125000
  e2: -[(1/16) G(0)^2 int G^2 + (1/48) int G^4] = -7/1536 = -0.00455729;  diagonalization -0.00455729
  as g = lam/24: E = 1/2 + (3/4) g -2.6250 g^2
```

With `g = λ/4!` as the coefficient of `x⁴`, the bubbles give `E = ½ + (3/4)g − (21/8)g²`, the Rayleigh–Schrödinger result of the quantum mechanics book, §11.2.1. There the second order was a sum over the intermediate states `|2⟩` and `|4⟩`; here it is two diagrams.

#### Exercises

**Exercise 5.17.** Compute `c₃` and `W₃`, the `λ³` coefficient of `ln Z`, and show that `−W₃` is the sum of the four connected three-vertex vacuum diagrams.

<details><summary>Answer</summary>

`c₃ = −385/3072`, and the logarithm of `1 + c₁λ + c₂λ² + c₃λ³` has `W₃ = c₃ − c₁c₂ + c₁³/3 = −11/96`. The four diagrams (Example 5.23) are the triangle with doubled edges (`1/48`), the triangle with a self-loop at each corner (`1/48`), the chain self-loop, double line, double line, self-loop (`1/32`), and a three-line melon whose fourth lines meet at a third vertex with a self-loop (`1/24`): `(2 + 2 + 3 + 4)/96 = 11/96`.

</details>

**Exercise 5.18.** Restore `ω` in Example 5.21: show that `ΔE₁ = λ/(32ω²)` and `ΔE₂ = −7λ²/(1536ω⁵)`, and check the powers of `ω` by dimensional analysis.

<details><summary>Answer</summary>

`G_E(0) = 1/(2ω)`, `∫G_E² = 1/(4ω³)` and `∫G_E⁴ = 1/(32ω⁵)`, so `ΔE₂ = −λ²[1/(256ω⁵) + 1/(1536ω⁵)] = −7λ²/(1536ω⁵)`. In `0 + 1` dimensions `[x] = −½`, so `[λ] = 3`, and each energy is `ω` times a power of `λ/ω³`. The program confirms both at `ω = 2` by diagonalization.

</details>

## 5.4 Zero-Dimensional Field Theory and the Asymptotic Series

So far we have computed terms of a series. Does the series converge? In four dimensions every term needs integrals and renormalization; shrinking spacetime to a point removes all that and keeps the combinatorics, which is where the answer lies. The exact answer is then one ordinary integral, against which the series can be compared to any order.

### 5.4.1 A Field Theory on a Point

This section defines the zero-dimensional φ⁴ theory, computes its series and its exact value, and shows that the coefficients are sums over Feynman diagrams.

#### The Integral, Its Series and Its Exact Value

With no space and no time, the field is one real number `x`, the action is `x²/2 + λx⁴/4!`, and the "path integral", normalized to 1 at `λ = 0`, is

    Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!} / √(2π).

It plays the role of the denominator `⟨0|T exp(−i∫ℋ_I)|0⟩`, the sum of all vacuum diagrams. Expanding the interaction and integrating term by term with the Gaussian moments of [§5.2.3](#523-counting-contractions),

    Z = Σ_n (1/n!)(−λ/4!)ⁿ ⟨x^{4n}⟩₀ = Σ_n c_nλⁿ,     c_n = (−1)ⁿ (4n − 1)!! / (4!ⁿ n!).

The module's `phi4_zero_dim_coefficient(n)` returns `c_n` as an exact fraction:

```python
def phi4_zero_dim_coefficient(n):
    n = int(n)
    double_fact = 1
    for k in range(4 * n - 1, 0, -2):
        double_fact *= k
    return Fraction((-1) ** n * double_fact, 24**n * math.factorial(n))
```

Treat "integrate term by term" with suspicion. The series of `e^{−u}` converges for every `u`, but the moment `⟨x^{4n}⟩₀` is dominated by `x ≈ 2√n`, which moves out as `n` grows into the region where `λx⁴/4!` is not small. Exchanging sum and integral is not allowed, and that is where the trouble of [§5.4.2](#542-factorial-growth-and-dysons-argument) enters.

The integral itself has a closed form. With `u = x²` it becomes `∫₀^∞u^{−1/2}e^{−au² − bu}du` with `a = λ/24` and `b = ½`. Completing the square and substituting `u + b/2a = (b/2a)cosh t` turns it into the integral representation `K_ν(z) = ∫₀^∞e^{−z cosh s}cosh(νs)ds` of a modified Bessel function, with `ν = ¼` and `z = b²/8a = 3/(4λ)` (Exercise 5.20):

    Z(λ) = ½ √(12/λ) e^{3/(4λ)} K_{1/4}(3/(4λ)) / √(2π).

The module evaluates `Z` both ways, by adaptive quadrature in `phi4_zero_dim_partition` and from the closed form in `phi4_zero_dim_partition_bessel`, which uses SciPy's exponentially scaled `kve` to avoid overflow at small `λ`.

**Example 5.22** (The coefficients and the exact integral). The program computes `⟨x^{4n}⟩₀` by quadrature, compares `(−1)ⁿ⟨x^{4n}⟩₀/(4!ⁿn!)` with the exact fractions, and compares the two evaluations of `Z` at a weak and a strong coupling:

```text
--- Example 5.22: The coefficients and the exact integral
zero-dimensional phi^4: Z(lam) = int dx exp(-x^2/2 - lam x^4/4!)/sqrt(2 pi) = sum c_n lam^n
  c_0..c_3 = 1, -1/8, 35/384, -385/3072
  c_1 = -0.1250000000;  (-1)^n <x^4>/(4!^n n!) with the moment by quadrature: -0.1250000000
  c_2 = +0.0911458333;  (-1)^n <x^8>/(4!^n n!) with the moment by quadrature: +0.0911458333
  c_3 = -0.1253255208;  (-1)^n <x^12>/(4!^n n!) with the moment by quadrature: -0.1253255208
Z(0.1) = 0.9883063981 (quadrature), 0.9883063981 (Bessel K_1/4)
Z(1.0) = 0.9189189059 (quadrature), 0.9189189059 (Bessel K_1/4)
```

Already `|c₃| > |c₂|`: the `4!ⁿn!` in the denominator wins at first, but the double factorial grows faster. The two evaluations of `Z` agree to `10⁻¹²`. `Z` itself is smooth and slowly decreasing.

#### The Coefficients Count Diagrams

In zero dimensions the Feynman rules are as simple as they can be: no positions to integrate, every propagator 1, every vertex `−λ` (the imaginary-time vertex, since the weight `e^{−λx⁴/4!}` is real). A diagram at order `n` is worth `(−λ)ⁿ/S`, so

    c_n = (−1)ⁿ Σ_{n-vertex vacuum diagrams} 1/S.

The coefficient of `λⁿ` *is* the number of vacuum diagrams at order `n`, each weighted by its inverse symmetry factor. The zero-dimensional theory is a machine for counting Feynman diagrams.

**Example 5.23** (The coefficients count diagrams). For `n = 1, 2, 3` the program sums the weights of all vacuum diagrams from `phi4_wick_diagrams(n, 0)`, compares with `|c_n|`, and lists the third-order diagrams:

```text
--- Example 5.23: The coefficients count diagrams
  n = 1: 1 vacuum diagrams (1 connected), sum of 1/S = 1/8, |c_1| = 1/8
  n = 2: 3 vacuum diagrams (2 connected), sum of 1/S = 35/384, |c_2| = 35/384
  n = 3: 7 vacuum diagrams (4 connected), sum of 1/S = 385/3072, |c_3| = 385/3072
  the n = 3 diagrams:
    1/S =  1/24  connected     v0-v0 v0-v1 v0-v2 v1-v2 v1-v2 v1-v2
    1/S =  1/32  connected     v0-v0 v0-v1 v0-v1 v1-v2 v1-v2 v2-v2
    1/S =  1/48  connected     v0-v0 v0-v1 v0-v2 v1-v1 v1-v2 v2-v2
    1/S =  1/48  connected     v0-v1 v0-v1 v0-v2 v0-v2 v1-v2 v1-v2
    1/S = 1/128  disconnected  v0-v0 v0-v0 v1-v1 v1-v2 v1-v2 v2-v2
    1/S = 1/384  disconnected  v0-v0 v0-v0 v1-v2 v1-v2 v1-v2 v1-v2
    1/S = 1/3072  disconnected  v0-v0 v0-v0 v1-v1 v1-v1 v2-v2 v2-v2
```

The sums match. The third-order list holds the four connected bubbles of Exercise 5.17 and three disconnected collections of smaller ones: `1/128 = (1/8)(1/16)`, `1/384 = (1/8)(1/48)`, and three figure-eights, `(1/8)³/3!`, the terms of `exp(ΣV_i)` at this order.

#### Exercises

**Exercise 5.19.** Compute `c₄` as an exact fraction.

<details><summary>Answer</summary>

`c₄ = 15!!/(24⁴·4!) = 2027025/7962624 = 25025/98304 ≈ 0.254567`, larger than `|c₃| = 0.1253`. It is the sum of `1/S` over all four-vertex vacuum diagrams.

</details>

**Exercise 5.20.** Carry out the substitution and derive the closed form of `Z(λ)`.

<details><summary>Answer</summary>

With `u = (b/a)sinh²(t/2)`, `u^{−1/2}du = √(b/a)cosh(t/2)dt` and `au² + bu = (b²/8a)(cosh 2t − 1)`. Then `∫₀^∞e^{−ax⁴−bx²}dx = ½∫₀^∞u^{−1/2}e^{−au²−bu}du = ½√(b/a)e^{z}∫₀^∞cosh(t/2)e^{−z cosh 2t}dt` with `z = b²/8a`, and `s = 2t` turns the last integral into `½K_{1/4}(z)`. Doubling for the whole line, with `b/a = 12/λ` and `z = 3/(4λ)`, and dividing by `√(2π)` gives the formula.

</details>

### 5.4.2 Factorial Growth and Dyson's Argument

This section measures how fast the coefficients grow, concludes that the series converges for no `λ ≠ 0`, and gives Dyson's physical reason.

#### Stirling and the Ratio Test

Write `(4n − 1)!! = (4n)!/(2^{2n}(2n)!)` and apply Stirling's formula `k! ≈ √(2πk)kᵏe^{−k}`: `(4n − 1)!! ≈ √2·2^{4n}n^{2n}e^{−2n}`. Dividing by `24ⁿn!` and trading one `nⁿe^{−n}` for `n!/√(2πn)`,

    |c_n| ≈ (2/3)ⁿ n! / (√2 π n).

The ratio of successive coefficients is exactly `|c_n/c_{n−1}| = (4n − 1)(4n − 3)/(24n)`, which grows like `2n/3`. In a convergent power series the ratio tends to a constant, the inverse radius of convergence; here it grows without bound, so for any `λ ≠ 0` the terms eventually grow. The radius of convergence is zero.

**Example 5.24** (Factorial growth). The program compares `|c_n|` with the Stirling estimate and prints the ratios:

```text
--- Example 5.24: Factorial growth
   n   |c_n|            (2/3)^n n!/(sqrt2 pi n)   ratio   |c_n/c_(n-1)|   2n/3
   5   6.852108e-01     7.113610e-01              0.9632     2.6917        3.333
  10   1.390097e+03     1.416399e+03              0.9814     6.0125        6.667
  20   8.157055e+12     8.233881e+12              0.9907    12.6729       13.333
  30   1.031388e+25     1.037854e+25              0.9938    19.3375       20.000
```

By `n = 30` the coefficient is `10²⁵`. The estimate approaches the exact values like `1 − 3/(16n)`, the first correction to Stirling, and the ratios, exactly `2n/3 − 2/3 + 1/(8n)`, run just below `2n/3`. The anharmonic oscillator of the quantum mechanics book, §11.2.2, showed the same disease with ratios near `3k` (Bender and Wu 1969); the zero-dimensional integral is its caricature with the dynamics removed. What grows is the *number of diagrams*: each is worth about 1 here, so the coefficients count them, and the count grows like `n!`.

#### Dyson's Argument

Why must the series diverge? Dyson (1952) answered, for quantum electrodynamics, without computing anything. If `Σc_nλⁿ` converged in a disc `|λ| < R`, `Z` would be analytic there, also at small *negative* `λ`. But at `λ < 0` the integrand `e^{−x²/2 + |λ|x⁴/4!}` grows without bound and the integral does not exist: the potential is a well with a lip, beyond which it falls forever, and there is no ground state. So `Z` cannot be analytic at `λ = 0`. In QED the same holds with `e² → −e²`: if like charges attracted, the vacuum could lower its energy without limit by creating pairs and separating them into clusters of like charge.

**Example 5.25** (Negative coupling: the integral runs away). At `λ = −0.1` the potential `x²/2 − |λ|x⁴/24` has the top of its barrier, and the integrand its minimum, at `x = √(6/|λ|)`. The program integrates out to growing limits and compares the integral inside the barrier with the series at `λ = −0.1` summed to its smallest term:

```text
--- Example 5.25: Negative coupling: the integral runs away
lam = -0.1: exponent -x^2/2 + |lam| x^4/24 has its minimum at x = sqrt(6/|lam|) = 7.7460
  integrand there = 3.0590e-07 = exp(-3/(2|lam|)) = 3.0590e-07
  int from -6.000 to 6.000, / sqrt(2 pi) = 1.0135720676e+00
  int from -7.746 to 7.746, / sqrt(2 pi) = 1.0135733939e+00
  int from -10.000 to 10.000, / sqrt(2 pi) = 1.0136058556e+00
  int from -12.000 to 12.000, / sqrt(2 pi) = 8.7190966262e+04
  int from -14.000 to 14.000, / sqrt(2 pi) = 2.2882134585e+25
  series at lam = -0.1 summed to its smallest term, S_14 = 1.0135733800e+00; difference from the inner integral +1.4e-08
```

Inside the barrier the integral settles near 1.01357 as if nothing were wrong; past it, it explodes, to `10²⁵` by `x = 14`. The series knows only the inside: summed to its smallest term it matches the integral up to the barrier to `1.4×10⁻⁸`, within the smallest term `4.4×10⁻⁸`. At the barrier top the integrand is `e^{−3/(2|λ|)}`, the factor that suppresses tunnelling through the lip, and [§5.4.3](#543-optimal-truncation-and-what-perturbation-theory-cannot-see) finds the same factor in the smallest term at `λ = +0.1`. A ball in a cup with a low lip looks stable to anyone who studies only small oscillations, as perturbation theory does.

#### Exercises

**Exercise 5.21.** Use the large-order estimate to predict `|c₁₀|`, and compare it with the exact value.

<details><summary>Answer</summary>

`(2/3)¹⁰·10!/(√2·π·10) = 1416`, against the exact `|c₁₀| = 1390`. The 2 % gap is the `O(1/n)` correction to Stirling, `3/(16·10) = 1.9 %`.

</details>

**Exercise 5.22.** Derive the exact ratio `c_n/c_{n−1} = −(4n − 1)(4n − 3)/(24n)`.

<details><summary>Answer</summary>

`(4n − 1)!!/(4n − 5)!! = (4n − 1)(4n − 3)`, `24ⁿ/24^{n−1} = 24`, `n!/(n − 1)! = n`, and the sign alternates. Expanding, `(16n² − 16n + 3)/(24n) = 2n/3 − 2/3 + 1/(8n)`.

</details>

### 5.4.3 Optimal Truncation and What Perturbation Theory Cannot See

A divergent series can still be useful: its partial sums approach the answer for a while before they run away. This section measures how close they get and where the series stops being useful.

#### Better, Then Worse

The series is *asymptotic*: at fixed order `N`, the error of `S_N = Σ_{n≤N}c_nλⁿ` vanishes faster than `λ^N` as `λ → 0`. Convergence would promise that at fixed `λ` the error vanishes as `N → ∞`. An asymptotic series keeps the first promise and breaks the second. The module's `phi4_zero_dim_partial_sums(lam, n_max)` returns the `S_N`.

**Example 5.26** (Better, then worse). At `λ = 0.1`:

```text
--- Example 5.26: Better, then worse
partial sums at lam = 0.1: |S_N - Z|
  N =  1: 8.06e-04
  N =  2: 1.05e-04
  N =  5: 1.66e-06
  N = 10: 5.44e-08
  N = 15: 2.18e-08
  N = 20: 4.61e-08
  N = 25: 3.40e-07
  N = 30: 6.83e-06
```

The error falls for 15 orders to `2×10⁻⁸` and then climbs without limit. The notebook plots the errors for several couplings: each curve is a V whose bottom lies deeper and further right for smaller `λ`, and never at zero. A navigator's corrections to a dead-reckoning fix help at first, but piling on ever less certain ones makes it worse.

#### The Smallest Term

The terms `|c_n|λⁿ ≈ (2λ/3)ⁿn!/(√2πn)` shrink while their ratio `2nλ/3` is below 1, so the smallest is near `n* ≈ 3/(2λ)`. There `(2λ/3)^{n*} = n*^{−n*}`, and Stirling gives

    |c_{n*}|λ^{n*} ≈ e^{−n*}/√(πn*) = e^{−3/(2λ)}/√(πn*).

*Optimal truncation* stops near the smallest term, with an error of that size. The module's `phi4_optimal_truncation(lam)` finds `n*` and returns it with the smallest term and the partial sum `S_{n*−1}` just before it.

**Example 5.27** (The smallest term). At `λ = 0.1`, `3/(2λ) = 15`:

```text
--- Example 5.27: The smallest term
smallest term at n* = 15: 4.425e-08; large-order estimate e^(-3/(2 lam))/sqrt(pi n*) = 4.456e-08
  ratio 0.9931;  neighbours: n = 14: 4.737e-08, n = 16: 4.429e-08
partial sum before the smallest term, S_(n*-1) = S_14: error 2.25e-08;  S_15: error 2.18e-08 (the best)
```

The smallest term is within 0.7 % of the estimate. The bottom of the V is flat, and the partial sums on both sides of the smallest term are good to about half of it. That is guaranteed: the partial sums of `e^{−u}` for `u ≥ 0` lie alternately above and below it, and integrating against the positive Gaussian weight carries this over to `Z`, so each error is smaller than the next term (Exercise 5.24).

The limit is not numerical. The coefficients are exact, and at any precision the error would still bottom out at `e^{−3/(2λ)}`, the barrier factor of Example 5.25. A function like `e^{−c/λ}` has a Taylor series at `λ = 0` whose every coefficient vanishes, so no finite order can see it. Such *non-perturbative* effects come in field theory from tunnelling and from field configurations, instantons, far from `φ = 0`, which a second course in quantum field theory meets.

#### Strong Coupling

The best accuracy, about `e^{−3/(2λ)}`, is spectacular at weak coupling and worthless at strong coupling.

**Example 5.28** (Strong coupling). The program finds the optimal order, the smallest term and the best partial sum for five couplings:

```text
--- Example 5.28: Strong coupling
  lam    Z(lam)        n*   smallest term   best |S_N - Z|   at N   relative
  0.05   0.99396361   30   9.606e-15       < 1e-14          --    < 1e-14 (rounding)
  0.10   0.98830640   15   4.425e-08       2.177e-08        15    2.2e-08
  0.20   0.97791537    8   1.107e-04       5.521e-05         7    5.6e-05
  0.50   0.95192637    3   1.567e-02       7.306e-03         3    7.7e-03
  1.00   0.91891891    2   9.115e-02       4.392e-02         1    4.8e-02
at lam = 1: S_1 = 1 - 1/8 = 0.875, Z = 0.9189, error 0.0439 = 4.8% of Z
```

Halving `λ` from 0.1 to 0.05 doubles `n*` and takes the best accuracy to the level of double-precision rounding. At `λ = 1`, where `Z = 0.919` is an ordinary number, the smallest term is the second, and the best the series can do is its first-order term, off by 0.044 (4.8 %); no work at higher orders helps. Perturbative QED, with `α ≈ 1/137`, meets the trouble only at orders of roughly `1/α`, far beyond any experiment; with a coupling of order one the same series is a qualitative guide at best. The diagrams of this chapter are the right tool exactly as long as the coupling is weak.

#### Exercises

**Exercise 5.23.** Predict `n*`, the smallest term and the best accuracy at `λ = 0.2`, and check with `phi4_optimal_truncation(0.2)`.

<details><summary>Answer</summary>

`n* ≈ 7.5`, so 7 or 8. The estimate of the smallest term is `e^{−7.5}/√(8π) = 1.10×10⁻⁴`, and the best sum should be good to about half of it. The module finds `n* = 8`, a smallest term of `1.107×10⁻⁴`, and an error of `5.5×10⁻⁵` for `S₇`.

</details>

**Exercise 5.24.** Show that for `λ > 0` the partial sums alternate around `Z`, `S_N ≥ Z` for even `N` and `S_N ≤ Z` for odd `N`, and that `|S_N − Z| ≤ |c_{N+1}|λ^{N+1}`.

<details><summary>Answer</summary>

For `u ≥ 0`, Taylor's theorem with the Lagrange remainder gives `e^{−u} − Σ_{k≤N}(−u)ᵏ/k! = (−1)^{N+1}e^{−ξ}u^{N+1}/(N + 1)!` with `0 ≤ ξ ≤ u`: sign `(−1)^{N+1}`, size at most `u^{N+1}/(N + 1)!`. Set `u = λx⁴/4!` and integrate against the positive weight `e^{−x²/2}/√(2π)`: `Z − S_N` has sign `(−1)^{N+1}` and size at most `|c_{N+1}|λ^{N+1}`. The program confirms both for `N ≤ 30` at `λ = 0.1`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- G. C. Wick, *The evaluation of the collision matrix*, Physical Review, 1950.
- M. Gell-Mann and F. Low, *Bound states in quantum field theory*, Physical Review, 1951.
- F. J. Dyson, *Divergence of perturbation theory in quantum electrodynamics*, Physical Review, 1952.
- C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969.
