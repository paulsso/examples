# Chapter 5 — Interacting Fields, Wick's Theorem and Feynman Diagrams

Up to now every field in this book has been free. A free field is a mattress of springs whose normal modes never talk to each other: a quantum put into one mode stays there forever, travels in a straight line and never scatters. That is a fine starting point and a dull universe. Real particles collide, decay and create new particles, and all of that needs an *interaction*, a term in the Hamiltonian that couples the modes. This chapter adds the simplest one, a quartic self-interaction `(λ/4!)φ⁴`, and builds the machinery that turns it into numbers: the interaction picture, the Dyson series, Wick's theorem and Feynman diagrams.

The plan is short to state. The interacting theory cannot be solved, but the free theory can, and an interaction-picture field *is* the free field. Every correlation function of the interacting theory becomes a series of vacuum expectation values of time-ordered products of free fields. Wick's theorem evaluates each of those as a sum over ways of pairing the fields, and each pair is the Feynman propagator `D_F` that Chapter 4 built. A Feynman diagram is a picture of one such pairing, and the rules for reading off its value, together with a symmetry factor that the pictures make easy to find, are the Feynman rules. The diagrams are bookkeeping for Wick contractions, and very good bookkeeping: they turn a combinatorial explosion of terms into a short list of graphs.

After this chapter you will be able to derive the Gell-Mann–Low formula for correlation functions, prove and use Wick's theorem, draw every diagram of a φ⁴ correlator at low order, compute symmetry factors in two independent ways, explain why vacuum bubbles drop out and why `ln Z` keeps only connected diagrams, and evaluate simple diagrams for a single field mode. The last sub chapter shrinks spacetime to a single point. What is left is an ordinary integral whose perturbation series counts Feynman diagrams exactly, and whose exact value we know. It shows, with no approximation anywhere, that the perturbation series of field theory does not converge: it is an asymptotic series, excellent at weak coupling and useless at strong coupling, and it misses effects of order `e^{−3/(2λ)}` by construction.

The course module `qft.py` provides the zero-dimensional integral, its series and the brute-force diagram enumerator `phi4_wick_diagrams`. The book's program `book/examples/ch05.py` adds a second laboratory, one field mode as a matrix in a truncated Fock space, in which every formula of the chapter can be checked against exact quantum mechanics. Units are natural (`ħ = c = 1`) and the metric is `(+, −, −, −)`. One-particle states are normalized relativistically, `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`, as in Chapter 3. The notebook `notebooks/ch05-feynman-diagrams.ipynb` draws the diagrams and plots the series.

## 5.1 The Interaction Picture and the Dyson Series

The first task is to write the time evolution of an interacting theory in terms of free fields. The interaction picture does it by splitting the evolution in two: the free part moves the operators, and what is left over moves the states. The left-over evolution is the Dyson series of the advanced quantum mechanics book, §4.1.2, with one new ingredient: we need it between the infinite past and the infinite future, and the free vacuum must be turned into the interacting one on the way.

### 5.1.1 The Free Part and the Interaction

This section sets up the theory, counts the dimensions of its coupling, and defines the field that perturbation theory works with.

#### The φ⁴ Theory

The Lagrangian density of a real scalar field with a quartic self-interaction is

    ℒ = ½ ∂_μφ ∂^μφ − ½ m²φ² − (λ/4!) φ⁴.

The first two terms are the Klein–Gordon Lagrangian of Chapter 2. The canonical momentum is still `π = ∂_tφ`, because the new term contains no derivatives, so the Legendre transform adds the potential with the opposite sign:

    H = ∫d³x [ ½π² + ½(∇φ)² + ½m²φ² ] + ∫d³x (λ/4!) φ⁴ = H₀ + H_int.

`H₀` is the free Hamiltonian, which Chapter 3 diagonalized into a sum of oscillators, one per momentum. `H_int` couples them. In the mattress picture, each spring of the mattress is no longer perfectly harmonic: it stiffens when stretched far, by an amount proportional to the fourth power of the stretch. A wave sent into such a mattress does not keep its shape; it scatters off other waves, and in the quantum theory quanta scatter off quanta.

Why this term, out of all possible ones? Three reasons. It is the lowest power that keeps the energy bounded below for `λ > 0`; a cubic term `gφ³` would make the potential fall without limit for one sign of `φ`. It respects the symmetry `φ → −φ`, so it cannot change the number of quanta by an odd amount. And, as the next example shows, it is the one polynomial interaction whose coupling is dimensionless in four spacetime dimensions. The `4!` is a convention that pays for itself: the four identical fields at a vertex can be attached to four lines in `4!` ways, and the factor cancels that count, as [§5.3.2](#532-symmetry-factors) shows in detail.

In natural units every quantity has a dimension that is a power of mass. The action `S = ∫d^dx ℒ` must be dimensionless, since it appears as `e^{iS}`, and `d^dx` has dimension `−d`, so `ℒ` has dimension `d`. The kinetic term `∂_μφ∂^μφ` fixes the field: two derivatives contribute 2, so `2[φ] + 2 = d` and `[φ] = (d − 2)/2`. A coupling `g_n` multiplying `φⁿ` then has `[g_n] = d − n(d − 2)/2`.

**Example 5.1** (The mass dimension of a coupling). The program tabulates `[φ]` and the dimensions of the couplings of `φ³`, `φ⁴` and `φ⁶` for `d = 2, 3, 4` and `6`, and checks that each is zero exactly at the dimension `d_c = 2n/(n − 2)` where `n[φ] = d`:

```text
--- Example 5.1: The mass dimension of a coupling
d = spacetime dimension; [phi] = (d - 2)/2; coupling of phi^n has [g_n] = d - n (d - 2)/2
   d   [phi]   [g_3]   [g_4]   [g_6]
   2       0       2       2       2
   3     1/2     3/2       1       0
   4       1       1       0      -2
   6       2       0      -2      -6
```

In our world, `d = 4`, the field has the dimension of a mass and `λ` is a pure number. The expansion parameter of perturbation theory is then `λ` itself, with no energy scale attached, which is why the theory makes sense at all energies at once (up to the logarithmic effects of a second course in quantum field theory). The `φ⁶` coupling has dimension `−2`: it must be written `1/M²` for some mass `M`, and its effects grow like `(E/M)²` with energy. Couplings of negative dimension are the hallmark of theories that are only valid below some scale, such as Fermi's theory of the weak interaction. The `φ³` coupling has positive dimension in `d = 4`, so its effects fade at high energy; it is dimensionless in `d = 6`, which is why `φ³` in six dimensions is a favourite toy model.

#### The Interaction-Picture Field

Three pictures describe the same evolution, and they differ in what carries the time dependence. The table compares them, as in the advanced quantum mechanics book, §4.1.1.

| Picture | States evolve with | Operators evolve with |
|---|---|---|
| Schrödinger | `H` | nothing |
| Heisenberg | nothing | `H` |
| interaction | `H_I(t)` (what `H₀` leaves) | `H₀` |

Fix a reference time `t₀ = 0`, at which all three pictures agree. The interaction-picture field is

    φ_I(t, x) = e^{iH₀t} φ(0, x) e^{−iH₀t}.

Because `H₀` is the free Hamiltonian, `φ_I` is exactly the free Heisenberg field of Chapter 3, with its mode expansion

    φ_I(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} ( a_p e^{−ip·x} + a_p† e^{ip·x} ),   p⁰ = E_p.

This is the point of the construction: everything we know about free fields, the commutators, the vacuum `|0⟩` with `a_p|0⟩ = 0` and the propagators, applies to `φ_I` unchanged. The true Heisenberg field `φ(t, x) = e^{iHt}φ(0, x)e^{−iHt}` is related to it by

    φ(t, x) = U†(t, 0) φ_I(t, x) U(t, 0),     U(t, 0) = e^{iH₀t} e^{−iHt}.

`U` is the part of the evolution that the free motion does not account for. Differentiate it:

    i ∂_t U = e^{iH₀t}(−H₀ + H) e^{−iHt} = e^{iH₀t} H_int e^{−iH₀t} · e^{iH₀t} e^{−iHt} = H_I(t) U(t, 0),

where we inserted `1 = e^{−iH₀t}e^{iH₀t}`, and

    H_I(t) = e^{iH₀t} H_int e^{−iH₀t} = ∫d³x (λ/4!) φ_I(t, x)⁴.

The interaction-picture Hamiltonian is the interaction written with free fields. A camera that pans along with a train shows the passengers sitting still; whatever motion it still sees is caused by something other than the train. The interaction picture is that camera, with the free evolution as the train.

The book's program uses one field mode as a laboratory. A single mode of frequency `ω` is the field theory of a world with no space, only time, and its field operator is the oscillator coordinate `x = (a + a†)/√(2ω)` with `H₀ = ω(a†a + ½)`. Chapter 3 showed that a free field is a collection of such oscillators. Adding `(λ/4!)x⁴` gives the anharmonic oscillator of the quantum mechanics book, §11.2, now read as an interacting field theory in `0 + 1` dimensions. Everything can be computed exactly with matrices in a truncated Fock space, so every formula of this chapter can be tested.

**Example 5.2** (The interaction picture for one anharmonic mode). With `ω = 1` and `λ = 1`, in 60 number states, the program forms `x_I(t) = e^{iH₀t}xe^{−iH₀t}` and compares it with the free solution `x cos ωt + (p/ω) sin ωt`. It then forms `U(t) = e^{iH₀t}e^{−iHt}` from the exact eigenvectors of `H` and tests `i∂_tU = H_I(t)U` by central differences of step `h`:

```text
--- Example 5.2: The interaction picture for one anharmonic mode
omega = 1.0, lam = 1.0, t = 0.7, 60 number states
  max |x_I(t) - (x cos wt + p sin wt / w)| = 1.2e-14   (x_I is the free field)
  i dU_I/dt - H_I(t) U_I, relative residual:
    h = 2e-4: 1.86e-05   h = 1e-4: 4.64e-06   ratio 4.000
```

The interaction-picture coordinate oscillates exactly as a free one does, although the Hamiltonian is anharmonic. The equation for `U` holds: the residual is the `O(h²)` error of the central difference, as the ratio of exactly 4 when `h` halves shows, and it vanishes as `h → 0`.

#### Exercises

**Exercise 5.1.** Find the mass dimension of the coupling of `φ⁴` in three spacetime dimensions, and of `φ⁶` in three and `φ³` in six. Which are dimensionless?

<details><summary>Answer</summary>

In `d = 3`, `[φ] = ½`, so `[g_4] = 3 − 2 = 1` and `[g_6] = 3 − 3 = 0`. In `d = 6`, `[φ] = 2` and `[g_3] = 6 − 6 = 0`. The `φ⁶` coupling in three dimensions and the `φ³` coupling in six are dimensionless, like `λ` in four.

</details>

**Exercise 5.2.** Show that `φ_I` satisfies the free Klein–Gordon equation, while the Heisenberg field satisfies `(□ + m²)φ = −(λ/3!)φ³`.

<details><summary>Answer</summary>

`φ_I` evolves with `H₀`, so `∂_tφ_I = i[H₀, φ_I] = π_I` and `∂_tπ_I = i[H₀, π_I] = ∇²φ_I − m²φ_I`, using `[φ(x), π(y)] = iδ³(x − y)`. The Heisenberg field evolves with `H`, and `i[H_int, π(x)] = −(λ/4!)·4φ³(x)` adds `−(λ/3!)φ³` to `∂_tπ`. This is the Euler–Lagrange equation of ℒ.

</details>

**Exercise 5.3.** Why is a theory with only `gφ³` as interaction unacceptable as a quantum theory, even though its Feynman rules are perfectly well defined?

<details><summary>Answer</summary>

The potential `½m²φ² + (g/3!)φ³` falls without bound for large `φ` of sign opposite to `g`. The Hamiltonian has no ground state, so there is no stable vacuum to expand around; the perturbative vacuum can tunnel away. Its perturbation series exists order by order, but it describes a metastable state. Section 5.4.2 meets the same problem in φ⁴ theory with `λ < 0`.

</details>

### 5.1.2 The Dyson Series

The equation `i∂_tU = H_I(t)U` looks like a Schrödinger equation with a time-dependent Hamiltonian, and its solution is the Dyson series. This section derives it, tests it on a mode driven by a classical source, and explains the role of the time ordering.

#### Iterating the Equation for U

Write `U(t, t₀)` for the evolution operator from `t₀` to `t`, with `U(t₀, t₀) = 1`. It obeys `i∂_tU(t, t₀) = H_I(t)U(t, t₀)`, which integrates to

    U(t, t₀) = 1 − i ∫_{t₀}^{t} dt₁ H_I(t₁) U(t₁, t₀).

Substitute the equation into itself, again and again:

    U(t, t₀) = 1 + (−i)∫_{t₀}^{t} dt₁ H_I(t₁) + (−i)² ∫_{t₀}^{t} dt₁ ∫_{t₀}^{t₁} dt₂ H_I(t₁)H_I(t₂) + … .

The `n`-th term has `n` factors of `H_I` at times `t ≥ t₁ ≥ t₂ ≥ … ≥ t_n ≥ t₀`, latest on the left. The story it tells is the one of the advanced quantum mechanics book, §4.1.2: the system evolves freely, is kicked by the interaction at `t_n`, evolves freely, is kicked again, and the amplitude sums over all numbers and times of kicks. In field theory a kick creates and destroys quanta, so the intermediate states can contain any number of particles.

The cleanest test of the series is a mode driven by a classical source, `H_int = J(t)x`. It is the field-theory model of a current that radiates. Starting in the vacuum, the source can leave the mode in a state with any number of quanta, and the amplitude `⟨0|U(∞, −∞)|0⟩` that it leaves the vacuum intact is the *vacuum persistence amplitude*. Its first-order term is `−i∫J⟨0|x_I|0⟩ = 0`, and so is every odd term. The second-order term is

    A = (−i)² ∫dt₁ ∫^{t₁}dt₂ J(t₁)J(t₂) ⟨0|x_I(t₁)x_I(t₂)|0⟩ = −½ ∫dt₁∫dt₂ J(t₁)J(t₂) G_F(t₁ − t₂),

with `G_F(t) = e^{−iω|t|}/(2ω)`. The second form uses the time-ordering identity of the next topic. For `t₁ > t₂`, `x_I(t₂)|0⟩ = e^{iωt₂}|1⟩/√(2ω)` and `⟨0|x_I(t₁) = ⟨1|e^{−iωt₁}/√(2ω)`, so the matrix element is `e^{−iω(t₁−t₂)}/(2ω)`: this is the one-mode Feynman propagator of Chapter 4.

**Example 5.3** (Dyson series for a mode driven by a source). Take `J(t) = ½e^{−t²/2}` and `ω = 1`. The program integrates the Schrödinger equation from `t = −10` to `10` in 40 number states, which is exact to the precision shown, and compares the vacuum amplitude with the series truncated after second order, after fourth order, and summed to all orders as `exp(A)`:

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

Second order is off by 0.04, fourth by 0.004, and `exp(A)` agrees to all ten digits. The fourth-order term of the Dyson series is exactly `A²/2`, the sixth `A³/3!`, and so on; Section 5.2 shows why (Wick's theorem pairs the four `x`'s in three ways), and [§5.3.3](#533-connected-diagrams-and-vacuum-bubbles) shows that this exponentiation is general. The last line has a physical reading. The real part of the exponent is `−|J̃(ω)|²/(4ω)`, with `J̃(ω) = ∫J(t)e^{iωt}dt` the Fourier component of the source at the mode's frequency. The probability of emitting nothing is `e^{−N̄}`, with `N̄ = |J̃(ω)|²/(2ω)`: the emitted quanta are Poisson distributed, as for the coherent states of the quantum mechanics book, §5.3. A classical current radiates a coherent state.

#### Time Ordering and the 1/n!

The nested integrals are awkward. Each covers the region `t₁ ≥ t₂ ≥ … ≥ t_n`, a simplex that is one of `n!` congruent pieces of the cube `[t₀, t]ⁿ`. Define the *time-ordered product* `T{H_I(t₁)…H_I(t_n)}` as the product with the factors rearranged so that later times stand to the left. On each of the `n!` pieces of the cube, `T` rearranges the integrand into the same ordered form, and the integral over each piece equals the integral over the simplex. So

    ∫_{t₀}^{t}dt₁∫_{t₀}^{t₁}dt₂…∫_{t₀}^{t_{n−1}}dt_n H_I(t₁)…H_I(t_n) = (1/n!) ∫_{t₀}^{t}dt₁…∫_{t₀}^{t}dt_n T{H_I(t₁)…H_I(t_n)},

and the series becomes a time-ordered exponential:

    U(t, t₀) = T exp(−i∫_{t₀}^{t}dt′ H_I(t′)) = Σ_n (−i)ⁿ/n! ∫dt₁…dt_n T{H_I(t₁)…H_I(t_n)}.

The `1/n!` is not the `1/n!` of an ordinary exponential that happens to survive. It is the price of integrating over the whole cube instead of one ordered slice, and it reappears in [§5.3.2](#532-symmetry-factors), where it cancels against the `n!` ways of labelling the vertices of a diagram. In a covariant theory `H_I(t) = ∫d³x ℋ_I(x)`, and the exponent becomes `−i∫d⁴x ℋ_I(x)`, an integral over all of spacetime. That form shows that time ordering of the *densities* is what matters; for spacelike separated points their order is frame dependent, but they commute by the causality of Chapter 4, so `T` is unambiguous.

If the `H_I(t)` at different times commuted, `T` could be dropped and `U` would be an ordinary exponential. They do not, and the difference is physical.

**Example 5.4** (Forgetting the time ordering). For the source of Example 5.3, the program evaluates the second-order term without `T`, `(−i)²/2·⟨0|(∫J x_I dt)²|0⟩`, and compares it with the correct term `A`:

```text
--- Example 5.4: Forgetting the time ordering
second order with T:     -0.1444659187 +0.2384302735i
second order without T:  -0.1444659187 +0.0000000000i
difference: +0.0e+00 +0.2384302735i  (the commutator term)
```

The two agree in their real part, `−|J̃(ω)|²/(4ω)`, which fixes the emission probability. They differ by a purely imaginary term, which the program checks against the integral of the commutator `[x_I(t₁), x_I(t₂)] = −i sin(ω(t₁ − t₂))/ω`. That imaginary part is a phase: the source shifts the energy of the vacuum while it acts, and the phase records the accumulated shift. Without `T` the theory would get the probability right and the energy wrong, and every interference effect that depends on the phase would be lost.

#### Exercises

**Exercise 5.4.** Check the `1/n!` for `n = 3` directly: into how many ordered simplices does the cube `[0, t]³` divide, and why are their integrals equal after time ordering?

<details><summary>Answer</summary>

Into `3! = 6`, one for each ordering of `t₁, t₂, t₃`. On the piece where, say, `t₂ > t₃ > t₁`, `T{H(t₁)H(t₂)H(t₃)} = H(t₂)H(t₃)H(t₁)`, and renaming the variables maps this piece and its integrand onto the standard simplex `t₁ > t₂ > t₃` with integrand `H(t₁)H(t₂)H(t₃)`. Each of the six pieces gives the nested integral, so the cube integral is 6 times it.

</details>

**Exercise 5.5.** For the source of Example 5.3, compute the mean number of emitted quanta `N̄ = |J̃(ω)|²/(2ω)` and the probability of emitting exactly one quantum.

<details><summary>Answer</summary>

`J̃(ω) = J₀√(2π)τe^{−ω²τ²/2} = 0.5·2.5066·0.6065 = 0.7602`, so `N̄ = 0.7602²/2 = 0.2889`. The vacuum persists with probability `e^{−0.2889} = 0.7491`, as Example 5.3 prints, and exactly one quantum is emitted with probability `N̄e^{−N̄} = 0.2164`.

</details>

**Exercise 5.6.** Show that if `[H_I(t), H_I(t′)] = 0` for all `t, t′`, the time-ordered exponential is the ordinary exponential `exp(−i∫H_I dt)`. Give an example of such a system.

<details><summary>Answer</summary>

If all the factors commute, `T` reorders nothing, and `(1/n!)∫…∫H_I(t₁)…H_I(t_n) = (1/n!)(∫H_I)ⁿ`, the exponential series. An example is a spin in a magnetic field of fixed direction but varying strength, `H_I(t) = B(t)σ_z`, for which `U = exp(−iσ_z∫B dt)`.

</details>

### 5.1.3 The Interacting Vacuum and the Gell-Mann–Low Formula

Correlation functions are expectation values in the *interacting* vacuum `|Ω⟩`, the ground state of `H`, which we do not know. The free vacuum `|0⟩`, the ground state of `H₀`, is all we have. This section shows how evolution over a long, slightly imaginary time turns one into the other, and derives the formula on which all of perturbation theory rests.

#### Projecting onto |Ω⟩

Expand `|0⟩` in eigenstates of the full `H`, `H|n⟩ = E_n|n⟩`, with `|Ω⟩` the lowest:

    e^{−iHT}|0⟩ = e^{−iE_ΩT}|Ω⟩⟨Ω|0⟩ + Σ_{n≠Ω} e^{−iE_nT}|n⟩⟨n|0⟩.

For real `T` the excited terms keep oscillating forever. Now let `T` run to infinity along a direction slightly below the real axis, `T → ∞(1 − iε)`. Every term picks up a factor `e^{−εE_nT}`, and the excited states, with larger `E_n`, die faster than the ground state. Relative to the first term they vanish, and

    |Ω⟩ = lim_{T→∞(1−iε)} e^{−iHT}|0⟩ / (e^{−iE_ΩT}⟨Ω|0⟩).

The small imaginary part is a friction that damps everything except the slowest-decaying component, and the slowest is the ground state. It is the same `iε` that Chapter 4 used to choose the Feynman contour, and it picks the same direction. Because `H₀|0⟩ = 0` (with the zero-point energy removed by normal ordering), `e^{−iHT}|0⟩ = e^{−iHT}e^{iH₀T}|0⟩ = U(0, −T)|0⟩`: the projection is evolution in the interaction picture from the far past. Gell-Mann and Low (1951) put the argument in this form. Its one assumption is that `⟨Ω|0⟩ ≠ 0`, that the free vacuum has some component along the true one.

**Example 5.5** (Imaginary time projects onto the interacting vacuum). Rotating all the way, `T = −iτ`, turns the oscillating factors into pure decays, `e^{−Hτ}`, as in the imaginary-time path integral of the advanced quantum mechanics book, §8.3. The program takes the anharmonic mode with `λ = 1` in 80 number states, applies `e^{−Hτ}` to `|0⟩`, normalizes, and measures how much of the state is not yet `|Ω⟩`:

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

The free vacuum already has 99.87 % overlap with the true one; the weak quartic term only squeezes the ground state slightly. The remainder dies by a factor of 98.4 per unit of `τ` from `τ = 1` on, which is `e^{2(E₂ − E₀)}` with `E₂` the second excited level. It is the second, not the first, because `x⁴` is even and can connect `|0⟩` only to even states. The first step falls faster, by 112, because the higher even states die faster still and are gone after one unit of `τ`.

#### The Correlation-Function Formula

Now evaluate the two-point function `⟨Ω|φ(x)φ(y)|Ω⟩` for `x⁰ > y⁰ > −T`. Write the Heisenberg fields as `φ(x) = U(0, x⁰)φ_I(x)U(x⁰, 0)`, which is `U†(x⁰, 0)φ_I(x)U(x⁰, 0)` with the composition rule `U(t₁, t₂)U(t₂, t₃) = U(t₁, t₃)`. Insert the projection for `|Ω⟩` and its conjugate for `⟨Ω|`:

    ⟨Ω|φ(x)φ(y)|Ω⟩ = ⟨0|U(T, x⁰) φ_I(x) U(x⁰, y⁰) φ_I(y) U(y⁰, −T)|0⟩ / (|⟨Ω|0⟩|² e^{−iE_Ω·2T}).

The operators stand in time order, latest on the left. The denominator is unknown, but the same projection applied to `1 = ⟨Ω|Ω⟩` gives `|⟨Ω|0⟩|²e^{−iE_Ω·2T} = ⟨0|U(T, −T)|0⟩`, and dividing removes it. Each `U` is a time-ordered exponential over its own interval, and the intervals are already in order, so the whole numerator is one time-ordered product. The same holds for `y⁰ > x⁰` with the fields swapped. The result, for any number of fields, is

    ⟨Ω|T φ(x₁)…φ(x_k)|Ω⟩ = ⟨0|T φ_I(x₁)…φ_I(x_k) exp(−i∫d⁴z ℋ_I(z))|0⟩ / ⟨0|T exp(−i∫d⁴z ℋ_I(z))|0⟩,

with the time integrals running over `(−T, T)` and `T → ∞(1 − iε)`. This is the Gell-Mann–Low formula. Its left side is what we want; its right side contains only free fields and the free vacuum. Expanding the exponentials gives a series in `λ` whose every term is a vacuum expectation value of a time-ordered product of free fields. Section 5.2 evaluates those.

The denominator is not a nuisance to be divided away blindly. It is the amplitude for the vacuum to remain the vacuum, `|⟨Ω|0⟩|²e^{−i(E_Ω − E₀)·2T}`, and it carries the energy of the interacting vacuum in its phase.

**Example 5.6** (The denominator carries the vacuum energy). The program evaluates `⟨0|U(T, −T)|0⟩` for the anharmonic mode with `λ = 1`, `T′ = T(1 − iε)` and `ε = 0.1`, using the exact eigenvectors, and extracts the energy as `(i/2T′)ln⟨0|U|0⟩`:

```text
--- Example 5.6: The denominator carries the vacuum energy
<0|U_I(T,-T)|0> with T -> T(1 - i eps), eps = 0.1; estimate (i/2T') ln<0|U|0>:
  T =  1: 0.02743603 -7.72e-04i
  T =  5: 0.02774037 -1.40e-04i
  T = 20: 0.02773943 -3.31e-05i
  T = 40: 0.02773778 -1.65e-05i
exact E_Omega - omega/2 = 0.02773613
```

The estimate converges to the energy shift `E_Ω − ω/2 = 0.02773613` of the ground state. What is left at large `T` is the overlap: `(i/2T′)ln|⟨Ω|0⟩|²`, with `ln 0.998665 = −0.0013354`, has a real part `0.0013354·ε/(2T|1 − iε|²) = 6.6×10⁻⁵/T` and an imaginary part `−6.6×10⁻⁴/T`, which are the `1.65×10⁻⁶` and `−1.65×10⁻⁵` left at `T = 40`. The vacuum energy is the rate at which the denominator's phase turns. [§5.3.3](#533-connected-diagrams-and-vacuum-bubbles) computes it from diagrams.

#### Exercises

**Exercise 5.7.** What goes wrong if `T` is sent to infinity along `(1 + iε)` instead of `(1 − iε)`?

<details><summary>Answer</summary>

Each term gets `e^{+εE_nT}`, so the highest-energy components grow fastest. Instead of projecting onto the ground state the limit is dominated by the top of the spectrum, which in field theory does not exist; the limit diverges. The sign of `iε` is the choice of the causal direction, as for the Feynman contour.

</details>

**Exercise 5.8.** Use the numbers of Example 5.6 to predict the real and imaginary parts of the estimate at `T = 80`. What must be done with the logarithm there?

<details><summary>Answer</summary>

The residuals scale as `1/T`, so the real part should be `0.02773613 + 6.6×10⁻⁵/80 = 0.0277370` and the imaginary part `−6.6×10⁻⁴/80 = −8.3×10⁻⁶`; the program confirms both. (Excited states contribute terms that fall like `e^{−2εT(E_n − E_Ω)}`, which are negligible by then.) But the phase of `⟨0|U|0⟩` is `−2(E_Ω − ω/2)T ≈ −4.44` rad at `T = 80`, beyond `−π`. The principal branch of the logarithm would jump by `2πi` and give an estimate of `−0.011`; the logarithm must follow the phase continuously from small `T`.

</details>

**Exercise 5.9.** In a field theory in a box of volume `V`, the overlap `|⟨Ω|0⟩|²` falls like `e^{−cV}` for some `c > 0`. Why, and why does the Gell-Mann–Low formula still work?

<details><summary>Answer</summary>

The interaction dresses every region of space independently, and the overlap of two product states is the product of the local overlaps, one factor per region, each slightly less than 1. In infinite volume the overlap is zero. The formula still works because the overlap appears identically in the numerator and the denominator and cancels at every finite volume before the limit is taken. What the formula does need is a starting state that is not orthogonal to the true vacuum at any finite volume; Chapter 12 meets vacua for which choosing that starting state is the whole problem.

</details>
