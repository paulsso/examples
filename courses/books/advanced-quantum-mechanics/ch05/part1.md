# Chapter 5 — Adiabatic Evolution and Geometric Phases

Most Hamiltonians in the laboratory are not constant: a field is ramped, a laser detuned, a trap wall pulled back, a molecule's nuclei move while its electrons adjust. When the change is slow, quantum mechanics makes a simple promise: a system that starts in an energy eigenstate stays in the corresponding eigenstate of the Hamiltonian *at each instant*, and only its phase records the journey. This chapter makes the promise precise, measures how slow "slow" must be, and finds where it breaks: at an avoided crossing, where the gap nearly closes and the system may jump it.

The phase is the more surprising half of the story. Besides the dynamical phase `−(1/ħ)∫E dt`, a state carried slowly around a closed loop of parameters picks up a second phase that depends only on the *shape* of the loop, not on the speed. Berry (1984) recognized this geometric phase as a property of the space of states itself, the geometry that also turns a Foucault pendulum. The Aharonov–Bohm effect, the sign change of a spinor turned by `2π` and the quantized Hall conductance of a band insulator are all instances of it.

After this chapter you will be able to derive the adiabatic theorem and its condition, compute the Landau–Zener probability of jumping a gap, compute Berry phases that no arbitrary eigensolver phase can spoil, separate geometric from dynamical phases, evaluate an Aharonov–Bohm phase, and compute the Chern number of a band. The tools are the course module `aqm.py` and the chapter's program `book/examples/ch05.py`, which prints and checks every number quoted here; the notebook `notebooks/ch05-geometric-phases.ipynb` draws the figures described in words below.

The chapter builds on the avoided crossing (the quantum mechanics book, §7.4.2) and the spin-½ Bloch sphere with its `4π` periodicity (the quantum mechanics book, §8.3.1 and §8.4.3), and on the first-order transition amplitude of [§4.2.1](04-golden-rule.md#421-first-order-amplitudes). Units are `ħ = 1` model units, except for the Aharonov–Bohm numbers of [§5.4.2](05-geometric-phases.md#542-the-aharonovbohm-effect), which are in SI.

## 5.1 The Adiabatic Theorem

A slowly changing Hamiltonian has slowly changing eigenstates. This sub chapter shows that the state follows them, derives the condition for it, introduces the two phases collected on the way, and shows where a closing gap defeats the theorem.

### 5.1.1 Instantaneous Eigenstates and Their Phases

Write the state in a basis of eigenstates that moves with time, and see which terms of the Schrödinger equation slowness makes small.

#### Slowly Changing Hamiltonians

Let the Hamiltonian depend on time only through a set of parameters `R = (R₁, R₂, …)`, such as the three components of a magnetic field, the positions of nuclei or the width of a box, so that `H(t) = H(R(t))`. At each fixed `R` the Hamiltonian has its own eigenvalue problem,

    H(R)|n(R)⟩ = E_n(R)|n(R)⟩,

whose solutions are the **instantaneous eigenstates** and **energies**. They do not solve the time-dependent Schrödinger equation; they are a basis, defined pointwise, to expand the true state in. Each `|n(R)⟩` is defined only up to a phase (the quantum mechanics book, §7.4.3); a choice that varies smoothly with `R` is called a **gauge**, and [§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge) examines how much it matters.

The **adiabatic theorem** (Born and Fock 1928) states: if `H(R(t))` changes slowly enough, and the level `E_n` stays separated from all others by a gap, then a system prepared in `|n(R(0))⟩` is found at time `t` in `|n(R(t))⟩`, up to a phase. The state does not stay where it was; it *moves with the eigenstate*.

A waiter carrying a full glass across a room is the everyday picture. Walked slowly, the surface stays level, always in the equilibrium of the moment; jerked, it sloshes. Changes much slower than one slosh period leave the surface calm. In quantum mechanics the slosh frequency is the Bohr frequency `(E_m − E_n)/ħ` to the nearest other level.

**Example 5.1** (Following a turning field). Take a spin ½ in a field of fixed strength whose direction is turned from `z` to `x` at a constant rate during a time `T`:

    H(t) = (ω₀/2) n̂(t)·σ,   n̂(t) = (sin ϑ(t), 0, cos ϑ(t)),   ϑ(t) = (π/2)(t/T).

The spin starts aligned with the field, in `|↑⟩`. The program integrates with `aqm.two_level_step_propagators`, the exact propagators `exp(−i dt b·σ)` of short steps with the field `b` frozen at each midpoint, and projects onto the aligned state along `x`, `aqm.spin_half_along(π/2, 0)`:

```text
--- Example 5.1: Following a turning field
H = (omega0/2) n(t).sigma, omega0 = 1, n turned from z to x in time T; start aligned
     T    steps    P(still aligned)   1 - P
      1    2000    0.54201551       4.580e-01
     10    4000    0.97873471       2.127e-02
    100   20000    0.99998378       1.622e-05
```

Turned within one time unit, less than a Larmor period `2π/ω₀`, the field leaves almost half the population behind. Turned over sixteen Larmor periods, it is followed to two parts in `10⁵`. Each line is checked against the exact closed form of [§5.1.2](05-geometric-phases.md#512-the-adiabatic-condition).

#### The Equation for the Amplitudes

To see why slowness helps, expand the state in the moving basis. Write

    ψ(t) = Σ_n c_n(t) e^{iθ_n(t)} |n(t)⟩,   θ_n(t) = −(1/ħ) ∫₀ᵗ E_n(t′) dt′,

where `|n(t)⟩` abbreviates `|n(R(t))⟩` and `e^{iθ_n}` is the **dynamical phase**, the phase of a stationary state with its energy frozen at each instant. Substitute into `iħ ∂_t ψ = Hψ`. Of the three terms of the derivative, `ċ_n|n⟩`, `c_n|ṅ⟩` and `iθ̇_n c_n|n⟩`, the last, times `iħ`, is `E_n c_n|n⟩` and cancels the right-hand side. What remains is

    Σ_n (ċ_n|n⟩ + c_n|ṅ⟩) e^{iθ_n} = 0.

Take the inner product with `⟨m|`:

    ċ_m = −Σ_n c_n ⟨m|ṅ⟩ e^{i(θ_n − θ_m)}.

For `m ≠ n`, differentiate `H|n⟩ = E_n|n⟩` in time, `Ḣ|n⟩ + H|ṅ⟩ = Ė_n|n⟩ + E_n|ṅ⟩`, and project on `⟨m|`:

    ⟨m|Ḣ|n⟩ + E_m⟨m|ṅ⟩ = E_n⟨m|ṅ⟩,   so   ⟨m|ṅ⟩ = ⟨m|Ḣ|n⟩/(E_n − E_m).

Separating the diagonal term from the rest gives the exact equation for the amplitudes:

    ċ_m = −c_m⟨m|ṁ⟩ − Σ_{n≠m} c_n e^{i(θ_n − θ_m)} ⟨m|Ḣ|n⟩/(E_n − E_m).

Nothing has been approximated yet. The first term involves only level `m` and, as shown next, changes only the phase of `c_m`. The second transfers amplitude from the other levels; it is proportional to the rate `Ḣ`, divided by a gap, and multiplied by a phase factor oscillating at the Bohr frequency `(E_n − E_m)/ħ`. Slowness suppresses it.

**Example 5.2** (Two identities of the instantaneous basis). For the spin-½ Hamiltonian `H = ½ n̂·σ` with `n̂` along the polar angles `(θ, φ)`, the program differentiates the aligned state `|+⟩ = (cos θ/2, e^{iφ} sin θ/2)` with respect to `φ` by central differences, at `θ = 1`, `φ = 0.4`, and evaluates both sides of the identity `⟨−|∂+⟩ = ⟨−|∂H|+⟩/(E₊ − E₋)`:

```text
--- Example 5.2: Two identities of the instantaneous basis
theta = 1, phi = 0.4, field along (theta, phi), E = +-1/2; derivatives in phi:
  <+|d+>          = +0.00000000 +0.22984885i   (i sin^2(theta/2) = +0.22984885i)
  <-|d+>          = -0.00000000 -0.42073549i
  <-|dH|+>/(E+ - E-) = -0.00000000 -0.42073549i
```

The two sides agree to all printed digits, and the diagonal element `⟨+|∂+⟩` is purely imaginary, as it must be for a normalized state (Exercise 5.1). For a field turning about `z` at the rate `ω = φ̇`, the coupling to the other level is `|⟨−|ṅ⟩| = (ω/2) sin θ` (Exercise 5.2).

#### Two Phases

The **adiabatic approximation** drops the sum over `n ≠ m`. Each amplitude then evolves by itself, `ċ_m = −c_m⟨m|ṁ⟩`, with the solution

    c_m(t) = c_m(0) e^{iγ_m(t)},   γ_m(t) = i ∫₀ᵗ ⟨m|ṁ⟩ dt′.

Because `⟨m|ṁ⟩` is imaginary, `γ_m` is real and `|c_m|` is constant: populations do not change, which is the adiabatic theorem. A system that starts in `|n⟩` stays there and ends as

    ψ(t) = e^{iθ_n(t)} e^{iγ_n(t)} |n(t)⟩.

The dynamical phase `θ_n` depends on how long the trip took. The second phase `γ_n`, with `γ̇_n = i⟨n|ṅ⟩`, does not: `ṅ = (∇_R n)·Ṙ` turns it into a line integral along the path in parameter space,

    γ_n = i ∫ ⟨n|∇_R n⟩·dR,

in which the speed `Ṙ` has disappeared. Run the same path twice as slowly and `θ_n` doubles while `γ_n` stays the same. For decades this phase was dismissed, because on an open path it can be changed at will by rephasing the basis states ([§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge)); Berry's observation was that on a closed path it cannot.

**Example 5.3** (The Berry connection of spin ½). `A_φ = i⟨+|∂_φ +⟩` is the **Berry connection** ([§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge)). In the gauge `(cos θ/2, e^{iφ} sin θ/2)`, `∂_φ` brings down `i` on the lower component only, so `A_φ = −sin²(θ/2)`, while `A_θ = 0` since both components are real in `θ`. By finite differences:

```text
--- Example 5.3: The Berry connection of spin 1/2
gauge (cos theta/2, e^{i phi} sin theta/2); A_phi = i<+|d_phi +>, A_theta = i<+|d_theta +>
  theta      A_phi (finite diff)  -sin^2(theta/2)   A_theta
  0.523599   -0.06698730          -0.06698730       -8.2e-14
  1.047198   -0.25000000          -0.25000000       +5.6e-13
  1.570796   -0.50000000          -0.50000000       -9.9e-13
  2.094395   -0.75000000          -0.75000000       +8.8e-13
  loop at theta = pi/3: 2 pi A_phi = -1.57079633 = -Omega/2 = -pi/2
```

When the field is carried once around the cone `θ = π/3`, `A_φ` is constant along the loop, so `γ = ∮A_φ dφ = 2πA_φ = −π/2`. The cone encloses the solid angle `Ω = 2π(1 − cos θ) = π`, so this is `γ = −Ω/2`, the central result of [§5.3](05-geometric-phases.md#53-berrys-phase).

#### Exercises

**Exercise 5.1.** Show that `⟨n|ṅ⟩` is purely imaginary for a normalized `|n(t)⟩`, and explain why this makes the populations `|c_n|²` constant in the adiabatic approximation.

<details><summary>Answer</summary>

Differentiating `⟨n|n⟩ = 1` gives `⟨ṅ|n⟩ + ⟨n|ṅ⟩ = 2 Re⟨n|ṅ⟩ = 0`. In the adiabatic approximation `ċ_n = −i c_n Im⟨n|ṅ⟩`, so `d|c_n|²/dt = 2 Re(c_n* ċ_n) = 0`.

</details>

**Exercise 5.2.** A field of fixed strength `ω₀` turns about `z` at the rate `ω` on the cone of polar angle `θ`, so `H = (ω₀/2) n̂(t)·σ` with `n̂ = (sin θ cos ωt, sin θ sin ωt, cos θ)`. Show that `|⟨−|ṅ₊⟩| = (ω/2) sin θ` and evaluate it at `θ = 1`, `ω = 1`. What is the ratio of this coupling to the gap, and what does the ratio say about the adiabatic condition?

<details><summary>Answer</summary>

Use `⟨−|ṅ₊⟩ = ⟨−|Ḣ|+⟩/(E₊ − E₋)` with `E₊ − E₋ = ω₀` and `Ḣ = (ω₀/2) ṅ·σ`. The velocity `ṅ` has magnitude `ω sin θ` and is perpendicular to `n̂`, and a component of `σ` perpendicular to the field is a `σ_x` in the field's own frame, with matrix element of magnitude 1 between `|+⟩` and `|−⟩`. So `|⟨−|Ḣ|+⟩| = (ω₀/2) ω sin θ` and `|⟨−|ṅ₊⟩| = (ω/2) sin θ`, which is `0.42073549` at `θ = 1`, `ω = 1`, as in Example 5.2. Its ratio to the gap, `(ω/2ω₀) sin θ`, must be small ([§5.1.2](05-geometric-phases.md#512-the-adiabatic-condition)): the field must turn slowly compared with the Larmor frequency.

</details>

**Exercise 5.3.** Multiply the aligned spin-½ state by `e^{−iφ}`, giving `(e^{−iφ} cos θ/2, sin θ/2)`. Compute its connection `A′_φ`, compare with Example 5.3, and evaluate it at `θ = π/3`. Which of the two gauges is smooth at the north pole, and which at the south pole?

<details><summary>Answer</summary>

`∂_φ` brings down `−i` on the upper component only, so `A′_φ = cos²(θ/2) = A_φ + 1`, which is `0.75` at `θ = π/3` (the program confirms `0.75000000`) against `−0.25` before. The original gauge is smooth at the north pole, where it is `(1, 0)` for every `φ`, but at the south pole it is `(0, e^{iφ})`, a different vector for each `φ` at the same point: singular. The new gauge is smooth at the south pole and singular at the north pole. No gauge is smooth on the whole sphere, a fact [§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge) connects to the monopole.

</details>

### 5.1.2 The Adiabatic Condition

The adiabatic approximation dropped a term. This section estimates it, turns the estimate into a condition, tests the condition against an exact solution, and then looks at the two extremes of a change, the sudden and the slow.

#### Integrating by Parts

Start in level `n`, so `c_n ≈ 1` and all other amplitudes are small. To first order, the amplitude leaked into level `m` is

    c_m(t) ≈ −∫₀ᵗ [⟨m|Ḣ|n⟩/(E_n − E_m)] e^{i(θ_n − θ_m)} dt′.

The bracket changes slowly; the exponential oscillates at the Bohr frequency. Integrate by parts, writing `e^{i(θ_n − θ_m)} = [iħ/(E_n − E_m)] d/dt e^{i(θ_n − θ_m)}`:

    c_m(t) ≈ −[ iħ⟨m|Ḣ|n⟩/(E_n − E_m)² · e^{i(θ_n − θ_m)} ]₀ᵗ + (a remainder with one more time derivative of the slow factor).

The leading contribution is a boundary term from each end, of magnitude `ħ|⟨m|Ḣ|n⟩|/(E_n − E_m)²`; the remainder is smaller by another power of the slowness. Hence the **adiabatic condition**

    ħ |⟨m|Ḣ|n⟩| ≪ (E_n − E_m)²   for all m ≠ n.

In words: the rate at which the eigenstate turns towards `|m⟩`, `|⟨m|Ḣ|n⟩|/(E_n − E_m)`, must be small compared with the Bohr frequency of the gap. The gap enters squared, once because eigenvectors turn faster when the gap is small and once because the oscillation that averages the transfer away is slower. The dimensionless ratio

    η = ħ|⟨m|Ḣ|n⟩|/(E_n − E_m)²

is the **adiabatic parameter**, and the boundary terms bound the leaked amplitude by about `2η`.

**Example 5.4** (Leakage from the turning field). In Example 5.1 the field turns at the rate `W = π/(2T)`. As in Exercise 5.2, `|⟨−|Ḣ|+⟩| = ω₀W/2` and the gap is `ω₀`, so `η = W/(2ω₀)` and the leakage should be about `(2η)² = (W/ω₀)²` at most. The problem is also exactly solvable: in a frame turning with the field about `y`, `ψ = e^{−iWtσ_y/2}ψ′`, the field is fixed along `z` and the transformation adds `−(W/2)σ_y`:

    H′ = (ω₀/2)σ_z − (W/2)σ_y,

a static Hamiltonian. It is the Rabi problem of the quantum mechanics book, §7.4.1: a spin starting along `z` in a static field tilted by the angle `arctan(W/ω₀)` leaves `|↑⟩` with probability

    1 − P = [W²/(ω₀² + W²)] sin²(ΩT/2),   Ω = √(ω₀² + W²).

The program compares this closed form with the integration:

```text
--- Example 5.4: Leakage from the turning field
omega0 = 1, turn by pi/2 at rate W = pi/(2T); eta = W/(2 omega0) at every instant
     T    1-P numerical   Rabi closed form   envelope W^2/(omega0^2+W^2)   (2 eta)^2
      5   2.2265e-02      2.2265e-02         8.9830e-02                9.8696e-02
     20   1.9891e-03      1.9891e-03         6.1307e-03                6.1685e-03
     50   1.4226e-05      1.4226e-05         9.8599e-04                9.8696e-04
    200   1.5650e-05      1.5650e-05         6.1681e-05                6.1685e-05
```

The integration reproduces the closed form, and the envelope `W²/(ω₀² + W²)` approaches `(2η)²` as the turn slows: the estimate has the correct size, not just a bound. The factor `sin²(ΩT/2)` is the interference of the two boundary terms, of equal magnitude `η` and relative phase `ΩT`. They add at `T = 20` and nearly cancel at `T = 50`, which therefore leaks less than the slower turn at `T = 200`. The leakage comes from the abrupt start and stop, like the slosh of the waiter's glass; a turn whose rate rises and falls smoothly leaks far less.

#### Sudden Versus Adiabatic

The opposite extreme is a **sudden** change, much faster than every Bohr period. The state has no time to evolve, and the **sudden approximation** of [§4.4.1](04-golden-rule.md#441-the-sudden-limit) keeps the wave function unchanged; its probabilities in the new eigenstates are squared overlaps.

**Example 5.5** (Doubling a box suddenly or slowly). A particle sits in the ground state of an infinite well of width `L`, `ψ₁ = √(2/L) sin(πx/L)` with `E₁ = π²ħ²/(2mL²)`. The right wall is moved to `2L`. The new eigenstates are `√(1/L) sin(nπx/(2L))` with energies `E′_n = n²E₁/4`.

If the wall moves suddenly, the probability of the new ground state is

    P₁ = |∫₀^L √(2/L) sin(πx/L) √(1/L) sin(πx/2L) dx|².

With `u = πx/L` the integral is `(√2/π)∫₀^π sin u sin(u/2) du`, and `sin u sin(u/2) = ½[cos(u/2) − cos(3u/2)]` integrates to `½(2 + 2/3) = 4/3`. So the overlap is `4√2/(3π)` and `P₁ = 32/(9π²)`. If the wall moves slowly, the adiabatic theorem keeps the particle in the ground state, now the ground state of the wide box: `P₁ = 1`, and the energy falls to `E₁/4`. The program evaluates the sudden overlaps by the trapezoid rule and sums the full distribution in closed form (Exercise 5.5):

```text
--- Example 5.5: Doubling a box suddenly or slowly
ground state of a box of width L, wall moved to 2L; energies in units of E1 = pi^2/(2L^2)
  sudden:    P(new n=1) = 0.36025  (32/(9 pi^2) = 0.36025),  P(new n=2) = 0.50000
             sum of P_n = 1.0000000, mean energy = 0.9999999 E1 (unchanged)
  adiabatic: P(new n=1) = 1, energy E1/4 = 0.25 E1; work done on the wall = 0.75 E1
```

After the sudden move the particle is in the new ground state only 36% of the time, and half the time in the new `n = 2` state, which coincides with the old ground state on `[0, L]`. Its mean energy is still `E₁` (the last digit reflects the truncated series): the wave function did not change, and neither did `⟨H⟩`. After the slow move the energy is `E₁/4`; the missing `0.75 E₁` is the work done on the receding wall by the particle's pressure `F = −dE/dL`.

The comparison with a gas is close: a free expansion into vacuum does no work, while a slow expansion against a piston cools the gas. The two uses of "adiabatic" agree because in a slow expansion the occupation of each level, and so the entropy, is preserved while the levels move. Classically the action `∮p dx = 2pL` survives a slow change, making `E ∝ 1/L²`; quantum mechanically the action is `nh`, and the quantum number `n` is the adiabatic invariant.

#### When the Gap Closes

With `(E_n − E_m)²` in the denominator, the condition gets harder as two levels approach, and if they touch no finite slowness satisfies it. At an exact crossing the levels exchange their order without mixing, and "staying in the instantaneous eigenstate" is not even defined. This is the generic way adiabatic processes fail ([§5.2](05-geometric-phases.md#52-landauzener-transitions)).

**Example 5.6** (A gap that closes defeats slowness). The levels of `H = (αt/2)σ_z + Vσ_x` ([§5.2](05-geometric-phases.md#52-landauzener-transitions)) come within `2V` at `t = 0`. For the slow sweep `α = 0.01`, `aqm.landau_zener_numerical` integrates from `t = −800` to `800`, starting in the lower instantaneous eigenstate, and returns the probability of ending in the *upper* one, of failing to follow:

```text
--- Example 5.6: A gap that closes defeats slowness
alpha = 0.01 (slow), t in [-800, 800], 800000 steps; P = probability of jumping the gap
     V      2V (min gap)  eta at crossing   P numerical   exp(-2 pi V^2/alpha)
   0.00      0.00              inf        1.000000      1.000000
   0.02      0.04           3.1250        0.777768      0.777768
   0.05      0.10           0.5000        0.207878      0.207880
   0.10      0.20           0.1250        0.001867      0.001867
```

The sweep is equally slow in every row. With no coupling the levels cross and the system fails to follow with certainty; with `V = 0.02` it still fails 78% of the time. Only when the adiabatic parameter at the crossing, `η = α/(8V²)` (Example 5.8), is well below 1 does it follow. "Slow" means `α` small against the square of the minimum gap. The last column is Zener's formula of [§5.2](05-geometric-phases.md#52-landauzener-transitions), which the integration matches to `2 × 10⁻⁶`.

#### Exercises

**Exercise 5.4.** For the turning field of Example 5.4 (`ω₀ = 1`), how long must the turn take for the envelope `(2η)²` to fall below `10⁻⁴`? Explain why the leakage at `T = 50` is so much smaller than its envelope.

<details><summary>Answer</summary>

`(π/(2T))² < 10⁻⁴` requires `T > 50π = 157.08`. At `T = 50`, `Ω = √(1 + (π/100)²)` and `ΩT/2 = 25.0123 = 8π − 0.1204`, close to a multiple of `π`, so `sin²(ΩT/2) = 0.0144`: the two boundary terms nearly cancel. Relying on such a cancellation is fragile, since a small change of `T` or `ω₀` destroys it.

</details>

**Exercise 5.5.** For the suddenly doubled box of Example 5.5, show that the overlap with the new state `n = 2` is `1/√2`, that all other even `n` give zero, and that the odd `n` give `P_n = 32/(π²(n² − 4)²)`. Evaluate `P₃`.

<details><summary>Answer</summary>

The new `n = 2` state, `√(1/L) sin(πx/L)`, is on `[0, L]` the old ground state divided by `√2`, so `P₂ = ½`. In general the overlap is `(√2/π)∫₀^π sin u sin(nu/2) du` with `sin u sin(nu/2) = ½[cos((n/2 − 1)u) − cos((n/2 + 1)u)]`. For even `n ≥ 4` both cosines integrate to zero. For odd `n`, `sin((n/2 ∓ 1)π) = −sin(nπ/2)` and the integral has magnitude `4/|n² − 4|` (`4/3` for `n = 1`), so `P_n = 32/(π²(n² − 4)²)`. Then `P₃ = 32/(25π²) = 0.129691`; the program confirms it by quadrature, and `P₄ = 0`.

</details>

**Exercise 5.6.** How slowly must the wall of Example 5.5 move for the expansion to be adiabatic? Use `|⟨2|∂_L 1⟩| = 4/(3L)` for the box of width `L` and the gap `E₂ − E₁ = 3π²ħ²/(2mL²)`. Compare the bound on the wall speed `u` with the speed `πħ/(mL)` associated with the particle's ground-state momentum.

<details><summary>Answer</summary>

With the wall at speed `u`, `⟨2|ṅ₁⟩ = u⟨2|∂_L 1⟩`, and the leaked amplitude is about `ħ|⟨2|ṅ₁⟩|/(E₂ − E₁) = (4u/3L) · 2mL²/(3π²ħ) = 8muL/(9π²ħ)`. Adiabaticity requires `u ≪ 9π²ħ/(8mL)`, which is `11.103` for `ħ = m = L = 1` and `9π/8 = 3.534` times the ground-state speed `πħ/(mL)`. The wall must move slowly compared with the particle, which then bounces off it many times while it moves. The program checks `⟨2|∂_L 1⟩ = −4/(3L)` by quadrature.

</details>
