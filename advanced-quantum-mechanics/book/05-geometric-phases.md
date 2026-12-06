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

The integration reproduces the closed form, and the envelope `W²/(ω₀² + W²)` approaches `(2η)²` as the turn slows: the estimate has the correct size, not just a bound. The factor `sin²(ΩT/2)` is the interference of the two boundary terms, of equal magnitude `η` and relative phase `ΩT`. They nearly cancel at `T = 50` (`sin² = 0.014`, Exercise 5.4), which therefore leaks less than the slower turn at `T = 200`; at the other three durations `sin²(ΩT/2)` is about 0.25 to 0.32. The leakage comes from the abrupt start and stop, like the slosh of the waiter's glass; a turn whose rate rises and falls smoothly leaks far less.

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

## 5.2 Landau–Zener Transitions

A narrow avoided crossing is the generic place where the adiabatic theorem fails: a slow sweep carries the system around the bend, a fast one straight through. For the two-level model of a crossing the probability of jumping the gap is known exactly, and this sub chapter checks it by integrating the Schrödinger equation.

### 5.2.1 The Avoided Crossing as a Switch

The quantum mechanics book, §7.4.2, drew the avoided crossing as a static picture. Here the parameter is swept in time.

#### Diabatic and Adiabatic States

The model is

    H(t) = (αt/2)σ_z + Vσ_x,

with a **sweep rate** `α` (energy per unit time) and a constant **coupling** `V`. Without the coupling, `|↑⟩` and `|↓⟩` are eigenstates with energies `±αt/2`, two lines crossing at `t = 0`. These **diabatic** states keep their physical character (spin up, an electron on the left atom) through the crossing. With the coupling, the instantaneous eigenvalues are

    E_± = ±½√(α²t² + 4V²),

two branches of a hyperbola separated by at least `2V`. Their eigenvectors are the **adiabatic** states. Far before the crossing the lower adiabatic state is `|↑⟩` (whose energy `αt/2` is the lower one for `t < 0`); far after, it is `|↓⟩`. The lower adiabatic state changes its character while its energy stays smooth.

So the crossing is a switch. A slow sweep converts `|↑⟩` into `|↓⟩` along the lower adiabatic state; this **rapid adiabatic passage** inverts spins and atomic populations robustly, whatever the exact sweep rate. A fast sweep leaves the system in `|↑⟩`, which after the crossing is the *upper* adiabatic state: it has jumped the gap. Picture two straight roads crossing at grade, the diabatic states, replaced by two curved ramps that never touch, the adiabatic ones. A car taking the curve at a sensible speed follows it onto the other road; one going much too fast goes straight on.

**Example 5.7** (Diabatic and adiabatic states). The program diagonalizes `H(t)` for `α = 1`, `V = 0.5` at several times and prints the energies, the gap and the weight of the lower adiabatic state on `|↑⟩`, which should be `(1 − αt/√(α²t² + 4V²))/2`:

```text
--- Example 5.7: Diabatic and adiabatic states
H = (alpha t/2) sigma_z + V sigma_x, alpha = 1, V = 0.5
     t     E-          E+        gap      weight of lower state on |up>
   -4.0  -2.061553  +2.061553  4.123106   0.985071
   -1.0  -0.707107  +0.707107  1.414214   0.853553
   +0.0  -0.500000  +0.500000  1.000000   0.500000
   +1.0  -0.707107  +0.707107  1.414214   0.146447
   +4.0  -2.061553  +2.061553  4.123106   0.014929
```

The gap is smallest at the crossing, `2V = 1`. At `t = −4` the lower state is 98.5% `|↑⟩`, at `t = +4` 98.5% `|↓⟩`; the change of character happens in a window of a few `V/α` (Exercise 5.7), and only there must the sweep be slow.

#### The Adiabatic Parameter at the Crossing

Apply the adiabatic condition of [§5.1.2](05-geometric-phases.md#512-the-adiabatic-condition) at the narrowest point. At `t = 0`, `H = Vσ_x`, with eigenstates `|±⟩ = (|↑⟩ ± |↓⟩)/√2` and the gap `E₊ − E₋ = 2V`. The rate of change is `Ḣ = (α/2)σ_z`, and `σ_z` exchanges `|+⟩` and `|−⟩`, so `|⟨−|Ḣ|+⟩| = α/2`. The adiabatic parameter at the crossing is

    η = ħ(α/2)/(2V)² = ħα/(8V²).

The sweep is slow when `η ≪ 1`, that is `V² ≫ ħα/8`. The rule compares `α` with `V²/ħ`, not with `V`, because the dangerous region itself lasts only about `2V/α` (Exercise 5.8).

**Example 5.8** (The adiabatic parameter at the crossing). The program computes `η` from the eigenvectors of `H(0)` for `V = 0.5`, `α = 1`, and the probability of jumping the gap in the form `e^{−π/(4η)}` that [§5.2.2](05-geometric-phases.md#522-the-landauzener-formula) derives:

```text
--- Example 5.8: The adiabatic parameter at the crossing
V = 0.5, alpha = 1, t = 0: gap = 1.000000, |<-|dH/dt|+>| = 0.500000
  eta = |<-|dH/dt|+>|/gap^2 = 0.500000   (alpha/(8V^2) = 0.500000)
  P = exp(-pi/(4 eta)) = 0.207880   (exp(-2 pi V^2/alpha) = 0.207880)
  eta = 0.1: P = exp(-pi/0.4) = 3.8820e-04
```

At `η = 0.5` the system jumps 21% of the time; at `η = 0.1`, `3.88 × 10⁻⁴`. A factor of 5 in `η` buys a factor of more than 500 in the failure, a steepness the next section explains.

#### Exercises

**Exercise 5.7.** Derive the weight `(1 − αt/√(α²t² + 4V²))/2` of the lower adiabatic state on `|↑⟩`. At what times is it 90% and 10%? How long is this window for `V = 0.5`, `α = 1`?

<details><summary>Answer</summary>

Write `H = ½E n̂·σ` with `E = √(α²t² + 4V²)` and `n̂ = (2V, 0, αt)/E`, of polar angle `ϑ` with `cos ϑ = αt/E`. The lower eigenstate is anti-aligned, `(sin ϑ/2, −cos ϑ/2)`, with weight `sin²(ϑ/2) = (1 − αt/E)/2` on `|↑⟩`. It is 0.9 where `αt/E = −0.8`, that is `αt = −8V/3`, and 0.1 at `αt = +8V/3`. The window lasts `16V/(3α) = 2.6667` for `V = 0.5`, `α = 1`; the program checks the weight `0.9` at `αt = −8V/3`.

</details>

**Exercise 5.8.** Let `Δ = 2V` be the minimum gap and `τ_c = Δ/α` the time the diabatic energies take to change by `Δ`, a measure of how long the system spends in the crossing region. Show that the Landau–Zener exponent is `2πV²/(ħα) = (π/2)Δτ_c/ħ`, and interpret this as a comparison of two times.

<details><summary>Answer</summary>

`(π/2)Δ²/(ħα) = (π/2)(4V²)/(ħα) = 2πV²/(ħα)`; for `V = 0.5`, `α = 1` the program confirms `0.207880`. `Δτ_c/ħ` is the time spent in the crossing region in units of `ħ/Δ`, the natural period the gap allows. A system that spends many of its own periods in the dangerous region adjusts and follows; one that spends a fraction of a period there cannot.

</details>

### 5.2.2 The Landau–Zener Formula

The model can be solved exactly, and the two limits of the solution show why neither adiabatic nor ordinary perturbation theory could have found it.

#### Zener's Result and the Fast Limit

Zener (1932) solved the model from `t = −∞` to `+∞` with parabolic-cylinder functions; Landau, Stückelberg and Majorana found the result independently the same year. The probability of staying in the initial diabatic state, that is of jumping the gap, is

    P = exp(−2πV²/(ħ|α|)).

In terms of the adiabatic parameter at the crossing, `2πV²/(ħα) = 2π/(8η) = π/(4η)`, so

    P = e^{−π/(4η)}.

Every derivative of `e^{−π/(4η)}` vanishes as `η → 0`, so its Taylor series about `η = 0` is identically zero (Exercise 5.10). Adiabatic theory, improved order by order in the slowness, predicts zero failure at every order; the true failure is **exponentially small**, beyond any power series. Tunneling through a thick barrier, `e^{−2∫κ dx}`, behaves the same way, and Landau–Zener can be viewed as tunneling in time; the WKB treatment of barriers in [§7.4.1](07-wkb.md#741-transmission-through-a-barrier) is built for such exponents.

A fast sweep is accessible to the first-order perturbation theory of [§4.2.1](04-golden-rule.md#421-first-order-amplitudes), with `Vσ_x` as the perturbation. The amplitude to leave `|↑⟩` is

    c_↓ = −(i/ħ) ∫ V e^{iαt²/(2ħ)} dt,

since the diabatic phase difference is `(1/ħ)∫αt dt = αt²/(2ħ)`. The Fresnel integral `∫e^{iαt²/(2ħ)} dt = √(2πħ/α) e^{iπ/4}` gives

    1 − P ≈ |c_↓|² = (V/ħ)² (2πħ/α) = 2πV²/(ħα).

This is the first term of the exact `1 − e^{−x}` in `x = 2πV²/(ħα)`: good for `x ≪ 1`, absurd for `x > 1`, where it exceeds 1. Zener's formula interpolates between the two failed expansions.

**Example 5.9** (The fast limit and first-order perturbation theory). The program checks the Fresnel integral with `scipy.special.fresnel`, tabulates the exact transition probability against the first-order one, and integrates one fast sweep:

```text
--- Example 5.9: The fast limit and first-order perturbation theory
|int exp(i alpha t^2/2) dt|^2 = (2 pi/alpha) x 1.00000  (Fresnel integrals)
  x = 2 pi V^2/alpha   1 - P = 1 - e^-x   first order = x   ratio
       0.01             0.009950           0.01      1.0050
       0.10             0.095163           0.10      1.0508
       0.50             0.393469           0.50      1.2707
       1.00             0.632121           1.00      1.5820
       2.00             0.864665           2.00      2.3130
       5.00             0.993262           5.00      5.0339
  integrated, V = 0.04, alpha = 1: 1 - P = 0.010003; x = 0.010053; 1 - e^-x = 0.010003
```

First order is 0.5% too high at `x = 0.01`, 58% at `x = 1`, and at `x = 5` it predicts a probability of 5. Perturbation theory fails exactly where the transition becomes likely. The integrated sweep at `V = 0.04` agrees with `1 − e^{−x}` to all printed digits.

#### Integrating Through the Crossing

For `H = b·σ` with constant `b` the propagator is a spinor rotation, `exp(−i dt b·σ) = cos(|b|dt) − i sin(|b|dt) b̂·σ` (the quantum mechanics book, §8.4.2). `aqm.two_level_step_propagators` builds a stack of them:

```python
c = np.cos(mag * dt)[:, None, None]
s = (np.sin(mag * dt) / safe)[:, None, None]
bs = np.einsum("ni,ijk->njk", b, np.array(PAULI))
return c * SIGMA_0[None] - 1j * s * bs
```

With `b` at each step's midpoint the method is second-order accurate (the lowest-order Magnus integrator), and every step is exactly unitary. `aqm.landau_zener_numerical` lays the steps on `[−T, T]`, multiplies them, and projects:

```python
dt = 2 * t_max / n_steps
tm = -t_max + dt * (np.arange(n_steps) + 0.5)
field = np.column_stack([np.full(n_steps, coupling), np.zeros(n_steps),
                         0.5 * sweep_rate * tm])
u = _ordered_product(two_level_step_propagators(field, dt))
```

The field vector is `(V, 0, αt/2)`. The function starts in the lower adiabatic state at `−T` and returns the population of the upper adiabatic state at `+T`, which continues the initial diabatic state.

**Example 5.10** (Integrating through the crossing). With `α = 1`, `T = 80` and 160000 steps of `dt = 0.001`, for three couplings:

```text
--- Example 5.10: Integrating through the crossing
alpha = 1, t in [-80, 80], 160000 exact midpoint steps; P = upper adiabatic population
     V    P numerical    exp(-2 pi V^2/alpha)   difference
   0.1    0.93910144     0.93910137         +7.4e-08
   0.3    0.56808322     0.56808361         -3.9e-07
   0.5    0.20787805     0.20787958         -1.5e-06
  halving dt changes P by   +2.9e-11  -1.6e-10  -6.1e-10
  T = 160: P - formula      +2.1e-08  +3.4e-08  -2.0e-07
```

The integration agrees with Zener's formula to about `10⁻⁶`. Halving the step changes `P` by less than `10⁻⁹`, while doubling the interval shrinks the differences by factors of 3 to 11: they come from the finite interval, since Zener's formula describes a sweep from `−∞` to `+∞`.

#### Reading Out the Result

Why project on adiabatic states rather than measure `|↑⟩` at the end? At time `T` the upper adiabatic state still has an amplitude of about `V/(αT)` on `|↓⟩` (Exercise 5.7). The final state superposes the two adiabatic states, with weights `P` and `1 − P` and a relative phase growing like `αT²/2`, so its `|↑⟩` population carries an interference term of size about `2√(P(1 − P)) V/(αT)`, oscillating with `T` and decaying only as `1/T`. The adiabatic populations have no such term.

**Example 5.11** (Reading out in the diabatic basis). For `V = 0.3`, `α = 1`, the program integrates over `[−T, T]` for three values of `T` and reads out both ways:

```text
--- Example 5.11: Reading out in the diabatic basis
V = 0.3, alpha = 1, dt = 0.001, start in the lower adiabatic state at -T
     T    P adiabatic    P diabatic = |<up|psi(T)>|^2   diabatic - exp(-2 pi V^2)   2 sqrt(P(1-P)) V/(alpha T)
    20    0.568106       0.582201                    +1.41e-02                   1.49e-02
    40    0.568080       0.561215                    -6.87e-03                   7.43e-03
    80    0.568083       0.564583                    -3.50e-03                   3.72e-03
```

The adiabatic read-out is within `3 × 10⁻⁵` of `e^{−2π · 0.09} = 0.568084` already at `T = 20`. The diabatic one is off by `10⁻²`, with an error whose sign varies with `T` and whose size halves each time `T` doubles, just inside the estimate of the last column. Choosing the right basis costs nothing and gains more than two orders of magnitude.

#### Exercises

**Exercise 5.9.** For `V = 0.2` and `α = 0.5` (`ħ = 1`), find the Landau–Zener probability. At what sweep rate does a system with this coupling end in either adiabatic state with probability ½? Check both with `aqm.landau_zener_numerical`.

<details><summary>Answer</summary>

`P = exp(−2π · 0.04/0.5) = e^{−0.503} = 0.6049`. `P = ½` when `2πV²/(ħα) = ln 2`, so `α = 2πV²/ln 2 = 0.3626`. Integrating over `[−160, 160]` with 320000 steps, the program finds `0.604922` and `0.500000`.

</details>

**Exercise 5.10.** Show that every derivative of `f(η) = e^{−π/(4η)}` tends to zero as `η → 0⁺`, so that the Taylor series of `P` about `η = 0` vanishes identically. Compare `P` with `η⁵` at `η = 0.1`, `0.05` and `0.02`.

<details><summary>Answer</summary>

By induction the `k`-th derivative is `p_k(1/η) e^{−π/(4η)}` with a polynomial `p_k`, since differentiating `p(1/η)e^{−π/(4η)}` gives `[−p′(1/η)/η² + p(1/η)π/(4η²)]e^{−π/(4η)}`. With `s = 1/η → ∞`, a polynomial in `s` times `e^{−πs/4}` tends to zero, so every derivative vanishes at `0⁺`. Numerically `P/η⁵` is `38.8` at `η = 0.1`, `0.482` at `η = 0.05` (`P = e^{−5π} = 1.507 × 10⁻⁷`) and `2.8 × 10⁻⁹` at `η = 0.02` (`P = 8.8 × 10⁻¹⁸`).

</details>

**Exercise 5.11.** The sweep of Example 5.10 with `V = 0.3` is repeated ten times more slowly and ten times faster. Predict `P` in both cases, and say which approximation (adiabatic or first-order perturbation theory) describes each.

<details><summary>Answer</summary>

At `α = 0.1`, `P = e^{−5.655} = 3.50 × 10⁻³` and `η = 0.139`: nearly adiabatic. At `α = 10`, `P = e^{−0.05655} = 0.9450` (the program's integration agrees), so `1 − P = 0.0550`, within 3% of the first-order `x = 0.0565`: nearly sudden. The original sweep (`P = 0.568`) is in neither regime.

</details>

## 5.3 Berry's Phase

Around a closed loop the phase `γ_n` of [§5.1.1](05-geometric-phases.md#511-instantaneous-eigenstates-and-their-phases) becomes an observable fixed by the loop's geometry. This sub chapter shows why no choice of phases removes it, computes it in a way immune to that choice, and meets its classical twin, parallel transport.

### 5.3.1 Connection, Curvature and Gauge

The language is borrowed from electromagnetism, exactly: the Berry connection behaves like a vector potential, the curvature like a magnetic field, the phase like a flux.

#### Closed Loops and Gauge Freedom

Carry the parameters around a closed loop `C`, `R(T) = R(0)`, slowly enough for the adiabatic theorem. Choose the instantaneous eigenstates **single-valued** along the loop, so that `|n(R(T))⟩` is the same vector as `|n(R(0))⟩`. Then the final state is the initial one times two phases (Berry 1984):

    ψ(T) = e^{iθ_n(T)} e^{iγ_n(C)} ψ(0),   γ_n(C) = ∮_C A_n·dR,   A_n(R) = i⟨n(R)|∇_R n(R)⟩.

The real vector field `A_n` is the **Berry connection**. It depends on the gauge. Replace `|n(R)⟩` by `e^{iχ(R)}|n(R)⟩` with any smooth real `χ`. Then `∇_R` produces an extra `i∇χ`, and

    A_n → A_n − ∇χ,   γ_n → γ_n − ∮_C ∇χ·dR = γ_n − [χ(R(T)) − χ(R(0))].

On an open path the bracket is arbitrary. On a closed loop the new states must also be single-valued, so `χ` can change only by `2πk`: `γ_n` is defined modulo `2π`, and `e^{iγ_n}` is gauge invariant, an observable, just as the loop integral of a vector potential is.

**Example 5.12** (Two gauges, one phase). For spin ½ on the cone `θ = π/3`, the program integrates `A_φ` around the loop in the gauge of Example 5.3 and in the gauge of Exercise 5.3, which differs by `χ = −φ`, using 2000 points and finite differences:

```text
--- Example 5.12: Two gauges, one phase
spin 1/2 around the cone theta = pi/3, closed loop integral of A_phi:
  north gauge (cos, e^(i phi) sin):    -1.57079633   (-pi(1 - cos theta) = -1.57079633)
  south gauge (e^(-i phi) cos, sin):   +4.71238898   (+pi(1 + cos theta) = +4.71238898)
  difference 6.28318531 = 2 pi; e^(i gamma) equal: True
```

The answers `−π/2` and `3π/2` differ by exactly `2π` (Exercise 5.12); `e^{iγ}` is the same.

#### Curvature and the Monopole

By Stokes' theorem the loop integral equals a surface integral over any surface `S` bounded by `C`:

    γ_n(C) = ∫_S F_n·dS,   F_n = ∇_R × A_n.

The **Berry curvature** `F_n` is gauge invariant, since the curl of a gradient vanishes. For spin ½ in the field `R` (with `H ∝ R·σ`) and the gauge of Example 5.3, the only component is `F_θφ = ∂_θA_φ = −½ sin θ`, and `sin θ dθ dφ` is the element of solid angle. So the Berry flux through any patch of directions is `−½` times its solid angle; as a vector field in `R`-space,

    F = −R̂/(2|R|²)   for the aligned state,

the field of a magnetic **monopole** of strength `½` sitting at `R = 0`, the one point where the two levels are degenerate. For the cone, `γ = −Ω/2`. A spin-`j` state with projection `m` along the field sees `m` times the flux, `γ = −mΩ` (Exercise 5.14).

The flux through a closed surface around the degeneracy is `−½ × 4π = −2π`. A smooth single-valued connection on the whole surface would make it zero by Stokes' theorem, which is why every gauge of Exercise 5.3 has a singular point, the monopole's "Dirac string". Degeneracies are the sources of Berry curvature, as charges are of the electric field.

**Example 5.13** (Berry flux through a cap and through the sphere). The program covers the sphere of field directions with a `90 × 180` grid in `(θ, φ)` and computes the Berry phase of every small four-state loop (plaquette) with the gauge-invariant product of [§5.3.2](05-geometric-phases.md#532-the-discrete-berry-phase):

```text
--- Example 5.13: Berry flux through a cap and through the sphere
spin 1/2 aligned state, 90 x 180 plaquettes, each a 4-state Bargmann loop:
  flux through the cap theta < pi/3:  -1.57067669   (-Omega/2 = -pi/2 = -1.57079633)
  flux through the whole sphere:      -6.28318531   (-2 pi = -6.28318531)
  largest single plaquette phase:     6.09e-04
  Bargmann phase of the boundary loop: -1.57067669   (N = 180 points on theta = pi/3)
```

The sphere carries `−2π` to ten digits, though no plaquette phase exceeds `10⁻³`: the monopole's flux is real. The cap carries `−π/2` up to `1.2 × 10⁻⁴`, and its sum equals the boundary loop's phase exactly, because interior links cancel in pairs: Stokes' theorem holds exactly on the lattice. The small difference from `−π/2` is the boundary polygon's shortfall from the circle ([§5.3.2](05-geometric-phases.md#532-the-discrete-berry-phase)).

#### Parallel Transport and Foucault's Pendulum

The classical twin of the Berry phase is **parallel transport**: carry a tangent arrow over a sphere, never rotating it about the local vertical, and around a closed loop it returns rotated by the enclosed solid angle (the Gauss–Bonnet theorem). From the pole down a meridian, a quarter of the way along the equator and back up encloses an octant, and the arrow turns by 90°. A Foucault pendulum does this experiment: the Earth carries its untwisted swing plane around a circle of colatitude `θ = 90° − λ` once per sidereal day, slowly compared with the swing.

**Example 5.14** (Parallel transport and the Foucault pendulum). The program carries a tangent vector around circles of colatitude `θ` by the minimal rotation from each point to the next (exact parallel transport along each geodesic segment), and compares the rotation with `Ω = 2π(1 − cos θ)`:

```text
--- Example 5.14: Parallel transport and the Foucault pendulum
tangent vector carried around a circle of colatitude theta by minimal rotations:
   latitude    N      rotation (deg)   Omega = 2 pi (1 - cos theta) (deg)   360 - rotation
    48.85   1000      88.923416          88.923803                   271.076584
    48.85   4000      88.923778          88.923803                   271.076222
    30.00   2000     179.999889         180.000000                   180.000111
  Foucault, Paris: plane turns 360 sin(lat) = 271.08 deg per sidereal day = 11.33 deg/hour
```

The arrow turns counterclockwise (seen from above) by `Ω`, converging as `1/N²` to `88.92°` at the latitude of Paris. That is the same orientation as a clockwise turn by `360° − Ω = 360° sin λ`: in Paris the pendulum's plane turns clockwise by `271°` per sidereal day, `11.3°` per hour. A spinor carried around the cone returns with phase `−Ω/2`, the same geometry with a factor `−½`. Berry's phase is parallel transport in the space of quantum states.

#### Exercises

**Exercise 5.12.** Show that a gauge transformation by a single-valued `e^{iχ(R)}` changes `γ_n(C)` by `2πk` with an integer `k`, the number of times `χ` winds around the loop. What is `k` for the transformation of Example 5.12?

<details><summary>Answer</summary>

`γ_n` changes by `−∮∇χ·dR = −Δχ`, and single-valuedness of `e^{iχ}` requires `Δχ = 2πk`. In Example 5.12, `χ = −φ` changes by `−2π`, so `k = −1` and `γ` rises by `2π`, from `−π/2` to `3π/2`.

</details>

**Exercise 5.13.** How fast does a Foucault pendulum turn at the North Pole, and at the equator? At what latitude does it turn by exactly half a circle per sidereal day (23.9345 h)?

<details><summary>Answer</summary>

At the pole (`θ = 0`, `Ω = 0`) the plane turns by `360°` per sidereal day relative to the ground, `15.041°` per hour: the plane stays fixed while the Earth turns beneath it. At the equator (`θ = 90°`, `Ω = 2π`) it does not turn at all. Half a circle needs `360° sin λ = 180°`, so `λ = 30°`, the last row of the table of Example 5.14.

</details>

### 5.3.2 The Discrete Berry Phase

A computer holds not a smooth family of eigenstates but a list of vectors, each with whatever phase the eigensolver gave it. This section computes Berry phases from such lists.

#### The Bargmann Product

For states `ψ₁, …, ψ_N` around a loop, define

    γ_N = −arg ∏_{k=1}^{N} ⟨ψ_k|ψ_{k+1}⟩,   ψ_{N+1} ≡ ψ₁.

Each state appears exactly once as a ket and once as a bra, so multiplying `ψ_k` by any phase `e^{iχ_k}` multiplies the product by `e^{iχ_k}e^{−iχ_k} = 1`: the product, named after Bargmann, is exactly gauge invariant (Exercise 5.15). For closely spaced states, `⟨ψ_k|ψ_{k+1}⟩ ≈ 1 + ⟨ψ|∇ψ⟩·ΔR ≈ e^{−iA·ΔR}`, so `γ_N → ∮A·dR = γ` as the points fill in. The course implements it in three lines:

```python
s = np.asarray(states)
overlaps = np.einsum("ki,ki->k", s.conj(), np.roll(s, -1, axis=0))
return float(-np.angle(np.prod(overlaps / np.abs(overlaps))))
```

`np.roll` closes the loop. `aqm.berry_phase_cone` applies it to `aqm.spin_coherent_state(j, θ, φ)` at `N` equal azimuths; for spin ½ that state changes sign at `φ = 2π`, and it does not matter, since the loop closes onto `ψ₁` itself.

**Example 5.15** (The Bargmann product around a cone). For spin ½ around the cone `θ = π/3`, where `γ = −Ω/2 = −π/2`:

```text
--- Example 5.15: The Bargmann product around a cone
spin 1/2 around the cone theta = pi/3 (solid angle Omega = pi):
     N    gamma_N        gamma_N + pi/2   error ratio
     8   -1.50783609    +6.296e-02
    16   -1.55550959    +1.529e-02       4.119
    32   -1.56700224    +3.794e-03       4.029
    64   -1.56984952    +9.468e-04       4.007
   128   -1.57055973    +2.366e-04       4.002
```

Each doubling of `N` divides the error by 4: the convergence is `O(1/N²)`, like the trapezoid rule. Eight states already give the phase to 4%.

#### The Geodesic Polygon

The `O(1/N²)` has a geometric meaning. For three spin-½ states the product `⟨ψ₁|ψ₂⟩⟨ψ₂|ψ₃⟩⟨ψ₃|ψ₁⟩` has phase `Ω₁₂₃/2`, where `Ω₁₂₃` is the solid angle of the geodesic triangle through the three Bloch vectors, a result found by Pancharatnam for light polarization decades before Berry. Gluing triangles, `γ_N` is exactly `−½` the solid angle of the **geodesic polygon** through the `N` points, for every `N`. The polygon cuts the corners of the circle, and the slivers it loses have a total area of order `1/N²`.

**Example 5.16** (The geodesic polygon). The program computes the polygon's solid angle as a fan of triangles from the north pole, each by the Van Oosterom–Strackee formula `tan(Ω/2) = a·(b × c)/(1 + a·b + b·c + c·a)`, and compares, together with one triangle of arbitrary directions:

```text
--- Example 5.16: The geodesic polygon
gamma_N against -1/2 the solid angle of the geodesic polygon through the N field directions:
     N    gamma_N         -Omega_polygon/2    difference
     3   -1.0004195168   -1.0004195168     +0.0e+00
     8   -1.5078360862   -1.5078360862     +4.4e-16
   128   -1.5705597320   -1.5705597320     -1.6e-15
  three arbitrary directions: gamma_3 = +1.6321944817, -Omega_triangle/2 = +1.6321944817
```

The agreement is to round-off at every `N`: the discrete Berry phase is not an approximation to a geometric quantity but exactly one, for the polygon, the same polygon as in Example 5.14.

#### Spin j and What Can Be Seen

A spin-`j` coherent state `|j, m = j⟩` along the field carries `j` times the spin-½ phase, `γ = −jΩ`. Whether a phase is observable depends on its value modulo `2π`, and on having a reference to compare with.

**Example 5.17** (Spin j: which phases can be seen). `aqm.berry_phase_cone(θ, 400, j)` for several spins and cones:

```text
--- Example 5.17: Spin j: which phases can be seen
Bargmann phase of |j, m = j> carried around a cone, N = 400; -j Omega reduced to (-pi, pi]
   j     theta     gamma_N       -j Omega      -j Omega (mod 2 pi)
  0.5    pi/3   -1.570772     -1.570796      -1.570796
  1.0    pi/3   -3.141544     -3.141593      -3.141593
  0.5    pi/2   -3.141593     -3.141593      -3.141593
  1.0    pi/2   +0.000000     -6.283185      +0.000000
  1.5    pi/3   +1.570869     -4.712389      +1.570796
```

Spin 1 on the cone `θ = π/3` gets `−π`, a sign flip. On the equator (`Ω = 2π`, exact at any `N` since the polygon is the great circle itself) spin ½ also gets `−π`, but spin 1 gets `−2π ≡ 0`, which no interference experiment can detect. The spin-½ sign is the spinor sign of the quantum mechanics book, §8.4.3, met geometrically, and like it is seen only against an unrotated reference beam.

#### Exercises

**Exercise 5.14.** Show that the spin-`j` coherent state carried around the cone of polar angle `θ` acquires `γ = −jΩ`. (Hint: make the state single-valued by a phase, and write `∂_φ` in terms of `J_z`.)

<details><summary>Answer</summary>

The state `e^{−iφJ_z}e^{−iθJ_y}|j, j⟩` is not single-valued for half-integer `j`, since `e^{−2πiJ_z} = (−1)^{2j}`. Multiply it by `e^{ijφ}`. Its component `m` then carries `e^{i(j−m)φ}`, an integer power, so the state is single-valued and smooth at the north pole (where only `m = j` survives, with phase `e^{0}`). Acting on this state, `∂_φ` gives `i(j − J_z)`, so `A_φ = i⟨∂_φ⟩ = i · i⟨j − J_z⟩ = ⟨J_z⟩ − j`. The rotated state has `⟨J_z⟩ = j cos θ`, hence `A_φ = −j(1 − cos θ)` and `γ = 2πA_φ = −2πj(1 − cos θ) = −jΩ`. The same calculation for `|j, m⟩` along the field gives `⟨J_z⟩ = m cos θ` and, after multiplying by `e^{imφ}`, `γ = −mΩ`.

</details>

**Exercise 5.15.** Prove that the Bargmann product is unchanged when every `ψ_k` is multiplied by its own phase `e^{iχ_k}`, check it numerically on the 64-point spin-½ loop at `θ = π/3`, and explain why the Berry connection itself cannot be computed this way.

<details><summary>Answer</summary>

`⟨e^{iχ_k}ψ_k|e^{iχ_{k+1}}ψ_{k+1}⟩ = e^{i(χ_{k+1} − χ_k)}⟨ψ_k|ψ_{k+1}⟩`. Around the closed product the exponents telescope to `χ_{N+1} − χ₁ = 0`, since `ψ_{N+1} ≡ ψ₁`. With 64 random phases (seed 5) the program finds `−1.56984952` before and after, the same to `10⁻¹²`. A single factor `⟨ψ_k|ψ_{k+1}⟩` is the connection between *neighbouring* states, and its phase changes by `χ_{k+1} − χ_k` under the transformation: it is gauge dependent. Only closed loops, or plaquettes, give observables.

</details>

**Exercise 5.16.** From the table of Example 5.15, predict the error of `γ_N` at `N = 256`, and estimate the constant `c` in `error ≈ c/N²`.

<details><summary>Answer</summary>

About `2.366 × 10⁻⁴/4 = 5.92 × 10⁻⁵`; the program computes `5.914 × 10⁻⁵`, so `c ≈ 256² × 5.914 × 10⁻⁵ = 3.876`. One Richardson step, `γ_{2N} + (γ_{2N} − γ_N)/3`, removes this leading error, as for the trapezoid rule.

</details>

## 5.4 Cyclic Phases, Fluxes and Bands

The geometric phase needs no adiabaticity, only a closed path of states; it explains the Aharonov–Bohm effect; and over a closed surface, such as a crystal's Brillouin zone, its total is a topological integer.

### 5.4.1 Cyclic Evolution Without Adiabaticity

Berry's derivation assumed slow motion. Aharonov and Anandan (1987) observed that the geometric phase belongs to any **cyclic** evolution, one that returns the state to itself up to a phase, `ψ(T) = e^{iϕ}ψ(0)`, at any speed.

#### The Aharonov–Anandan Phase

Subtract from the total phase `ϕ` the dynamical phase computed from the actual expectation value of the energy:

    β = ϕ + (1/ħ) ∫₀ᵀ ⟨ψ|H|ψ⟩ dt.

The remainder `β` depends only on the closed curve the state traces in the space of rays. For spin ½ that is the Bloch sphere, and `β` is `−½` the solid angle traced by the state's own Bloch vector; in the adiabatic limit it becomes Berry's `γ`.

A spin in a rotating field is an exactly solvable example. Let the field `ω₀n̂(t)` turn about `z` at the rate `ω` on the cone of polar angle `θ`, `H = (ω₀/2)n̂(t)·σ` (`ħ = 1`). In the frame rotating with the field, `ψ = e^{−iωtσ_z/2}ψ′`, the Hamiltonian is static,

    H′ = (ω₀n̂(0) − ωẑ)·σ/2,

as in Example 5.4, now about `z`. Its upper eigenvector, of energy `E′ = |ω₀n̂ − ωẑ|/2`, only gains the phase `e^{−iE′t}`, so `ψ(t)` is exactly cyclic: after `T = 2π/ω`, `e^{−iπσ_z} = −1` and `ψ(T) = −e^{−iE′T}ψ(0)`. Its Bloch vector lies along `ω₀n̂ − ωẑ`, at the polar angle `θ′` with

    cos θ′ = (ω₀ cos θ − ω)/|ω₀n̂ − ωẑ|,

and turns about `z` with the field, so `β = −π(1 − cos θ′)` exactly, for every `ω`. To first order in `ω/ω₀`, `cos θ′ ≈ cos θ − (ω/ω₀) sin²θ` and

    β ≈ −Ω/2 − π(ω/ω₀) sin²θ,

Berry's phase plus a correction linear in the rotation rate (Exercise 5.17).

**Example 5.18** (A field rotating on a cone). `aqm.rotating_field_phases(1, ω, π/3)` starts in the exactly cyclic state, integrates one period with exact midpoint steps, and returns the total phase `arg⟨ψ(0)|ψ(T)⟩`, the dynamical phase `−∫⟨H⟩dt` by the trapezoid rule, their difference and `cos θ′`:

```text
--- Example 5.18: A field rotating on a cone
omega0 = 1, cone theta = pi/3, one period T = 2 pi/omega of the exactly cyclic state
  omega   total arg<psi0|psi_T>  dynamical    geometric    -pi(1-cos theta')  geometric + pi/2
   0.10      -1.694550          -31.28620   -1.824279     -1.824279         -0.25348
   0.03      +0.487724         -104.68335   -1.643079     -1.643080         -0.07228
   0.01      -1.582635         -314.14737   -1.594532     -1.594535         -0.02374
  first-order prediction -pi omega sin^2 theta at omega = 0.01: -0.02356
```

The geometric phase agrees with `−π(1 − cos θ′)` to `3 × 10⁻⁶` at every rate, even at `ω = 0.1`, far from adiabatic, and its distance from Berry's `−π/2` shrinks in proportion to `ω`.

#### The Dynamical Phase Dominates

At `ω = 0.01` the dynamical phase is `−314` rad against a geometric `−1.59` rad, and the total, `−1.58` modulo `2π`, says nothing by itself. Since `⟨H⟩ ≈ ω₀/2` for a time `2π/ω`, the dynamical phase is about `−πω₀/ω`, larger than the geometric one by `2ω₀/ω` on this cone. Exactly, the Bloch vector makes the fixed angle `θ′ − θ` with the field, so the dynamical phase is `−(ω₀T/2)cos(θ′ − θ)`. One can subtract `−∫⟨H⟩dt`, which demands a very precise energy (Exercise 5.19), or compute the phase from the *states* alone by the Bargmann product along the trajectory, which the dynamical phase, a rephasing of each state, cannot enter.

**Example 5.19** (The dynamical phase dwarfs the geometric one). The program compares the integrated dynamical phase with its closed form, and for `ω = 0.01` applies `aqm.berry_phase_bargmann` to 2000 states sampled along the computed trajectory:

```text
--- Example 5.19: The dynamical phase dwarfs the geometric one
  omega   dynamical (integrated)   -(omega0 T/2) cos(theta'-theta)   |dynamical/geometric|
   0.10          -31.28620               -31.28620                    17.1
   0.03         -104.68335              -104.68335                    63.7
   0.01         -314.14737              -314.14737                   197.0
  omega = 0.01: Bargmann product of 2000 states along the trajectory: -1.594532 (-pi(1 - cos theta') = -1.594535)
```

The ratio approaches `2ω₀/ω`, and the trajectory's Bargmann product gives the Aharonov–Anandan phase without any energy. The exact result follows in two lines: the Bloch vector `s` is aligned with `b′ = ω₀n̂ − ωẑ`, so `ω₀n̂·s = |b′| + ω cos θ′` and `⟨H⟩ = E′ + (ω/2)cos θ′`. Over one period the dynamical phase is `−E′T − π cos θ′`, and subtracting it from the total `π − E′T` leaves `π(1 + cos θ′) ≡ −π(1 − cos θ′)`.

#### Gauge Noise

A third trap: the naive finite difference `A_k Δφ ≈ −Im⟨ψ_k|ψ_{k+1} − ψ_k⟩`, summed around the loop, converges to `γ` in a smooth gauge, but with eigensolver output, each vector carrying its own arbitrary phase, the differences `ψ_{k+1} − ψ_k` are not small and the sum is noise.

**Example 5.20** (Gauge noise from a naive connection). For 64 states on the spin-½ cone `θ = π/3`, once in the smooth gauge of `aqm.spin_half_along` and once as `numpy.linalg.eigh` eigenvectors multiplied by random phases (seeded):

```text
--- Example 5.20: Gauge noise from a naive connection
spin 1/2, cone theta = pi/3, N = 64 states; exact -pi/2 = -1.570796
  linearized sum, smooth gauge:            -1.568274
  linearized sum, eigensolver phases:      -2.271826
  Bargmann product, smooth gauge:          -1.569850
  Bargmann product, eigensolver phases:    -1.569850
```

With eigensolver phases the linearized sum is wrong by 0.7 rad; the Bargmann product is identical for both lists (Exercise 5.15). As in the quantum mechanics book, §7.4.3: never let an answer depend on a phase the solver chose.

#### Exercises

**Exercise 5.17.** Expand `cos θ′ = (ω₀ cos θ − ω)/|ω₀n̂ − ωẑ|` to first order in `ω/ω₀`, derive `β ≈ −Ω/2 − π(ω/ω₀) sin²θ`, and compare with the exact `β` at `ω = 0.1` and `0.01` (`ω₀ = 1`, `θ = π/3`).

<details><summary>Answer</summary>

`|ω₀n̂ − ωẑ| ≈ ω₀(1 − (ω/ω₀) cos θ)`, so `cos θ′ ≈ (cos θ − ω/ω₀)(1 + (ω/ω₀) cos θ) ≈ cos θ − (ω/ω₀) sin²θ`, and `β = −π(1 − cos θ′) ≈ −Ω/2 − π(ω/ω₀) sin²θ`. At `ω = 0.1` this gives `−1.806416` against the exact `−1.824279`; at `ω = 0.01`, `−1.594358` against `−1.594535`. The differences, `−1.79 × 10⁻²` and `−1.77 × 10⁻⁴`, fall a hundredfold for a tenfold `ω`: second order.

</details>

**Exercise 5.18.** What happens when the field rotates at `ω = ω₀ cos θ`? Find `θ′` and `β`, and say why the adiabatic picture is useless here.

<details><summary>Answer</summary>

The rotating-frame field `ω₀n̂ − ωẑ` then lies along `x`, so `θ′ = π/2` and `β = −π`: the cyclic state circles the equator. The program finds `cos θ′ = 2.2 × 10⁻¹⁶` and `β = −3.141593` for `ω₀ = 1`, `θ = π/3`, `ω = 0.5`. Berry's `−Ω/2 = −π/2` is useless here: the rotation is far from slow, the state does not follow the field, and only the phase of the state's own path means anything.

</details>

**Exercise 5.19.** Estimate `|dynamical/geometric|` for small `ω` on the cone `θ = π/3`. To extract `γ` to `0.01` rad by subtracting the dynamical phase, how precisely must `ω₀` be known at `ω = 0.01ω₀`?

<details><summary>Answer</summary>

The ratio is `(πω₀/ω)/(π/2) = 2ω₀/ω = 200` (the program finds 197.0). An error `δω₀` shifts the dynamical phase by `πδω₀/ω`; keeping that below `0.01` needs `δω₀/ω₀ < 0.01ω/(πω₀) = 3.2 × 10⁻⁵`. The slower the loop, the harder the subtraction, which is why experiments cancel the dynamical phase by spin echoes or symmetric interferometers.

</details>

### 5.4.2 The Aharonov–Bohm Effect

A charged particle moving where the magnetic field vanishes feels no force. Aharonov and Bohm (1959) showed that it can still feel the field, through its phase, if its path encloses a region of flux.

#### Potentials Where There Is No Field

Thread a long, thin solenoid through a region from which the charge is excluded. Outside the solenoid `B = 0`, but the vector potential cannot vanish everywhere outside, because `∮A·dl` around any loop enclosing the solenoid equals the flux `Φ` inside. In the Schrödinger equation the charge `q` enters through `p − qA`, and a solution in a field-free region is the field-free solution multiplied by `exp((iq/ħ)∫A·dl)`. Two paths passing on opposite sides of the solenoid therefore differ in phase by

    Δφ = (q/ħ)∮A·dl = qΦ/ħ.

Electron fringes shift with period `Φ₀ = h/e`, the **flux quantum**, in the enclosed flux, though the electrons never enter the field; Tonomura and co-workers confirmed it conclusively with a toroidal magnet sealed in a superconductor. Berry gave a second derivation: carry a small box containing the charge slowly around the flux line. Its eigenstates are `exp((iq/ħ)∫_{R}^{r}A·dl)χ_n(r − R)`, so the Berry connection is `(q/ħ)A(R)` and the Berry phase `qΦ/ħ`, for every level, box and path. The vector potential is a Berry connection.

**Example 5.21** (An Aharonov–Bohm phase in the laboratory). An electron encircles a ring of area 1 µm² threaded by `B = 1 mT`. The program evaluates `aqm.aharonov_bohm_phase(Φ)`, which returns `qΦ/ħ` in SI units with `q = e`, and the field period `h/(eA)`:

```text
--- Example 5.21: An Aharonov-Bohm phase in the laboratory
ring area 1 um^2, B = 1 mT: flux = 1.0e-15 Wb
  phase e Phi/hbar = 1.5193 rad = 2 pi x 0.24180
  flux quantum h/e = 4.135667697e-15 Wb; field period h/(eA) = 4.1357 mT
```

A millitesla through a square micrometre is a quarter of a flux quantum; one full fringe needs `4.1357 mT` (`h` and `e`, hence `h/e`, are exact in SI). Such fields are routine, and Aharonov–Bohm oscillations are seen in micrometre metal and semiconductor rings at low temperature.

#### Berry's Boxed Particle

Berry's argument runs on a computer. On a ring of `N` sites with hopping amplitude 1, a flux `Φ` gives each hop the **Peierls phase** `e^{2πif/N}`, `f = Φ/Φ₀`. A particle confined to a box of consecutive sites is in a field-free region: on an open segment the phases can be gauged away (Exercise 5.21). The box is moved one site at a time around the ring.

**Example 5.22** (Berry's boxed particle). A ring of 24 sites, a box of 6 sites, ground state of the box from `numpy.linalg.eigh` with a random phase attached to each eigenvector, and the Bargmann phase of the 24 positions:

```text
--- Example 5.22: Berry's boxed particle
ring of 24 sites; the particle is confined to a box of 6 sites, which is moved
one site at a time around the ring; gamma = -arg prod <u_s|u_s+1> (Bargmann)
     f     box ground energy   gamma          2 pi f (mod 2 pi)
   0.00     -1.80193774      -0.000000      +0.000000
   0.10     -1.80193774      +0.628319      +0.628319
   0.25     -1.80193774      +1.570796      +1.570796
   0.40     -1.80193774      +2.513274      +2.513274
```

The box energy is `−2cos(π/7)` whatever the flux: the particle feels nothing. Yet the round trip's Berry phase is `2πf = qΦ/ħ` to round-off.

#### Exercises

**Exercise 5.20.** In a superconducting ring the charge carriers are Cooper pairs of charge `2e`. What is the flux quantum, and what field period would a ring of area 1 µm² show?

<details><summary>Answer</summary>

The phase `2eΦ/ħ` has period `h/(2e) = 2.067833848 × 10⁻¹⁵ Wb` in `Φ`, half of `h/e`; for 1 µm² the field period is `2.0678 mT`. Observing `h/2e` in superconducting rings was early evidence that the carriers are pairs.

</details>

**Exercise 5.21.** Show that on an open chain of sites with hopping phases `e^{iφ_j}` on bond `j`, the phases can be removed by redefining the basis states `|j⟩ → e^{iχ_j}|j⟩`, but on a closed ring their sum is fixed up to a multiple of `2π`. Why does this explain both columns of Example 5.22?

<details><summary>Answer</summary>

The hop `j → j + 1`, `−e^{iφ_j}`, becomes `−e^{i(φ_j + χ_j − χ_{j+1})}`. On an open chain, choosing `χ_{j+1} = χ_j + φ_j` bond by bond removes every phase, so a box's spectrum is independent of them: the constant energy column. On a ring the choice must close on site 1, so the sum `Σφ_j` can change only by a multiple of `2π`: the sum, `2πf`, is the gauge-invariant enclosed flux, and the box's round trip measures it: the `γ` column.

</details>

### 5.4.3 Chern Numbers of Bands

The Berry flux through a closed surface is `2π` times an integer ([§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge)). In a crystal the surface is the Brillouin zone, and the integer, a **Chern number**, is the Hall conductance of a filled band in units of `e²/h` (Thouless, Kohmoto, Nightingale and den Nijs 1982).

#### Berry Flux of a Band

In a two-dimensional crystal the states of a band are labelled by `k = (k_x, k_y)` in the Brillouin zone `[−π, π)²`, whose opposite edges are identified: a torus, a closed surface. The cell-periodic Bloch functions `|u(k)⟩` play the role of `|n(R)⟩`. The simplest model with a nonzero integer has two bands, `H(k) = d(k)·σ`, here with (Qi, Wu and Zhang 2006)

    d(k) = (sin k_x, sin k_y, m + cos k_x + cos k_y).

`aqm.chern_number_lattice` computes the integer by the method of Fukui, Hatsugai and Suzuki (2005): diagonalize on an `n × n` grid, and around each grid square (plaquette) form the product of normalized overlaps, the Bargmann product of four states:

```python
flux = np.angle(link(u, u_x) * link(u_x, u_xy) * link(u_xy, u_y) * link(u_y, u))
return float(flux.sum() / (2 * np.pi))
```

Every link appears in two neighbouring plaquettes, once in each direction, so the sum is a multiple of `2π` *exactly*, on any grid, and gauge invariant. The function uses the Fukui–Hatsugai–Suzuki sign, `C = (1/2π)Σ arg∏⟨u|u′⟩`, *minus* the Berry flux over `2π` in this chapter's convention `γ = −arg∏`. Conventions differ between texts; fix yours against a known case.

**Example 5.23** (Chern numbers of the two-band lattice model). For the lower band, on a `40 × 40` and a `10 × 10` grid:

```text
--- Example 5.23: Chern numbers of the two-band lattice model
d(k) = (sin kx, sin ky, m + cos kx + cos ky), lower band, plaquette products on n x n grids
     m      C (n = 40)    C (n = 10)
   -3.0    -0.000000000   +0.000000000
   -1.0    -1.000000000   -1.000000000
   +1.0    +1.000000000   +1.000000000
   +3.0    +0.000000000   -0.000000000
  upper band, m = +1: C = -1.000000000
```

The results are integers to nine digits on both grids: `+1` at `m = 1`, `−1` at `m = −1`, `0` at `|m| = 3`. The upper band carries the opposite integer, so the two bands together are trivial.

#### The Degree of a Map

Why these integers? The lower band is the state anti-aligned with `d̂(k) = d/|d|`, whose Berry curvature is `+½` the solid angle swept by `d̂` (Exercise 5.22). As `k` covers the torus, `d̂(k)` covers the sphere a whole number of times, counted with orientation: the **degree** of the map,

    deg = (1/4π) ∫ d̂·(∂_x d̂ × ∂_y d̂) d²k.

The lower band's flux is `½ · 4π · deg`, so `C = −deg`. A stretchy sheet wrapped around an orange can cover it once, twice, or on balance not at all, but never 1.3 times.

**Example 5.24** (The degree of the map k → d̂). The program evaluates the degree integral by a `400 × 400` midpoint rule, independently of any eigenvector:

```text
--- Example 5.24: The degree of the map k -> d-hat
deg = (1/4 pi) int d-hat.(d_x d-hat x d_y d-hat) d^2k, 400 x 400 midpoint rule
     m      degree       -degree    C (plaquettes)
   -3.0   +0.000000   +0.000000    +0
   -1.0   +1.000000   -1.000000    -1
   +1.0   -1.000000   +1.000000    +1
   +3.0   -0.000000   +0.000000    +0
```

`C = −deg` in every case. For `|m| > 2`, `d_z` never changes sign, so `d̂` stays in one hemisphere: degree 0.

#### The Gap Must Close

An integer cannot change continuously. As `m` varies, `C` can change only where the construction breaks down, where the two bands touch, `d(k) = 0`. That requires `sin k_x = sin k_y = 0`, so `k` is one of the four points `(0, 0)`, `(π, 0)`, `(0, π)`, `(π, π)`, and `m = −(cos k_x + cos k_y)` is `−2`, `0` or `2`.

**Example 5.25** (The gap must close). The minimum gap `2 min|d(k)|` on a `200 × 200` grid that contains those four points, and the Chern number, between the critical values:

```text
--- Example 5.25: The gap must close
     m      min gap 2|d|      C (n = 40)
   -2.5     1.000000       +0
   -1.5     1.000000       -1
   -0.5     1.000000       -1
   +0.5     1.000000       +1
   +1.5     1.000000       +1
   +2.5     1.000000       +0
```

Between the critical masses the gap is finite and the integer constant; the program also checks that the gap closes at `m = 0` and `±2`. This defines a **topological** invariant: no deformation that keeps the gap open, the adiabatic condition this chapter began with, can change it. At a sample edge where `C` changes, the gap must close in space, which produces conducting edge states.

#### Exercises

**Exercise 5.22.** Explain, using the curvature of the aligned and anti-aligned spin-½ states, why `C = −deg` for the lower band in the course's sign convention, and what the upper band's Chern number must be.

<details><summary>Answer</summary>

The aligned state has curvature `−½` the solid-angle form of `d̂` ([§5.3.1](05-geometric-phases.md#531-connection-curvature-and-gauge)); the anti-aligned lower band is the `m = −½` state, `γ = −mΩ`, with `+½`. Its flux over the zone is `2π deg`, and the course's `C`, minus the flux over `2π`, is `−deg`. The upper band has `C = +deg`, as Example 5.23 shows for `m = 1`.

</details>

**Exercise 5.23.** By how much does `C` jump at `m = 0`, and at `m = 2`? Relate the jumps to the number of points where the gap closes.

<details><summary>Answer</summary>

At `m = 0`, `d = 0` at `(π, 0)` and `(0, π)`; at `m = 2` at `(π, π)`; at `m = −2` at `(0, 0)`. Each closing point transfers one unit of flux between the bands, so `C` jumps by 2 at `m = 0` and by 1 at `m = ±2`. The program finds `C = −1, +1, +1, 0` at `m = −0.01, 0.01, 1.99, 2.01`.

</details>

**Exercise 5.24.** How coarse can the grid of `aqm.chern_number_lattice` be for `m = 1`? Try `n = 2, 3, 4, 6`, and explain the failure.

<details><summary>Answer</summary>

The program finds `C = 0` at `n = 2` and `+1` at `n = 3`, 4 and 6. The method gives an integer on any grid, but the right one only if no plaquette's flux is misread by `2π`. At `n = 2` the grid points are `k = −π` and `0`, and a step of `π` in either direction leads to the same neighbour. The plaquette at `(0, −π)` is then the plaquette at `(−π, −π)` traversed backwards, and so on, so the plaquette phases cancel in pairs and the total is zero whatever the band.

</details>

## Further reading

- M. V. Berry, *Quantal phase factors accompanying adiabatic changes*, Proceedings of the Royal Society of London A, 1984.
- M. Born and V. Fock, *Beweis des Adiabatensatzes*, Zeitschrift für Physik, 1928.
- C. Zener, *Non-adiabatic crossing of energy levels*, Proceedings of the Royal Society of London A, 1932.
- Y. Aharonov and D. Bohm, *Significance of electromagnetic potentials in the quantum theory*, Physical Review, 1959.
- Y. Aharonov and J. Anandan, *Phase change during a cyclic quantum evolution*, Physical Review Letters, 1987.
- D. J. Thouless, M. Kohmoto, M. P. Nightingale and M. den Nijs, *Quantized Hall conductance in a two-dimensional periodic potential*, Physical Review Letters, 1982.
- T. Fukui, Y. Hatsugai and H. Suzuki, *Chern numbers in discretized Brillouin zone: efficient method of computing (spin) Hall conductances*, Journal of the Physical Society of Japan, 2005.
- X.-L. Qi, Y.-S. Wu and S.-C. Zhang, *Topological quantization of the spin Hall effect in two-dimensional paramagnetic semiconductors*, Physical Review B, 2006.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- A. Shapere and F. Wilczek (eds.), *Geometric Phases in Physics*, World Scientific, 1989.
