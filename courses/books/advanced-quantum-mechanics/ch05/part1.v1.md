# Chapter 5 — Adiabatic Evolution and Geometric Phases

Most Hamiltonians in the laboratory are not constant. A magnetic field is ramped up, a laser is detuned, a molecule's nuclei move while its electrons adjust, the wall of a trap is pulled back. When the change is slow, quantum mechanics makes a remarkably simple promise: a system that starts in an energy eigenstate stays in the corresponding eigenstate of the Hamiltonian *at each instant*, and only its phase records the journey. This chapter makes that promise precise, measures how slow "slow" must be, and finds the exceptional place where the promise is broken: an avoided crossing, where the gap between two levels nearly closes and the system may jump it.

The phase turns out to be the more surprising half of the story. Besides the familiar dynamical phase `−(1/ħ)∫E dt`, which counts how long the system spent at each energy, a state carried slowly around a closed loop of parameters picks up a second phase that depends only on the *shape* of the loop, not on how fast it was traversed. Berry (1984) recognized this geometric phase as a property of the space of quantum states itself, the same geometry that makes a Foucault pendulum turn and a vector carried around the globe come back rotated. The Aharonov–Bohm effect, the sign change of a spinor turned by `2π`, and the quantized Hall conductance of a band insulator are all instances of it.

After this chapter you will be able to derive the adiabatic theorem and its condition, compute the Landau–Zener probability of jumping a gap both from Zener's formula and by integrating the Schrödinger equation, compute Berry phases in a way that no arbitrary phase from an eigensolver can spoil, separate geometric from dynamical phases in an exactly solvable rotating-field problem, evaluate an Aharonov–Bohm phase in SI units, and compute the Chern number of a band from a grid of eigenvectors. The tools are the course module `aqm.py` and the chapter's program `book/examples/ch05.py`, which prints and checks every number quoted here; the notebook `notebooks/ch05-geometric-phases.ipynb` draws the figures described in words below.

The chapter builds on two things from the first course: the two-level system and its avoided crossing (the quantum mechanics book, §7.4.2), and the spin-½ Bloch sphere with its `4π` periodicity (the quantum mechanics book, §8.3.1 and §8.4.3). Chapter 4 supplies the first-order transition amplitude used for the fast limit of Landau–Zener. Units are `ħ = 1` model units throughout, except in the Aharonov–Bohm numbers of §5.4.1, which are in SI.

## 5.1 The Adiabatic Theorem

A slowly changing Hamiltonian has a slowly changing set of eigenstates. This sub chapter shows that the state of the system follows them, derives the condition for it to do so, and introduces the two phases the state collects on the way. Its last topic shows where the theorem must fail: where a gap closes.

### 5.1.1 Instantaneous Eigenstates and Their Phases

The first step is to write the time-dependent state in the basis of eigenstates that itself moves with time, and to see which terms of the Schrödinger equation are small when the motion is slow.

#### Slowly Changing Hamiltonians

Let the Hamiltonian depend on time only through a set of parameters `R = (R₁, R₂, …)`, such as the three components of a magnetic field, the positions of nuclei or the width of a box, so that `H(t) = H(R(t))`. At each fixed `R` the Hamiltonian has its own eigenvalue problem,

    H(R)|n(R)⟩ = E_n(R)|n(R)⟩,

and the solutions are called the **instantaneous eigenstates** and **instantaneous energies**. They are not solutions of the time-dependent Schrödinger equation: they are a basis, defined pointwise, that the true state can be expanded in. Each `|n(R)⟩` is defined only up to a phase factor (an eigenvector is a ray; the quantum mechanics book, §7.4.3). We assume a choice has been made that varies smoothly with `R`; such a choice is called a **gauge**, and §5.3.1 examines how much it matters.

The **adiabatic theorem** (Born and Fock 1928) states: if `H(R(t))` changes slowly enough, and the level `E_n` stays separated from all others by a gap, then a system prepared in `|n(R(0))⟩` is found at time `t` in `|n(R(t))⟩`, up to a phase. The state does not stay where it was; it *moves with the eigenstate*.

A waiter carrying a full glass of water across a room is the everyday picture. Walked slowly, the surface stays level at every instant: the water is always in the equilibrium of the current situation. Jerked, it sloshes, because energy has been fed into the sloshing modes. The sloshing frequency sets the meaning of "slowly": changes much slower than one slosh period leave the surface calm. In quantum mechanics the role of the slosh frequency is played by the Bohr frequency `(E_m − E_n)/ħ` to the nearest other level.

**Example 5.1** (Following a turning field). Take a spin ½ in a field of fixed strength whose direction is turned from `z` to `x` at a constant rate during a time `T`:

    H(t) = (ω₀/2) n̂(t)·σ,   n̂(t) = (sin ϑ(t), 0, cos ϑ(t)),   ϑ(t) = (π/2)(t/T).

The spin starts aligned with the field, in `|↑⟩`, the upper instantaneous eigenstate with energy `+ω₀/2`. The program integrates the Schrödinger equation with `aqm.two_level_step_propagators`, which returns the exact propagator `exp(−i dt b·σ)` of each short step with the field `b` frozen at the step's midpoint, and projects the final state onto the aligned state along `x`, `aqm.spin_half_along(π/2, 0)`:

```text
--- Example 5.1: Following a turning field
H = (omega0/2) n(t).sigma, omega0 = 1, n turned from z to x in time T; start aligned
     T    steps    P(still aligned)   1 - P
      1    2000    0.54201551       4.580e-01
     10    4000    0.97873471       2.127e-02
    100   20000    0.99998378       1.622e-05
```

In one time unit, which is less than a Larmor period `2π/ω₀`, almost half the population is left behind: the spin precesses about a field that moves away from it. In a hundred time units, sixteen Larmor periods, the spin follows the field to better than two parts in `10⁵`. The program also checks each line against an exact closed form, derived in §5.1.2.

#### The Equation for the Amplitudes

To see why slowness helps, expand the state in the moving basis. Write

    ψ(t) = Σ_n c_n(t) e^{iθ_n(t)} |n(t)⟩,   θ_n(t) = −(1/ħ) ∫₀ᵗ E_n(t′) dt′,

where `|n(t)⟩` abbreviates `|n(R(t))⟩`. The factor `e^{iθ_n}` is the **dynamical phase**: the phase a stationary state would accumulate if its energy were frozen at each instant. Putting it in explicitly leaves the amplitudes `c_n` to describe everything else. Substitute into `iħ ∂_t ψ = Hψ`. The derivative produces three terms, `ċ_n|n⟩`, `c_n|ṅ⟩` and `iθ̇_n c_n|n⟩`. The last one, multiplied by `iħ`, is `−ħθ̇_n c_n|n⟩ = E_n c_n|n⟩`, which cancels the right-hand side exactly. What remains is

    Σ_n (ċ_n|n⟩ + c_n|ṅ⟩) e^{iθ_n} = 0.

Take the inner product with `⟨m|`:

    ċ_m = −Σ_n c_n ⟨m|ṅ⟩ e^{i(θ_n − θ_m)}.

The matrix element `⟨m|ṅ⟩` with `m ≠ n` can be expressed through the Hamiltonian. Differentiate the eigenvalue equation `H|n⟩ = E_n|n⟩` in time, `Ḣ|n⟩ + H|ṅ⟩ = Ė_n|n⟩ + E_n|ṅ⟩`, and project on `⟨m|`. Since `⟨m|H = E_m⟨m|` and `⟨m|n⟩ = 0`,

    ⟨m|Ḣ|n⟩ + E_m⟨m|ṅ⟩ = E_n⟨m|ṅ⟩,   so   ⟨m|ṅ⟩ = ⟨m|Ḣ|n⟩/(E_n − E_m).

Separating the diagonal term from the rest gives the exact equation for the amplitudes:

    ċ_m = −c_m⟨m|ṁ⟩ − Σ_{n≠m} c_n e^{i(θ_n − θ_m)} ⟨m|Ḣ|n⟩/(E_n − E_m).

Nothing has been approximated yet. The equation says that the amplitude of level `m` changes for two reasons. The first term involves only level `m` itself; it can change the phase of `c_m` but, as shown next, not its magnitude. The second term transfers amplitude from the other levels, and it is the one that slowness suppresses: it is proportional to the rate `Ḣ`, divided by an energy gap, and multiplied by a phase factor that oscillates at the Bohr frequency `(E_n − E_m)/ħ`.

**Example 5.2** (Two identities of the instantaneous basis). For the spin-½ Hamiltonian `H = ½ n̂·σ` with `n̂` along the polar angles `(θ, φ)`, the program differentiates the aligned state `|+⟩ = (cos θ/2, e^{iφ} sin θ/2)` with respect to `φ` by central differences, at `θ = 1`, `φ = 0.4`, and evaluates both sides of the identity `⟨−|∂+⟩ = ⟨−|∂H|+⟩/(E₊ − E₋)`:

```text
--- Example 5.2: Two identities of the instantaneous basis
theta = 1, phi = 0.4, field along (theta, phi), E = +-1/2; derivatives in phi:
  <+|d+>          = +0.00000000 +0.22984885i   (i sin^2(theta/2) = +0.22984885i)
  <-|d+>          = -0.00000000 -0.42073549i
  <-|dH|+>/(E+ - E-) = -0.00000000 -0.42073549i
```

The two sides of the identity agree to all printed digits. The diagonal element `⟨+|∂+⟩` is purely imaginary, as it must be: differentiating `⟨n|n⟩ = 1` gives `⟨ṅ|n⟩ + ⟨n|ṅ⟩ = 2 Re⟨n|ṅ⟩ = 0`. A derivative with respect to `φ` is a time derivative divided by the rate `ω = φ̇`, so for a field turning about `z` at rate `ω` the coupling to the other level is `|⟨−|ṅ⟩| = (ω/2) sin θ` (Exercise 5.2).

#### Two Phases

The **adiabatic approximation** drops the sum over `n ≠ m`. Each amplitude then evolves by itself, `ċ_m = −c_m⟨m|ṁ⟩`, with the solution

    c_m(t) = c_m(0) e^{iγ_m(t)},   γ_m(t) = i ∫₀ᵗ ⟨m|ṁ⟩ dt′.

Because `⟨m|ṁ⟩` is imaginary, `γ_m` is real and `|c_m|` is constant: populations do not change, which is the adiabatic theorem. A system that starts in `|n⟩` stays there and ends as

    ψ(t) = e^{iθ_n(t)} e^{iγ_n(t)} |n(t)⟩.

It carries two phases. The dynamical phase `θ_n` grows with elapsed time and depends on how long the trip took. The second phase `γ_n`, with `γ̇_n = i⟨n|ṅ⟩`, does not: writing `ṅ = (∇_R n)·Ṙ` turns the time integral into a line integral along the path in parameter space,

    γ_n = i ∫ ⟨n|∇_R n⟩·dR,

in which the speed `Ṙ` has disappeared. Run the same path twice as slowly and `θ_n` doubles while `γ_n` stays the same. For decades this second phase was dismissed, because on an open path it can be changed at will by changing the phases of the basis states (§5.3.1). Berry's observation was that on a closed path it cannot.

A comparison makes the difference concrete. A hiker carries a watch and a walking pole, and takes care never to twist the pole about the vertical: at each step it points as nearly as possible where it pointed a step before. The watch, like `θ_n`, records how long the walk took. The pole records something else. On a flat field, a closed walk brings the pole back pointing exactly as it started, whatever the route. On a curved surface such as the Earth, a closed walk can bring it back rotated, by an angle fixed by the area the route enclosed and independent of the pace (§5.3.1 computes it). The phase `γ_n` is the quantum version of the pole's rotation: it measures the curvature of the space of states that the eigenstate was carried through.

**Example 5.3** (The Berry connection of spin ½). The quantity `A_φ = i⟨+|∂_φ +⟩` is called the **Berry connection** (its general definition is in §5.3.1). For the aligned spin-½ state in the gauge `(cos θ/2, e^{iφ} sin θ/2)`, the `φ` derivative brings down `i` on the lower component only, so `⟨+|∂_φ +⟩ = i sin²(θ/2)` and `A_φ = −sin²(θ/2)`, while `A_θ = 0` because both components are real functions of `θ`. The program checks this by finite differences:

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

When the field is carried once around the cone `θ = π/3`, `A_φ` is constant along the loop, so `γ = ∮A_φ dφ = 2πA_φ = −π/2`. The cone encloses the solid angle `Ω = 2π(1 − cos θ) = π`, so this is `γ = −Ω/2`, the central result of §5.3.

#### Exercises

**Exercise 5.1.** Show that `⟨n|ṅ⟩` is purely imaginary for a normalized `|n(t)⟩`, and explain why this makes the populations `|c_n|²` constant in the adiabatic approximation. What would go wrong if the instantaneous eigenstates were not normalized?

<details><summary>Answer</summary>

Differentiating `⟨n|n⟩ = 1` gives `⟨ṅ|n⟩ + ⟨n|ṅ⟩ = 0`. The first term is the complex conjugate of the second, so `2 Re⟨n|ṅ⟩ = 0`. In the adiabatic approximation `ċ_n = −c_n⟨n|ṅ⟩ = −i c_n Im⟨n|ṅ⟩`, so `d|c_n|²/dt = 2 Re(c_n* ċ_n) = 2|c_n|² Re(−i Im⟨n|ṅ⟩) = 0`. If the basis vectors had a time-dependent norm `N(t)`, `⟨n|ṅ⟩` would acquire the real part `Ṅ/N`, and the amplitude `c_n` would change in magnitude to compensate for the changing norm, so `|c_n|²` would no longer be a probability. The expansion needs an orthonormal basis at each instant.

</details>

**Exercise 5.2.** A field of fixed strength `ω₀` turns about `z` at the rate `ω` on the cone of polar angle `θ`, so `H = (ω₀/2) n̂(t)·σ` with `n̂ = (sin θ cos ωt, sin θ sin ωt, cos θ)`. Show that `|⟨−|ṅ₊⟩| = (ω/2) sin θ` and evaluate it at `θ = 1`, `ω = 1`. What is the ratio of this coupling to the gap, and what does the ratio say about the adiabatic condition?

<details><summary>Answer</summary>

Use the identity `⟨−|ṅ₊⟩ = ⟨−|Ḣ|+⟩/(E₊ − E₋)`, with `E₊ − E₋ = ω₀` and `Ḣ = (ω₀/2) ṅ·σ`. The velocity `ṅ = ω sin θ (−sin ωt, cos ωt, 0)` has magnitude `ω sin θ` and is perpendicular to `n̂`. A component of `σ` perpendicular to the field flips the spin between `|+⟩` and `|−⟩` with a matrix element of magnitude 1 (it is a `σ_x` in the field's own frame), so `|⟨−|Ḣ|+⟩| = (ω₀/2) ω sin θ` and `|⟨−|ṅ₊⟩| = (ω/2) sin θ`. At `θ = 1`, `ω = 1` this is `0.42073549`, the value of Example 5.2 (where the derivative was taken in `φ`, which is the same as `ω = 1`). The ratio to the gap is `(ω/2ω₀) sin θ`, and §5.1.2 shows that the adiabatic condition is that this ratio be small: the field must turn slowly compared with the Larmor frequency.

</details>

**Exercise 5.3.** Multiply the aligned spin-½ state by `e^{−iφ}`, giving `(e^{−iφ} cos θ/2, sin θ/2)`. Compute its connection `A′_φ`, compare with Example 5.3, and evaluate it at `θ = π/3`. Which of the two gauges is smooth at the north pole, and which at the south pole?

<details><summary>Answer</summary>

`∂_φ` of the new state brings down `−i` on the upper component only, so `⟨∂_φ⟩ = −i cos²(θ/2)` and `A′_φ = i(−i cos²(θ/2)) = cos²(θ/2) = A_φ + 1`. At `θ = π/3` it is `0.75`, against `−0.25` before; the program confirms `0.75000000`. The original gauge `(cos θ/2, e^{iφ} sin θ/2)` is smooth at the north pole, where it becomes `(1, 0)` for every `φ`, but at the south pole it becomes `(0, e^{iφ})`, a different vector for each `φ` at the same point: it is singular there. The new gauge is the reverse: at the south pole it is `(0, 1)`, smooth, and at the north pole `(e^{−iφ}, 0)`, singular. No single gauge is smooth on the whole sphere, a fact §5.3.1 connects to the monopole.

</details>

### 5.1.2 The Adiabatic Condition

The adiabatic approximation dropped a term. This section estimates it, turns the estimate into a condition, tests the condition against an exact solution, and then looks at the two extremes of a change, the sudden and the slow.

#### Integrating by Parts

Start in level `n`, so `c_n ≈ 1` and all other amplitudes are small. To first order, the amplitude leaked into level `m` is

    c_m(t) ≈ −∫₀ᵗ [⟨m|Ḣ|n⟩/(E_n − E_m)] e^{i(θ_n − θ_m)} dt′.

The bracket changes slowly, at the rate of the Hamiltonian. The exponential oscillates fast, since `d(θ_n − θ_m)/dt = −(E_n − E_m)/ħ`. An integral of a slow function times a fast oscillation is small, and integration by parts says how small. Write `e^{i(θ_n − θ_m)} = [iħ/(E_n − E_m)] d/dt e^{i(θ_n − θ_m)}` and move the derivative across:

    c_m(t) ≈ −[ iħ⟨m|Ḣ|n⟩/(E_n − E_m)² · e^{i(θ_n − θ_m)} ]₀ᵗ + (a remainder with one more time derivative of the slow factor).

The leading contribution is a boundary term from each end of the interval, each of magnitude `ħ|⟨m|Ḣ|n⟩|/(E_n − E_m)²`. The remainder involves `d/dt` of that ratio and is smaller by another power of the slowness. Hence the **adiabatic condition**

    ħ |⟨m|Ḣ|n⟩| ≪ (E_n − E_m)²   for all m ≠ n.

Read in words: the matrix element of the rate of change, divided by the gap, is a frequency (how fast the eigenstate turns towards `|m⟩`), and it must be small compared with the Bohr frequency of the gap. The gap enters squared, once because the eigenvectors turn faster when the gap is small (the identity of Example 5.2) and once because the oscillation that averages the transfer away is slower. The dimensionless ratio

    η = ħ|⟨m|Ḣ|n⟩|/(E_n − E_m)²

is the **adiabatic parameter**, and the boundary terms bound the leaked amplitude by about `2η`.

The same structure appears in a familiar classical setting. A child on a swing who is pushed by a slowly varying force follows the force smoothly and returns to rest when it stops; the swing's own oscillation is excited only by the abrupt parts of the push, the start and the finish. The integration by parts says the same: the leaked amplitude comes from the ends, where the rate of change switches on and off.

**Example 5.4** (Leakage from the turning field). For the turning field of Example 5.1 the direction rotates at the constant rate `W = π/(2T)`. As in Exercise 5.2, `|⟨−|Ḣ|+⟩| = ω₀W/2` and the gap is `ω₀`, so `η = W/(2ω₀)` at every instant, and the leakage should be at most about `(2η)² = (W/ω₀)²`. This problem can also be solved exactly. In a frame that turns with the field about `y`, `ψ = e^{−iWtσ_y/2}ψ′`, the field is fixed along `z`, and the transformation adds `−(W/2)σ_y`:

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

The integration reproduces the closed form to all printed digits. The envelope `W²/(ω₀² + W²)` approaches `(2η)²` as the turn slows, so the estimate from the integration by parts is not only a bound but the correct size. The factor `sin²(ΩT/2)` is the interference of the two boundary terms: they have equal magnitude `η` and a relative phase `ΩT`, and depending on that phase they add, as at `T = 20`, or nearly cancel, as at `T = 50`, which therefore leaks less than the slower turn at `T = 200`. Leakage is not monotonic in the duration. It is the abrupt start and stop of the turn that cause it: a turn whose rate rises and falls smoothly leaks far less, because its boundary terms vanish.

#### Sudden Versus Adiabatic

The opposite extreme of a slow change is a **sudden** one: a change much faster than every Bohr period of the system. Then the state has no time to evolve at all, and the **sudden approximation** says the wave function just after the change is the wave function just before. Its probabilities in the new Hamiltonian's eigenstates are the squared overlaps. The two limits make different, equally definite predictions.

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

After the sudden move the particle is in the new ground state only 36% of the time, and in the new `n = 2` state, which coincides with the old ground state on `[0, L]`, half the time. Its mean energy is still `E₁` (the last digit of the sum is the truncation of a slowly converging series): the wave function did not change, and neither did `⟨H⟩`. After the slow move the energy is `E₁/4`. The missing `0.75 E₁` is the work the particle did on the receding wall. A trapped particle exerts a force `F = −dE/dL` on its wall, like the pressure of a gas, and a wall that recedes slowly against that force absorbs energy from it.

The comparison with a gas is close. Letting a gas expand suddenly into a vacuum (a free expansion) does no work and leaves its energy unchanged; letting it push a piston slowly (an adiabatic expansion in the thermodynamic sense) cools it. The quantum adiabatic theorem is the reason the two uses of the word "adiabatic" agree: in a slow expansion the occupation of each level, and so the entropy, is preserved, while the levels themselves move. Classically, the quantity that survives a slow change is the action `∮p dx = 2pL` of the bouncing particle, which makes `p ∝ 1/L` and `E ∝ 1/L²`. Quantum mechanically, the action is `nh`, and the adiabatic theorem says the quantum number `n` is the adiabatic invariant.

#### When the Gap Closes

The adiabatic condition has `(E_n − E_m)²` in the denominator. When two levels approach each other along the path, the condition becomes harder to satisfy, and if they actually touch it cannot be satisfied by any finite slowness. At an exact crossing, `|n⟩` and `|m⟩` exchange their energy order without mixing, and "staying in the instantaneous eigenstate" is not even defined. This is not a technical loophole. It is the generic way an adiabatic process fails, and §5.2 treats it in full.

**Example 5.6** (A gap that closes defeats slowness). Consider the two-level Hamiltonian `H = (αt/2)σ_z + Vσ_x` of §5.2, whose levels come within `2V` of each other at `t = 0`. With the very slow sweep rate `α = 0.01`, the program integrates from `t = −800` to `800` with `aqm.landau_zener_numerical`, starting in the lower instantaneous eigenstate and returning the probability of ending in the *upper* one, that is, of failing to follow:

```text
--- Example 5.6: A gap that closes defeats slowness
alpha = 0.01 (slow), t in [-800, 800], 800000 steps; P = probability of jumping the gap
     V      2V (min gap)  eta at crossing   P numerical   exp(-2 pi V^2/alpha)
   0.00      0.00              inf        1.000000      1.000000
   0.02      0.04           3.1250        0.777768      0.777768
   0.05      0.10           0.5000        0.207878      0.207880
   0.10      0.20           0.1250        0.001867      0.001867
```

The sweep is the same slow one in every row. With no coupling the levels cross, and the system fails to follow with certainty. With a coupling of `0.02` it still fails 78% of the time. Only when `V` is large enough that the adiabatic parameter at the crossing, `η = α/(8V²)` (derived in Example 5.8), is well below 1 does the system follow. "Slow" is not a property of `α` alone; it is `α` measured against the square of the minimum gap. The last column is Zener's formula, the subject of the next sub chapter; the integration agrees with it to `2 × 10⁻⁶`.

#### Exercises

**Exercise 5.4.** For the turning field of Example 5.4 (`ω₀ = 1`), how long must the turn take for the envelope `(2η)²` to fall below `10⁻⁴`? Explain why the leakage at `T = 50` is so much smaller than its envelope.

<details><summary>Answer</summary>

`(2η)² = (W/ω₀)² = (π/(2T))² < 10⁻⁴` requires `π/(2T) < 0.01`, so `T > 50π = 157.08`. At `T = 50` the leaked probability is the envelope times `sin²(ΩT/2)`, with `Ω = √(1 + (π/100)²)`. Then `ΩT/2 = 25.0123`, which is `8π − 0.1204`, close to a multiple of `π`, and `sin²(ΩT/2) = 0.0144`. The two boundary terms of the integration by parts nearly cancel at this duration. The program checks these numbers. Relying on such a cancellation is fragile: a small change of `T` or `ω₀` destroys it.

</details>

**Exercise 5.5.** For the suddenly doubled box of Example 5.5, show that the overlap with the new state `n = 2` is `1/√2`, that all other even `n` give zero, and that the odd `n` give `P_n = 32/(π²(n² − 4)²)`. Evaluate `P₃`.

<details><summary>Answer</summary>

The new `n = 2` state is `√(1/L) sin(πx/L)`, which on `[0, L]` is the old ground state divided by `√2`; the overlap is `1/√2` and `P₂ = ½`. For general `n`, with `u = πx/L`, the overlap is `(√2/π)∫₀^π sin u sin(nu/2) du`, and `sin u sin(nu/2) = ½[cos((n/2 − 1)u) − cos((n/2 + 1)u)]`. For even `n ≥ 4` both cosines have integer frequency and integrate to zero over `[0, π]`. For odd `n`, `sin((n/2 ∓ 1)π) = −sin(nπ/2)`, and the integral is `−sin(nπ/2) · 4/(n² − 4)`, of magnitude `4/(n² − 4)` (for `n = 1` this is `4/3`, as in the example). So `P_n = (2/π²) · 16/(n² − 4)² = 32/(π²(n² − 4)²)`. For `n = 3`, `P₃ = 32/(25π²) = 0.129691`, which the program confirms by quadrature, and it also checks `P₄ = 0`. The sum `½ + Σ_odd P_n` is 1.

</details>

**Exercise 5.6.** How slowly must the wall of Example 5.5 move for the expansion to be adiabatic? Use `|⟨2|∂_L 1⟩| = 4/(3L)` for the box of width `L` (check it numerically if you like) and the gap `E₂ − E₁ = 3π²ħ²/(2mL²)`. Compare the bound on the wall speed `u` with the speed `πħ/(mL)` associated with the particle's ground-state momentum.

<details><summary>Answer</summary>

With the wall moving at speed `u`, `⟨2|ṅ₁⟩ = u⟨2|∂_L 1⟩`, and by the identity of §5.1.1 the leaked amplitude is about `ħ|⟨2|ṅ₁⟩|/(E₂ − E₁) = (4u/3L) · 2mL²/(3π²ħ) = 8muL/(9π²ħ)`. Adiabaticity requires this to be small: `u ≪ 9π²ħ/(8mL)`, which is `11.103` in units `ħ = m = L = 1`. Divided by the ground-state speed `πħ/(mL)`, the bound is `9π/8 = 3.534`. The wall must move slowly compared with the particle itself, so that the particle bounces off it many times while it moves; a wall moving at the particle's own speed is already nearly sudden. The program checks `⟨2|∂_L 1⟩ = −4/(3L)` by differentiating the box state with respect to `L` and integrating.

</details>
