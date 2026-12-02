# Chapter 12 — Quantum Dynamics: Unitarity and Transmission

[Chapter 11](11-quantum-stationary.md) turned the time-independent Schrödinger equation into a symmetric eigenvalue problem. This chapter lets the wave function move. The equation is now `i ∂ψ/∂t = Hψ` (natural units ħ = m = 1), and the question becomes how an initial state evolves and what fraction of it ends up where. The course's program asks a sharp version: a Gaussian wave packet with central energy `k₀²/2 = 2` (mean energy 2.03, Example 12.9) strikes a rectangular barrier of height `V₀ = 2`, its central energy. A classical particle would bounce. The quantum packet splits: `main.c` reports 0.457 transmitted and 0.543 reflected.

Two ideas organize the chapter. The first is **unitarity**: exact evolution `e^{−iHt}` preserves total probability, and a propagator that does not produces probabilities that grow or leak. Explicit methods from [Chapter 3](03-ode-integrators.md) fail here; Crank–Nicolson is unitary for every time step because it is a *Cayley transform* of `H`; the split-operator method is unitary because it is a product of pure phases. The second idea is **transmission as a property of the Hamiltonian**. Crank–Nicolson commutes with `H`, so it can get the *timing* of the packet wrong but never the *amount* of each energy that crosses. That finally explains 0.457: it is not an effect of the packet's energy spread but the exact transmission of the lattice Hamiltonian `main.c` builds, whose barrier is 11 grid points, 1.1 units, wide.

The first idea is the quantum form of the central theme of [§3.3](03-ode-integrators.md#33-symplectic-integrators). There Verlet outlasted RK4 not because it was more accurate per step but because it shared a structure of the exact flow: Hamiltonian flows preserve phase-space area, and so does every composition of kicks and drifts. Schrödinger evolution has its own structure, the length of the state vector, and a propagator that respects it can never gain or lose probability, however long it runs. The parallel is closer than a resemblance. Section 12.1.1 shows that the Schrödinger equation *is* a classical Hamiltonian system, one harmonic oscillator per energy level, and that the unitary maps are the symplectic maps that also preserve length. The second idea comes from signal processing, which the reader met in the filters of [§4.3.3](04-normal-modes.md#433-beyond-the-band-filters-and-the-density-of-states): a barrier acts on a wave packet the way a filter acts on a signal, passing each frequency with its own weight. A time stepper that delays every frequency without changing its weight cannot change what the filter passes.

After this chapter you can analyse a linear propagator mode by mode, implement Crank–Nicolson with the Thomas algorithm and the split-operator method with a fast Fourier transform, derive the transmission of a rectangular barrier, and measure a whole transmission curve from one wave-packet run. It draws on the finite differences of [Chapter 1](01-floating-point.md), the tridiagonal solvers of [Chapter 2](02-linear-algebra.md), the stability regions and shadow Hamiltonians of [Chapter 3](03-ode-integrators.md), and the lattice dispersion of [Chapter 4](04-normal-modes.md).

## 12.1 The Time-Dependent Schrödinger Equation on a Lattice

Discretizing space turns the partial differential equation into a large linear system of ordinary differential equations. The spectrum of its matrix decides everything that follows. This sub chapter builds the matrix, reads its spectrum, and then asks the question that decided the fate of every integrator in [§3.2](03-ode-integrators.md#32-linear-stability-and-the-oscillator-test): what does one time step do to each eigenmode?

### 12.1.1 From the Partial Differential Equation to a Linear System

The **method of lines** discretizes space and leaves time continuous: `i dψ/dt = Hψ`, with `ψ` a vector of grid values and `H` a matrix.

#### The Lattice Hamiltonian

On grid points `x_j = x₀ + jh`, the three-point second difference of [Chapter 1](01-floating-point.md) turns `H = −½ d²/dx² + V(x)` into the tridiagonal matrix

    (Hψ)_j = −(ψ_{j+1} − 2ψ_j + ψ_{j−1})/(2h²) + V_j ψ_j,

with diagonal `1/h² + V_j` and off-diagonals `−1/(2h²)`. Setting `ψ = 0` beyond the end points gives **Dirichlet walls**, a box with hard sides. This is the real symmetric, hence Hermitian, matrix of [Chapter 11](11-quantum-stationary.md).

It is the matrix of [§11.1.1](11-quantum-stationary.md#1111-from-differential-operator-to-matrix), on a longer grid with a barrier in the middle; only its use is new. In Chapter 11 the eigenvalues were the answers. Here they are the frequencies at which the components of `ψ` rotate. If Chapter 11 listed the notes an instrument can play, this chapter strikes a chord and follows how it rings.

For `V = 0` its spectrum is known. A plane wave `ψ_j = e^{ikhj}` satisfies `ψ_{j+1} + ψ_{j−1} = 2cos(kh) ψ_j`, so

    E(k) = (1 − cos kh)/h² = k²/2 − h²k⁴/24 + … .

This **lattice dispersion relation** is the quantum twin of the phonon dispersion of [Chapter 4](04-normal-modes.md). It matches `k²/2` for `kh ≪ 1` and bends over to a maximum `2/h²` at the zone edge `kh = π`. The **group velocity**, the speed of a packet centred on `k`, is `v(k) = dE/dk = sin(kh)/h` instead of `k`. With walls the allowed wave numbers are `k_m = mπ/((n+1)h)` and the eigenvectors `v_j = sin(j mπ/(n+1))`.

Both formulas are old friends. The same cosine appeared in [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view) as the modified wavenumber of the second difference, and in [§11.2.1](11-quantum-stationary.md#1121-the-lattice-spectrum-in-closed-form) as the reason every lattice box level lies below `k²π²/2`. The group velocity is the one of [§4.3.2](04-normal-modes.md#432-reading-the-dispersion-curve): a packet is a sum of plane waves with nearby `k`, and its envelope moves at `dE/dk` because there neighbouring waves stay in step. One difference matters. For the chain `ω ∝ k` at small `k`, so all long waves travel together at the sound speed. Here `E ∝ k²`, so even in the continuum the faster components outrun the slower ones and every packet spreads. The lattice adds a second, artificial effect: `v(k) = sin(kh)/h` peaks at `kh = π/2` and falls to zero at the zone edge, where, as for the chain, the mode is a standing wave. A wiggle in `ψ` that alternates from point to point therefore does not travel at all, however high its energy.

**Example 12.1** (Spectrum of the lattice Hamiltonian). On `main.c`'s grid, `n = 800` and `h = 0.1`, the program applies `H` to the lowest and highest sine vectors and evaluates the dispersion and group velocity at the packet's `k = 2`.

```text
--- Example 12.1: Spectrum of the lattice Hamiltonian
free lattice, n = 800, h = 0.1 (main.c's grid), Dirichlet walls
  lowest  E_1   = 7.6914e-04   continuum box pi^2/(2 L^2) = 7.6914e-04
  highest E_max = 199.9992   bound 2/h^2 = 200
  eigen-residual max|Hv - Ev| / (2/h^2 max|v|) = 1.9e-13
  dispersion at k = 2: lattice 1.993342, k^2/2 - h^2 k^4/24 = 1.993333, continuum 2
  group velocity at k = 2: sin(kh)/h = 1.986693, continuum 2
```

The spectrum spans more than five decades. The low end is physics, the ground state of an 80-unit box; the high end, `2/h²`, belongs to grid-scale modes that alternate in sign from point to point. At `k = 2` the lattice energy is 0.33% low and the packet 0.7% slow. Both errors return later, in the transmission and in the arrival time.

#### Exact Evolution Is Unitary

For time-independent `H` the solution is `ψ(t) = e^{−iHt}ψ(0)`. Expanding `ψ(0) = Σ c_m v_m` in orthonormal eigenvectors,

    ψ(t) = Σ c_m e^{−iE_m t} v_m.

Each component rotates at its own frequency and none grows or shrinks. In operator language `U(t) = e^{−iHt}` is **unitary**, `U†U = I`, because `U† = e^{+iHt}` when `H = H†`. Unitarity is conservation of probability. It also conserves every `⟨H^p⟩` and the whole energy distribution `|c_m|²`.

There is a classical picture of this formula that ties the chapter to [Chapter 3](03-ode-integrators.md). Write each coefficient as `c_m = (q_m + ip_m)/√2` with real `q_m` and `p_m`. The equation `dc_m/dt = −iE_m c_m` splits into `q̇_m = E_m p_m`, `ṗ_m = −E_m q_m`: a harmonic oscillator of frequency `E_m`. It is the oscillator `w′ = −iw` of [§3.2.1](03-ode-integrators.md#321-the-amplification-factor) with its clock sped up by the factor `E_m`. The probability in mode `m`, `|c_m|² = (q_m² + p_m²)/2`, is half the squared radius of that oscillator's circle in its phase plane. A wave function is a bank of independent oscillators, one per eigenvalue, and the Schrödinger equation is Hamilton's equations for the classical Hamiltonian `ℋ = ⟨ψ|H|ψ⟩ = Σ E_m (q_m² + p_m²)/2`.

Seen this way, unitarity and symplecticity are close relatives. The complex inner product `⟨φ|ψ⟩` has a real part, the ordinary dot product of the real vectors `(q, p)`, and an imaginary part, which is the symplectic form built from the matrix `J` of [§3.3.1](03-ode-integrators.md#331-hamiltonian-flows-preserve-area). A unitary map preserves both: it is a rotation in the ordinary sense and a symplectic map at the same time. Conversely, a map that is linear over the complex numbers and preserves lengths preserves the whole inner product, imaginary part included, so it is automatically symplectic. Conserving probability is therefore a stronger demand than the one Chapter 3 made of Verlet. Verlet had only to preserve area, and was free to turn the oscillator's circles into ellipses (its conserved `H̃` on the oscillator is an ellipse, [§3.4.1](03-ode-integrators.md#341-the-modified-hamiltonian)); a unitary method must keep every circle a circle of the same radius.

| | classical oscillator (Chapter 3) | one quantum mode |
|---|---|---|
| state | `w = q + ip` | `c_m = ⟨v_m\|ψ⟩` |
| equation | `w′ = −iw` | `c_m′ = −iE_m c_m` |
| conserved | energy `\|w\|²/2` | probability `\|c_m\|²` |
| structure kept by the flow | area (symplectic) | length and area (unitary) |
| integrator that respects it | Verlet, with shadow `H̃` | Crank–Nicolson, split operator |

**Example 12.2** (Two-site hopping). Two sites coupled by hopping `J`, `H = −J(|1⟩⟨2| + |2⟩⟨1|)`, have eigenvectors `(|1⟩ ± |2⟩)/√2` with energies `∓J`. Starting on site 1, the components dephase and `P₁(t) = cos²(Jt)`: complete transfer at `t = π/(2J)`, the simplest model of tunnelling between two wells. The program uses Crank–Nicolson with 1000 steps; as Section 12.2.1 shows, its exact discrete answer is `cos²(2N arctan(JΔt/2))`.

```text
--- Example 12.2: Two-site hopping
H = -J (|1><2| + |2><1|), J = 1, psi(0) = |1>; Crank-Nicolson, 1000 steps
  t = 0.7854: P1 = 0.500000040373   CN formula cos^2(2N arctan(J dt/2)) = 0.500000040373   exact cos^2(Jt) = 0.500000   norm - 1 = 1e-13
  t = 1.5708: P1 = 0.000000000000   CN formula cos^2(2N arctan(J dt/2)) = 0.000000000000   exact cos^2(Jt) = 0.000000   norm - 1 = -3e-14
```

Half the probability has moved at `t = π/4`, all of it at `t = π/2`. The numbers match the discrete phase formula to twelve digits, a first hint that Crank–Nicolson errs only in phase.

The two-site model is the quantum counterpart of two identical pendulums joined by a weak spring. Set one swinging and its motion passes completely to the other and back again. The probability does not drain from site 1 into site 2 like water from a full tank into an empty one. It oscillates because the two eigenstates have different energies and beat against each other: `cos²(Jt) = (1 + cos 2Jt)/2`, a beat at the difference `2J` of the two eigenvalues. Exercise 12.3 detunes the sites, like mistuned pendulums, and the transfer becomes incomplete.

#### Exercises

**Exercise 12.1.** Show that `d⟨ψ|ψ⟩/dt = 0` for all `ψ` if and only if `H` is Hermitian. What happens to the norm if `−iΓ` (`Γ > 0`) is added to the potential?

<details><summary>Answer</summary>

`d⟨ψ|ψ⟩/dt = i⟨ψ|(H† − H)|ψ⟩`, zero for every `ψ` exactly when `H† = H`. With `V → V − iΓ`, `H† − H = 2iΓ` and the norm decays as `e^{−2Γt}`. Such absorbing potentials are placed at grid edges to swallow outgoing waves.

</details>

**Exercise 12.2.** Derive `E(k) = (1 − cos kh)/h²` and show that its relative error at `k₀ = 2`, `h = 0.1` is about `h²k²/12`.

<details><summary>Answer</summary>

Inserting `e^{ikhj}` gives `E = (2 − 2cos kh)/(2h²)`, and `cos u = 1 − u²/2 + u⁴/24 − …` gives `E = k²/2 − h²k⁴/24 + …`. The relative error is `h²k²/12 = 0.00333`.

</details>

**Exercise 12.3.** Detune the two sites: `H = [[Δ/2, −J], [−J, −Δ/2]]`. Show that the largest probability ever found on site 2 is `J²/(J² + Δ²/4)` and evaluate it for `J = 1`, `Δ = 2`.

<details><summary>Answer</summary>

The eigenvalues are `±Ω`, `Ω = √(J² + Δ²/4)`, and `P₂(t) = (J²/Ω²)sin²(Ωt)` (Rabi's formula). The maximum is `1/(1 + 1) = 0.5`; a Crank–Nicolson run reproduces it to six digits. Detuning suppresses tunnelling.

</details>

### 12.1.2 Why Explicit Methods Fail

The system `dψ/dt = −iHψ` is linear with constant coefficients, so the stability analysis of [Chapter 3](03-ode-integrators.md) applies mode by mode. On an eigenvector with energy `E` it is the test equation `y′ = λy` with `λ = −iE`, on the **imaginary axis**. Every mode of a Hermitian `H` lives there.

This is the reduction [§3.2.1](03-ode-integrators.md#321-the-amplification-factor) made for the oscillator: there `w′ = −iw` with frequency 1, here one such equation per eigenvalue, with frequency `E`. Every result of Chapter 3's oscillator test carries over once the step `h` is replaced by the phase a mode turns through per step, `EΔt`. What changes is the number of oscillators. Chapter 3 had one, at a frequency of order one. The lattice Hamiltonian has `n` of them, with frequencies from nearly zero to `2/h²`, and a time stepper must treat all of them acceptably at once. That was already the situation of [§4.1.2](04-normal-modes.md#412-decoupling-modal-coordinates-and-energy), where the stiffest mode of a chain set Verlet's step.

#### Explicit Euler Amplifies Every Mode

Euler's step `ψ_{n+1} = ψ_n − iΔt Hψ_n` multiplies an energy-`E` component by `g = 1 − iEΔt`, of modulus

    |g| = √(1 + E²Δt²) > 1   for every E ≠ 0.

No step is small enough: Euler's stability disc `|1 + z| ≤ 1` touches the imaginary axis only at the origin. A slow mode grows mildly, `|g|^N ≈ exp(E²Δt t/2)`, but the top lattice mode has `EΔt` of order one.

This is Chapter 3's explicit Euler result in new notation: the factor `(1 + h²)ⁿ` that inflated the course oscillator's energy in [§3.2.2](03-ode-integrators.md#322-predicting-the-courses-energy-errors) becomes `(1 + E²Δt²)^N` for the squared norm of each mode. The geometry explains it. The exact solution moves each coefficient around a circle, and Euler steps along the tangent. By Pythagoras, a step of length `EΔt` along the tangent of a unit circle lands at distance `√(1 + E²Δt²)` from its centre, so every step spirals outward, however short.

**Example 12.3** (Explicit Euler's growth factor). First a single mode at the packet's energy `E = 2` with `main.c`'s `Δt = 0.005`; then Euler on `main.c`'s full grid, with and without the barrier, until the squared norm passes 2.

```text
--- Example 12.3: Explicit Euler's growth factor
Euler on one mode, E = 2 (the packet's energy), dt = 0.005, 4000 steps (t = 20):
  |amplitude| = 1.221391   (1 + E^2 dt^2)^2000 = 1.221391   ~ exp(E^2 dt t / 2) = 1.221403
  Euler on main.c's full grid: norm^2 exceeds 2 after 65 steps (t = 0.325)
  same grid without the barrier:   norm^2 exceeds 2 after 106 steps (t = 0.530)
  packet amplitude at the barrier edge x = 0 at t = 0: 3.5e-07
```

Even the physical mode gains 22%. The top modes have `EΔt ≈ 1` and their squared norm doubles every step. Without the barrier only rounding, about `10⁻¹⁶` in amplitude (`10⁻³²` in squared norm), seeds them, and 106 doublings, a factor `2^{106} ≈ 10³²`, bring that to order one: 106 steps, as measured. With the barrier, the packet's tail of `3.5×10⁻⁷` at the barrier's sharp edge gives the high-energy eigenstates of `H` a larger seed, and the blow-up comes 41 steps sooner. The simulation dies before the packet has moved.

Compare the mass–spring chain of [§4.1.2](04-normal-modes.md#412-decoupling-modal-coordinates-and-energy). There Verlet was stable while the stiffest mode satisfied `hω_max < 2`, and a single unstable mode carrying almost no energy was enough to ruin a run. The same happens here without even a threshold: for Euler every mode is unstable, and the first to blow up are the grid-scale modes that [§11.2.2](11-quantum-stationary.md#1122-error-structure-and-the-sign-of-the-error) called lattice artefacts, genuine eigenvectors of the matrix that describe no physical state. They carry no physics, yet they decide whether the simulation survives.

#### Stability on the Imaginary Axis

Higher-order Runge–Kutta methods do better because their stability regions bulge over the imaginary axis. For classical RK4, `R(z) = 1 + z + z²/2 + z³/6 + z⁴/24`. With `z = −iy`, `y = EΔt`:

    R = (1 − y²/2 + y⁴/24) − i(y − y³/6),
    |R|² = 1 − y² + y⁴/3 − y⁶/24 + y⁸/576 + y² − y⁴/3 + y⁶/36 = 1 − y⁶/72 + y⁸/576.

The `y²` and `y⁴` terms cancel, so RK4 is very accurate for small `y`. It is slightly *dissipative* for `0 < y < 2√2` and unstable beyond, where `y⁸/576` overtakes `y⁶/72` (`y² > 8`).

**Example 12.4** (RK4 on the imaginary axis).

```text
--- Example 12.4: RK4 on the imaginary axis
   y = E dt   |R(-iy)|        sqrt(1 - y^6/72 + y^8/576)
  0.1000    0.9999999931    0.9999999931
  0.5000    0.9998948784    0.9998948784
  1.0000    0.9939050368    0.9939050368
  2.8284    1.0000000000    1.0000000000
  3.0000    1.5051993223    1.5051993223
  largest stable dt on main.c's grid: 2 sqrt(2)/E_max = 0.01414
```

RK4 works on `main.c`'s grid for `Δt < 0.0141`. But the limit scales as `h²`, so halving `h` quarters the step, and the norm is not conserved exactly.

The `h²` deserves a comparison. On the chain of Chapter 4 the stiffest frequency grows like `1/h` when a fixed length is divided more finely, so the stable step shrinks in proportion to the spacing: the wave-equation CFL condition. The Schrödinger equation's frequencies are energies, and energies grow like `k²`, so its stiffest frequency grows like `1/h²`. In this respect it behaves like the heat equation, which also pairs one time derivative with two space derivatives, and which is the problem Crank and Nicolson set out to solve.

The amplification factors on the imaginary axis, with `y = EΔt`:

| method | factor `g` | `\|g\|` | verdict |
|---|---|---|---|
| exact | `e^{−iy}` | 1 | unitary |
| explicit Euler | `1 − iy` | `√(1 + y²)` | grows for every `y` |
| RK4 | `R(−iy)` | `√(1 − y⁶/72 + y⁸/576)` | damps for `y < 2√2`, grows beyond |
| leapfrog (Exercise 12.6) | `−iy ± √(1 − y²)` | 1 for `y ≤ 1` | unitary below a limit |

No explicit Runge–Kutta method can do better. Its factor is a polynomial `R`, and `|R(−iy)|² = R(−iy)R(iy)` is then a polynomial in `y` too; it can equal one for every `y` only if `R` is constant, which no consistent method allows. So every such method grows or decays somewhere on the imaginary axis. The rest of the chapter studies two methods that escape this by not being polynomials in `H`: Crank–Nicolson is a ratio of polynomials, and the split-operator method uses exponentials directly. Both are unitary for every `Δt`.

#### Exercises

**Exercise 12.4.** Show that explicit Euler multiplies the norm of an energy-`E` component by `√(1 + E²Δt²)` per step, and that at `main.c`'s `h = 0.1`, `Δt = 0.005` the top lattice mode has `EΔt ≈ 1`. How fast does that mode grow?

<details><summary>Answer</summary>

`|1 − iEΔt| = √(1 + E²Δt²)`. With `E_max ≈ 2/h² = 200`, `E_maxΔt = 1.0000`, so the factor is `√2` per step: Euler doubles the norm of that mode every two steps.

</details>

**Exercise 12.5.** Estimate the norm RK4 leaves in the top mode (`EΔt = 1`) and the norm it removes from the packet mode (`EΔt = 0.01`) in 4000 steps.

<details><summary>Answer</summary>

`0.99391^{4000} ≈ 2.4×10⁻¹¹`: the top mode is damped away, which is harmless. For small `y`, `|R| ≈ 1 − y⁶/144`, so the packet loses `4000 × 10⁻¹²/144 ≈ 2.8×10⁻¹¹`. RK4's weakness is the step limit, not the dissipation.

</details>

**Exercise 12.6.** The leapfrog scheme `ψ_{n+1} = ψ_{n−1} − 2iΔt Hψ_n`, a close relative of the explicit method of Visscher (1991), has two amplification factors per mode. Show that both have modulus one when `EΔt ≤ 1`, and find the largest stable `Δt` on `main.c`'s grid.

<details><summary>Answer</summary>

`ψ_n = gⁿ` gives `g² + 2iyg − 1 = 0`, so `g = −iy ± √(1 − y²)` and `|g|² = y² + 1 − y² = 1` for `|y| ≤ 1`; for `|y| > 1` one root exceeds one. The limit is `Δt ≤ 1/E_max = 0.005`: `main.c`'s step sits exactly on it.

</details>

## 12.2 Crank–Nicolson: a Cayley Transform

Crank and Nicolson (1947) designed their scheme for heat conduction. For the Schrödinger equation it averages the explicit and implicit Euler steps:

    ψ_{n+1} − ψ_n = −iΔt H (ψ_{n+1} + ψ_n)/2,   that is   (I + iΔtH/2) ψ_{n+1} = (I − iΔtH/2) ψ_n.

Goldberg, Schey and Schwartz (1967) used it for their classic films of wave packets hitting barriers; `main.c` uses it today.

Averaging the slopes at the two ends of a step is the trapezoidal rule applied in time. For a linear equation it coincides with the *implicit midpoint rule*, the symmetric implicit method that [§3.4.2](03-ode-integrators.md#342-consequences-for-long-simulations) recommended when a Hamiltonian cannot be split into kicks and drifts, so the scheme belongs to Chapter 3's family of structure-preserving methods. It also has a neat factorization. Rewrite the step as `ψ_{n+1} = (I + iΔtH/2)⁻¹ · (I − iΔtH/2)ψ_n`: a half step of explicit Euler followed by a half step of implicit Euler. On a mode of energy `E` the first stretches the amplitude by `√(1 + E²Δt²/4)` and the second shrinks it by exactly the same factor, so nothing is left over. The price is that `ψ_{n+1}` appears on both sides, so each step solves a linear system.

### 12.2.1 Unitarity and Unconditional Stability

The step `U_CN = (I + iΔtH/2)⁻¹(I − iΔtH/2)` is a rational function of `H`, and that one fact gives all its properties.

#### The Cayley Transform

Let `A = ΔtH/2`, Hermitian. The map `A ↦ (I + iA)⁻¹(I − iA)` is the **Cayley transform**. Since `(I − iA)† = I + iA` and all functions of `A` commute,

    U_CN† U_CN = (I + iA)(I − iA)⁻¹ (I + iA)⁻¹(I − iA) = I.

On an eigenvector with energy `E` the step multiplies by

    g(E) = (1 − iEΔt/2)/(1 + iEΔt/2) = e^{−2i arctan(EΔt/2)},

a ratio of complex conjugates. So `|g| = 1` for **every** real `E` and every `Δt`: CN is **unconditionally stable** and exactly unitary.

A picture helps. The exact factor `e^{−iEΔt}` wraps the energy axis around the unit circle again and again, once for every `2π/Δt` of energy. The Cayley factor wraps it around exactly once: as `E` runs from `−∞` to `∞`, `g(E)` travels once around the circle, passing through 1 at `E = 0` and approaching `−1` at both ends. It is the one-dimensional stereographic projection, the construction cartographers use to flatten a globe, run in reverse to bend a line onto a circle. Every real energy lands on the circle, so no mode can grow or shrink, but the large energies are squeezed together near `−1`. That squeezing is the phase error of the next topic.

The comparison with Verlet's matrix in [§3.2.2](03-ode-integrators.md#322-predicting-the-courses-energy-errors) is instructive. Verlet's eigenvalues on the oscillator were `e^{±iθ}`, on the unit circle, with `cos θ = 1 − h²/2`, and its oscillator ran *fast* by a relative `h²/24`. CN's eigenvalues are on the unit circle too, with angle `2 arctan(EΔt/2)` in place of `EΔt`, and its modes run *slow*, by a relative `(EΔt)²/12`. Both errors are in the phase alone and both are second order. They differ in sign, and in that Verlet's eigenvalues stay on the circle only for `h < 2`, CN's for every step.

**Example 12.5** (Crank–Nicolson on the top lattice mode). One CN step of `Δt = 0.005` applied to the top sine vector of `main.c`'s grid, the mode Euler doubled every two steps:

```text
--- Example 12.5: Crank-Nicolson on the top lattice mode
top mode E = 199.9992, dt = 0.005, E dt = 1.00000
  measured factor  0.600002 -0.799998i   |g| = 1.000000000000000
  Cayley formula   0.600002 -0.799998i   phase -2 arctan(E dt/2) = -0.927292, exact -E dt = -0.999996
  max |v_new - g v_old| over the grid = 1.7e-13
```

The eigenvector returns multiplied by `g` at every point, with `|g| = 1`. The phase is `−0.927` instead of `−1.000`: the mode is stable but turns 7% too slowly.

#### Phase Error and the Lack of L-Stability

With `arctan u = u − u³/3 + u⁵/5 − …` and `u = EΔt/2`,

    −2 arctan(EΔt/2) = −EΔt + (EΔt)³/12 − (EΔt)⁵/80 + … .

The per-step error is `(EΔt)³/12`, so after time `t` it is `E³Δt² t/12`: **second order**, and purely in phase. As `EΔt → ∞`, however, `g → −1`: the stiffest modes flip sign every step instead of being damped. A method with `g → 0` there is called **L-stable**; CN is not. With smooth data this is harmless, but rough data (a step, a spike) leaves high modes ringing forever with wrong phases.

The flaw is worse for heat conduction, CN's original problem: there the exact factor `e^{−λΔt}` wipes out a stiff mode at once, and CN's factor near `−1` keeps it alive as a sign-flipping pattern the true solution never shows. For the Schrödinger equation the exact factor of a stiff mode also has modulus one, so keeping the mode alive is correct; only its phase is wrong.

**Example 12.6** (Crank–Nicolson's phase error).

```text
--- Example 12.6: Crank-Nicolson's phase error
   E dt    phase error E dt - 2 arctan(E dt/2)    ratio to (E dt)^3/12
   0.40    5.208880e-03                         0.976665
   0.20    6.626950e-04                         0.994043
   0.10    8.320856e-05                         0.998503
   0.05    1.041276e-05                         0.999625
  E dt = 1e+02: factor -0.999200 -0.039984i (|g| = 1.000000000000000): no damping, phase near pi
  E dt = 1e+04: factor -1.000000 -0.000400i (|g| = 1.000000000000000): no damping, phase near pi
```

The ratio tends to one as `1 − 3(EΔt)²/20`, the correction from the `(EΔt)⁵/80` term. For huge `EΔt` the modulus stays one while the factor approaches `−1`.

#### Exercises

**Exercise 12.7.** Show that all eigenvalues of `U_CN` lie on the unit circle. Can `−1` be one of them?

<details><summary>Answer</summary>

Each is `(1 − iλ)/(1 + iλ)` for real `λ`, a ratio of conjugates. `−1` would need `1 − iλ = −1 − iλ`, impossible; it is approached only as `λ → ∞`, the non-L-stable limit.

</details>

**Exercise 12.8.** Estimate the phase error CN accumulates at `E = 2` over `main.c`'s 4000 steps. Why does it not affect the transmission?

<details><summary>Answer</summary>

`4000 × (EΔt)³/12 = 4000 × 10⁻⁶/12 = 3.3×10⁻⁴` rad. An energy-dependent phase delays components but never changes their amplitudes; transmission is an amplitude property (Section 12.2.3).

</details>

**Exercise 12.9.** Implicit Euler, `(I + iΔtH)ψ_{n+1} = ψ_n`, is L-stable. Find its amplification factor and the norm left in an `E = 2` component after 4000 steps of `Δt = 0.005`.

<details><summary>Answer</summary>

`g = 1/(1 + iEΔt)`, `|g| = (1 + E²Δt²)^{−1/2}`, which tends to zero for large `EΔt` but is below one for every `E ≠ 0`. After 4000 steps: `(1.0001)^{−2000} = 0.8187`, an 18% loss, the mirror image of explicit Euler's gain.

</details>

### 12.2.2 Solving the Implicit Step: the Thomas Algorithm

Each CN step solves a linear system with `A = I + iΔtH/2`, which is tridiagonal like `H`, in `O(n)` operations.

#### Tridiagonal Elimination

Gaussian elimination ([Chapter 2](02-linear-algebra.md)) on a tridiagonal matrix touches only three diagonals. With diagonal `b_i`, off-diagonal `a` and right-hand side `d_i`, the forward sweep is

    c′₀ = a/b₀,   d′₀ = d₀/b₀,   m_i = b_i − a c′_{i−1},   c′_i = a/m_i,   d′_i = (d_i − a d′_{i−1})/m_i,

followed by back substitution `ψ_i = d′_i − c′_i ψ_{i+1}`. This is the **Thomas algorithm**, as in `demo_quantum_dynamics` of `main.c`:

```c
        /* Thomas algorithm: solve A psi = rhs */
        cp[0] = a_off / a_diag[0];
        rhs[0] = rhs[0] / a_diag[0];
        for (int i = 1; i < n; i++) {
            double complex m = a_diag[i] - a_off * cp[i - 1];
            cp[i] = a_off / m;
            rhs[i] = (rhs[i] - a_off * rhs[i - 1]) / m;
        }
        psi[n - 1] = rhs[n - 1];
        for (int i = n - 2; i >= 0; i--) {
            psi[i] = rhs[i] - cp[i] * psi[i + 1];
        }
```

No pivoting is needed. The diagonal of `A` is `1 + iΔt(1/h² + V_i)/2` and each off-diagonal has modulus `Δt/(4h²)`. For `V ≥ 0` the diagonal's modulus exceeds its imaginary part, which is at least `Δt/(2h²)`, the sum of the off-diagonal moduli. The matrix is strictly diagonally dominant for every `Δt` and `h`, so `|c′_i| < 1` and rounding errors do not grow through the sweep.

The two sweeps are the `LU` factorization of [§2.1.1](02-linear-algebra.md#211-elimination-as-a-factorization) specialized to three diagonals. `L` has ones on its diagonal and the multipliers `c′_{i−1}` below it, and `U` has the pivots `m_i` on its diagonal and `a` above. Think of a zipper. The forward sweep runs down the chain and folds each equation into the next, so that every unknown ends up depending only on the one after it; the back substitution runs up again and closes the zipper one tooth at a time. Each tooth costs a fixed handful of operations, so the whole solve is linear in `n`.

Diagonal dominance does the job that partial pivoting did in Chapter 2. Pivoting kept the multipliers bounded, and with them the growth factor of [§2.1.2](02-linear-algebra.md#212-growth-factor-and-backward-stability). Here `|c′_i| < 1` gives the same guarantee without row swaps, which would in any case spoil the tridiagonal shape. In the back substitution an error in `ψ_{i+1}` enters `ψ_i` multiplied by `c′_i`, so errors shrink as they travel up the chain instead of growing.

**Example 12.7** (Diagonal dominance and the Thomas residual). For `main.c`'s matrix, with one CN step from the initial packet and `B = I − iΔtH/2`:

```text
--- Example 12.7: Diagonal dominance and the Thomas residual
main.c's CN matrix A = I + i dt H/2 (dt = 0.005, h = 0.1):
  smallest |diagonal| = 1.030776   sum of |off-diagonals| = 0.250000
  one step: max |A psi_1 - B psi_0| = 1.2e-16
```

The diagonal `√(1 + 0.25²)` dominates the off-diagonal sum by a factor of four, and the step satisfies the CN equation to rounding.

#### The Course's Tunnelling Run

A step costs one tridiagonal multiply and one Thomas solve, a few dozen operations per point, against `O(n³)` for a dense solve. (In two or three dimensions `A` is no longer tridiagonal, and one turns to alternating-direction splittings or iterative solvers.) `main.c` starts the packet `ψ(x,0) ∝ exp(−(x − x₀)²/(4σ²)) e^{ik₀x}` with `x₀ = −15`, `σ = 2`, `k₀ = 2` on `x_j = −40 + 0.1j`, `j = 0, …, 799`, with `V = 2` wherever `0 ≤ x ≤ 1`. After 4000 steps of `Δt = 0.005` it sums `|ψ|²h` right of the barrier (`T`) and left of it (`R`).

**Example 12.8** (main.c's tunnelling run). The same experiment through `ch12.c`'s propagator interface:

```text
--- Example 12.8: main.c's tunnelling run
4000 CN steps of dt = 0.005 (t = 20), O(N) Thomas solve per step:
  norm - 1 = 3.6e-13
  transmitted T = 0.457   reflected R = 0.543   1 - T - R = 9.0e-07
```

The norm holds to `4×10⁻¹³`, and `T + R = 1` to `10⁻⁶`; the missing `9×10⁻⁷` is still inside the barrier. Almost half of a packet that classically must bounce goes through. The two small numbers differ in kind: the norm error is rounding, since CN conserves the norm exactly in exact arithmetic, while `1 − T − R` is physics, probability that a longer run would drain to either side.

#### Exercises

**Exercise 12.10.** `main.c` recomputes `c′_i` every step. Show they depend only on `A`, and describe the saving.

<details><summary>Answer</summary>

`c′_i` and `m_i` use only `a_diag` and `a_off`, never the right-hand side. Store `c′_i` and `1/m_i` once (an `LU` factorization); each step then needs only the multiply, the `d′` sweep and back substitution, with no complex divisions.

</details>

**Exercise 12.11.** Prove that the CN matrix is strictly diagonally dominant for any `Δt`, `h` when `V ≥ 0`. Can a negative potential break this?

<details><summary>Answer</summary>

`|1 + ia| > |a|` with `a = Δt(1/h² + V_i)/2 ≥ Δt/(2h²)`. For `V_i = −1/h²`, `a = 0`, `|diagonal| = 1`, and dominance fails if `Δt/(2h²) > 1`. Adding a constant to `V` (a global phase) restores it.

</details>

**Exercise 12.12.** Periodic boundaries add corner entries to `A`. How can the cyclic system still be solved in `O(n)`?

<details><summary>Answer</summary>

Write it as a tridiagonal matrix plus a rank-one correction `uvᵀ`, solve two tridiagonal systems (for the right-hand side and for `u`) and combine them with the Sherman–Morrison formula.

</details>

### 12.2.3 Crank–Nicolson Commutes with H

This section holds the chapter's key structural fact: `U_CN` is a function of `H`, so `U_CN H = H U_CN`.

#### A Function of H

With `ψ₀ = Σ c_m v_m`, after `N` steps `ψ_N = Σ c_m g(E_m)^N v_m` and `|c_m g^N|² = |c_m|²`. CN conserves the energy distribution `|⟨E_m|ψ⟩|²` exactly, for any `Δt`, and with it every moment `⟨H^p⟩`.

This is the quantum counterpart of [§4.1.2](04-normal-modes.md#412-decoupling-modal-coordinates-and-energy), where Verlet on a linear chain turned out to act on each normal mode separately, so that Chapter 3's single-oscillator analysis applied mode by mode. CN acts mode by mode for the same reason. It is built from `H` alone, by additions, multiplications and one inverse, and any such function of a matrix has the matrix's eigenvectors. Each energy component keeps its weight; only its phase is altered. Picture an orchestra in which every player keeps the right loudness but some drift slightly off tempo: the performance is smeared in time, but the balance between the instruments is untouched.

For a Gaussian packet away from the barrier, `|φ(k)|² ∝ exp(−2σ²(k − k₀)²)` has variance `1/(4σ²)`, and `⟨e^{ikh}⟩ = e^{ik₀h} e^{−h²/(8σ²)}`. Hence

    ⟨H⟩ = (1 − ⟨cos kh⟩)/h² = (1 − cos(k₀h) e^{−h²/(8σ²)})/h².

Two facts go into this line. Where the packet sits `V = 0`, so `⟨H⟩` is the average of the lattice dispersion `E(k)` over the momentum density. And for a Gaussian density of `k` with mean `k₀` and variance `s²`, the average of `e^{ikh}` is `e^{ik₀h} e^{−h²s²/2}`, the characteristic function of the normal distribution; with `s² = 1/(4σ²)` the damping factor is `e^{−h²/(8σ²)}`, and the real part gives `⟨cos kh⟩`.

**Example 12.9** (Conserved energy moments). `⟨H⟩` and `⟨H²⟩ = ‖Hψ‖²` for `main.c`'s packet before and after the 4000 steps:

```text
--- Example 12.9: Conserved energy moments
main.c's packet, before and after 4000 CN steps through the barrier:
  <H>   t = 0: 2.0239645115   t = 20: 2.0239645115
  <H^2> t = 0: 4.3448374879   t = 20: 4.3448374879
  lattice prediction <H>(0) = (1 - cos(k0 h) e^{-h^2/(8 sigma^2)})/h^2 = 2.0239645115
  continuum k0^2/2 + 1/(8 sigma^2) = 2.03125
```

Both moments survive the splitting of the packet to ten decimals. The continuum `k₀²/2 + 1/(8σ²)` adds the kinetic energy of the momentum spread to that of the centre; the lattice value is 0.36% lower, the dispersion error of Exercise 12.2.

#### When versus How Much

Far from the barrier the motion is free, so the amount of each energy that ends on the right is fixed by the stationary scattering states of `H`, **independent of the propagator's phase errors**. CN can get *when* the packet arrives wrong, but never *how much* of each energy goes through.

An everyday picture: a toll gate lets each car through with a probability that depends only on the car's speed. A slow clock in the control room records every arrival late, but it cannot change which cars pass. CN's phase error is the slow clock; the barrier is the gate. The gate's rule is fixed by `H`, and CN never changes the weight `|c_m|²` that the state puts on any eigenstate of `H`, scattering states included.

The timing error follows from the CN frequency `ω_CN(k) = (2/Δt) arctan(E(k)Δt/2)`. Its group velocity is

    v_CN(k) = dω_CN/dk = v(k)/(1 + (E(k)Δt/2)²),

slower than `v(k) = sin(kh)/h`. For free motion `⟨x⟩(t) = ⟨x⟩(0) + t⟨v_CN⟩` exactly, averaged over the momentum density.

The slowdown factor comes from differentiating the arctangent, `d/dE[(2/Δt) arctan(EΔt/2)] = 1/(1 + (EΔt/2)²)`, followed by the chain rule with `dE/dk = v(k)`. It stacks on top of the lattice's own error: the grid slows a component from `k` to `sin(kh)/h` (Example 12.1), and the time stepper slows it again by this factor. Since CN's modes always lose phase, where Verlet's oscillator gained it ([§3.2.2](03-ode-integrators.md#322-predicting-the-courses-energy-errors)), a CN packet always arrives late, never early.

**Example 12.10** (Arrival time versus transmission). A free packet from `x₀ = −25`, and `main.c`'s barrier run, each with `Δt = 0.005` and with `Δt = 0.1`:

```text
--- Example 12.10: Arrival time versus transmission
free packet from x0 = -25 (no barrier), and main.c's barrier run, both to t = 20:
     dt    <x>(20) free   predicted x0 + t<v_CN>   T (barrier)
  0.005    14.7203         14.7203                  0.4573292
  0.100    14.2710         14.2710                  0.4573292
  arrival shift 0.4493, transmission change 8.1e-10; lattice packet-averaged T = 0.4573295
```

With the large step the packet arrives 0.45 late, as `v_CN` predicts, while `T` changes by less than `10⁻⁹` and matches the lattice packet average of Section 12.4.3. The lesson for testing: a transmission check validates the *Hamiltonian*, not the time stepper. To test the stepper, measure arrival times or phases.

#### Exercises

**Exercise 12.13.** Show that CN conserves `⟨f(H)⟩` for every `f`. Does every norm-conserving propagator conserve `⟨H⟩`?

<details><summary>Answer</summary>

`⟨f(H)⟩ = Σ |c_m|² f(E_m)` and `|c_m|²` is unchanged. No: every unitary `U` conserves the norm, but `⟨H⟩` only if `U` commutes with `H`. The split-operator method (Section 12.3) does not.

</details>

**Exercise 12.14.** Estimate the arrival shift of Example 12.10 from the central wave number alone. Why is the measured shift larger?

<details><summary>Answer</summary>

At `E = 2`, `Δt = 0.1` the slowdown is `1/1.01 = 0.9901`, giving `20 v(k₀) × 0.0099 ≈ 0.39`. The slowdown grows like `v E² ∝ k⁵`; averaging over the packet (`⟨k⁵⟩/k₀⁵ ≈ 1 + 10σ_k²/k₀² ≈ 1.16`) raises it to 0.449, the measured value.

</details>

**Exercise 12.15.** If `main.c` stopped at `t = 10`, would the measured `T` still equal the lattice packet average and be independent of `Δt`?

<details><summary>Answer</summary>

No. At `t = 10` the slow tail is still at the barrier, so "probability to the right" is not yet the asymptotic transmission, and it depends on arrival times, hence on `Δt`. Transmission must be measured after separation.

</details>

## 12.3 The Split-Operator Method

Crank–Nicolson inherits the finite-difference dispersion error. The split-operator method of Feit, Fleck and Steiger (1982) treats kinetic energy exactly in Fourier space and potential energy exactly in position space.

Both methods are unitary; they differ in what else they get right. The table summarizes the comparison the next two sections work out:

| | Crank–Nicolson | split operator |
|---|---|---|
| kinetic energy | lattice `(1 − cos kh)/h²` | exact `k²/2` for `\|k\| < π/h` |
| boundaries | Dirichlet walls | periodic |
| cost per step | `O(n)`, one Thomas solve | `O(N log N)`, two FFTs |
| unitary | for every `Δt` | for every `Δt` |
| commutes with `H` | yes: energy distribution exact | no: shadow energy only |
| time-stepping error | phase, `(EΔt)³/12` per step | commutators of `T` and `V` |
| free motion (`V = 0`) | wrong group velocity | exact for any `Δt` |

### 12.3.1 Strang Splitting and the Fast Fourier Transform

With `H = T + V`, `T = p²/2`, each piece is easy to exponentiate in its own basis, but `e^{−i(T+V)Δt} ≠ e^{−iTΔt}e^{−iVΔt}` because they do not commute. **Strang splitting** (Strang 1968) uses the symmetric product

    U_S = e^{−iVΔt/2} e^{−iTΔt} e^{−iVΔt/2}.

This is the kick–drift splitting of [§3.3.1](03-ode-integrators.md#331-hamiltonian-flows-preserve-area) in quantum form. There the flow of `U(q)` alone froze `q` and became an exact kick, the flow of `T(p)` alone froze `p` and became an exact drift, and Verlet sandwiched a drift between two half kicks. Here `e^{−iVΔt/2}` is the exact flow of the potential alone, a phase that varies with position, and `e^{−iTΔt}` is the exact flow of the kinetic energy alone, a phase that varies with momentum. A position-dependent phase tilts the local wave number by `−V′Δt/2`, which is a kick; a momentum-dependent phase moves each plane-wave component at its own speed, which is a drift.

#### Kinetic Energy in Momentum Space

On a periodic grid of `N` points and length `L = Nh`, functions are sums of plane waves with `k_m = 2πm/L`. The fast Fourier transform of Cooley and Tukey (1965) moves between grid values and coefficients in `O(N log N)`. There `e^{−iTΔt}` multiplies coefficient `m` by `e^{−ik_m²Δt/2}`, while `e^{−iVΔt/2}` multiplies grid value `j` by `e^{−iV_jΔt/2}`:

```c
static void split_step(Propagator *P, double complex *psi)
{
    int n = P->n;
    for (int i = 0; i < n; i++) psi[i] *= P->a[i];      /* exp(-i V dt/2)   */
    fft(psi, n, P->c, 0);
    for (int i = 0; i < n; i++) psi[i] *= P->b[i];      /* exp(-i k^2 dt/2) */
    fft(psi, n, P->c, 1);
    for (int i = 0; i < n; i++) psi[i] *= P->a[i];
}
```

The kinetic energy is **spectrally exact**, `k²/2` with no lattice dispersion. For `V = 0` the step is the exact propagator of the periodic band-limited problem, for any `Δt`.

The FFT acts as an interpreter between two languages. Each operator is simple in its own language, `V` in position and `T` in momentum, where it is a list of numbers to multiply by, and the FFT translates the wave function between them in `O(N log N)` operations. Translating the operator instead, writing the exact `T` as a matrix in position space, gives a dense matrix, the periodic relative of the sinc-DVR kinetic matrix of [§11.4.3](11-quantum-stationary.md#1143-which-tool-when): density is the price of exactness. The momentum grid obeys the Nyquist reasoning of [§4.3.2](04-normal-modes.md#432-reading-the-dispersion-curve): a grid of spacing `h` holds wave numbers only up to `π/h`, the edge of the Brillouin zone, and any shorter wave aliases to one inside. Within that band the split operator has no dispersion error at all, while finite differences fall further below `k²/2` the closer `k` gets to the zone edge (Exercise 12.17).

**Example 12.11** (Free spreading under the split operator). A free Gaussian of position spread `σ` widens as `σ(t) = σ√(1 + (t/(2σ²))²)`. Here `σ = 1`, `k₀ = 1`, from `x = −10` to `t = 10`, in 20 steps and in one:

```text
--- Example 12.11: Free spreading under the split operator
Gaussian sigma = 1, k0 = 1 from x = -10, V = 0, N = 1024, h = 0.1; t = 10
  dt =  0.5 (20 steps): <x> = +1.48e-15   width = 5.0990195136
  dt = 10.0 ( 1 steps): <x> = -1.33e-15   width = 5.0990195136
  exact width sigma sqrt(1 + (t/(2 sigma^2))^2) = 5.0990195136
```

The centre arrives exactly at `x = 0` and the width is `√26` to ten digits, however many steps are taken. CN on the finite-difference lattice would move at `sin(kh)/h` instead.

#### Unitarity of the Split Step

Each factor of `U_S` is a diagonal matrix of pure phases in its own basis, and the discrete Fourier transform is unitary up to the `1/N` the inverse removes. A product of unitary matrices is unitary, so `U_S` conserves the norm for every `Δt`. The argument is Chapter 3's, word for word: each kick and drift was the exact flow of a Hamiltonian and therefore symplectic, and compositions of symplectic maps were symplectic. CN earned its unitarity differently, through the algebra of the Cayley transform, a ratio of complex conjugates. The split operator earns it by construction, so any splitting into exactly solvable Hermitian pieces, in any order and with any step lengths, is unitary too. In `ch12.c` both propagators sit behind one `Propagator` struct of function pointers (`step`, `destroy`), in the style of [Chapter 3](03-ode-integrators.md)'s `Integrator` interface, so the same tests run on each.

**Example 12.12** (Unitarity of both propagators). A coherent state, the oscillator ground state displaced to `x = 2`, in `V = x²/2` on 256 points of a box of length 20, for 20000 steps of `Δt = 0.01`:

```text
--- Example 12.12: Unitarity of both propagators
coherent state in V = x^2/2, dt = 0.01:
  Crank-Nicolson  |norm drift| after 20000 steps: 2.4e-13
  split-operator  |norm drift| after 20000 steps: 3.4e-13
```

Both are unitary to rounding; the drift is a random walk of rounding errors with no systematic part.

#### Exercises

**Exercise 12.16.** Derive the spreading law `σ(t) = σ√(1 + (t/(2σ²))²)` from the momentum representation.

<details><summary>Answer</summary>

The Heisenberg position is `x(t) = x + pt`, so `Var x(t) = Var x + t² Var p + t(⟨xp + px⟩ − 2⟨x⟩⟨p⟩)`. For an unchirped Gaussian the last term vanishes and `Var p = 1/(4σ²)`, so `σ²(t) = σ² + t²/(4σ²)`.

</details>

**Exercise 12.17.** For `h = 0.1`, compare the largest kinetic energy of the spectral method with that of the finite-difference Laplacian.

<details><summary>Answer</summary>

`k_max = π/h = 31.42`, so the spectral maximum is `π²/(2h²) = 493.5`, against `2/h² = 200`. At the zone edge the FD Laplacian is low by the factor `π²/4`.

</details>

**Exercise 12.18.** The split step is unitary for every `Δt`. What limits its accuracy for a barrier `V₀` and a packet `k₀`?

<details><summary>Answer</summary>

The commutator error of Section 12.3.2: one needs `V₀Δt ≪ 1` and `k₀²Δt/2 ≪ 1` per step, and `Δt` short compared with the time to cross a sharp feature of `V`. For `V₀ = 2`, `k₀ = 2`, `Δt = 0.01` both phases are 0.02 rad per step.

</details>

### 12.3.2 The Splitting Error and the Verlet Connection

The split step is not exact when `V ≠ 0`. Its error has the structure of the Verlet error, and for quadratic potentials the two are the same method.

#### The Leading Error Term

The Baker–Campbell–Hausdorff (BCH) formula for the symmetric product of `X = −iV` and `Y = −iT` reads

    e^{ΔtX/2} e^{ΔtY} e^{ΔtX/2} = exp(Δt(X + Y) + Δt³([Y,[Y,X]]/12 − [X,[X,Y]]/24) + O(Δt⁵)).

There is no `Δt²` term, because `U_S(Δt)U_S(−Δt) = I` makes the logarithm odd in `Δt`. Substituting,

    U_S = exp(−iΔt [H − Δt²([T,[T,V]]/12 − [V,[V,T]]/24)] + O(Δt⁵)).

The method evolves exactly under a nearby **shadow Hamiltonian** `H̃ = H − Δt²([T,[T,V]]/12 − [V,[V,T]]/24) + …`; the per-step error is `O(Δt³)` and the global error `O(Δt²)`. This is the structure of the Verlet shadow Hamiltonian in [Chapter 3](03-ode-integrators.md). Unlike CN, `U_S` does not commute with `H`, so energy is conserved only in the shadow sense; but the kinetic energy is spectrally exact.

The correspondence with [§3.4.1](03-ode-integrators.md#341-the-modified-hamiltonian) is direct. Dirac's rule replaces a quantum commutator `[A, B]` by `i{A, B}`, with `{·,·}` the Poisson bracket; the replacement is exact for the quadratic operators of the oscillator and holds to leading order in `ħ` in general. The double commutators become `[T,[T,V]] → −{T,{T,V}}` and `[V,[V,T]] → −{V,{V,T}}`, and `H̃` turns into Chapter 3's `H + h²[{T,{T,U}}/12 − {U,{U,T}}/24]` term for term, with `U` renamed `V` and `h` renamed `Δt`. Both double commutators are Hermitian, because the commutator of a Hermitian and an anti-Hermitian operator is Hermitian, so `H̃` is a genuine Hamiltonian and its exact evolution is unitary, consistent with the factor-by-factor argument of Section 12.3.1. As in Chapter 3, the error is not noise added to the answer but a small change of the question.

**Example 12.13** (Second order in time, and a factor of 35). For the coherent state of Example 12.12, `⟨x⟩(t) = 2cos t`. Each method is compared at `t = 1` with itself at a 64 times smaller step; the errors are the L² distances `‖ψ − ψ_ref‖`:

```text
--- Example 12.13: Second order in time, and a factor of 35
coherent state in V = x^2/2, t = 1: error vs dt (reference: same method, dt/64)
  Crank-Nicolson  <x>(t=1) at dt=0.1: 1.126719 (exact 2 cos 1 = 1.080605)
  Crank-Nicolson  errors 5.10e-02 1.33e-02 3.35e-03   order 1.99
  split-operator  <x>(t=1) at dt=0.1: 1.079903 (exact 2 cos 1 = 1.080605)
  split-operator  errors 1.48e-03 3.68e-04 9.18e-05   order 2.00
  error ratio CN / split at dt = 0.1: 34.5
```

Both are second order, but at equal `Δt` the split-operator method is 35 times more accurate. CN's phase error `E³Δt²/12` acts on every component, while Strang's error involves only commutators, small for a smooth potential. Because each method is compared with itself on the same grid, the spatial error cancels from these errors and from the factor of 35; it does show in CN's `⟨x⟩` against `2 cos 1`, which also contains the finite-difference error at `h = 0.078`.

The structural difference: CN's error is a function of the energies and grows with them whatever the potential looks like, while Strang's error vanishes for any part of `H` that commutes with the rest. For constant `V`, `[T, V] = 0` and the split step is exact; the error measures only how much `V` varies where the packet moves.

#### Verlet as the Classical Limit

For `V = x²/2`, using `[p², x] = −2ip` and `[x², p] = 2ix`,

    [T,V] = −i(xp + px)/2,   [T,[T,V]] = −p²,   [V,[V,T]] = −x²,

so `H̃ = (1 + Δt²/6)p²/2 + (1 − Δt²/12)x²/2`, an oscillator of frequency `ω̃ ≈ 1 + Δt²/24`. Now follow the means. `e^{−iVΔt/2}` shifts `⟨p⟩` by `−⟨x⟩Δt/2`, a half kick; `e^{−iTΔt}` shifts `⟨x⟩` by `⟨p⟩Δt`, a drift. Kick–drift–kick is velocity Verlet, and for a quadratic potential the shifts are exact: **Verlet is the classical limit of the split-operator method.**

**Example 12.14** (Strang splitting is Verlet for the means). Ten split-operator steps of `Δt = 0.1`, against velocity Verlet for `x″ = −x` from `(2, 0)`:

```text
--- Example 12.14: Strang splitting is Verlet for the means
V = x^2/2, coherent state from (x, p) = (2, 0), dt = 0.1, 10 steps:
  split-operator  <x> = 1.0799025019   <p> = -1.6812870249
  velocity Verlet  x  = 1.0799025019    p  = -1.6812870249
  exact           2 cos 1 = 1.080605   -2 sin 1 = -1.682942
```

The quantum means follow the Verlet orbit to ten digits, phase error included, so [Chapter 3](03-ode-integrators.md)'s error analysis transfers unchanged.

Ehrenfest's theorem explains why the match is exact here and not in general. The exact means obey `d⟨x⟩/dt = ⟨p⟩` and `d⟨p⟩/dt = −⟨V′(x)⟩`. For a quadratic potential `V′` is linear, so `⟨V′(x)⟩ = V′(⟨x⟩)` and the means follow a classical trajectory. The split operator inherits this: its half kicks and drift act on the means exactly as Verlet's act on `(x, p)`, so a classical Verlet integrator runs inside the quantum simulation. For an anharmonic potential `⟨V′(x)⟩` differs from `V′(⟨x⟩)` by terms that depend on the packet's width, and the correspondence becomes approximate, but the kick–drift structure remains.

#### Exercises

**Exercise 12.19.** Why does the unsymmetric product `e^{−iVΔt}e^{−iTΔt}` have a `Δt²` error term?

<details><summary>Answer</summary>

BCH gives `exp(−iΔtH − Δt²[V,T]/2 + …)`, so this Lie–Trotter product (Trotter 1959) is first order. Symmetry removes the term: `U_S(−Δt) = U_S(Δt)⁻¹` forces an odd logarithm.

</details>

**Exercise 12.20.** Verify `[T,[T,V]] = −p²` and `[V,[V,T]] = −x²` for the oscillator, and compare `ω̃ ≈ 1 + Δt²/24` with the exact Verlet frequency `arccos(1 − Δt²/2)/Δt` at `Δt = 0.1`.

<details><summary>Answer</summary>

`[p², x²] = −2i(xp + px)`, `[p², xp + px] = −4ip²`, `[x², xp + px] = 4ix²`. At `Δt = 0.1`, `arccos(0.995)/0.1 = 1.000417 = 1 + 0.01/24`; `√((1 + Δt²/6)(1 − Δt²/12))` gives `1.000416`, the difference being `O(Δt⁴)`.

</details>

**Exercise 12.21.** For `e^{−iTΔt/2}e^{−iVΔt}e^{−iTΔt/2}`, which classical integrator do the means follow?

<details><summary>Answer</summary>

Drift–kick–drift, position Verlet: still second order and unitary, with `T` and `V` exchanged in the error term.

</details>

## 12.4 Transmission Through a Barrier

We now compute what propagation should produce: the transmission of a rectangular barrier for plane waves, for wave packets, and for the lattice Hamiltonian `main.c` builds. Section 12.2.3 showed that transmission is a property of `H` alone, so none of this needs a time stepper; each step changes one ingredient, and the last one explains 0.457.

### 12.4.1 The Analytic Rectangular Barrier

A **stationary scattering state** at `E = k²/2` solves `Hψ = Eψ` with incident and reflected waves on the left and only a transmitted wave on the right. Its transmission `T(E)` is the squared modulus of the transmitted amplitude.

#### Matching at the Edges

Let `V = V₀` on `0 ≤ x ≤ w`, and `E < V₀`:

    x < 0:  e^{ikx} + r e^{−ikx},    0 ≤ x ≤ w:  a e^{κx} + b e^{−κx},  κ = √(2(V₀ − E)),    x > w:  t e^{ikx}.

Continuity of `ψ` and `ψ′` at both edges gives four equations. At `x = w` the two conditions fix `a` and `b` in terms of `t`; at `x = 0` they read `1 + r = a + b` and `ik(1 − r) = κ(a − b)`, and adding the first to the second divided by `ik` removes `r`. Eliminating `r, a, b` in this way yields

    t e^{ikw} = 1/[cosh κw + i(κ² − k²)/(2kκ) sinh κw],
    1/T = 1 + sinh²κw [1 + ((κ² − k²)/(2kκ))²] = 1 + (k² + κ²)² sinh²κw/(4k²κ²).

With `k² + κ² = 2V₀` and `4k²κ² = 16E(V₀ − E)`:

    E < V₀:  T = [1 + V₀² sinh²(κw)/(4E(V₀ − E))]⁻¹,
    E > V₀:  T = [1 + V₀² sin²(qw)/(4E(E − V₀))]⁻¹,   q = √(2(E − V₀)),
    E = V₀:  T = [1 + V₀w²/2]⁻¹.

The second line follows from `κ → iq`; the third is the common limit (Exercise 12.22). With `V₀ = k₀²/2` it is also `1/(1 + (k₀w/2)²)`, the form in DOCUMENTATION.md. Current conservation gives `R = 1 − T`.

Inside the barrier, for `E < V₀`, the solution is not a wave but a mix of growing and decaying exponentials, an **evanescent** wave. It is the continuum relative of the chain driven above its band in [§4.3.3](04-normal-modes.md#433-beyond-the-band-filters-and-the-density-of-states): no real wave number fitted the driving frequency, and the response decayed as `e^{−κj}`. Here no real wave number fits the energy, and `ψ` decays as `e^{−κx}`. In both cases a short enough stretch of forbidden medium lets something through. Optics knows the effect as *frustrated total internal reflection*: light totally reflected inside a glass prism leaks into a second prism brought within about a wavelength of the first.

**Example 12.15** (The rectangular barrier below, at and above V0).

```text
--- Example 12.15: The rectangular barrier below, at and above V0
V0 = 2, w = 1:
  E = 1.0   T = 0.210771
  E = 2.0   T = 0.500000
  E = 3.0   T = 0.754588
  limits: T(V0 - 1e-6) = 0.500000, T(V0 + 1e-6) = 0.500000, 1/(1 + V0 w^2/2) = 0.500000
  1/(1 + (k0 w/2)^2) at k0 = 2: 0.500000
```

At half the barrier height a fifth tunnels; at `E = V₀` exactly half; above the barrier a quarter is still *reflected*, equally non-classical. The plane-wave answer to `main.c`'s problem is 0.5, so 0.457 needs explaining.

#### Resonances above the Barrier

Above the barrier `T = 1` whenever `qw = nπ`: the barrier holds a whole number of half wavelengths and the reflections from its two edges cancel, as in an anti-reflective coating. The resonances are `E_n = V₀ + n²π²/(2w²)`. Away from them some reflection remains, because each edge is an abrupt change of wave number, and any abrupt change of medium reflects part of a wave, as a pulse on a rope partly bounces back where the rope is tied to a heavier one.

**Example 12.16** (Transmission resonances above the barrier).

```text
--- Example 12.16: Transmission resonances above the barrier
V0 = 2, w = 1: resonances at q w = n pi, E_n = V0 + n^2 pi^2/2
  n = 1: E = 6.9348, k = 3.7242, T = 1.000000000000
  n = 2: E = 21.7392, k = 6.5938, T = 1.000000000000
  between them, q w = 3pi/2: E = 13.1033, T = 0.993174
```

The barrier is transparent at `E = 6.93` and `21.74`, and between them reflects under 1%, because the prefactor `V₀²/(4E(E − V₀))` falls with `E`.

#### Exercises

**Exercise 12.22.** Derive the `E = V₀` limit of the barrier formula from either side.

<details><summary>Answer</summary>

As `E → V₀⁻`, `sinh²(κw) ≈ κ²w²` and `V₀ − E = κ²/2`, so `V₀² sinh²(κw)/(4E(V₀ − E)) → V₀²w²/(2E) = V₀w²/2`. From above, `sin²(qw) ≈ q²w²` gives the same. For `V₀ = 2`, `w = 1`, `T = 1/2`.

</details>

**Exercise 12.23.** For `κw ≫ 1`, show `T ≈ 16E(V₀ − E)/V₀² · e^{−2κw}` and compare with the exact value at `E = 1`, `V₀ = 2`, `w = 3`.

<details><summary>Answer</summary>

`sinh κw ≈ e^{κw}/2` and the 1 is negligible. Exact `T = 8.2560×10⁻⁴`, approximation `8.2594×10⁻⁴`: 0.04% apart. The exponential in `w` is why tunnelling microscopes are so distance-sensitive.

</details>

**Exercise 12.24.** Show that the current `j = Im(ψ*ψ′)` is constant in a stationary state and deduce `|r|² + |t|² = 1`.

<details><summary>Answer</summary>

`dj/dx = Im(ψ*ψ″) = Im(2(V − E)|ψ|²) = 0` for real `V`. On the left `j = k(1 − |r|²)`, on the right `j = k|t|²`.

</details>

### 12.4.2 Wave Packets as Broadband Probes

A packet contains a band of wave numbers, and each transmits with its own `T(k)`.

#### Packet Averaging

Far from the barrier the dynamics is free, so the barrier is a **linear, time-invariant, energy-conserving filter**: each component emerges with amplitude `t(k)φ₀(k)`, and `t(k)` is its transfer function. The transmitted probability is the weighted average

    T̄ = ∫ |φ₀(k)|² T(k) dk / ∫ |φ₀(k)|² dk,   |φ₀(k)|² ∝ exp(−2σ²(k − k₀)²).

For `σ = 2` the momentum spread is `σ_k = 1/(2σ) = 0.25`. Expanding `T(k)` to second order, `T̄ ≈ T(k₀) + ½T″(k₀)σ_k²`: if `T` is convex at `k₀`, the spread *raises* the average (Jensen's inequality).

The barrier works like a graphic equaliser applying its gain curve to each band of a recording: components never mix, because the dynamics is linear and the barrier changes no component's energy. `t(k)` plays the part of the chain's frequency response in [§4.3.3](04-normal-modes.md#433-beyond-the-band-filters-and-the-density-of-states). Jensen's inequality then has a plain reading: where the gain curve bends upward, what the packet's faster components gain outweighs what its slower ones lose.

**Example 12.17** (The packet average raises T).

```text
--- Example 12.17: The packet average raises T
k0 = 2, sigma = 2 (momentum spread 1/(2 sigma) = 0.25), V0 = 2, w = 1:
  T(k0)                     = 0.5000
  d^2T/dk^2 at k0           = 0.1306  (convex)
  T(k0) + T''(k0) var(k)/2  = 0.5041
  packet average <T>        = 0.5033
```

`T(k)` is convex at `k₀ = 2` and the average is 0.5033, *above* 0.5; the second-order estimate has the right sign and size. This corrects an explanation DOCUMENTATION.md once gave: the energy spread cannot produce 0.457, because it moves the answer the other way.

#### Spectral-Ratio System Identification

The filter picture gives more than an average. Since `|φ_T(k)|² = T(k)|φ₀(k)|²`, with `φ_T` the Fourier transform of the transmitted part, one run gives the whole curve:

    T(k) = |φ_T(k)|² / |φ₀(k)|².

Run until the packet has separated, zero everything left of the barrier, transform, and divide by the incident spectrum. This is **system identification with an impulse-like input**. It is reliable where `|φ₀(k)|²` is not tiny, roughly `|k − k₀| ≲ 3σ_k`. Acousticians measure a loudspeaker the same way: instead of sweeping a pure tone through the band, they play a short click containing every frequency at once and divide the spectrum of the recording by that of the click. The packet is the click and the barrier the loudspeaker; the method needs exactly the linearity and energy conservation of the previous topic.

**Example 12.18** (One run gives the whole T(k) curve). The split-operator method on `N = 2048` points, `h = 0.1`, grid points at half-integers so that exactly 10 cells (width 1.0) lie in the barrier; the packet starts at `x = −30` and runs to `t = 35`.

```text
--- Example 12.18: One run gives the whole T(k) curve
split-operator, N = 2048, h = 0.1, barrier width exactly 1, t = 35:
     k      T from spectrum   analytic T(k^2/2)
  1.6874     0.3290           0.3295
  1.8408     0.4085           0.4096
  1.9942     0.4948           0.4966
  2.1476     0.5846           0.5868
  2.3010     0.6730           0.6753
  total transmitted 0.5016 vs packet-averaged analytic 0.5033; max |T(k) dev| on [1.6, 2.4] = 0.0028
  k resolution 2 pi/L = 0.0307
```

One packet and one FFT give `T(E)` across the band to 0.3%. The residual is the barrier edge sampled at `h = 0.1` plus the slowest components still near the barrier at `t = 35`; both shrink with smaller `h` and longer runs. The `k` resolution `2π/L` is set by the box.

#### Exercises

**Exercise 12.25.** Use the spectral-ratio method to locate the first above-barrier resonance `qw = π` and compare with `E = V₀ + π²/2`.

<details><summary>Answer</summary>

The resonance is at `E ≈ 6.93` (`k ≈ 3.72`). Launch `k₀ ≈ 3.7` with `σ = 1`, so the packet covers `k` from about 2.7 to 4.7, in a large box. On the `N = 2048`, `h = 0.1` grid the ratio peaks at `k = 3.743` with `T = 1.000` (within `5×10⁻⁴`), within one `k` spacing (0.031) of 3.724.

</details>

**Exercise 12.26.** Will a packet with `σ = 1` at `k₀ = 2` have a larger or smaller averaged `T` than 0.5033? Compute it.

<details><summary>Answer</summary>

Larger: `σ_k = 0.5` quadruples the convexity correction estimate. The average is 0.5080, a smaller rise than four times 0.0033 because higher-order terms matter at this spread.

</details>

**Exercise 12.27.** Why does the spectral ratio become unreliable far from `k₀`, and how can its range be extended?

<details><summary>Answer</summary>

Numerator and denominator become tiny, so rounding, leftover reflected probability and aliasing are divided by a small number; at `|k − k₀| = 4σ_k` the weight is `e^{−8} ≈ 3×10⁻⁴` of its peak. A packet narrower in space has a broader spectrum; several runs with different `k₀` can be stitched together.

</details>

### 12.4.3 What the Course's 0.457 Is

Neither 0.5 nor 0.5033 matches 0.457. Since CN conserves the energy distribution, its result must equal the packet-averaged transmission of the Hamiltonian the program actually discretizes. The question is which Hamiltonian that is.

#### The Lattice Barrier

`main.c` sets `V = V₀` where `x >= 0 && x <= 1`. On `x_j = −40 + 0.1j` that selects `x = 0.0, 0.1, …, 1.0`: **11 grid points**, each representing a cell of width `h`, so the lattice barrier is `1.1` wide. This is the classic fencepost error, an off-by-one of the kind [the Introduction](00-introduction.md#why-this-discipline-matters) warns about: a fence of length 1 with posts every 0.1 has 11 posts but 10 gaps, and the inclusive test counts posts. The lattice particle also has dispersion `E = (1 − cos kh)/h²`. The clean way to include both is to solve the lattice scattering problem exactly. There `Hψ = Eψ` is the three-term recursion

    ψ_{j−1} = 2ψ_j − ψ_{j+1} + 2h²(V_j − E)ψ_j.

Put a pure outgoing wave `e^{iθj}`, `θ = kh`, on the right and run the recursion leftwards through the barrier. On the left, `ψ_j = A e^{iθj} + B e^{−iθj}`, and two consecutive values give `ψ_{a+1} − ψ_a e^{−iθ} = 2i sin θ · A e^{iθa}`. The group velocity is the same on both sides, so `T = 1/|A|²`. Starting on the transmitted side turns the problem into an initial-value problem: there only one wave, of known form, is present, while the reflected amplitude on the left is unknown. The recursion is the shooting of [§11.4.1](11-quantum-stationary.md#1141-shooting-with-bisection), run at a given scattering energy to read off amplitudes rather than at trial energies to hit a wall, and on the lattice it needs no matching at the edges. In `ch12.c` (as in `theory_examples.c`):

```c
    for (int j = b; j > a; j--) {
        double complex pm = 2.0 * pc - pn + 2 * h * h * (V[j] - E) * pc;   /* psi_{j-1} */
        pn = pc; pc = pm;
    }
    /* now pc = psi_a, pn = psi_{a+1}: decompose A e^{i th j} + B e^{-i th j} */
    double complex A = (pn - pc * cexp(-I * th)) / (cexp(I * th * a) * 2.0 * I * sin(th));
    return 1.0 / creal(A * conj(A));
```

**Example 12.19** (What main.c's 0.457 is).

```text
--- Example 12.19: What main.c's 0.457 is
main.c tunnelling setup: barrier occupies 11 grid points (width 1.1 on the lattice)
  plane wave at E = V0, w = 1:               T = 0.5000
  packet-averaged continuum T, w = 1.0:      0.5033
  packet-averaged continuum T, w = 1.1:      0.4618
  packet-averaged exact LATTICE T:           0.4573
  lattice T at k0 alone:                     0.4479
  Crank-Nicolson simulation (as in main.c):  0.4573
  |CN - lattice average| = 3e-07
```

Read from the top. The packet average raises 0.5 to 0.5033. The extra width lowers it to 0.4618. The lattice dispersion lowers it to 0.4573. CN reproduces that exact lattice value to `3×10⁻⁷`, as it must. (At `k₀` alone the lattice gives 0.4479; the packet average raises it, again by convexity.) So 0.457 is not a packet effect: it is the correct transmission of the 11-point lattice barrier, off from the intended continuum problem by `O(h)` because of the inclusive test.

#### Refining the Grid

The width error from the inclusive test is one cell, `h`: **first order**. The dispersion error is `O(h²k²)`: **second order**. Placing the edges between grid points, so exactly `w/h` points lie inside, removes the first and leaves the second. The orders differ because the errors differ in kind. Dispersion is a smooth error: every wave's energy is lowered by a relative `h²k²/12` (Exercise 12.2), wherever it is. The width error comes from a discontinuity: each edge falls on a grid point whose whole cell the inclusive test counts, adding half a cell at each end. Aligning the edges with cell boundaries removes it, and second order returns.

**Example 12.20** (Refining the grid).

```text
--- Example 12.20: Refining the grid
packet-averaged lattice T; continuum target 0.5033
  main.c's test x in [0,1] (points at x = j h):
      h       points  width    T        T - target
    0.1000     11    1.1000   0.4573   -0.0460
    0.0500     21    1.0500   0.4807   -0.0226
    0.0250     41    1.0250   0.4921   -0.0112
    0.0125     81    1.0125   0.4977   -0.0056
  barrier edges between grid points (width exactly 1):
      h       points  width    T        T - target
    0.0500     20    1.0000   0.5022   -0.001060
    0.0250     40    1.0000   0.5030   -0.000265
    0.0125     80    1.0000   0.5032   -0.000066
  error ratios on halving h: inclusive 2.03 2.01 2.01, exact width 4.00 4.00
```

With `main.c`'s test, halving `h` halves the error, still 1% at `h = 0.0125`. With the edges between points the error falls fourfold per halving, and Richardson extrapolation ([Chapter 1](01-floating-point.md)) would recover the continuum value. The general lesson: when a simulation disagrees with theory, first find the problem the code *actually* solves and compare with its exact answer; only the remainder is a property of the numerical method.

The chapter ends where [Chapter 3](03-ode-integrators.md#342-consequences-for-long-simulations) did. Verlet's long-run reliability came from a structure it shared with the exact flow, and its error took the benign form of a nearby exact problem. Here the structure is unitarity, and the errors are benign in the same way: CN solves the right energy problem with a slow clock, and the split operator solves a shadow Hamiltonian exactly. What remains is the Hamiltonian on the grid, and its exact answer is computable without any time stepping.

#### Exercises

**Exercise 12.28.** Move `main.c`'s barrier edges to half-grid points so that the lattice barrier is exactly 10 points wide at `h = 0.1`. What `T` do you predict before running it?

<details><summary>Answer</summary>

The width error disappears and only the dispersion at `kh = 0.2` remains, so `T` moves from 0.457 toward, but not to, the continuum 0.503. The packet-averaged lattice value is 0.4990 (0.4956 at `k₀` alone), and CN would reproduce it.

</details>

**Exercise 12.29.** Derive the three-term recursion, and explain why `T = 1/|A|²` needs no velocity factor here but would across a potential step.

<details><summary>Answer</summary>

Solve `−(ψ_{j+1} − 2ψ_j + ψ_{j−1})/(2h²) + V_jψ_j = Eψ_j` for `ψ_{j−1}`. Transmission is a ratio of currents, `|t|²v_out/v_in`; with `V = 0` on both sides the velocities `sin(kh)/h` cancel, across a step they do not.

</details>

**Exercise 12.30.** From the `w = 1.0` and `w = 1.1` averages of Example 12.19, estimate `dT̄/dw` and predict the error of `main.c`'s test at `h = 0.05`.

<details><summary>Answer</summary>

`dT̄/dw ≈ (0.4618 − 0.5033)/0.1 = −0.415`, so a width error of 0.05 gives `−0.0207`. The measured `−0.0226` also contains the dispersion error, about `−0.001` at this `h` (Example 12.20), and the curvature of `T̄(w)`.

</details>

## Further reading

- J. Crank and P. Nicolson, *A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type*, Proceedings of the Cambridge Philosophical Society, 1947.
- A. Goldberg, H. M. Schey and J. L. Schwartz, *Computer-generated motion pictures of one-dimensional quantum-mechanical transmission and reflection phenomena*, American Journal of Physics, 1967.
- G. Strang, *On the construction and comparison of difference schemes*, SIAM Journal on Numerical Analysis, 1968.
- H. F. Trotter, *On the product of semi-groups of operators*, Proceedings of the American Mathematical Society, 1959.
- M. D. Feit, J. A. Fleck and A. Steiger, *Solution of the Schrödinger equation by a spectral method*, Journal of Computational Physics, 1982.
- J. W. Cooley and J. W. Tukey, *An algorithm for the machine calculation of complex Fourier series*, Mathematics of Computation, 1965.
- P. B. Visscher, *A fast explicit algorithm for the time-dependent Schrödinger equation*, Computers in Physics, 1991.
- D. J. Tannor, *Introduction to Quantum Mechanics: A Time-Dependent Perspective*, University Science Books, 2007.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*, 2nd ed., Springer, 2006.
- D. J. Griffiths, *Introduction to Quantum Mechanics*, 2nd ed., Pearson Prentice Hall, 2005.
