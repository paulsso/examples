## 2.2 The Schrödinger Equation

A wave function at one instant is not enough; physics must say how it changes. Newton's law takes a position and a velocity and returns an acceleration. Schrödinger's equation takes a wave function and returns its rate of change. Section 2.2.1 motivates the equation from the quantum relations of Chapter 1, Section 2.2.2 draws out the consequences of its linearity, and Section 2.2.3 separates it for time-independent potentials, which turns quantum dynamics into an eigenvalue problem.

### 2.2.1 From Plane Waves to a Wave Equation

Schrödinger (1926) did not derive his equation from anything more basic; no one can. It is the simplest equation consistent with what was known, and a century of tests support it.

#### Planck and de Broglie in One Wave

[Chapter 1](01-planck-and-photons.md#132-diffraction-and-the-matter-wave) put `E = ħω` and `p = ħk` into one plane wave, `ψ(x, t) = e^{i(kx − ωt)}`, and noted that it satisfies a wave equation. Here we take that equation seriously. On the plane wave, `iħ ∂ψ/∂t = ħωψ = Eψ` and `−iħ ∂ψ/∂x = ħkψ = pψ`: the derivatives act as multiplication by energy and momentum, the seed of the operators of Chapter 3. For a free particle `E = p²/(2m)`, and a second derivative brings down `p²`, so the plane wave satisfies

    iħ ∂ψ/∂t = −(ħ²/2m) ∂²ψ/∂x²

exactly when `ω(k) = ħk²/(2m)`, the free-particle *dispersion relation*. This is the free Schrödinger equation: one time derivative, two space derivatives, an asymmetry forced by `E ∝ p²`. A wave with `ω ∝ k²` is *dispersive*: different wavelengths travel at different speeds, so a packet changes shape as it goes (Sub chapter 2.3). Its crests move at the *phase velocity* `ω/k = p/(2m)`, and a packet at the *group velocity* `dω/dk = p/m`, the classical velocity. Nothing observable moves at the phase velocity.

**Example 2.7** (An electron of 1 eV as a plane wave, SI). Example 1.21 did this for 100 eV; at 1 eV the program computes `p = √(2mE)`, the wave number, wavelength and angular frequency, and the three velocities, the group velocity by differentiating `ω(k)` numerically:

@@2.7@@

The wavelength agrees with `de_broglie_wavelength`, and every quantity scales from Example 1.21 as `√E` or `E`. The frequency, `2.4 × 10¹⁴ Hz`, would be infrared light, but it is not observable: shifting the zero of energy (Example 2.8) changes it at will. The group velocity is the classical speed of a 1 eV electron, 593 km/s, and the crests drift at half of it.

#### Adding a Potential

With a potential, `E = p²/(2m) + V(x)`, and Schrödinger added `V` as a multiplication:

    iħ ∂ψ/∂t = −(ħ²/2m) ∂²ψ/∂x² + V(x, t)ψ ≡ Hψ.

The operator `H = −(ħ²/2m)∂²/∂x² + V(x)` is the *Hamiltonian*, mirroring the classical `p²/(2m) + V`: kinetic energy becomes a second derivative, potential energy a multiplication. This is the time-dependent Schrödinger equation, the central equation of the course. The recipe motivates it and no more, since a plane wave is not a solution when `V` varies; it earns its place by its predictions, from tunnelling (Chapter 6) to the hydrogen spectrum (Chapter 10).

A quick consistency check is a *constant* potential `V₀`, which classically exerts no force. If `ψ₀` solves the free equation, then `ψ_V = e^{−iV₀t/ħ}ψ₀` solves the equation with `V = V₀`: differentiating the extra factor produces exactly the extra term `V₀ψ_V`. A constant potential multiplies the state by a global phase.

**Example 2.8** (A constant potential only turns the phase). The program builds `fd_hamiltonian` (Section 2.4.2) on 599 points with `h = 0.1`, with `V = 0` and with `V = 0.7`, and evolves the same packet to `t = 2` with `evolve`, which diagonalizes `H` and applies `e^{−iHt/ħ}`:

@@2.8@@

The two states differ only by `e^{−iV₀t}`, and their densities agree to round-off. Only differences of potential, that is forces, are physical, as in classical mechanics. The absolute frequency `E/ħ` shifts with the zero of energy and is not measurable; the frequency *differences* of Section 2.2.3 are.

#### First Order in Time

The equation contains `∂ψ/∂t` and no higher time derivative. Given `ψ(x, 0)`, the right side gives the rate of change and the future follows: the wave function at one instant is the complete initial condition. Newton's `mẍ = F` needs both `x(0)` and `ẋ(0)`; a vibrating string needs both its shape and its velocity. Schrödinger's equation needs only the shape, but the shape is complex, and its phase carries what the classical velocity carries (Section 2.1.2). One complex function holds as much as two real ones.

The solution is `ψ(t) = U(t)ψ(0)` with `U(t) = e^{−iHt/ħ}`. Evolutions compose, `U(t₁)U(t₂) = U(t₁ + t₂)`, like successive rotations, and `U(−t)` undoes `U(t)`.

**Example 2.9** (The present fixes the future, and the past). The program evolves the standard packet to `t = 10`, where it is five times wider, and back again; checks composition; and repeats the round trip with the finite-difference `evolve`:

@@2.9@@

The spreading is completely undone. Nothing was lost, because the evolution itself is deterministic; probability enters only through the Born rule, when a measurement is made. Exercise 2.21 builds a packet "spread backward" and watches it focus.

#### Exercises

**Exercise 2.7.** Show that `e^{i(kx + ωt)}` with `ω = ħk²/(2m) > 0` does not satisfy the free Schrödinger equation, while `e^{−i(kx + ωt)}` does. Which way does the second move?

<details><summary>Answer</summary>

For `e^{i(kx + ωt)}`, `iħ∂_tψ = −ħωψ` while the right side is `(ħ²k²/2m)ψ`; they agree only if `ω < 0`. For `e^{−i(kx + ωt)}`, `iħ∂_tψ = ħωψ` and the right side is again `(ħ²k²/2m)ψ`, so it is a solution. Its phase is constant where `x = −(ω/k)t`: it moves in the `−x` direction, with momentum `−ħk`. Solutions always turn as `e^{−iEt/ħ}`; the direction of motion is set by the spatial phase gradient.

</details>

**Exercise 2.8.** Repeat Example 2.7 for a thermal neutron (mass `1.675 × 10⁻²⁷ kg`) of 0.025 eV: find `λ`, the group velocity and the phase velocity.

<details><summary>Answer</summary>

`p = √(2mE) = 3.66 × 10⁻²⁴ kg m/s`, so `λ = h/p = 0.1809 nm`, comparable to atomic spacings, which is why slow neutrons diffract from crystals. The group velocity is `p/m = 2187 m/s`, the phase velocity half of it, 1093 m/s.

</details>

**Exercise 2.9.** Show that `ψ_V = e^{−iV₀t/ħ}ψ₀` solves the equation with `H + V₀` if `ψ₀` solves it with `H`. Why does this fail for a potential `V(x)` that depends on position, and what is the physical difference?

<details><summary>Answer</summary>

`iħ∂_tψ_V = V₀ψ_V + e^{−iV₀t/ħ}Hψ₀ = (H + V₀)ψ_V`, because `H` commutes with the constant factor. With `e^{−iV(x)t/ħ}` the kinetic term differentiates the factor, and the phase gradient `−V′(x)t/ħ` grows in time. By Section 2.1.2 that is a momentum changing at the rate `−V′`: Newton's force. A non-uniform potential pushes; a uniform one does not.

</details>

### 2.2.2 Linearity and Superposition

The Schrödinger equation is *linear*: `ψ` appears only to the first power. If `ψ_a` and `ψ_b` are solutions, so is `aψ_a + bψ_b` for any complex `a` and `b`, and `U(t)(aψ_a + bψ_b) = aU(t)ψ_a + bU(t)ψ_b`: each part evolves as if the other were absent. Classical waves superpose the same way. What is new is that the superposition is the state of a *single* particle. A particle in `(ψ_a + ψ_b)/√2`, with `ψ_a` on the left and `ψ_b` on the right, is neither half here and half there nor secretly in one of the two; it is in a third state, which interference can reveal. (The program confirms that `free_evolve_fft` is linear to `10⁻¹³`.)

#### Two Packets Interfere

When superposed parts overlap, the density is not the sum of their densities:

    |(ψ_a + ψ_b)/√2|² = ½|ψ_a|² + ½|ψ_b|² + Re(ψ_a* ψ_b).

The cross term can double the density or cancel it. Send two identical packets towards each other with momenta `±ħk₀`. Where they overlap, `e^{ik₀x}` and `e^{−ik₀x}` combine into a standing wave `2cos(k₀x)`, whose square has zeros spaced `π/k₀` apart, half the de Broglie wavelength. This is the double-slit pattern of [§1.4.1](01-planck-and-photons.md#141-the-two-slit-pattern) in one dimension: there the two waves meet at a small angle, here head on.

**Example 2.10** (Two packets interfere). Packets with `σ₀ = 1` and `k₀ = ±4` start at `x = ∓10` and meet at `x = 0` at `t = 2.5`. The program locates the dark and bright fringes:

@@2.10@@

At the centre the density is exactly twice the sum of the two densities. The dark fringes are exact zeros at `x = (n + ½)π/k₀`, spaced `π/k₀ = 0.785398`. The bright fringes sit at 0.7761 rather than 0.7854, because the density is `cos²(k₀x)` times an envelope falling away from the centre, and the product peaks slightly inward. Zeros are robust against a smooth envelope; peaks are not, which is why careful fringe measurements locate the dark lines.

By `t = 5` the packets have passed through each other unchanged and the probability is split evenly. The norm stays one throughout: interference moves probability around but never creates or destroys it.

#### Why the i

Remove the `i` from the Schrödinger equation and it becomes `∂ψ/∂t = (ħ/2m)∂²ψ/∂x²`, the *heat* or diffusion equation, which describes ink spreading in water. It also spreads a Gaussian; what does the `i` add?

In Fourier space the answer is immediate. Over a time `t`, a plane wave `e^{ikx}` is multiplied by `e^{−iħk²t/(2m)}` under the Schrödinger equation and by `e^{−ħk²t/(2m)}` under the heat equation. The first has modulus one: each component only turns. The second is real and less than one: each component decays, short wavelengths fastest. The heat equation smooths and forgets; the Schrödinger equation forgets nothing, as Example 2.9 showed.

**Example 2.11** (Why the i: Schrödinger against the heat equation). The program evolves the standard Gaussian, at rest and with `k₀ = 2`, to `t = 2` under both equations (`ħ = m = 1`), each by multiplying the Fourier components by its factor:

@@2.11@@

The Schrödinger norm stays one. The heat-equation norm falls to `1/√2` for the packet at rest and to 1.3% for the moving one: diffusion kills the large wave numbers that carry the motion. The closed form is derived in Exercise 2.12. The `i` turns damping into oscillation, and it is why the solutions are complex: a real state of the heat equation stays real, while a real state of the Schrödinger equation at once acquires the complex chirp of Section 2.3.2.

#### Exercises

**Exercise 2.10.** Suppose the equation had an extra term `g|ψ|²ψ` (such equations describe Bose–Einstein condensates, approximately). Show that superposition fails. Is the norm still constant?

<details><summary>Answer</summary>

For `ψ_a + ψ_b` the extra term `g|ψ_a + ψ_b|²(ψ_a + ψ_b)` contains cross terms like `g|ψ_a|²ψ_b` that the separate equations lack, so the sum is not a solution. The norm is still conserved for real `g`: `g|ψ|²` acts as a real potential, and the derivation of Section 2.4.1 goes through. Linearity and conservation of probability are separate properties.

</details>

**Exercise 2.11.** Predict the dark-fringe spacing in Example 2.10 for `k₀ = ±2`. Would more or fewer fringes be visible?

<details><summary>Answer</summary>

`π/k₀ = π/2 = 1.5708`, twice as wide. The overlap region, a few `σ(t)` wide, is about the same, so fewer fringes fit. For `k₀ ≲ 1/σ₀` the fringes would be no finer than the envelope.

</details>

**Exercise 2.12.** Derive the heat-equation norm of Example 2.11, using `|ψ̃(k)|² ∝ exp(−2σ₀²(k − k₀)²)` (Section 2.3.1) and the factor `e^{−k²t}` the heat equation applies to `|ψ̃|²` (`ħ = m = 1`).

<details><summary>Answer</summary>

The norm is `∫e^{−2σ₀²(k−k₀)² − k²t} dk / ∫e^{−2σ₀²(k−k₀)²} dk`. Completing the square, the exponent is `−(2σ₀² + t)(k − k₁)² − 2σ₀²k₀²t/(2σ₀² + t)`, so the ratio is `√(2σ₀²/(2σ₀² + t)) exp(−2σ₀²k₀²t/(2σ₀² + t))`. For `σ₀ = 1`, `t = 2`: `0.70710678` at `k₀ = 0` and `0.70710678 e^{−4} = 0.01295111` at `k₀ = 2`.

</details>

### 2.2.3 Stationary States

Most potentials of interest, the box, the oscillator, the atom, do not change with time. Then the Schrödinger equation separates into a time part, solved once and for all, and a space part that is an eigenvalue problem. This is the workhorse of the subject.

#### Separation of Variables

Try `ψ(x, t) = φ(x)T(t)`. Substituting and dividing by `φT` gives `iħT′/T = (Hφ)/φ`. The left side depends only on `t`, the right only on `x`, so both equal a constant `E`. Then `T = e^{−iEt/ħ}`, and

    Hφ = Eφ,    i.e.   −(ħ²/2m) φ″(x) + V(x)φ(x) = Eφ(x),

the *time-independent Schrödinger equation*, an eigenvalue equation for the energy `E`. Boundary conditions allow only certain `E`; Chapters 4 and 5 find them.

A solution `φ(x)e^{−iEt/ħ}` is a *stationary state*. Its density `|φ|²` does not depend on time, because the time factor is a global phase: every arrow turns at the same rate `E/ħ`, like clocks all set going together. An atom in a stationary state therefore does not radiate, which removes the classical puzzle of why orbiting electrons do not spiral into the nucleus.

**Example 2.12** (A stationary state only turns its phase). The box `[0, 1]` (`ħ = m = 1`) is discretized by `fd_hamiltonian` on 399 points, and `eigenstates` returns its lowest eigenvector `φ₁`. The program evolves `φ₁` to `t = 0.3` and projects back onto `φ₁`:

@@2.12@@

The density is unchanged to round-off, and the overlap `∫φ₁*ψ(t) dx` has modulus 1 and phase exactly `−E₁t`. The grid energy is the exact matrix eigenvalue `(1 − cos πh)/h²`, slightly below the continuum `π²/2`; the computational-physics book, §11.2, explains this lattice error, and Section 2.4.2 meets its time-dependent version.

#### Expanding in Eigenstates

Motion appears when stationary states are superposed. The eigenfunctions `φ_n` of a Hermitian `H` are orthonormal, `∫φ_m*φ_n dx = δ_mn`, and complete: any normalizable `ψ(x, 0) = Σ c_n φ_n(x)`, with

    c_n = ∫ φ_n*(x) ψ(x, 0) dx.

By linearity each term evolves with its own phase:

    ψ(x, t) = Σ_n c_n φ_n(x) e^{−iE_n t/ħ}.

Diagonalize `H` once, then turn each coefficient: the module's `evolve` does exactly that with a matrix:

```python
def evolve(hamiltonian, psi0, t, hbar=1.0):
    w, v = linalg.eigh(hamiltonian)
    return v @ (np.exp(-1j * w * t / hbar) * (v.conj().T @ psi0))
```

Read right to left: `v.conj().T @ psi0` computes the `c_n`, the exponential turns them, and `v @` sums the series. In a piano chord each string likewise vibrates at its own frequency, and the `c_n` say how hard each key was struck. The probabilities `|c_n|²` of measuring `E_n` add to one and never change.

**Example 2.13** (Expanding a parabola in box states). In the box `[0, 1]` take `ψ(x, 0) = √30 x(1 − x)`, normalized and vanishing at the walls. In `φ_n = √2 sin(nπx)` its coefficients are `c_n = 8√15/(nπ)³` for odd `n` and zero for even `n` (the parabola is symmetric about the centre; the even states are antisymmetric). The program computes them by quadrature and sums the probabilities and the mean energy `Σ|c_n|²E_n`, `E_n = n²π²/2`:

@@2.13@@

The parabola is 99.86% ground state, and the probabilities sum to one. The mean energy converges to 5, the direct value `∫ψ*(−ψ″/2) dx = ½ · 2√30 · √30 · ∫x(1 − x) dx = 5`, but more slowly, because its terms fall only like `1/n⁴`. What feeds the high states is the walls: every sine has zero curvature there, while the parabola's curvature `−2√30` does not vanish, and only a long tail of short sines can build that up.

#### Bohr Frequencies

Any observable built from `|ψ|²`, such as `⟨x⟩(t)`, contains products `c_m*c_n φ_m*φ_n e^{i(E_m − E_n)t/ħ}`. The diagonal terms are constant; the others oscillate at the *Bohr frequencies*

    ω_mn = (E_m − E_n)/ħ.

Observables oscillate at energy *differences*, never at the energies themselves, consistent with Example 2.8's arbitrary zero of energy. It is also how atoms emit light: Bohr postulated in 1913 that the emitted frequency is `(E_m − E_n)/h`, and here it appears as the frequency at which the charge distribution of a two-state superposition oscillates.

**Example 2.14** (Bohr frequencies: a sloshing particle). The state `(φ₁ + φ₂)/√2` of Example 2.5 (`α = 0`) is evolved with the finite-difference Hamiltonian on 999 points and compared with `⟨x⟩ = ½ + x₁₂ cos(ωt)`, `ω = (E₂ − E₁)/ħ = 3π²/2`, at quarter periods:

@@2.14@@

The particle starts on the left, crosses the centre at a quarter period, reaches the right at half a period, and returns. In the language of Example 2.5, evolution turns the relative phase, `α(t) = α(0) − ωt`, while the common global phase drops out. The `10⁻⁵`-level differences come from the lattice energies, which shift `ω` slightly.

#### Exercises

**Exercise 2.13.** In an infinite well `[0, L]` with eigenstates `φ_n = √(2/L) sin(nπx/L)`, take `ψ(x, 0) = (φ₁ + e^{iα}φ₂)/√2`. Show that

    ⟨x⟩(t) = L/2 − (16L/(9π²)) cos(ωt − α),   ω = 3π²ħ/(2mL²).

Which part of the answer does `α` change, and which does a global phase change?

<details><summary>Answer</summary>

`|ψ|² = ½(φ₁² + φ₂² + 2φ₁φ₂ cos(ωt − α))` with `ω = (E₂ − E₁)/ħ`, `E_n = n²π²ħ²/(2mL²)`, so `ω = 3π²ħ/(2mL²) = 14.8044 ħ/(mL²)`. Each `φ_n²` gives `L/2`. For the cross term, `2 sin a sin b = cos(a − b) − cos(a + b)` gives `x₁₂ = (1/L)∫₀^L x[cos(πx/L) − cos(3πx/L)] dx`, and `∫₀^L x cos(nπx/L) dx = (L/(nπ))²((−1)ⁿ − 1)`, which is `−2L²/(nπ)²` for odd `n`. Hence `x₁₂ = −2L/π² + 2L/(9π²) = −16L/(9π²) = −0.180127 L`. The relative phase `α` shifts the oscillation in time; a global phase changes nothing.

</details>

**Exercise 2.14.** Show that `|c_n(t)|²` and `⟨E⟩ = Σ|c_n|²E_n` do not depend on time for any time-independent `V`.

<details><summary>Answer</summary>

`c_n(t) = c_n e^{−iE_n t/ħ}` has modulus `|c_n|`, so every probability, and any sum of them, is constant. Energy is conserved in the strong sense that the whole distribution of energy outcomes is frozen.

</details>

**Exercise 2.15.** Repeat Exercise 2.13 for `(φ₁ + φ₃)/√2`. What is the Bohr frequency? Does `⟨x⟩` oscillate? Does the density?

<details><summary>Answer</summary>

`ω₃₁ = (9 − 1)π²ħ/(2mL²) = 4π² = 39.4784` in units `ħ/(mL²)`. But `x₁₃ = 0`: both states are symmetric about `L/2`, so `⟨x⟩ = L/2` for all `t`. The density still oscillates, breathing symmetrically about the centre at `ω₃₁`, which `⟨(x − L/2)²⟩` would show. A constant `⟨x⟩` does not mean nothing moves.

</details>

