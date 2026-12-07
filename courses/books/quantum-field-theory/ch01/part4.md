## 1.4 Why One Relativistic Particle Is Not Enough

Now the tools meet the problem. This sub chapter tries the most direct relativistic quantum theory of one particle, shows that it is either not a probability theory or not causal, computes how acausal it is, and ends with the way out.

### 1.4.1 The Square Root and Its Price

A relativistic particle has `E² = p² + m²`. There are two ways to make a one-particle quantum theory of this, and each has a defect.

#### Two Signs of Energy

Replacing `E → i∂_t` and `p → −i∇` gives the Klein–Gordon equation, `(∂_t² − ∇² + m²)φ = 0`. The advanced quantum mechanics book studied it as a wave equation (its §12.1) and found two problems. Its plane waves `e^{−i(Et − p·x)}` come with both `E = ±√(p² + m²)`, and a second-order equation needs both to fit general initial data. And its conserved density,

    ρ = (i/2m)(φ*∂_tφ − φ∂_tφ*),

equals `(E/m)|φ|²` for a plane wave, negative for negative energy (its §12.1.2). A density that can be negative is not a probability. It is a *charge* density, positive-energy solutions carrying one sign and negative-energy solutions the other, and that is exactly what the field theory of Chapter 3 delivers. For a single particle it makes no sense.

**Example 1.18** (Two signs of energy and of density). For `p = 0.75`, `m = 1`, the program evaluates `ρ` for the two plane waves with a central difference for `∂_t`:

@@EX 1.18@@

The densities are `±1.25` and the group velocities `dE/dp = ±0.6`. A negative density moving left is a current to the right: the first hint of an antiparticle. Exercise 1.19 shows that even positive energies alone do not give a positive density.

#### Keeping Only the Positive Root

The obvious repair keeps the positive root and writes a Schrödinger equation with the relativistic energy,

    i ∂_t ψ = √(−∇² + m²) ψ,    H = √(p² + m²).

It is first order in time, every energy is positive, and `|ψ|²` is a conserved probability. The trouble is in position space. An operator built from finitely many derivatives is *local*: `(∇²ψ)(x)` depends on `ψ` only near `x`. The square root is not. Its expansion `m + p²/2m − p⁴/8m³ + …` has derivatives of every order and converges only for `p < m`, so `(Hψ)(x)` depends on `ψ` everywhere, with a weight that falls off over the Compton wavelength `1/m`.

**Example 1.19** (The kernel of √(p² + m²)). Write `(Hψ)(x) = ∫d³y H(x − y)ψ(y)`. The kernel is the Fourier transform of `E_p`, which needs a regulator. §1.4.2 gives the transform of `e^{−εE_p}` in closed form, and differentiating in `ε` gives, for `r > 0`,

    H(r) = −m² K₂(mr)/(2π² r²),

with `K₂` a modified Bessel function. The program computes the transform of `E_p e^{−εE_p}` with the module's `radial_fourier_3d`, extrapolates to `ε = 0`, and compares with the closed form and its massless limit `−1/(π²r⁴)`:

@@EX 1.19@@

The kernel is nonzero at every distance. Beyond a Compton wavelength it decays exponentially (at `r = 5` it is 15 times below the massless power law), but it never vanishes. At `ε = 0.3` the transform matches the closed form to ten digits, and the extrapolation to `ε = 0` to `6 × 10⁻⁷`.

| Operator | Kernel away from `x = y` | Local? |
|---|---|---|
| multiplication by `V(x)` | 0 | yes |
| `−∇²/2m` (Schrödinger) | 0 (derivatives of `δ³`) | yes |
| `√(−∇² + m²)` | `−m²K₂(mr)/(2π²r²)` | no, range `1/m` |
| `√(−∇²)` (massless) | `−1/(π²r⁴)` | no, power law |

A local Hamiltonian is a game of telephone, each point talking only to its neighbours, so news spreads at a finite speed. A nonlocal one is a public-address system: every point hears every other at once, however faintly.

#### Exercises

**Exercise 1.18.** Use `K₂(z) ≈ 2/z²` for small `z` to show that the kernel tends to `−1/(π²r⁴)` as `m → 0`. Why must the massless kernel be a constant times `r⁻⁴`?

<details><summary>Answer</summary>

`m²K₂(mr) → 2/r²`, so the kernel tends to `−1/(π²r⁴)`. With `m = 0` the only scale is `r`; `H` has mass dimension 1 and `d³y` has −3, so `H(r)` has dimension 4, which is `r⁻⁴`. The program checks the limit at `m = 10⁻⁶`, `r = 50`.

</details>

**Exercise 1.19.** Superpose two *positive*-energy waves, `φ = a₁e^{−i(E₁t − p₁x)} + a₂e^{−i(E₂t − p₂x)}` with real `a₁, a₂ > 0`, and show that `ρ = [E₁a₁² + E₂a₂² + (E₁ + E₂)a₁a₂ cos Δ]/m`, with `Δ` the relative phase. Find its minimum for `m = 1`, `E₁ = 1` (`p₁ = 0`), `E₂ = 2` (`p₂ = √3`), `a₁ = 1.5`, `a₂ = 1`.

<details><summary>Answer</summary>

With `i∂_tφ = E₁a₁e₁ + E₂a₂e₂`, `ρ = Re(φ* i∂_tφ)/m`, and the cross terms give `(E₁ + E₂)a₁a₂ cos Δ`. The minimum, at `cos Δ = −1`, is `(a₁ − a₂)(E₁a₁ − E₂a₂)/m = 0.5 × (−0.5) = −0.25`, which the program finds on a grid. The density is negative where the waves are out of phase, although every component has positive energy.

</details>

### 1.4.2 A Particle Outside Its Light Cone

Release a particle with `H = √(p² + m²)` at the origin at `t = 0`. Causality requires the amplitude to find it at distance `r` at time `t < r` to vanish. It does not.

#### The Amplitude as a Momentum Integral

Inserting momentum states, `∫d³p/(2π)³ |p⟩⟨p| = 𝟙` with `⟨x|p⟩ = e^{ip·x}`, so `⟨p|q⟩ = (2π)³δ³(p − q)` (Chapter 3 switches to the invariant `2E_p(2π)³δ³(p − q)`), the amplitude is

    U(t, x) = ⟨x|e^{−iHt}|0⟩ = ∫ d³p/(2π)³ e^{ip·x − iE_p t},    E_p = √(p² + m²).

At `t = 0` it is `δ³(x)`: the particle starts exactly at the origin. Every localized state is a superposition of such states, so if `U` leaks out of the light cone, so does every state.

For a function of `|p|` alone the angular integral is done once and for all. With `p·x = pr cos θ`,

    ∫ d³p/(2π)³ e^{ip·x} f(|p|) = (1/(2π)²) ∫₀^∞ p² f(p) dp ∫₋₁¹ e^{ipru} du = (1/(2π²r)) ∫₀^∞ p sin(pr) f(p) dp.

The module's `radial_fourier_3d(f, r, pmax, panel, order)` does the last integral by Gauss–Legendre quadrature on panels:

```python
x, w = np.polynomial.legendre.leggauss(order)
edges = np.arange(0.0, pmax + panel, panel)
mid, half = 0.5 * (edges[1:] + edges[:-1]), 0.5 * np.diff(edges)
p = (mid[:, None] + half[:, None] * x[None, :]).ravel()
wt = (half[:, None] * w[None, :]).ravel()
return np.sum(wt * p * np.sin(p * r) * f(p)) / (2 * np.pi**2 * r)
```

Panels of width 0.25 with 20 nodes are generous here: at `r = 10` the phase `pr` changes by 2.5 across a panel, and a 20-point rule is exact for polynomials of degree 39. The computational-physics book compares Gauss–Legendre with other rules (its §5.3.2).

**Example 1.20** (Testing the radial Fourier integral). Before trusting the routine with an answer in question, test it on a known one. `f(p) = e^{−p²/2}` has the transform `(2π)^{−3/2}e^{−r²/2}`:

@@EX 1.20@@

All ten printed digits agree.

#### The Closed Form

With `f = e^{−iE_pt}`, the integrand `p sin(pr)e^{−iE_pt}` grows with `p`, and the integral converges only as a limit. The module inserts `e^{−εE_p}`, and since `e^{−iE_pt}e^{−εE_p} = e^{−iE_p(t − iε)}`, the regulated integral is the amplitude at the complex time `t − iε`. This is the first appearance of the *iε prescription*. Think of `ε` as a small friction that damps the high-energy modes and is removed at the end. Because `E_p > 0`, the factor decays for `Im t < 0`, so the amplitude is analytic in the lower half of the complex `t` plane. Chapter 4 builds the Feynman propagator on this choice of half-plane.

For the closed form, start from

    D(t, r) = ∫ d³p/((2π)³ 2E_p) e^{ip·x − iE_p t}.

The measure `d³p/(2E_p)` equals `d⁴p δ(p² − m²)θ(p⁰)`, so it is Lorentz invariant, and `D` depends only on `x·x` wherever `x` can be boosted to `t = 0`, that is, outside the light cone (Exercise 1.13). At `t = 0` a standard Bessel integral gives `D(0, r) = mK₁(mr)/(4π²r)`, and replacing `r` by the invariant `s = √(r² − t²)` gives, for `r > |t|`,

    D(t, r) = m K₁(ms)/(4π² s).

`K₁` and `K₂` decay as `K_ν(z) ≈ √(π/2z) e^{−z}` for large `z`. Chapter 4 meets `D` as the vacuum correlator of the free field. Its time derivative brings down `−iE_p`, which cancels the `1/(2E_p)`:

    ∂_t D = −(i/2) U,    so    U = 2i ∂_t D.

With `∂s/∂t = −t/s` and `d(K₁(ms)/s)/ds = −mK₂(ms)/s`, which follows from `d(K₁(z)/z)/dz = −K₂(z)/z`,

    ∂_t D = m² t K₂(ms)/(4π² s²),    U(t, r) = i m² t K₂(ms)/(2π² s²),    r > t.

The module evaluates the closed form as `qft.sqrt_hamiltonian_amplitude(t, r, m)` and the regulated integral as `qft.sqrt_hamiltonian_amplitude_numeric(t, r, m, eps)`, with the cutoff `pmax = 45/ε`, where `e^{−εE}` is below `e^{−45}`.

**Example 1.21** (The closed form, at complex time and by differentiation). The closed form is analytic, so it can be evaluated at `t = 1 − 0.3i`, where the regulated integral converges fast. The program compares the two there, and then checks `U = 2i∂_tD` at the real point `(1, 2)` by a central difference of `wightman_function`, the module's `D`:

@@EX 1.21@@

At complex time the methods agree to `4 × 10⁻¹⁸`, which confirms the continuation `t → t − iε`. The finite difference agrees to its own accuracy, about `10⁻⁸`. At real spacelike points `U` is purely imaginary, since `K₂` of a real argument is real.

#### How Large Is the Leak

At real time the regulator must go. The program integrates at `ε = 0.02`, `0.01` and `0.005` and fits a quadratic in `ε`, which gives `U₀ = (U(0.02) − 6U(0.01) + 8U(0.005))/3` (Exercise 1.21).

**Example 1.22** (The leak outside the light cone). With `m = t = 1`, the program evaluates `U` at `r = 2, 5, 10`, outside the light cone `r = 1`, compares with the closed form, with `e^{−ms}` and with the leading asymptotic form `im²t√(π/2ms)e^{−ms}/(2π²s²)`, and takes `t → 0`:

@@EX 1.22@@

Extrapolation and closed form agree to `10⁻⁵`. The amplitude falls like `e^{−ms}` times `s^{−5/2}`; the ratio to the leading form approaches 1 slowly, and at `r = 10` the next terms of `K₂`'s expansion, `1 + 15/(8z) + 105/(128z²) = 1.1967`, account for the `1.1964`. Ten Compton wavelengths out the amplitude is `1.16 × 10⁻⁸` in units of `m³`. Tiny, but the light cone should be a sharp boundary, and this amplitude crosses it. As `t → 0` it vanishes linearly, as `U(0, x) = δ³(x)` requires: the leak starts at once.

The result is general. Newton and Wigner (1949) found the natural position operator of a relativistic particle; its eigenstates have tails of size `1/m`. Hegerfeldt (1974) proved that any positive-energy state strictly localized in a bounded region at `t = 0` can be found arbitrarily far away at any later time. The reason is the analyticity above: a positive-energy amplitude is the boundary value of a function analytic for `Im t < 0`, and an analytic function that vanishes on an interval vanishes everywhere. So the amplitude at a distant point cannot stay zero and switch on when the light cone arrives. Positive energy and strict causality cannot both hold for a one-particle position.

#### Exercises

**Exercise 1.20.** Derive `U = 2i∂D/∂t` and the closed form of `U` from that of `D`. Show that `U → 0` for `r > 0` as `t → 0`, as `U(0, x) = δ³(x)` requires.

<details><summary>Answer</summary>

`∂D/∂t` brings down `−iE_p`, cancelling the `1/(2E_p)`, so `U = 2i∂_tD`. The chain rule gives `∂_tD = (m/4π²)(−mK₂/s)(−t/s) = m²tK₂(ms)/(4π²s²)`, which vanishes at `t = 0` for `r > 0`. Its slope there at `r = 2` is `K₂(2)/(8π²) = 3.2139 × 10⁻³`, as Example 1.22 found.

</details>

**Exercise 1.21.** Show that the quadratic through `(2h, U₁)`, `(h, U₂)`, `(h/2, U₃)` has the value `(U₁ − 6U₂ + 8U₃)/3` at 0, and give the order of the error.

<details><summary>Answer</summary>

The Lagrange weights at 0 are `(h · h/2)/(h · 3h/2) = 1/3`, `(2h · h/2)/(−h · h/2) = −2` and `(2h · h)/((3h/2)(h/2)) = 8/3`; they sum to 1 and cancel `ε` and `ε²`. Since `U(t − iε)` is analytic in `ε`, the error is of order `h³`.

</details>

**Exercise 1.22.** Compare `U(0.5, 2)` with `U(1, 2)`. Does the leak grow as the light cone approaches, and what happens as `t → r`?

<details><summary>Answer</summary>

`U(0.5, 2) = 1.8930 × 10⁻³ i` and `U(1, 2) = 6.5903 × 10⁻³ i`: it grows, through the factor `t` and because `s` shrinks. As `t → r`, `K₂(ms)/s² ≈ 2/(m²s⁴)` and `U ≈ it/(π²s⁴)` diverges on the cone.

</details>

### 1.4.3 Localization and the Way Out

A relativistic particle cannot be localized more sharply than its Compton wavelength without creating others. This section makes that estimate and shows what the field does instead.

#### Confining a Particle Below Its Compton Wavelength

Nonrelativistic intuition says a particle can be confined as tightly as we like, at the price of a large momentum spread. Relativity adds a threshold. Confining to `Δx` needs `Δp ≳ 1/(2Δx)`; below `Δx = 1/m`, `Δp` exceeds `m` and so does the energy spread. That is enough to create a particle–antiparticle pair, and a state localized this well is no longer a one-particle state.

Picture a ball bouncing in a room whose walls close in. The ball moves faster, and ordinarily it just bounces harder. In this room, once it is fast enough, each bounce can knock new balls loose. Squeeze far enough and "where is *the* ball?" has no answer, because there is no longer one ball.

**Example 1.23** (The energy cost of localization). The program gives the minimum `Δp = ħc/(2Δx)` for an electron confined to a Bohr radius, to its Compton wavelength and to 10 fm, with the kinetic energy `√(Δp² + m²) − m` at that momentum:

@@EX 1.23@@

In an atom, `Δp = αm_e/2` and the kinetic energy is a few eV. At the Compton wavelength `Δp = m/2` exactly, and the kinetic energy is 60 keV, an eighth of `m_e`. At 10 fm it is 9.4 MeV, nine times the pair threshold `2m_e = 1.022 MeV`: a box that small cannot hold "one electron". The advanced quantum mechanics book met the same scale in the Klein paradox, where a step higher than `2m` creates pairs (its §12.4.1).

A theory of relativistic quantum particles must therefore let particles be created and destroyed, and it must be local, so that microcausality can hold. A single-particle Hilbert space allows neither.

#### Correlations Without Influence

The way out is to make the field basic. A field operator `φ(x)` sits at each spacetime point, built so that

    [φ(x), φ(y)] = 0    for (x − y)² < 0,

and particles are its quanta (Chapter 3). The amplitude of §1.4.2 does not disappear. It survives as the vacuum correlator `D(x − y) = ⟨0|φ(x)φ(y)|0⟩`, the same `D`, which is the amplitude for a quantum created at `y` to be found at `x`, and it is nonzero at spacelike separation. But the commutator is

    ⟨0|[φ(x), φ(y)]|0⟩ = D(x − y) − D(y − x),

and at spacelike separation `D` depends only on `(x − y)²`, which is the same for `y − x` (Exercise 1.25). The two terms cancel. For a charged field the second term is an antiparticle propagating the other way, so the cancellation is between a particle going one way and an antiparticle going the other; Chapter 4 works it out.

This is the distinction of Example 1.16 again. In the Bell state Alice's and Bob's results are correlated, but Alice cannot change Bob's statistics. In the field's vacuum, `φ(x)` and `φ(y)` are correlated at spacelike separation, but they commute.

**Example 1.24** (Correlator against commutator at spacelike separation). The program evaluates `D` at the spacelike point `(t, r) = (0.5, 2)` with `wightman_function`. It then computes the regulated commutator by momentum integration with `pauli_jordan_numeric`, which integrates `−2i∫d³p/((2π)³2E_p) e^{ip·x} sin(E_pt)e^{−εE_p} = D(t − iε, r) − D(−t − iε, r)`, for four values of `ε`. Last, it evaluates the commutator inside the light cone with `pauli_jordan`:

@@EX 1.24@@

The correlator is `2.0 × 10⁻³`. The regulated commutator matches the closed-form difference at every `ε` and shrinks in proportion to `ε`, because `D` depends on `t` only through `t²`, and `(t − iε)²` and `(−t − iε)²` differ only by `−4itε`. As the regulator goes, the commutator vanishes exactly. Inside the light cone it does not, and need not: there one point can influence the other.

#### Particles as Quanta of a Mattress of Springs

What is a field, physically? The course's picture, developed in Chapter 2 and Chapter 3, is a mattress: a lattice of masses, each tied to its neighbours by springs and to the floor by a spring of its own. Its normal modes are plane waves of wavenumber `k`. On a one-dimensional lattice of spacing `a`, the neighbour springs give `(2/a)² sin²(ka/2)`, which tends to `k²` for long waves, and the floor springs give `m²`:

    ω_k² = m² + (2/a)² sin²(ka/2).

This is `qft.lattice_kg_dispersion(k, a, m)`; the computational-physics book diagonalizes such rings (its §4.3.1). Each mode is a harmonic oscillator with levels spaced by `ω_k` (the quantum mechanics book, §5.1.2). A mode in its `n`th level holds `n` quanta, each with momentum `k` and energy `ω_k ≈ √(k² + m²)`: the energy–momentum relation of a relativistic particle of mass `m`. That is what a particle is in field theory. Creating one raises a mode by one step, and nothing limits their number or stops it changing. The mattress is local, since each mass feels only its neighbours, and its quanta are relativistic particles.

**Example 1.25** (Quanta of a lattice of springs). The program compares the lattice dispersion at `a = 0.1` with `√(k² + m²)` from long waves to the zone edge `k = π/a`:

@@EX 1.25@@

For wavelengths much longer than the spacing the lattice quanta are relativistic particles to `2 × 10⁻⁵`. The error grows as `k⁴a²`, and at the zone edge, where neighbours move in opposite directions, the lattice gives `√(m² + 4/a²) = 20.02` against the continuum `31.43`. The limit `a → 0` pushes the edge to infinity. Chapter 2 writes down the field equation this lattice discretizes, and Chapter 3 quantizes it.

#### Exercises

**Exercise 1.23.** How large is the momentum spread of an electron confined to 1 fm, in MeV and in units of `m_e c`? What does it imply for the number of particles in the box? Repeat for a muon.

<details><summary>Answer</summary>

`Δp ≥ ħc/(2Δx) = 98.66 MeV/c ≈ 193 m_e c`, with kinetic energy 98.15 MeV, far above the pair threshold `2m_e`: the box holds an indefinite number of `e⁺e⁻` pairs. For the muon `Δp/(m_μc) = 0.934`; 1 fm is about half its Compton wavelength of 1.87 fm, so it is near its own threshold.

</details>

**Exercise 1.24.** Expand the lattice dispersion for `ka ≪ 1` and show that the relative error is `−k⁴a²/(24ω_k²)`. Evaluate it at `k = 0.5`, `a = 0.1`, `m = 1`.

<details><summary>Answer</summary>

`(2/a)² sin²(ka/2) = k² − k⁴a²/12 + …`, so `ω_lat ≈ ω(1 − k⁴a²/(24ω²))`. At `k = 0.5`: `0.0625 × 0.01/(24 × 1.25) = 2.083 × 10⁻⁵`, as Example 1.25 found.

</details>

**Exercise 1.25.** Show that for every spacelike `x` some proper orthochronous `Λ` gives `Λx = −x`, and that none does for timelike `x`. Why does this make `D(x) = D(−x)` at spacelike separation only?

<details><summary>Answer</summary>

Boost `x` to `(0, x′)` (Exercise 1.13), rotate by `π` about an axis perpendicular to `x′`, and undo the boost: the composite maps `x` to `−x`. For timelike `x` with `x⁰ > 0`, `−x` lies in the backward cone, which proper orthochronous maps never reach from the forward one (Exercise 1.7). `D` is invariant under these maps, so `D(x) = D(−x)` at spacelike `x`. Inside the cone `D(−x)` is the complex conjugate of `D(x)`, and the difference is the nonzero commutator of Example 1.24.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- T. D. Newton and E. P. Wigner, *Localized States for Elementary Systems*, Reviews of Modern Physics, 1949.
- G. C. Hegerfeldt, *Remark on causality and particle localization*, Physical Review D, 1974.
- E. P. Wigner, *On Unitary Representations of the Inhomogeneous Lorentz Group*, Annals of Mathematics, 1939.
- L. H. Thomas, *The Motion of the Spinning Electron*, Nature, 1926.
- H. Yukawa, *On the Interaction of Elementary Particles. I*, Proceedings of the Physico-Mathematical Society of Japan, 1935.
- E. H. Lieb and D. W. Robinson, *The finite group velocity of quantum spin systems*, Communications in Mathematical Physics, 1972.
