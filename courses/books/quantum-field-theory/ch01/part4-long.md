## 1.4 Why One Relativistic Particle Is Not Enough

Now the tools meet the problem. This sub chapter tries the most direct relativistic quantum theory of one particle, shows that it is either inconsistent as a probability theory or acausal, and computes how acausal. It ends with the way out: the field.

### 1.4.1 The Square Root and Its Price

A relativistic particle has `E² = p² + m²`. There are two ways to turn this into a quantum theory of one particle, and each has a defect.

#### Two Signs of Energy

The first way squares nothing away. Replace `E → i∂_t` and `p → −i∇` in `E² = p² + m²` to get the Klein–Gordon equation,

    (∂_t² − ∇² + m²) φ = 0.

The advanced quantum mechanics book studied it as a wave equation (its §12.1.1) and found two problems. It has plane-wave solutions `e^{−i(Et − p·x)}` with both `E = +√(p² + m²)` and `E = −√(p² + m²)`, and a second-order equation needs both to describe general initial data. And its conserved density,

    ρ = (i/2m)(φ*∂_tφ − φ∂_tφ*),

equals `(E/m)|φ|²` for a plane wave, which is negative for the negative-energy solutions (its §12.1.2). A density that can be negative is not a probability. It turned out to be a *charge* density, with positive-energy solutions carrying one sign of charge and negative-energy solutions the other. That reading is exactly what the field theory of Chapter 3 delivers, but it makes no sense for a single particle.

**Example 1.21** (Two signs of energy and of density). For `p = 0.75` and `m = 1` the program evaluates `ρ` for the two plane waves at the origin, using a central difference for `∂_t`:

@@EX 1.21@@

The two waves have densities `±1.25` and group velocities `dE/dp = ±0.6`. A negative density moving to the left carries current to the right, the first hint of an antiparticle moving forwards, as the advanced quantum mechanics book put it. A one-particle interpretation cannot accommodate the second line.

#### Keeping Only the Positive Root

The second way is the obvious repair. Keep only the positive root and write a Schrödinger equation with the relativistic energy,

    i ∂_t ψ = √(−∇² + m²) ψ,    H = √(p² + m²).

The equation is first order in time, every energy is positive, and `|ψ|²` is a perfectly good probability density, conserved because `H` is Hermitian. In momentum space `H` is just multiplication by `E_p`. The trouble is in position space. Every operator built from finitely many derivatives is *local*: `(∇²ψ)(x)` depends only on `ψ` in an arbitrarily small neighbourhood of `x`. The square root of an operator is not built from finitely many derivatives. Expanding `√(p² + m²) = m + p²/2m − p⁴/8m³ + …` gives derivatives of every order, and the series converges only for `p < m`. So `(Hψ)(x)` depends on `ψ` at all points, with a weight that falls off over a distance of `1/m`, the Compton wavelength.

**Example 1.22** (The kernel of √(p² + m²)). Write `(Hψ)(x) = ∫d³y H(x − y)ψ(y)`. The kernel is the Fourier transform of `E_p`, which needs a regulator to converge. Section 1.4.2 shows that `∫d³p/(2π)³ e^{ip·x}e^{−εE_p}` has a closed form in terms of the Bessel function `K₂`, and differentiating it in `ε` gives, for `r = |x| > 0`,

    H(r) = −m² K₂(mr)/(2π² r²).

The program computes the regulated transform `∫d³p/(2π)³ e^{ip·x} E_p e^{−εE_p}` with the module's `radial_fourier_3d`, extrapolates `ε → 0`, and compares with the closed form and with its massless limit `−1/(π²r⁴)`:

@@EX 1.22@@

The kernel is nonzero at every distance. It is negative, so `H` couples each point to every other point. Beyond a Compton wavelength it decays exponentially (at `r = 5` it is already 15 times smaller than the massless power law), but it never vanishes. At finite `ε = 0.3` the numerical transform agrees with the closed form to all ten printed digits, and the extrapolation to `ε → 0` agrees to `6 × 10⁻⁷`.

The comparison with the familiar operators is worth a small table:

| Operator | Kernel away from `x = y` | Local? |
|---|---|---|
| multiplication by `V(x)` | 0 | yes |
| `−∇²/2m` (Schrödinger) | 0 (derivatives of `δ³`) | yes |
| `√(−∇² + m²)` | `−m²K₂(mr)/(2π²r²)` | no, range `1/m` |
| `√(−∇²)` (massless) | `−1/(π²r⁴)` | no, power law |

A local Hamiltonian is like a game of telephone: each person talks only to their neighbours, so news spreads at a finite speed set by the couplings. A nonlocal Hamiltonian is like a public-address system: every point hears every other point at once, even if faintly. The next section measures how much this matters.

#### Exercises

**Exercise 1.21.** Use `K₂(z) ≈ 2/z²` for small `z` to show that the kernel `−m²K₂(mr)/(2π²r²)` tends to `−1/(π²r⁴)` as `m → 0`, and check the scaling dimension: why must the massless kernel be a constant times `r⁻⁴`?

<details><summary>Answer</summary>

`m²K₂(mr) → m² · 2/(mr)² = 2/r²`, so the kernel tends to `−2/(2π²r⁴) = −1/(π²r⁴)`. With `m = 0` the only scale is `r`. `H` has mass dimension 1 and `d³y` has −3, so `H(r)` has dimension 4, which is `r⁻⁴`. The program checks the limit at `m = 10⁻⁶`, `r = 50`.

</details>

**Exercise 1.22.** Negative energies are not the only problem with the Klein–Gordon density. Superpose two *positive*-energy plane waves, `φ = a₁e^{−i(E₁t − p₁x)} + a₂e^{−i(E₂t − p₂x)}` with real `a₁, a₂ > 0`, and show that

    ρ = (1/m)[E₁a₁² + E₂a₂² + (E₁ + E₂)a₁a₂ cos Δ],

where `Δ` is the relative phase. Find its minimum over `Δ`, and evaluate it for `m = 1`, `E₁ = 1` (`p₁ = 0`), `E₂ = 2` (`p₂ = √3`), `a₁ = 1.5`, `a₂ = 1`.

<details><summary>Answer</summary>

With `i∂_tφ = E₁a₁e₁ + E₂a₂e₂`, the density is `ρ = Re(φ* i∂_tφ)/m`, and the cross terms give `(E₁ + E₂)a₁a₂ cos Δ`. The minimum, at `cos Δ = −1`, is `(E₁a₁² + E₂a₂² − (E₁ + E₂)a₁a₂)/m = (a₁ − a₂)(E₁a₁ − E₂a₂)/m`. For the numbers given, `0.5 × (1.5 − 2) = −0.25`: the density is negative at the points where `Δ = π`, although every component has positive energy. The total charge `∫ρ` is still positive, but `ρ` is not a probability density even within the positive-energy sector.

</details>

### 1.4.2 A Particle Outside Its Light Cone

Release a particle with `H = √(p² + m²)` at the origin at `t = 0`, and ask for the amplitude to find it at a distance `r` a time `t` later. Causality requires the amplitude to vanish for `r > t`. It does not.

#### The Amplitude as a Momentum Integral

The amplitude is

    U(t, x) = ⟨x|e^{−iHt}|0⟩ = ∫ d³p/(2π)³ e^{ip·x − iE_p t},    E_p = √(p² + m²).

To get the integral, insert a complete set of momentum states, `∫d³p/(2π)³ |p⟩⟨p| = 𝟙`, with `⟨x|p⟩ = e^{ip·x}`. At `t = 0` the integral is `δ³(x)`: the particle starts exactly at the origin. A position eigenstate is an idealization, but every localized state is a superposition of them, so if `U` leaks outside the light cone, so does every state.

For a function of `|p|` alone, the angular integral can be done once and for all. With `p·x = pr cos θ`,

    ∫ d³p/(2π)³ e^{ip·x} f(|p|) = (1/(2π)²) ∫₀^∞ p² f(p) dp ∫₋₁¹ e^{ipru} du = (1/(2π²r)) ∫₀^∞ p sin(pr) f(p) dp.

This is the module's `radial_fourier_3d(f, r, pmax, panel, order)`, which integrates the last form by Gauss–Legendre quadrature on panels of width `panel` up to `pmax`:

```python
x, w = np.polynomial.legendre.leggauss(order)
edges = np.arange(0.0, pmax + panel, panel)
mid, half = 0.5 * (edges[1:] + edges[:-1]), 0.5 * np.diff(edges)
p = (mid[:, None] + half[:, None] * x[None, :]).ravel()
wt = (half[:, None] * w[None, :]).ravel()
return np.sum(wt * p * np.sin(p * r) * f(p)) / (2 * np.pi**2 * r)
```

Panels of width 0.25 with 20 nodes each are generous for the distances used here: at `r = 10` the phase `pr` changes by 2.5 across a panel, and a 20-point rule is exact for polynomials of degree 39. The computational-physics book compares Gauss–Legendre with other rules (its §5.3.2).

**Example 1.23** (Testing the radial Fourier integral). Before trusting the routine with an integral whose answer is in question, test it on one whose answer is known. The Gaussian `f(p) = e^{−p²/2}` has the transform `(2π)^{−3/2} e^{−r²/2}`:

@@EX 1.23@@

All ten printed digits agree. The routine is ready for the real problem.

#### The Closed Form

With `f(p) = e^{−iE_p t}` the integrand `p sin(pr) e^{−iE_p t}` has modulus `|p sin(pr)|`, which grows with `p`. The integral does not converge in the ordinary sense; it exists only as a limit. The program inserts a factor `e^{−εE_p}` with small `ε > 0`. Since `e^{−iE_p t}e^{−εE_p} = e^{−iE_p(t − iε)}`, the regulated integral is the amplitude at the complex time `t − iε`. This is the first appearance of the *iε prescription*. Think of `ε` as a small friction: it damps the high-energy modes, makes the integral converge, and is removed at the end. Because `E_p > 0`, the factor `e^{−iE_p(t − iε)}` decays when `t` has a negative imaginary part, so the amplitude is an analytic function of `t` in the lower half of the complex plane. Chapter 4 makes this choice of half-plane the definition of the Feynman propagator.

For the closed form, it helps to start from a related integral,

    D(t, r) = ∫ d³p/((2π)³ 2E_p) e^{ip·x − iE_p t}.

The measure `d³p/(2E_p)` is Lorentz invariant: it equals `d⁴p δ(p² − m²)θ(p⁰)`, the four-dimensional volume element restricted to the forward mass shell. So `D` is a function of the invariant `x·x = t² − r²` alone, at least outside the light cone, where every point can be boosted to `t = 0` (Exercise 1.15). At `t = 0` a standard Bessel-function integral gives `D(0, r) = mK₁(mr)/(4π²r)`, and replacing `r` by the invariant `s = √(r² − t²)` gives, for `r > |t|`,

    D(t, r) = m K₁(ms)/(4π² s).

Here `K₁` and `K₂` are modified Bessel functions of the second kind, which decay as `K_ν(z) ≈ √(π/2z) e^{−z}` for large `z`. Chapter 4 meets `D` again as the vacuum correlator of the free field.

Now the time derivative of `D` brings down `−iE_p`, which cancels the `1/(2E_p)`:

    ∂_t D = −(i/2) ∫ d³p/(2π)³ e^{ip·x − iE_p t} = −(i/2) U,    so    U = 2i ∂_t D.

With `∂s/∂t = −t/s` and the Bessel identity `d(K₁(z)/z)/dz = −K₂(z)/z`, which gives `d(K₁(ms)/s)/ds = −mK₂(ms)/s`,

    ∂_t D = m² t K₂(ms)/(4π² s²),    U(t, r) = i m² t K₂(ms)/(2π² s²),    r > t.

The module evaluates this as `qft.sqrt_hamiltonian_amplitude(t, r, m)`, and evaluates the regulated momentum integral as `qft.sqrt_hamiltonian_amplitude_numeric(t, r, m, eps)`:

```python
def sqrt_hamiltonian_amplitude_numeric(t, r, m, eps):
    f = lambda p: np.exp(-(eps + 1j * t) * np.sqrt(p**2 + m**2))
    return radial_fourier_3d(f, r, pmax=45.0 / eps)
```

The cutoff `45/ε` is where `e^{−εE}` has fallen below `e^{−45} ≈ 3 × 10⁻²⁰`.

**Example 1.24** (The closed form, at complex time and by differentiation). Because the closed form is analytic, it can be evaluated at the complex time `1 − 0.3i`, where the regulated integral converges fast. The program compares the two there. It then checks `U = 2i∂_tD` at the real point `(t, r) = (1, 2)` by a central difference of the module's `wightman_function`, which implements `D`:

@@EX 1.24@@

At complex time the two methods agree to `4 × 10⁻¹⁸`, far below the size of the amplitude, so the continuation `t → t − iε` that the regulator performs is confirmed directly. The finite difference agrees with the closed form to the `10⁻⁸` accuracy of a step of `10⁻⁴`. At real spacelike points the amplitude is purely imaginary, since `K₂` of a real argument is real.

#### How Large Is the Leak

At real time the regulator must be removed. The program computes the regulated integral at `ε = 0.02`, `0.01` and `0.005`, and extrapolates to `ε = 0` by fitting a quadratic in `ε` through the three values, which gives `U₀ = (U(0.02) − 6U(0.01) + 8U(0.005))/3` (Exercise 1.24).

**Example 1.25** (The leak outside the light cone). With `m = 1` and `t = 1` (in units of `1/m`), the program evaluates `U` at `r = 2, 5` and 10, all outside the light cone `r = 1`. It compares the extrapolated integral with the closed form, with `e^{−ms}`, and with the leading asymptotic form `i m² t √(π/2ms) e^{−ms}/(2π²s²)`. It also shows that `U` vanishes as `t → 0`:

@@EX 1.25@@

The extrapolated integral and the closed form agree to `10⁻⁵`. The amplitude is purely imaginary and falls like `e^{−ms}` times the power `s^{−5/2}`. The ratio to the leading asymptotic form approaches 1 slowly, and at `r = 10` it is explained by the next terms of the large-`z` expansion of `K₂`, `1 + 15/(8z) + 105/(128z²) = 1.1967` against `1.1964`. Ten Compton wavelengths out, the amplitude is `1.16 × 10⁻⁸` in units of `m³`. That is small, and it would be absurd to look for it in an experiment. But the light cone should be a sharp boundary, and this amplitude crosses it. As `t → 0` it vanishes linearly in `t`, as it must, since `U(0, x) = δ³(x)` is zero away from the origin. The leak starts at once.

The result is not special to position eigenstates or to the particular integral. Newton and Wigner (1949) asked what the natural position operator for a relativistic particle is, and found that its eigenstates are not `δ`-functions in the relativistic sense: they have tails of size `1/m`. Hegerfeldt (1974) proved that any positive-energy state that is strictly localized in a bounded region at `t = 0` has a nonzero probability to be found arbitrarily far away at any later time. The reason is the analyticity used above. A positive-energy amplitude, as a function of `t`, is the boundary value of a function analytic in the lower half-plane. An analytic function that vanishes on an interval vanishes everywhere. So the amplitude at a distant point cannot be zero for a while and then switch on when the light cone arrives. Positive energy and strict causality cannot both hold for a one-particle position.

#### Exercises

**Exercise 1.23.** Derive `U = 2i∂D/∂t` and the closed form of `U` from that of `D`. Show that `U → 0` for `r > 0` as `t → 0`, as `U(0, x) = δ³(x)` requires.

<details><summary>Answer</summary>

`∂D/∂t` brings down `−iE_p`, which cancels the `1/(2E_p)`, so `∂_tD = −(i/2)U` and `U = 2i∂_tD`. With `∂s/∂t = −t/s` and `d(K₁(ms)/s)/ds = −mK₂(ms)/s`, the chain rule gives `∂_tD = (m/4π²)(−mK₂/s)(−t/s) = m²tK₂(ms)/(4π²s²)`. At `t = 0` this vanishes for `r > 0`, and the slope at `r = 2` is `K₂(2)/(8π²) = 3.2139 × 10⁻³`, as Example 1.25 found from `U(10⁻⁶, 2)`.

</details>

**Exercise 1.24.** Show that the quadratic through `(2h, U₁)`, `(h, U₂)` and `(h/2, U₃)` takes the value `(U₁ − 6U₂ + 8U₃)/3` at 0. What is the error of the extrapolation, if `U(ε)` is smooth?

<details><summary>Answer</summary>

The Lagrange weights at 0 are `(h · h/2)/(h · 3h/2) = 1/3`, `(2h · h/2)/(−h · h/2) = −2` and `(2h · h)/((−3h/2)(−h/2)) = 8/3`, which sum to 1 and annihilate `ε` and `ε²`. The error is of order `h³U‴`. Since `U(ε)` is the analytic function `U(t − iε)`, it is smooth in `ε`, and the leading error is cubic. With `h = 0.005` this is well below `10⁻⁵`.

</details>

**Exercise 1.25.** At fixed `r = 2`, compare `U(0.5, 2)` with `U(1, 2)`. Does the leak grow or shrink as the light cone approaches? What happens as `t → r`?

<details><summary>Answer</summary>

`U(0.5, 2) = 1.8930 × 10⁻³ i` and `U(1, 2) = 6.5903 × 10⁻³ i`: the leak grows as `t` approaches `r`, both because of the factor `t` and because `s = √(r² − t²)` shrinks. As `t → r`, `s → 0` and `K₂(ms)/s² ≈ 2/(m²s⁴)`, so `U ≈ it/(π²s⁴)` diverges on the light cone, as the massless kernel of Exercise 1.21 does at `r → 0`.

</details>

### 1.4.3 Localization and the Way Out

The leak and the negative densities have a common physical origin: a relativistic particle cannot be localized more sharply than its Compton wavelength without creating others. This section makes the estimate and then shows what the field does instead.

#### Confining a Particle Below Its Compton Wavelength

Nonrelativistic intuition says that a particle can be confined as tightly as we like, at the price of a large momentum spread. Relativity adds a threshold. By the uncertainty principle, confining a particle to `Δx` needs `Δp ≳ 1/(2Δx)`. When `Δx` drops below `ƛ = 1/m`, `Δp` exceeds `m`, and the energy spread `ΔE ≳ m`. That is enough to create a particle–antiparticle pair from the energy of the confinement, and a state localized this well is no longer a one-particle state.

The analogy is a crowded room and a ball that bounces off the walls. If the walls close in, the ball moves faster. Ordinarily the only consequence is that it bounces harder. But in this room, once the ball is fast enough, every collision with a wall can knock new balls loose. Squeeze far enough and the question "where is *the* ball?" stops having an answer, because there is no longer one ball.

**Example 1.26** (The energy cost of localization). The program evaluates the minimum momentum spread `Δp = ħc/(2Δx)` for an electron confined to a Bohr radius, to its Compton wavelength, and to 10 fm, and the kinetic energy `√(Δp² + m²) − m` that goes with it:

@@EX 1.26@@

In an atom the electron is confined to a Bohr radius, and `Δp = αm_e/2`: the motion is slow and the kinetic energy a few eV, far below any threshold. At the Compton wavelength `Δp = m/2` exactly, and the kinetic energy is 60 keV, about an eighth of `m_e`: relativistic corrections are large, but pairs are still costly. At 10 fm the kinetic energy is 9.4 MeV, more than nine times the pair threshold `2m_e = 1.022 MeV`. A box that small cannot hold "one electron". Exercise 1.26 goes to 1 fm. The advanced quantum mechanics book reached the same scale from the Klein paradox, where a step higher than `2m` over a Compton wavelength creates pairs (its §12.4.1).

A theory of relativistic quantum particles must therefore allow particles to be created and destroyed. It must also be local, so that microcausality can hold. The single-particle Hilbert space allows neither.

#### Correlations Without Influence

The way out is to make the field the basic object. A field operator `φ(x)` is attached to each spacetime point, and the theory is built so that

    [φ(x), φ(y)] = 0    for (x − y)² < 0.

Particles are the quanta of the field (Chapter 3). The amplitude computed above does not disappear in the field theory. It survives as the vacuum correlator `D(x − y) = ⟨0|φ(x)φ(y)|0⟩`, which Chapter 4 shows to be the same `D` as in §1.4.2: the amplitude for a quantum created at `y` to be found at `x`. That is nonzero at spacelike separation. But the commutator is

    ⟨0|[φ(x), φ(y)]|0⟩ = D(x − y) − D(y − x),

and for spacelike `x − y`, `D` depends only on `(x − y)²`, which is the same for `x − y` and `y − x`. A Lorentz transformation can turn `x − y` into `y − x` when the separation is spacelike (Exercise 1.28). The two terms cancel. In the field theory of a charged particle, the second term is the amplitude for the antiparticle to propagate from `x` to `y`, so the cancellation is between a particle going one way and an antiparticle going the other. Chapter 4 works this out in full.

This is the same distinction as in Example 1.19. In the Bell state, Alice's and Bob's results are correlated, but nothing Alice does changes Bob's statistics. In the vacuum of a field, `φ(x)` and `φ(y)` are correlated at spacelike separation, but they commute, so a measurement at one cannot influence one at the other.

**Example 1.27** (Correlator against commutator at spacelike separation). The program evaluates `D` at the spacelike point `(t, r) = (0.5, 2)` with `wightman_function`. It then computes the regulated commutator by direct momentum integration with `pauli_jordan_numeric`, which integrates `−2i∫d³p/((2π)³2E_p) e^{ip·x} sin(E_pt) e^{−εE_p}` and equals `D(t − iε, r) − D(−t − iε, r)`, for four values of `ε`. Last, it evaluates the commutator inside the light cone, at `(2, 0.5)`, with `pauli_jordan`:

@@EX 1.27@@

The correlator is `2.0 × 10⁻³`, and it does not depend on `ε`. The regulated commutator agrees with the closed-form difference to all printed digits at every `ε`, and it shrinks in proportion to `ε`: its ratio to `ε` tends to a constant, `−0.0019i`. The reason is that `D` depends on `t` only through `t²`, and `(t − iε)²` and `(−t − iε)²` differ only by `−4itε`. As the regulator is removed, the commutator vanishes exactly. Inside the light cone it does not vanish: there `x` can influence `y`, and causality does not ask the commutator to be zero.

#### Particles as Quanta of a Mattress of Springs

What is a field, physically? The course's picture, developed in Chapters 2 and 3, is a mattress: a lattice of masses, each tied to its neighbours by springs and to the floor by a spring of its own. A ripple in the mattress is a wave, and the mattress's normal modes are plane waves with a definite wavenumber `k` and frequency `ω_k`. On a one-dimensional lattice of spacing `a`, the springs to the neighbours give the term `(2/a)² sin²(ka/2)`, which tends to `k²` for long waves, and the springs to the floor give a mass term `m²`:

    ω_k² = m² + (2/a)² sin²(ka/2).

This is `qft.lattice_kg_dispersion(k, a, m)`. The diagonalization of such chains is the subject of the computational-physics book, §4.3.1.

Each normal mode is a harmonic oscillator, and a quantized oscillator has energy levels spaced by `ω_k` (the quantum mechanics book, §5.1.2). A mode in its `n`th excited state carries `n` quanta, each with momentum `k` and energy `ω_k`. For long waves, `ω_k ≈ √(k² + m²)`: each quantum has exactly the energy–momentum relation of a relativistic particle of mass `m`. That is what a particle is in field theory. Creating a particle means raising one mode by one step, and there is no difficulty in having two, three or `10⁶` of them, or in their number changing. The field is local, because each mass is coupled only to its neighbours, and its quanta are relativistic particles.

**Example 1.28** (Quanta of a lattice of springs). The program compares the lattice dispersion at spacing `a = 0.1` with the continuum `√(k² + m²)`, from long waves to the edge of the Brillouin zone at `k = π/a`:

@@EX 1.28@@

For wavelengths much longer than the spacing, the lattice quanta are relativistic particles to within `2 × 10⁻⁵`. The error grows as `k⁴a²`, and at the zone edge, where neighbouring masses move in opposite directions, the lattice frequency `√(m² + 4/a²) = 20.02` is far below the continuum `31.43`. The continuum limit `a → 0` pushes the zone edge to infinity and leaves the relativistic dispersion for every `k`. Chapter 2 writes down the field equation that this lattice discretizes, and Chapter 3 quantizes it.

#### Exercises

**Exercise 1.26.** How large is the momentum spread of an electron confined to 1 fm, in MeV and in units of `m_e c`? What does this imply for the number of particles in the box? Repeat for a muon.

<details><summary>Answer</summary>

`Δp ≥ ħc/(2Δx) = 98.66 MeV/c ≈ 193 m_e c`, and the kinetic energy is 98.15 MeV, far above the pair threshold `2m_e`. The box holds an indefinite number of `e⁺e⁻` pairs. For the muon, `Δp/(m_μc) = 0.934`: 1 fm is about half the muon's Compton wavelength of 1.87 fm, so the muon is near its own threshold, while the electron is two hundred times past it.

</details>

**Exercise 1.27.** Expand the lattice dispersion for `ka ≪ 1` and show that the relative error is `−k⁴a²/(24ω_k²)`. Evaluate it at `k = 0.5`, `a = 0.1`, `m = 1`.

<details><summary>Answer</summary>

`(2/a)² sin²(ka/2) = k² − k⁴a²/12 + …`, so `ω_lat = √(ω² − k⁴a²/12) ≈ ω(1 − k⁴a²/(24ω²))`. At `k = 0.5`: `0.0625 × 0.01/(24 × 1.25) = 2.083 × 10⁻⁵`, as Example 1.28 found.

</details>

**Exercise 1.28.** Show that for every spacelike `x` there is a proper orthochronous Lorentz transformation with `Λx = −x`, and that there is none for timelike `x`. Use this to explain why `D(x) = D(−x)` at spacelike separation but not inside the light cone.

<details><summary>Answer</summary>

Boost `x` to `(0, x′)` (Exercise 1.15), rotate by `π` about an axis perpendicular to `x′` to get `(0, −x′)`, and undo the boost with the opposite velocity; the composite is proper orthochronous and maps `x` to `−x`. For timelike `x` with `x⁰ > 0`, `−x` is in the backward cone, and proper orthochronous maps preserve the forward cone (Exercise 1.8). Since `D` is invariant under proper orthochronous transformations, `D(x) = D(−x)` at spacelike `x`, and the commutator `D(x) − D(−x)` vanishes. Inside the cone `D(x)` and `D(−x)` are complex conjugates of each other, and their difference is the nonzero commutator of Example 1.27.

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
