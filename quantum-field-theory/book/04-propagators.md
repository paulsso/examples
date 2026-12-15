# Chapter 4 — Causality, Propagators and the Feynman iε

[Chapter 3](03-canonical-quantization.md) turned the Klein–Gordon field into an infinite collection of harmonic oscillators, one for each momentum, and its quanta into particles. This chapter asks how the field at one point of spacetime knows about the field at another. The answer comes in three related functions. The *two-point function* `D(x − y) = ⟨0|φ(x)φ(y)|0⟩` measures how the vacuum's fluctuations at two points are correlated. The *commutator* `[φ(x), φ(y)]` decides whether a measurement at one point can influence one at the other. The *propagator*, a Green's function of the Klein–Gordon operator, carries a disturbance from where it is made to where it is felt; it is the line of every Feynman diagram from [Chapter 5](05-feynman-diagrams.md) on.

[Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone) ended with a worry: a particle with Hamiltonian `√(p² + m²)` has a small but nonzero amplitude to be found outside its light cone. The field theory keeps that amplitude, as the correlator `D`. What vanishes outside the cone is the commutator, because the particle's leak is cancelled by an antiparticle's. Seeing how, and why causality is a statement about commutators and not amplitudes, is the first goal of the chapter.

The second goal is the `iε`. The Green's function `i/(p² − m²)` has two poles on the real `p⁰` axis, and the `p⁰` integral means nothing until we say how to go around them. Each choice is a boundary condition in time: the retarded propagator responds only after its source, the advanced one only before, and Feynman's `p² − m² + iε` sends positive frequencies forward in time and negative frequencies backward. A small positive `ε` is a little friction that damps every mode in both time directions and so picks the causal ordering. After this chapter you will be able to compute `D` in closed form and numerically, prove microcausality, derive the three propagators by contour integration, and check them by integrating along the real axis with no contour at all.

The conventions are those of the whole book: `ħ = c = 1`, the metric `(+, −, −, −)` so that `p·x = Et − p·x`, and the states `|p⟩ = √(2E_p) a_p†|0⟩` of [Chapter 3](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states), normalized as `⟨p|q⟩ = 2E_p (2π)³ δ³(p − q)`. Lengths and times are in units of `1/m` with `m = 1`; for the charged pion, `1/m = 1.414 fm`. The chapter's functions in `qft.py` are `wightman_function`, `wightman_equal_time_numeric`, `pauli_jordan_numeric`, `pauli_jordan`, `mode_propagator` and `mode_propagator_numeric`. The program `book/examples/ch04.py` checks every number below, and the notebook `notebooks/ch04-propagators.ipynb` draws the figures described in words.

## 4.1 The Two-Point Function

This sub chapter computes the two-point function `D` from the mode expansion, evaluates it in closed form, and confronts the fact that it does not vanish outside the light cone.

### 4.1.1 From the Mode Expansion to D(x − y)

The two-point function is built one mode at a time, and each mode is the harmonic oscillator of the quantum mechanics book, Chapter 5.

#### Only One Ordering of Operators Survives

The Heisenberg-picture field of [§3.2.2](03-canonical-quantization.md#322-hamiltonian-momentum-and-time-evolution) is

    φ(x) = ∫ d³p/(2π)³ (1/√(2E_p)) ( a_p e^{−ip·x} + a_p† e^{ip·x} ),   p⁰ = E_p = √(p² + m²),

with `[a_p, a_q†] = (2π)³ δ³(p − q)` and `a_p|0⟩ = 0`. Sandwich the product `φ(x)φ(y)` between vacua. It contains four kinds of terms, `aa`, `aa†`, `a†a` and `a†a†`. Any term with an annihilation operator on the right kills `|0⟩`, and any term with a creation operator on the left kills `⟨0|`. Only `a_p a_q†` survives, and `⟨0|a_p a_q†|0⟩ = (2π)³δ³(p − q)` removes one momentum integral:

    D(x − y) ≡ ⟨0|φ(x)φ(y)|0⟩ = ∫ d³p/((2π)³ 2E_p) e^{−ip·(x−y)}.

`φ(y)` creates a quantum at `y`, in a superposition of all momenta, and `φ(x)` absorbs it at `x`; each momentum contributes the phase `e^{−ip·(x−y)}` it accumulates on the way, weighted by `1/(2E_p)`. The other ordering gives `⟨0|φ(y)φ(x)|0⟩ = D(y − x)`, the complex conjugate, and the difference of the two will be the commutator of [Sub chapter 4.2](#42-the-commutator-and-microcausality). If the field is a mattress of springs, the vacuum is the mattress at rest but trembling with zero-point motion, and `D` asks how the trembling at `y` is related to the trembling at `x`. Since the springs are tied together, the answer is not zero.

Each momentum mode is one oscillator with frequency `ω = E_p`. For a single unit-mass oscillator, `x = (a + a†)/√(2ω)` (the quantum mechanics book, §5.1.2), so `⟨0|x|n⟩` is nonzero only for `n = 1`, with `|⟨0|x|1⟩|² = 1/(2ω)`. Inserting a complete set of states,

    ⟨0|x(t)x(0)|0⟩ = Σ_n |⟨0|x|n⟩|² e^{−i(E_n − E₀)t} = e^{−iωt}/(2ω).

This is the one-mode version of `D`: the factor `1/(2E_p)` in `D` is the oscillator's `|⟨0|x|1⟩|²`, and the phase is the excitation energy times the time.

**Example 4.1** (One oscillator's two-point function). The program does not assume the ladder operators. It builds the oscillator `H = p²/2 + x²/2` as a finite-difference matrix with `qft.fd_hamiltonian` on 600 grid points of `[−6, 6]`, diagonalizes it with `qft.eigenstates`, computes the matrix elements `⟨0|x|n⟩` as grid sums, and adds up the sum over states at `t = 1`:

```text
--- Example 4.1: One oscillator's two-point function
unit-mass oscillator, omega = 1, finite-difference grid h = 0.01997
|<0|x|n>|^2 for n = 0..5: 0.000000  0.499975  0.000000  0.000000  0.000000  0.000000
<0|x(1) x(0)|0> grid = +0.27016 -0.42070i   e^(-i)/2 = +0.27015 -0.42074i
```

Only `n = 1` contributes, with weight `0.499975 ≈ 1/2`, and the correlator matches `e^{−i}/2` to a few parts in `10⁵`: `x` changes the number of quanta by exactly one. The field's `D` is a superposition of this little calculation, one copy per momentum.

#### The Invariant Measure

The integration measure `d³p/((2π)³ 2E_p)` looks frame dependent, since `E_p` is the time component of a four-vector. It is not. Write it as a four-dimensional integral restricted to the mass shell:

    ∫ d³p/(2E_p) f(p) = ∫ d⁴p δ(p² − m²) θ(p⁰) f(p).

The proof is one line: `δ(p₀² − E_p²) = [δ(p⁰ − E_p) + δ(p⁰ + E_p)]/(2E_p)`, and `θ(p⁰)` keeps the first root. On the right, `d⁴p` and `p²` are invariant, and a proper orthochronous transformation (continuously connected to the identity, `Λ⁰₀ ≥ 1`) does not change the sign of `p⁰` inside the forward light cone. So the measure is invariant, and with it `D`:

    D(Λx) = ∫ d⁴p/(2π)³ δ(p² − m²) θ(p⁰) e^{−ip·Λx} = D(x),

after substituting `p = Λp′`. The same measure is why the states of [§3.3.1](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states) carry the factor `√(2E_p)`. Geometrically, a boost stretches the volume element `d³p` by exactly the ratio of energies, so dividing by the energy undoes the stretch, as dividing a map's areas by the local stretch factor of the projection recovers the areas on the globe.

**Example 4.2** (The invariant measure d³p/(2E)). Take a random momentum (seed 4) with `m = 1` and boost it along `x` with rapidity `0.8` using `qft.boost_matrix`. The program differentiates the map `p → p′` numerically to get the Jacobian matrix, and compares its determinant with `E′/E`:

```text
--- Example 4.2: The invariant measure d3p/(2E)
p = (-0.651791, -0.174717, +1.663724), E = 2.055076; boost along x, rapidity 0.8
p' = (+0.953397, -0.174717, +1.663724), E' = 2.169670
det(dp'/dp) = 1.05576178   E'/E = 1.05576178
so d3p'/(2E') = d3p/(2E): ratio 1.00000000
```

The volume element grows by 5.6%, and so does the energy. By hand: only `p_x` changes, `p′_x = γ(p_x + vE)`, and `∂p′_x/∂p_x = γ(1 + v p_x/E) = E′/E`.

#### Exercises

**Exercise 4.1.** Show that `d³p/(2E_p) = d⁴p δ(p² − m²)θ(p⁰)`, and explain why `θ(p⁰)` is invariant only under orthochronous transformations and only on the mass shell.

<details><summary>Answer</summary>

Do the `p⁰` integral first: `δ(p₀² − E_p²)` has roots at `p⁰ = ±E_p` with `|d(p₀²)/dp⁰| = 2E_p`, and `θ(p⁰)` keeps the positive one. A time-reversing transformation flips the sign of `p⁰` for every vector, so `θ(p⁰)` changes. An orthochronous one cannot move a timelike vector `p² = m² > 0` from the forward cone to the backward cone, since that would require passing through `p² ≤ 0`. For a spacelike `p` the sign of `p⁰` is frame dependent, which is why the mass-shell condition matters.

</details>

**Exercise 4.2.** Check that `D(x − y)` satisfies `(□_x + m²)D(x − y) = 0`, and show that `⟨0|φ(y)φ(x)|0⟩ = D(x − y)*`.

<details><summary>Answer</summary>

`□ e^{−ip·x} = −p² e^{−ip·x} = −m² e^{−ip·x}` on the mass shell, so each term of the integral solves the Klein–Gordon equation and so does the sum. `D` is a superposition of positive-frequency solutions only. Complex conjugation flips the sign of the exponent, `D(x − y)* = ∫ d³p/((2π)³2E_p) e^{+ip·(x−y)} = D(y − x)`, which is the other ordering, since `φ` is Hermitian: `⟨0|φ(y)φ(x)|0⟩ = ⟨0|φ(x)φ(y)|0⟩*`.

</details>

**Exercise 4.3.** Repeat Example 4.1 at `t = 2`. Compare with `e^{−2i}/2`, and explain the size and sign of the difference using the grid's energy error `E₁ − E₀ ≈ 1 − h²/8` (the quantum mechanics book, §5.4.1).

<details><summary>Answer</summary>

The program gives `−0.20802 − 0.45465i` against `e^{−2i}/2 = −0.20807 − 0.45465i`. The grid's excitation energy is low by `δ = h²/8 ≈ 5.0 × 10⁻⁵`, so the phase lags by `δt ≈ 1.0 × 10⁻⁴`, and `e^{−2i}(1 + iδt)/2` shifts the real part up by `δt sin(2)/2 = 4.5 × 10⁻⁵`. The weight `|⟨0|x|1⟩|² = 0.499975`, low by `2.5 × 10⁻⁵`, adds `1.0 × 10⁻⁵`, for a total of `5.6 × 10⁻⁵`, as observed.

</details>

### 4.1.2 The Equal-Time Correlator

Lorentz invariance lets us compute `D` at spacelike separations in the frame where the two points are simultaneous. Then `D` is a three-dimensional Fourier transform of `1/(2E_p)`.

#### The Angular Integral and K₁

Set `x⁰ − y⁰ = 0` and `r = |x − y|`. Then `e^{−ip·(x−y)} = e^{ip·r}`, and in spherical coordinates around `r` the angular integral is the familiar

    ∫ dΩ e^{ipr cos θ} = 2π ∫_{−1}^{1} d(cos θ) e^{ipr cos θ} = 4π sin(pr)/(pr).

Collecting the factors, `D = (4π/(2π)³) ∫ p² dp sin(pr)/(pr) /(2E_p)`, or

    D(r) = (1/(4π²r)) ∫₀^∞ (p/E_p) sin(pr) dp.

To evaluate it, recognise an integral representation of the modified Bessel function: `∫₀^∞ cos(pr)/√(p² + m²) dp = K₀(mr)`. Differentiating with respect to `r` brings down `−p sin(pr)`, and `K₀′ = −K₁`, so

    ∫₀^∞ (p/E_p) sin(pr) dp = −(d/dr) K₀(mr) = m K₁(mr),     D(r) = m K₁(mr) / (4π²r).

This is what `qft.wightman_function(0, r, m)` returns. `K₁(z)` decreases monotonically, like `1/z` at small argument and like `√(π/2z) e^{−z}` at large argument; it is a close cousin of the Yukawa function `e^{−mr}/r`, the transform of `1/(p² + m²)` instead of `1/(2E_p)`.

**Example 4.3** (The equal-time correlator by k-integration). The program compares `qft.wightman_equal_time_numeric`, which does the momentum integral numerically, with the closed form and with the massless correlator `1/(4π²r²)`:

```text
--- Example 4.3: The equal-time correlator by k-integration
    r    numeric k-integral   m K1(mr)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)
   0.1      2.496008e+00         2.496008e+00          2.533030e+00
   0.5      8.391629e-02         8.391629e-02          1.013212e-01
   1.0      1.524649e-02         1.524649e-02          2.533030e-02
   2.0      1.771422e-03         1.771422e-03          6.332574e-03
   4.0      7.905268e-05         7.905268e-05          1.583143e-03
D(0, 1) = K1(1)/(4 pi^2) = 0.0152464883
```

The numerical integral and the Bessel function agree to `10⁻⁸` (relative) at every distance. At `r = 0.1` the massive and massless columns differ by 1.5%; by `r = 4` the massive correlator is twenty times smaller.

#### An Integral That Converges Only with Help

The integral for `D(r)` has a trap. At large `p` the integrand tends to `sin(pr)`, which does not decay, and `∫₀^∞ sin(pr) dp` does not converge: its partial integrals `(1 − cos(Pr))/r` oscillate for ever. It has a value in the sense of the *Abel limit*: insert a convergence factor `e^{−εp}`, integrate, and let `ε → 0`:

    ∫₀^∞ e^{−εp} sin(pr) dp = r/(r² + ε²)  →  1/r.

The factor is not an arbitrary trick: no detector resolves arbitrarily short wavelengths, and the smearing of a real measurement damps the high-momentum modes in just this way. The module writes `p/E_p = 1 + (p/E_p − 1)`. The first piece gives `1/r` exactly, the massless correlator; the second decays like `−m²/(2p²)`, so its integral converges absolutely, and QUADPACK's Fourier-weighted routine (QAWF) handles it:

```python
def wightman_equal_time_numeric(r, m):
    rest, _ = integrate.quad(lambda p: p / np.sqrt(p * p + m * m) - 1.0, 0.0, np.inf,
                             weight="sin", wvar=r, limlst=200)
    return (1.0 / r + rest) / (4 * np.pi**2 * r)
```

Splitting off the part a computer cannot do and doing it by hand is a pattern that returns with the divergences of [Chapter 11](11-running-alpha.md#111-where-loops-diverge).

**Example 4.4** (An integral that converges only with help).

```text
--- Example 4.4: An integral that converges only with help
Abel-regulated int_0^inf e^{-eps p} sin(p r) dp at r = 1, against r/(r^2 + eps^2):
  eps = 0.3    numeric 0.91743119   r/(r^2 + eps^2) 0.91743119
  eps = 0.1    numeric 0.99009901   r/(r^2 + eps^2) 0.99009901
  eps = 0.01   numeric 0.99990001   r/(r^2 + eps^2) 0.99990001
eps -> 0 limit: 1/r = 1
remainder integrand p/E - 1 against -m^2/(2p^2):
  p =    10: -4.962810e-03   -5.000000e-03
  p =   100: -4.999625e-05   -5.000000e-05
```

The regulated integral approaches `1/r` with a relative error `ε²/r²`. The remainder falls a hundredfold per decade of `p`, as `−m²/(2p²) + 3m⁴/(8p⁴)`: the high-momentum modes do not know about `m`, and they reproduce the massless answer.

#### Short Distances and Long Distances

The two limits of `K₁` tell the physics. For `mr ≪ 1`, `K₁(mr) ≈ 1/(mr)`, and

    D(r) ≈ 1/(4π²r²),     mr ≪ 1,

the correlator of a massless field: at distances much shorter than the Compton wavelength `1/m` the important modes have `p ≫ m`. For `mr ≫ 1`,

    D(r) ≈ (m/(4π²r)) √(π/(2mr)) e^{−mr},     mr ≫ 1.

The fluctuations are correlated over about one Compton wavelength and then die off exponentially. The mass sets the correlation length, as it sets the range of the Yukawa force: for the pion, the lightest hadron, 1.414 fm. In the mattress picture, a massless field has springs tied only to each other, and a dip fades slowly, like a power. The mass term is an extra spring tying each point to the floor, which pulls a dip back locally, so it fades within a distance `1/m`.

**Example 4.5** (Short distance and long distance). The ratio of `D` to each limiting form:

```text
--- Example 4.5: Short distance and long distance
    r    D/(massless) = mr K1(mr)    D/(leading e^{-mr} form)
   0.1       0.985384                2.747737
   1.0       0.601907                1.305462
   4.0       0.049934                1.087638
charged pion: 1/m = hbar c/(m c^2) = 1.4138 fm; D falls by e^-1 per 1.414 fm at large r
```

The massless form is good to 1.5% at `r = 0.1` and wrong by a factor 20 at `r = 4`. The exponential form is useless at `r = 0.1`, off by 31% at `r = 1` and by 9% at `r = 4`; it approaches 1 slowly, like `1 + 3/(8mr)` (Exercise 4.5). Near `r = 1/m`, where the crossover happens, only the full Bessel function will do.

#### Exercises

**Exercise 4.4.** Use `K₁(x) = 1/x + (x/2)(ln(x/2) + γ − ½) + O(x³ ln x)`, with `γ = 0.5772…` Euler's constant, to show that `D(r)/(1/(4π²r²)) = mr K₁(mr) → 1 + (x²/2)(ln(x/2) + γ − ½)` for `x = mr ≪ 1`, and evaluate it at `mr = 0.01`.

<details><summary>Answer</summary>

Multiply the expansion by `x`. At `x = 0.01` the program gives `mr K₁(mr) = 0.999739`, equal to the series to `10⁻⁸` and within `3 × 10⁻⁴` of the massless value. The correction is of order `(mr)² ln(mr)`; the logarithm means it cannot be expanded in powers of `m²`.

</details>

**Exercise 4.5.** Compare `D(10)` with its leading large-distance form `(m/(4π²r))√(π/(2mr)) e^{−mr}`, and explain the 3.6% difference.

<details><summary>Answer</summary>

The ratio is 1.036418. The asymptotic (Hankel) series of `K₁` is `√(π/2x) e^{−x} [1 + 3/(8x) − 15/(128x²) + …]`, and at `x = 10` it sums to 1.036419 by the `1/x⁵` term. The 3.6% is mostly the first correction, `3/(8x) = 3.75%`, reduced by the next terms.

</details>

**Exercise 4.6.** Show directly from the Abel limit that the massless correlator is `1/(4π²r²)`. Why does a massless field have power-law rather than exponential correlations?

<details><summary>Answer</summary>

For `m = 0`, `p/E_p = 1`, and `D = (1/(4π²r)) ∫₀^∞ sin(pr) dp = 1/(4π²r²)`. With no mass there is no length scale, so `D` can only be a power of `r`; a scalar field has dimension of mass, so `D` goes as `1/r²`. An exponential needs a scale to put in the exponent, and `1/m` is the only one.

</details>

### 4.1.3 Where It Fails: The Amplitude Outside the Light Cone

`D(x − y)` is the amplitude for a quantum created at `y` to be found at `x`, and it does not vanish when `x − y` is spacelike. This section shows that, connects it to the leaking amplitude of [Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone), and explains why it does no harm.

#### A Spacelike Tail That Does Not Vanish

`D(x)` depends only on the invariant `x² = t² − r²` (and, inside the light cone, on the sign of `t`). A spacelike point can be boosted to be simultaneous with the origin, so there `D` equals the equal-time correlator at `r = √(−x²)`:

    D(t, r) = m K₁(ms)/(4π²s),     s = √(r² − t²),     r > |t|.

**Example 4.6** (Boost to the simultaneous frame). The point `(t, r) = (1, 2)` has `x² = −3`. A boost with velocity `−1/2` (`qft.boost_matrix`) makes it simultaneous; the program evaluates the equal-time momentum integral there and the closed form at the original point:

```text
--- Example 4.6: Boost to the simultaneous frame
x - y = (t, r) = (1, 2): interval x^2 = -3.000000
boost with rapidity -0.549306 (v = -0.5000): (t', x') = (+0.000000, 1.732051)
equal-time k-integral at r = sqrt 3:   D = 2.929840e-03
closed form m K1(m s)/(4 pi^2 s) at (1, 2): D = 2.929840e-03  (not zero)
```

The two agree, as invariance demands, and `D = 2.93 × 10⁻³`, a fifth of its value at `r = 1`. Nothing in `D` removes the spacelike tail.

#### The Chapter 1 Amplitude Inside D

[Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone) studied the one-particle Hamiltonian `H = √(p² + m²)` and the amplitude for a particle released at the origin to be found at `x` a time `t` later,

    U(t, x) = ⟨x|e^{−iHt}|0⟩ = ∫ d³p/(2π)³ e^{ip·x − iE_p t}.

It differs from `D` only by the factor `1/(2E_p)` (the sign of the spatial phase does not matter after the angular integral). A time derivative of `D` brings down `−iE_p`, which cancels the `1/E_p`:

    U(t, r) = 2i ∂D/∂t.

With the identity `d(K₁(z)/z)/dz = −K₂(z)/z` this gives the closed form of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone), `U = i m² t K₂(ms)/(2π²s²)` (`qft.sqrt_hamiltonian_amplitude`). The correlator *is* the one-particle amplitude, with the invariant normalization. Field theory did not make the leak go away; it reinterpreted it.

**Example 4.7** (The Chapter 1 amplitude inside D). A numerical `t`-derivative of `qft.wightman_function` against the function of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone):

```text
--- Example 4.7: The Chapter 1 amplitude inside D
at (t, r) = (1, 2): 2i dD/dt (central difference, dt = 1e-4) = +0.0000000 +0.0065903i
U = i m^2 t K2(ms)/(2 pi^2 s^2), s = sqrt 3          = +0.0000000 +0.0065903i
```

The particle's amplitude to be at `(1, 2)` is `0.0066i`. This number reappears in [§4.2.2](#422-particles-antiparticles-and-a-cancellation) as the rate at which the regulated commutator vanishes.

#### Correlated, Entangled and Still Causal

The resolution is that `D` is not a signal but a correlation. The vacuum is one quantum state of the whole field, and like the singlet of two spins it is *entangled*: the fluctuations at two points are linked, even at spacelike separation. Measuring `φ` at `x` tells you something about a measurement at `y`, but nothing you *do* at `x` changes the probabilities at `y`.

Causality is therefore a statement about *commutators*, not amplitudes. If Alice at `x` measures `φ(x)` or acts with a unitary built from it, and Bob at `y` measures `B` built from `φ(y)`, then `[φ(x), φ(y)] = 0` makes Bob's statistics, averaged over Alice's outcomes, independent of what Alice did (Exercise 4.8, and [§1.3.2](01-why-fields.md#132-causality-in-quantum-theory)). These are correlations without signalling, as for the Bell pairs of the quantum mechanics book, §12.4.3: two notebooks compared afterwards show correlations, but neither alone carries a message. On the mattress, the trembling of distant springs is correlated in the shared ground state, but a push on one spring still travels through the others at a finite speed.

**Example 4.8** (The vacuum of a chain of springs is correlated). Put the Klein–Gordon field on a periodic one-dimensional lattice with spacing `a`, as in [§2.2.1](02-classical-fields.md#221-the-chain-as-a-discretized-field): the variables `q_j = √a φ_j` are unit-mass oscillators coupled by the stiffness matrix `K` of `qft.lattice_kg_stiffness`. The ground state is Gaussian, with `⟨q q^T⟩ = ½K^{−1/2}`, the matrix version of `⟨x²⟩ = 1/(2ω)`, so `⟨φ_iφ_j⟩ = (K^{−1/2})_{ij}/(2a)`. In one space dimension the continuum correlator is `∫ dp/(2π) e^{ipr}/(2E_p) = K₀(mr)/(2π)`. With 1200 sites and `a = 0.05`:

```text
--- Example 4.8: The vacuum of a chain of springs is correlated
periodic chain, spacing a = 0.05, 1200 sites (length 60), m = 1, in 1 + 1 dimensions
    r    lattice <phi(0) phi(r)>   continuum K0(mr)/(2 pi)   ratio
   0.5      1.470542e-01            1.471259e-01        0.99951
   1.0      6.699417e-02            6.700812e-02        0.99979
   2.0      1.812647e-02            1.812677e-02        0.99998
   4.0      1.776524e-03            1.776118e-03        1.00023
```

Springs four Compton wavelengths apart are still correlated, at `1.8 × 10⁻³`, in the ground state of a Hamiltonian that couples each spring only to its two neighbours. Locality of the dynamics and correlation of the state are different things. The lattice matches the continuum to a few parts in `10⁴`.

#### Exercises

**Exercise 4.7.** Derive `U(t, r) = 2i ∂D/∂t` from the two integrals, and use it with `D = m K₁(ms)/(4π²s)` to recover `U = i m² t K₂(ms)/(2π²s²)`.

<details><summary>Answer</summary>

`∂_t e^{−iE_p t} = −iE_p e^{−iE_p t}`, so `2i ∂_t D = 2i(−i)∫ d³p E_p/((2π)³ 2E_p) e^{…} = ∫ d³p/(2π)³ e^{…} = U`. For the closed form, `∂s/∂t = −t/s`, and `d/ds [K₁(ms)/s] = m² d/dz[K₁(z)/z] = −m² K₂(z)/z` with `z = ms`. So `∂_t D = (m/(4π²))(−t/s)(−m K₂(ms)/s) = m² t K₂(ms)/(4π²s²)`, and `U = 2i ∂_t D = i m² t K₂(ms)/(2π²s²)`.

</details>

**Exercise 4.8.** Let `A` be an observable at `x` and `B` one at `y`, with `[A, B] = 0`. Alice measures `A`, with projectors `P_a`, and does not tell Bob the result. Show that Bob's expectation value of `B` is the same as if Alice had done nothing. Then show that the same holds if Alice applies a unitary `e^{iλA}`.

<details><summary>Answer</summary>

After the unread measurement the state is `ρ′ = Σ_a P_a ρ P_a`, and `Tr(ρ′B) = Σ_a Tr(ρ P_a B P_a) = Tr(ρ B Σ_a P_a) = Tr(ρB)`, using `[P_a, B] = 0`, `P_a² = P_a` and `Σ P_a = 1`. For the unitary, `Tr(e^{iλA}ρe^{−iλA}B) = Tr(ρ e^{−iλA}Be^{iλA}) = Tr(ρB)`. Both steps need `[A, B] = 0`; the correlator never enters.

</details>

**Exercise 4.9.** Predict the lattice-to-continuum ratio of Example 4.8 at `r = 1` for spacing `a = 0.1` (600 sites), assuming the error is `O(a²)`, and check it.

<details><summary>Answer</summary>

At `a = 0.05` the ratio is `1 − 2.1 × 10⁻⁴`. Doubling `a` should quadruple the deficit, giving `0.99917`, and the program finds `0.99917`. The lattice dispersion `ω² = m² + (4/a²) sin²(ka/2)` differs from the continuum by `−k⁴a²/12`, an `a²` effect.

</details>

## 4.2 The Commutator and Microcausality

The correlator tells us what the vacuum looks like; the commutator tells us what can influence what. It is an ordinary number, it vanishes at spacelike separation for a reason of pure geometry, and inside the light cone it is the Pauli–Jordan function.

### 4.2.1 A c-Number Commutator

The commutator of two fields could have been an operator as complicated as the fields. For a free field it is a number, so causality becomes a question about one function.

#### Two Orderings, One Function

Write out `[φ(x), φ(y)]` with the mode expansion. The `aa` and `a†a†` terms cancel between the two orderings, and the mixed terms leave only the commutators `[a_p, a_q†] = (2π)³δ³(p − q)`:

    [φ(x), φ(y)] = ∫ d³p/((2π)³ 2E_p) ( e^{−ip·(x−y)} − e^{ip·(x−y)} ) = D(x − y) − D(y − x).

The commutator is a *c-number*, a multiple of the identity, so it is the same in every state, while the correlator depends on the state. For one oscillator it is `[x(t), x(0)] = −i sin(ωt)/ω`, from `x(t) = x cos ωt + (p/ω) sin ωt` and `[x, p] = i`. How much a pendulum swings depends on how it was prepared; how a nudge now moves it later depends only on its frequency.

**Example 4.9** (The same commutator in every state). On the grid oscillator of Example 4.1, in the ground state and the first excited state at `t = 1`:

```text
--- Example 4.9: The same commutator in every state
oscillator, omega = 1, t = 1 (grid):
  <0|x(t)x(0)|0> = +0.27016 -0.42070i     <1|x(t)x(0)|1> = +0.81049 -0.42063i
  <0|[x(t),x(0)]|0> = +0.00000 -0.84140i  <1|[x(t),x(0)]|1> = +0.00000 -0.84126i
  -i sin(omega t)/omega = +0.00000 -0.84147i
```

The correlators differ, `(3 cos 1)/2` against `(cos 1)/2` in the real part (Exercise 4.12); the commutators agree with each other and with `−i sin 1` to the grid's accuracy.

#### A Rotation That Reverses a Spacelike Interval

Suppose `x − y` is spacelike. If a proper orthochronous `Λ` maps `x − y` to `−(x − y)`, then `D(y − x) = D(Λ(x − y)) = D(x − y)`, the two terms of the commutator are equal, and

    [φ(x), φ(y)] = 0     for (x − y)² < 0.

Such a `Λ` exists: boost to the frame where `x − y = (0, r)`, rotate by `π` about an axis perpendicular to `r`, and boost back. Each step is continuously connected to the identity. This is *microcausality*: fields at spacelike separation commute, and by Exercise 4.8 no measurement at one point affects the statistics at the other.

**Example 4.10** (The rotation that reverses a spacelike interval). For `x − y = (1, 2, 0, 0)`, `Λ = B(η) R_z(π) B(−η)` with `tanh η = 1/2`:

```text
--- Example 4.10: The rotation that reverses a spacelike interval
Lambda = B(+0.549306) R_z(pi) B(-0.549306)
Lambda (1, 2, 0, 0) = (-1.000000, -2.000000, +0.000000, +0.000000)
Lorentz: True   det = +1.000000   Lambda^0_0 = 1.666667
```

It is proper and orthochronous and reverses the interval exactly. Physically: `x` was *later* than `y` by one unit of time, and in the transformed frame it is earlier. Spacelike events have no invariant time order, so if one could influence the other, some observer would see the effect before the cause.

#### No Such Map for a Timelike Interval

Inside the light cone the argument fails, as it must. A proper orthochronous `Λ` has `Λ⁰₀ ≥ 1` and `(Λ⁰₀)² − Σ_i (Λ⁰_i)² = 1`, so for `t > |x|`

    t′ = Λ⁰₀ t + Σ_i Λ⁰_i x^i ≥ Λ⁰₀ t − √((Λ⁰₀)² − 1) |x| > 0,

by the Cauchy–Schwarz inequality. Timelike events keep their order, `D(x)` and `D(−x)` can differ, and a disturbance at `y` *can* affect a point in its future cone.

**Example 4.11** (No continuous map reverses a timelike interval). 2000 random proper orthochronous transformations (seed 11):

```text
--- Example 4.11: No continuous map reverses a timelike interval
2000 random proper orthochronous transformations (three boosts and rotations each):
  timelike (2, 1, 0, 0): time component negative in 0 of 2000; min t' = 1.7982 >= sigma = 1.7321
  spacelike (1, 2, 0, 0): time component negative in 465 of 2000
```

The timelike interval never reverses, and its time component never falls below the proper time `σ = √3`; the spacelike one reverses in almost a quarter of the frames.

#### Exercises

**Exercise 4.10.** Show that at equal times `∂_t ⟨0|[φ(t, x), φ(0)]|0⟩ |_{t=0} = −iδ³(x)`, and explain why this is just the canonical commutator of [Chapter 3](03-canonical-quantization.md#321-the-mode-expansion-of-the-field).

<details><summary>Answer</summary>

Differentiate `D(x) − D(−x)` under the integral (with `p → −p` in the second term): at `t = 0` it gives `∫ d³p/((2π)³ 2E_p)(−2iE_p) e^{ip·x} = −iδ³(x)`. Since `∂_t φ = π`, this is `[π(0, x), φ(0)] = −iδ³(x)`, the canonical commutator with the order reversed.

</details>

**Exercise 4.11.** For the transformation of Example 4.10, show by hand that `Λ⁰₀ = (1 + v²)/(1 − v²) = 5/3` with `v = 1/2`. Then find the velocity of a single boost along `x` that turns `(1, 2)` into `(−1, 2)`, so that the two events occur in the opposite order.

<details><summary>Answer</summary>

The 00 element of `B(η)R_z(π)B(−η)` is `γ²(1 + v²) = (4/3)(5/4) = 5/3`. For a single boost, `t′ = γ(1 − 2v) = −1` gives `5v² = 4v`, so `v = 4/5`, `γ = 5/3` and `x′ = γ(2 − v) = 2`. The velocity `4/5` is the relativistic sum of `1/2` and `1/2`; indeed `Λ = R_z(π) B(−2η)`.

</details>

**Exercise 4.12.** For the oscillator state `|n⟩`, show that `⟨n|x(t)x(0)|n⟩ = ((n + 1)e^{−iωt} + n e^{iωt})/(2ω)`, and that the commutator is `−i sin(ωt)/ω` for every `n`.

<details><summary>Answer</summary>

`|⟨n+1|x|n⟩|² = (n + 1)/(2ω)` and `|⟨n−1|x|n⟩|² = n/(2ω)`, and the intermediate state `|n ± 1⟩` contributes the phase `e^{∓iωt}`. Subtracting the other ordering (`t → −t`) leaves `((n + 1) − n)(e^{−iωt} − e^{iωt})/(2ω) = −i sin(ωt)/ω`. For `n = 1`, `t = 1` the correlator is `0.81045 − 0.42074i`, as Example 4.9 found on the grid.

</details>

### 4.2.2 Particles, Antiparticles and a Cancellation

The geometric proof hides the physics. For a complex field the two terms of the commutator are a particle going one way and an antiparticle going the other, and outside the light cone their amplitudes are equal.

#### The Complex Field

A complex scalar field ([§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field)) has two kinds of quanta, created by `a_p†` and `b_p†`, with opposite charge:

    φ(x) = ∫ d³p/(2π)³ (1/√(2E_p)) ( a_p e^{−ip·x} + b_p† e^{ip·x} ).

`φ` annihilates a particle or creates an antiparticle; `φ†` does the reverse. The commutator that matters for causality is

    [φ(x), φ†(y)] = ∫ d³p/((2π)³ 2E_p) ( e^{−ip·(x−y)} − e^{ip·(x−y)} ) = D(x − y) − D(y − x).

The first term comes from `[a_p, a_q†]`: `⟨0|φ(x)φ†(y)|0⟩ = D(x − y)` is a *particle* created at `y` and absorbed at `x`. The second comes from `[b_p†, b_q] = −(2π)³δ³(p − q)`: `⟨0|φ†(y)φ(x)|0⟩ = D(y − x)` is an *antiparticle* created at `x` and absorbed at `y`, entering with a minus sign. Outside the light cone the particle's leak from `y` to `x` is cancelled by the antiparticle's leak from `x` to `y`. A theory with particles but no antiparticles could not be causal: the leak of [Chapter 1](01-why-fields.md#142-a-particle-outside-its-light-cone) would have nothing to cancel against.

**Example 4.12** (Particle and antiparticle terms). Both terms at a spacelike and a timelike point, from `qft.wightman_function` at `t − iε`, `ε = 10⁻¹⁰`:

```text
--- Example 4.12: Particle and antiparticle terms
spacelike (t, r) = (1, 2): D(x) = +0.0029298 +0.0000000i   D(-x) = +0.0029298 +0.0000000i
                           D(x) - D(-x) = +0.0000000 +0.0000000i
timelike  (t, r) = (2, 1): D(x) = -0.0060867 +0.0133104i   D(-x) = -0.0060867 -0.0133104i
                           D(x) - D(-x) = +0.0000000 +0.0266208i
```

At the spacelike point both terms are real and equal, and they cancel. At the timelike point they are complex conjugates, and their imaginary parts add to `0.0266i`. Neither process is suppressed outside the cone; they come with opposite signs and equal size.

#### A Cancellation, Not a Zero

The cancellation can be watched. Regulate the commutator with a factor `e^{−εE_p}`, the Abel damping of [§4.1.2](#412-the-equal-time-correlator). It turns `e^{−iE_p t}` into `e^{−iE_p(t − iε)}` and `e^{+iE_p t}` into `e^{−iE_p(−t − iε)}`:

    C_ε(t, r) = D(t − iε, r) − D(−t − iε, r).

At a spacelike point `D` is even in `t`, so `∂_t D` is odd, and to first order in `ε`

    C_ε ≈ −iε [∂_t D(t, r) − ∂_t D(−t, r)] = −2iε ∂_t D(t, r) = −ε U(t, r),

with `U = 2i ∂_t D` the leaking amplitude of [§4.1.3](#413-where-it-fails-the-amplitude-outside-the-light-cone). The regulated commutator vanishes linearly in `ε`, with the amplitude of [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone) as its slope: the residue of an imperfect cancellation between two leaks.

**Example 4.13** (A cancellation, not a zero). At the spacelike point `(1, 2)`:

```text
--- Example 4.13: A cancellation, not a zero
regulated commutator C = D(t - i eps, r) - D(-t - i eps, r) at the spacelike point (1, 2):
    eps        C                C/eps
   0.30   -1.74872e-03i    -0.0058291i
   0.10   -6.49818e-04i    -0.0064982i
   0.03   -1.97458e-04i    -0.0065819i
   0.01   -6.58938e-05i    -0.0065894i
  eps -> 0 slope: -U(1, 2) = -0.0065903i
```

`C/ε` converges to `−U(1, 2)`, the number of Example 4.7. At `ε = 0.03` the commutator is `−1.97 × 10⁻⁴i`, fifteen times smaller than `D` itself, and it keeps shrinking while `D` stays put.

#### Exercises

**Exercise 4.13.** Write `[φ(x), φ†(y)]` for the complex field as a particle term minus an antiparticle term, and show that they cancel at spacelike separation. What are `[φ(x), φ(y)]` and `[φ†(x), φ†(y)]`?

<details><summary>Answer</summary>

`φ(x)φ†(y)` contains `a_p a_q† e^{−ip·x + iq·y}` and `b_p† b_q e^{ip·x − iq·y}`; the commutators give `D(x − y)` from `a, a†` (particles) minus `D(y − x)` from `b, b†` (antiparticles), equal at spacelike separation by the rotation argument of [§4.2.1](#421-a-c-number-commutator). `[φ(x), φ(y)] = 0` everywhere, since `φ` contains only `a` and `b†`, which commute; likewise for `φ†`.

</details>

**Exercise 4.14.** Derive `C_ε ≈ −εU` at spacelike separation, and use the table of Example 4.13 to estimate the size of the `ε²` correction.

<details><summary>Answer</summary>

`D(±t − iε, r) = D(±t, r) − iε ∂_t D(±t, r) + O(ε²)`, and `∂_t D` is odd, so the difference is `−2iε ∂_t D = −εU`. Since `D` depends on `t²`, `D(−t − iε) = D(t + iε)`, and `C = D(t − iε) − D(t + iε)` is odd in `ε`: the next term is `O(ε³)`, so `C/ε + U` scales as `ε²`. From the table it is `7.6 × 10⁻⁴` at `ε = 0.3` and `8.4 × 10⁻⁶` at `ε = 0.03`, a ratio of 91, close to 100.

</details>

**Exercise 4.15.** A real scalar field has no separate antiparticle. Which term of `[φ(x), φ(y)]` plays the role of the antiparticle, and why does the cancellation still work?

<details><summary>Answer</summary>

`D(y − x) = ⟨0|φ(y)φ(x)|0⟩`, a quantum created at `x` and absorbed at `y`: the same particle going the other way, since it is its own antiparticle. The two directions have equal amplitudes at spacelike separation because there no observer can say which way is "forward" in time.

</details>

### 4.2.3 Inside the Light Cone: The Pauli–Jordan Function

Inside the cone the commutator is a definite function, which Jordan and Pauli (1928) found for the photon field. It follows from the same formula, continued in `t`.

#### Analytic in the Lower Half-Plane

Treat `D(t, r) = m K₁(ms)/(4π²s)` as a function of complex `t`. The momentum integral converges whenever `Im t < 0`, because `|e^{−iE_p t}| = e^{E_p Im t}` decays, so `D(t − iε, r)` is analytic in the lower half-plane, and the closed form with the principal square root is that function; `qft.wightman_function` accepts complex `t` for this reason. The regulated commutator is

    C_ε = D(t − iε, r) − D(−t − iε, r),

and `qft.pauli_jordan_numeric` computes it directly by momentum integration.

Follow `s² = r² − (t − iε)² = r² − t² + ε² + 2iεt` as `ε → 0`:

- outside the cone, `r² > t²`, `s²` approaches the positive real axis from either side, `s → √(r² − t²)` for both terms, and they become equal;
- inside the cone, `t² > r²`, `s²` approaches the negative real axis, from above for the first term (`t > 0`) and from below for the second. The square roots land on opposite sides: `s → +iσ` and `s → −iσ`, with `σ = √(t² − r²)` the proper time.

One analytic function, two boundary values: equal outside the cone, different inside.

**Example 4.14** (The regulated commutator by k-integration). `qft.pauli_jordan_numeric` at three values of `ε`, checked against the `K₁` form; the last column is `qft.pauli_jordan`, the limit:

```text
--- Example 4.14: The regulated commutator by k-integration
Im C, C = <0|[phi(t, x), phi(0)]|0> regulated by e^{-eps E}, m = 1:
  (t, r)      eps = 0.3      eps = 0.1      eps = 0.03     eps -> 0
  (1, 2)   -1.74872e-03i -6.49818e-04i -1.97458e-04i   +0.00000e+00i
  (2, 1)   +1.52475e-02i +2.25930e-02i +2.54022e-02i   +2.66208e-02i
each k-integral = D(t - i eps, r) - D(-t - i eps, r) to 1e-11
```

At the timelike point the commutator converges to `0.02662i`. The momentum integral needs a cutoff `p_max = 45/ε`, so its cost grows like `1/ε`; the limit itself must be taken analytically.

#### From K₁ to J₁

Inside the cone the two boundary values are `K₁(±imσ)`, Bessel functions of imaginary argument. These are Hankel functions: for real `x > 0`,

    K₁(ix) = −(π/2) H₁⁽²⁾(x),     K₁(−ix) = −(π/2) H₁⁽¹⁾(x),

and since `H₁⁽¹⁾ + H₁⁽²⁾ = 2J₁`, their sum is `−πJ₁(x)`. For `t > 0`,

    C = (m/(4π²)) [ K₁(imσ)/(iσ) − K₁(−imσ)/(−iσ) ] = (m/(4π² iσ)) (−π J₁(mσ)) = i m J₁(mσ)/(4πσ).

For `t < 0` the two terms swap roles and the sign flips. Together with the result outside the cone,

    ⟨0|[φ(t, x), φ(0)]|0⟩ = i sgn(t) m J₁(mσ)/(4πσ)   inside the cone,   0   outside,

plus a δ-function on the cone itself, found below. `qft.pauli_jordan` returns this without the δ-function. The Hankel functions are outgoing and incoming waves in proper time; their sum, the standing wave `J₁`, oscillates inside the cone where `K₁` decayed outside it.

**Example 4.15** (From K₁ to J₁). The Hankel identities at `x = mσ = √3`, the point `(2, 1)`:

```text
--- Example 4.15: From K1 to J1
x = m sigma = sqrt 3 = 1.732051
K1(+ix) = -0.9101452 -0.4162010i   -(pi/2) H1^(2)(x) = -0.9101452 -0.4162010i
K1(-ix) = -0.9101452 +0.4162010i   -(pi/2) H1^(1)(x) = -0.9101452 +0.4162010i
K1(+ix) + K1(-ix) = -1.8202904 +0.0000000i   -pi J1(x) = -1.8202904
pauli_jordan(2, 1, 1) = 0.0266207522 i = i m J1(m sigma)/(4 pi sigma)
```

The Neumann-function parts cancel in the sum, and `0.02662075225i` is the limit of the sequence in Example 4.14.

#### The Light-Cone Delta Function

On the cone, `s → 0`, and `K₁(ms)/s ≈ 1/(ms²)` blows up: the short-distance, massless part of `D` lives there. For `m = 0`, `D(t − iε, r) = 1/(4π²(r² − (t − iε)²))`, and with `u = t² − r²`,

    C = (1/4π²) [ 1/(−u + iε′) − 1/(−u − iε′) ] = −(1/4π²) [ 1/(u − iε′) − 1/(u + iε′) ],     ε′ = 2εt.

The Sokhotski–Plemelj formula, `1/(u ∓ iε′) = P(1/u) ± iπδ(u)`, turns the bracket into `2πi sgn(t) δ(u)`, so

    ⟨0|[φ(x), φ(0)]|0⟩_{m=0} = −(i/2π) sgn(t) δ(t² − r²).

A massless disturbance travels exactly on the light cone, like a flash of light; a massive one also fills the inside of the cone with the `J₁` tail, because its components travel at all speeds below `c`. The massive commutator has the same δ-function, since its short-distance behaviour is massless.

**Example 4.16** (The light-cone delta function). For `t > 0`, `δ(t² − r²) = δ(t − r)/(2r)`, so the integral of the massless commutator over `0 < t < ∞` should be `−i/(4πr)`:

```text
--- Example 4.16: The light-cone delta function
regulated massless commutator at r = 1, integrated over 0 < t < infinity:
  eps = 0.05   integral = -0.0770465i   closed form -0.0770465i
  eps = 0.01   integral = -0.0790709i   closed form -0.0790709i
  eps = 0.002  integral = -0.0794762i   closed form -0.0794762i
  eps -> 0       -1/(4 pi r) = -0.0795775i
```

At finite `ε` the spike has width about `ε`, and the integral is exactly `−1/(4πr) + arctan(ε/r)/(2π²r)` (Exercise 4.18).

#### Exercises

**Exercise 4.16.** Show that just inside the cone, `σ → 0`, the massive commutator tends to `i sgn(t) m²/(8π)`, and evaluate it for `m = 1`.

<details><summary>Answer</summary>

`J₁(z) ≈ z/2`, so `m J₁(mσ)/(4πσ) → m²/(8π) = 0.0397887` for `m = 1`. The `J₁` part is finite on the cone; the singular part is the δ-function.

</details>

**Exercise 4.17.** Show that `⟨0|[φ(t, x), φ(0)]|0⟩` is odd in `t` and purely imaginary for real `(t, r)`, and explain why both properties follow from `φ` being Hermitian.

<details><summary>Answer</summary>

`[φ(x), φ(0)] = −[φ(0), φ(x)] = −[φ(−x), φ(0)]` by translation invariance, and the last depends only on `−t` and `r`: the commutator is odd. For Hermitian `A, B`, `[A, B]† = −[A, B]`, and an anti-Hermitian c-number is imaginary.

</details>

**Exercise 4.18.** Derive the finite-`ε` integral of Example 4.16, `−1/(4πr) + arctan(ε/r)/(2π²r)`.

<details><summary>Answer</summary>

For real `t` the second term is the conjugate of the first, so the integrand is `(2i/4π²) Im[1/(r² − z²)]` with `z = t − iε`. An antiderivative of `1/(r² − z²)` is `(1/2r) ln((r + z)/(r − z))`. At `t → ∞`, `(r + z)/(r − z) → −1` from below the real axis, so the logarithm tends to `−iπ`; at `t = 0`, `z = −iε` and the logarithm is `ln((r − iε)/(r + iε)) = −2i arctan(ε/r)`. The integral is `(1/2r)(−iπ + 2i arctan(ε/r))`, and multiplying by `2/(4π²)` and taking the coefficient of `i` gives the result.

</details>

## 4.3 Green's Functions and the iε

A propagator is the response of the field to a point source, from which the response to any source follows by superposition. The Klein–Gordon equation alone does not fix it; the missing information is a boundary condition in time, and Feynman's `iε` is the one quantum field theory needs.

### 4.3.1 A Green's Function Needs a Boundary Condition

A Green's function of the Klein–Gordon operator satisfies

    (□ + m²) G(x) = −iδ⁴(x).

The factor `−i` makes `G` a vacuum expectation value without extra factors. With `G(x) = ∫ d⁴p/(2π)⁴ e^{−ip·x} G̃(p)` and `□e^{−ip·x} = −p² e^{−ip·x}`,

    G̃(p) = i/(p² − m²) = i/((p⁰)² − E_p² ).

#### Poles on the Integration Path

Do the `p⁰` integral first. Each spatial momentum `p` gives an oscillator of frequency `ω = E_p`, and

    G(x) = ∫ d³p/(2π)³ e^{ip·x} G_{E_p}(t),     G_ω(t) = ∫ dk₀/(2π) e^{−ik₀t} i/(k₀² − ω²).

The poles at `k₀ = ±ω` lie on the path of integration, and the integral is undefined until we say how to pass them. This is not a technicality. The equation fixes `G` only up to free solutions, and the route around the poles chooses which free solution to add: a boundary condition in time. Every choice obeys `(d²/dt² + ω²)G = −iδ(t)`: `G` is continuous, its slope jumps by `−i` at `t = 0`, and elsewhere it solves the free equation. A plucked string is the same: the pluck fixes the kink, and the conditions at the ends decide everything else.

**Example 4.17** (Three Green's functions, one jump). `qft.mode_propagator` gives the three standard choices, derived in [§4.3.2](#432-retarded-feynman-and-advanced). One-sided differences give the jump of `dG/dt`, and a second difference the residual of the free equation:

```text
--- Example 4.17: Three Green's functions, one jump
one mode, omega = 1, eps -> 0: jump of dG/dt at t = 0, and |(d^2/dt^2 + omega^2) G| at t = 1.3
  feynman   jump = +0.00000 -1.00000i   residual 4.2e-08
  retarded  jump = +0.00000 -1.00000i   residual 8.0e-08
  advanced  jump = +0.00000 -1.00000i   residual 0.0e+00
```

All three have the jump `−i` and solve the free equation elsewhere: three solutions of one equation.

#### Differences Are Free Solutions

The difference of two Green's functions solves the free equation, and the differences are functions we already know:

    G_R − G_A = ⟨0|[x(t), x(0)]|0⟩ = −i sin(ωt)/ω,     G_F − G_R = ⟨0|x(0)x(t)|0⟩ = e^{iωt}/(2ω).

The commutator and the correlator are exactly the free solutions that convert one boundary condition into another.

**Example 4.18** (Differences are free solutions). At `t = ±2`, `ε → 0`:

```text
--- Example 4.18: Differences are free solutions
    t     G_R - G_A          -i sin(t)          G_F - G_R          e^{+it}/2
  -2.0   +0.00000 +0.90930i   +0.00000 +0.90930i   -0.20807 -0.45465i   -0.20807 -0.45465i
  +2.0   +0.00000 -0.90930i   +0.00000 -0.90930i   -0.20807 +0.45465i   -0.20807 +0.45465i
```

Both differences are smooth across `t = 0`, as free solutions must be.

#### Exercises

**Exercise 4.19.** Derive `D_F(x) = θ(x⁰)D(x) + θ(−x⁰)D(−x)` by closing the `k₀` contour of `i/(k₀² − E_p² + iε)`, and show that `(□ + m²)D_F = −iδ⁴(x)`.

<details><summary>Answer</summary>

The poles are at `k₀ = ±(E_p − iε′)`. For `t > 0`, close below and pick up `−2πi` times the residue at `E_p − iε′`: `e^{−iE_p t}/(2E_p)`. For `t < 0`, close above and pick up `−E_p`: `e^{iE_p t}/(2E_p)`. With `∫ d³p/(2π)³ e^{ip·x}` (and `p → −p` in the second term) these are `D(x)` and `D(−x)`. `∂_t²` acting on the θ-functions leaves `δ(t)` times the jump of `∂_t D_F`, because `D(x) − D(−x)` vanishes at `t = 0`; the jump is `−iδ³(x)` (Exercise 4.10). So `(□ + m²)D_F = −iδ⁴(x)`.

</details>

**Exercise 4.20.** Show that the outgoing Green's function of scattering theory, `(E − H₀ + iε)⁻¹`, is the Fourier transform of a retarded propagator: `∫ dE/(2π) e^{−iEt} i/(E − H₀ + iε) = θ(t) e^{−iH₀t}`.

<details><summary>Answer</summary>

The pole at `E = H₀ − iε` lies below the real axis. For `t > 0`, close below: `(−2πi/2π) · i e^{−iH₀t} = e^{−iH₀t}`. For `t < 0`, close above, where there is no pole: 0. The `+iε` of stationary scattering theory is the statement that the evolution runs forward from the moment the beam is switched on.

</details>

### 4.3.2 Retarded, Feynman and Advanced

Three routes around the poles are worth names, and each has a clear meaning in terms of operators.

#### The Retarded Propagator

Push both poles below the real axis, replacing `k₀` by `k₀ + iε`: `G̃_R = i/((k₀ + iε)² − ω²)`, with poles at `±ω − iε`. For `t < 0`, close the contour above, where `e^{−ik₀t}` decays; it encloses nothing, and `G_R = 0`. For `t > 0`, close below and collect both residues:

    G_R(t) = −i θ(t) sin(ωt)/ω  =  θ(t) ⟨0|[x(t), x(0)]|0⟩.

For the field, `D_R(x) = θ(x⁰)⟨0|[φ(x), φ(0)]|0⟩`, which vanishes for `t < 0` and, by microcausality, outside the light cone. It is the causal response: if `(□ + m²)φ = J`, then `φ = φ₀ + i∫ d⁴y D_R(x − y) J(y)` responds only inside the future cone of the source. A bell rings only after it is struck.

**Example 4.19** (Retarded = θ(t) times the commutator). The commutator from the grid oscillator, times `θ(t)`:

```text
--- Example 4.19: Retarded = theta(t) times the commutator
oscillator, omega = 1: theta(t) <0|[x(t), x(0)]|0> from the grid, against the closed form
  t = -1.0: grid +0.00000 +0.00000i   closed form +0.00000 +0.00000i
  t = +1.0: grid +0.00000 -0.84140i   closed form +0.00000 -0.84147i
  t = +2.0: grid +0.00000 -0.90929i   closed form +0.00000 -0.90930i
```

Being a c-number, the retarded propagator is the classical response function: `i G_R(t) = sin(ωt)/ω` is the displacement after a unit kick.

#### The Feynman Propagator

Feynman's choice is to add `iε` to `k₀² − ω²` itself: `G̃_F = i/(k₀² − ω² + iε)`. The poles move to `k₀ = ±ω′`, `ω′ = √(ω² − iε) ≈ ω − iε/(2ω)`: the positive pole moves *below* the axis and the negative pole moves *above* it. For `t > 0` close below and pick up `+ω′`; for `t < 0` close above and pick up `−ω′`:

    G_F(t) = e^{−iω|t|}/(2ω) = θ(t)⟨0|x(t)x(0)|0⟩ + θ(−t)⟨0|x(0)x(t)|0⟩ = ⟨0|T x(t)x(0)|0⟩.

`T` is the *time-ordering* symbol: it puts the later operator on the left. For the field,

    D_F(x) = ∫ d⁴p/(2π)⁴ i e^{−ip·x}/(p² − m² + iε) = θ(x⁰)D(x) + θ(−x⁰)D(−x) = ⟨0|T φ(x)φ(0)|0⟩.

This is the propagator of every Feynman diagram ([§5.2.1](05-feynman-diagrams.md#521-normal-ordering-and-contractions)), because perturbation theory produces time-ordered products. Unlike `D_R`, it equals `D` outside the light cone, harmlessly, for the reasons of [§4.1.3](#413-where-it-fails-the-amplitude-outside-the-light-cone).

**Example 4.20** (Feynman = the time-ordered product). `⟨0|T x(t)x(0)|0⟩` on the grid; for `t < 0`, `⟨0|x(0)x(t)|0⟩ = ⟨0|x(|t|)x(0)|0⟩` by time translation:

```text
--- Example 4.20: Feynman = the time-ordered product
oscillator, omega = 1: <0|T x(t) x(0)|0> from the grid, against e^{-i omega |t|}/(2 omega)
  t = -2.0: grid -0.20802 -0.45465i   e^(-2i)/2 -0.20807 -0.45465i
  t = +2.0: grid -0.20802 -0.45465i   e^(-2i)/2 -0.20807 -0.45465i
```

Time ordering makes the result depend only on how long the quantum travelled, not on which way.

#### The Advanced Propagator and the Half-and-Half

Push both poles above the axis and the mirror image follows: `G_A(t) = +iθ(−t) sin(ωt)/ω`, nonzero only *before* the source acts, like a ripple that runs inward and vanishes into the stone at the moment it is dropped. Legitimate mathematics, useless for an experiment.

A fourth choice is the *principal value*, the average of passing above and below: `(G_R + G_A)/2 = −i sin(ω|t|)/(2ω)`, on which Wheeler and Feynman tried to build electrodynamics. It is even in `t`, like `G_F`, but equals only `i Im G_F`. It lacks the real part `cos(ωt)/(2ω) = ⟨0|{x(t), x(0)}|0⟩/2`, the part of `D` that the commutator does not see.

**Example 4.21** (Advanced, and the half-and-half).

```text
--- Example 4.21: Advanced, and the half-and-half
    t     G_A               (G_R + G_A)/2     -i sin(|t|)/2     i Im G_F
  -2.0   +0.00000 -0.90930i   +0.00000 -0.45465i   +0.00000 -0.45465i   +0.00000 -0.45465i
  +2.0   +0.00000 +0.00000i   +0.00000 -0.45465i   +0.00000 -0.45465i   +0.00000 -0.45465i
```

| Prescription | poles | lives at | equals |
|---|---|---|---|
| retarded | both below | `t > 0` | `θ(t)⟨[x(t), x(0)]⟩` |
| advanced | both above | `t < 0` | `−θ(−t)⟨[x(t), x(0)]⟩` |
| Feynman | `+ω` below, `−ω` above | all `t`, even | `⟨T x(t)x(0)⟩` |
| principal value | on the axis, averaged | all `t`, even | `(G_R + G_A)/2 = i Im G_F` |

#### Exercises

**Exercise 4.21.** Show that `G_A(t) = G_R(−t)` and `G_F(t) = G_F(−t)` for one mode, and say what each statement means physically.

<details><summary>Answer</summary>

From the closed forms, `G_R(−t) = −iθ(−t) sin(−ωt)/ω = iθ(−t) sin(ωt)/ω = G_A(t)`: the advanced function is the retarded one run backwards. `G_F` depends only on `|t|`: time ordering makes the amplitude depend on the elapsed time, whichever operator came first.

</details>

**Exercise 4.22.** Which of `D_R` and `D_F` vanish at the spacelike point `(1, 2)`? Give the values.

<details><summary>Answer</summary>

`D_R(1, 2) = θ(1)⟨[φ, φ]⟩ = 0` by microcausality. `D_F(1, 2) = D(1, 2) = 2.929840 × 10⁻³` (Example 4.6), not zero. The Feynman propagator is not a causal response function; it is an amplitude, and its spacelike tail cancels in physical quantities in the same way as in the commutator.

</details>

**Exercise 4.23.** A classical unit-mass oscillator is driven by a force `f(t)`. Show that `x(t) = i∫ G_R(t − s) f(s) ds` solves `ẍ + ω²x = f` and is the familiar `∫_{−∞}^{t} sin(ω(t − s))/ω f(s) ds`.

<details><summary>Answer</summary>

`(d²/dt² + ω²) i G_R(t − s) = i(−i)δ(t − s) = δ(t − s)`, so `x` solves the equation. Substituting `G_R = −iθ(t − s) sin(ω(t − s))/ω` gives `i(−i) = 1` times the stated integral, which runs only over past times. The quantum retarded propagator is the classical response function.

</details>

### 4.3.3 Feynman's Reading and the Vacuum

Why does quantum field theory prefer Feynman's choice? It treats particles and antiparticles alike, and it selects the vacuum.

#### Antiparticles Forward in Time

For `t > 0`, `D_F` contains only positive frequencies `e^{−iE_p t}`, propagating forward; for `t < 0` only `e^{+iE_p t}`, negative frequencies propagating backward. Feynman (1949) read a negative-energy solution going backward in time as a positive-energy antiparticle going forward. For a complex field, `⟨0|Tφ(x)φ†(0)|0⟩` at `x⁰ < 0` is `⟨0|φ†(0)φ(x)|0⟩`: an antiparticle created at the earlier point `x` and absorbed at `0`. One function describes both, with no negative-energy states and no Dirac sea: the single-particle problem of the advanced quantum mechanics book, §12.4, solved.

For either sign of `t`, `D_F(t, r) = D(|t| − iε, r)`, with `s² = r² − t² + 2iε|t|`, so

    D_F(x) = m K₁(m√(−x² + iε)) / (4π² √(−x² + iε)).

`D_F` is a function of the invariant `x²` alone: the `+iε` in momentum space becomes `−x² + iε` in position space.

**Example 4.22** (The Feynman propagator depends only on x²). Five points, two values of `x²`:

```text
--- Example 4.22: The Feynman propagator depends only on x^2
D_F(t, r) = D(|t| - i0, r) against the invariant form m K1(m s)/(4 pi^2 s), s = sqrt(-x^2 + i0):
  (+2.000, 1.000)  x^2 = +3.0   D_F = -0.0060867 +0.0133104i   -0.0060867 +0.0133104i
  (-2.000, 1.000)  x^2 = +3.0   D_F = -0.0060867 +0.0133104i   -0.0060867 +0.0133104i
  (+3.000, 2.449)  x^2 = +3.0   D_F = -0.0060867 +0.0133104i   -0.0060867 +0.0133104i
  (+1.000, 2.000)  x^2 = -3.0   D_F = +0.0029298 +0.0000000i   +0.0029298 +0.0000000i
  (+0.000, 1.732)  x^2 = -3.0   D_F = +0.0029298 +0.0000000i   +0.0029298 +0.0000000i
```

The points `(±2, 1)` give the same value, the particle term of Example 4.12: the antiparticle from `(−2, 1)` to the origin has the amplitude of the particle from the origin to `(2, 1)`.

#### The iε Projects onto the Vacuum

With `ω′ ≈ ω − iε/(2ω)`, the Feynman function decays in both time directions, `e^{−iω|t|} e^{−ε|t|/(2ω)}`, as if time had a small negative imaginary part, `t → t(1 − iε)`. Apply `e^{−iHT(1−iε)}` to any state `|ψ⟩ = Σ c_n|n⟩`:

    e^{−iHT(1−iε)}|ψ⟩ = Σ_n c_n e^{−iE_nT} e^{−εE_nT} |n⟩.

Excited states are damped relative to the ground state by `e^{−ε(E_n − E₀)T}`, and after a long time only the vacuum survives: the small friction drains every excitation. This is why the `iε` produces vacuum expectation values, and how the path integral of a second course in quantum field theory picks out `|0⟩`. It is the imaginary-time projection of the advanced quantum mechanics book, §8.3.3, applied gently.

**Example 4.23** (The iε projects onto the vacuum). Displace the oscillator's ground state to `x₀ = 2`. That is a coherent state with `|α|² = x₀²/2 = 2` and Poisson weights `|c_n|² = e^{−2}2ⁿ/n!` (the quantum mechanics book, §5.3.1). After `e^{−iHT(1−iε)}` and normalization the ground-state weight is `exp(−|α|² e^{−2εT})`:

```text
--- Example 4.23: The i eps projects onto the vacuum
ground state displaced to x0 = 2 (|alpha|^2 = 2), evolved with exp(-i H T (1 - i eps)):
   eps     T    eps T    |<0|psi>|^2 grid    exp(-|alpha|^2 e^{-2 eps T})
   0.00    20    0.0      0.13533              0.13534
   0.05    20    1.0      0.76285              0.76287
   0.05    40    2.0      0.96403              0.96403
   0.10    20    2.0      0.96403              0.96403
   0.10    60    6.0      0.99999              0.99999
```

Without damping the vacuum weight stays at `e^{−2} = 0.135`. With it only `εT` matters, and by `εT = 6` the state is the vacuum to `10⁻⁵`.

#### Wick Rotation

The Feynman poles sit in the second and fourth quadrants of the complex `k₀` plane, so the contour can be rotated *counterclockwise* by 90° onto the imaginary axis without crossing a pole. With `k₀ = ik₄` and `t = −iτ`, the oscillating integral becomes a decaying Euclidean one:

    G_F(−iτ) = ∫ dk₄/(2π) e^{−ik₄τ} 1/(k₄² + ω²) = e^{−ω|τ|}/(2ω).

The Euclidean propagator `1/(k_E² + m²)` needs no prescription; the `iε` tells us which way to rotate. This *Wick rotation* links quantum field theory to statistical mechanics, and [§11.2.1](11-running-alpha.md#1121-wick-rotation-and-a-hard-cutoff) uses it to do loop integrals.

**Example 4.24** (Wick rotation: the Euclidean propagator).

```text
--- Example 4.24: Wick rotation: the Euclidean propagator
int dk/(2 pi) e^{ik tau}/(k^2 + omega^2) by Fourier quadrature, against G_F(t = -i tau) = e^{-omega tau}/(2 omega):
  tau = 0.5:  numeric 0.30326533   e^(-tau)/2 0.30326533
  tau = 1.0:  numeric 0.18393972   e^(-tau)/2 0.18393972
  tau = 2.0:  numeric 0.06766764   e^(-tau)/2 0.06766764
```

The oscillation `e^{−iω|t|}` has become the decay `e^{−ωτ}`.

#### Exercises

**Exercise 4.24.** Show that `D_F(t, r) = D(|t| − iε, r)` and derive the invariant form `m K₁(m√(−x² + iε))/(4π²√(−x² + iε))`.

<details><summary>Answer</summary>

For `t > 0`, `D_F = D(x)`, which is the boundary value of `D(t − iε, r)`. For `t < 0`, `D_F = D(−x) = D(−t − iε, r)` with `−t = |t|`. In both cases `s² = r² − (|t| − iε)² = r² − t² + 2iε|t| + ε²`, which is `−x² + iε′` with `ε′ > 0`.

</details>

**Exercise 4.25.** In Example 4.23, what value of `εT` brings the vacuum weight to 0.99?

<details><summary>Answer</summary>

`exp(−2e^{−2εT}) = 0.99` gives `e^{−2εT} = −ln(0.99)/2 = 0.0050252`, so `εT = 2.647`.

</details>

**Exercise 4.26.** Why must the Wick rotation be counterclockwise? What would go wrong with the retarded prescription?

<details><summary>Answer</summary>

The poles are at `+ω − iε′` (fourth quadrant) and `−ω + iε′` (second quadrant). A counterclockwise rotation sweeps the first and third quadrants, which are empty; a clockwise one sweeps the second and fourth and crosses both poles. For the retarded function both poles are in the lower half-plane, one in the third quadrant, so no 90° rotation avoids them: the retarded propagator has no simple Euclidean form.

</details>

## 4.4 One Mode, Three Prescriptions, Numerically

The contour arguments of [Sub chapter 4.3](#43-greens-functions-and-the-iε) take `ε → 0` at the end. Here `ε` stays finite, where everything is exact, and the results are checked by integrating along the real `k₀` axis, with no contour at all.

### 4.4.1 Exact Results at Finite ε

At finite `ε` the poles are off the axis, and `qft.mode_propagator(t, omega, eps, kind)` evaluates each prescription's closed form.

#### Where the Poles Sit

For Feynman's prescription the poles of `1/(k₀² − ω² + iε)` are at `k₀ = ±ω′` with `ω′² = ω² − iε`. Writing `ω′ = a − ib` and matching real and imaginary parts gives `a² − b² = ω²` and `2ab = ε`, so

    ω′ = √((|ω² − iε| + ω²)/2) − i √((|ω² − iε| − ω²)/2) ≈ ω − iε/(2ω) + ε²/(8ω³).

Note the units. In the Feynman prescription `ε` is added to `k₀² − ω²`, has units of frequency squared, and gives the decay rate `ε/(2ω)`. In the retarded and advanced ones it is added to `k₀`, has units of frequency, and is itself the decay rate. Equal values of `ε` are not equal amounts of friction.

**Example 4.25** (Where the Feynman poles sit). For `ω = 1` and `ε = 0.1`:

```text
--- Example 4.25: Where the Feynman poles sit
omega = 1, eps = 0.1: poles of 1/(k0^2 - omega^2 + i eps) at k0 = +-omega'
omega' = sqrt(omega^2 - i eps) = 1.0012461 -0.0499378i
-sqrt((|1 - 0.1i| - 1)/2) = -0.0499378
first order: omega - i eps/(2 omega) = 1 - 0.05i; second order: real part 1 + eps^2/(8 omega^3) = 1.0012500
```

The poles sit `0.0499` below and above the axis; the real part moves only at second order.

#### Residues and Decay Rates

At finite `ε` the residue calculation of [§4.3.2](#432-retarded-feynman-and-advanced) is exact:

    G_F(t) = e^{−iω′|t|}/(2ω′),     G_R(t) = −iθ(t) e^{−εt} sin(ωt)/ω,     G_A(t) = +iθ(−t) e^{εt} sin(ωt)/ω.

**Example 4.26** (Residues by a contour integral). Each residue by a numerical integral round a small circle about the pole:

```text
--- Example 4.26: Residues by a contour integral
t = +2: G = -2 pi i x (residues below the axis), each by a numerical circle integral
  feynman   t = +2: contour -0.1681953 -0.4188412i   closed form -0.1681953 -0.4188412i
  retarded  t = +2: contour +0.0000000 -0.7444698i   closed form +0.0000000 -0.7444698i
  retarded check: -i e^(-0.2) sin 2 = +0.0000000 -0.7444698i
  decay rates: |G_F| ~ e^(-0.0499|t|)   G_R envelope ~ e^(-0.1 t)
```

The circle integrals reproduce the closed forms. With the same `ε = 0.1`, the Feynman function decays half as fast as the retarded one.

#### Approaching ε → 0

As `ε → 0`, `G_F(t) → e^{−iω|t|}/(2ω)`, and the approach is linear in `ε` with a slope given by the chain rule: `dω′/dε = −i/(2ω′)` and `dG_F/dω′ = G_F(−i|t| − 1/ω′)`, so at `ε = 0`

    dG_F/dε = (e^{−iω|t|}/(2ω)) (−i|t| − 1/ω) (−i/(2ω)).

**Example 4.27** (Approaching ε → 0). At `t = 2`:

```text
--- Example 4.27: Approaching eps -> 0
predicted slope dG_F/deps = (e^(-2i)/2)(-2i - 1)(-i/2) = +0.4353978 +0.3506120i
  eps = 0.1    G_F(2) = -0.1681953 -0.4188412i   (G_F - e^(-2i)/2)/eps = +0.39878 +0.35808i
  eps = 0.01   G_F(2) = -0.2037561 -0.4511329i   (G_F - e^(-2i)/2)/eps = +0.43173 +0.35158i
  eps = 0.001  G_F(2) = -0.2076384 -0.4542980i   (G_F - e^(-2i)/2)/eps = +0.43503 +0.35071i
  eps -> 0   G_F(2) = -0.2080734 -0.4546487i   e^(-2i)/2 = -0.2080734 -0.4546487i
```

The limit is `e^{−2i}/2`, with real part `cos(2)/2 = −0.2080734183`. The slope grows with `|t|`: at fixed `ε` the Feynman function is accurate only for `|t| ≪ 2ω/ε`, which is why `ε → 0` is taken at the end of a calculation.

#### Exercises

**Exercise 4.27.** For `ω = 3` and `ε = 0.1`, compute `ω′` and compare its imaginary part with `ε/(2ω)`. Which mode is damped more by the same `ε`, `ω = 1` or `ω = 3`?

<details><summary>Answer</summary>

`ω′ = 3.0000463 − 0.0166664i`, against `ε/(2ω) = 0.0166667`. The higher mode is damped three times less. In the field, every momentum gets the same `ε`, so high-energy modes are damped least: the regulator does nothing to tame the ultraviolet, which is not its job.

</details>

**Exercise 4.28.** Show that `G_F = e^{−iω′|t|}/(2ω′)` satisfies `(d²/dt² + ω′²)G_F = −iδ(t)` exactly. What equation does it satisfy with `ω²` in place of `ω′²`?

<details><summary>Answer</summary>

Away from `t = 0`, `d²G_F/dt² = −ω′²G_F`. The slope jumps from `+iω′/(2ω′) = i/2` to `−i/2`, a jump of `−i`. So `(d²/dt² + ω² − iε)G_F = −iδ(t)`, or `(d²/dt² + ω²)G_F = −iδ(t) + iεG_F`: the `iε` acts as a weak absorptive term proportional to the propagator itself.

</details>

### 4.4.2 Integrating Along the Real Axis

The bluntest test of the contour arguments is to integrate `∫ dk₀/(2π) e^{−ik₀t} G̃(k₀)` along the real axis at finite `ε`.

#### No Contour, Only an Integrand

On the real axis the three prescriptions differ only in where `iε` sits in the integrand, and the integrand has narrow peaks of width about `ε` near `k₀ = ±ω`. The tails decay only like `1/k₀²`, with an oscillating factor. `qft.mode_propagator_numeric` handles the two difficulties separately: QUADPACK's adaptive routine on a finite interval `[−K, K]`, with `K = 4ω + 10` and the near-poles flagged as break points, and the Fourier-weighted routine for the tails beyond `K`:

```python
mid, _ = integrate.quad(lambda k: g(k) * trig(k * t), -cut, cut, points=[-omega, omega],
                        limit=500, epsabs=1e-13, epsrel=1e-12)
right = integrate.quad(g, cut, np.inf, weight=w, wvar=abs(t))[0]
```

Real and imaginary parts, cosine and sine transforms are done separately, so QUADPACK always sees a real function.

**Example 4.28** (No contour: integrating along the real k0 axis).

```text
--- Example 4.28: No contour: integrating along the real k0 axis
omega = 1, eps = 0.1: G(t) = int dk0/(2 pi) e^{-i k0 t} G~(k0) on the real k0 axis
  prescription     t     numeric                       closed form
  feynman      +2.0   -0.1681953 -0.4188412i   -0.1681953 -0.4188412i
  feynman      -2.0   -0.1681953 -0.4188412i   -0.1681953 -0.4188412i
  retarded     +2.0   +0.0000000 -0.7444698i   +0.0000000 -0.7444698i
  retarded     -2.0   +0.0000000 +0.0000000i   +0.0000000 +0.0000000i
  advanced     +2.0   +0.0000000 +0.0000000i   +0.0000000 +0.0000000i
  advanced     -2.0   +0.0000000 -0.7444698i   +0.0000000 -0.7444698i
```

Every entry agrees to `10⁻⁹`. On the real axis there is no contour: where the `iε` sits decides. Added to `k₀² − ω²`, it gives the time-symmetric `e^{−iω′|t|}/(2ω′)`; added to `k₀` itself, its sign picks a response only after `t = 0` (retarded) or only before it (advanced).

#### The Sign of ε Picks the Arrow of Time

Flip the sign of `ε` in Feynman's prescription. Now the pole at `+ω` is above the axis and the one at `−ω` below, and closing the contours gives the *anti-Feynman* function, `G(t) = −e^{iω̄′|t|}/(2ω̄′) = −G_F(t)*`, where `ω̄′ = √(ω² + i|ε|)` is the complex conjugate of the `ω′` of positive `ε`, and `G_F` is taken at `+|ε|`. It is minus the anti-time-ordered product: positive frequencies now run backward. The `iε` is the arrow; reversing it reverses time.

A warning about the closed form. The course's first version of `mode_propagator(t, omega, eps, "feynman")` returned `e^{−iω′|t|}/(2ω′)` with `ω′ = √(ω² − iε)`, the principal square root. For `ε > 0` that root has `Im ω′ < 0` and the formula is the integral. For `ε < 0` the principal root has `Im ω′ > 0`, and the same formula grows like `e^{|Im ω′||t|}`. It no longer equals any contour integral. The general rule is to take the root of `ω′² = ω² − iε` whose imaginary part is negative; for `ε < 0` that is `−ω̄′`, and `e^{−iω′|t|}/(2ω′)` with this root is the anti-Feynman function. The module's `qft.py` now applies this rule. The program keeps the first version as `first_version_mode_propagator`, so that the example can show what the principal root does.

**Example 4.29** (The sign of ε picks the arrow of time). With `ε = −0.1`; the last column is the first version of the closed form:

```text
--- Example 4.29: The sign of eps picks the arrow of time
Feynman form with eps = -0.1, omega = 1: real-axis integral, -conj G_F(+0.1), mode_propagator(eps = -0.1)
  t = +2.0:  +0.1681953 -0.4188412i   +0.1681953 -0.4188412i   -0.2552546 -0.4884719i
  t = -2.0:  +0.1681953 -0.4188412i   +0.1681953 -0.4188412i   -0.2552546 -0.4884719i
```

The real-axis integral, which knows nothing about roots, gives the anti-Feynman value `−G_F(t)*`. The first version's closed form, evaluated blindly at `ε < 0`, gives a different, growing function. So making `ε` negative in that version, as the notebook invites, showed the growing branch rather than the backward-running propagator; the module's `mode_propagator` now picks the `Im ω′ < 0` root and agrees with `mode_propagator_numeric` for both signs, as the program checks.

#### Exercises

**Exercise 4.29.** Why does `mode_propagator_numeric` need a separate routine for the tails? Estimate the error of simply truncating the integral at `|k₀| = K`.

<details><summary>Answer</summary>

Beyond the poles the integrand behaves like `i e^{−ik₀t}/k₀²`. The truncated tail `∫_K^∞ e^{−ik₀t}/k₀² dk₀` is of order `1/(K²|t|)` after one integration by parts; with the `1/(2π)` that is about `4 × 10⁻⁴` for `K = 14` and `|t| = 2`, far above the `10⁻⁹` target. The Fourier-weighted routine integrates the oscillation analytically and leaves a smooth, monotonic `1/k₀²` envelope.

</details>

**Exercise 4.30.** Show that the anti-Feynman function equals `−⟨0|T̄ x(t)x(0)|0⟩`, where `T̄` puts the *earlier* operator on the left.

<details><summary>Answer</summary>

For `t > 0`, `⟨0|x(t)x(0)|0⟩* = ⟨0|x(0)x(t)|0⟩`, which is the anti-time-ordered product. So `−G_F(t)* = −⟨0|T̄ x(t)x(0)|0⟩`, and likewise for `t < 0`. In the `ε → 0` limit this is `−e^{iω|t|}/(2ω)`: negative frequencies forward in time.

</details>

**Exercise 4.31.** Implement the rule "take the root with negative imaginary part" and check that `e^{−iw|t|}/(2w)` with `w² = 1 + 0.1i`, `Im w < 0`, reproduces the real-axis integral `0.1681953 − 0.4188412i` at `t = 2`.

<details><summary>Answer</summary>

The principal root is `ω̄′ = 1.0012461 + 0.0499378i`; the one with negative imaginary part is `w = −ω̄′`. Then `e^{−iw·2}/(2w) = −e^{2iω̄′}/(2ω̄′) = 0.1681953 − 0.4188412i`, as the program confirms. Choosing the sign by `Im w < 0` makes one formula correct for both signs of `ε`, which is what `qft.mode_propagator` does.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- P. Jordan and W. Pauli, *Zur Quantenelektrodynamik ladungsfreier Felder*, Zeitschrift für Physik, 1928.
- R. P. Feynman, *The Theory of Positrons*, Physical Review, 1949.
- G. C. Hegerfeldt, *Remark on causality and particle localization*, Physical Review D, 1974.
- G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed., Cambridge University Press, 1944.
