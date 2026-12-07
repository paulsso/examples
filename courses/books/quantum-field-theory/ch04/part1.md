# Chapter 4 — Causality, Propagators and the Feynman iε

Chapter 3 turned the Klein–Gordon field into an infinite collection of harmonic oscillators, one for each momentum, and its quanta into particles. This chapter asks the first physical question of the new theory: how does the field at one point of spacetime know about the field at another? The answer comes in three closely related functions. The *two-point function* `D(x − y) = ⟨0|φ(x)φ(y)|0⟩` measures how the vacuum's fluctuations at two points are correlated. The *commutator* `[φ(x), φ(y)]` decides whether a measurement at one point can influence a measurement at the other. And the *propagator*, a Green's function of the Klein–Gordon operator, carries a disturbance from where it is made to where it is felt. The propagator will be the line of every Feynman diagram from Chapter 5 on.

Chapter 1 ended with a worry. The amplitude for a particle with Hamiltonian `√(p² + m²)` to travel from the origin to a spacelike point is small but not zero, so a one-particle theory lets a particle outrun light. The field theory keeps that amplitude, as the correlator `D`, and it does not vanish outside the light cone either. What vanishes is the commutator, because the particle's leak forward is cancelled by an antiparticle's leak backward. Seeing exactly how that cancellation works, and why causality is a statement about commutators and not about amplitudes, is the first goal of the chapter.

The second goal is the `iε`. The Fourier transform of the Klein–Gordon Green's function, `i/(p² − m²)`, has two poles sitting on the real `p⁰` axis, and the integral over `p⁰` means nothing until we say how to go around them. Each choice is a boundary condition in time: the retarded propagator responds only after its source, the advanced one only before, and Feynman's choice, `p² − m² + iε`, sends positive frequencies forward in time and negative frequencies backward. A small positive `ε` works like a little friction that damps every mode in both time directions and so picks out the causal ordering. After this chapter you will be able to compute `D` in closed form and numerically, prove microcausality, derive the retarded, advanced and Feynman propagators by contour integration, and check every one of them by integrating along the real axis with no contour at all.

The conventions are those of the whole book: natural units `ħ = c = 1`, the metric `(+, −, −, −)` so that `p·x = Et − p·x`, and the one-particle states `|p⟩ = √(2E_p) a_p†|0⟩` of Chapter 3, normalized as `⟨p|q⟩ = 2E_p (2π)³ δ³(p − q)`. Lengths and times are in units of `1/m` with `m = 1`; for the charged pion, `1/m = 1.414 fm`. The functions of `qft.py` used here are `wightman_function`, `wightman_equal_time_numeric`, `pauli_jordan_numeric`, `pauli_jordan`, `mode_propagator` and `mode_propagator_numeric`, with a few earlier ones (`boost_matrix`, `lattice_kg_stiffness`, `fd_hamiltonian`). The book's program `book/examples/ch04.py` prints and checks every number below, and the notebook `notebooks/ch04-propagators.ipynb` draws the figures that the text describes in words.

## 4.1 The Two-Point Function

The simplest question one can ask about the vacuum of a field is how its fluctuations at two points are related. This sub chapter computes that relation, the two-point function `D`, from the mode expansion, evaluates it in closed form at equal times, and then confronts the uncomfortable fact that it does not vanish outside the light cone.

### 4.1.1 From the Mode Expansion to D(x − y)

The two-point function is built one mode at a time, and each mode is the harmonic oscillator of the quantum mechanics book, Chapter 5. That makes it the right place to start.

#### Only One Ordering of Operators Survives

The Heisenberg-picture field of Chapter 3 is

    φ(x) = ∫ d³p/(2π)³ (1/√(2E_p)) ( a_p e^{−ip·x} + a_p† e^{ip·x} ),   p⁰ = E_p = √(p² + m²),

with `[a_p, a_q†] = (2π)³ δ³(p − q)` and `a_p|0⟩ = 0`. Sandwich the product `φ(x)φ(y)` between vacua. It contains four kinds of terms, `aa`, `aa†`, `a†a` and `a†a†`. Any term with an annihilation operator on the right kills `|0⟩`, and any term with a creation operator on the left kills `⟨0|`. Only `a_p a_q†` survives, and `⟨0|a_p a_q†|0⟩ = (2π)³δ³(p − q)` removes one momentum integral:

    D(x − y) ≡ ⟨0|φ(x)φ(y)|0⟩ = ∫ d³p/((2π)³ 2E_p) e^{−ip·(x−y)}.

The picture is simple. `φ(y)` acting on the vacuum creates a quantum at `y`, in a superposition of all momenta; `φ(x)` then absorbs it at `x`. Equivalently, `D(x − y)` is the overlap of the two states `φ(x)|0⟩` and `φ(y)|0⟩`, a quantum made at `x` and one made at `y`. Each momentum component contributes the phase `e^{−ip·(x−y)}` it accumulates between the two points, weighted by `1/(2E_p)`. Because only one ordering survives, `D(x − y)` is not symmetric: `⟨0|φ(y)φ(x)|0⟩ = D(y − x)`, which is the complex conjugate. The difference between the two orderings will be the commutator of Sub chapter 4.2.

If the field is a mattress of springs, the vacuum is the mattress at rest but still trembling with zero-point motion. `D` asks: when the spring at `y` happens to be displaced up, how likely is the spring at `x` to be displaced up as well, and with what phase lag? Since neighbouring springs are tied together, the answer is not zero.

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

Only `n = 1` contributes, with weight `0.499975 ≈ 1/2`, and the correlator matches `e^{−i}/2` to the grid's accuracy of a few parts in `10⁵`. The even states drop out by parity, and the odd states beyond `n = 1` drop out because `x` changes the number of quanta by exactly one. The field's `D` is a superposition of infinitely many copies of this little calculation, one per momentum.

#### The Invariant Measure

The integration measure `d³p/((2π)³ 2E_p)` looks frame dependent, since `E_p` is the time component of a four-vector. It is not. Write it as a four-dimensional integral restricted to the mass shell:

    ∫ d³p/(2E_p) f(p) = ∫ d⁴p δ(p² − m²) θ(p⁰) f(p).

The proof is one line: `δ(p₀² − E_p²) = [δ(p⁰ − E_p) + δ(p⁰ + E_p)]/(2E_p)`, and `θ(p⁰)` keeps the first root. On the right, `d⁴p` is invariant because a Lorentz transformation has unit determinant, `p²` is invariant by definition, and a proper orthochronous transformation (one continuously connected to the identity, with `Λ⁰₀ ≥ 1`) does not change the sign of `p⁰` for a vector inside the forward light cone. So the measure is invariant, and with it `D`:

    D(Λx) = ∫ d⁴p/(2π)³ δ(p² − m²) θ(p⁰) e^{−ip·Λx} = D(x),

after substituting `p = Λp′` and using `p·Λx = (Λ⁻¹p)·x`. The same measure is why the states of Chapter 3 carry the factor `√(2E_p)`: it turns `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)` into an invariant statement.

The factor `1/(2E_p)` also has a direct geometric meaning. A boost squeezes the momentum-space volume element `d³p` by exactly the ratio of energies, so dividing by the energy undoes the squeeze. A comparison with a map helps: an area on a globe is not preserved by a flat map projection, but the area divided by the local stretch factor is.

**Example 4.2** (The invariant measure d³p/(2E)). Take a random momentum (seed 4) with `m = 1` and boost it along `x` with rapidity `0.8` using `qft.boost_matrix`. The program differentiates the map `p → p′` numerically to get the Jacobian matrix, and compares its determinant with `E′/E`:

```text
--- Example 4.2: The invariant measure d3p/(2E)
p = (-0.651791, -0.174717, +1.663724), E = 2.055076; boost along x, rapidity 0.8
p' = (+0.953397, -0.174717, +1.663724), E' = 2.169670
det(dp'/dp) = 1.05576178   E'/E = 1.05576178
so d3p'/(2E') = d3p/(2E): ratio 1.00000000
```

The volume element grows by 5.6%, and so does the energy, so their ratio is unchanged. For a boost along `x` the calculation can be done by hand: only `p_x` changes, `p′_x = γ(p_x + vE)`, and `∂p′_x/∂p_x = γ(1 + v p_x/E) = γ(E + v p_x)/E = E′/E`.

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

The program gives `−0.20802 − 0.45465i` against `e^{−2i}/2 = −0.20807 − 0.45465i`. The grid's excitation energy is low by `δ = h²/8 ≈ 5.0 × 10⁻⁵`, so the phase lags by `δt ≈ 1.0 × 10⁻⁴`, and `e^{−iωt}e^{iδt}/2 ≈ e^{−2i}(1 + iδt)/2` shifts the real part up by `δt·0.4547 ≈ 4.5 × 10⁻⁵`, as observed. The weight `|⟨0|x|1⟩|² = 0.499975` is low by a similar `h²` amount.

</details>

### 4.1.2 The Equal-Time Correlator

Lorentz invariance lets us compute `D` at spacelike separations in the most convenient frame, the one in which the two points are simultaneous. Then the time drops out and the calculation is a three-dimensional Fourier transform of `1/(2E_p)`.

#### The Angular Integral and K₁

Set `x⁰ − y⁰ = 0` and `r = |x − y|`. Then `e^{−ip·(x−y)} = e^{ip·r}`, and in spherical coordinates around `r` the angular integral is the familiar

    ∫ dΩ e^{ipr cos θ} = 2π ∫_{−1}^{1} d(cos θ) e^{ipr cos θ} = 4π sin(pr)/(pr).

Collecting the factors, `D = (4π/(2π)³) ∫ p² dp sin(pr)/(pr) /(2E_p)`, or

    D(r) = (1/(4π²r)) ∫₀^∞ (p/E_p) sin(pr) dp.

To evaluate it, recognise an integral representation of the modified Bessel function: `∫₀^∞ cos(pr)/√(p² + m²) dp = K₀(mr)`. Differentiating with respect to `r` brings down `−p sin(pr)`, and `K₀′ = −K₁`, so

    ∫₀^∞ (p/E_p) sin(pr) dp = −(d/dr) K₀(mr) = m K₁(mr),     D(r) = m K₁(mr) / (4π²r).

This is what `qft.wightman_function(0, r, m)` returns. The modified Bessel function `K₁(z)` decreases monotonically: it behaves like `1/z` at small argument and like `√(π/2z) e^{−z}` at large argument. It is the three-dimensional cousin of the Yukawa function `e^{−mr}/r`, which appears again in [§4.3.1](#431-a-greens-function-needs-a-boundary-condition).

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

The numerical integral and the Bessel function agree to `10⁻⁸` (relative) at every distance. At `r = 0.1` the massive and massless columns differ by 1.5%; by `r = 4` the massive correlator is twenty times smaller. The value `D(0, 1) = 0.01524648825` is the one `DOCUMENTATION.md` quotes for `wightman_function(0, 1, 1)`.

#### An Integral That Converges Only with Help

The integral for `D(r)` has a trap. At large `p` the factor `p/E_p` tends to 1, so the integrand tends to `sin(pr)`, which does not decay. The integral `∫₀^∞ sin(pr) dp` does not converge in the ordinary sense; its partial integrals `(1 − cos(Pr))/r` oscillate for ever. It has a value only in a generalized sense. The standard one is the *Abel limit*: insert a convergence factor `e^{−εp}`, integrate, and let `ε → 0`:

    ∫₀^∞ e^{−εp} sin(pr) dp = r/(r² + ε²)  →  1/r.

The factor `e^{−εp}` is not an arbitrary trick. It is what a physical measurement does: no detector resolves arbitrarily short wavelengths, so every real correlation function is smeared over some small region, and the smearing damps the high-momentum modes. The answer `1/r` is the limit of all such smearings.

The module uses this once and then avoids the problem. It writes `p/E_p = 1 + (p/E_p − 1)`. The first piece gives `1/r` exactly, the massless correlator. The second piece decays like `−m²/(2p²)`, so its integral converges absolutely, and QUADPACK's Fourier-weighted routine (QAWF) handles it:

```python
def wightman_equal_time_numeric(r, m):
    rest, _ = integrate.quad(lambda p: p / np.sqrt(p * p + m * m) - 1.0, 0.0, np.inf,
                             weight="sin", wvar=r, limlst=200)
    return (1.0 / r + rest) / (4 * np.pi**2 * r)
```

Splitting off the part that a computer cannot do and doing it by hand is a pattern that will return with every divergence in Chapter 11.

**Example 4.4** (An integral that converges only with help). The program evaluates the Abel-regulated integral numerically, and the size of the remainder integrand:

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

The regulated integral approaches `1/r` from below, with an error `ε²/r²`. The remainder integrand falls a hundredfold per decade of `p`, as `−m²/(2p²) + 3m⁴/(8p⁴)`. The mass is what makes the correction converge: the high-momentum modes do not know about `m`, and they reproduce the massless answer.

#### Short Distances and Long Distances

The two limits of `K₁` tell the physics. For `mr ≪ 1`, `K₁(mr) ≈ 1/(mr)`, and

    D(r) ≈ 1/(4π²r²),     mr ≪ 1,

the correlator of a massless field. At distances much shorter than the Compton wavelength `1/m`, the important modes have `p ≫ m`, and for them the mass is negligible. For `mr ≫ 1`, `K₁(z) ≈ √(π/2z) e^{−z}`, and

    D(r) ≈ (m/(4π²r)) √(π/(2mr)) e^{−mr},     mr ≫ 1.

The vacuum fluctuations are correlated over about one Compton wavelength and then die off exponentially. The mass sets the correlation length, exactly as it sets the range of the Yukawa force: for the pion, the lightest hadron, that length is 1.414 fm, the size of a nucleon.

The mattress picture makes this concrete. A massless field is a mattress whose springs are tied only to each other; pushing one down drags its neighbours along with a dip that fades slowly, like a power. The mass term is an extra spring tying each point to the floor. Now a dip is pulled back towards zero not only by its neighbours but locally, and it fades exponentially, within a distance `1/m`.

**Example 4.5** (Short distance and long distance). The program prints the ratio of `D` to each limiting form:

```text
--- Example 4.5: Short distance and long distance
    r    D/(massless) = mr K1(mr)    D/(leading e^{-mr} form)
   0.1       0.985384                2.747737
   1.0       0.601907                1.305462
   4.0       0.049934                1.087638
charged pion: 1/m = hbar c/(m c^2) = 1.4138 fm; D falls by e^-1 per 1.414 fm at large r
```

The massless form is good to 1.5% at `r = 0.1` and wrong by a factor 20 at `r = 4`. The exponential form is useless at `r = 0.1`, off by 31% at `r = 1`, and good to 9% at `r = 4`; its approach to 1 is slow, like `1 + 3/(8mr)`, which Exercise 4.5 examines. Neither form is accurate near `r = 1/m`, where the crossover happens, and there the full Bessel function is needed.

#### Exercises

**Exercise 4.4.** Use `K₁(x) = 1/x + (x/2)(ln(x/2) + γ − ½) + O(x³ ln x)`, with `γ = 0.5772…` Euler's constant, to show that `D(r)/(1/(4π²r²)) = mr K₁(mr) → 1 + (x²/2)(ln(x/2) + γ − ½)` for `x = mr ≪ 1`, and evaluate it at `mr = 0.01`.

<details><summary>Answer</summary>

Multiply the expansion by `x`. At `x = 0.01` the program gives `mr K₁(mr) = 0.999739`, equal to the series to `10⁻⁸`: within `3 × 10⁻⁴` of the massless value. The correction is of order `(mr)² ln(mr)`. The logarithm means it cannot be expanded in powers of `m²`, a first sign that the massless limit of a massive field is subtle.

</details>

**Exercise 4.5.** Compare `D(10)` with its leading large-distance form `(m/(4π²r))√(π/(2mr)) e^{−mr}`, and explain the 3.6% difference.

<details><summary>Answer</summary>

The ratio is 1.036418. The asymptotic (Hankel) series of `K₁` is `√(π/2x) e^{−x} [1 + 3/(8x) − 15/(128x²) + …]`, and at `x = 10` it sums to 1.036419 by the `1/x⁵` term. The 3.6% is mostly the first correction, `3/(8x) = 3.75%`, reduced by the next terms. The series is asymptotic, not convergent: at fixed `x` its terms eventually grow.

</details>

**Exercise 4.6.** Show directly from the Abel limit that the massless correlator is `1/(4π²r²)`. Why does a massless field have power-law rather than exponential correlations?

<details><summary>Answer</summary>

For `m = 0`, `p/E_p = 1`, and `D = (1/(4π²r)) ∫₀^∞ sin(pr) dp = (1/(4π²r))(1/r)`. With no mass there is no length scale in the problem, so `D` can only be a power of `r`, fixed by dimensions: a scalar field has dimension of mass in four spacetime dimensions, so `D` has dimension mass², that is, `1/r²`. An exponential needs a scale to put in the exponent, and `1/m` is the only one.

</details>

### 4.1.3 Where It Fails: The Amplitude Outside the Light Cone

Here is the uncomfortable part. `D(x − y)` is the amplitude for a quantum created at `y` to be found at `x`, and it does not vanish when `x − y` is spacelike. This section shows that numerically, connects it to the leaking amplitude of Chapter 1, and explains why it does no harm.

#### A Spacelike Tail That Does Not Vanish

Lorentz invariance says that `D(x)` depends only on the invariant `x² = t² − r²` (and, inside the light cone, on the sign of `t`). For spacelike `x`, every such point can be boosted to a frame in which it is simultaneous with the origin, so `D` at any spacelike point equals the equal-time correlator at `r = √(−x²)`:

    D(t, r) = m K₁(ms)/(4π²s),     s = √(r² − t²),     r > |t|.

**Example 4.6** (Boost to the simultaneous frame). The point `(t, r) = (1, 2)` is spacelike, with `x² = −3`. A boost with velocity `−t/r = −1/2` makes it simultaneous. The program does the boost with `qft.boost_matrix`, then evaluates the equal-time momentum integral at the new separation and compares it with the closed form at the old point:

```text
--- Example 4.6: Boost to the simultaneous frame
x - y = (t, r) = (1, 2): interval x^2 = -3.000000
boost with rapidity -0.549306 (v = -0.5000): (t', x') = (+0.000000, 1.732051)
equal-time k-integral at r = sqrt 3:   D = 2.929840e-03
closed form m K1(m s)/(4 pi^2 s) at (1, 2): D = 2.929840e-03  (not zero)
```

The two numbers agree: `D` is the same in both frames, as invariance demands, and it is `2.93 × 10⁻³`, about a fifth of its value at `r = 1` and time zero. Nothing in `D` itself removes the spacelike tail.

#### The Chapter 1 Amplitude Inside D

Chapter 1 studied the one-particle Hamiltonian `H = √(p² + m²)` and the amplitude for a particle released at the origin to be found at `x` a time `t` later,

    U(t, x) = ⟨x|e^{−iHt}|0⟩ = ∫ d³p/(2π)³ e^{ip·x − iE_p t}.

Compare it with `D`. The only differences are the factor `1/(2E_p)` and the sign convention of the spatial phase, which does not matter after the angular integral. A time derivative of `D` brings down `−iE_p`, which cancels the `1/E_p`:

    U(t, r) = 2i ∂D/∂t.

With `D = m K₁(ms)/(4π²s)` and the Bessel identity `d(K₁(z)/z)/dz = −K₂(z)/z`, this gives the closed form of Chapter 1, `U = i m² t K₂(ms)/(2π²s²)`, which `qft.sqrt_hamiltonian_amplitude` evaluates. The field-theory correlator *is* the one-particle amplitude, with the relativistically invariant normalization. Field theory did not make the leak go away; it reinterpreted it.

**Example 4.7** (The Chapter 1 amplitude inside D). The program differentiates `qft.wightman_function` numerically in `t` and compares with the Chapter 1 function:

```text
--- Example 4.7: The Chapter 1 amplitude inside D
at (t, r) = (1, 2): 2i dD/dt (central difference, dt = 1e-4) = +0.0000000 +0.0065903i
U = i m^2 t K2(ms)/(2 pi^2 s^2), s = sqrt 3          = +0.0000000 +0.0065903i
```

At the spacelike point `(1, 2)` the particle's amplitude to be there is `0.0066i`, small but not zero, and the same number comes out of `D`. This number reappears in [§4.2.2](#422-particles-antiparticles-and-a-cancellation), where it sets the rate at which the regulated commutator vanishes.

#### Correlated, Entangled and Still Causal

The resolution is that `D` is not a signal. It is a correlation. The vacuum is a single quantum state of the whole field, and like the singlet state of two spins it is *entangled*: the fluctuations at two points are linked, even at spacelike separation. Measure `φ` at `x` and you learn something about what a measurement at `y` will give; but nothing you *do* at `x` changes the probabilities at `y`.

Causality is therefore a statement about *commutators*, not amplitudes. Suppose Alice at `x` acts on the field with any unitary built from `φ(x)`, or measures it, and Bob at `y` then measures an observable `B` built from `φ(y)`. If `[φ(x), φ(y)] = 0`, Alice's operation commutes with `B`, and the expected value Bob sees, averaged over Alice's outcomes, is unchanged (Exercise 4.8). These are correlations without signalling, of exactly the kind found for Bell pairs in the quantum mechanics book, §12.4.3: two notebooks compared afterwards show correlations, but neither notebook alone carries a message.

The mattress makes the point concrete. In its ground state, every spring trembles, and since the springs are tied together, the trembling of one is correlated with the trembling of its neighbours, and more weakly with springs far away. That correlation is a property of the shared ground state. It does not mean that a push on one spring is felt at once by a distant one; the push travels at a finite speed through the springs.

**Example 4.8** (The vacuum of a chain of springs is correlated). A chain makes the correlation a matter of linear algebra. Take the Klein–Gordon field on a periodic one-dimensional lattice with spacing `a`, as in Chapter 2: the variables `q_j = √a φ_j` are unit-mass oscillators coupled by the stiffness matrix `K` of `qft.lattice_kg_stiffness`. The ground state of such a chain is Gaussian, with `⟨q q^T⟩ = ½K^{−1/2}`, the matrix version of `⟨x²⟩ = 1/(2ω)`. So `⟨φ_iφ_j⟩ = (K^{−1/2})_{ij}/(2a)`. In one space dimension the continuum correlator is `D(r) = ∫ dp/(2π) e^{ipr}/(2E_p) = K₀(mr)/(2π)`. The program diagonalizes `K` for 1200 sites with `a = 0.05`:

```text
--- Example 4.8: The vacuum of a chain of springs is correlated
periodic chain, spacing a = 0.05, 1200 sites (length 60), m = 1, in 1 + 1 dimensions
    r    lattice <phi(0) phi(r)>   continuum K0(mr)/(2 pi)   ratio
   0.5      1.470542e-01            1.471259e-01        0.99951
   1.0      6.699417e-02            6.700812e-02        0.99979
   2.0      1.812647e-02            1.812677e-02        0.99998
   4.0      1.776524e-03            1.776118e-03        1.00023
```

The springs at distance 4 are still correlated, at the level `1.8 × 10⁻³`, in the exact ground state of a perfectly local Hamiltonian, where each spring is coupled only to its two neighbours. The lattice matches the continuum to a few parts in `10⁴`, with an `O(a²)` error largest at short distance. Locality of the dynamics and correlation of the state are different things.

#### Exercises

**Exercise 4.7.** Derive `U(t, r) = 2i ∂D/∂t` from the two integrals, and use it with `D = m K₁(ms)/(4π²s)` to recover `U = i m² t K₂(ms)/(2π²s²)`.

<details><summary>Answer</summary>

`∂_t e^{−iE_p t} = −iE_p e^{−iE_p t}`, so `2i ∂_t D = 2i(−i)∫ d³p E_p/((2π)³ 2E_p) e^{…} = ∫ d³p/(2π)³ e^{…} = U`. For the closed form, `∂s/∂t = −t/s`, and `d/ds [K₁(ms)/s] = m² d/dz[K₁(z)/z] = −m² K₂(z)/z` with `z = ms`. So `∂_t D = (m/(4π²))(−t/s)(−m K₂(ms)/s) = m² t K₂(ms)/(4π²s²)`, and `U = 2i ∂_t D = i m² t K₂(ms)/(2π²s²)`.

</details>

**Exercise 4.8.** Let `A` be an observable at `x` and `B` one at `y`, with `[A, B] = 0`. Alice measures `A`, with projectors `P_a`, and does not tell Bob the result. Show that Bob's expectation value of `B` is the same as if Alice had done nothing. Then show that the same holds if Alice applies a unitary `e^{iλA}`.

<details><summary>Answer</summary>

After Alice's unread measurement the state is `ρ′ = Σ_a P_a ρ P_a`. Then `Tr(ρ′B) = Σ_a Tr(ρ P_a B P_a) = Σ_a Tr(ρ B P_a P_a) = Tr(ρ B Σ_a P_a) = Tr(ρB)`, using `[P_a, B] = 0` (the projectors are functions of `A`), `P_a² = P_a` and `Σ P_a = 1`. For the unitary, `Tr(e^{iλA}ρe^{−iλA}B) = Tr(ρ e^{−iλA}Be^{iλA}) = Tr(ρB)`. Both steps fail if `[A, B] ≠ 0`, which is why causality requires the commutator, not the correlator, to vanish.

</details>

**Exercise 4.9.** Predict the lattice-to-continuum ratio of Example 4.8 at `r = 1` for spacing `a = 0.1` (600 sites), assuming the error is `O(a²)`, and check it.

<details><summary>Answer</summary>

At `a = 0.05` the ratio is `1 − 2.08 × 10⁻⁴`. Doubling `a` should quadruple the deficit, to `8.3 × 10⁻⁴`, a ratio of `0.99917`. The program finds `0.99917`. The lattice dispersion `ω² = m² + (4/a²) sin²(ka/2)` differs from the continuum by `−k⁴a²/12`, an `a²` effect, which is where the scaling comes from.

</details>

