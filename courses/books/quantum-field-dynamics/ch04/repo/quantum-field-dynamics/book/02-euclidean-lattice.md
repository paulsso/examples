# Chapter 2 — Euclidean Field Theory and Statistical Mechanics

Chapter 1 built the path integral of a field and found its weak point at once. Every mode of a Minkowski path integral contributes a factor `∫dx e^{iax²/2}`, an integral whose integrand has modulus 1 everywhere. It converges only because its oscillations cancel, and an infinite product of such factors defines nothing by itself. This chapter removes the problem by turning the time axis through 90° in the complex plane before doing any integral. After the turn, the oscillating weight `e^{iS}` becomes a real, damped weight `e^{−S_E}`. A path integral with a real positive weight is a probability distribution, and a field theory with such a weight is a problem in classical statistical mechanics. That identification is the subject of the chapter, and the rest of the book stands on it: the renormalization group of [Chapter 6](06-renormalization-group.md) is a statement about coarse-graining a statistical system, the critical phenomena of Chapter 7 are field theories in disguise, and the lattice simulations of Chapter 12 compute quantum field theory by sampling a Boltzmann distribution.

The chapter works through four ideas. Sub chapter 2.1 makes the Wick rotation precise, explains why the Feynman `iε` allows it, and fixes the Euclidean conventions used for the rest of the book. Sub chapter 2.2 builds the dictionary between quantum and statistical physics: a trace `Tr e^{−βH}` is a path integral over fields periodic in imaginary time, fermions need antiperiodic ones, a temperature is a finite length of imaginary time, and a mass is an inverse correlation length. Sub chapter 2.3 puts the free field on a one-dimensional lattice, where everything can be done exactly, and finds the first place where a naive reading fails: the mass that appears in the lattice action is not the mass that a correlator measures. Sub chapter 2.4 rewrites the lattice path integral as the power of a transfer matrix and recovers the Hamiltonian from it, which is how a Euclidean theory remembers that it came from a quantum one.

After the chapter you will be able to rotate a Minkowski integral into a Euclidean one and say when the rotation is allowed; write the partition function of a quantum system as a periodic path integral and evaluate it as a determinant; compute the free lattice propagator in closed form by residues and read a mass off a correlator the way lattice practitioners do; explain why the bare mass of a lattice action must be tuned with the spacing; and build and diagonalize a transfer matrix, recognising in it the oscillator Hamiltonian and the Ising chain alike. The single most useful sentence of the chapter is this one: *a quantum field theory in `d` spacetime dimensions at temperature `T` is a classical statistical system in `d` dimensions, one of which has length `1/T`.*

Units are natural, `ħ = c = 1`, and `k_B = 1` where a temperature appears. From §2.1.2 on, the signature is Euclidean (metric `δ_μν`) unless a line says otherwise. Lattice quantities are in lattice units unless stated. The chapter's notebook, `notebooks/ch02-euclidean-lattice.ipynb`, plots the propagators, effective masses, mass shift and free energy described below. The program `book/examples/ch02.py` prints and checks every number quoted in the examples.

## 2.1 The Wick Rotation

The Wick rotation is a change of integration contour, nothing more. Its power comes from where it lands: on integrals whose integrands are positive and decaying, which can be evaluated, bounded, sampled and put on a computer. This sub chapter performs the rotation twice, once on the field variable of a single mode and once on the energy variable of a propagator. It then writes down the Euclidean action and the conventions that go with it, and asks what Euclidean correlators, the Schwinger functions, know about the Minkowski world.

### 2.1.1 Rotating the Time Contour

The idea is old and simple. An integral of an analytic function does not change when its contour is deformed, provided the deformation crosses no singularity and the contributions at infinity vanish. The rotation exploits this freedom to swap an oscillating integrand for a damped one.

#### From Oscillating to Damped Weights

Write the Minkowski action of a scalar field with a potential `V(φ)` in the mostly-minus signature of the quantum field theory book:

    S_M = ∫dt d³x [½φ̇² − ½(∇φ)² − ½m²φ² − V(φ)].

The path integral weight is `e^{iS_M}`. Now substitute `t = −iτ` with `τ` real. Then `dt = −i dτ` and `∂_t = i∂_τ`, so `φ̇² = (∂_tφ)² = −(∂_τφ)²`. Every term in the bracket picks up the same sign:

    i S_M = i(−i) ∫dτ d³x [−½(∂_τφ)² − ½(∇φ)² − ½m²φ² − V(φ)] = −S_E,

    S_E = ∫ dᵈx [½ ∂_μφ ∂_μφ + ½m²φ² + V(φ)],      Z[J] = ∫ Dφ e^{−S_E + ∫Jφ}.

The time derivative and the space derivatives now enter with the same sign, so the four coordinates `x = (τ, 𝐱)` are on an equal footing, and `∂_μφ∂_μφ = (∂_τφ)² + (∇φ)²` is a sum of squares. That is the meaning of "Euclidean": the Minkowski interval `t² − |𝐱|²` has become the Euclidean `τ² + |𝐱|²` up to sign. For a potential bounded below, `S_E` is bounded below, so the weight `e^{−S_E}` lies between zero and a constant. It is a Boltzmann factor.

The same rotation, done to a single integration variable, is what Chapter 1 used to rescue one oscillating mode. The mode integral `I = ∫dx e^{iax²/2}` can be computed along any ray `x = e^{iθ}s` with `0 < θ < π/2`. Along such a ray the exponent is `iae^{2iθ}s²/2`, whose real part `−a sin(2θ)s²/2` is negative, so the integrand decays like a Gaussian. Cauchy's theorem says that the value does not depend on `θ`, because the wedge between the real axis and the ray contains no singularity and the arcs at infinity contribute nothing. At `θ = π/4` the integrand is `e^{iπ/4}e^{−as²/2}`, a real Gaussian times a constant phase.

**Example 2.1** (One mode, rotated in the field variable). The program integrates `e^{ix²/2}` numerically along five rays and compares with the closed form `√(2π) e^{iπ/4}`:

```text
--- Example 2.1: One mode, rotated in the field variable
I = int exp(i x^2/2) dx along the ray x = e^(i theta) s:
  theta = 1pi/16: I = 1.77245385 + 1.77245385i
  theta = 2pi/16: I = 1.77245385 + 1.77245385i
  theta = 3pi/16: I = 1.77245385 + 1.77245385i
  theta = 4pi/16: I = 1.77245385 + 1.77245385i
  theta = 6pi/16: I = 1.77245385 + 1.77245385i
  sqrt(2 pi) e^(i pi/4) = 1.77245385 + 1.77245385i
  at theta = pi/4 the integrand is e^(i pi/4) e^(-s^2/2): integral/e^(i pi/4) = 2.50662827
```

Every ray gives the same number to eight decimals, and at `θ = π/4` the integral is `√(2π) = 2.50662827` times the phase. Along the real axis, where `θ = 0`, the same integral converges only conditionally (Chapter 1 found a truncation error that falls as slowly as `2/L`); a rotation by any positive angle makes it absolutely convergent. The rotation does not change the answer. It changes how hard the answer is to get.

A picture helps. On the real axis the integrand is a spinning arrow of unit length; the integral is the sum of arrows that point in every direction, and it is small only because of near-perfect cancellation. On the rotated ray the arrows shrink as they go out, and at `θ = π/4` they all point the same way. Summing arrows that agree is easy; summing arrows that almost cancel is the hardest thing a computer can be asked to do.

#### The iε Chooses the Direction

For a single mode, rotating clockwise or counterclockwise looks equally reasonable. For a propagator it is not, and the Feynman `iε` decides. In momentum space the time-ordered propagator of a mode of frequency `ω = √(𝐤² + m²)` contains the energy integral

    ∫ dk₀ / (k₀² − ω² + iε).

The poles sit at `k₀ = ±√(ω² − iε) ≈ ±(ω − iε/2ω)`: one just below the positive real axis, in the fourth quadrant, and one just above the negative real axis, in the second quadrant (the quantum field theory book, §4.3.3, located them the same way). Rotate the contour to the ray `k₀ = e^{iθ}s`. A *counterclockwise* rotation sweeps through the first and third quadrants, which are free of poles, and the integrand falls as `1/k₀²`, so the arcs at infinity vanish. At `θ = π/2` the contour lies on the imaginary axis: `k₀ = ik₄`, `dk₀ = i dk₄`, and `k₀² − ω² = −(k₄² + ω²)`. The integral becomes

    ∫ dk₀/(k₀² − ω² + iε) = −i ∫ dk₄/(k₄² + ω²) = −iπ/ω,

with no `iε` left: the Euclidean denominator `k₄² + ω²` never vanishes. A *clockwise* rotation sweeps the second and fourth quadrants and drags the contour across both poles.

**Example 2.2** (The iε picks the direction of rotation). The program integrates `1/(k₀² − ω²)` along lines through the origin at four counterclockwise angles and two clockwise ones, with `ω = 1`. Off the real axis no `iε` is needed. It also integrates along the real axis itself with a finite `ε = 10⁻³` and compares with the exact value `−iπ/√(1 − iε)`:

```text
--- Example 2.2: The iepsilon picks the direction of rotation
J = int dk0 / (k0^2 - omega^2 + i eps) along k0 = e^(i theta) s, omega = 1:
  theta =  pi/8: J = +0.00000000 -3.14159265i
  theta =  pi/4: J = +0.00000000 -3.14159265i
  theta = 3pi/8: J = +0.00000000 -3.14159265i
  theta =  pi/2: J = +0.00000000 -3.14159265i
  theta = -pi/8: J = +0.00000000 +3.14159265i
  theta = -pi/4: J = +0.00000000 +3.14159265i
  real axis, eps = 1e-3:  J = +0.00157080 -3.14159148i
     exact -i pi/sqrt(1 - i eps) = +0.00157080 -3.14159148i
  -i pi/omega = -3.14159265i (counterclockwise);  +i pi/omega after a clockwise turn
```

All counterclockwise rotations give `−iπ/ω`, the Feynman answer. The clockwise ones give `+iπ/ω`, the opposite sign, because they have crossed the two poles (Exercise 2.2 does the residue bookkeeping). The real-axis integral with a small `ε` agrees with the counterclockwise result up to terms of order `ε`. This is the content of Wick's observation (Wick 1954): the `iε` that encodes causality is exactly the instruction that makes the rotation to imaginary energy, and hence imaginary time, legal. The pairing `k₀ = ik₄` with `t = −iτ` keeps the phase `k₀t = k₄τ` real, so the Fourier factor `e^{−ik₀t}` turns into `e^{−ik₄τ}`, an ordinary Fourier factor of a Euclidean integral.

The quantum field theory book, §4.3.3, met the same rotation from the other side, as the friction `iε` that damps every excited state and projects onto the vacuum. Here it is the statement that the Feynman propagator is the boundary value of an analytic function of `k₀` in the quadrants that the rotation sweeps.

#### The Euclidean Action

Once the rotation is made, the weight `e^{−S_E}` has a direct reading. A field configuration is likely when its Euclidean action is small, and the action is small when the field is smooth (small gradients) and close to the minimum of the potential. Every term in `S_E` is a penalty: the gradient term penalizes variation from point to point, the mass term penalizes large values, and the potential penalizes whatever the interaction dislikes. There is no cancellation left anywhere. In Minkowski space, a rough path and a smooth path both had weight of modulus 1 and differed only by a phase; in Euclidean space the rough one is exponentially suppressed.

On a lattice of spacing `a` the integral becomes a sum and the derivative a difference, as §2.3.1 sets out in detail. In one dimension, `S_E = Σ_n a[½((φ_{n+1} − φ_n)/a)² + ½m²φ_n²]`, which is the quadratic form `½φᵀAφ` with the matrix `A` that the module's `free_field_kernel` builds.

**Example 2.3** (The Euclidean action of two paths). Take eight periodic sites with `m = 1`, `a = 0.5`, and compare a smooth path, one period of a cosine, with the roughest possible one, `(−1)ⁿ`. The program evaluates `S_E` both as `½φᵀAφ` and term by term:

```text
--- Example 2.3: The Euclidean action of two paths
N = 8, m = 1, a = 0.5:
  path                  sum phi^2   1/2 phi.A.phi   term by term   weight e^(-S_E)
  smooth cos(2 pi n/8)    4.0         3.343146        3.343146     3.533e-02
  rough (-1)^n            8.0        34.000000       34.000000     1.714e-15
```

Both methods agree, and so do the hand values. For a cosine of wavenumber `k = 2π/N`, the sum of squared differences is `(N/2)·4 sin²(π/N)`, so `S_E = (N/4a)(4 sin²(π/8) + m²a²) = 4 × 0.835786 = 3.343146`. For the alternating path every difference is 2, so `S_E = (1/2a)(4N + m²a²N) = 34`. The rough path has twice the `Σφ²` of the smooth one, but ten times the action, and its weight is `10⁻¹⁵` against `0.035`. The Euclidean weight is a strong smoothing filter.

A caution belongs here, and Chapter 12 returns to it. *Typical* configurations of a continuum Euclidean field are not smooth: the advanced quantum mechanics book, §8.4.2, showed that typical paths of the quantum-mechanical path integral are as rough as Brownian motion. The weight suppresses each individual rough path, but there are vastly more rough paths than smooth ones, and the balance between weight and number is exactly what makes field theory interesting.

#### Exercises

**Exercise 2.1.** Show that the rotation `t = −iτ` turns the Schrödinger evolution operator `e^{−iHt}` into `e^{−Hτ}`, and explain why `t = +iτ` would be useless for a Hamiltonian bounded below but not above.

<details><summary>Answer</summary>

With `t = −iτ`, `−iHt = −iH(−iτ) = −Hτ`. In the energy eigenbasis `e^{−Hτ}` multiplies each component by `e^{−E_nτ}`, which is bounded for `τ > 0` because the `E_n` are bounded below. The opposite choice gives `e^{+Hτ}`, which multiplies high-energy components by an unbounded factor; in the path integral it gives the weight `e^{+S_E}`, and every integral diverges.

</details>

**Exercise 2.2.** The lines at `θ = π/4` and `θ = −π/4` of Example 2.2 bound a "bow tie" of two wedges, one around the positive real axis and one around the negative real axis. Show that `J(−π/4) − J(π/4) = 2πi/ω` by residues. Why would comparing `θ = π/2` with `θ = −π/2` prove nothing?

<details><summary>Answer</summary>

The right wedge contains the pole at `ω − iε′`, with residue `+1/(2ω)`; the left wedge contains the pole at `−ω + iε′`, with residue `−1/(2ω)`. Going out along one line and back along the other traverses the right wedge counterclockwise and the left wedge clockwise, so `J(−π/4) − J(π/4) = 2πi[1/(2ω) − (−1/(2ω))] = 2πi/ω`, which is `iπ/ω − (−iπ/ω)` as printed. The residues would cancel if both wedges were traversed the same way; the opposite orientations make them add. The lines at `θ = ±π/2` are the same line, the imaginary axis, traversed in opposite directions, so their integrals differ by a sign whatever the poles do.

</details>

**Exercise 2.3.** Show that for any real configuration on the periodic 1D lattice, `S_E ≥ ½m²a Σ_n φ_n²`, with equality only for a constant field. What does this say about the integrability of `e^{−S_E}`?

<details><summary>Answer</summary>

`S_E = Σ_n [(φ_{n+1} − φ_n)²/(2a) + ½m²aφ_n²]` and the first term is a sum of squares, zero only when all `φ_n` are equal. So `e^{−S_E} ≤ e^{−m²aΣφ²/2}`, a Gaussian in every direction, and the integral over all `φ_n` converges absolutely for `m > 0`. At `m = 0` the constant mode has zero action and the integral diverges, which is the lattice form of the zero mode that §2.3.3 and Exercise 2.20 meet again in two dimensions.

</details>

### 2.1.2 Euclidean Conventions and Schwinger Functions

Having rotated, we fix the conventions for the rest of the book and ask the converse question: given only Euclidean correlation functions, can we recover the quantum theory they came from?

#### Metric, Momenta and the Propagator

From here on, unless stated otherwise: `x = (τ, 𝐱)` with `τ = x₄`, the metric is `δ_μν`, and `p² = p₄² + |𝐩|² ≥ 0`. The free action `½∫(∂φ)² + ½m²∫φ²` has the kinetic operator `−∂² + m²`, and its inverse, the Euclidean propagator, is

    G(x − y) = ⟨φ(x)φ(y)⟩ = ∫ dᵈp/(2π)ᵈ e^{ip·(x−y)} / (p² + m²).

The denominator is at least `m²`, so there are no poles on the integration contour and no prescription is needed. Compared with the Minkowski propagator `i/(p² − m² + iε)`, three things have changed: the `i` in the numerator is gone, the sign of `p²` is reversed, and the `iε` is gone. Each change has a reason. The `i` came from the oscillating weight, the sign from the metric, and the `iε` from the poles that are now off the contour.

A beautiful representation of the Euclidean propagator makes the diffusion analogy exact. Write `1/(p² + m²) = ∫_0^∞ ds e^{−s(p² + m²)}`, a "Schwinger proper-time" integral. The Fourier transform of `e^{−sp²}` in `d` dimensions is the heat kernel `(4πs)^{−d/2} e^{−x²/(4s)}`: the probability density of a particle that diffuses with unit diffusion constant for a time `s`. So

    G(x) = ∫_0^∞ ds (4πs)^{−d/2} e^{−sm² − x²/(4s)}.

The propagator is the total time a diffusing particle, started at the origin, spends at `x`, when it dies at rate `m²`. In four dimensions the integral gives `G(r) = m K₁(mr)/(4π²r)` with `K₁` a modified Bessel function. At short distance `K₁(z) ≈ 1/z` and the propagator is the massless `1/(4π²r²)`; at long distance `K₁(z) ≈ √(π/2z) e^{−z}` and it decays exponentially with rate `m`.

**Example 2.4** (The 4D Euclidean propagator as a diffusion kernel). The program evaluates the proper-time integral by quadrature and compares it with `m K₁(mr)/(4π²r)` from SciPy:

```text
--- Example 2.4: The 4D Euclidean propagator as a diffusion kernel
G(r) = int_0^inf ds (4 pi s)^(-2) e^(-s m^2 - r^2/(4 s)), m = 1:
    r     proper time     m K1(m r)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)
   0.1   2.49600804e+00   2.49600804e+00         2.53302959e+00
   0.5   8.39162875e-02   8.39162875e-02         1.01321184e-01
   1.0   1.52464883e-02   1.52464883e-02         2.53302959e-02
   2.0   1.77142209e-03   1.77142209e-03         6.33257398e-03
   4.0   7.90526802e-05   7.90526802e-05         1.58314349e-03
  r = 4: G/[sqrt(pi/(2r)) e^(-r)/(4 pi^2 r)] = 1.087638 (-> 1 as r -> infinity)
```

The two columns agree to all printed digits. At `r = 0.1` the massive propagator is within 1.5% of the massless one: at distances much shorter than `1/m`, the mass does not matter. At `r = 4` it is 20 times smaller than the massless value: the exponential `e^{−mr}` has taken over. The last line compares with the leading asymptotic form; the remaining 8.8% is the first correction `1 + 3/(8mr) − …` of the Bessel function's expansion. The lesson for the rest of the chapter is that *the mass sets the distance over which correlations die*. In statistical language, `1/m` is a correlation length.

#### Schwinger Functions

The Euclidean correlators `S_n(x₁, …, x_n) = ⟨φ(x₁)⋯φ(x_n)⟩_E`, computed with the weight `e^{−S_E}`, are called **Schwinger functions**. They are the Minkowski correlators continued to imaginary time. To see what they contain, take a quantum system with Hamiltonian `H`, ground state `|0⟩` of energy `E₀`, and an operator `x` (a field at one point of space, say). For `τ > 0` the Heisenberg operator in imaginary time is `x(τ) = e^{Hτ} x e^{−Hτ}`, and inserting a complete set of energy eigenstates gives

    G(τ) = ⟨0|x(τ) x(0)|0⟩ = Σ_n |⟨0|x|n⟩|² e^{−(E_n − E₀)τ}.

This formula carries three facts. Every weight `|⟨0|x|n⟩|²` is non-negative. Every exponent is a decay, since `E_n ≥ E₀`. And at long times the slowest decay wins, so `G(τ) ∝ e^{−(E₁ − E₀)τ}` where `E₁` is the lowest state that `x` can reach. The Minkowski version is the same sum with `e^{−i(E_n − E₀)t}`: an interference of phases that never settles. Imaginary time sorts the states by energy; real time mixes them forever.

**Example 2.5** (A Schwinger function is a sum of decaying exponentials). Take the anharmonic oscillator `H = p²/2 + x²/2 + x⁴/4`, which is `λ = 6` in the book's convention `λx⁴/4!`. The program builds `H` on a 1200-point grid with the module's `fd_hamiltonian`, diagonalizes it with `eigenstates`, and computes `G(τ)` twice: as the spectral sum above, and as `⟨xψ₀|e^{−(H−E₀)τ}|xψ₀⟩` with a matrix exponential. The last column is the *effective mass* `m_eff(τ) = −d ln G/dτ`:

```text
--- Example 2.5: A Schwinger function is a sum of decaying exponentials
V = x^2/2 + x^4/4 (lambda = 6 in lambda x^4/4!), 1200-point grid on [-8, 8]:
  E_0 = 0.620916   E_1 - E_0 = 1.404982   E_3 - E_0 = 4.936186
  |<0|x|n>|^2, n = 1..5: 3.544e-01 7.483e-30 4.057e-04 1.279e-30 5.101e-07
   tau    G(tau) spectral sum   G(tau) = <x e^(-(H-E0)tau) x>   m_eff(tau) = -d ln G/d tau
   0.0   0.35483139          0.35483139                    1.40903
   0.5   0.17559880          0.17559880                    1.40567
   1.0   0.08696870          0.08696870                    1.40510
   2.0   0.02133894          0.02133894                    1.40499
   4.0   0.00128475          0.00128475                    1.40498
```

The two columns of `G(τ)` agree, the even states have zero weight (parity: `x` is odd), and the odd weights are all positive. The effective mass falls from 1.40903 at `τ = 0` towards the gap `E₁ − E₀ = 1.404982`: at short times the higher states, here mainly `n = 3`, still contribute and pull the decay rate up; at long times only the gap remains. This is how a lattice simulation measures a particle mass: compute a Euclidean correlator and watch its logarithmic slope settle. In field theory the gap `E₁ − E₀` is the mass of the lightest particle that the field creates.

Osterwalder and Schrader (1973) turned this observation into a theorem. They gave conditions on a set of Schwinger functions under which the continuation can be run *backwards*: a Hilbert space, a Hamiltonian bounded below and a unitary Minkowski theory can be reconstructed from Euclidean data alone. The conditions are regularity, Euclidean covariance, symmetry under permutations, clustering, and one that is not obvious: **reflection positivity**. In the formula above it is the statement that the weights are non-negative. §2.4.3 states it properly and shows what goes wrong without it.

#### Exercises

**Exercise 2.4.** Derive the short-distance limit of the 4D propagator directly from the proper-time integral, and check it against the `r = 0.1` row of Example 2.4.

<details><summary>Answer</summary>

At `m = 0`, substitute `u = r²/(4s)`: `∫_0^∞ ds (4πs)^{−2} e^{−r²/4s} = (1/16π²)(4/r²)∫_0^∞ du e^{−u} = 1/(4π²r²)`. A nonzero mass cuts off the integral at `s ≈ 1/m²`, which matters only when `r²/4 ≳ 1/m²`. At `r = 0.1` the ratio is `2.49600804/2.53302959 = 0.98538`, and the expansion `mrK₁(mr) = 1 + (m²r²/2) ln(mr/2) + O(m²r²)` gives `1 + 0.005 ln 0.05 + … ≈ 0.985`.

</details>

**Exercise 2.5.** In Example 2.5, use the weights `|⟨0|x|1⟩|² = 0.3544` and `|⟨0|x|3⟩|² = 4.057 × 10⁻⁴` and the gaps to estimate `m_eff(0)` by hand.

<details><summary>Answer</summary>

`m_eff(0) = Σ_n w_n(E_n − E₀)/Σ_n w_n ≈ (0.3544 × 1.404982 + 0.000406 × 4.936186)/(0.3544 + 0.000406) = (0.49794 + 0.00200)/0.35481 = 1.4090`, matching the printed 1.40903. The `n = 5` term adds less than `10⁻⁵`.

</details>

**Exercise 2.6.** A student computes a Euclidean correlator and finds that `G(τ)` *increases* between `τ = 1` and `τ = 2`. Without knowing anything else, what can you conclude?

<details><summary>Answer</summary>

If the theory had a Hilbert-space interpretation, `G(τ) = Σ w_n e^{−(E_n−E₀)τ}` with `w_n ≥ 0` would be a non-increasing (indeed log-convex) function of `τ > 0`. An increase means that either the computation is wrong (for instance a periodic box with wrap-around near the middle, where `G` can turn back up as in §2.3.2), or the action violates reflection positivity, so that some weights are negative and the Euclidean theory is not the continuation of a unitary one.

</details>

## 2.2 Quantum Theory as Statistical Mechanics

The rotated path integral looks like a partition function. This sub chapter shows that it *is* one, term by term. The bridge is the trace `Tr e^{−βH}`, which is both the partition function of a quantum system at temperature `T = 1/β` and, as we now derive, a Euclidean path integral over fields periodic in imaginary time. Fermions add a sign that turns periodic into antiperiodic. The dictionary that results translates every quantity of one subject into a quantity of the other.

### 2.2.1 Partition Functions as Periodic Paths

#### Slicing the Trace

Chapter 1 derived the path integral by slicing the evolution operator `e^{−iHT}` into `N` factors and inserting complete sets of states between them. Run the same argument with `e^{−εH}` in place of `e^{−iεH}`. For one degree of freedom with `H = p²/2 + V(q)`, a single slice is, to first order in `ε`,

    ⟨q′|e^{−εH}|q⟩ ≈ ∫ dp/2π e^{ip(q′ − q)} e^{−ε[p²/2 + V(q)]} = (2πε)^{−1/2} exp(−ε[½((q′ − q)/ε)² + V(q)]).

The momentum integral is now a real Gaussian (the oscillating `e^{−iεp²/2}` of the Minkowski slice has become a damped `e^{−εp²/2}`), and it produces the Euclidean kinetic term with a plus sign. The partition function is a trace, so the last position must equal the first:

    Tr e^{−βH} = ∫ dq₀ ⟨q₀|e^{−εH}⋯e^{−εH}|q₀⟩ = lim_{N→∞} ∫ Π_{k=0}^{N−1} dq_k/√(2πε) e^{−S_E[q]},   Nε = β,

with `S_E = Σ_k ε[½((q_{k+1} − q_k)/ε)² + V(q_k)]` and `q_N = q₀`. For a field, `q_k` becomes `φ(𝐱, τ_k)`, and the result is

    Tr e^{−βH} = ∫_{φ(β) = φ(0)} Dφ e^{−S_E[φ]}.

The trace closes the imaginary-time direction into a circle of circumference `β`. Each configuration in the integral is a closed loop in field space; the advanced quantum mechanics book, §8.3.1, called the corresponding object for one particle a "ring polymer", a necklace of beads tied by springs.

**Example 2.6** (The oscillator's partition function from N time slices). The oscillator with `ω = 1` at `β = 2` has `Z = Σ_n e^{−β(n+½)} = 1/(2 sinh(β/2)) = 0.42545906`. Slice `β` into `N` steps of length `a = β/N`. The sliced path integral is a Gaussian integral of the periodic `N`-site lattice field with mass `m = ω`, which the next topics evaluate as `1/(2 sinh(Nm̂/2))` with `cosh m̂ = 1 + a²/2` (the derivation is in "Finite Temperature Is a Circle in Time" below, and [§2.4.2](#242-partition-functions-and-the-ising-chain) obtains it a third way). The module's `lattice_log_partition_1d` computes it as a determinant:

```text
--- Example 2.6: The oscillator's partition function from N time slices
omega = 1, beta = 2: Z = 1/(2 sinh(beta/2)) = 0.42545906
     N     a = beta/N   Z_N (det)     1/(2 sinh(N mhat/2))   Z_N - Z       ratio
     4    0.50000     0.43117444    0.43117444             +5.7154e-03   
     8    0.25000     0.42690722    0.42690722             +1.4482e-03   3.9467
    16    0.12500     0.42582235    0.42582235             +3.6328e-04   3.9863
    32    0.06250     0.42554996    0.42554996             +9.0899e-05   3.9966
    64    0.03125     0.42548179    0.42548179             +2.2730e-05   3.9991
  leading error (beta a^2/48) cosh(beta/2)/(2 sinh^2(beta/2)) at N = 64: +2.2731e-05
```

The determinant agrees with the lattice closed form to every digit at every `N`, and both approach the exact `Z` with an error that falls by a factor of 4 each time `a` is halved. The error is `O(a²)` and has a closed form. The lattice replaces `βω/2` by `Nm̂/2 = (β/2)(m̂/a)`, and §2.3.3 shows that `m̂/a = ω(1 − ω²a²/24 + …)`. Differentiating `Z(x) = 1/(2 sinh x)` gives `Z_N − Z = βa² cosh(β/2)/(96 sinh²(β/2))` at leading order, which is `2.2731 × 10⁻⁵` at `N = 64` against the measured `2.2730 × 10⁻⁵`. The slicing error is the error of approximating `e^{−a(T + V)}` by a product of simpler exponentials, the same `O(ε²)` error the advanced quantum mechanics book found for the oscillator in real time.

#### Bosons Periodic, Fermions Antiperiodic

The derivation used position eigenstates `|q⟩` to write the trace as `∫dq ⟨q|…|q⟩`. For fermions there are no position eigenstates; the analogue is the Grassmann coherent state `|θ⟩` with `c|θ⟩ = θ|θ⟩`, built from the Grassmann numbers of Chapter 1. The trace in this basis carries a sign:

    Tr O = ∫ dθ̄ dθ e^{−θ̄θ} ⟨−θ|O|θ⟩.

The minus sign comes from moving one Grassmann variable past another to close the trace, and it makes the last Grassmann field equal *minus* the first: fermions obey **antiperiodic** boundary conditions in imaginary time, `ψ(β) = −ψ(0)`.

A single fermionic mode shows the effect in a few lines. Take `H = ωc†c`, with states `|0⟩` and `|1⟩` and `Tr e^{−βH} = 1 + e^{−βω}`. Slicing with step `a = β/N` and the Euclidean action `Σ_k ψ̄_k[ψ_k − (1 − aω)ψ_{k−1}]` gives a Grassmann Gaussian `∫Πdψ̄dψ e^{−ψ̄ᵀMψ} = det M` (Chapter 1's Berezin result), where `M` has 1 on the diagonal and `−r = −(1 − aω)` just below it. The boundary condition decides the corner entry. Antiperiodic, `ψ_{−1} = −ψ_{N−1}`, puts `+r` in the top-right corner; periodic puts `−r`. Expanding the determinant of this cyclic matrix along its first row gives

    det M = 1 + r^N  (antiperiodic),     det M = 1 − r^N  (periodic),

and `r^N = (1 − βω/N)^N → e^{−βω}` as `N → ∞`.

**Example 2.7** (A fermionic mode needs antiperiodic time). The program first checks, with the module's explicit Grassmann algebra `grassmann_gaussian`, that the Berezin integral of the antiperiodic action equals `det M = 1 + r^N` for two and three time slices. It then follows both determinants as `N` grows, at `ω = 1`, `β = 2`:

```text
--- Example 2.7: A fermionic mode needs antiperiodic time
  N = 2: Grassmann integral 1.00000000   det M 1.00000000   1 + (1 - a omega)^N 1.00000000
  N = 3: Grassmann integral 1.03703704   det M 1.03703704   1 + (1 - a omega)^N 1.03703704
omega = 1, beta = 2:     antiperiodic det        periodic det
  N =    10:           1.10737418              0.89262582
  N =   100:           1.13261956              0.86738044
  N =  1000:           1.13506452              0.86493548
  N = 10000:           1.13530822              0.86469178
  Tr e^(-beta omega n)   = 1 + e^(-2) = 1.13533528
  Tr (-1)^n e^(-beta omega n) = 1 - e^(-2) = 0.86466472
```

The antiperiodic determinant converges to `1 + e^{−2} = 1.13533528`, the partition function of the two-state system. The periodic one converges to `1 − e^{−2}`, which is not a partition function at all but the *twisted* trace `Tr (−1)^F e^{−βH}`, in which the occupied state counts with a minus sign. The error falls like `1/N`, not `1/N²`, because this simple discretization of a first-order time derivative is only first-order accurate. Fermions also bring a lattice problem of their own, the doubling of species that Chapter 12 confronts; the one-sided difference used here avoids it in one dimension.

The twisted trace is not useless: in supersymmetric theories it is the Witten index, which counts ground states with signs. But a thermal partition function of fermions requires the antiperiodic boundary condition.

#### Finite Temperature Is a Circle in Time

Periodicity in imaginary time quantizes the frequencies. A boson periodic with period `β` has Fourier modes `e^{iω_nτ}` with the **Matsubara frequencies** `ω_n = 2πn/β`; an antiperiodic fermion has `ω_n = (2n + 1)π/β`. On the lattice of `N` sites the bosonic frequencies are `2πk/(Na)`, and the kernel of a free field is diagonal in them, with eigenvalues `M² + 4 sin²(πk/N)` in lattice units (`M = ma`). The Gaussian integral is then a product over Matsubara modes. With the measure `Π_n dφ_n/√(2π)` it is `det(−Δ + M²)^{−1/2}`, and the determinant has a closed form. Write `M² + 4 sin²(θ/2) = 2 cosh m̂ − 2 cos θ` with `cosh m̂ = 1 + M²/2`, and factor:

    2 cosh m̂ − 2 cos θ_k = e^{−m̂}(e^{m̂} − e^{iθ_k})(e^{m̂} − e^{−iθ_k}),   θ_k = 2πk/N.

The `N` numbers `e^{iθ_k}` are the `N`-th roots of unity, so `Π_k (x − e^{iθ_k}) = x^N − 1`. The product over `k` is therefore

    Π_k (M² + 4 sin²(πk/N)) = e^{−Nm̂}(e^{Nm̂} − 1)² = 4 sinh²(Nm̂/2) = 2 cosh(Nm̂) − 2,

and `Z = 1/(2 sinh(Nm̂/2))`. In the continuum the same product over `n ≠ 0` of `(1 + β²ω²/(2πn)²)` is Euler's product for `(sinh(βω/2)/(βω/2))²`.

**Example 2.8** (Matsubara modes and the determinant identity). For `N = 8` and `M = 0.5`, the program diagonalizes the kernel, compares its eigenvalues with the Matsubara formula, and checks the product identity. It then checks Euler's product in the continuum at `βω = 4` with the first `10⁶` factors:

```text
--- Example 2.8: Matsubara modes and the determinant identity
N = 8 ring, M = ma = 0.5: eigenvalues of -Delta + M^2 = M^2 + 4 sin^2(pi k/N):
  0.250000  0.835786  0.835786  2.250000  2.250000  3.664214  3.664214  4.250000
  product = 50.44825745   4 sinh^2(N mhat/2) = 50.44825745   2 cosh(N mhat) - 2 = 50.44825745
continuum, beta omega = 4: prod_(n=1..10^6) (1 + (2/(pi n))^2) = 1.81343 = sinh(2)/2 = 1.81343
```

The eigenvalues come in pairs, `k` and `N − k`, because a wave running forward and one running backward in imaginary time have the same frequency; `k = 0` (the constant mode) and `k = 4` (the alternating mode) are single. The product of all eight is `50.44825745 = 4 sinh²(4m̂)`. Euler's product with `10⁶` factors agrees with `sinh 2/2` to five decimals. A partition function at temperature `T` is literally a field theory on a circle of circumference `1/T`, and the temperature enters only through which frequencies fit around the circle.

#### Exercises

**Exercise 2.7.** Use the slicing formula to show that the measure factor `(2πε)^{−1/2}` per slice is what makes the free particle's partition function in a box of length `L` equal to `L/√(2πβ)` (with `m = ħ = 1`), the classical result.

<details><summary>Answer</summary>

For `V = 0` the sliced integral is a chain of Gaussians. Each normalized slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is a probability density in `q′`, and composing `N` of them gives the heat kernel `(2πβ)^{−1/2}e^{−(q_N − q₀)²/2β}`. Closing the trace sets `q_N = q₀`, which leaves `(2πβ)^{−1/2}`, and the final `∫dq₀` over the box gives `L/√(2πβ)`. This equals `∫dq dp/(2π) e^{−βp²/2}`, the classical phase-space integral. Without the normalization factor each slice would contribute an extra `√(2πε)`, and `Z` would vanish as `N → ∞`.

</details>

**Exercise 2.8.** Verify the two determinants `1 ± r^N` of the cyclic bidiagonal matrix by expanding along the first row, and check Example 2.7's `N = 3` value by hand.

<details><summary>Answer</summary>

Expanding `M` (diagonal 1, sub-diagonal `−r`, corner `c`) along its first row: the diagonal entry contributes the determinant of a lower bidiagonal matrix, which is 1; the corner entry `c` in position `(1, N)` contributes `(−1)^{1+N} c` times the determinant of an upper triangular matrix with `−r` on its diagonal, `(−r)^{N−1}`. Together `det M = 1 + (−1)^{N+1}(−1)^{N−1} c r^{N−1} = 1 + c r^{N−1}`, which is `1 + r^N` for `c = r` and `1 − r^N` for `c = −r`. At `N = 3`, `β = 2`: `r = 1/3`, so `1 + 1/27 = 1.03703704`, as printed.

</details>

**Exercise 2.9.** Show that for fermions the antiperiodic Matsubara frequencies `(2n + 1)π/β` never vanish, and explain in one sentence why this means that a fermion has no "classical" zero mode at high temperature.

<details><summary>Answer</summary>

`(2n + 1)π/β` is an odd multiple of `π/β`, so its smallest magnitude is `πT`. At high temperature every fermionic mode has a frequency of at least `πT`, which acts like a mass of order `T`, so fermions drop out of the long-distance physics, while the bosonic `n = 0` mode, which is static in imaginary time, survives as a classical field in one dimension fewer. This is dimensional reduction at high temperature.

</details>

### 2.2.2 Reading the Dictionary

#### Weights, Free Energies and Correlation Lengths

Put the results so far side by side. The Euclidean path integral of a field theory is a sum over configurations with a positive weight, normalized by a partition function. Statistical mechanics is a sum over configurations with the Boltzmann weight, normalized by a partition function. Every entry of one subject has a partner in the other:

| Euclidean field theory | Statistical mechanics |
|---|---|
| weight `e^{−S_E/ħ}` | Boltzmann weight `e^{−H/k_BT}` (`ħ ↔ k_BT`) |
| `Z[J]`, `W = ln Z` | partition function in a field, `−F/k_BT` |
| source `J(x)` | external (magnetic) field `h(x)` |
| `⟨φ(x)φ(0)⟩` | spin-spin correlation function |
| mass gap `m` | inverse correlation length `1/ξ` |
| extent of imaginary time | `1/T` |
| ground-state energy `E₀` | free energy density as `β → ∞` |

The row `ħ ↔ k_BT` deserves a moment. Planck's constant controls the size of quantum fluctuations in the path integral the way temperature controls thermal fluctuations in a Boltzmann sum. The classical limit `ħ → 0` of a field theory is the zero-temperature limit of the statistical system, where only the configuration of least action (least energy) survives. A *quantum* field theory in `d` dimensions is a *classical* statistical system in `d` dimensions; a *thermal* quantum field theory has, in addition, a finite circle.

The row "mass gap ↔ inverse correlation length" is the one Chapter 7 lives on. Near a continuous phase transition, the correlation length of a magnet grows without bound; in the dictionary, the mass of the corresponding field theory goes to zero. A critical point is a massless field theory, and the renormalization group of [Chapter 6](06-renormalization-group.md) is the tool for both.

**Example 2.9** (The dictionary in physical units). Restoring `ħ` and `c` turns these statements into lengths. A particle of mass `m` gives a correlation length `ξ = ħ/(mc)`, its reduced Compton wavelength, and a temperature `T` gives an imaginary-time circle of length `ħc/(k_BT)` (or `ħ/(k_BT)` as a time). The program evaluates both with CODATA constants from `scipy.constants`, through the module's `HBARC_MEV_FM`, `EV`, `K_B` and `HBAR`:

```text
--- Example 2.9: The dictionary in physical units
hbar c = 197.326980 MeV fm
charged pion, m c^2 = 139.570 MeV: correlation length xi = hbar/(m c) = 1.4138 fm
k_B T = 150 MeV: T = 1.7407e+12 K, imaginary-time circle hbar c/(k_B T) = 1.3155 fm
T = 300 K: hbar/(k_B T) = 25.461 fs
```

The pion, the lightest hadron, has a correlation length of `1.41 fm`, about the size of a proton: this is the range of the nuclear force, which is a Yukawa potential `e^{−r/ξ}/r` (the quantum field theory book, §6.4.1, derives it from the exchange of one particle). At `k_BT = 150 MeV`, a temperature of `1.74 × 10¹² K` near where hadronic matter turns into a quark–gluon plasma, the imaginary-time circle is `1.32 fm`, shorter than the pion's correlation length: the thermal circle is then too short for a pion to fit around it, which is one way of seeing why hadrons dissolve. At room temperature the circle is `25 fs` long in time, enormous compared with electronic time scales of order `ħ/(1 eV) ≈ 0.66 fs`, which is why an electron in a solid at room temperature is very nearly in its ground state.

#### Diffusion and the Markov Property

The free Euclidean slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is the transition density of a random walk with step variance `ε`. The free imaginary-time Schrödinger equation, `∂_τψ = ½∂²ψ`, is the diffusion equation. The python-fluids course makes this the slogan "diffusion is imaginary-time Schrödinger" and uses it in reverse to study timestep limits of diffusion solvers. Kac (1949) turned it into a theorem, the Feynman–Kac formula: the solution of the imaginary-time Schrödinger equation with a potential is an average over Brownian paths, each weighted by `e^{−∫V dτ}`. Wick rotation trades waves for diffusion: the wave equation's oscillations become the heat equation's spreading.

A mass term adds a restoring force. The 1D lattice field with mass `m` is then a random walk that is pulled back towards zero at each step. Because the action couples only neighbouring sites, the distribution of `φ_{n+1}` given all the earlier values depends only on `φ_n`: the field is a **Markov chain** in imaginary time. For a Gaussian field the chain is the simplest one there is, an autoregressive process,

    φ_{n+1} = ρ φ_n + η_n,     ρ = e^{−m̂},     η_n Gaussian with variance σ²(1 − ρ²),

whose covariance is `⟨φ_jφ_{j+n}⟩ = σ²ρ^{|n|}`. Matching to the lattice propagator of §2.3.1, `a e^{−m̂|n|}/(2 sinh m̂)`, fixes `σ² = a/(2 sinh m̂)`. In the continuum limit this is the Ornstein–Uhlenbeck process, the velocity of a Brownian particle in a viscous fluid, whose correlations decay as `e^{−m|τ|}`. The Euclidean free field in one dimension and the velocity of a pollen grain obey the same statistics.

**Example 2.10** (Sampling the lattice field as a Markov chain). The program generates 100 independent chains of 20 000 steps from a seeded random number generator, with `m = 1`, `a = 0.5`, starts each from the stationary distribution, and averages `φ_jφ_{j+n}` over position within each chain. The error bar is the spread of the 100 chain averages divided by `√100`:

```text
--- Example 2.10: Sampling the lattice field as a Markov chain
AR(1): phi_(n+1) = e^(-mhat) phi_n + noise, e^(-mhat) = 0.609612, var = a/(2 sinh mhat) = 0.485071
100 independent chains of 20000 steps (seeded), averaged over position:
   n   x = n a   <phi_j phi_(j+n)> sampled     exact a e^(-mhat n)/(2 sinh mhat)
   0     0.0     0.4850 +- 0.0007            0.4851
   1     0.5     0.2959 +- 0.0006            0.2957
   2     1.0     0.1806 +- 0.0006            0.1803
   4     2.0     0.0667 +- 0.0006            0.0670
   8     4.0     0.0091 +- 0.0006            0.0093
```

Every sampled correlator agrees with the closed form within its error bar of about `0.0006`. A Euclidean field theory is a probability distribution over functions, and one can draw samples from it. Here the Markov property lets us draw exact samples one site at a time. In more than one dimension, or with interactions, no such shortcut exists, and Chapter 12 instead builds a Markov chain in *computer* time whose stationary distribution is `e^{−S_E}`: the Monte Carlo method of the computational-physics book, §10.2.1, applied to fields.

#### Exercises

**Exercise 2.10.** Show that the autoregressive process with `ρ = e^{−m̂}` and stationary variance `σ²` has `⟨φ_0φ_n⟩ = σ²ρ^n`, and that the innovation variance must be `σ²(1 − ρ²)` for the variance to stay constant.

<details><summary>Answer</summary>

`⟨φ_{n+1}²⟩ = ρ²⟨φ_n²⟩ + ⟨η_n²⟩` because `η_n` is independent of `φ_n`. Stationarity `⟨φ_{n+1}²⟩ = ⟨φ_n²⟩ = σ²` requires `⟨η²⟩ = σ²(1 − ρ²)`. Multiplying `φ_{n+1} = ρφ_n + η_n` by `φ_0` and averaging gives `⟨φ_0φ_{n+1}⟩ = ρ⟨φ_0φ_n⟩`, so `⟨φ_0φ_n⟩ = σ²ρ^n`.

</details>

**Exercise 2.11.** The QCD crossover is often quoted near `k_BT ≈ 155 MeV`. Using Example 2.9, estimate the length of the imaginary-time circle and compare it with the pion's correlation length.

<details><summary>Answer</summary>

`ħc/(k_BT) = 197.327/155 = 1.273 fm`, against `ξ_π = 1.414 fm`. The circle is about 10% shorter than the pion's correlation length. The statement is qualitative: the crossover is not sharp, and its location comes from lattice simulations of the kind Chapter 12 introduces.

</details>

**Exercise 2.12.** In Example 2.10 the error bar is the same, about `0.0006`, for `n = 0` and `n = 8`, although the correlator itself falls by a factor of 50. Explain why, and what this means for measuring masses from long-distance correlators.

<details><summary>Answer</summary>

The fluctuation of a product `φ_jφ_{j+n}` is dominated by `⟨φ²⟩² ≈ G(0)²` once `G(n) ≪ G(0)`, which is independent of `n`. The *absolute* error stays fixed while the signal decays like `e^{−m̂n}`, so the *relative* error grows exponentially with distance. This signal-to-noise problem is why lattice practitioners read masses from the effective mass at moderate distances, where the excited states have died but the noise has not yet won (§2.3.2).

</details>

## 2.3 The Free Field on a Lattice

A lattice replaces spacetime by a grid of points, a crystal of spacetime with spacing `a`, and the path integral by an ordinary integral over finitely many variables. In one Euclidean dimension the free field on a lattice is quantum mechanics in imaginary time, with `φ` playing the role of the coordinate, and everything can be computed in closed form. That makes it the ideal place to see three things clearly: how the propagator follows from the action, how a mass is read off a correlator, and why the mass in the action is not the mass that comes out.

### 2.3.1 The Lattice Action and Its Propagator

#### Discretizing the Action

Put the field on the sites `τ_n = na` of a periodic lattice of `N` sites, so that `φ_{n+N} = φ_n`, and replace the derivative by a forward difference. The one-dimensional Euclidean action becomes

    S = Σ_n a [½((φ_{n+1} − φ_n)/a)² + ½m²φ_n²] = ½ φᵀAφ,   A = (1/a)(−Δ_lat + m²a²),

where `(Δ_latφ)_n = φ_{n+1} − 2φ_n + φ_{n−1}` is the lattice Laplacian in lattice units. To see where `A` comes from, expand the square: `Σ_n(φ_{n+1} − φ_n)² = Σ_n(2φ_n² − 2φ_nφ_{n+1})`, using periodicity to shift the sum. So the diagonal of `A` collects `2/a` from the kinetic term and `m²a` from the mass, and each neighbour pair contributes `−1/a` off the diagonal. The module's `free_field_kernel(shape, mass, spacing)` builds this matrix in any dimension as `a^{d−2}(−Δ_lat + m²a²)`; in one dimension the prefactor is `1/a`.

**Example 2.11** (The kernel of a six-site ring). For `m = 1`, `a = 0.5` the diagonal is `(2 + m²a²)/a = 4.5` and the off-diagonal entries are `−1/a = −2`:

```text
--- Example 2.11: The kernel of a six-site ring
m = 1, a = 0.5: A = (1/a)(-Delta_lat + m^2 a^2) =
  [ 4.50 -2.00  0.00  0.00  0.00 -2.00 ]
  [-2.00  4.50 -2.00  0.00  0.00  0.00 ]
  [ 0.00 -2.00  4.50 -2.00  0.00  0.00 ]
  [ 0.00  0.00 -2.00  4.50 -2.00  0.00 ]
  [ 0.00  0.00  0.00 -2.00  4.50 -2.00 ]
  [-2.00  0.00  0.00  0.00 -2.00  4.50 ]
```

The corner entries `A₀₅ = A₅₀ = −2` are the bond between the last and the first site: the ring is closed. Each row sums to `m²a = 0.5`, the mass term alone, because the Laplacian annihilates a constant. A is a sparse matrix (three nonzero entries per row), symmetric, and positive definite for `m > 0`. Its inverse is the propagator, `⟨φ_iφ_j⟩ = (A⁻¹)_ij`, by Chapter 1's Gaussian integral: the propagator is the inverse of the kinetic operator, now as a finite matrix.

#### The Brillouin Zone and the Lattice Momentum

A translation-invariant matrix is diagonalized by plane waves. Try `φ_n = e^{ipna}`. Then `(−Δ_latφ)_n = (2 − e^{ipa} − e^{−ipa})φ_n = 4 sin²(pa/2)φ_n`, so the eigenvalues of `A` are

    a(m² + p̂²),   p̂ = (2/a) sin(pa/2),   p = 2πk/(Na),  k = 0, …, N − 1.

Two features distinguish the lattice momentum from the continuum one. First, `p̂` is periodic: `p` and `p + 2π/a` give the same wave on the sites, so the momenta live in the **Brillouin zone** `−π/a < p ≤ π/a`, a word borrowed from crystals. A lattice cannot carry a wavelength shorter than two spacings; the cutoff is built in. Second, `p̂² = p² − p⁴a²/12 + …` agrees with `p²` only for `pa ≪ 1`. At the edge of the zone `p̂² = 4/a²` instead of `π²/a²`: short waves are softer on the lattice than in the continuum.

The propagator is the inverse Fourier transform of `1/(a(m² + p̂²))`. On an infinite lattice the sum over `k` becomes an integral over the zone, and with `k = pa`,

    G(n) = a ∫_{−π}^{π} dk/2π e^{ikn} / (m²a² + 2 − 2 cos k).

This integral can be done by residues. Put `z = e^{ik}`, so that `dk = dz/(iz)`, `2 cos k = z + 1/z`, and the zone becomes the unit circle. The denominator is `M² + 2 − z − 1/z = −(z² − (2 + M²)z + 1)/z` with `M = ma`, whose roots are `z = e^{±m̂}` with

    cosh m̂ = 1 + M²/2 = 1 + m²a²/2.

For `n ≥ 0` only the root `e^{−m̂}` lies inside the unit circle, and its residue gives

    G(n) = a e^{−m̂|n|} / (2 sinh m̂).

The correlator decays exponentially, at the rate `m̂` per site. The number `m̂` is the **dimensionless lattice mass**, and the module's `lattice_mass(mass, spacing)` returns it as `2 arcsinh(ma/2)`, the same thing written differently (`cosh 2u = 1 + 2 sinh²u`).

**Example 2.12** (Lattice momenta and the Brillouin-zone integral). For `N = 8`, `m = 1`, `a = 0.5`, the program compares the eigenvalues of the kernel with `a(m² + p̂²)` (each `k` from 1 to 3 appears twice, as `±p`), then evaluates the zone integral by quadrature and compares it with the residue formula:

```text
--- Example 2.12: Lattice momenta and the Brillouin-zone integral
N = 8, m = 1, a = 0.5: p = 2 pi k/(N a), phat^2 = (4/a^2) sin^2(p a/2)
   k     p          p^2         phat^2      a (m^2 + phat^2)
   0    0.00000     0.00000     0.00000      0.50000
   1    1.57080     2.46740     2.34315      1.67157
   2    3.14159     9.86960     8.00000      4.50000
   3    4.71239    22.20661    13.65685      7.32843
   4    6.28319    39.47842    16.00000      8.50000
G(n) = a int_(-pi)^(pi) dk/2 pi cos(k n)/(m^2 a^2 + 2 - 2 cos k):
  n = 0: quadrature 0.4850712501   residue a e^(-mhat n)/(2 sinh mhat) 0.4850712501
  n = 1: quadrature 0.2957051563   residue a e^(-mhat n)/(2 sinh mhat) 0.2957051563
  n = 3: quadrature 0.1098918849   residue a e^(-mhat n)/(2 sinh mhat) 0.1098918849
```

The eigenvalues match, and the table shows the softening of short waves: at `k = 4` (`p = π/a`, the zone edge) `p̂² = 16` while `p² = 39.5`. The quadrature agrees with the residue formula to ten digits for `n = 0, 1, 3`. The table's last column is also the list of Matsubara eigenvalues of Example 2.8, rescaled: a momentum in a Euclidean time direction *is* a Matsubara frequency.

#### The Propagator Against the Continuum

How close is the lattice propagator to the continuum one? The continuum 1D correlator is `e^{−m|x|}/(2m)`: it is the imaginary-time correlator `⟨x(τ)x(0)⟩` of an oscillator of unit mass and frequency `m`, which the quantum field theory book, §4.3.3, obtained by rotating `e^{−iω|t|}/(2ω)`. The lattice version at separation `x = na` is `a e^{−m̂n}/(2 sinh m̂)`.

**Example 2.13** (The 64-site propagator against the continuum). The program inverts the `64 × 64` kernel for `m = 1`, `a = 0.5` (so `β = Na = 32`) and compares one row with the closed form and the continuum:

```text
--- Example 2.13: The 64-site propagator against the continuum
m = 1, a = 0.5, N = 64: cosh(mhat) = 1 + m^2 a^2/2 = 1.125000, mhat = 0.49493292
    x = n a   A^-1          closed form    continuum e^(-m x)/(2m)
      0.0    0.48507125   0.48507125     0.50000000
      0.5    0.29570516   0.29570516     0.30326533
      1.0    0.18026535   0.18026535     0.18393972
      2.0    0.06699139   0.06699139     0.06766764
      4.0    0.00925193   0.00925193     0.00915782
```

The inverted matrix and the closed form agree to `10⁻¹²` at all 64 separations. On this lattice `m̂ = 0.49493292`, so the decay rate per unit length is `m̂/a = 0.98986585`, slightly *less* than `m = 1`. The consequence is visible in the table: at `x = 0` the lattice value `0.48507` lies below the continuum `0.5`, and by `x = 4` it lies above (`0.00925` against `0.00916`), because it decays more slowly. The value at zero separation has a simple closed form, `G(0) = a/(2 sinh m̂) = 1/√(m²(4 + m²a²)) = 1/√4.25`, which tends to `1/(2m)` as `a → 0`.

#### Exercises

**Exercise 2.13.** Show that `2 arcsinh(ma/2)` and `arccosh(1 + m²a²/2)` are the same number, and evaluate both for `m = 1`, `a = 0.5`.

<details><summary>Answer</summary>

Let `u = arcsinh(ma/2)`. Then `cosh 2u = 1 + 2 sinh²u = 1 + m²a²/2`, so `2u = arccosh(1 + m²a²/2)`. For `ma = 0.5`: `2 arcsinh(0.25) = 2 × 0.24746646 = 0.49493292 = arccosh(1.125)`.

</details>

**Exercise 2.14.** Expand `p̂² = (4/a²) sin²(pa/2)` to order `a²` and use it to show that the lattice propagator in momentum space is `1/(p² + m²) + (a²p⁴/12)/(p² + m²)² + O(a⁴)`. Which momenta are most affected?

<details><summary>Answer</summary>

`sin²(u) = u² − u⁴/3 + …`, so `p̂² = p² − a²p⁴/12 + …`. Then `1/(p̂² + m²) = 1/(p² + m² − a²p⁴/12) ≈ 1/(p² + m²) + (a²p⁴/12)/(p² + m²)²`. The relative correction is `a²p⁴/(12(p² + m²))`, which grows like `a²p²` at large momentum: short wavelengths, close to the cutoff, are the most distorted, and long ones are nearly exact.

</details>

**Exercise 2.15.** Redo the residue calculation for `n < 0` and show that the result is `a e^{−m̂|n|}/(2 sinh m̂)`, with `|n|`.

<details><summary>Answer</summary>

For `n < 0` the factor `z^n` has a pole at `z = 0` as well. It is simpler to substitute `z → 1/z`, which maps the unit circle to itself, reverses its orientation and changes `n` to `−n`; the integrand's other factor is symmetric under `z → 1/z`. The integral for `n` therefore equals the integral for `−n = |n| > 0`. Equivalently, `G(n)` is even because the kernel is symmetric under reflection `n → −n`.

</details>

### 2.3.2 Correlation Length and the Continuum Limit

#### Images on a Periodic Lattice

On a ring of `N` sites, the field at site `n` is correlated with the origin along two routes, going forward `n` steps or backward `N − n` steps, and around the ring any number of extra times. The periodic propagator is the infinite-lattice one summed over all these **images**:

    G_N(n) = Σ_j a e^{−m̂|n + jN|}/(2 sinh m̂) = a cosh(m̂(N/2 − n)) / (2 sinh m̂ sinh(Nm̂/2)),   0 ≤ n ≤ N.

The second form follows by summing the two geometric series, `j ≥ 0` and `j < 0`. It is symmetric about `n = N/2`, as it must be on a ring, and for `N m̂ ≫ 1` it reduces to the infinite-lattice form plus a wrap-around correction of relative size `e^{−m̂(N − 2n)}`. The module's `lattice_propagator_1d(n, mass, spacing, sites=N)` returns the cosh form.

**Example 2.14** (Images on a short ring). On a ring of only 8 sites (`Na = 4`, four correlation lengths), the images matter. The program compares the inverse kernel, the image sum and the cosh form, and lists the infinite-lattice value alongside:

```text
--- Example 2.14: Images on a short ring
N = 8, m = 1, a = 0.5 (Na = 4):
   n    A^-1          image sum (j = -40..40)   cosh form        infinite lattice
   0    0.50393491    0.50393491                0.50393491       0.48507125
   1    0.31692677    0.31692677                0.31692677       0.29570516
   2    0.20915033    0.20915033                0.20915033       0.18026535
   3    0.15366146    0.15366146                0.15366146       0.10989188
   4    0.13658797    0.13658797                0.13658797       0.06699139
```

The three periodic columns agree to all digits. At `n = 4`, halfway round, the ring correlator `0.1366` is twice the infinite-lattice value `0.0670`, since both routes are equally long and contribute equally. In thermal language (with `Na = β`), this is the statement that the imaginary-time correlator at finite temperature is the zero-temperature one plus contributions from thermally excited states, which are the images.

#### Reading the Mass off a Correlator

On an infinite lattice the ratio of neighbouring correlator values is exactly `e^{−m̂}`. This suggests a practical definition, the **effective mass**

    m_eff(n) = ln(G(n)/G(n+1)) / a,

which the module implements as `effective_mass(correlator, spacing)`. For a correlator that is a single exponential it is constant and equals the decay rate. For a sum of exponentials, as in Example 2.5, it decreases towards the lowest one. Lattice practitioners compute correlators by Monte Carlo and plot the effective mass against `n`; a *plateau* signals that only the lightest state is left, and its height is that state's mass in lattice units.

**Example 2.15** (Reading the mass off the correlator). The program applies `effective_mass` to the 64-site correlator of Example 2.13, at short distance and near the middle of the ring, and compares the latter with the prediction from the cosh form:

```text
--- Example 2.15: Reading the mass off the correlator
effective mass ln(G(n)/G(n+1))/a, N = 64, m = 1, a = 0.5:
  n = 0..4:   0.98986585  0.98986585  0.98986585  0.98986585  0.98986585
  n = 28..31: 0.92755274  0.83123496  0.61660272  0.23556607
  cosh-form prediction ln[cosh(mhat(N/2-n))/cosh(mhat(N/2-n-1))]/a:
              0.92755274  0.83123496  0.61660272  0.23556607
  correlation length xi = a/mhat = 1.010238 (continuum 1/m = 1)
```

At `n = 0` to `4` the effective mass is `0.98986585` at every `n`: a free field has a single state in the `φ` channel, so there are no excited-state contamination and no approach to a plateau, only the plateau. Near `n = N/2 = 32` the effective mass falls, because the correlator stops decaying and turns around: at `n = 31` it is `ln(cosh m̂)/a = 2 ln 1.125 = 0.2356`. This is the wrap-around, the other route around the ring catching up, and it is an artefact of finite `β`. The **correlation length** is `ξ = a/m̂ = 1.010238`, against the continuum `1/m = 1`.

#### The Continuum Limit and ξ = 1/m

The continuum limit is `a → 0` at fixed *physical* distance `x = na`. Expanding the closed form with `m̂ = ma(1 − m²a²/24 + …)` and `sinh m̂ = ma(1 + m²a²/8 + …)` gives

    G(x) = (e^{−m|x|}/2m) [1 + a²(m³|x|/24 − m²/8) + O(a⁴)].

Two corrections compete. The prefactor `a/(2 sinh m̂)` is smaller than `1/(2m)`, which lowers the correlator everywhere by `m²a²/8`; the slower decay raises it by `m³a²|x|/24`, a correction that grows with distance. They cancel at `|x| = 3/m`. Below that distance the lattice correlator lies under the continuum one, and above it over, which is exactly the crossing seen in Example 2.13.

**Example 2.16** (The continuum limit at fixed distance). The program evaluates the infinite-lattice propagator at `x = 1` and `x = 3` for spacings from `0.5` to `0.0625`, and prints the relative deviation divided by `a²`:

```text
--- Example 2.16: The continuum limit at fixed distance
G(x) on the infinite lattice at x = 1 and x = 3 (m = 1), against e^(-m x)/(2m):
     a       G(1)          (G/Gc - 1)/a^2    G(3)          (G/Gc - 1)/a^2
  0.5000   0.18026535    -0.079904         0.02489578    +0.000361
  0.2500   0.18299193    -0.082444         0.02489368    +0.000096
  0.1250   0.18370086    -0.083109         0.02489354    +0.000024
  0.0625   0.18387988    -0.083277         0.02489353    +0.000006
  continuum e^(-1)/2 = 0.18393972; leading coefficient m x/24 - 1/8 = -1/12 at x = 1, 0 at x = 3
```

At `x = 1` the scaled deviation approaches `−1/12 = −0.0833`, the predicted coefficient `m³x/24 − m²/8`. At `x = 3` it goes to zero like `a²`, because the `a²` term vanishes there and only the `a⁴` term remains. The lattice propagator converges to `e^{−m|x|}/(2m)` with an `O(a²)` error whose coefficient we can predict. The general statement is that in any dimension `G(x) ∝ e^{−|x|/ξ}` at large `|x|`, and as `a → 0` the correlation length becomes `ξ = 1/m`: **the correlation length is the inverse of the mass gap**. A long correlation length in lattice units, `ξ/a ≫ 1`, is the same thing as a continuum limit; a lattice simulation is near the continuum exactly when its correlations extend over many sites.

#### Exercises

**Exercise 2.16.** Show that on the periodic lattice `⟨φ²⟩ = a coth(Nm̂/2)/(2 sinh m̂)`, the lattice version of the thermal oscillator's `⟨x²⟩ = coth(βω/2)/(2ω)`. Evaluate it for `m = 1`, `a = 0.5`, `N = 16`, and compare with the continuum.

<details><summary>Answer</summary>

Set `n = 0` in the cosh form: `cosh(m̂N/2)/sinh(Nm̂/2) = coth(Nm̂/2)`. With `m̂ → ma`, `Nm̂/2 → βm/2` and `a/(2 sinh m̂) → 1/(2m)`, which gives the thermal formula. The program gives `0.48542431` for `N = 16` (`β = 8`), against the continuum `coth(4)/2 = 0.50033558`. The thermal enhancement `coth 4 − 1 ≈ 7 × 10⁻⁴` is small at this temperature; the lattice deficit of 3% is the `m²a²/8` correction.

</details>

**Exercise 2.17.** Derive the effective mass at the last step before the middle of the ring, `n = N/2 − 1`, from the cosh form, and check it against the `n = 31` entry of Example 2.15.

<details><summary>Answer</summary>

`G(N/2 − 1)/G(N/2) = cosh(m̂)/cosh(0) = cosh m̂ = 1 + m²a²/2`. So `m_eff(N/2 − 1) = ln(1 + m²a²/2)/a = 2 ln(1.125) = 0.23556607` for `a = 0.5`, as printed, independent of `N`.

</details>

**Exercise 2.18.** Using the expansion of `G(x)`, at what separation is the lattice correlator at `a = 0.5` most accurate? Why is the answer independent of `a` at leading order?

<details><summary>Answer</summary>

At `|x| = 3/m`, where the `a²` coefficient `m³|x|/24 − m²/8` vanishes. Both competing corrections are proportional to `a²`, so their balance point does not depend on `a`. Example 2.16 shows the residual deviation at `x = 3` falling like `a⁴`: `3.6 × 10⁻⁴ a²` at `a = 0.5`, i.e. about `9 × 10⁻⁵` relative.

</details>

### 2.3.3 Where It Fails: The Lattice Mass Is Not the Bare Mass

The parameter `m` in the lattice action is called the **bare mass**. It is what we type into the program. The mass that the correlator measures, `m̂/a`, is a different number. For a free field the difference is small and finite; for an interacting field the same difference becomes infinite as `a → 0`. This section looks at both.

#### The O(a²) Shift

Expand `m̂ = 2 arcsinh(ma/2)` with `arcsinh z = z − z³/6 + 3z⁵/40 − …`:

    m̂/a = (2/a) arcsinh(ma/2) = m − m³a²/24 + 3m⁵a⁴/640 − …

At finite spacing the measured mass is smaller than the bare mass, and the correlation length `ξ = a/m̂` is larger than `1/m`. Nothing is wrong with the lattice. It simply answers a slightly different question: what is the decay rate of a theory with *this* action at *this* spacing.

**Example 2.17** (The lattice mass is not the bare mass). The program computes the shift `m̂/a − m` at three spacings and compares it with the two-term series:

```text
--- Example 2.17: The lattice mass is not the bare mass
m = 1:     mhat/a - m      -m^3 a^2/24 + 3 m^5 a^4/640   difference
  a = 0.500: -0.01013415     -0.01012370                  -1.05e-05
  a = 0.250: -0.00258602     -0.00258586                  -1.69e-07
  a = 0.125: -0.00064990     -0.00064990                  -2.65e-09
```

The shift is `−1.0%` at `a = 0.5` and falls by 4 per halving of `a`, the signature of `O(a²)`. The two-term series accounts for all but the last column, and that remainder is the next term of the series, `−5m⁷a⁶/7168` (to within 5%), which falls by 64 per halving: `−1.05 × 10⁻⁵`, `−1.7 × 10⁻⁷`, `−2.6 × 10⁻⁹`. The lattice is a perfectly well-defined theory whose low-energy physics differs from the continuum by powers of `a`. One can remove the `a²` term by adding next-nearest-neighbour couplings to the action, an "improved" action; [§2.4.3](#243-reflection-positivity) shows what that costs.

#### Tuning the Bare Mass

Suppose we want a lattice theory whose particle has a fixed physical mass, `m_phys = 1` say, at every spacing. Then the bare mass must depend on `a`. Inverting `m_phys = (2/a) arcsinh(m a/2)` gives

    m(a) = (2/a) sinh(m_phys a/2) = m_phys + m_phys³a²/24 + …

The bare parameter is tuned as a function of the cutoff so that the measured quantity stays fixed. This is the logic of renormalization in miniature, with an instrument analogy that Chapter 5 develops: the dial setting (`m`) has no fixed meaning by itself; what is fixed is the reading on the meter (`m̂/a`), and the dial is recalibrated whenever the instrument (the lattice spacing) changes.

**Example 2.18** (Tuning the bare mass to hold the physics fixed). The program computes `m(a)` for four spacings, including a coarse `a = 2`, and checks that the measured mass is 1 in each case:

```text
--- Example 2.18: Tuning the bare mass to hold the physics fixed
m_phys = 1: bare m(a) = (2/a) sinh(m_phys a/2)
      a      m(a)         measured mhat/a   m(a) - 1     a^2/24
   2.000   1.17520119   1.00000000        1.752e-01    1.667e-01
   0.500   1.01044927   1.00000000        1.045e-02    1.042e-02
   0.250   1.00260620   1.00000000        2.606e-03    2.604e-03
   0.125   1.00065117   1.00000000        6.512e-04    6.510e-04
```

At every spacing the tuned action produces `m̂/a = 1` exactly. The required shift of the bare mass follows `a²/24` closely at small `a`, and at `a = 2`, where the lattice is coarser than the correlation length, it is 18%, beyond the reach of the leading term. The shift is finite at every `a` and vanishes as `a → 0`. For the free field, `m(a) → m_phys`: the bare and physical masses coincide in the continuum.

#### Why the Tuning Diverges Once Fields Interact

Now add an interaction `λφ⁴/4!`. At first order in `λ` the mass is shifted by a closed loop of one propagator, the **tadpole**: `δm² = (λ/2) G(0)`, with `G(0) = ⟨φ(x)²⟩`. Chapter 3 finds this diagram in zero dimensions, and Chapter 5 cancels it with a mass counterterm. In one dimension `G(0) = a/(2 sinh m̂) → 1/(2m)` is finite, and the shift is harmless. In higher dimensions it is not. In lattice units `G(0)` is the zone integral `∫d^dk/(2π)^d 1/(M² + k̂²)`, and in physical units it carries a factor `a^{2−d}`. A compact way to evaluate it in any dimension is Schwinger's proper time again: `1/(M² + k̂²) = ∫ds e^{−s(M² + k̂²)}`, and the zone integral of `e^{−4s sin²(k/2)}` in each direction is `e^{−2s}I₀(2s)`, so

    G(0) = ∫_0^∞ ds e^{−sM²} [e^{−2s} I₀(2s)]^d   (lattice units).

**Example 2.19** (Why the tuning diverges once fields interact). The program evaluates this integral at fixed physical `m = 1` for decreasing `a`, in one, two and four dimensions, and checks the two- and four-dimensional values against the module's momentum sum `lattice_propagator_fourier`:

```text
--- Example 2.19: Why the tuning diverges once fields interact
G(0) = <phi(x)^2> at fixed physical m = 1, in physical units, d = 1, 2, 4:
     a       d = 1          d = 2         (1/4pi) ln(32/(m a)^2)   d = 4 times a^2
   0.500   0.48507125     0.37685527    0.38611230               0.14538800
   0.100   0.49937617     0.64155998    0.64226230               0.15433895
   0.020   0.49997500     0.89837136    0.89841230               0.15490143
   0.004   0.49999900     1.15456015    1.15456230               0.15493179
  check, d = 4 at M = ma = 0.5: proper time 0.14538800   24^4 momentum sum 0.14538801
```

In one dimension `G(0)` converges to `1/(2m) = 0.5`. In two dimensions it grows like `(1/4π) ln(32/(ma)²)`, without bound as `a → 0`. In four dimensions `a²G(0)` approaches the constant `0.1549`, so `G(0) ≈ 0.1549/a²` diverges quadratically. The proper-time integral and the explicit momentum sum agree in both checks. So the tadpole mass shift `(λ/2)G(0)` is finite in `d = 1`, grows logarithmically in `d = 2` and quadratically in `d = 4`. To hold the physical mass fixed as `a → 0`, the bare mass must be tuned by an amount that *diverges*: `m²(a) ≈ m_phys² − (λ/2)(0.1549/a²)` in four dimensions. That divergent tuning is renormalization, and [Chapter 4](04-loops-regularization.md) and Chapter 5 develop it with dimensional regularization instead of a lattice. The free field's finite `O(a²)` shift is its harmless ancestor.

#### Exercises

**Exercise 2.19.** What bare mass makes the measured mass `m̂/a` equal to 1 at `a = 1`?

<details><summary>Answer</summary>

`m = (2/a) sinh(a/2) = 2 sinh(1/2) = 1.0421906`. Check: `2 arcsinh(1.0421906/2) = 2 arcsinh(0.5210953) = 1.0000000`.

</details>

**Exercise 2.20.** In two dimensions, show that `G(0) = ∫d²k/(2π)² 1/(k̂² + m²)` grows like `(1/4π) ln(1/m²)` as `m → 0` (lattice units, `a = 1`), and test this on a `1024²` lattice with `lattice_propagator_fourier` by comparing `m = 0.1` with `m = 0.05`. What does the result imply for a massless scalar in two dimensions?

<details><summary>Answer</summary>

Near `k = 0` the integrand is `1/(k² + m²)`, and `∫d²k/(2π)² 1/(k² + m²)` up to a cutoff `Λ` is `(1/4π) ln(1 + Λ²/m²) ≈ (1/4π) ln(Λ²/m²)`; the rest of the zone contributes a constant. Halving `m` therefore adds `(1/4π) ln 4 = 0.11032`. On the `1024²` lattice the program finds `G(0) = 0.64156` and `0.75237`, a difference of `0.11081`; the small excess is the `O(m² ln m)` correction. Fluctuations `⟨φ²⟩` diverge in the infrared as `m → 0`: a massless scalar cannot have a sharp vacuum value in two dimensions, so a continuous symmetry cannot break spontaneously there and there are no Goldstone bosons (Coleman 1973; Mermin and Wagner 1966 for magnets). The quantum field theory book, §12.1.3, discussed why an infinite system can stay in one vacuum; in two dimensions, for a continuous symmetry, it cannot.

</details>

**Exercise 2.21.** Using Example 2.19, estimate the bare `m²` needed at `a = 0.1` in four dimensions to get `m_phys = 1` with `λ = 1`, at first order in `λ`. Is the bare `m²` positive?

<details><summary>Answer</summary>

`a²G(0) = 0.15434` at `a = 0.1`, so `G(0) = 15.43` and `(λ/2)G(0) = 7.72`. The bare `m² ≈ 1 − 7.72 = −6.72`: negative. The bare mass-squared of an interacting lattice theory near the continuum is large and negative, and it must be tuned against the cutoff to leave a small positive physical mass. This fine tuning is the hierarchy problem in miniature.

</details>

## 2.4 Transfer Matrices and Reflection Positivity

The Euclidean path integral has no Hamiltonian in it, only an action. Yet the correlators of §2.3 decay at rates that look like energy gaps, and the partition functions of §2.2 look like thermal traces. The **transfer matrix** makes the connection explicit: it is the operator that advances the system by one lattice step in imaginary time, and its logarithm is the Hamiltonian. This sub chapter builds it for the free field, recovers the oscillator, does the same for the Ising chain, and then asks the question the Osterwalder–Schrader theorem answers: when does a Euclidean theory have a Hamiltonian at all?

### 2.4.1 The Transfer Matrix of the Free Field

#### Factorizing the Weight

The lattice action couples only neighbouring sites, so `e^{−S}` is a product of factors, each depending on two neighbours. It is convenient to work in **lattice-field units**, `φ_lat = φ/√a`, in which the 1D action becomes `S = Σ_n[½(φ_{n+1} − φ_n)² + ½M²φ_n²]` with `M = ma` (the factor `a` disappears). Split each site's mass term evenly between the two bonds that touch it, `½M²φ_n² = ¼M²φ_n² + ¼M²φ_n²`. Then

    e^{−S} = Π_n T(φ_n, φ_{n+1}),     T(φ, φ′) = exp(−¼M²φ² − ½(φ − φ′)² − ¼M²φ′²).

Read `T(φ, φ′)` as the matrix element of an operator between "position" states `|φ⟩` and `|φ′⟩`. The integral over the field at each site is then a matrix product, and the periodic boundary condition closes it into a trace:

    Z = ∫ Π_n dφ_n Π_n T(φ_n, φ_{n+1}) = Tr T^N.

This is the same construction as the Ising transfer matrix, which the computational-physics book, Exercise 10.5, used to reduce the cost of a two-dimensional partition function to that of a matrix power: rows of spins there, time slices of a field here. The symmetric split of the mass term makes `T` a symmetric kernel. The module's `gaussian_transfer_matrix(mass, spacing)` samples it on a uniform grid of 201 field values in `[−10, 10]`, with the grid spacing `h` as the integration weight, so that matrix products approximate the integrals over intermediate fields.

**Example 2.20** (e^(−S) is a product of transfer-matrix elements). The program draws five random field values (seeded), evaluates the product of the exact kernel `T` around the ring, and compares with the action computed from the module's kernel, `½φᵀ(−Δ + M²)φ`:

```text
--- Example 2.20: e^(-S) is a product of transfer-matrix elements
five sites, lattice-field units, M = ma = 0.5, phi = +0.0012 +0.2987 -0.2741 -0.8906 -0.4547
  -ln prod_n T(phi_n, phi_(n+1)) = 0.7428347299
  S = 1/2 phi.(-Delta + M^2).phi  = 0.7428347299
  grid matrix: 201 x 201, field values in [-10, 10], symmetric to rounding
```

The two agree to ten digits. The factorization is exact, not an approximation: it is the action rewritten. The grid version of `T` is symmetric to rounding, as a real symmetric kernel must be.

#### The Spectrum, from Mehler's Formula

A real symmetric operator has real eigenvalues `λ₀ ≥ λ₁ ≥ …` and orthonormal eigenvectors. In terms of them,

    Z = Tr T^N = Σ_k λ_k^N.

For the Gaussian `T` the spectrum is known in closed form. Mehler's formula gives the imaginary-time kernel of a harmonic oscillator with mass `μ` and frequency `ω`:

    ⟨φ|e^{−τH}|φ′⟩ = √(μω/(2π sinh ωτ)) exp(−μω[(φ² + φ′²) cosh ωτ − 2φφ′]/(2 sinh ωτ)).

This has exactly the form of `T`: a Gaussian in `φ` and `φ′` with a cross term. Match the coefficients at `τ = a`. The cross term `φφ′` gives `μω/sinh(ωa) = 1`. The `φ²` term gives `μω cosh(ωa)/(2 sinh ωa) = ½ + M²/4`, so `cosh(ωa) = 1 + M²/2`, which is the defining equation of the lattice mass: `ωa = m̂`. The prefactor is then `√(1/2π)`. Therefore

    T = √(2π) e^{−aH},   H = oscillator of frequency ω = m̂/a,   λ_k = √(2π) e^{−m̂(k + ½)}.

The transfer matrix *is* the imaginary-time evolution operator for one lattice step, and the Hamiltonian it defines is a harmonic oscillator, but with the lattice frequency `m̂/a`, not the bare `m`. The advanced quantum mechanics book, §8.3.2, made the same match for a quantum particle on a time lattice and found the same lowered frequency.

**Example 2.21** (The transfer-matrix spectrum). The program diagonalizes the grid matrix for `m = 1`, `a = 0.5` and compares the four largest eigenvalues with Mehler's prediction:

```text
--- Example 2.21: The transfer-matrix spectrum
201 field values in [-10, 10], m = 1, a = 0.5:
  lambda_k/sqrt(2 pi), k = 0..3: 0.78077641  0.47597051  0.29015724  0.17688327
  e^(-mhat (k + 1/2)):           0.78077641  0.47597051  0.29015724  0.17688327
  ln(lambda0/lambda1) = 0.49493292 = mhat;  omega = mhat/a = 0.98986585
```

The eigenvalues match `√(2π)e^{−m̂(k+½)}` to ten digits, and the ratio of the two largest gives the lattice mass, `ln(λ₀/λ₁) = m̂ = 0.49493292`. The frequency `ω = m̂/a = 0.98986585` is the decay rate per unit length that Example 2.13 found in the propagator and Example 2.15 read off as an effective mass. The advanced quantum mechanics book, Example 8.16, reports the same `0.98986585` for its time step `Δτ = 0.5`: the oscillator in imaginary time and the 1D free field on a lattice are one and the same object. A grid of 201 points with spacing 0.1 is ample, because the kernel varies on scales of order 1 and the eigenfunctions are smooth Gaussians times polynomials.

#### Correlators as Sums over States

Correlators follow the same way. Inserting `φ` at two sites `n` apart into the trace,

    G(n) = Tr(T^{N−n} φ T^n φ) / Tr T^N  →  Σ_k |⟨0|φ|k⟩|² (λ_k/λ₀)^n   as N → ∞,

where `|0⟩` is the eigenvector of the largest eigenvalue and `φ` acts as multiplication by the field value. This is Example 2.5's spectral formula on the lattice: a sum of decaying exponentials `e^{−(E_k − E₀)na}` with non-negative weights. The decay rate of correlations is the gap of `−ln T`: `m̂ = ln(λ₀/λ₁)`, provided `⟨0|φ|1⟩ ≠ 0`. A correlation length is an energy gap, measured in imaginary time.

For the oscillator, `φ` is the position operator, which connects the ground state only to the first excited state, with `|⟨0|φ|1⟩|² = 1/(2μω) = 1/(2 sinh m̂)`.

**Example 2.22** (One state in the phi channel). The program computes the matrix elements `⟨0|φ|k⟩` from the grid eigenvectors of `T`:

```text
--- Example 2.22: One state in the phi channel
|<0|phi|k>|^2 from the eigenvectors of T (lattice-field units):
  k=1: 9.701e-01  k=2: 4.226e-31  k=3: 1.216e-31  k=4: 2.417e-31  k=5: 1.138e-32
  k = 1: 0.97014250   1/(2 sinh mhat) = 0.97014250
  physical units: a |<0|phi|1>|^2 = 0.48507125 = G(0) of Example 2.13
```

Only `k = 1` is reached. The others vanish to `10⁻³¹`, far below rounding of the weight itself. The single weight equals `1/(2 sinh m̂) = 0.97014250`, and converted back to physical units it is `G(0) = 0.48507125` of Example 2.13. This is why the effective mass of Example 2.15 had no approach to a plateau: there was only one state to see. In an interacting theory `φ` reaches `k = 3, 5, …` as well (Example 2.5), and the effective mass settles only at large `n`.

#### Exercises

**Exercise 2.22.** Carry out the matching of Mehler's kernel to `T` and show that the prefactor `√(μω/(2π sinh ωa))` is exactly `1/√(2π)`. What is the "mass" `μ` of the oscillator, in lattice units?

<details><summary>Answer</summary>

From the cross term, `μω = sinh(ωa)`, so `μω/(2π sinh ωa) = 1/(2π)` and the prefactor is `1/√(2π)`. With `ωa = m̂` and time measured in lattice steps (`a = 1`), `μ = sinh(m̂)/m̂`, which is `1.04133` for `m̂ = 0.49493` and tends to 1 as `m̂ → 0`. The lattice oscillator has both a slightly wrong frequency and a slightly wrong mass, as the advanced quantum mechanics book, §8.3.2, also found.

</details>

**Exercise 2.23.** Show that on a ring of `N` sites, the finite-`N` formula `G(n) = Tr(T^{N−n}φT^nφ)/Tr T^N` contains terms `(λ_k/λ₀)^{N−n}` as well as `(λ_k/λ₀)^n`. Which feature of §2.3.2 do they produce?

<details><summary>Answer</summary>

Inserting eigenvectors, `Tr(T^{N−n}φT^nφ) = Σ_{j,k} λ_j^{N−n} λ_k^n |⟨j|φ|k⟩|²`. The terms with `j = 0`, `k = 1` give `λ₀^{N−n}λ₁^n`, decaying with `n`; those with `j = 1`, `k = 0` give `λ₁^{N−n}λ₀^n`, growing with `n` and decaying with `N − n`. These are the images of §2.3.2, the backward route around the ring, and they produce the cosh form and the drop of the effective mass near `N/2`. In thermal language they are contributions from the thermally excited state `j = 1` at temperature `1/(Na)`.

</details>

**Exercise 2.24.** The grid in Example 2.21 has spacing `h = 0.1`. Estimate how small `h` must be for the grid transfer matrix to stay accurate if the action were `S = Σ[(φ_{n+1} − φ_n)²/(2ε) + …]` with a small time step `ε`.

<details><summary>Answer</summary>

The kinetic factor `e^{−(φ − φ′)²/(2ε)}` has width `√ε` in `φ − φ′`, and the equal-weight rule integrates it accurately only if `h` is well below `√ε`. As `ε → 0` the field grid must be refined as `√ε`, which the advanced quantum mechanics book, Exercise 8.19, demonstrates by failure. In lattice-field units with `ε = 1` the width is 1 and `h = 0.1` is ample.

</details>

### 2.4.2 Partition Functions and the Ising Chain

#### One Partition Function, Three Ways

Combine the results. With the measure `Π_n dφ_n/√(2π)`, the lattice path integral can be evaluated in three independent ways. As a Gaussian integral it is `det(−Δ + M²)^{−1/2}`, which the determinant identity of §2.2.1 turns into `1/(2 sinh(Nm̂/2))`. As a trace it is `Σ_k (λ_k/√(2π))^N = Σ_k e^{−Nm̂(k + ½)}`, the same geometric series summed. And as a thermal partition function it is `Tr e^{−βH}` for an oscillator of frequency `ω = m̂/a` at `β = Na`, which is `1/(2 sinh(βω/2))`, the same number again.

**Example 2.23** (One partition function, three ways). For `N = 16`, `m = 1`, `a = 0.5`, the program computes `ln Z` from `lattice_log_partition_1d` (a determinant), from the trace of `T^N` with the grid eigenvalues, and from the thermal formula:

```text
--- Example 2.23: One partition function, three ways
N = 16 sites, m = 1, a = 0.5, beta = N a = 8, omega = mhat/a = 0.98986585:
  ln Z: determinant -3.95909953   Tr T^N -3.95909953
        thermal oscillator -ln(2 sinh(beta omega/2)) -3.95909953
  continuum oscillator (omega = m = 1): -3.99966448
```

The three agree to eight decimals, and they agree *exactly*, not just as `a → 0`. The lattice field at spacing `0.5` is an exact thermal oscillator; it is merely an oscillator of frequency `0.98987` instead of 1, so its `ln Z` differs from the continuum oscillator's `−3.99966` by the frequency shift. This is a recurring pattern on the lattice. A discretization is not an approximation to the continuum theory so much as an exact theory with slightly different parameters, and the job of the continuum limit is to tune those parameters back.

#### Long Imaginary Time Projects onto the Ground State

As the length of imaginary time grows, the partition function is dominated by its largest term, `Z = e^{−βE₀}(1 + e^{−β(E₁ − E₀)} + …)`, and the free energy approaches the ground-state energy:

    F = −ln Z/β = E₀ − (1/β) ln(1 + e^{−βΔ} + …)  →  E₀,   Δ = E₁ − E₀.

For the oscillator exactly, `F = ω/2 + ln(1 − e^{−βω})/β`. In field theory this is how the vacuum is selected: an infinitely long imaginary time is an infinitely low temperature, and only the ground state survives. The quantum field theory book, §4.3.3, obtained the same projection from the `iε`; here it is a Boltzmann factor.

**Example 2.24** (Long imaginary time projects onto the ground state). The program evaluates the free energy from the determinant for ring lengths `N = 2` to `64` at `m = 1`, `a = 0.5`:

```text
--- Example 2.24: Long imaginary time projects onto the ground state
free energy F = -ln Z/beta, m = 1, a = 0.5, omega/2 = 0.49493292:
     N    beta    F (determinant)   omega/2 + ln(1 - e^(-beta omega))/beta   F - omega/2
     2     1.0    0.03031231        0.03031231                              -4.646e-01
     4     2.0    0.42062126        0.42062126                              -7.431e-02
     8     4.0    0.49011853        0.49011853                              -4.814e-03
    16     8.0    0.49488744        0.49488744                              -4.548e-05
    32    16.0    0.49493291        0.49493291                              -8.272e-09
    64    32.0    0.49493292        0.49493292                              -4.441e-16
```

At `β = 1` the free energy is far from `ω/2`; by `β = 8` (`N = 16`) it is within `5 × 10⁻⁵`, and by `β = 32` the difference is at the level of rounding. The approach is exponential, `F − ω/2 ≈ −e^{−βω}/β`, at the rate of the gap. In the language of the dictionary, `−F` is the logarithm of the partition function per unit imaginary time, and the vacuum energy density of a field theory is its zero-temperature limit. This is the quantity that the effective potential of Chapter 8 generalizes to a field held at a fixed value.

#### The Ising Chain

Nothing in the construction required the field to be continuous. Replace `φ_n` by an Ising spin `s_n = ±1` with energy `−J Σ s_n s_{n+1}` at temperature `T`, and write `K = J/(k_BT)`. The Boltzmann weight factorizes into `Π_n T(s_n, s_{n+1})` with the 2 × 2 transfer matrix

    T = [[e^K, e^{−K}], [e^{−K}, e^K]],   eigenvalues 2 cosh K and 2 sinh K,

with eigenvectors `(1, 1)/√2` and `(1, −1)/√2`. The partition function of a ring is `Z = (2 cosh K)^N + (2 sinh K)^N`, which the module computes as `ising_ring_partition`. The spin `s` maps the first eigenvector to the second, so the spin-spin correlator on an infinite chain is a single exponential, `⟨s₀s_r⟩ = (λ₁/λ₀)^r = tanh^r K`, and the correlation length is

    ξ = 1/ln(λ₀/λ₁) = 1/ln coth K.

**Example 2.25** (The Ising chain: the same construction with a spin). At `K = 1` the program diagonalizes `T`, compares `Z` for a ring of 10 spins with the sum over all `2¹⁰` configurations (`ising_ring_partition_brute`), checks the ring correlator `⟨s₀s₃⟩` against the formula with images, and evaluates `ξ` with `ising_chain_correlation_length`:

```text
--- Example 2.25: The Ising chain: the same construction with a spin
K = 1: T = [[e^K, e^-K], [e^-K, e^K]], eigenvalues 3.0861613, 2.3504024
  2 cosh K = 3.0861613, 2 sinh K = 2.3504024
  N = 10 ring: Z by 2^10 configurations = 83521.990563   lambda0^N + lambda1^N = 83521.990563
  <s_0 s_3>: enumeration 0.55399045   (t^3 + t^7)/(1 + t^10) = 0.55399045, t = tanh K
  xi = 1/ln(lambda0/lambda1) = 3.6718609 sites = 1/ln coth K = 3.6718609
```

The trace of `T¹⁰` reproduces the brute-force sum, and the correlator on the ring is `(t^r + t^{N−r})/(1 + t^N)` with `t = tanh K`: the same images as the free field's cosh form, now with a spin. The correlation length is `3.67` sites at `K = 1`. It is finite at every `K`, because `2 sinh K < 2 cosh K` strictly. It grows as the temperature drops, like `e^{2K}/2`, but it diverges only at `T = 0`. In the dictionary, the chain is a quantum system with a nonzero gap at every temperature: the one-dimensional Ising model has **no phase transition**. Two dimensions are different. The two-dimensional model's row-to-row transfer matrix, which Onsager (1944) diagonalized, has a gap that closes at a finite `K_c`, and Chapter 7 and Chapter 12 follow that story from the computational-physics book, §10.3.2, onward. The decimation that Chapter 7 applies to this same chain turns the transfer matrix into a renormalization-group map.

#### Exercises

**Exercise 2.25.** For the 1D Ising chain with `T = [[e^K, e^{−K}], [e^{−K}, e^K]]`, show that `ξ = 1/ln coth K`, and evaluate it at `K = 0.5`.

<details><summary>Answer</summary>

The eigenvalues are `2 cosh K` (eigenvector `(1, 1)`) and `2 sinh K` (eigenvector `(1, −1)`), so `ξ = 1/ln(λ₀/λ₁) = 1/ln(coth K) = 1.2954428` sites at `K = 0.5`. Diagonalizing `T` numerically with `ising_chain_correlation_length(0.5)` gives the same value. `ξ` is finite at every `T > 0`, so there is no phase transition in one dimension.

</details>

**Exercise 2.26.** Show that `ξ ≈ e^{2K}/2` at large `K`, and compare with Example 2.25 at `K = 1`.

<details><summary>Answer</summary>

`coth K = (1 + e^{−2K})/(1 − e^{−2K})`, so `ln coth K = 2e^{−2K} + O(e^{−6K})` and `ξ ≈ e^{2K}/2`. At `K = 1` this gives `e²/2 = 3.6945`, against the exact `3.6718609`; the difference is the `e^{−6K}` term. The correlation length grows exponentially as `T → 0`, but never becomes infinite at a nonzero temperature.

</details>

**Exercise 2.27.** Example 2.24 gives `F − ω/2 = −4.548 × 10⁻⁵` at `β = 8`. Assuming you know `E₀ = ω/2` but not the gap, extract the gap from this number.

<details><summary>Answer</summary>

`F − E₀ = ln(1 − e^{−βΔ})/β` for the oscillator, so `e^{−βΔ} = 1 − e^{β(F − E₀)}` and `Δ = −ln(1 − e^{β(F − E₀)})/β`. With `β(F − E₀) = −3.6384 × 10⁻⁴`, `1 − e^{−3.6384×10⁻⁴} = 3.6377 × 10⁻⁴` and `Δ = 7.919/8 = 0.98987`, the lattice frequency. Path-integral Monte Carlo codes extract gaps from the temperature dependence of thermodynamic quantities in exactly this way.

</details>

### 2.4.3 Reflection Positivity

Every Euclidean theory derived from a quantum one by Wick rotation inherits a positivity property from the positivity of norms in Hilbert space. The converse question, whether a given Euclidean action defines a quantum theory, turns on that property. This section states it, shows it failing for two lattice systems, and connects it to the existence of a Hermitian Hamiltonian.

#### The Reflection and the Positivity Condition

Let `Θ` reflect imaginary time, `τ → −τ`, and let it act on an observable `F` (a function of the fields) by reflecting the fields' arguments and taking the complex conjugate. **Reflection positivity** is the requirement that

    ⟨Θ(F) F⟩ ≥ 0   for every F supported at τ > 0.

In a theory with a Hilbert space this is a norm. If `F` creates the state `F|0⟩` by acting at positive times, `Θ(F)` is its Hermitian conjugate acting at negative times, and `⟨Θ(F)F⟩ = ‖F|0⟩‖² ≥ 0`. Example 2.5 was a special case: there `F = Σ_i c_i x(τ_i)` and the condition reads `Σ_ij c_i c_j G(τ_i + τ_j) ≥ 0`, which holds because every weight `|⟨0|x|n⟩|²` is non-negative.

On a lattice there are two natural reflection planes: through a row of sites (**site reflection**) or midway between two rows (**link reflection**). For a nearest-neighbour action the two lead to different conditions on `T`. For link reflection between sites 0 and 1, split the path integral at the plane. The integral over the fields at sites `1, 2, …`, weighted by `F` and the transfer matrices, defines a function `Ψ_F(φ₁)`; by symmetry the other half gives `Ψ_F(φ₀)*`, and the single bond crossing the plane gives `T(φ₀, φ₁)`:

    Z ⟨Θ(F)F⟩ = ∫ dφ₀ dφ₁ Ψ_F(φ₀)* T(φ₀, φ₁) Ψ_F(φ₁) = ⟨Ψ_F|T|Ψ_F⟩.

Since `Ψ_F` can be essentially any function, link reflection positivity holds exactly when `T` is a **positive operator**, all its eigenvalues non-negative. For site reflection no bond crosses the plane, and `Z⟨Θ(F)F⟩ = ∫dφ₀ |Ψ_F(φ₀)|² ≥ 0` for any real symmetric `T`.

**Example 2.26** (An antiferromagnet has no positive transfer matrix). Take the Ising chain with `K = −0.5`, an antiferromagnet. Its transfer matrix has eigenvalues `2 cosh K > 0` and `2 sinh K < 0`. The program evaluates both kinds of reflection for `F = s₁` on a 12-spin ring by enumeration:

```text
--- Example 2.26: An antiferromagnet has no positive transfer matrix
K = -0.5: eigenvalues of T: 2.2552519, -1.0421906
  N = 12 ring, by enumeration:
  link reflection, F = s_1:  <Theta(F) F> = <s_0 s_1>    = -0.46227856   (tanh K = -0.46211716)
  site reflection, F = s_1:  <Theta(F) F> = <s_-1 s_1>   = +0.21397611   (tanh^2 K = +0.21355227)
  two steps: eigenvalues of T^2: 5.0861613, 1.0861613
```

Under link reflection `s₁` maps to `s₀`, and `⟨s₀s₁⟩ = −0.462 < 0`: link reflection positivity fails, as it must with a negative eigenvalue. Under site reflection `s₁` maps to `s₋₁`, and `⟨s₋₁s₁⟩ = +0.214 > 0`. (The small differences from `tanh K` and `tanh² K` are the ring's images.) The antiferromagnet is a perfectly good statistical system; what it lacks is a Hamiltonian for a *single* step, since `−ln T` would require the logarithm of a negative number. Its two-step transfer matrix `T²` is positive, and a Hamiltonian exists for steps of `2a`: the staggered order of an antiferromagnet repeats every two sites, and so does its quantum description.

#### Positive Transfer Matrices and a Hermitian Hamiltonian

When `T` is a positive operator with a largest eigenvalue, one can define

    H = −(1/a) ln(T/λ_norm),

and `H` is Hermitian (because `T` is symmetric) and bounded below (because `T` is bounded). This is what a Euclidean theory needs to be the continuation of a unitary one: a Hermitian generator of time translations whose spectrum starts somewhere. For the Gaussian kernel, positivity is easy to see. Write `T = D K D` with `D` multiplication by `e^{−M²φ²/4}` and `K(φ, φ′) = e^{−(φ − φ′)²/2}`. `K` is a convolution with a Gaussian, whose Fourier transform `√(2π)e^{−p²/2}` is positive, so `K` is a positive operator, and then `⟨f|DKD|f⟩ = ⟨Df|K|Df⟩ ≥ 0` for every `f`.

**Example 2.27** (The Hamiltonian behind the transfer matrix). The program takes the logarithms of the six largest grid eigenvalues of `T` at `m = 1`, `a = 0.5`, and compares the levels with the oscillator ladder `ω(k + ½)`:

```text
--- Example 2.27: The Hamiltonian behind the transfer matrix
H = -(1/a) ln(T/sqrt(2 pi)), levels k = 0..5 (m = 1, a = 0.5):
  0.49493292  1.48479877  2.47466462  3.46453046  4.45439631  5.44426215
  omega (k + 1/2):
  0.49493292  1.48479877  2.47466462  3.46453046  4.45439631  5.44426215
  the leading 30 eigenvalues of T are all positive
```

The reconstructed Hamiltonian has the evenly spaced ladder of an oscillator with `ω = 0.98986585`, starting at the zero-point energy `0.49493292`. The leading eigenvalues are all positive. The smallest ones on the 201-point grid, below about `10⁻¹⁶` of the largest, are rounding noise and come with either sign, which is why the program checks positivity only where the eigenvalues are resolved. The free lattice field is reflection positive, and the Hamiltonian it defines is exactly the one Mehler's formula promised.

#### Improved Actions and Their Ghosts

Section 2.3.3 found that the standard lattice action has `O(a²)` errors. A tempting remedy is a better derivative. The five-point formula

    −Δ_imp φ_n = (φ_{n+2} − 16φ_{n+1} + 30φ_n − 16φ_{n−1} + φ_{n−2})/12

approximates `−∂²` with an `O(a⁴)` error instead of `O(a²)`. Its symbol is `(1 − cos k)(7 − cos k)/3`, which agrees with `k²` to order `k⁴`. But the action now couples next-nearest neighbours, and that changes the spectral structure. In terms of `c = cos k` the propagator is `3/((c − c₁)(c − c₂))` with `c₁,₂ = 4 ∓ √(9 − 3M²)`. Partial fractions and the integral `∫dk/2π e^{ikn}/(cosh E − cos k) = e^{−E|n|}/sinh E` give

    G(n) = w₁ e^{−E₁|n|} + w₂ e^{−E₂|n|},   cosh E_i = c_i,   w₁ = 3/((c₂ − c₁) sinh E₁) > 0,   w₂ = −3/((c₂ − c₁) sinh E₂) < 0.

The physical state `E₁` is accompanied by a second state `E₂` at the scale of the cutoff, and its weight is *negative*. No Hilbert space has a state of negative norm, so this "ghost" signals that reflection positivity has failed.

**Example 2.28** (An improved action and its ghost). For `M = ma = 1`, the program inverts the improved kernel on a 64-site ring, compares with the two-exponential formula, and evaluates the reflection-positivity Gram matrix `⟨Θ(φ_i)φ_j⟩ = G(i + j)` for `F = c₁φ₁ + c₂φ₂`:

```text
--- Example 2.28: An improved action and its ghost
M = ma = 1, kernel M^2 + (phi_(n+2) - 16 phi_(n+1) + 30 phi_n - ...)/12:
  poles: cosh E = 4 -+ sqrt(9 - 3M^2): E1 = 1.00629594, E2 = 2.55108307
  standard action: mhat = 2 arcsinh(M/2) = 0.96242365; continuum 1
  weights: w1 = +0.51679629, w2 = -0.09611130
   n    G(n) (64-site inverse)   w1 e^(-E1 n) + w2 e^(-E2 n)
   0    0.4206849922             0.4206849922
   1    0.1814291092             0.1814291092
   2    0.0684809106             0.0684809106
   3    0.0252027494             0.0252027494
  F = c1 phi_1 + c2 phi_2: Gram matrix <phi_-i phi_j> = G(i + j), det = -3.339575e-06
  w1 w2 e^(-2E1 - 2E2)(e^(-E1) - e^(-E2))^2 = -3.339575e-06
  Gram eigenvalues: -4.295253e-05, +7.775036e-02
```

The improvement works for the physical mass: `E₁ = 1.0063` is much closer to the continuum value 1 than the standard action's `m̂ = 0.9624`. But the propagator now contains a second exponential with `E₂ = 2.55` and the negative weight `w₂ = −0.096`. The Gram matrix has a negative determinant, `−3.34 × 10⁻⁶`, equal to the closed form `w₁w₂ e^{−2E₁−2E₂}(e^{−E₁} − e^{−E₂})²`, and so a negative eigenvalue: there is an `F` with `⟨Θ(F)F⟩ < 0`. For the standard action the same determinant is exactly zero, because its infinite-lattice propagator is a single exponential. The ghost lives at the cutoff scale and decouples from long-distance physics as `a → 0`, so improved actions are widely and successfully used. But at finite spacing they do not define a quantum Hamiltonian, and an effective mass computed from them can approach its plateau from the wrong side.

#### Exercises

**Exercise 2.28.** Show that site reflection positivity holds for the Ising antiferromagnet for every observable `F(s₁)`, not just `F = s₁`.

<details><summary>Answer</summary>

Any function of one spin is `F = α + γs₁`. Under site reflection, `⟨Θ(F)F⟩ = |α|² + (α*γ + γ*α)⟨s₁⟩ + |γ|²⟨s₋₁s₁⟩`. On the infinite chain `⟨s₁⟩ = 0` and `⟨s₋₁s₁⟩ = tanh²K ≥ 0`, so the result is `|α|² + |γ|² tanh²K ≥ 0`. More generally, site reflection gives `∫dφ₀|Ψ_F(φ₀)|²` for any real symmetric `T`, whatever the sign of its eigenvalues.

</details>

**Exercise 2.29.** For the improved action of Example 2.28, find the ghost's energy `E₂` in the limit `M → 0`. Does the ghost approach the physical state as the lattice becomes finer?

<details><summary>Answer</summary>

At `M = 0`, `c₂ = 4 + √9 = 7` and `E₂ = arccosh 7 = 2.6339` in lattice units, so the ghost sits at `2.63/a` in physical units. As `a → 0` at fixed physical mass, `M = ma → 0` and the ghost's energy grows like `1/a` while the physical `E₁/a → m`. The ghost runs away to the cutoff and its contribution to `G(n)` at fixed physical distance `x = na` falls like `e^{−2.63x/a}`.

</details>

**Exercise 2.30.** A Monte Carlo simulation samples `e^{−S_E}` and does not care whether the action is reflection positive. Why should a lattice practitioner care?

<details><summary>Answer</summary>

Sampling requires only a positive weight. But interpreting the results as particle masses and matrix elements requires a Hilbert space: the effective mass is meaningful because `G(n) = Σ w_k e^{−E_k n}` with `w_k ≥ 0`, so it decreases monotonically to the lowest energy. With negative weights the effective mass can rise towards its plateau, plateaus can be mimicked or hidden, and variational methods that diagonalize matrices of correlators, which rely on positive-definite Gram matrices, can fail. Reflection positivity is what makes Euclidean numbers into Minkowski physics.

</details>

## Further reading

- G. C. Wick, *Properties of Bethe–Salpeter wave functions*, Physical Review, 1954.
- K. Osterwalder and R. Schrader, *Axioms for Euclidean Green's functions*, Communications in Mathematical Physics, 1973.
- M. Kac, *On distributions of certain Wiener functionals*, Transactions of the American Mathematical Society, 1949.
- S. Coleman, *There are no Goldstone bosons in two dimensions*, Communications in Mathematical Physics, 1973.
- N. D. Mermin and H. Wagner, *Absence of ferromagnetism or antiferromagnetism in one- or two-dimensional isotropic Heisenberg models*, Physical Review Letters, 1966.
- L. Onsager, *Crystal statistics. I. A two-dimensional model with an order-disorder transition*, Physical Review, 1944.
- J. Glimm and A. Jaffe, *Quantum Physics: A Functional Integral Point of View*, 2nd ed., Springer, 1987.
- M. Creutz, *Quarks, Gluons and Lattices*, Cambridge University Press, 1983.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge University Press, 1994.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
