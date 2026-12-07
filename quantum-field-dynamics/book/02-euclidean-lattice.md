# Chapter 2 — Euclidean Field Theory and Statistical Mechanics

[Chapter 1](01-path-integrals.md) built the path integral of a field and found its weak point at once: every mode of a Minkowski path integral contributes a factor `∫dx e^{iax²/2}` whose integrand has modulus 1 everywhere, so it converges only through cancellation, and an infinite product of such factors defines nothing. This chapter turns the time axis through 90° in the complex plane before doing any integral. After the turn, the oscillating weight `e^{iS}` becomes a real, damped weight `e^{−S_E}`. A path integral with a real positive weight is a probability distribution, and a field theory with such a weight is a problem in classical statistical mechanics. That identification is the subject of the chapter, and the rest of the book stands on it: the renormalization group of [Chapter 6](06-renormalization-group.md) is a statement about coarse-graining a statistical system, the critical phenomena of [Chapter 7](07-critical-phenomena.md) are field theories in disguise, and the lattice simulations of [Chapter 12](12-lattice-field-theory.md) compute quantum field theory by sampling a Boltzmann distribution.

[Sub chapter 2.1](#21-the-wick-rotation) makes the Wick rotation precise and fixes the Euclidean conventions. [Sub chapter 2.2](#22-quantum-theory-as-statistical-mechanics) builds the dictionary between quantum and statistical physics: traces are periodic path integrals, temperature is a length of imaginary time, a mass is an inverse correlation length. [Sub chapter 2.3](#23-the-free-field-on-a-lattice) solves the free field on a one-dimensional lattice exactly and finds that the mass in the lattice action is not the mass a correlator measures. [Sub chapter 2.4](#24-transfer-matrices-and-reflection-positivity) recovers the Hamiltonian from the transfer matrix, which is how a Euclidean theory remembers that it came from a quantum one.

After the chapter you will be able to say when the rotation is allowed, evaluate a partition function as a determinant, compute the lattice propagator by residues and read a mass off a correlator, explain why the bare mass must be tuned with the spacing, and build a transfer matrix for the oscillator and the Ising chain alike. The single most useful sentence of the chapter is this one: *a quantum field theory in `d` spacetime dimensions at temperature `T` is a classical statistical system in `d` dimensions, one of which has length `1/T`.*

Units are natural, `ħ = c = 1`, and `k_B = 1` where a temperature appears. From [§2.1.2](#212-euclidean-conventions-and-schwinger-functions) on, the signature is Euclidean (metric `δ_μν`) unless a line says otherwise. Lattice quantities are in lattice units unless stated. The notebook `notebooks/ch02-euclidean-lattice.ipynb` plots the propagators, effective masses, mass shift and free energy described below; the program `book/examples/ch02.py` prints and checks every number quoted in the examples.

## 2.1 The Wick Rotation

The Wick rotation is a change of integration contour, nothing more. Its power comes from where it lands: on integrals with positive, decaying integrands, which can be evaluated, bounded and sampled. This sub chapter performs the rotation on a single mode and on a propagator, then fixes the Euclidean conventions and asks what Euclidean correlators know about the Minkowski world.

### 2.1.1 Rotating the Time Contour

An integral of an analytic function does not change when its contour is deformed, provided the deformation crosses no singularity and the arcs at infinity vanish. The rotation uses this freedom to swap an oscillating integrand for a damped one.

#### From Oscillating to Damped Weights

Write the Minkowski action of a scalar field with a potential `V(φ)` in the mostly-minus signature of the quantum field theory book:

    S_M = ∫dt d³x [½φ̇² − ½(∇φ)² − ½m²φ² − V(φ)].

The path integral weight is `e^{iS_M}`. Now substitute `t = −iτ` with `τ` real. Then `dt = −i dτ` and `∂_t = i∂_τ`, so `φ̇² = (∂_tφ)² = −(∂_τφ)²`. Every term in the bracket picks up the same sign:

    i S_M = i(−i) ∫dτ d³x [−½(∂_τφ)² − ½(∇φ)² − ½m²φ² − V(φ)] = −S_E,

    S_E = ∫ dᵈx [½ ∂_μφ ∂_μφ + ½m²φ² + V(φ)],      Z[J] = ∫ Dφ e^{−S_E + ∫Jφ}.

Time and space derivatives now enter with the same sign, `∂_μφ∂_μφ = (∂_τφ)² + (∇φ)²`, a sum of squares: that is the meaning of "Euclidean". For a potential bounded below, `S_E` is bounded below, and the weight `e^{−S_E}` is a Boltzmann factor.

The same rotation, done to a single integration variable, is what [§1.3.3](01-path-integrals.md#133-where-it-fails-the-minkowski-integral-oscillates) used to rescue one oscillating mode. The integral `I = ∫dx e^{iax²/2}` can be taken along any ray `x = e^{iθ}s` with `0 < θ < π/2`. Along such a ray the exponent is `iae^{2iθ}s²/2`, whose real part `−a sin(2θ)s²/2` is negative, so the integrand decays like a Gaussian. By Cauchy's theorem the value does not depend on `θ`. At `θ = π/4` the integrand is `e^{iπ/4}e^{−as²/2}`, a real Gaussian times a constant phase.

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

Every ray gives the same number to eight decimals. On the real axis the integral converges only conditionally ([§1.3.3](01-path-integrals.md#133-where-it-fails-the-minkowski-integral-oscillates) found a truncation error falling as slowly as `2/L`); any positive angle makes it absolutely convergent. The rotation does not change the answer, only how hard it is to get. Picture the integrand as an arrow: on the real axis it has unit length and spins, and the sum survives only by near-perfect cancellation; on the ray at `π/4` the arrows shrink and all point the same way.

#### The iε Chooses the Direction

For a propagator the direction of rotation matters, and the Feynman `iε` decides it. In momentum space the time-ordered propagator of a mode of frequency `ω = √(𝐤² + m²)` contains the energy integral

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

All counterclockwise rotations give `−iπ/ω`, the Feynman answer. The clockwise ones give `+iπ/ω`, the opposite sign, because they have crossed the two poles (Exercise 2.2 does the residue bookkeeping). The real-axis integral with a small `ε` agrees with the counterclockwise result up to terms of order `ε`. This is the content of Wick's observation (Wick 1954): the `iε` that encodes causality is exactly the instruction that makes the rotation to imaginary energy, and hence imaginary time, legal. The pairing `k₀ = ik₄` with `t = −iτ` keeps the phase `k₀t = k₄τ` real.

After the rotation every term of `S_E` is a penalty, and nothing cancels: a rough path that in Minkowski space differed from a smooth one only by a phase is now exponentially suppressed. (Typical continuum paths are nevertheless rough, as the advanced quantum mechanics book, §8.4.2, showed: rough paths vastly outnumber smooth ones.)

#### Exercises

**Exercise 2.1.** Show that the rotation `t = −iτ` turns the Schrödinger evolution operator `e^{−iHt}` into `e^{−Hτ}`, and explain why `t = +iτ` would be useless for a Hamiltonian bounded below but not above.

<details><summary>Answer</summary>

With `t = −iτ`, `−iHt = −iH(−iτ) = −Hτ`. The factors `e^{−E_nτ}` are bounded for `τ > 0` because the `E_n` are bounded below; `e^{+Hτ}` would amplify high energies without bound, and in the path integral give `e^{+S_E}`, so every integral would diverge.

</details>

**Exercise 2.2.** The lines at `θ = π/4` and `θ = −π/4` of Example 2.2 bound a "bow tie" of two wedges, one around the positive real axis and one around the negative real axis. Show that `J(−π/4) − J(π/4) = 2πi/ω` by residues. Why would comparing `θ = π/2` with `θ = −π/2` prove nothing?

<details><summary>Answer</summary>

The right wedge contains the pole at `ω − iε′`, with residue `+1/(2ω)`; the left wedge contains the pole at `−ω + iε′`, with residue `−1/(2ω)`. Going out along one line and back along the other traverses the right wedge counterclockwise and the left wedge clockwise, so `J(−π/4) − J(π/4) = 2πi[1/(2ω) − (−1/(2ω))] = 2πi/ω`, which is `iπ/ω − (−iπ/ω)` as printed. The lines at `θ = ±π/2` are the same line, the imaginary axis, traversed in opposite directions, so their integrals differ by a sign whatever the poles do.

</details>

### 2.1.2 Euclidean Conventions and Schwinger Functions

We fix the conventions for the rest of the book and ask the converse question: can Euclidean correlators alone recover the quantum theory?

#### Metric, Momenta and the Propagator

From here on, unless stated otherwise: `x = (τ, 𝐱)` with `τ = x₄`, the metric is `δ_μν`, and `p² = p₄² + |𝐩|² ≥ 0`. The free action `½∫(∂φ)² + ½m²∫φ²` has the kinetic operator `−∂² + m²`, and its inverse, the Euclidean propagator, is

    G(x − y) = ⟨φ(x)φ(y)⟩ = ∫ dᵈp/(2π)ᵈ e^{ip·(x−y)} / (p² + m²).

The denominator is at least `m²`, so no prescription is needed. Compared with the Minkowski `i/(p² − m² + iε)`, the `i` (from the oscillating weight), the sign of `p²` (from the metric) and the `iε` (from poles now off the contour) are all gone.

The proper-time representation makes the diffusion analogy exact. Write `1/(p² + m²) = ∫_0^∞ ds e^{−s(p² + m²)}`, a "Schwinger proper-time" integral. The Fourier transform of `e^{−sp²}` in `d` dimensions is the heat kernel `(4πs)^{−d/2} e^{−x²/(4s)}`: the probability density of a particle that diffuses with unit diffusion constant for a time `s`. So

    G(x) = ∫_0^∞ ds (4πs)^{−d/2} e^{−sm² − x²/(4s)}.

The propagator is the total time a diffusing particle, started at the origin, spends at `x`, when it dies at rate `m²`. In four dimensions the integral gives `G(r) = m K₁(mr)/(4π²r)` with `K₁` a modified Bessel function. At short distance `K₁(z) ≈ 1/z` and the propagator is the massless `1/(4π²r²)`; at long distance `K₁(z) ≈ √(π/2z) e^{−z}` and it decays exponentially with rate `m`.

**Example 2.3** (The 4D Euclidean propagator as a diffusion kernel). The program evaluates the proper-time integral by quadrature and compares it with `m K₁(mr)/(4π²r)` from SciPy:

```text
--- Example 2.3: The 4D Euclidean propagator as a diffusion kernel
G(r) = int_0^inf ds (4 pi s)^(-2) e^(-s m^2 - r^2/(4 s)), m = 1:
    r     proper time     m K1(m r)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)
   0.1   2.49600804e+00   2.49600804e+00         2.53302959e+00
   0.5   8.39162875e-02   8.39162875e-02         1.01321184e-01
   1.0   1.52464883e-02   1.52464883e-02         2.53302959e-02
   2.0   1.77142209e-03   1.77142209e-03         6.33257398e-03
   4.0   7.90526802e-05   7.90526802e-05         1.58314349e-03
  r = 4: G/[sqrt(pi/(2r)) e^(-r)/(4 pi^2 r)] = 1.087638 (-> 1 as r -> infinity)
```

The columns agree. At `r = 0.1` the massive propagator is within 1.5% of the massless one; at `r = 4` it is 20 times smaller, and the remaining 8.8% against the asymptotic form is the correction `1 + 3/(8mr) − …`. *The mass sets the distance over which correlations die*: `1/m` is a correlation length.

#### Schwinger Functions

The Euclidean correlators `S_n(x₁, …, x_n) = ⟨φ(x₁)⋯φ(x_n)⟩_E`, computed with the weight `e^{−S_E}`, are called **Schwinger functions**. They are the Minkowski correlators continued to imaginary time. To see what they contain, take a quantum system with Hamiltonian `H`, ground state `|0⟩` of energy `E₀`, and an operator `x` (a field at one point of space, say). For `τ > 0` the Heisenberg operator in imaginary time is `x(τ) = e^{Hτ} x e^{−Hτ}`, and inserting a complete set of energy eigenstates gives

    G(τ) = ⟨0|x(τ) x(0)|0⟩ = Σ_n |⟨0|x|n⟩|² e^{−(E_n − E₀)τ}.

This formula carries three facts. Every weight `|⟨0|x|n⟩|²` is non-negative. Every exponent is a decay, since `E_n ≥ E₀`. And at long times the slowest decay wins, so `G(τ) ∝ e^{−(E₁ − E₀)τ}` where `E₁` is the lowest state that `x` can reach. In real time the same sum has phases `e^{−i(E_n − E₀)t}` that never settle: imaginary time sorts the states by energy.

**Example 2.4** (A Schwinger function is a sum of decaying exponentials). Take the anharmonic oscillator `H = p²/2 + x²/2 + x⁴/4`, which is `λ = 6` in the book's convention `λx⁴/4!`. The program builds `H` on a 1200-point grid with the module's `fd_hamiltonian`, diagonalizes it with `eigenstates`, and computes `G(τ)` twice: as the spectral sum above, and as `⟨xψ₀|e^{−(H−E₀)τ}|xψ₀⟩` with a matrix exponential. The last column is the *effective mass* `m_eff(τ) = −d ln G/dτ`:

```text
--- Example 2.4: A Schwinger function is a sum of decaying exponentials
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

The two columns agree, the even states have zero weight (`x` is odd), and the odd weights are positive. The effective mass falls from 1.40903 towards the gap `E₁ − E₀ = 1.404982` as the `n = 3` contribution dies. This is how a lattice simulation measures a particle mass: watch the logarithmic slope of a Euclidean correlator settle.

Osterwalder and Schrader (1973) turned this observation into a theorem. They gave conditions on a set of Schwinger functions under which the continuation can be run *backwards*: a Hilbert space, a Hamiltonian bounded below and a unitary Minkowski theory can be reconstructed from Euclidean data alone. Besides regularity, covariance, symmetry and clustering, the key condition is **reflection positivity**, here the non-negativity of the weights; [§2.4.3](#243-reflection-positivity) states it properly.

#### Exercises

**Exercise 2.3.** Derive the short-distance limit of the 4D propagator directly from the proper-time integral, and check it against the `r = 0.1` row of Example 2.3.

<details><summary>Answer</summary>

At `m = 0`, substitute `u = r²/(4s)`: `∫_0^∞ ds (4πs)^{−2} e^{−r²/4s} = (1/16π²)(4/r²)∫_0^∞ du e^{−u} = 1/(4π²r²)`. At `r = 0.1` the ratio is `2.49600804/2.53302959 = 0.98538`, and the expansion `mrK₁(mr) = 1 + (m²r²/2) ln(mr/2) + O(m²r²)` gives `1 + 0.005 ln 0.05 + … ≈ 0.985`.

</details>

**Exercise 2.4.** In Example 2.4, use the weights `|⟨0|x|1⟩|² = 0.3544` and `|⟨0|x|3⟩|² = 4.057 × 10⁻⁴` and the gaps to estimate `m_eff(0)` by hand.

<details><summary>Answer</summary>

`m_eff(0) = Σ_n w_n(E_n − E₀)/Σ_n w_n ≈ (0.3544 × 1.404982 + 0.000406 × 4.936186)/(0.3544 + 0.000406) = (0.49794 + 0.00200)/0.35481 = 1.4090`, matching the printed 1.40903. The `n = 5` term adds less than `10⁻⁵`.

</details>

**Exercise 2.5.** A student computes a Euclidean correlator and finds that `G(τ)` *increases* between `τ = 1` and `τ = 2`. Without knowing anything else, what can you conclude?

<details><summary>Answer</summary>

With a Hilbert space, `G(τ) = Σ w_n e^{−(E_n−E₀)τ}` with `w_n ≥ 0` cannot increase. Either the box is periodic and `G` is turning back up past the middle ([§2.3.2](#232-correlation-length-and-the-continuum-limit)), or some weights are negative: the action violates reflection positivity.

</details>

## 2.2 Quantum Theory as Statistical Mechanics

The rotated path integral looks like a partition function, and this sub chapter shows that it *is* one. The bridge is the trace `Tr e^{−βH}`: the partition function of a quantum system at temperature `T = 1/β`, and a Euclidean path integral over fields periodic in imaginary time.

### 2.2.1 Partition Functions as Periodic Paths

#### Slicing the Trace

[§1.1.1](01-path-integrals.md#111-the-sum-over-histories-revisited) derived the path integral by slicing the evolution operator `e^{−iHT}` into `N` factors and inserting complete sets of states between them. Run the same argument with `e^{−εH}` in place of `e^{−iεH}`. For one degree of freedom with `H = p²/2 + V(q)`, a single slice is, to first order in `ε`,

    ⟨q′|e^{−εH}|q⟩ ≈ ∫ dp/2π e^{ip(q′ − q)} e^{−ε[p²/2 + V(q)]} = (2πε)^{−1/2} exp(−ε[½((q′ − q)/ε)² + V(q)]).

The momentum integral is now a real Gaussian and produces the Euclidean kinetic term with a plus sign. The trace sets the last position equal to the first:

    Tr e^{−βH} = ∫ dq₀ ⟨q₀|e^{−εH}⋯e^{−εH}|q₀⟩ = lim_{N→∞} ∫ Π_{k=0}^{N−1} dq_k/√(2πε) e^{−S_E[q]},   Nε = β,

with `S_E = Σ_k ε[½((q_{k+1} − q_k)/ε)² + V(q_k)]` and `q_N = q₀`. For a field, `q_k` becomes `φ(𝐱, τ_k)`, and the result is

    Tr e^{−βH} = ∫_{φ(β) = φ(0)} Dφ e^{−S_E[φ]}.

The trace closes imaginary time into a circle of circumference `β`; for one particle, the advanced quantum mechanics book, §8.3.1, called the closed path a "ring polymer", beads tied by springs.

**Example 2.5** (The oscillator's partition function from N time slices). The oscillator with `ω = 1` at `β = 2` has `Z = Σ_n e^{−β(n+½)} = 1/(2 sinh(β/2)) = 0.42545906`. Slice `β` into `N` steps of length `a = β/N`. The sliced path integral is a Gaussian integral of the periodic `N`-site lattice field with mass `m = ω`, equal to `1/(2 sinh(Nm̂/2))` with `cosh m̂ = 1 + a²/2` (derived below and again in [§2.4.2](#242-partition-functions-and-the-ising-chain)). The module's `lattice_log_partition_1d` computes it as a determinant:

```text
--- Example 2.5: The oscillator's partition function from N time slices
omega = 1, beta = 2: Z = 1/(2 sinh(beta/2)) = 0.42545906
     N     a = beta/N   Z_N (det)     1/(2 sinh(N mhat/2))   Z_N - Z       ratio
     4    0.50000     0.43117444    0.43117444             +5.7154e-03   
     8    0.25000     0.42690722    0.42690722             +1.4482e-03   3.9467
    16    0.12500     0.42582235    0.42582235             +3.6328e-04   3.9863
    32    0.06250     0.42554996    0.42554996             +9.0899e-05   3.9966
    64    0.03125     0.42548179    0.42548179             +2.2730e-05   3.9991
  leading error (beta a^2/48) cosh(beta/2)/(2 sinh^2(beta/2)) at N = 64: +2.2731e-05
```

The determinant matches the lattice closed form, and both approach `Z` with an error that falls by 4 per halving of `a`. The lattice replaces `βω/2` by `Nm̂/2 = (β/2)(m̂/a)`, and [§2.3.3](#233-where-it-fails-the-lattice-mass-is-not-the-bare-mass) shows that `m̂/a = ω(1 − ω²a²/24 + …)`. Differentiating `Z(x) = 1/(2 sinh x)` gives `Z_N − Z = βa² cosh(β/2)/(96 sinh²(β/2))` at leading order, which is `2.2731 × 10⁻⁵` at `N = 64` against the measured `2.2730 × 10⁻⁵`.

#### Bosons Periodic, Fermions Antiperiodic

For fermions the analogue of `|q⟩` is the Grassmann coherent state `|θ⟩`, `c|θ⟩ = θ|θ⟩`, and the trace in this basis carries a sign:

    Tr O = ∫ dθ̄ dθ e^{−θ̄θ} ⟨−θ|O|θ⟩.

The minus sign comes from moving one Grassmann variable past another to close the trace, and it makes the last Grassmann field equal *minus* the first: fermions obey **antiperiodic** boundary conditions in imaginary time, `ψ(β) = −ψ(0)`.

Take `H = ωc†c`, with states `|0⟩` and `|1⟩` and `Tr e^{−βH} = 1 + e^{−βω}`. Slicing with step `a = β/N` and the Euclidean action `Σ_k ψ̄_k[ψ_k − (1 − aω)ψ_{k−1}]` gives a Grassmann Gaussian `∫Πdψ̄dψ e^{−ψ̄ᵀMψ} = det M` ([§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians)), where `M` has 1 on the diagonal and `−r = −(1 − aω)` just below it. The boundary condition decides the corner entry. Antiperiodic, `ψ_{−1} = −ψ_{N−1}`, puts `+r` in the top-right corner; periodic puts `−r`. Expanding the determinant of this cyclic matrix along its first row gives

    det M = 1 + r^N  (antiperiodic),     det M = 1 − r^N  (periodic),

and `r^N = (1 − βω/N)^N → e^{−βω}` as `N → ∞`.

**Example 2.6** (A fermionic mode needs antiperiodic time). The program first checks, with the module's explicit Grassmann algebra `grassmann_gaussian`, that the Berezin integral of the antiperiodic action equals `det M = 1 + r^N` for two and three time slices. It then follows both determinants as `N` grows, at `ω = 1`, `β = 2`:

```text
--- Example 2.6: A fermionic mode needs antiperiodic time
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

The antiperiodic determinant converges to `1 + e^{−2} = 1.13533528`, the partition function of the two-state system. The periodic one converges to `1 − e^{−2}`, which is not a partition function at all but the *twisted* trace `Tr (−1)^F e^{−βH}`, in which the occupied state counts with a minus sign. The error falls like `1/N`, not `1/N²`, because this simple discretization of a first-order time derivative is only first-order accurate. (Fermions on a lattice also bring the doubling of species that [§12.4.2](12-lattice-field-theory.md#1242-fermions-and-the-doubling-problem) confronts.)

#### Finite Temperature Is a Circle in Time

Periodicity in imaginary time quantizes the frequencies. A boson periodic with period `β` has Fourier modes `e^{iω_nτ}` with the **Matsubara frequencies** `ω_n = 2πn/β`; an antiperiodic fermion has `ω_n = (2n + 1)π/β`. On the lattice of `N` sites the bosonic frequencies are `2πk/(Na)`, and the kernel of a free field is diagonal in them, with eigenvalues `M² + 4 sin²(πk/N)` in lattice units (`M = ma`). With the measure `Π_n dφ_n/√(2π)` it is `det(−Δ + M²)^{−1/2}`, and the determinant has a closed form. Write `M² + 4 sin²(θ/2) = 2 cosh m̂ − 2 cos θ` with `cosh m̂ = 1 + M²/2`, and factor:

    2 cosh m̂ − 2 cos θ_k = e^{−m̂}(e^{m̂} − e^{iθ_k})(e^{m̂} − e^{−iθ_k}),   θ_k = 2πk/N.

The `N` numbers `e^{iθ_k}` are the `N`-th roots of unity, so `Π_k (x − e^{iθ_k}) = x^N − 1`. The product over `k` is therefore

    Π_k (M² + 4 sin²(πk/N)) = e^{−Nm̂}(e^{Nm̂} − 1)² = 4 sinh²(Nm̂/2) = 2 cosh(Nm̂) − 2,

and `Z = 1/(2 sinh(Nm̂/2))`. In the continuum the same product over `n ≠ 0` of `(1 + β²ω²/(2πn)²)` is Euler's product for `(sinh(βω/2)/(βω/2))²`.

**Example 2.7** (Matsubara modes and the determinant identity). For `N = 8` and `M = 0.5`, the program diagonalizes the kernel, compares its eigenvalues with the Matsubara formula, and checks the product identity. It then checks Euler's product in the continuum at `βω = 4` with the first `10⁶` factors:

```text
--- Example 2.7: Matsubara modes and the determinant identity
N = 8 ring, M = ma = 0.5: eigenvalues of -Delta + M^2 = M^2 + 4 sin^2(pi k/N):
  0.250000  0.835786  0.835786  2.250000  2.250000  3.664214  3.664214  4.250000
  product = 50.44825745   4 sinh^2(N mhat/2) = 50.44825745   2 cosh(N mhat) - 2 = 50.44825745
continuum, beta omega = 4: prod_(n=1..10^6) (1 + (2/(pi n))^2) = 1.81343 = sinh(2)/2 = 1.81343
```

The eigenvalues come in pairs, `±k`, except the constant and alternating modes; their product is `4 sinh²(4m̂)`. A partition function at temperature `T` is a field theory on a circle of circumference `1/T`, and the temperature enters only through which frequencies fit around it.

#### Exercises

**Exercise 2.6.** Use the slicing formula to show that the measure factor `(2πε)^{−1/2}` per slice is what makes the free particle's partition function in a box of length `L` equal to `L/√(2πβ)` (with `m = ħ = 1`), the classical result.

<details><summary>Answer</summary>

For `V = 0` the sliced integral is a chain of Gaussians. Each normalized slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is a probability density in `q′`, and composing `N` of them gives the heat kernel `(2πβ)^{−1/2}e^{−(q_N − q₀)²/2β}`. Closing the trace sets `q_N = q₀`, which leaves `(2πβ)^{−1/2}`, and the final `∫dq₀` over the box gives `L/√(2πβ)`. This equals `∫dq dp/(2π) e^{−βp²/2}`, the classical phase-space integral.

</details>

**Exercise 2.7.** Verify the two determinants `1 ± r^N` of the cyclic bidiagonal matrix by expanding along the first row, and check Example 2.6's `N = 3` value by hand.

<details><summary>Answer</summary>

Along the first row of `M` (corner entry `c`), the diagonal entry contributes the determinant of a unit lower bidiagonal matrix, 1; the corner entry `c` in position `(1, N)` contributes `(−1)^{1+N} c` times the determinant of an upper triangular matrix with `−r` on its diagonal, `(−r)^{N−1}`. Together `det M = 1 + (−1)^{N+1}(−1)^{N−1} c r^{N−1} = 1 + c r^{N−1}`, which is `1 + r^N` for `c = r` and `1 − r^N` for `c = −r`. At `N = 3`, `β = 2`: `r = 1/3`, so `1 + 1/27 = 1.03703704`, as printed.

</details>

### 2.2.2 Reading the Dictionary

#### Weights, Free Energies and Correlation Lengths

Both subjects sum over configurations with a positive weight, normalized by a partition function, and every entry of one has a partner in the other:

| Euclidean field theory | Statistical mechanics |
|---|---|
| weight `e^{−S_E/ħ}` | Boltzmann weight `e^{−H/k_BT}` (`ħ ↔ k_BT`) |
| `Z[J]`, `W = ln Z` | partition function in a field, `−F/k_BT` |
| source `J(x)` | external (magnetic) field `h(x)` |
| `⟨φ(x)φ(0)⟩` | spin-spin correlation function |
| mass gap `m` | inverse correlation length `1/ξ` |
| extent of imaginary time | `1/T` |
| ground-state energy `E₀` | free energy density as `β → ∞` |

Planck's constant sets the size of quantum fluctuations as temperature sets thermal ones, so the classical limit `ħ → 0` is the zero-temperature limit, where only the configuration of least action survives.

[Chapter 7](07-critical-phenomena.md) lives on the row "mass gap ↔ inverse correlation length": near a continuous transition the correlation length diverges, so a critical point is a massless field theory, and the renormalization group of [Chapter 6](06-renormalization-group.md) serves both.

**Example 2.8** (The dictionary in physical units). Restoring `ħ` and `c` turns these statements into lengths. A particle of mass `m` gives a correlation length `ξ = ħ/(mc)`, its reduced Compton wavelength, and a temperature `T` gives an imaginary-time circle of length `ħc/(k_BT)` (or `ħ/(k_BT)` as a time). The program uses the module's CODATA constants `HBARC_MEV_FM`, `EV`, `K_B` and `HBAR`:

```text
--- Example 2.8: The dictionary in physical units
hbar c = 197.326980 MeV fm
charged pion, m c^2 = 139.570 MeV: correlation length xi = hbar/(m c) = 1.4138 fm
k_B T = 150 MeV: T = 1.7407e+12 K, imaginary-time circle hbar c/(k_B T) = 1.3155 fm
T = 300 K: hbar/(k_B T) = 25.461 fs
```

The pion's correlation length, `1.41 fm`, is the range of the nuclear force, a Yukawa potential `e^{−r/ξ}/r` (the quantum field theory book, §6.4.1, derives it from one-particle exchange). At `k_BT = 150 MeV`, `1.74 × 10¹² K`, the imaginary-time circle is `1.32 fm`, shorter than that range. At room temperature the circle is `25 fs` long, enormous compared with electronic times of order `ħ/(1 eV) ≈ 0.66 fs`: electrons in a solid at room temperature are very nearly in their ground state.

#### Diffusion and the Markov Property

The free Euclidean slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is the transition density of a random walk with step variance `ε`. The free imaginary-time Schrödinger equation, `∂_τψ = ½∂²ψ`, is the diffusion equation. The python-fluids course states it as "diffusion is imaginary-time Schrödinger", and Kac (1949) made it a theorem: with a potential, the solution is an average over Brownian paths weighted by `e^{−∫V dτ}`. Wick rotation trades waves for diffusion.

A mass term pulls the walk back towards zero. Because the action couples only neighbouring sites, the distribution of `φ_{n+1}` given all the earlier values depends only on `φ_n`: the field is a **Markov chain** in imaginary time. For a Gaussian field the chain is the simplest one there is, an autoregressive process,

    φ_{n+1} = ρ φ_n + η_n,     ρ = e^{−m̂},     η_n Gaussian with variance σ²(1 − ρ²),

whose covariance is `⟨φ_jφ_{j+n}⟩ = σ²ρ^{|n|}`. Matching to the lattice propagator of [§2.3.1](#231-the-lattice-action-and-its-propagator), `a e^{−m̂|n|}/(2 sinh m̂)`, fixes `σ² = a/(2 sinh m̂)`. In the continuum limit this is the Ornstein–Uhlenbeck process: the Euclidean free field in one dimension has the statistics of the velocity of a pollen grain in water.

**Example 2.9** (Sampling the lattice field as a Markov chain). The program generates 100 seeded chains of 20 000 steps (`m = 1`, `a = 0.5`), each started from the stationary distribution, and averages `φ_jφ_{j+n}` along each chain; the error bar is the spread of the chain averages over `√100`:

```text
--- Example 2.9: Sampling the lattice field as a Markov chain
AR(1): phi_(n+1) = e^(-mhat) phi_n + noise, e^(-mhat) = 0.609612, var = a/(2 sinh mhat) = 0.485071
100 independent chains of 20000 steps (seeded), averaged over position:
   n   x = n a   <phi_j phi_(j+n)> sampled     exact a e^(-mhat n)/(2 sinh mhat)
   0     0.0     0.4850 +- 0.0007            0.4851
   1     0.5     0.2959 +- 0.0006            0.2957
   2     1.0     0.1806 +- 0.0006            0.1803
   4     2.0     0.0667 +- 0.0006            0.0670
   8     4.0     0.0091 +- 0.0006            0.0093
```

Every sampled correlator agrees with the closed form within its error bar. A Euclidean field theory is a probability distribution over functions, and here the Markov property gives exact samples site by site. In more dimensions, or with interactions, [§12.3.1](12-lattice-field-theory.md#1231-metropolis-for-link-variables) instead builds a Markov chain in *computer* time whose stationary distribution is `e^{−S_E}`: the Monte Carlo method of the computational-physics book, §10.2.1, applied to fields.

#### Exercises

**Exercise 2.8.** Show that the autoregressive process with `ρ = e^{−m̂}` and stationary variance `σ²` has `⟨φ_0φ_n⟩ = σ²ρ^n`, and that the innovation variance must be `σ²(1 − ρ²)` for the variance to stay constant.

<details><summary>Answer</summary>

`⟨φ_{n+1}²⟩ = ρ²⟨φ_n²⟩ + ⟨η_n²⟩` because `η_n` is independent of `φ_n`. Stationarity `⟨φ_{n+1}²⟩ = ⟨φ_n²⟩ = σ²` requires `⟨η²⟩ = σ²(1 − ρ²)`. Multiplying `φ_{n+1} = ρφ_n + η_n` by `φ_0` and averaging gives `⟨φ_0φ_{n+1}⟩ = ρ⟨φ_0φ_n⟩`, so `⟨φ_0φ_n⟩ = σ²ρ^n`.

</details>

**Exercise 2.9.** The QCD crossover is often quoted near `k_BT ≈ 155 MeV`. Using Example 2.8, estimate the length of the imaginary-time circle and compare it with the pion's correlation length.

<details><summary>Answer</summary>

`ħc/(k_BT) = 197.327/155 = 1.273 fm`, against `ξ_π = 1.414 fm`. The circle is about 10% shorter than the pion's correlation length.

</details>

**Exercise 2.10.** In Example 2.9 the error bar is the same, about `0.0006`, for `n = 0` and `n = 8`, although the correlator itself falls by a factor of 50. Explain why, and what this means for measuring masses from long-distance correlators.

<details><summary>Answer</summary>

Once `G(n) ≪ G(0)`, the fluctuation of `φ_jφ_{j+n}` is about `G(0)`, independent of `n`. The *absolute* error stays fixed while the signal decays like `e^{−m̂n}`, so the *relative* error grows exponentially with distance. Masses must therefore be read at moderate distances, where excited states have died but noise has not yet won.

</details>

## 2.3 The Free Field on a Lattice

A lattice replaces spacetime by a crystal of points with spacing `a`, and the path integral by an ordinary integral over finitely many variables. In one Euclidean dimension the free lattice field is quantum mechanics in imaginary time, with `φ` as the coordinate, and everything can be computed in closed form: how the propagator follows from the action, how a mass is read off a correlator, and why the mass in the action is not the mass that comes out.

### 2.3.1 The Lattice Action and Its Propagator

#### The Lattice Action and the Brillouin Zone

Put the field on the sites `τ_n = na` of a periodic lattice of `N` sites, `φ_{n+N} = φ_n`, and replace the derivative by a forward difference:

    S = Σ_n a [½((φ_{n+1} − φ_n)/a)² + ½m²φ_n²] = ½ φᵀAφ,   A = (1/a)(−Δ_lat + m²a²),

with `(Δ_latφ)_n = φ_{n+1} − 2φ_n + φ_{n−1}`. Expanding the square, `Σ_n(φ_{n+1} − φ_n)² = Σ_n(2φ_n² − 2φ_nφ_{n+1})`, so `A` has `(2 + m²a²)/a` on the diagonal and `−1/a` for each neighbour pair, including the corner entries that close the ring. The module's `free_field_kernel(shape, mass, spacing)` builds it in any dimension as `a^{d−2}(−Δ_lat + m²a²)`. By the Gaussian integral of [§1.2.1](01-path-integrals.md#121-one-variable-then-many) its inverse is the propagator, `⟨φ_iφ_j⟩ = (A⁻¹)_ij`.

A translation-invariant matrix is diagonalized by plane waves. Try `φ_n = e^{ipna}`. Then `(−Δ_latφ)_n = (2 − e^{ipa} − e^{−ipa})φ_n = 4 sin²(pa/2)φ_n`, so the eigenvalues of `A` are

    a(m² + p̂²),   p̂ = (2/a) sin(pa/2),   p = 2πk/(Na),  k = 0, …, N − 1.

`p` and `p + 2π/a` give the same wave on the sites, so momenta live in the **Brillouin zone** `−π/a < p ≤ π/a`: the cutoff is built in. And `p̂² = p² − p⁴a²/12 + …` agrees with `p²` only for `pa ≪ 1`; short waves are softer on the lattice.

The propagator is the inverse Fourier transform of `1/(a(m² + p̂²))`. On an infinite lattice the sum over `k` becomes an integral over the zone, and with `k = pa`,

    G(n) = a ∫_{−π}^{π} dk/2π e^{ikn} / (m²a² + 2 − 2 cos k).

This integral can be done by residues. Put `z = e^{ik}`, so that `dk = dz/(iz)`, `2 cos k = z + 1/z`, and the zone becomes the unit circle. The denominator is `M² + 2 − z − 1/z = −(z² − (2 + M²)z + 1)/z` with `M = ma`, whose roots are `z = e^{±m̂}` with

    cosh m̂ = 1 + M²/2 = 1 + m²a²/2.

For `n ≥ 0` only the root `e^{−m̂}` lies inside the unit circle, and its residue gives

    G(n) = a e^{−m̂|n|} / (2 sinh m̂).

The correlator decays at the rate `m̂` per site, the **dimensionless lattice mass**, which `lattice_mass(mass, spacing)` returns as `2 arcsinh(ma/2)` (Exercise 2.11).

**Example 2.10** (Lattice momenta and the Brillouin-zone integral). For `N = 8`, `m = 1`, `a = 0.5`, the program compares the eigenvalues of the kernel with `a(m² + p̂²)` (each `k` from 1 to 3 appears twice, as `±p`), then evaluates the zone integral by quadrature and compares it with the residue formula:

```text
--- Example 2.10: Lattice momenta and the Brillouin-zone integral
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

The eigenvalues match; at the zone edge `p̂² = 16` while `p² = 39.5`. The quadrature agrees with the residue formula to ten digits. The last column is Example 2.7's list of Matsubara eigenvalues, rescaled: a momentum in a Euclidean time direction *is* a Matsubara frequency.

#### The Propagator Against the Continuum

The continuum 1D correlator is `e^{−m|x|}/(2m)`, the imaginary-time correlator of an oscillator of frequency `m`, which the quantum field theory book, §4.3.3, obtained by rotating `e^{−iω|t|}/(2ω)`.

**Example 2.11** (The 64-site propagator against the continuum). The program inverts the `64 × 64` kernel for `m = 1`, `a = 0.5` (so `β = Na = 32`) and compares one row with the closed form and the continuum:

```text
--- Example 2.11: The 64-site propagator against the continuum
m = 1, a = 0.5, N = 64: cosh(mhat) = 1 + m^2 a^2/2 = 1.125000, mhat = 0.49493292
    x = n a   A^-1          closed form    continuum e^(-m x)/(2m)
      0.0    0.48507125   0.48507125     0.50000000
      0.5    0.29570516   0.29570516     0.30326533
      1.0    0.18026535   0.18026535     0.18393972
      2.0    0.06699139   0.06699139     0.06766764
      4.0    0.00925193   0.00925193     0.00915782
```

The inverse and the closed form agree to `10⁻¹²` at all 64 separations. The decay rate per unit length is `m̂/a = 0.98986585`, slightly *less* than `m = 1`, so the lattice value lies below the continuum at `x = 0` (`0.48507` against `0.5`) and above it by `x = 4`. At zero separation `G(0) = a/(2 sinh m̂) = 1/√(m²(4 + m²a²))`, which tends to `1/(2m)`.

#### Exercises

**Exercise 2.11.** Show that `2 arcsinh(ma/2)` and `arccosh(1 + m²a²/2)` are the same number, and evaluate both for `m = 1`, `a = 0.5`.

<details><summary>Answer</summary>

Let `u = arcsinh(ma/2)`. Then `cosh 2u = 1 + 2 sinh²u = 1 + m²a²/2`, so `2u = arccosh(1 + m²a²/2)`. For `ma = 0.5`: `2 arcsinh(0.25) = 2 × 0.24746646 = 0.49493292 = arccosh(1.125)`.

</details>

**Exercise 2.12.** Expand `p̂² = (4/a²) sin²(pa/2)` to order `a²` and use it to show that the lattice propagator in momentum space is `1/(p² + m²) + (a²p⁴/12)/(p² + m²)² + O(a⁴)`. Which momenta are most affected?

<details><summary>Answer</summary>

`sin²(u) = u² − u⁴/3 + …`, so `p̂² = p² − a²p⁴/12 + …`. Then `1/(p̂² + m²) = 1/(p² + m² − a²p⁴/12) ≈ 1/(p² + m²) + (a²p⁴/12)/(p² + m²)²`. The relative correction grows like `a²p²/12`: momenta near the cutoff are the most distorted.

</details>

### 2.3.2 Correlation Length and the Continuum Limit

#### Reading the Mass off a Correlator

On an infinite lattice neighbouring correlator values have the ratio `e^{−m̂}`. This suggests the **effective mass**

    m_eff(n) = ln(G(n)/G(n+1)) / a,

the module's `effective_mass(correlator, spacing)`. For a single exponential it is constant; for a sum, as in Example 2.4, it decreases towards the lowest. A *plateau* signals that only the lightest state is left. On a ring the correlator also reaches the origin the long way round, and summing these **images** over all windings gives the cosh form that `lattice_propagator_1d(n, mass, spacing, sites=N)` returns:

    G_N(n) = Σ_j a e^{−m̂|n + jN|}/(2 sinh m̂) = a cosh(m̂(N/2 − n)) / (2 sinh m̂ sinh(Nm̂/2)),   0 ≤ n ≤ N.

**Example 2.12** (Reading the mass off the correlator). The program applies `effective_mass` to the 64-site correlator of Example 2.11, at short distance and near the middle of the ring, and compares the latter with the prediction from the cosh form:

```text
--- Example 2.12: Reading the mass off the correlator
effective mass ln(G(n)/G(n+1))/a, N = 64, m = 1, a = 0.5:
  n = 0..4:   0.98986585  0.98986585  0.98986585  0.98986585  0.98986585
  n = 28..31: 0.92755274  0.83123496  0.61660272  0.23556607
  cosh-form prediction ln[cosh(mhat(N/2-n))/cosh(mhat(N/2-n-1))]/a:
              0.92755274  0.83123496  0.61660272  0.23556607
  correlation length xi = a/mhat = 1.010238 (continuum 1/m = 1)
```

At `n = 0` to `4` the effective mass is `0.98986585` at every `n`: a free field has a single state in the `φ` channel, so there is only the plateau. Near `n = N/2` it falls, to `2 ln 1.125 = 0.2356` at `n = 31`: the images, the other route around the ring, catching up, an artefact of finite `β`. The **correlation length** is `ξ = a/m̂ = 1.010238`, against the continuum `1/m = 1`.

#### The Continuum Limit and ξ = 1/m

The continuum limit is `a → 0` at fixed *physical* distance `x = na`. Expanding the closed form with `m̂ = ma(1 − m²a²/24 + …)` and `sinh m̂ = ma(1 + m²a²/8 + …)` gives

    G(x) = (e^{−m|x|}/2m) [1 + a²(m³|x|/24 − m²/8) + O(a⁴)].

The smaller prefactor lowers the correlator by `m²a²/8`; the slower decay raises it by `m³a²|x|/24`. They cancel at `|x| = 3/m`, the crossing seen in Example 2.11.

**Example 2.13** (The continuum limit at fixed distance). The program evaluates the infinite-lattice propagator at `x = 1` and `x = 3` for spacings from `0.5` to `0.0625`, and prints the relative deviation divided by `a²`:

```text
--- Example 2.13: The continuum limit at fixed distance
G(x) on the infinite lattice at x = 1 and x = 3 (m = 1), against e^(-m x)/(2m):
     a       G(1)          (G/Gc - 1)/a^2    G(3)          (G/Gc - 1)/a^2
  0.5000   0.18026535    -0.079904         0.02489578    +0.000361
  0.2500   0.18299193    -0.082444         0.02489368    +0.000096
  0.1250   0.18370086    -0.083109         0.02489354    +0.000024
  0.0625   0.18387988    -0.083277         0.02489353    +0.000006
  continuum e^(-1)/2 = 0.18393972; leading coefficient m x/24 - 1/8 = -1/12 at x = 1, 0 at x = 3
```

At `x = 1` the scaled deviation approaches the predicted `−1/12`; at `x = 3` it vanishes like `a²`. In any dimension `G(x) ∝ e^{−|x|/ξ}` at large `|x|`, and as `a → 0`, `ξ = 1/m`: **the correlation length is the inverse of the mass gap**. A continuum limit is the same thing as `ξ/a ≫ 1`, correlations extending over many sites.

#### Exercises

**Exercise 2.13.** Show that on the periodic lattice `⟨φ²⟩ = a coth(Nm̂/2)/(2 sinh m̂)`, the lattice version of the thermal oscillator's `⟨x²⟩ = coth(βω/2)/(2ω)`. Evaluate it for `m = 1`, `a = 0.5`, `N = 16`, and compare with the continuum.

<details><summary>Answer</summary>

Set `n = 0` in the cosh form: `cosh(m̂N/2)/sinh(Nm̂/2) = coth(Nm̂/2)`. With `m̂ → ma`, `Nm̂/2 → βm/2` and `a/(2 sinh m̂) → 1/(2m)`, which gives the thermal formula. The program gives `0.48542431` for `N = 16` (`β = 8`), against the continuum `coth(4)/2 = 0.50033558`. The thermal enhancement `coth 4 − 1 ≈ 7 × 10⁻⁴` is small; the 3% deficit is the `m²a²/8` correction.

</details>

**Exercise 2.14.** Derive the effective mass at the last step before the middle of the ring, `n = N/2 − 1`, from the cosh form, and check it against the `n = 31` entry of Example 2.12.

<details><summary>Answer</summary>

`G(N/2 − 1)/G(N/2) = cosh(m̂)/cosh(0) = cosh m̂ = 1 + m²a²/2`. So `m_eff(N/2 − 1) = ln(1 + m²a²/2)/a = 2 ln(1.125) = 0.23556607` for `a = 0.5`, as printed, independent of `N`.

</details>

### 2.3.3 Where It Fails: The Lattice Mass Is Not the Bare Mass

The **bare mass** `m` is what we type into the program; the correlator measures `m̂/a`. For a free field the difference is small and finite; with interactions it becomes infinite as `a → 0`.

#### The O(a²) Shift

Expand `m̂ = 2 arcsinh(ma/2)` with `arcsinh z = z − z³/6 + 3z⁵/40 − …`:

    m̂/a = (2/a) arcsinh(ma/2) = m − m³a²/24 + 3m⁵a⁴/640 − …

The measured mass is smaller than the bare mass. Nothing is wrong with the lattice; it answers a different question, the decay rate of *this* action at *this* spacing.

**Example 2.14** (The lattice mass is not the bare mass). The program computes the shift `m̂/a − m` at three spacings and compares it with the two-term series:

```text
--- Example 2.14: The lattice mass is not the bare mass
m = 1:     mhat/a - m      -m^3 a^2/24 + 3 m^5 a^4/640   difference
  a = 0.500: -0.01013415     -0.01012370                  -1.05e-05
  a = 0.250: -0.00258602     -0.00258586                  -1.69e-07
  a = 0.125: -0.00064990     -0.00064990                  -2.65e-09
```

The shift is `−1.0%` at `a = 0.5` and falls by 4 per halving of `a`. The remainder after two terms is the next term, `−5m⁷a⁶/7168` (to within 5%), falling by 64 per halving. One can remove the `a²` term by adding next-nearest-neighbour couplings to the action, an "improved" action; [§2.4.3](#243-reflection-positivity) shows what that costs.

#### Tuning the Bare Mass

To hold the physical mass fixed at every spacing, the bare mass must depend on `a`. Inverting `m_phys = (2/a) arcsinh(m a/2)` gives

    m(a) = (2/a) sinh(m_phys a/2) = m_phys + m_phys³a²/24 + …

This is renormalization in miniature: the dial setting `m` has no fixed meaning; the meter reading `m̂/a` is fixed, and the dial is recalibrated whenever the instrument (the spacing) changes.

**Example 2.15** (Tuning the bare mass to hold the physics fixed). The program computes `m(a)` for four spacings, including a coarse `a = 2`, and checks that the measured mass is 1 in each case:

```text
--- Example 2.15: Tuning the bare mass to hold the physics fixed
m_phys = 1: bare m(a) = (2/a) sinh(m_phys a/2)
      a      m(a)         measured mhat/a   m(a) - 1     a^2/24
   2.000   1.17520119   1.00000000        1.752e-01    1.667e-01
   0.500   1.01044927   1.00000000        1.045e-02    1.042e-02
   0.250   1.00260620   1.00000000        2.606e-03    2.604e-03
   0.125   1.00065117   1.00000000        6.512e-04    6.510e-04
```

The tuned action gives `m̂/a = 1` at every spacing. The shift follows `a²/24` at small `a` and reaches 18% at `a = 2`, a lattice coarser than the correlation length. It is finite and vanishes as `a → 0`.

#### Why the Tuning Diverges Once Fields Interact

Now add an interaction `λφ⁴/4!`. At first order in `λ` the mass is shifted by a closed loop of one propagator, the **tadpole**: `δm² = (λ/2) G(0)`, with `G(0) = ⟨φ(x)²⟩`. [Chapter 3](03-generating-functional.md) finds this diagram in zero dimensions, and [Chapter 5](05-phi4-renormalization.md) cancels it with a mass counterterm. In lattice units `G(0)` is the zone integral `∫d^dk/(2π)^d 1/(M² + k̂²)`, and in physical units it carries a factor `a^{2−d}`. A compact way to evaluate it in any dimension is Schwinger's proper time again: `1/(M² + k̂²) = ∫ds e^{−s(M² + k̂²)}`, and the zone integral of `e^{−4s sin²(k/2)}` in each direction is `e^{−2s}I₀(2s)`, so

    G(0) = ∫_0^∞ ds e^{−sM²} [e^{−2s} I₀(2s)]^d   (lattice units).

**Example 2.16** (Why the tuning diverges once fields interact). The program evaluates this integral at fixed physical `m = 1` for decreasing `a`, in one, two and four dimensions, and checks the two- and four-dimensional values against the module's momentum sum `lattice_propagator_fourier`:

```text
--- Example 2.16: Why the tuning diverges once fields interact
G(0) = <phi(x)^2> at fixed physical m = 1, in physical units, d = 1, 2, 4:
     a       d = 1          d = 2         (1/4pi) ln(32/(m a)^2)   d = 4 times a^2
   0.500   0.48507125     0.37685527    0.38611230               0.14538800
   0.100   0.49937617     0.64155998    0.64226230               0.15433895
   0.020   0.49997500     0.89837136    0.89841230               0.15490143
   0.004   0.49999900     1.15456015    1.15456230               0.15493179
  check, d = 4 at M = ma = 0.5: proper time 0.14538800   24^4 momentum sum 0.14538801
```

In one dimension `G(0)` converges to `1/(2m) = 0.5`. In two dimensions it grows like `(1/4π) ln(32/(ma)²)`, without bound as `a → 0`. In four dimensions `a²G(0)` approaches the constant `0.1549`, so `G(0) ≈ 0.1549/a²` diverges quadratically. So the tadpole shift `(λ/2)G(0)` is finite in `d = 1`, logarithmic in `d = 2` and quadratic in `d = 4`. To hold the physical mass fixed as `a → 0`, the bare mass must be tuned by an amount that *diverges*: `m²(a) ≈ m_phys² − (λ/2)(0.1549/a²)` in four dimensions. That divergent tuning is renormalization, and [Chapter 4](04-loops-regularization.md) and [Chapter 5](05-phi4-renormalization.md) develop it with dimensional regularization instead of a lattice. The free field's finite `O(a²)` shift is its harmless ancestor.

#### Exercises

**Exercise 2.15.** What bare mass makes the measured mass `m̂/a` equal to 1 at `a = 1`?

<details><summary>Answer</summary>

`m = (2/a) sinh(a/2) = 2 sinh(1/2) = 1.0421906`. Check: `2 arcsinh(1.0421906/2) = 2 arcsinh(0.5210953) = 1.0000000`.

</details>

**Exercise 2.16.** In two dimensions, show that `G(0) = ∫d²k/(2π)² 1/(k̂² + m²)` grows like `(1/4π) ln(1/m²)` as `m → 0` (lattice units, `a = 1`), and test this on a `1024²` lattice with `lattice_propagator_fourier` by comparing `m = 0.1` with `m = 0.05`. What does the result imply for a massless scalar in two dimensions?

<details><summary>Answer</summary>

Near `k = 0` the integrand is `1/(k² + m²)`, whose integral up to `|k| = Λ` is `(1/4π) ln(1 + Λ²/m²)`; the rest of the zone adds a constant. Halving `m` therefore adds `(1/4π) ln 4 = 0.11032`. On the `1024²` lattice the program finds `G(0) = 0.64156` and `0.75237`, a difference of `0.11081`; the small excess is the `O(m² ln m)` correction. `⟨φ²⟩` diverges in the infrared as `m → 0`: a massless scalar has no sharp vacuum value in two dimensions, so there are no Goldstone bosons there (Coleman 1973).

</details>

**Exercise 2.17.** Using Example 2.16, estimate the bare `m²` needed at `a = 0.1` in four dimensions to get `m_phys = 1` with `λ = 1`, at first order in `λ`. Is the bare `m²` positive?

<details><summary>Answer</summary>

`a²G(0) = 0.15434` at `a = 0.1`, so `G(0) = 15.43` and `(λ/2)G(0) = 7.72`. The bare `m² ≈ 1 − 7.72 = −6.72`: negative. Near the continuum the bare mass-squared is large and negative, tuned against the cutoff.

</details>

## 2.4 Transfer Matrices and Reflection Positivity

The Euclidean path integral contains an action, not a Hamiltonian, yet its correlators decay at rates that look like energy gaps. The **transfer matrix**, the operator that advances the system by one lattice step in imaginary time, makes the connection: its logarithm is the Hamiltonian. This sub chapter builds it for the free field and the Ising chain, then asks when a Euclidean theory has a Hamiltonian at all.

### 2.4.1 The Transfer Matrix of the Free Field

#### The Transfer Matrix and Mehler's Formula

The lattice action couples only neighbours, so `e^{−S}` factorizes. In **lattice-field units**, `φ_lat = φ/√a`, the action is `S = Σ_n[½(φ_{n+1} − φ_n)² + ½M²φ_n²]` with `M = ma`. Splitting each mass term evenly between the two bonds at that site gives

    e^{−S} = Π_n T(φ_n, φ_{n+1}),     T(φ, φ′) = exp(−¼M²φ² − ½(φ − φ′)² − ¼M²φ′²).

Read `T(φ, φ′)` as a matrix element between "position" states; the integral over each site's field is a matrix product, and periodicity closes it into a trace:

    Z = ∫ Π_n dφ_n Π_n T(φ_n, φ_{n+1}) = Tr T^N.

This is the construction the computational-physics book, Exercise 10.5, used for the Ising model: rows of spins there, time slices of a field here. `T` is symmetric, so `Z = Σ_k λ_k^N` over its real eigenvalues. The module's `gaussian_transfer_matrix(mass, spacing)` samples it on 201 field values in `[−10, 10]`, with the grid spacing as integration weight. Mehler's formula gives the imaginary-time kernel of a harmonic oscillator with mass `μ` and frequency `ω`:

    ⟨φ|e^{−τH}|φ′⟩ = √(μω/(2π sinh ωτ)) exp(−μω[(φ² + φ′²) cosh ωτ − 2φφ′]/(2 sinh ωτ)).

This has the form of `T`. Match the coefficients at `τ = a`. The cross term `φφ′` gives `μω/sinh(ωa) = 1`. The `φ²` term gives `μω cosh(ωa)/(2 sinh ωa) = ½ + M²/4`, so `cosh(ωa) = 1 + M²/2`, which is the defining equation of the lattice mass: `ωa = m̂`. The prefactor is then `√(1/2π)`. Therefore

    T = √(2π) e^{−aH},   H = oscillator of frequency ω = m̂/a,   λ_k = √(2π) e^{−m̂(k + ½)}.

The transfer matrix *is* the one-step imaginary-time evolution operator of an oscillator with the lattice frequency `m̂/a`, not the bare `m`; the advanced quantum mechanics book, §8.3.2, made the same match.

**Example 2.17** (The transfer-matrix spectrum). The program diagonalizes the grid matrix for `m = 1`, `a = 0.5` and compares the four largest eigenvalues with Mehler's prediction:

```text
--- Example 2.17: The transfer-matrix spectrum
201 field values in [-10, 10], m = 1, a = 0.5:
  lambda_k/sqrt(2 pi), k = 0..3: 0.78077641  0.47597051  0.29015724  0.17688327
  e^(-mhat (k + 1/2)):           0.78077641  0.47597051  0.29015724  0.17688327
  ln(lambda0/lambda1) = 0.49493292 = mhat;  omega = mhat/a = 0.98986585
  the leading 30 eigenvalues of T are all positive
```

The eigenvalues match to ten digits, and `ω = m̂/a = 0.98986585` is the decay rate of Example 2.11 and the effective mass of Example 2.12. The advanced quantum mechanics book, Example 8.16, reports the same `0.98986585` at `Δτ = 0.5`: the imaginary-time oscillator and the 1D lattice field are one object.

#### Correlators as Sums over States

Inserting `φ` at two sites `n` apart into the trace,

    G(n) = Tr(T^{N−n} φ T^n φ) / Tr T^N  →  Σ_k |⟨0|φ|k⟩|² (λ_k/λ₀)^n   as N → ∞,

where `|0⟩` is the eigenvector of the largest eigenvalue and `φ` acts as multiplication by the field value. This is Example 2.4's spectral formula on the lattice. The decay rate is the gap `m̂ = ln(λ₀/λ₁)`: a correlation length is an energy gap measured in imaginary time. For the oscillator `φ` connects the ground state only to the first excited state, with `|⟨0|φ|1⟩|² = 1/(2μω) = 1/(2 sinh m̂)`.

**Example 2.18** (One state in the phi channel). The program computes the matrix elements `⟨0|φ|k⟩` from the grid eigenvectors of `T`:

```text
--- Example 2.18: One state in the phi channel
|<0|phi|k>|^2 from the eigenvectors of T (lattice-field units):
  k=1: 9.701e-01  k=2: 4.226e-31  k=3: 1.216e-31  k=4: 2.417e-31  k=5: 1.138e-32
  k = 1: 0.97014250   1/(2 sinh mhat) = 0.97014250
  physical units: a |<0|phi|1>|^2 = 0.48507125 = G(0) of Example 2.11
```

Only `k = 1` is reached, with weight `1/(2 sinh m̂)`, which in physical units is `G(0)` of Example 2.11. That is why Example 2.12's effective mass was flat; in an interacting theory `φ` also reaches `k = 3, 5, …` (Example 2.4).

#### Exercises

**Exercise 2.18.** Carry out the matching of Mehler's kernel to `T` and show that the prefactor `√(μω/(2π sinh ωa))` is exactly `1/√(2π)`. What is the "mass" `μ` of the oscillator, in lattice units?

<details><summary>Answer</summary>

From the cross term, `μω = sinh(ωa)`, so `μω/(2π sinh ωa) = 1/(2π)` and the prefactor is `1/√(2π)`. With `ωa = m̂` and time measured in lattice steps (`a = 1`), `μ = sinh(m̂)/m̂`, which is `1.04133` for `m̂ = 0.49493` and tends to 1 as `m̂ → 0`.

</details>

**Exercise 2.19.** Show that on a ring of `N` sites, the finite-`N` formula `G(n) = Tr(T^{N−n}φT^nφ)/Tr T^N` contains terms `(λ_k/λ₀)^{N−n}` as well as `(λ_k/λ₀)^n`. Which feature of [§2.3.2](#232-correlation-length-and-the-continuum-limit) do they produce?

<details><summary>Answer</summary>

`Tr(T^{N−n}φT^nφ) = Σ_{j,k} λ_j^{N−n} λ_k^n |⟨j|φ|k⟩|²`. The `(j, k) = (0, 1)` term decays with `n`; the `(1, 0)` term, `λ₁^{N−n}λ₀^n`, decays with `N − n`. These are the images of [§2.3.2](#232-correlation-length-and-the-continuum-limit), which produce the cosh form and the drop of the effective mass near `N/2`.

</details>

### 2.4.2 Partition Functions and the Ising Chain

#### One Partition Function, Three Ways

With the measure `Π_n dφ_n/√(2π)` the lattice path integral can be evaluated three ways: as `det(−Δ + M²)^{−1/2} = 1/(2 sinh(Nm̂/2))` ([§2.2.1](#221-partition-functions-as-periodic-paths)), as `Σ_k e^{−Nm̂(k + ½)}` from the trace, and as the thermal `1/(2 sinh(βω/2))` of an oscillator with `ω = m̂/a` at `β = Na`.

**Example 2.19** (One partition function, three ways). For `N = 16`, `m = 1`, `a = 0.5`, the program computes `ln Z` from `lattice_log_partition_1d` (a determinant), from the trace of `T^N` with the grid eigenvalues, and from the thermal formula:

```text
--- Example 2.19: One partition function, three ways
N = 16 sites, m = 1, a = 0.5, beta = N a = 8, omega = mhat/a = 0.98986585:
  ln Z: determinant -3.95909953   Tr T^N -3.95909953
        thermal oscillator -ln(2 sinh(beta omega/2)) -3.95909953
  continuum oscillator (omega = m = 1): -3.99966448
```

The three agree *exactly*, not just as `a → 0`: the lattice field is an exact thermal oscillator of frequency `0.98987`, which is why its `ln Z` differs from the continuum `−3.99966`. A discretization is less an approximation than an exact theory with slightly different parameters, which the continuum limit tunes back.

#### Long Imaginary Time Projects onto the Ground State

As imaginary time grows, the largest term dominates, `Z = e^{−βE₀}(1 + e^{−β(E₁ − E₀)} + …)`, and the free energy approaches the ground-state energy:

    F = −ln Z/β = E₀ − (1/β) ln(1 + e^{−βΔ} + …)  →  E₀,   Δ = E₁ − E₀.

For the oscillator exactly, `F = ω/2 + ln(1 − e^{−βω})/β`. An infinitely long imaginary time selects the vacuum; the quantum field theory book, §4.3.3, obtained the same projection from the `iε`.

**Example 2.20** (Long imaginary time projects onto the ground state). The program evaluates the free energy from the determinant for ring lengths `N = 2` to `64` at `m = 1`, `a = 0.5`:

```text
--- Example 2.20: Long imaginary time projects onto the ground state
free energy F = -ln Z/beta, m = 1, a = 0.5, omega/2 = 0.49493292:
     N    beta    F (determinant)   omega/2 + ln(1 - e^(-beta omega))/beta   F - omega/2
     2     1.0    0.03031231        0.03031231                              -4.646e-01
     4     2.0    0.42062126        0.42062126                              -7.431e-02
     8     4.0    0.49011853        0.49011853                              -4.814e-03
    16     8.0    0.49488744        0.49488744                              -4.548e-05
    32    16.0    0.49493291        0.49493291                              -8.272e-09
    64    32.0    0.49493292        0.49493292                              -4.441e-16
```

By `β = 8` the free energy is within `5 × 10⁻⁵` of `ω/2`, and by `β = 32` at rounding level: the approach is `F − ω/2 ≈ −e^{−βω}/β`, at the rate of the gap. The vacuum energy obtained this way is what the effective potential of [Chapter 8](08-effective-potential.md) generalizes to a field held at a fixed value.

#### The Ising Chain

The field need not be continuous. Replace `φ_n` by an Ising spin `s_n = ±1` with energy `−J Σ s_n s_{n+1}` at temperature `T`, and write `K = J/(k_BT)`. The Boltzmann weight factorizes into `Π_n T(s_n, s_{n+1})` with the 2 × 2 transfer matrix

    T = [[e^K, e^{−K}], [e^{−K}, e^K]],   eigenvalues 2 cosh K and 2 sinh K,

with eigenvectors `(1, ±1)/√2`. A ring has `Z = (2 cosh K)^N + (2 sinh K)^N` (`ising_ring_partition`), and since the spin maps one eigenvector to the other, the infinite chain has `⟨s₀s_r⟩ = (λ₁/λ₀)^r = tanh^r K`, and the correlation length is

    ξ = 1/ln(λ₀/λ₁) = 1/ln coth K.

**Example 2.21** (The Ising chain: the same construction with a spin). At `K = 1` the program diagonalizes `T`, compares `Z` for a ring of 10 spins with the sum over all `2¹⁰` configurations (`ising_ring_partition_brute`), checks the ring correlator `⟨s₀s₃⟩` against the formula with images, and evaluates `ξ` with `ising_chain_correlation_length`:

```text
--- Example 2.21: The Ising chain: the same construction with a spin
K = 1: T = [[e^K, e^-K], [e^-K, e^K]], eigenvalues 3.0861613, 2.3504024
  2 cosh K = 3.0861613, 2 sinh K = 2.3504024
  N = 10 ring: Z by 2^10 configurations = 83521.990563   lambda0^N + lambda1^N = 83521.990563
  <s_0 s_3>: enumeration 0.55399045   (t^3 + t^7)/(1 + t^10) = 0.55399045, t = tanh K
  xi = 1/ln(lambda0/lambda1) = 3.6718609 sites = 1/ln coth K = 3.6718609
```

The trace reproduces the brute-force sum, and the ring correlator shows the same images as the free field's cosh form. The correlation length, `3.67` sites at `K = 1`, is finite at every `K` because `2 sinh K < 2 cosh K`: the gap never closes, and the one-dimensional Ising model has **no phase transition**. In two dimensions the row-to-row transfer matrix that Onsager (1944) diagonalized has a gap that closes at a finite `K_c`; [§7.3.1](07-critical-phenomena.md#731-exact-decimation-of-the-ising-chain) decimates this chain, and Chapters [7](07-critical-phenomena.md) and [12](12-lattice-field-theory.md) follow the two-dimensional story from the computational-physics book, §10.3.2.

#### Exercises

**Exercise 2.20.** For the 1D Ising chain with `T = [[e^K, e^{−K}], [e^{−K}, e^K]]`, show that `ξ = 1/ln coth K`, and evaluate it at `K = 0.5`.

<details><summary>Answer</summary>

The eigenvalues are `2 cosh K` (eigenvector `(1, 1)`) and `2 sinh K` (eigenvector `(1, −1)`), so `ξ = 1/ln(λ₀/λ₁) = 1/ln(coth K) = 1.2954428` sites at `K = 0.5`. `ising_chain_correlation_length(0.5)` gives the same value.

</details>

**Exercise 2.21.** Show that `ξ ≈ e^{2K}/2` at large `K`, and compare with Example 2.21 at `K = 1`.

<details><summary>Answer</summary>

`coth K = (1 + e^{−2K})/(1 − e^{−2K})`, so `ln coth K = 2e^{−2K} + O(e^{−6K})` and `ξ ≈ e^{2K}/2`. At `K = 1` this gives `e²/2 = 3.6945`, against the exact `3.6718609`; the difference is the `e^{−6K}` term.

</details>

**Exercise 2.22.** Example 2.20 gives `F − ω/2 = −4.548 × 10⁻⁵` at `β = 8`. Assuming you know `E₀ = ω/2` but not the gap, extract the gap from this number.

<details><summary>Answer</summary>

`F − E₀ = ln(1 − e^{−βΔ})/β` for the oscillator, so `e^{−βΔ} = 1 − e^{β(F − E₀)}` and `Δ = −ln(1 − e^{β(F − E₀)})/β`. With `β(F − E₀) = −3.6384 × 10⁻⁴`, `1 − e^{−3.6384×10⁻⁴} = 3.6377 × 10⁻⁴` and `Δ = 7.919/8 = 0.98987`, the lattice frequency.

</details>

### 2.4.3 Reflection Positivity

A Euclidean theory obtained by Wick rotation inherits a positivity property from the norms of Hilbert space, and whether a given Euclidean action defines a quantum theory turns on that property.

#### The Reflection and the Positivity Condition

Let `Θ` reflect imaginary time, `τ → −τ`, and let it act on an observable `F` (a function of the fields) by reflecting the fields' arguments and taking the complex conjugate. **Reflection positivity** is the requirement that

    ⟨Θ(F) F⟩ ≥ 0   for every F supported at τ > 0.

In a theory with a Hilbert space this is a norm. If `F` creates the state `F|0⟩` by acting at positive times, `Θ(F)` is its Hermitian conjugate acting at negative times, and `⟨Θ(F)F⟩ = ‖F|0⟩‖² ≥ 0`. For `F = Σ_i c_i x(τ_i)` it reads `Σ_ij c_i c_j G(τ_i + τ_j) ≥ 0`, true when the spectral weights of Example 2.4 are non-negative.

On a lattice the plane can pass through a row of sites (**site reflection**) or midway between rows (**link reflection**). For link reflection between sites 0 and 1, the integral over the fields at sites `1, 2, …`, weighted by `F` and the transfer matrices, defines a function `Ψ_F(φ₁)`; by symmetry the other half gives `Ψ_F(φ₀)*`, and the single bond crossing the plane gives `T(φ₀, φ₁)`:

    Z ⟨Θ(F)F⟩ = ∫ dφ₀ dφ₁ Ψ_F(φ₀)* T(φ₀, φ₁) Ψ_F(φ₁) = ⟨Ψ_F|T|Ψ_F⟩.

Since `Ψ_F` can be essentially any function, link reflection positivity holds exactly when `T` is a **positive operator**, all its eigenvalues non-negative. Then `H = −(1/a) ln(T/λ_norm)` exists, is Hermitian and is bounded below, which is what a Euclidean theory needs to be the continuation of a unitary one. The Gaussian kernel is positive: `T = DKD` with `D` multiplication by `e^{−M²φ²/4}` and `K(φ, φ′) = e^{−(φ − φ′)²/2}`, a convolution whose Fourier transform `√(2π)e^{−p²/2}` is positive, so `⟨f|T|f⟩ = ⟨Df|K|Df⟩ ≥ 0`. The ladder of Example 2.17 is that Hermitian `H`. For site reflection no bond crosses the plane, and `Z⟨Θ(F)F⟩ = ∫dφ₀ |Ψ_F(φ₀)|² ≥ 0` for any real symmetric `T`.

**Example 2.22** (An antiferromagnet has no positive transfer matrix). Take the Ising chain with `K = −0.5`, an antiferromagnet. Its transfer matrix has eigenvalues `2 cosh K > 0` and `2 sinh K < 0`. The program evaluates both kinds of reflection for `F = s₁` on a 12-spin ring by enumeration:

```text
--- Example 2.22: An antiferromagnet has no positive transfer matrix
K = -0.5: eigenvalues of T: 2.2552519, -1.0421906
  N = 12 ring, by enumeration:
  link reflection, F = s_1:  <Theta(F) F> = <s_0 s_1>    = -0.46227856   (tanh K = -0.46211716)
  site reflection, F = s_1:  <Theta(F) F> = <s_-1 s_1>   = +0.21397611   (tanh^2 K = +0.21355227)
  two steps: eigenvalues of T^2: 5.0861613, 1.0861613
```

Under link reflection `s₁` maps to `s₀`, and `⟨s₀s₁⟩ = −0.462 < 0`: link reflection positivity fails, as it must with a negative eigenvalue. Under site reflection `s₁` maps to `s₋₁`, and `⟨s₋₁s₁⟩ = +0.214 > 0`. The antiferromagnet is a good statistical system; it lacks only a Hamiltonian for a *single* step, since `−ln T` would need the logarithm of a negative number. `T²` is positive, so a Hamiltonian exists for steps of `2a`, the period of the staggered order.

#### Improved Actions and Their Ghosts

A tempting remedy for the `O(a²)` errors of [§2.3.3](#233-where-it-fails-the-lattice-mass-is-not-the-bare-mass) is the five-point derivative

    −Δ_imp φ_n = (φ_{n+2} − 16φ_{n+1} + 30φ_n − 16φ_{n−1} + φ_{n−2})/12

which approximates `−∂²` with an `O(a⁴)` error instead of `O(a²)`. Its symbol is `(1 − cos k)(7 − cos k)/3`, which agrees with `k²` to order `k⁴`. But the action now couples next-nearest neighbours. In terms of `c = cos k` the propagator is `3/((c − c₁)(c − c₂))` with `c₁,₂ = 4 ∓ √(9 − 3M²)`. Partial fractions and the integral `∫dk/2π e^{ikn}/(cosh E − cos k) = e^{−E|n|}/sinh E` give

    G(n) = w₁ e^{−E₁|n|} + w₂ e^{−E₂|n|},   cosh E_i = c_i,   w₁ = 3/((c₂ − c₁) sinh E₁) > 0,   w₂ = −3/((c₂ − c₁) sinh E₂) < 0.

A second state `E₂` at the cutoff scale accompanies the physical one, with a *negative* weight: a "ghost" that no Hilbert space contains.

**Example 2.23** (An improved action and its ghost). For `M = ma = 1`, the program inverts the improved kernel on a 64-site ring, compares with the two-exponential formula, and evaluates the reflection-positivity Gram matrix `⟨Θ(φ_i)φ_j⟩ = G(i + j)` for `F = c₁φ₁ + c₂φ₂`:

```text
--- Example 2.23: An improved action and its ghost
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

The physical mass improves, `E₁ = 1.0063` against the standard `0.9624`, but the ghost at `E₂ = 2.55` has weight `w₂ = −0.096`, and the Gram matrix has a negative determinant and a negative eigenvalue: some `F` has `⟨Θ(F)F⟩ < 0`. (For the standard action the determinant is zero, its propagator being one exponential.) The ghost decouples as `a → 0`, so improved actions are widely used; but at finite spacing they define no quantum Hamiltonian, and their effective mass approaches its plateau from below.

#### Exercises

**Exercise 2.23.** For the improved action of Example 2.23, find the ghost's energy `E₂` in the limit `M → 0`. Does the ghost approach the physical state as the lattice becomes finer?

<details><summary>Answer</summary>

At `M = 0`, `c₂ = 4 + √9 = 7` and `E₂ = arccosh 7 = 2.6339` in lattice units, so the ghost sits at `2.63/a` in physical units. As `a → 0` at fixed physical mass, `M = ma → 0` and the ghost's energy grows like `1/a` while the physical `E₁/a → m`. Its contribution at fixed `x = na` falls like `e^{−2.63x/a}`.

</details>

**Exercise 2.24.** A Monte Carlo simulation samples `e^{−S_E}` and does not care whether the action is reflection positive. Why should a lattice practitioner care?

<details><summary>Answer</summary>

Sampling needs only a positive weight, but reading results as masses and matrix elements needs a Hilbert space: with `w_k ≥ 0` the effective mass decreases monotonically to the lowest energy. With negative weights it can rise towards its plateau, plateaus can be mimicked or hidden, and variational methods built on positive-definite correlator matrices can fail.

</details>

## Further reading

- G. C. Wick, *Properties of Bethe–Salpeter wave functions*, Physical Review, 1954.
- K. Osterwalder and R. Schrader, *Axioms for Euclidean Green's functions*, Communications in Mathematical Physics, 1973.
- M. Kac, *On distributions of certain Wiener functionals*, Transactions of the American Mathematical Society, 1949.
- S. Coleman, *There are no Goldstone bosons in two dimensions*, Communications in Mathematical Physics, 1973.
- L. Onsager, *Crystal statistics. I. A two-dimensional model with an order-disorder transition*, Physical Review, 1944.
- J. Glimm and A. Jaffe, *Quantum Physics: A Functional Integral Point of View*, 2nd ed., Springer, 1987.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge University Press, 1994.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
