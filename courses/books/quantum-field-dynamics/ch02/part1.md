# Chapter 2 — Euclidean Field Theory and Statistical Mechanics

[Chapter 1](01-path-integrals.md) built the path integral of a field and found its weak point at once: every mode of a Minkowski path integral contributes a factor `∫dx e^{iax²/2}` whose integrand has modulus 1 everywhere, so it converges only through cancellation, and an infinite product of such factors defines nothing. This chapter turns the time axis through 90° in the complex plane before doing any integral. After the turn, the oscillating weight `e^{iS}` becomes a real, damped weight `e^{−S_E}`. A path integral with a real positive weight is a probability distribution, and a field theory with such a weight is a problem in classical statistical mechanics. That identification is the subject of the chapter, and the rest of the book stands on it: the renormalization group of [Chapter 6](06-renormalization-group.md) is a statement about coarse-graining a statistical system, the critical phenomena of [Chapter 7](07-critical-phenomena.md) are field theories in disguise, and the lattice simulations of [Chapter 12](12-lattice-field-theory.md) compute quantum field theory by sampling a Boltzmann distribution.

Sub chapter 2.1 makes the Wick rotation precise and fixes the Euclidean conventions. Sub chapter 2.2 builds the dictionary between quantum and statistical physics: traces are periodic path integrals, temperature is a length of imaginary time, a mass is an inverse correlation length. Sub chapter 2.3 solves the free field on a one-dimensional lattice exactly and finds that the mass in the lattice action is not the mass a correlator measures. Sub chapter 2.4 recovers the Hamiltonian from the transfer matrix, which is how a Euclidean theory remembers that it came from a quantum one.

After the chapter you will be able to say when the rotation is allowed, evaluate a partition function as a determinant, compute the lattice propagator by residues and read a mass off a correlator, explain why the bare mass must be tuned with the spacing, and build a transfer matrix for the oscillator and the Ising chain alike. The single most useful sentence of the chapter is this one: *a quantum field theory in `d` spacetime dimensions at temperature `T` is a classical statistical system in `d` dimensions, one of which has length `1/T`.*

Units are natural, `ħ = c = 1`, and `k_B = 1` where a temperature appears. From §2.1.2 on, the signature is Euclidean (metric `δ_μν`) unless a line says otherwise. Lattice quantities are in lattice units unless stated. The notebook `notebooks/ch02-euclidean-lattice.ipynb` plots the propagators, effective masses, mass shift and free energy described below; the program `book/examples/ch02.py` prints and checks every number quoted in the examples.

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

<<OUT 2.1>>

Every ray gives the same number to eight decimals. On the real axis the integral converges only conditionally (§1.3.3 found a truncation error falling as slowly as `2/L`); any positive angle makes it absolutely convergent. The rotation does not change the answer, only how hard it is to get. Picture the integrand as an arrow: on the real axis it has unit length and spins, and the sum survives only by near-perfect cancellation; on the ray at `π/4` the arrows shrink and all point the same way.

#### The iε Chooses the Direction

For a propagator the direction of rotation matters, and the Feynman `iε` decides it. In momentum space the time-ordered propagator of a mode of frequency `ω = √(𝐤² + m²)` contains the energy integral

    ∫ dk₀ / (k₀² − ω² + iε).

The poles sit at `k₀ = ±√(ω² − iε) ≈ ±(ω − iε/2ω)`: one just below the positive real axis, in the fourth quadrant, and one just above the negative real axis, in the second quadrant (the quantum field theory book, §4.3.3, located them the same way). Rotate the contour to the ray `k₀ = e^{iθ}s`. A *counterclockwise* rotation sweeps through the first and third quadrants, which are free of poles, and the integrand falls as `1/k₀²`, so the arcs at infinity vanish. At `θ = π/2` the contour lies on the imaginary axis: `k₀ = ik₄`, `dk₀ = i dk₄`, and `k₀² − ω² = −(k₄² + ω²)`. The integral becomes

    ∫ dk₀/(k₀² − ω² + iε) = −i ∫ dk₄/(k₄² + ω²) = −iπ/ω,

with no `iε` left: the Euclidean denominator `k₄² + ω²` never vanishes. A *clockwise* rotation sweeps the second and fourth quadrants and drags the contour across both poles.

**Example 2.2** (The iε picks the direction of rotation). The program integrates `1/(k₀² − ω²)` along lines through the origin at four counterclockwise angles and two clockwise ones, with `ω = 1`. Off the real axis no `iε` is needed. It also integrates along the real axis itself with a finite `ε = 10⁻³` and compares with the exact value `−iπ/√(1 − iε)`:

<<OUT 2.2>>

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

<<OUT 2.3>>

The columns agree. At `r = 0.1` the massive propagator is within 1.5% of the massless one; at `r = 4` it is 20 times smaller, and the remaining 8.8% against the asymptotic form is the correction `1 + 3/(8mr) − …`. *The mass sets the distance over which correlations die*: `1/m` is a correlation length.

#### Schwinger Functions

The Euclidean correlators `S_n(x₁, …, x_n) = ⟨φ(x₁)⋯φ(x_n)⟩_E`, computed with the weight `e^{−S_E}`, are called **Schwinger functions**. They are the Minkowski correlators continued to imaginary time. To see what they contain, take a quantum system with Hamiltonian `H`, ground state `|0⟩` of energy `E₀`, and an operator `x` (a field at one point of space, say). For `τ > 0` the Heisenberg operator in imaginary time is `x(τ) = e^{Hτ} x e^{−Hτ}`, and inserting a complete set of energy eigenstates gives

    G(τ) = ⟨0|x(τ) x(0)|0⟩ = Σ_n |⟨0|x|n⟩|² e^{−(E_n − E₀)τ}.

This formula carries three facts. Every weight `|⟨0|x|n⟩|²` is non-negative. Every exponent is a decay, since `E_n ≥ E₀`. And at long times the slowest decay wins, so `G(τ) ∝ e^{−(E₁ − E₀)τ}` where `E₁` is the lowest state that `x` can reach. In real time the same sum has phases `e^{−i(E_n − E₀)t}` that never settle: imaginary time sorts the states by energy.

**Example 2.4** (A Schwinger function is a sum of decaying exponentials). Take the anharmonic oscillator `H = p²/2 + x²/2 + x⁴/4`, which is `λ = 6` in the book's convention `λx⁴/4!`. The program builds `H` on a 1200-point grid with the module's `fd_hamiltonian`, diagonalizes it with `eigenstates`, and computes `G(τ)` twice: as the spectral sum above, and as `⟨xψ₀|e^{−(H−E₀)τ}|xψ₀⟩` with a matrix exponential. The last column is the *effective mass* `m_eff(τ) = −d ln G/dτ`:

<<OUT 2.4>>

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

With a Hilbert space, `G(τ) = Σ w_n e^{−(E_n−E₀)τ}` with `w_n ≥ 0` cannot increase. Either the box is periodic and `G` is turning back up past the middle (§2.3.2), or some weights are negative: the action violates reflection positivity.

</details>

