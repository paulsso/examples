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

<<OUT 2.1>>

Every ray gives the same number to eight decimals, and at `θ = π/4` the integral is `√(2π) = 2.50662827` times the phase. Along the real axis, where `θ = 0`, the same integral converges only conditionally (Chapter 1 found a truncation error that falls as slowly as `2/L`); a rotation by any positive angle makes it absolutely convergent. The rotation does not change the answer. It changes how hard the answer is to get.

A picture helps. On the real axis the integrand is a spinning arrow of unit length; the integral is the sum of arrows that point in every direction, and it is small only because of near-perfect cancellation. On the rotated ray the arrows shrink as they go out, and at `θ = π/4` they all point the same way. Summing arrows that agree is easy; summing arrows that almost cancel is the hardest thing a computer can be asked to do.

#### The iε Chooses the Direction

For a single mode, rotating clockwise or counterclockwise looks equally reasonable. For a propagator it is not, and the Feynman `iε` decides. In momentum space the time-ordered propagator of a mode of frequency `ω = √(𝐤² + m²)` contains the energy integral

    ∫ dk₀ / (k₀² − ω² + iε).

The poles sit at `k₀ = ±√(ω² − iε) ≈ ±(ω − iε/2ω)`: one just below the positive real axis, in the fourth quadrant, and one just above the negative real axis, in the second quadrant (the quantum field theory book, §4.3.3, located them the same way). Rotate the contour to the ray `k₀ = e^{iθ}s`. A *counterclockwise* rotation sweeps through the first and third quadrants, which are free of poles, and the integrand falls as `1/k₀²`, so the arcs at infinity vanish. At `θ = π/2` the contour lies on the imaginary axis: `k₀ = ik₄`, `dk₀ = i dk₄`, and `k₀² − ω² = −(k₄² + ω²)`. The integral becomes

    ∫ dk₀/(k₀² − ω² + iε) = −i ∫ dk₄/(k₄² + ω²) = −iπ/ω,

with no `iε` left: the Euclidean denominator `k₄² + ω²` never vanishes. A *clockwise* rotation sweeps the second and fourth quadrants and drags the contour across both poles.

**Example 2.2** (The iε picks the direction of rotation). The program integrates `1/(k₀² − ω²)` along lines through the origin at four counterclockwise angles and two clockwise ones, with `ω = 1`. Off the real axis no `iε` is needed. It also integrates along the real axis itself with a finite `ε = 10⁻³` and compares with the exact value `−iπ/√(1 − iε)`:

<<OUT 2.2>>

All counterclockwise rotations give `−iπ/ω`, the Feynman answer. The clockwise ones give `+iπ/ω`, the opposite sign, because they have crossed the two poles (Exercise 2.2 does the residue bookkeeping). The real-axis integral with a small `ε` agrees with the counterclockwise result up to terms of order `ε`. This is the content of Wick's observation (Wick 1954): the `iε` that encodes causality is exactly the instruction that makes the rotation to imaginary energy, and hence imaginary time, legal. The pairing `k₀ = ik₄` with `t = −iτ` keeps the phase `k₀t = k₄τ` real, so the Fourier factor `e^{−ik₀t}` turns into `e^{−ik₄τ}`, an ordinary Fourier factor of a Euclidean integral.

The quantum field theory book, §4.3.3, met the same rotation from the other side, as the friction `iε` that damps every excited state and projects onto the vacuum. Here it is the statement that the Feynman propagator is the boundary value of an analytic function of `k₀` in the quadrants that the rotation sweeps.

#### The Euclidean Action

Once the rotation is made, the weight `e^{−S_E}` has a direct reading. A field configuration is likely when its Euclidean action is small, and the action is small when the field is smooth (small gradients) and close to the minimum of the potential. Every term in `S_E` is a penalty: the gradient term penalizes variation from point to point, the mass term penalizes large values, and the potential penalizes whatever the interaction dislikes. There is no cancellation left anywhere. In Minkowski space, a rough path and a smooth path both had weight of modulus 1 and differed only by a phase; in Euclidean space the rough one is exponentially suppressed.

On a lattice of spacing `a` the integral becomes a sum and the derivative a difference, as §2.3.1 sets out in detail. In one dimension, `S_E = Σ_n a[½((φ_{n+1} − φ_n)/a)² + ½m²φ_n²]`, which is the quadratic form `½φᵀAφ` with the matrix `A` that the module's `free_field_kernel` builds.

**Example 2.3** (The Euclidean action of two paths). Take eight periodic sites with `m = 1`, `a = 0.5`, and compare a smooth path, one period of a cosine, with the roughest possible one, `(−1)ⁿ`. The program evaluates `S_E` both as `½φᵀAφ` and term by term:

<<OUT 2.3>>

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

<<OUT 2.4>>

The two columns agree to all printed digits. At `r = 0.1` the massive propagator is within 1.5% of the massless one: at distances much shorter than `1/m`, the mass does not matter. At `r = 4` it is 20 times smaller than the massless value: the exponential `e^{−mr}` has taken over. The last line compares with the leading asymptotic form; the remaining 8.8% is the first correction `1 + 3/(8mr) − …` of the Bessel function's expansion. The lesson for the rest of the chapter is that *the mass sets the distance over which correlations die*. In statistical language, `1/m` is a correlation length.

#### Schwinger Functions

The Euclidean correlators `S_n(x₁, …, x_n) = ⟨φ(x₁)⋯φ(x_n)⟩_E`, computed with the weight `e^{−S_E}`, are called **Schwinger functions**. They are the Minkowski correlators continued to imaginary time. To see what they contain, take a quantum system with Hamiltonian `H`, ground state `|0⟩` of energy `E₀`, and an operator `x` (a field at one point of space, say). For `τ > 0` the Heisenberg operator in imaginary time is `x(τ) = e^{Hτ} x e^{−Hτ}`, and inserting a complete set of energy eigenstates gives

    G(τ) = ⟨0|x(τ) x(0)|0⟩ = Σ_n |⟨0|x|n⟩|² e^{−(E_n − E₀)τ}.

This formula carries three facts. Every weight `|⟨0|x|n⟩|²` is non-negative. Every exponent is a decay, since `E_n ≥ E₀`. And at long times the slowest decay wins, so `G(τ) ∝ e^{−(E₁ − E₀)τ}` where `E₁` is the lowest state that `x` can reach. The Minkowski version is the same sum with `e^{−i(E_n − E₀)t}`: an interference of phases that never settles. Imaginary time sorts the states by energy; real time mixes them forever.

**Example 2.5** (A Schwinger function is a sum of decaying exponentials). Take the anharmonic oscillator `H = p²/2 + x²/2 + x⁴/4`, which is `λ = 6` in the book's convention `λx⁴/4!`. The program builds `H` on a 1200-point grid with the module's `fd_hamiltonian`, diagonalizes it with `eigenstates`, and computes `G(τ)` twice: as the spectral sum above, and as `⟨xψ₀|e^{−(H−E₀)τ}|xψ₀⟩` with a matrix exponential. The last column is the *effective mass* `m_eff(τ) = −d ln G/dτ`:

<<OUT 2.5>>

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

