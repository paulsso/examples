# Chapter 8 — Path Integrals in Quantum Mechanics

The earlier chapters did quantum mechanics with operators and states. Feynman (1948) found an equivalent formulation that looks nothing like it. To get the amplitude for a particle to go from `x_a` to `x_b`, add up one complex number for *every* path between them. Each path contributes a phase `e^{iS/ħ}`, where `S` is the classical action of that path, and every path counts with the same weight. Nothing selects the classical trajectory in advance. It emerges, as `ħ → 0`, because the paths near it add their phases in step while all others cancel. A car's navigation system makes a useful picture: it considers every route through the city before showing one.

The idea pays off in three ways. It turns the semiclassical physics of Chapter 7 into a picture: the WKB `π/4` is the stationary phase of the sum over paths, and the Maslov phase is what happens when a family of paths focuses. It treats quadratic Lagrangians exactly, giving Mehler's oscillator kernel with its Van Vleck prefactor and its phase jumps. And a rotation to imaginary time turns the phases into positive Boltzmann weights. The path integral becomes statistical mechanics, and the partition function, the ground-state energy and density, and the tunnelling splitting of a double well all come out of the power of a *transfer matrix*. This is lattice field theory in one dimension, the starting point of numerical work in a course in quantum field theory.

After this chapter you will be able to derive the time-sliced path integral, compose Gaussian slices exactly, compute the oscillator kernel and its Maslov phase, evaluate Euclidean path integrals as transfer matrices, apply stationary phase, and explain why the path integral needs care: its "measure" is not a measure, and its paths are so rough that the point at which a slice is evaluated can change the answer.

The units are model units, `ħ = m = 1`, and for the oscillator also `ω = 1`, so that times and inverse temperatures `β` are in `1/ω` and energies in `ħω`; one exercise uses SI. The module functions are `free_propagator`, `oscillator_classical_action`, `mehler_kernel`, `euclidean_oscillator_kernel`, `time_sliced_kernel`, `euclidean_transfer_matrix`, `transfer_matrix_spectrum` and `transfer_matrix_partition_function` in `aqm.py`, with the core's `grid`, `fd_hamiltonian` and `evolve`. The notebook `ch08-path-integrals.ipynb` draws the figures described here in words, and the program `book/examples/ch08.py` prints and checks every number quoted below.

## 8.1 From the Propagator to a Sum over Paths

The path integral is not a new postulate. It is the ordinary propagator, rewritten by cutting the time interval into short pieces and inserting complete sets of position states between them: first the propagator and its free form (Section 8.1.1), then the slicing (Section 8.1.2), then the sum over phases and its first exact evaluation (Section 8.1.3).

### 8.1.1 The Propagator and the Free Kernel

Everything in this chapter is a statement about one function of two points and a time, the propagator.

#### The Kernel Carries the Wave Function

The time evolution operator `U(t) = e^{−iHt/ħ}` maps a state at time 0 to the state at time `t`. The quantum mechanics book, §7.3.1, built it from the spectral theorem and called it the propagator. Its matrix elements between position eigenstates form the **kernel**

    K(x_b, t; x_a, 0) = ⟨x_b| e^{−iHt/ħ} |x_a⟩.

Inserting a complete set of position states into `|ψ(t)⟩ = U(t)|ψ(0)⟩` gives

    ψ(x_b, t) = ∫ K(x_b, t; x_a, 0) ψ(x_a, 0) dx_a.

To find the wave function at `x_b`, take the initial amplitude at every `x_a`, multiply by the amplitude `K` to get from `x_a` to `x_b`, and add. A drop of ink in a stream spreads into a plume; the plume is the kernel, and any initial blot gives the sum of the plumes of its points. Quantum plumes carry phases and interfere, which is the whole difference.

Three properties follow from the operator definition.

- *Initial condition.* At `t = 0`, `U = 1` and `K = ⟨x_b|x_a⟩ = δ(x_b − x_a)`.
- *Schrödinger equation.* `iħ ∂K/∂t = H_b K`, where `H_b` acts on `x_b`. As a function of its first argument the kernel is a wave function, the one that starts as a delta function at `x_a`. It is the Green's function of the Schrödinger equation.
- *Composition.* `U(t) = U(t − s)U(s)`. Inserting position states between the two factors,

      K(x_b, t; x_a, 0) = ∫ K(x_b, t; y, s) K(y, s; x_a, 0) dy.

  To go from `x_a` to `x_b`, the particle must be *somewhere* at the intermediate time `s`, and the amplitudes for all the intermediate points add.

The composition law is the seed of the path integral. Applied `N − 1` times it gives a sum over `N − 1` intermediate points, which is a polygonal path; as `N` grows the polygons become paths.

**Example 8.1** (The free kernel moves a Gaussian packet). For a free particle (`ħ = m = 1`) the kernel is `K₀ = √(1/(2πit)) e^{i(x_b − x_a)²/(2t)}`, derived in the next topic. The packet of the quantum mechanics book, §2.3.1, has `|ψ|²` of standard deviation `σ₀ = 1` and mean momentum `k₀ = 2`. Its evolution is known in closed form: the centre moves at `k₀`, and the width grows as `σ(t) = σ₀√(1 + (t/(2σ₀²))²)`. The program evaluates the integral `∫K₀ψ dx_a` by the trapezoid rule on 14001 points of `[−14, 14]`, at four points `x_b` and then on a fine grid for the moments:

```text
--- Example 8.1: The free kernel moves a Gaussian packet
sigma0 = 1, k0 = 2, t = 1: psi(x_b, 1) = integral of K0(x_b, x_a; 1) psi(x_a, 0) dx_a
   x_b     quadrature               closed form             |difference|
   -1.0   -0.096960 +0.018671i   -0.096960 +0.018671i   3.3e-14
    0.0   -0.069268 -0.259314i   -0.069268 -0.259314i   9.0e-14
    2.0   -0.117140 +0.585750i   -0.117140 +0.585750i   2.0e-13
    4.0   +0.266633 -0.030801i   +0.266633 -0.030801i   9.0e-14
norm 1.00000000   <x> = 2.000000 (k0 t = 2)   width 1.118034 (sqrt(1 + 1/4) = 1.118034)
```

The kernel integral reproduces the closed-form packet to `10⁻¹³`, keeps the norm at 1, moves the centre to `k₀t = 2`, and widens the packet to `√1.25 = 1.118`. The quantum mechanics book reached the same packet through the Fourier transform, plane wave by plane wave. Here each *point* of the initial packet sends out a chirped wave, and the packet is their superposition: the same calculation in the position basis instead of the momentum basis.

#### The Free Kernel and the Fresnel Integral

For `H = p²/2m` the kernel is easy to compute in the momentum basis, where `H` is diagonal. Insert `∫|p⟩⟨p| dp = 1` with `⟨x|p⟩ = e^{ipx/ħ}/√(2πħ)`:

    K₀(x_b, t; x_a, 0) = ∫ (dp/2πħ) exp{ip(x_b − x_a)/ħ − ip²t/(2mħ)}.

The exponent is a quadratic in `p`. Completing the square with `Δ = x_b − x_a`,

    −(it/2mħ)(p − mΔ/t)² + imΔ²/(2ħt),

leaves a Gaussian integral with a purely imaginary coefficient. That integral is the **Fresnel integral**

    ∫ e^{iay²} dy = √(iπ/a)     (a real, a ≠ 0),

where the square root is the *principal* one: `√(iπ/a) = √(π/|a|) e^{iπ/4}` for `a > 0`, and `√(π/|a|) e^{−iπ/4}` for `a < 0`. The integral does not converge absolutely, since `|e^{iay²}| = 1`. It converges because the oscillations become faster and faster and cancel. The standard way to define it, and to get its value, is to add a small damping `e^{−δy²}`, evaluate the ordinary Gaussian integral `√(π/(δ − ia))`, and let `δ → 0⁺`. With `a = −t/(2mħ)` the Fresnel integral gives

    K₀(x_b, t; x_a, 0) = √(m/(2πiħt)) exp{im(x_b − x_a)²/(2ħt)},

which is what `free_propagator` returns. The kernel has modulus `√(m/(2πħt))` at every `x_b`: a particle that starts at a point is, a moment later, equally likely to be anywhere. A perfectly sharp position means a completely uncertain momentum, and every momentum carries the particle somewhere else. As `t → 0` the modulus grows without bound and the phase oscillates faster and faster away from `x_b = x_a`. Integrated against any smooth function, these oscillations cancel everywhere except near `x_a`, and `K₀` tends to `δ(x_b − x_a)`.

**Example 8.2** (The Fresnel integral and the principal square root). The program integrates `e^{iay² − δy²}` by the trapezoid rule for `a = ±1` and two damping strengths, compares with the closed form `√(π/(δ − ia))`, and then takes `δ → 0`:

```text
--- Example 8.2: The Fresnel integral and the principal square root
integral of exp(i a y^2 - delta y^2) dy on [-L, L], against sqrt(pi/(delta - i a))
     a    delta    quadrature               closed form          phase/pi
    +1   0.050   1.283425 +1.220857i   1.283425 +1.220857i   +0.2420
    +1   0.005   1.256436 +1.250169i   1.256436 +1.250169i   +0.2492
  delta -> 0: sqrt(i pi/a) = 1.253314 +1.253314i, modulus sqrt(pi) = 1.772454, phase +0.25 pi
    -1   0.050   1.283425 -1.220857i   1.283425 -1.220857i   -0.2420
    -1   0.005   1.256436 -1.250169i   1.256436 -1.250169i   -0.2492
  delta -> 0: sqrt(i pi/a) = 1.253314 -1.253314i, modulus sqrt(pi) = 1.772454, phase -0.25 pi
```

As the damping is removed, the phase creeps to exactly `±π/4` and the modulus to `√π`: an oscillating Gaussian integral contributes `e^{+iπ/4}` when its phase curves upward and `e^{−iπ/4}` when it curves downward. This `π/4` reappears in the free kernel, in the Maslov phase of Section 8.2.3, in the stationary-phase rule of Section 8.4.1, and in the WKB connection formulas of Chapter 7.

#### Exercises

**Exercise 8.1.** Verify the composition law for the free kernel: show that `∫K₀(x_b, t; y, s)K₀(y, s; x_a, 0) dy = K₀(x_b, t; x_a, 0)`.

<details><summary>Answer</summary>

Write `t₁ = s`, `t₂ = t − s`. The exponent `(im/2ħ)[(x_b − y)²/t₂ + (y − x_a)²/t₁]` has `y²` coefficient `(im/2ħ)(t/(t₁t₂))`. Its stationary point `y* = (t₂x_a + t₁x_b)/t` lies on the straight line from `x_a` to `x_b`, where the exponent is `im(x_b − x_a)²/(2ħt)`. The Fresnel integral over `y − y*` gives `√(iπ/a)` with `a = mt/(2ħt₁t₂)`, that is `√(2πiħt₁t₂/(mt))`. Multiplying by the two prefactors `√(m/(2πiħt₁))√(m/(2πiħt₂))` leaves `√(m/(2πiħt))`. The product is `K₀(x_b, t; x_a, 0)`. Example 8.6 confirms this numerically for up to 1000 slices.

</details>

**Exercise 8.2.** Using the width law of Example 8.1, find the width of the packet at `t = 5` and `t = 10`, and explain in terms of the kernel why a narrower initial packet spreads faster.

<details><summary>Answer</summary>

`σ(5) = √(1 + 6.25) = √7.25 = 2.6926` and `σ(10) = √26 = 5.0990`, as in the quantum mechanics book, §2.3.2. The narrower the packet, the fewer points send out the kernel's waves and the less these cancel away from the centre; in momentum language, the spread `ħ/(2σ₀)` is larger. For `t ≫ 2σ₀²` the width grows as `t/(2σ₀)`.

</details>

**Exercise 8.3.** Restore SI units. Find the modulus of `K₀` for an electron after `t = 1 ns`, and the length `√(ħt/m)` over which the phase of the kernel changes by order 1. What are the units of `K`?

<details><summary>Answer</summary>

`|K₀| = √(m/(2πħt)) = 1.1725 × 10⁶ m⁻¹`, and `√(ħt/m) = 3.4025 × 10⁻⁷ m`, about a third of a micrometre. `K` has units of inverse length, since `∫Kψ dx_a` must have the units of `ψ`.

</details>

### 8.1.2 Slicing Time

With a potential, `T` and `V` do not commute, and `e^{−iHt/ħ}` cannot be split into kinetic and potential factors, except for a short time, with a controlled error.

#### The Symmetric Split

Write `H = T + V`, with `T = p²/2m` and `V = V(x)`, and divide `t` into `N` slices of length `ε = t/N`, so that `e^{−iHt/ħ} = (e^{−iεH/ħ})ᴺ`. For one short slice use the *symmetric* or Strang factorization

    e^{−iεH/ħ} = e^{−iεV/2ħ} e^{−iεT/ħ} e^{−iεV/2ħ} + O(ε³).

The reason for the error order is the Baker–Campbell–Hausdorff formula, which the computational-physics book, §12.3.2, derived for the split-operator method. With `A = −iεV/ħ` and `B = −iεT/ħ`,

    e^{A/2} e^{B} e^{A/2} = exp(A + B + [B,[B,A]]/12 − [A,[A,B]]/24 + …).

The `ε²` commutator `[A, B]/2`, present in the simple Lie product `e^{A}e^{B}`, cancels in the symmetric arrangement because the product is invariant under `ε → −ε` followed by inversion. The first correction is a double commutator, cubic in `ε`. Over `N = t/ε` slices the local errors of order `ε³` add up to a global error of order `ε²`.

The trapezoid rule beats the rectangle rule for the same reason: it treats both ends of an interval alike. The symmetric split gives half of the potential's kick at the start of the slice and half at the end, like the Verlet integrator of classical mechanics.

**Example 8.3** (The symmetric split is third order per step). For two random Hermitian `6 × 6` matrices standing in for `T` and `V` (seed 8), the program compares the exact `U = e^{−iε(T + V)}` with the Lie product `e^{−iεV}e^{−iεT}` and the Strang product, and divides the Strang error by the norm of the leading BCH term:

```text
--- Example 8.3: The symmetric split is third order per step
6x6 random Hermitian T and V (seed 8); U = exp(-i eps (T + V))
    eps     |U - Lie|     ratio   |U - Strang|   ratio   |U - Strang| / |BCH term|
  0.200   8.7423e-02             9.6861e-03            0.9820
  0.100   2.2196e-02   3.939   1.2274e-03   7.892    0.9955
  0.050   5.5703e-03   3.985   1.5395e-04   7.973    0.9989
  0.025   1.3939e-03   3.996   1.9260e-05   7.993    0.9997
global error at t = 1, N = 10, 20, 40 Strang steps: 5.3141e-03 1.3256e-03 3.3121e-04   ratios 4.009 4.002
```

Halving `ε` divides the Lie error by 4 (order `ε²` per step) and the Strang error by 8 (order `ε³`). The last column shows that the double commutator *is* the error. Over a fixed total time the Strang error falls by 4 per halving, the global `O(ε²)`. Only matrix algebra was used, so random matrices serve as well as a Hamiltonian.

#### The Action of a Polygon

Now take the matrix elements of one slice between position states. The potential factors are diagonal, `e^{−iεV/2ħ}|x⟩ = e^{−iεV(x)/2ħ}|x⟩`, and the kinetic factor in between is the free kernel for time `ε`. So one slice is

    ⟨y|e^{−iεH/ħ}|x⟩ ≈ √(m/(2πiħε)) exp{(i/ħ)[m(y − x)²/(2ε) − ε(V(x) + V(y))/2]}.

Chain `N` slices with the composition law, labelling the intermediate points `x₁, …, x_{N−1}` and the end points `x₀ = x_a` and `x_N = x_b`:

    K = lim_{N→∞} (m/(2πiħε))^{N/2} ∫dx₁ ⋯ dx_{N−1} exp{(i/ħ) Σ_k [m(x_{k+1} − x_k)²/(2ε) − ε(V(x_k) + V(x_{k+1}))/2]}.

Look at the exponent. The term `m(x_{k+1} − x_k)²/(2ε) = ε · ½m((x_{k+1} − x_k)/ε)²` is the kinetic energy of uniform motion along the `k`-th segment, times the duration of the segment. The potential term is the trapezoid rule for `∫V dt` over the same segment. The sum is therefore the classical action `S = ∫(½mẋ² − V) dt` of the polygonal path that visits `x_k` at time `kε`. In the limit this is written

    K(x_b, t; x_a, 0) = ∫ Dx e^{iS[x]/ħ},

where `∫Dx` stands for "integrate over the positions at all intermediate times, with the normalization `(m/(2πiħε))^{N/2}`, and take `N → ∞`". This notation is Feynman's; the idea that the kernel for a short time is `e^{iS/ħ}` goes back to Dirac (1933).

For a free particle on a straight line the polygon action is exact. For a curved path each chord's speed squared is below the segment average of the true speed squared, so the polygon underestimates the kinetic action, by `O(ε²)` (Exercise 8.5).

**Example 8.4** (The action of a polygon). For a free particle and `t = 1`, the program computes the polygon action `Σ(Δx)²/(2ε)` for the straight line from 0 to 1 and for the wiggly path `x(s) = s + 0.1 sin(2πs)`. The wiggly path's continuum action is `∫ẋ²/2 ds = ½ + (0.2π)²/4 = ½ + 0.01π² = 0.598696`:

```text
--- Example 8.4: The action of a polygon
free particle, t = 1: straight line from 0 to 1, and x(s) = s + 0.1 sin(2 pi s)
   N    straight line   wiggly path    S_N - S      ratio      (continuum S = 0.598696)
    4    0.5000000000    0.580000    -1.8696e-02
    8    0.5000000000    0.593726    -4.9702e-03   3.7616
   16    0.5000000000    0.597434    -1.2618e-03   3.9388
   32    0.5000000000    0.598379    -3.1668e-04   3.9846
   64    0.5000000000    0.598617    -7.9246e-05   3.9961
```

The straight line gives `½` for every `N`, and the wiggly polygon approaches its action from below with error ratio 4. For smooth paths the sliced action is a well-behaved approximation; Section 8.4.2 shows that the paths that dominate the path integral are not smooth.

#### Exercises

**Exercise 8.4.** Show that the Lie product `e^{A}e^{B}` equals `exp(A + B + [A, B]/2 + O(ε³))`, so its local error is `O(ε²)`. Then explain, without computing, why the symmetric product can have no `ε²` term.

<details><summary>Answer</summary>

To second order, `e^{A}e^{B} = 1 + A + B + A²/2 + AB + B²/2`, while `e^{A + B + C} = 1 + A + B + C + (A² + AB + BA + B²)/2`. Matching requires `C = [A, B]/2`. For the symmetric product `S(ε) = e^{A/2}e^{B}e^{A/2}`, with `A, B ∝ ε`, one checks directly that `S(ε)S(−ε) = 1`. If `S(ε) = e^{Z(ε)}`, then `Z(−ε) = −Z(ε)`: `Z` is odd in `ε` and contains only `ε, ε³, ε⁵, …`. Example 8.3 shows the ratios 4 and 8 that these orders predict.

</details>

**Exercise 8.5.** Prove that the polygon action of a free path never exceeds the continuum action, and is equal to it only for uniform motion on each segment.

<details><summary>Answer</summary>

On a segment of duration `ε`, the chord velocity is the average velocity, `v̄ = (1/ε)∫ẋ dt`. By the Cauchy–Schwarz inequality, `v̄² ≤ (1/ε)∫ẋ² dt`, with equality only if `ẋ` is constant on the segment. Multiplying by `mε/2` and summing over segments, `S_N ≤ S`. The wiggly path of Example 8.4 shows the inequality with the deficit falling as `ε²`.

</details>

**Exercise 8.6.** Compute by hand the polygon action of the wiggly path of Example 8.4 with `N = 4`.

<details><summary>Answer</summary>

The points are `x_k = k/4 + 0.1 sin(πk/2)`: `0, 0.35, 0.5, 0.65, 1`. The steps are `0.35, 0.15, 0.15, 0.35`, whose squares sum to `0.29`. With `ε = ¼`, `S₄ = 0.29/(2ε) = 0.58`, below the continuum `0.598696`, as in the first row of Example 8.4.

</details>

### 8.1.3 Every Path Contributes a Phase

The formula can be read as a picture, which explains interference and the classical limit, or as a calculation, which the module carries out exactly for quadratic actions.

#### Interference of Paths

Feynman's rules can be stated without equations. The amplitude to go from `(x_a, 0)` to `(x_b, t)` is a sum over all paths between them. Every path contributes a complex number of the same modulus, with phase `S[x]/ħ`. The probability is the squared modulus of the sum.

This is the two-slit experiment, generalized. The quantum mechanics book, §1.4.1, added the amplitudes for the two routes through the slits. Drill more slits, add more screens, and keep going until the screens are all holes: the routes become arbitrary paths, and the sum becomes the path integral. Feynman told the story this way himself.

The classical limit follows from the same picture. If neighbouring paths differ in action by `δS ≫ ħ`, their phases are unrelated and a bundle of them sums to nearly zero. Near a path with `δS = 0` to first order, neighbours share the same phase and add up. That condition is Hamilton's principle, so the surviving paths are the classical ones. Unlike the navigation system, the path integral does not pick its route by comparing scores: the route is singled out because the routes near it agree with each other. Section 8.4.1 makes this precise.

**Example 8.5** (Two slits as two families of paths). A particle (`ħ = m = 1`) starts at `x = 0`, passes at `t₁ = 1` through one of two point slits at `±d/2` with `d = 2`, and arrives at a screen at time `t₁ + t₂ = 6`. The amplitude is `K₀(x, t₂; d/2)K₀(d/2, t₁; 0) + K₀(x, t₂; −d/2)K₀(−d/2, t₁; 0)`. The two terms differ only in the phase `[(x + d/2)² − (x − d/2)²]/(2t₂) = xd/t₂`, so the intensity is `4|K₀K₀|² cos²(xd/(2t₂))`, with dark fringes spaced by `2πt₂/d`:

```text
--- Example 8.5: Two slits as two families of paths
source at 0 (t = 0), point slits at +-1 (t = 1), screen at t = 6
dark fringes at x = -7.8540, +7.8540
fringe spacing 15.7080   2 pi hbar t2/(m d) = 15.7080
intensity at x = 0: 0.020264 = 4 x single-slit 0.005066
```

The dark fringes sit at `±πt₂/d = ±7.854`, and the centre is four times as bright as one path alone. In a real apparatus the particle also moves along the beam at some speed `v`. The time `t₂` then corresponds to a slit–screen distance `L = vt₂`, and the spacing `2πħt₂/(md)` becomes `λL/d` with the de Broglie wavelength `λ = 2πħ/(mv)`: the optics result (Exercise 8.7). The path integral adds the license to sum over every intermediate point instead of two.

#### Composing Gaussian Slices Exactly

For a quadratic Lagrangian, every intermediate integral in the time-sliced formula is a Fresnel integral, and it can be done in closed form. The module's `time_sliced_kernel` does exactly this. After the first `k` slices have been composed and their intermediate points integrated out, the partial kernel from `x_a` to the current endpoint `y` is still a Gaussian,

    pref · exp{(i/ħ)[a_t x_a² + c_t y² − 2b_t x_a y]}.

Multiplying by one more slice, `pref_s · exp{(i/ħ)[a_s y² + c_s z² − 2b_s y z]}`, collects in `y` the terms `(c_t + a_s)y² − 2(b_t x_a + b_s z)y`. With `A = c_t + a_s`, the Fresnel integral `∫e^{(i/ħ)(Ay² − 2By)}dy = √(iπħ/A) e^{−iB²/(ħA)}` gives a new Gaussian in `x_a` and `z`, with coefficients

    a_t ← a_t − b_t²/A,    c_t ← c_s − b_s²/A,    b_t ← b_t b_s/A.

That is the whole loop:

```python
pref_s = np.sqrt(mass / (2j * np.pi * hbar * eps))
a_t, b_t, c_t, pref = a_s, b_s, c_s, pref_s + 0j
for _ in range(n_slices - 1):
    a = c_t + a_s                                        # coefficient of y²
    pref = pref * pref_s * np.sqrt(1j * np.pi * hbar / (a + 0j))
    a_t, c_t, b_t = a_t - b_t**2 / a, c_s - b_s**2 / a, b_t * b_s / a
return complex(pref * np.exp(1j / hbar * (a_t * xa**2 + c_t * xb**2 - 2 * b_t * xa * xb)))
```

For the free particle the slice coefficients are `a_s = c_s = b_s = m/(2ε)`. The square root is NumPy's principal one, applied to the complex number `iπħ/A`. That choice is the convergence-factor prescription of Example 8.2: it gives `e^{+iπ/4}` when `A > 0` and `e^{−iπ/4}` when `A < 0`. Section 8.2.3 shows that this single detail carries the Maslov phase. No grid enters: the integral over all paths is done exactly, by algebra.

**Example 8.6** (Slicing the free particle: exact for every N). For `x_a = 0.3`, `x_b = −0.5`, `t = 1`:

```text
--- Example 8.6: Slicing the free particle: exact for every N
x_a = 0.3, x_b = -0.5, t = 1: K0 = +0.35651196 -0.17903678i
      N    K_N                         |K_N/K0 - 1|
      1    +0.35651196 -0.17903678i   below 1e-12
      2    +0.35651196 -0.17903678i   below 1e-12
      3    +0.35651196 -0.17903678i   below 1e-12
     10    +0.35651196 -0.17903678i   below 1e-12
    100    +0.35651196 -0.17903678i   below 1e-12
   1000    +0.35651196 -0.17903678i   below 1e-12
```

The sliced kernel is the free kernel for every `N`, as Exercise 8.1 predicts: for `V = 0` the limit `N → ∞` is reached at `N = 1`. `|K₀|² = 1/(2π)` at `t = 1`, and the phase of `K₀` is `−π/4 + (x_b − x_a)²/2 = −π/4 + 0.32`. The `−π/4` comes from `1/√i`, and `0.32` is the classical action of the straight path from 0.3 to −0.5 in unit time.

The oscillator, in Sub chapter 8.2, is the first case where slicing makes an error, and the exact composition measures it to twelve digits.

#### Exercises

**Exercise 8.7.** Show that the fringe spacing of Example 8.5, restored to units, is `2πħt₂/(md)`, and that it equals `λL/d`, where `L` is the distance from the slits to the screen and `λ` the de Broglie wavelength of a particle that covers `L` in time `t₂`.

<details><summary>Answer</summary>

The phase difference of the two terms is `(m/2ħt₂)[(x + d/2)² − (x − d/2)²] = mxd/(ħt₂)`. Successive dark fringes are separated by a change of `2π` in this phase: `Δx = 2πħt₂/(md)`. A particle covering `L` in `t₂` has `p = mL/t₂` and `λ = 2πħ/p = 2πħt₂/(mL)`. Then `λL/d = 2πħt₂/(md)`, the same. In Example 8.5, `2π · 5/2 = 15.708`.

</details>

**Exercise 8.8.** Do the `N = 2` composition of Exercise 8.1 numerically. Take `t₁ = t₂ = ½`, `x_a = 0.3`, `x_b = −0.5`, and integrate `K₀(x_b, ½; y)K₀(y, ½; x_a)e^{−δy²}` over `y` on `[−120, 120]` with spacing `5 × 10⁻⁴`, for `δ = 10⁻²` and `10⁻³`. How does the result approach `K₀(x_b, 1; x_a, 0)`?

<details><summary>Answer</summary>

The program finds `0.356026 − 0.179908i` with error `9.98 × 10⁻⁴` for `δ = 10⁻²`, and `0.356464 − 0.179124i` with error `9.98 × 10⁻⁵` for `δ = 10⁻³`, against `K₀ = 0.35651196 − 0.17903678i`. The error is proportional to `δ`. A brute-force grid needs this regulator because the integrand never decays; `time_sliced_kernel` needs none.

</details>

**Exercise 8.9.** Derive the update rule `a_t ← a_t − b_t²/A`, `c_t ← c_s − b_s²/A`, `b_t ← b_t b_s/A` from the Fresnel integral `∫e^{(i/ħ)(Ay² − 2By)}dy = √(iπħ/A)e^{−iB²/(ħA)}`.

<details><summary>Answer</summary>

The exponent of the product is `(i/ħ)[a_t x_a² + (c_t + a_s)y² + c_s z² − 2b_t x_a y − 2b_s y z]`. With `A = c_t + a_s` and `B = b_t x_a + b_s z`, the `y`-integral gives `√(iπħ/A)` times `exp{−(i/ħ)B²/A}`. Expanding `B² = b_t²x_a² + 2b_t b_s x_a z + b_s²z²` and adding the untouched terms gives the new Gaussian `(i/ħ)[(a_t − b_t²/A)x_a² + (c_s − b_s²/A)z² − 2(b_t b_s/A)x_a z]`, the stated rule.

</details>
