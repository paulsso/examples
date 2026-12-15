# Chapter 8 — Path Integrals in Quantum Mechanics

The earlier chapters did quantum mechanics with operators and states. Feynman (1948) found an equivalent formulation that looks nothing like it. To get the amplitude for a particle to go from `x_a` to `x_b`, add up one complex number for *every* path between them. Each path contributes a phase `e^{iS/ħ}`, where `S` is the classical action of that path, and every path counts with the same weight. Nothing selects the classical trajectory in advance. It emerges, as `ħ → 0`, because the paths near it add their phases in step while all others cancel. A car's navigation system makes a useful picture: it considers every route through the city before showing one.

The idea pays off in three ways. It turns the semiclassical physics of [Chapter 7](07-wkb.md) into a picture: the WKB `π/4` is the stationary phase of the sum over paths, and the Maslov phase is what happens when a family of paths focuses. It treats quadratic Lagrangians exactly, giving Mehler's oscillator kernel with its Van Vleck prefactor and its phase jumps. And a rotation to imaginary time turns the phases into positive Boltzmann weights. The path integral becomes statistical mechanics, and the partition function, the ground-state energy and density, and the tunneling splitting of a double well all come out of the power of a *transfer matrix*. This is lattice field theory in one dimension, the starting point of numerical work in a course in quantum field theory.

After this chapter you will be able to derive the time-sliced path integral, compose Gaussian slices exactly, compute the oscillator kernel and its Maslov phase, evaluate Euclidean path integrals as transfer matrices, apply stationary phase, and explain why the path integral needs care: its "measure" is not a measure, and its paths are so rough that the point at which a slice is evaluated can change the answer.

The units are model units, `ħ = m = 1`, and for the oscillator also `ω = 1`, so that times and inverse temperatures `β` are in `1/ω` and energies in `ħω`; one exercise uses SI. The module functions are `free_propagator`, `oscillator_classical_action`, `mehler_kernel`, `euclidean_oscillator_kernel`, `time_sliced_kernel`, `euclidean_transfer_matrix`, `transfer_matrix_spectrum` and `transfer_matrix_partition_function` in `aqm.py`, with the core's `grid`, `fd_hamiltonian` and `evolve`. The notebook `ch08-path-integrals.ipynb` draws the figures described here in words, and the program `book/examples/ch08.py` prints and checks every number quoted below.

## 8.1 From the Propagator to a Sum over Paths

The path integral is not a new postulate. It is the ordinary propagator, rewritten by cutting the time interval into short pieces and inserting complete sets of position states between them: first the propagator and its free form ([§8.1.1](#811-the-propagator-and-the-free-kernel)), then the slicing ([§8.1.2](#812-slicing-time)), then the sum over phases and its first exact evaluation ([§8.1.3](#813-every-path-contributes-a-phase)).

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

As the damping is removed, the phase creeps to exactly `±π/4` and the modulus to `√π`: an oscillating Gaussian integral contributes `e^{+iπ/4}` when its phase curves upward and `e^{−iπ/4}` when it curves downward. This `π/4` reappears in the free kernel, in the Maslov phase of [§8.2.3](#823-caustics-and-the-maslov-phase), in the stationary-phase rule of [§8.4.1](#841-the-classical-limit), and in the WKB connection formula of [§7.2.1](07-wkb.md#721-the-airy-bridge).

#### Exercises

**Exercise 8.1.** Verify the composition law for the free kernel: show that `∫K₀(x_b, t; y, s)K₀(y, s; x_a, 0) dy = K₀(x_b, t; x_a, 0)`.

<details><summary>Answer</summary>

Write `t₁ = s`, `t₂ = t − s`. The exponent `(im/2ħ)[(x_b − y)²/t₂ + (y − x_a)²/t₁]` has `y²` coefficient `(im/2ħ)(t/(t₁t₂))`. Its stationary point `y* = (t₂x_a + t₁x_b)/t` lies on the straight line from `x_a` to `x_b`, where the exponent is `im(x_b − x_a)²/(2ħt)`. The Fresnel integral over `y − y*` gives `√(iπ/a)` with `a = mt/(2ħt₁t₂)`, that is `√(2πiħt₁t₂/(mt))`. Multiplying by the two prefactors `√(m/(2πiħt₁))√(m/(2πiħt₂))` leaves `√(m/(2πiħt))`. The product is `K₀(x_b, t; x_a, 0)`. Example 8.6 confirms this numerically for up to 1000 slices.

</details>

**Exercise 8.2.** Using the width law of Example 8.1, find the width of the packet at `t = 5` and `t = 10`, and explain in terms of the kernel why a narrower initial packet spreads faster.

<details><summary>Answer</summary>

`σ(5) = √(1 + 6.25) = √7.25 = 2.6926` and `σ(10) = √26 = 5.0990`, as in the quantum mechanics book, §2.3.1. The narrower the packet, the fewer points send out the kernel's waves and the less these cancel away from the centre; in momentum language, the spread `ħ/(2σ₀)` is larger. For `t ≫ 2σ₀²` the width grows as `t/(2σ₀)`.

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

The straight line gives `½` for every `N`, and the wiggly polygon approaches its action from below with error ratio 4. For smooth paths the sliced action is a well-behaved approximation; [§8.4.2](#842-where-the-path-integral-fails) shows that the paths that dominate the path integral are not smooth.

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

The classical limit follows from the same picture. If neighbouring paths differ in action by `δS ≫ ħ`, their phases are unrelated and a bundle of them sums to nearly zero. Near a path with `δS = 0` to first order, neighbours share the same phase and add up. That condition is Hamilton's principle, so the surviving paths are the classical ones. Unlike the navigation system, the path integral does not pick its route by comparing scores: the route is singled out because the routes near it agree with each other. [§8.4.1](#841-the-classical-limit) makes this precise.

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

For the free particle the slice coefficients are `a_s = c_s = b_s = m/(2ε)`. The square root is NumPy's principal one, applied to the complex number `iπħ/A`. That choice is the convergence-factor prescription of Example 8.2: it gives `e^{+iπ/4}` when `A > 0` and `e^{−iπ/4}` when `A < 0`. [§8.2.3](#823-caustics-and-the-maslov-phase) shows that this single detail carries the Maslov phase. No grid enters: the integral over all paths is done exactly, by algebra.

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

The oscillator, in [§8.2](#82-quadratic-lagrangians-the-oscillator-exactly), is the first case where slicing makes an error, and the exact composition measures it to twelve digits.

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

## 8.2 Quadratic Lagrangians: the Oscillator Exactly

For a Lagrangian at most quadratic in `x` and `ẋ`, the path integral is exact, and its structure survives approximately for every Lagrangian: a classical phase `e^{iS_cl/ħ}` times a prefactor set by the fluctuations. The oscillator is worked out in the continuum ([§8.2.1](#821-the-classical-path-and-the-fluctuation-factor)), sliced ([§8.2.2](#822-slicing-the-oscillator)), and past its focal points ([§8.2.3](#823-caustics-and-the-maslov-phase)). Units are `ħ = m = ω = 1`.

### 8.2.1 The Classical Path and the Fluctuation Factor

The key step is a change of variables: measure every path from the classical one.

#### Expanding About the Classical Path

Let `x_cl(s)` be the classical path from `x_a` at `s = 0` to `x_b` at `s = t`, the solution of the equation of motion with those end points. Write any other path with the same end points as `x = x_cl + η`, where the fluctuation `η` vanishes at both ends. For `L = ½mẋ² − ½mω²x²` the action is

    S[x_cl + η] = S[x_cl] + ∫(mẋ_cl η̇ − mω² x_cl η) ds + ∫(½mη̇² − ½mω²η²) ds.

Integrate the middle term by parts. The boundary term `mẋ_cl η` vanishes because `η(0) = η(t) = 0`, and what remains is `−∫m(ẍ_cl + ω²x_cl)η ds`, which is zero because `x_cl` obeys the equation of motion. There is no linear term, and the last term does not know about `x_a` or `x_b`. Therefore

    K(x_b, t; x_a, 0) = A(t) e^{iS_cl(x_b, x_a; t)/ħ},     A(t) = ∫_{η(0)=η(t)=0} Dη e^{iS[η]/ħ}.

All the dependence on the end points sits in the classical action; the *fluctuation factor* `A(t)` depends on `t` only. A surveyor who measures heights from a reference road uses the same trick: the height of a point is the road's height plus the offset.

For the oscillator, `x_cl(s) = [x_a sin ω(t − s) + x_b sin ωs]/sin ωt`, and the action evaluates to

    S_cl = (mω/(2 sin ωt)) [(x_a² + x_b²) cos ωt − 2x_a x_b],

which `oscillator_classical_action` returns.

**Example 8.7** (The classical action and its stationarity). Take `x_a = 0`, `x_b = 1`, `t = 1`. The classical path is `x_cl(s) = sin s/sin 1`. Since `ẍ_cl = −x_cl`, integration by parts gives `S = ∫(ẋ²/2 − x²/2)ds = [xẋ/2]₀¹ = cos 1/(2 sin 1) = cot(1)/2`. The program checks this against the trapezoid rule along the path, and then adds the fluctuation `η = a sin(πs)`, for which the quadratic term is `a²∫(π² cos²πs − sin²πs)/2 ds = a²(π² − 1)/4`:

```text
--- Example 8.7: The classical action and its stationarity
oscillator (omega = 1), x_a = 0 at t = 0 to x_b = 1 at t = 1: x_cl(s) = sin s/sin 1
S_cl: closed form cot(1)/2 = 0.32104631   trapezoid along x_cl: 0.32104631
   a      S[x_cl + a sin(pi s)]    S_cl + a^2 (pi^2 - 1)/4
  -0.2   0.40974235               0.40974235
  -0.1   0.34322032               0.34322032
  +0.1   0.34322032               0.34322032
  +0.2   0.40974235               0.40974235
```

`S_cl = 0.32105`. The action is the same for `a` and `−a` and agrees with `S_cl + a²(π² − 1)/4` to eight digits: there is no term linear in `a`. For `t = 1` the kinetic part `π²` beats the potential part `1`, so the classical path is a minimum along this direction; after half a period it no longer is (Exercise 8.11).

#### Mehler's Kernel

The fluctuation factor can be found without doing the fluctuation integral, by requiring the kernel to satisfy the Schrödinger equation, or the composition law, or the limit `K → K₀` as `t → 0`. The result is **Mehler's kernel**,

    K(x_b, t; x_a, 0) = √(mω/(2πiħ sin ωt)) exp{(imω/(2ħ sin ωt))[(x_a² + x_b²) cos ωt − 2x_a x_b]}.

Mehler found it in 1866 as a generating function of Hermite polynomials. As `ω → 0`, `sin ωt → ωt` and `cos ωt → 1`, and the kernel becomes `K₀`. For `0 < ωt < π` the square root is unambiguous. [§8.2.3](#823-caustics-and-the-maslov-phase) deals with larger times.

The prefactor has a classical meaning. The mixed second derivative of the classical action is

    ∂²S_cl/∂x_a∂x_b = −mω/sin ωt,

and `|K|² = mω/(2πħ|sin ωt|) = |∂²S_cl/∂x_a∂x_b|/(2πħ)`, the **Van Vleck determinant** (Van Vleck 1928). [§8.4.1](#841-the-classical-limit) explains why it appears.

**Example 8.8** (Mehler's kernel solves the Schrödinger equation). At `x_a = 0.3`, `x_b = −0.5`, `t = 1`, the program evaluates `mehler_kernel`, checks by centred finite differences that it satisfies `i∂K/∂t = −½∂²K/∂x_b² + ½x_b²K`, and watches `K/K₀ → 1` as `t → 0`:

```text
--- Example 8.8: Mehler's kernel solves the Schrodinger equation
K(x_b = -0.5, 1; x_a = 0.3, 0) = +0.38208135 -0.20773251i,  |K|^2 = 0.18913896
|i dK/dt - (-K''/2 + x_b^2 K/2)| = 3.6e-08  (finite differences, steps 1e-4 and 1e-3)
   t       |K_Mehler/K_0 - 1|
  0.100   3.2767e-03
  0.050   1.5973e-03
  0.025   7.9341e-04
|K|^2 = 1/(2 pi sin 1) = 0.18913896
```

The residual `3.6 × 10⁻⁸` is the size of the finite-difference errors: Mehler's kernel solves the equation. It approaches the free kernel, hence a delta function, as `t → 0`, with a deviation of order `t` (mostly the phase `−t(x_a² + x_a x_b + x_b²)/6` of the potential along the short path). `|K|² = 1/(2π sin 1) = 0.18914`.

Both kernels are Gaussians in `x_b` of constant modulus that start as delta functions. The free modulus `1/√(2πt)` only decreases, since free paths fan out forever; the oscillator's `1/√(2π|sin t|)` falls and rises again, as the restoring force bends the fan of paths back together.

#### Exercises

**Exercise 8.10.** Derive `S_cl` for the oscillator from `x_cl(s) = [x_a sin ω(t − s) + x_b sin ωs]/sin ωt`, and check that it tends to the free action `m(x_b − x_a)²/(2t)` as `ω → 0`.

<details><summary>Answer</summary>

Integrate by parts: `S = ∫(½mẋ² − ½mω²x²)ds = [½mxẋ]₀ᵗ − ½m∫x(ẍ + ω²x)ds = ½m[x_bẋ(t) − x_aẋ(0)]`. From the path, `ẋ(0) = ω(x_b − x_a cos ωt)/sin ωt` and `ẋ(t) = ω(x_b cos ωt − x_a)/sin ωt`. Then `S = (mω/(2 sin ωt))[(x_a² + x_b²) cos ωt − 2x_a x_b]`. As `ω → 0`, `sin ωt ≈ ωt` and `cos ωt ≈ 1 − ω²t²/2`, so `S → m(x_a − x_b)²/(2t)`.

</details>

**Exercise 8.11.** For `t = 4 > π`, evaluate the quadratic part of the action for the fluctuation `η = a sin(πs/t)`. What does its sign say about the classical path?

<details><summary>Answer</summary>

`S[η] = (a²/2)∫₀ᵗ[(π/t)² cos²(πs/t) − sin²(πs/t)]ds = (a²t/4)[(π/t)² − 1]`. At `t = 4` this is `(π²/16 − 1)a² = −0.3831a²`. It is negative: along this direction the classical path is a *maximum* of the action, not a minimum. Past `t = π` one direction turns negative, past `2π` a second (Exercise 8.16).

</details>

**Exercise 8.12.** Explain why the fluctuation factor `A(t)` is independent of `x_a` and `x_b` for a quadratic Lagrangian but not for `V = x⁴`.

<details><summary>Answer</summary>

For a quadratic Lagrangian `S[x_cl + η]` stops at second order, with constant coefficients of `η̇²` and `η²`. For `V = x⁴` the expansion has the terms `6x_cl²η²`, `4x_clη³` and `η⁴`. The quadratic term then depends on the end points, and the higher terms make the integral non-Gaussian. The semiclassical approximation of [§8.4.1](#841-the-classical-limit) keeps only the quadratic term.

</details>

### 8.2.2 Slicing the Oscillator

What does the sliced path integral give for finite `N`?

#### An O(ε²) Error

For `V = ½mω²x²` the slice exponent is quadratic, so `time_sliced_kernel` composes the slices exactly, now with `a_s = c_s = m/(2ε) − εmω²/4` and `b_s = m/(2ε)`. The only error left is the one made by the symmetric split itself.

**Example 8.9** (Slicing the oscillator: an O(eps^2) error). At `x_a = 0.3`, `x_b = −0.5`, `t = 1`, the program compares the sliced kernel with Mehler's, and with the Mehler kernel of a "lattice oscillator" explained in the next topic:

```text
--- Example 8.9: Slicing the oscillator: an O(eps^2) error
oscillator, omega = 1, t = 1: Mehler K = +0.38208135 -0.20773251i
     N    |K_N - K_Mehler|    ratio    |K_N - K_lattice|
    10    3.9708e-04                 below 1e-12
    20    9.9232e-05        4.0015   below 1e-12
    40    2.4806e-05        4.0004   below 1e-12
    80    6.2012e-06        4.0001   below 1e-12
   160    1.5503e-06        4.0000   below 1e-12
Richardson (4 K_160 - K_80)/3 = +0.38208135 -0.20773251i,  |error| 2.0e-11
```

Each doubling of `N` divides the error by 4.000: the global `O(ε²)` of Example 8.3, now as the convergence law of a path integral. Richardson extrapolation (the computational-physics book, §1.3.2) removes it: `(4K₁₆₀ − K₈₀)/3` matches Mehler to `2 × 10⁻¹¹`.

#### The Lattice Oscillator Behind the Slices

The last column of Example 8.9 says something stronger than convergence: at every `N`, the sliced kernel is *exactly* a Mehler kernel, with a slightly different frequency `ω̃` and mass `M`. The reason is that one slice already has the Mehler form. Its exponent is

    (i/ħ)[(m/(2ε) − εmω²/4)(x² + y²) − (m/ε)xy],

and Mehler's kernel for time `ε`, frequency `ω̃` and mass `M` has the exponent `(iMω̃/(2ħ sin ω̃ε))[(x² + y²) cos ω̃ε − 2xy]`. Matching the `xy` terms gives `Mω̃/sin ω̃ε = m/ε`, and matching the `x² + y²` terms then gives

    cos ω̃ε = 1 − ω²ε²/2,     M = m sin(ω̃ε)/(ω̃ε).

The prefactors agree as well: `Mω̃/sin ω̃ε = m/ε`. So one slice is the exact propagator of a slightly different oscillator for time `ε`. Mehler kernels compose exactly, so `N` slices give the exact propagator of that oscillator for time `Nε = t`:

    K_N = K_Mehler(ω̃, M; t).

The sliced path integral is the exact answer for a neighbouring oscillator. Expanding `arccos(1 − u²/2) = u + u³/24 + …` gives `ω̃ = ω(1 + ω²ε²/24 + …)`, and `M = m(1 − ω²ε²/6 + …)`. The error of the path integral is the difference between two Mehler kernels whose parameters differ by `O(ε²)`.

This is the shadow Hamiltonian of a symplectic integrator again: the method solves a nearby problem exactly, as a flat map is an exact picture of a slightly distorted Earth.

**Example 8.10** (The lattice oscillator behind the slices). The program prints `ω̃ − 1` and `M − 1` against their leading terms, and then predicts the error constant of Example 8.9 from them: `K_N − K ≈ ε²(∂K/∂ω/24 − ∂K/∂m/6)`, with the derivatives of `mehler_kernel` by finite differences:

```text
--- Example 8.10: The lattice oscillator behind the slices
   N    omega~ - 1     eps^2/24       M - 1          -eps^2/6
   10   4.171361e-04   4.166667e-04   -1.667223e-03   -1.666667e-03
   20   1.041960e-04   1.041667e-04   -4.167014e-04   -4.166667e-04
   40   2.604350e-05   2.604167e-05   -1.041688e-04   -1.041667e-04
predicted K_N - K = eps^2 (dK/domega/24 - dK/dm/6) = eps^2 (-0.039523 -0.003609i)
measured (K_160 - K) N^2                           =       (-0.039523 -0.003609i)
|coefficient| = 0.039688  -> |K_N - K| ~ 0.0397/N^2
```

The two shifts predict the complex error constant to all six printed digits: `|K_N − K| ≈ 0.0397/N²`, which explains Example 8.9.

#### Exercises

**Exercise 8.13.** Derive `ω̃ = ω(1 + ω²ε²/24 + …)` and `M = m(1 − ω²ε²/6 + …)` from `cos ω̃ε = 1 − ω²ε²/2`.

<details><summary>Answer</summary>

Write `u = ωε` and `θ = ω̃ε`, so `cos θ = 1 − u²/2`. Then `2 sin²(θ/2) = u²/2`, so `θ = 2 arcsin(u/2) = u + u³/24 + …`, and `ω̃ = ω(1 + u²/24 + …)`. Next `sin θ = √(1 − cos²θ) = u√(1 − u²/4)`, so `M = m sin θ/θ = m√(1 − u²/4)/(1 + u²/24 + …) = m(1 − u²/8 − u²/24 + …) = m(1 − u²/6 + …)`. Example 8.10 shows both.

</details>

**Exercise 8.14.** Predict `|K_N − K|` at `N = 320` from Example 8.9, then check with `time_sliced_kernel`.

<details><summary>Answer</summary>

The error is `0.0397/N²`, or one quarter of the `N = 160` value: `1.5503 × 10⁻⁶/4 = 3.8758 × 10⁻⁷`. The program finds `3.8757 × 10⁻⁷`.

</details>

### 8.2.3 Caustics and the Maslov Phase

Mehler's prefactor `1/√(sin ωt)` diverges at `ωt = π` and needs a branch beyond it.

#### Half a Period Is a Parity Flip

Every classical oscillator returns to the mirror image of its starting point after half a period, whatever its initial velocity: `x(π/ω) = −x(0)`. All the classical paths that leave `x_a` meet again at `−x_a`. A point where a family of trajectories from one source refocuses is a **focal point**, and the envelope of such a family is a **caustic**, the bright curve inside a coffee cup where reflected light rays crowd together.

Quantum mechanics shows the same focusing exactly. In the energy basis `e^{−iHt/ħ}` multiplies `|n⟩` by `e^{−iω t(n+½)}`. At `ωt = π` this is `e^{−iπ(n+½)} = −i(−1)ⁿ`, and `(−1)ⁿ` is the parity of `|n⟩`. Therefore

    e^{−iHπ/ω} = −iP,     ψ(x, π/ω) = −iψ(−x),

for *every* initial state, with the parity `P` of [§2.2.2](02-time-reversal.md#222-parity). The kernel at that instant is `−iδ(x_b + x_a)`: the oscillator acts as a lens, forming a perfect inverted image.

**Example 8.11** (Half a period is a parity flip). The program evolves an arbitrary lopsided packet `e^{−(x−2)²}(1 + 0.3x)` on an 800-point grid of `[−10, 10]` with the core's `evolve`, for `t = π`, and compares with `−iψ(−x)`:

```text
--- Example 8.11: Half a period is a parity flip
grid: 800 points on [-10, 10], h = 0.02497; packet exp(-(x - 2)^2)(1 + 0.3 x)
|<-i psi(-x)|psi(pi)>| = 1.00000   phase of <psi(-x)|psi(pi)> = -0.4996 pi
grid levels E_0..E_3: 0.499981, 1.499903, 2.499747, 3.499513
exp(-i pi (n + 1/2)), n = 0..5: -i, +i, -i, +i, -i, +i
```

The overlap is 1 to five digits and the phase is `−0.4996π`. The residue is the grid: its levels lie slightly below `n + ½` (the quantum mechanics book, §5.4.1).

#### The Phase Past Each Focal Point

For `π < ωt < 2π`, `sin ωt < 0`, and the prefactor needs a branch of the square root. The answer, which the time-sliced integral supplies, is

    K = √(mω/(2πħ|sin ωt|)) e^{−iπ/4 − iπν/2} e^{iS_cl/ħ},     ν = ⌊ωt/π⌋,

where `ν` is the number of focal points the classical paths have passed, the **Maslov index**. Each focal point costs a phase of `−π/2`. This is what `mehler_kernel` implements. In the WKB analysis of [§7.2.2](07-wkb.md#722-the-quantization-rule) each smooth turning point contributes the same `−π/2`, and the two of a period give the `½` in the Bohr–Sommerfeld rule `(n + ½)h`.

In `time_sliced_kernel` each Fresnel integral contributes `√(iπħ/A)` with the principal root. As `t` grows past `π/ω`, one coefficient `A` in the chain changes sign, and the root switches from `e^{+iπ/4}√(π/|A|)` to `e^{−iπ/4}√(π/|A|)`, a jump of exactly `−π/2`, precisely as in Example 8.2. Exercise 8.16 counts these sign changes.

**Example 8.12** (The Maslov phase past each focal point). The program computes the phase of `K_N e^{−iS_cl}` for `N = 400` slices at six times and compares with `−¼ − ν/2` (in units of `π`):

```text
--- Example 8.12: The Maslov phase past each focal point
   t     nu   arg(K_N e^{-iS_cl})/pi (N = 400)   Mehler -1/4 - nu/2   |K_N - K|
  1.0    0    -0.25000                         -0.25              2.5e-07
  3.0    0    -0.25000                         -0.25              2.4e-05
  3.3    1    -0.75000                         -0.75              3.5e-05
  4.0    1    -0.75000                         -0.75              6.2e-06
  5.0    1    -0.75000                         -0.75              2.5e-06
  7.0    2    -1.25002                         -1.25              5.1e-05
```

The sliced product steps from `−π/4` to `−3π/4` between `t = 3` and `t = 3.3`, across `π`, and to `−5π/4` across `2π`, by itself. At `t = 4` it agrees with the `ν = 1` Mehler kernel to `6.2 × 10⁻⁶`. The errors are larger next to the caustics, where `|K|` is large.

#### Exercises

**Exercise 8.15.** Show that the oscillator kernel at `ωt = 2π` is `−δ(x_b − x_a)`. Why is the overall sign physical?

<details><summary>Answer</summary>

`e^{−iH·2π/ω}|n⟩ = e^{−2πi(n+½)}|n⟩ = −|n⟩` for every `n`, so `U = −1` and `K = −δ(x_b − x_a)`. As a global phase the sign is unobservable, but in an interferometer whose other arm does not oscillate the `−1` (two Maslov phases of `−π/2`) shifts the fringes by half a spacing. A spin-½ particle shows the same sign after a rotation by `2π` (Example 2.5 in [§2.1.2](02-time-reversal.md#212-generators-translations-and-rotations)).

</details>

**Exercise 8.16.** The sliced action of the oscillator with fixed ends is a quadratic form in `x₁, …, x_{N−1}`. Show that its Hessian is `(1/ε)tridiag(−1, 2, −1) − ε·1`, and count its negative eigenvalues at `t = 1, 4, 7` with `N = 400`.

<details><summary>Answer</summary>

Each interior point appears in two kinetic terms, giving `2/ε` on the diagonal and `−1/ε` beside it, and in two potential terms of weight `ε/2`, giving `−ε` on the diagonal. The eigenvalues are `(2/ε)(1 − cos(kπ/N)) − ε`, negative when `kπ/N < ω̃ε`, that is, for `k < ω̃t/π`. The program counts 0, 1 and 2 at `t = 1, 4, 7`, equal to `ν`. Each negative direction gives its Fresnel integral `e^{−iπ/4}` instead of `e^{+iπ/4}`: the Maslov index is the Morse index, the number of ways in which the classical path fails to be a minimum.

</details>

## 8.3 Imaginary Time and Statistical Mechanics

Sums of phases cancel, and a computer must resolve every oscillation. Replace `t` by `−iτ` and every phase becomes a positive weight, so that the path integral becomes a Boltzmann sum over the configurations of a chain. This sub chapter makes the rotation ([§8.3.1](#831-rotating-to-imaginary-time)), builds the transfer matrix ([§8.3.2](#832-the-transfer-matrix)), and extracts ground states and tunneling splittings ([§8.3.3](#833-ground-states-and-tunneling-from-long-imaginary-times)). Units are `ħ = m = ω = 1`, with `k_B = 1`, so `β = 1/T`.

### 8.3.1 Rotating to Imaginary Time

#### The Euclidean Action

Put `t = −iτ` with `τ` real. The evolution operator becomes `e^{−Hτ/ħ}`, a real, positive operator that damps each energy component by `e^{−E_nτ/ħ}` instead of turning its phase. In the action, `dt = −i dτ` and `ẋ = i dx/dτ`, so

    iS/ħ = (i/ħ)∫(½mẋ² − V)dt  →  −(1/ħ)∫(½m(dx/dτ)² + V)dτ = −S_E/ħ.

The **Euclidean action** `S_E` has kinetic and potential terms of the *same* sign. For `V ≥ 0` it is positive, so the weight `e^{−S_E/ħ}` lies between 0 and 1 and favours smooth paths where `V` is small. "Euclidean" refers to the metric: `t → −iτ` (a Wick rotation) turns the Minkowski interval into a Euclidean one.

The free Euclidean slice `√(m/(2πħε)) e^{−m(Δx)²/(2ħε)}` is the transition density of a random walk with step variance `ħε/m`, so the Euclidean free path integral is Brownian motion, and with a potential it is Brownian motion with a killing rate `V/ħ`. That the imaginary-time Schrödinger equation, a heat equation with a sink, is solved by an average over Brownian paths is the **Feynman–Kac formula** (Kac 1949).

The two forms compare as follows:

| | Real time | Imaginary time |
|---|---|---|
| operator | `e^{−iHt/ħ}`, unitary | `e^{−Hτ/ħ}`, positive |
| path weight | `e^{iS/ħ}`, modulus 1 | `e^{−S_E/ħ}`, between 0 and 1 |
| free slice | Fresnel, oscillating | Gaussian, a random-walk step |
| what it computes | dynamics, interference | ground state, thermodynamics |
| mathematical status | limit of slices only | a true (Wiener) integral |

**Example 8.13** (The Euclidean kernel as a sum over levels). The oscillator's Euclidean kernel is Mehler's with `sin → sinh` and `cos → cosh`, as `euclidean_oscillator_kernel` returns. Inserting energy eigenstates, it must equal `Σ_n e^{−τ(n+½)}ψ_n(x_b)ψ_n(x_a)`. The program sums the levels `n = 0, …, 80`, with Hermite functions from their three-term recurrence, and checks that the kernel is positive on a `241 × 241` grid:

```text
--- Example 8.13: The Euclidean kernel as a sum over levels
  tau    x_b    x_a    closed form K_E      sum n = 0..80        all positive
  0.5   -0.5   +0.3   0.2868618141         0.2868618141         yes
  0.5   +0.0   +0.0   0.5526516684         0.5526516684
  3.0   -0.5   +0.3   0.1046700630         0.1046700630         yes
  3.0   +0.0   +0.0   0.1260440250         0.1260440250
tau = 3, x = 0: K_E = 0.126044; ground-state term e^(-3/2) psi_0(0)^2 = 0.125888
```

The closed form and the spectral sum agree to ten digits. At `τ = 3` the ground-state term alone gives 99.9% of `K_E(0, 0)`, since the excited terms are suppressed by `e^{−2τ}` or more. Long imaginary time filters out everything but the ground state.

#### The Partition Function from Closed Paths

Set `τ = βħ` and close the paths, `x(0) = x(βħ)`, by integrating the diagonal of the kernel. The result is the partition function of statistical mechanics:

    Z(β) = Tr e^{−βH} = ∫ K_E(x, x; βħ) dx = ∮ Dx e^{−S_E/ħ} = Σ_n e^{−βE_n}.

A quantum particle at temperature `T` is a closed loop of imaginary-time length `βħ`, a "ring polymer" of beads tied by springs. At high temperature the ring is short and shrinks to a point: the particle is classical. At low temperature it is long and floppy and explores the ground-state wave function. For the oscillator, `Z = Σe^{−β(n+½)} = 1/(2 sinh(β/2))`, and the mean energy is `⟨E⟩ = −∂ ln Z/∂β = ½ coth(β/2)`.

**Example 8.14** (The partition function from closed paths). At `β = 2`, the program computes `Z` three ways: the closed form, the sum over levels, and the trace of the Euclidean kernel by quadrature. It then differentiates `ln Z` numerically:

```text
--- Example 8.14: The partition function from closed paths
beta = 2 (hbar omega = 1):
  Z = 1/(2 sinh 1) = 0.42545906   sum of e^(-beta E_n) = 0.42545906   integral of K_E(x, x; beta) dx = 0.42545906
  <E> = coth(1)/2 = 0.65651764   -d ln Z/d beta (finite difference) = 0.65651764
  <E> = 1/2 + 1/(e^beta - 1) = 0.5 + 0.15651764: zero point plus Bose occupation
```

`Z = 0.42546` and `⟨E⟩ = 0.65652`. The last line is the zero-point energy plus Planck's occupation `1/(e^β − 1)` (the quantum mechanics book, §1.1.2), recovered from closed loops.

#### Exercises

**Exercise 8.17.** Show that `Z → 1/β` (with `ħω = 1`) at high temperature, the classical partition function `∫dx dp e^{−βH}/(2πħ)`, and find the first quantum correction. Evaluate at `β = 0.1`.

<details><summary>Answer</summary>

`2 sinh(β/2) = β(1 + β²/24 + …)`, so `Z = (1/β)(1 − β²/24 + …)`. Classically, `∫dx dp e^{−β(p² + x²)/2}/(2π) = (2π/β)/(2π) = 1/β`. At `β = 0.1`: `Z = 9.99583`, against `10(1 − 0.01/24) = 9.99583`.

</details>

**Exercise 8.18.** Why `t = −iτ` and not `t = +iτ`?

<details><summary>Answer</summary>

`H` is bounded below but not above, so only `e^{−Hτ/ħ}` is bounded for `τ > 0`; in the path integral the same choice gives the weight `e^{−S_E/ħ}` with `S_E` bounded below, and the integrals converge. The opposite rotation gives `e^{+S_E/ħ}`, and every integral diverges. The damping `δ` of Example 8.2 is an infinitesimal step of the same rotation.

</details>

### 8.3.2 The Transfer Matrix

#### One Slice as a Matrix

On a grid of points `x_i` with spacing `h`, one Euclidean slice of length `Δτ` is a matrix:

    T_ij = h √(m/(2πħΔτ)) exp{−[m(x_i − x_j)²/(2Δτ) + Δτ(V(x_i) + V(x_j))/2]/ħ}.

The sliced path integral over closed paths is then a trace, `Z ≈ Tr Tᴺ` with `NΔτ = βħ`. This is the method of Creutz and Freedman (1981). `T` is real, symmetric and positive, so it has real eigenvalues `λ_0 > λ_1 > …`, and

    Z = Σ_n λ_nᴺ,     E_n(Δτ) = −(ħ/Δτ) ln λ_n.

The name comes from the Ising model, whose partition function the computational-physics book, §10.1.2 (Exercise 10.5), writes as the trace of a power of a row-to-row transfer matrix. Here the rows are time slices and the spins are positions: a quantum particle is a classical chain in one more dimension. The module builds `T` from the formula:

```python
kin = mass * (x[:, None] - x[None, :]) ** 2 / (2 * dtau)
return h * np.sqrt(mass / (2 * np.pi * hbar * dtau)) * np.exp(
    -(kin + dtau * (v[:, None] + v[None, :]) / 2) / hbar)
```

and `transfer_matrix_spectrum` diagonalizes it on 301 points of `[−8, 8]`.

**Example 8.15** (E_0 from the transfer matrix). For the oscillator, the lowest eigenvalue gives `E₀(Δτ)`, compared here with a closed form derived in the next topic:

```text
--- Example 8.15: E_0 from the transfer matrix
Euclidean transfer matrix, V = x^2/2, grid 301 points on [-8, 8]:
   dtau    E_0 = -ln(lambda_0)/dtau   arccosh(1 + dtau^2/2)/(2 dtau)   E_0 - 1/2    ratio
   0.40   0.4967252759               0.4967252759                   -3.2747e-03
   0.20   0.4991703945               0.4991703945                   -8.2961e-04   3.9473
   0.10   0.4997919007               0.4997919007                   -2.0810e-04   3.9866
   0.05   0.4999479313               0.4999479313                   -5.2069e-05   3.9966
```

The transfer matrix gives `E₀` to ten digits of the closed form, and `E₀ − ½` falls by 4 per halving of `Δτ`: at `Δτ = 0.05` it is `−5.2069 × 10⁻⁵`, against `−Δτ²/48 = −5.2083 × 10⁻⁵`. The grid adds no visible error, since the rectangle rule is spectrally accurate for the smooth Gaussian kernel; in real time it would have to resolve oscillations of wavelength `2πħε/(m|Δx|)`.

#### The Lattice Oscillator in Imaginary Time

The closed form comes from the same argument as [§8.2.2](#822-slicing-the-oscillator). One Euclidean slice of the oscillator has the exponent `−[(1/(2Δτ) + Δτ/4)(x² + y²) − xy/Δτ]`, and the Euclidean Mehler kernel of a lattice oscillator has `−Mω̃[(x² + y²) cosh ω̃Δτ − 2xy]/(2 sinh ω̃Δτ)`. Matching gives

    cosh(ω̃Δτ) = 1 + ω²Δτ²/2,     M = m sinh(ω̃Δτ)/(ω̃Δτ).

So `T` *is* the Euclidean propagator of an oscillator of frequency `ω̃`, and its eigenvalues are exactly `e^{−(n+½)ω̃Δτ}`. Every level of the lattice is `E_n(Δτ) = (n + ½)ħω̃`, and

    E₀(Δτ) = (ħ/(2Δτ)) arccosh(1 + ω²Δτ²/2) = ħω/2 − ħω³Δτ²/48 + O(Δτ⁴).

In imaginary time the lattice frequency is *lower* than `ω` (`ω̃ = ω(1 − ω²Δτ²/24 + …)`); in real time it was higher. Both follow from one formula, `cos → cosh` under the rotation.

**Example 8.16** (The whole lattice ladder at a coarse step). At `Δτ = 0.5` the corrections are large enough to see in every level:

```text
--- Example 8.16: The whole lattice ladder at a coarse step
dtau = 0.5: omega~ = arccosh(1.125)/0.5 = 0.98986585
   n    E_n (transfer matrix)   (n + 1/2) omega~   n + 1/2
   0    0.49493292              0.49493292         0.5
   1    1.48479877              1.48479877         1.5
   2    2.47466462              2.47466462         2.5
   3    3.46453046              3.46453046         3.5
E_0 = 0.49493;  1/2 - dtau^2/48 = 0.494792;  with + 3 dtau^4/1280: 0.494938
spacing E_1 - E_0 = 0.989866: even, but below 1
```

`E₀(0.5) = arccosh(1.125) = 0.49493`, against `0.494792` from the `Δτ²` term; the `Δτ⁴` term is visible (Exercise 8.20). The ladder is perfectly even, with spacing `ω̃ = 0.98987`: an exact oscillator of a slightly wrong frequency.

#### Exercises

**Exercise 8.19.** The 301-point grid has `h = 0.053`. The course's first version of `transfer_matrix_spectrum` accepted any `Δτ`; the program keeps a copy. Run it at `Δτ = 0.001`. What goes wrong, and why?

<details><summary>Answer</summary>

The first version finds `E₀ = −1.27` instead of `0.5000`. The Gaussian `e^{−(x_i − x_j)²/(2Δτ)}` has width `√Δτ = 0.032`, smaller than `h`, so the rectangle rule no longer integrates it: its relative error is of order `e^{−2π²Δτ/h²} ≈ 9 × 10⁻⁴`, and dividing `ln λ` by the tiny `Δτ` amplifies that into an `O(1)` error in the energy. The rule of thumb is `h ≲ √Δτ/2`: refining in time requires refining in space. The module's `transfer_matrix_spectrum` now raises a `ValueError` when `√(ħΔτ/m)` falls below `h`.

</details>

**Exercise 8.20.** Find the `Δτ⁴` term of `E₀(Δτ)` and evaluate the expansion at `Δτ = 0.5`.

<details><summary>Answer</summary>

`cosh 2a = 1 + 2 sinh²a`, so `arccosh(1 + u²/2) = 2 asinh(u/2) = u − u³/24 + 3u⁵/640 − …`, using `asinh z = z − z³/6 + 3z⁵/40`. Dividing by `2u`: `E₀ = ½ − u²/48 + 3u⁴/1280 − …`. At `u = 0.5`: `0.5 − 0.0052083 + 0.0001465 = 0.494938`, within `5 × 10⁻⁶` of the exact `0.494933`.

</details>

### 8.3.3 Ground States and Tunneling from Long Imaginary Times

#### E₀ from the Partition Function

As `β → ∞`, `Z = e^{−βE₀}(1 + e^{−β(E₁−E₀)} + …)`, so

    E₀ = −lim_{β→∞} (1/β) ln Z.

The free energy per `β` tends to the ground-state energy, with a correction that decays as the Boltzmann factor of the gap. For the oscillator, `−ln Z/β = ½ + ln(1 − e^{−β})/β` exactly.

**Example 8.17** (E_0 from the partition function). The program computes `Z = Tr Tᴺ` with `transfer_matrix_partition_function` at `Δτ = 0.025`:

```text
--- Example 8.17: E_0 from the partition function
   beta   N    Z = Tr T^N (dtau = 0.025)   exact Z          -ln(Tr T^N)/beta   exact -ln Z/beta
    1.0   40    9.59544410e-01             9.59517376e-01   0.041297           0.041325
    2.0   80    4.25473611e-01             4.25459064e-01   0.427276           0.427293
    5.0  200    8.26472881e-02             8.26418349e-02   0.498635           0.498648
   10.0  400    6.73913037e-03             6.73825292e-03   0.499982           0.499995
   20.0  800    4.54117535e-05             4.53999299e-05   0.499987           0.500000
beta = 2, dtau = 0.01: Tr T^200 = 0.4254614 = lattice 1/(2 sinh(beta omega~/2)) = 0.4254614; Z = 0.4254591
```

The free energy approaches `½` as the excited states freeze out; at `β = 20` the transfer matrix gives the lattice `E₀(0.025) = ½ − 0.025²/48 = 0.499987`. At `β = 2` with 200 slices, `Tr T²⁰⁰ = 0.4254614` is exactly the lattice oscillator's `1/(2 sinh(βω̃/2))`, and differs from `Z = 0.4254591` by `O(Δτ²)`.

#### The Ground-State Density

The diagonal of the Euclidean kernel, divided by `Z`, is the probability density of finding the particle at `x` in thermal equilibrium:

    K_E(x, x; βħ)/Z = Σ_n e^{−βE_n}|ψ_n(x)|² / Σ_n e^{−βE_n}  →  |ψ₀(x)|²   as β → ∞.

In path language, it is the fraction of closed loops that pass through `x`. For the oscillator at `x = 0`, `K_E(0, 0; β) = 1/√(2π sinh β)`, and the ratio is `√(tanh(β/2)/π)`, which tends to `1/√π`.

**Example 8.18** (The ground-state density from closed paths). The program forms `Tᴺ` from the eigenvectors of `T` at `Δτ = 0.025`, reads its middle diagonal element, and compares with the closed form and with the classical Boltzmann density `√(β/2π)e^{−βx²/2}` at `x = 0`:

```text
--- Example 8.18: The ground-state density from closed paths
  beta   K_E(0,0)/Z closed form   transfer matrix (dtau = 0.025)   classical sqrt(beta/(2 pi))
   0.5   0.279213                 0.279221                         0.282095
   2.0   0.492365                 0.492380                         0.564190
  10.0   0.564164                 0.564186                         1.261566
beta -> infinity: |psi_0(0)|^2 = 1/sqrt(pi) = 0.564190
```

At `β = 10` the density is `0.564164` in closed form and `0.564186` from the transfer matrix, close to `1/√π = 0.564190`. At high temperature quantum and classical agree to 1%. At low temperature the classical density sharpens without limit, while the quantum one stops at `1/√π`: the loop cannot shrink below the zero-point size.

#### Tunneling as an Imaginary-Time Path

In the double well `V = (x² − a²)²/(8a²)` of [§7.4.3](07-wkb.md#743-tunneling-splitting-in-a-double-well) (minima at `±a`, curvature 1 there, barrier `a²/8`), the two lowest levels are split by tunneling. In imaginary time the potential enters `S_E` with a plus sign, so the stationary paths of `S_E` are classical motions in the *inverted* potential `−V`. In `−V` the minima become hilltops, and there is a path that leaves one hilltop at `τ = −∞` and arrives at the other at `τ = +∞`, with zero Euclidean energy, `½(dx/dτ)² = V`. For this potential it is the **instanton** or kink `x(τ) = a tanh(τ/2)`, and its action is

    S₀ = ∫(½ẋ² + V)dτ = ∫√(2V) dx = 2a²/3.

The splitting is proportional to `e^{−S₀/ħ}`. The dilute-instanton result quoted there is `ΔE = (4a/√π)e^{−2a²/3}[1 − 71/(72S₀) + …]`. The transfer matrix gives the splitting directly as `E₁ − E₀ = −ln(λ₁/λ₀)/Δτ`, with no assumption about the path.

**Example 8.19** (Tunneling as an imaginary-time path). For `a = 3`, the program integrates the kink's action, diagonalizes the transfer matrix (`Δτ = 0.05`, 401 points on `[−10, 10]`), and compares with `grid_energies` and the instanton formula:

```text
--- Example 8.19: Tunneling as an imaginary-time path
double well V = (x^2 - a^2)^2/(8 a^2), a = 3: kink x(tau) = a tanh(tau/2)
Euclidean action of the kink: 6.00000000   S_0 = 2a^2/3 = 6.00000000
splitting E_1 - E_0: transfer matrix (dtau = 0.05) 0.013544   grid 0.013546
instanton (4a/sqrt pi) e^(-2a^2/3) = 0.016782;  with (1 - 71/(72 S_0)): 0.014024
E_0: transfer matrix 0.460339   grid (Richardson) 0.460383
```

The kink's action is `S₀ = 6`. The transfer matrix finds the splitting `0.013544`, against `0.013546` on a Richardson-extrapolated grid (the unextrapolated grid of Example 7.23 gives `E₀ = 0.460381`). The leading instanton formula is 24% high at this modest barrier, and its correction brings it within 4%; the transfer matrix contains every path and needs no such series.

#### Exercises

**Exercise 8.21.** Use `transfer_matrix_spectrum` for `H = p²/2 + x⁴` (`length=10.0`, `n_points=401`) at `Δτ = 0.02` and `0.01`, and Richardson-extrapolate. Compare with `grid_energies`.

<details><summary>Answer</summary>

The program finds `E₀ = 0.667916` and `0.667969`, and `(4 × 0.667969 − 0.667916)/3 ≈ 0.667986`, equal to the grid value `0.667986`. Scaling `x = 2^{−1/6}y` turns `p²/2 + x⁴` into `2^{−2/3}(p_y² + y⁴)`, and the known ground energy `1.0603621` of `p² + y⁴` gives `2^{−2/3} × 1.0603621 = 0.667986`.

</details>

**Exercise 8.22.** Estimate the oscillator's gap `E₁ − E₀` from the partition function alone at `β = 10`.

<details><summary>Answer</summary>

`Z e^{βE₀} − 1 = e^{−βΔ} + e^{−2βΔ} + … ≈ e^{−βΔ}`, so `Δ ≈ −ln(Z e^{β/2} − 1)/β`. With `Z = 1/(2 sinh 5)` this gives `0.999995`; the small deficit is the `e^{−2βΔ}` term. Path-integral Monte Carlo codes extract gaps this way.

</details>

## 8.4 Stationary Phase and the Limits of the Path Integral

Two questions remain. How does classical mechanics come out of a sum over all paths, and with what corrections ([§8.4.1](#841-the-classical-limit))? And what, mathematically, is that sum, given that its paths are wild and its "measure" does not exist ([§8.4.2](#842-where-the-path-integral-fails))?

### 8.4.1 The Classical Limit

#### Stationary Phase

For large `λ`, in `I(λ) = ∫ g(x) e^{iλf(x)} dx` the contributions cancel wherever `f′ ≠ 0`. Near a point `x₀` with `f′(x₀) = 0`, expand `f ≈ f(x₀) + ½f″(x₀)(x − x₀)²` and use the Fresnel integral of Example 8.2:

    I(λ) ≈ Σ_{x₀} g(x₀) √(2π/(λ|f″(x₀)|)) e^{iλf(x₀) ± iπ/4},

with `+` where `f″ > 0` and `−` where `f″ < 0`. This is the **method of stationary phase**. Applied to the path integral with `λ = 1/ħ` and `f = S`, the stationary "points" are the paths with `δS = 0`, the classical ones.

**Example 8.20** (Stationary phase for a Bessel function). `J₀(λ) = (1/2π)∫₀^{2π} e^{iλ cos θ}dθ` has stationary points at `θ = 0` (a maximum of `cos θ`, phase `−π/4`) and `θ = π` (a minimum, phase `+π/4`), each with `|f″| = 1`. Their sum is `√(2/(πλ)) cos(λ − π/4)`. The last column is the next term of the asymptotic series, `√(2/(πλ)) sin(λ − π/4)/(8λ)`:

```text
--- Example 8.20: Stationary phase for a Bessel function
J_0(lam) = (1/2 pi) integral of exp(i lam cos theta) over theta
    lam      J_0 (scipy)      stationary phase   difference    next term
      10   -0.24593576     -0.24676089        +8.25e-04     +6.58e-04
     100   +0.01998585     +0.02008251        -9.67e-05     -9.65e-05
    1000   +0.02478669     +0.02478610        +5.88e-07     +5.90e-07
```

Two stationary points give `J₀` to `10⁻³` at `λ = 10` and to `6 × 10⁻⁷` at `λ = 1000`; the difference is the next term of the series, of relative order `1/λ`. In the path integral `1/λ` is `ħ/S`: the semiclassical approximation is good when actions are large compared with `ħ`.

#### The Van Vleck Determinant

Apply stationary phase to the path integral. The classical paths from `x_a` to `x_b` are the stationary points, and the Gaussian integral over fluctuations around each gives a prefactor. The result is the **semiclassical** or Van Vleck propagator,

    K(x_b, t; x_a, 0) ≈ Σ_cl √(|∂²S_cl/∂x_a∂x_b|/(2πħ)) e^{iS_cl/ħ − iπ/4 − iπν/2}.

Since `−∂S_cl/∂x_a = p_a`, the squared prefactor is `|∂p_a/∂x_b|/(2πħ)`: a large value means that a wide fan of initial momenta lands in a small interval of `x_b`, and the amplitude there is large. At a focal point the whole fan lands at one `x_b`, `∂x_b/∂p_a = 0`, and the prefactor diverges: the caustic. WKB is the same approximation at fixed energy instead of fixed time. For quadratic Lagrangians the expansion of `S` stops at second order (Exercise 8.12), so the Van Vleck propagator is exact.

**Example 8.21** (The Van Vleck determinant rebuilds the kernel). The program differentiates `oscillator_classical_action` numerically, builds the Van Vleck propagator from `S_cl` alone, and compares it with `mehler_kernel` before and after the first focal point:

```text
--- Example 8.21: The Van Vleck determinant rebuilds the kernel
   t    d2S/dx_a dx_b     -1/sin t       |K_vV - K_Mehler|
  1.0   -1.188395        -1.188395       2.8e-11
  4.0   +1.321349        +1.321349       1.3e-10
t = 1: |S_ab|/(2 pi) = 0.18914 = |K|^2 = 0.18914
```

`∂²S_cl/∂x_a∂x_b = −1/sin 1 = −1.18840`, and `|S_ab|/(2π) = 0.18914 = |K|²`. The kernel rebuilt from the classical action agrees with Mehler's, at `t = 4` too, where `ν = 1`.

#### Exercises

**Exercise 8.23.** Derive the `±π/4` rule of stationary phase from the Fresnel integral of Example 8.2.

<details><summary>Answer</summary>

Near `x₀`, `I ≈ g(x₀)e^{iλf(x₀)}∫e^{iay²}dy` with `a = λf″(x₀)/2`. The Fresnel integral is `√(iπ/a)`, which is `√(2π/(λ|f″|))e^{+iπ/4}` for `f″ > 0` and `√(2π/(λ|f″|))e^{−iπ/4}` for `f″ < 0`. For `J₀`, `θ = 0` is a maximum of `cos θ` and `θ = π` a minimum, giving `e^{iλ − iπ/4} + e^{−iλ + iπ/4} = 2 cos(λ − π/4)`.

</details>

**Exercise 8.24.** Show that the Van Vleck formula is exact for the free particle.

<details><summary>Answer</summary>

`S_cl = m(x_b − x_a)²/(2t)`, so `∂²S_cl/∂x_a∂x_b = −m/t`, and the formula gives `√(m/(2πħt)) e^{iS_cl/ħ − iπ/4} = √(m/(2πiħt)) e^{im(x_b − x_a)²/(2ħt)} = K₀`. There is one classical path and no focal point (`ν = 0`), and the fluctuation integral is Gaussian, so nothing is neglected.

</details>

### 8.4.2 Where the Path Integral Fails

#### Typical Paths Are Rough

For the Euclidean path integral there is a measure on the space of paths: the free part of `e^{−S_E}` is the Wiener measure of Brownian motion, and the Feynman–Kac formula is a theorem. For the real-time path integral there is none. Cameron (1960) proved that no countably additive measure realizes the oscillating "Feynman measure". The real-time `∫Dx` is defined only as the limit of its finite-dimensional time slices, which is how this chapter has used it throughout.

The paths that matter are also not the smooth curves one draws. In a slice of length `ε`, the Gaussian `e^{−m(Δx)²/(2ħε)}` (or its oscillating cousin) sets the typical step to `Δx ~ √(ħε/m)`. The velocity `Δx/ε ~ √(ħ/(mε))` diverges as `ε → 0`: the paths are continuous but nowhere differentiable. The sum `Σ(Δx)²` stays finite, of order `ħt/m`, while the kinetic action `Σm(Δx)²/(2ε)` grows like `N`.

**Example 8.22** (Typical paths are rough). The program samples 4000 Euclidean free paths pinned at 0 at `τ = 0` and `τ = 1` (Brownian bridges, seed 2026) and measures the means of `Σ(Δx)²`, of the discrete kinetic action, and of the speed `|Δx|/ε`. For a bridge each step has variance `ε(1 − 1/N)`, so `⟨Σ(Δx)²⟩ = (N − 1)/N`:

```text
--- Example 8.22: Typical paths are rough
Brownian bridges from 0 to 0 in tau = 1, 4000 samples, seed 2026
     N    sum (dx)^2          (N-1)/N   sum (dx)^2/(2 eps)   (N-1)/2   |dx|/eps
     10    0.8982 +- 0.0066   0.9000         4.49              4.5      2.4
    100    0.9914 +- 0.0022   0.9900        49.57             49.5      7.9
   1000    0.9989 +- 0.0007   0.9990       499.43            499.5     25.2
```

`Σ(Δx)²` tends to `ħt/m = 1`, the kinetic action grows as `(N − 1)/2`, and the mean speed as `√N`. A smooth path has `Σ(Δx)² → 0` and a finite action; the paths that carry the weight have infinite action, like a coastline that grows longer the finer the ruler.

#### Midpoint Against Prepoint

Because `(Δx)²` is of order `ε`, not `ε²`, terms quadratic in `Δx` survive the limit, and the point inside a slice at which a function is evaluated matters. For the scalar potential it does not: `V(x_k)` and `V(x_{k+1})` differ by `O(Δx)`, multiplied by `ε`, which gives `O(ε^{3/2})` per slice and vanishes in total (Exercise 8.25). For a vector potential the coupling is `qA(x)ẋ`, which becomes `qA(x̄)Δx` in a slice, and here the choice of `x̄` matters. At the prepoint,

    λx Δx = λx̄ Δx − λ(Δx)²/2,

with `x̄` the midpoint. The extra `−λ(Δx)²/2` is `O(ε)` per slice, and summed over `N` slices it is `O(1)`. The correct rule is the midpoint, which follows from the Hermitian ordering of `(p − qA)²` (Schulman 1981). This is the same distinction as between the Itô and Stratonovich forms of stochastic calculus.

In one dimension `A = λx` is a pure gauge, `λxẋ = d(λx²/2)/dt`, so the exact kernel is the free one times the phase `e^{iλ(x_b² − x_a²)/2}`. The midpoint rule gives `λx̄(y − x) = λ(y² − x²)/2` exactly, a total difference whose phases telescope. The prepoint rule turns each slice into a free slice of mass `1 − λε` with the normalization of mass 1, and composing `N` slices multiplies the modulus by `(1 − λε)^{−(N−1)/2} → e^{λt/2}`.

**Example 8.23** (Midpoint against prepoint for A = lambda x). With `λ = t = 1` the program uses the `gauge_slope` and `rule` arguments of `time_sliced_kernel`:

```text
--- Example 8.23: Midpoint against prepoint for A = lambda x
lambda = 1, t = 1: exact kernel e^{i lambda (x_b^2 - x_a^2)/2} K0
      N    |K_mid/K - 1|    |K_pre/K|    (1 - lambda eps)^(-(N-1)/2)
     10    below 1e-10      1.60660      1.60660
    100    below 1e-10      1.64459      1.64459
   1000    below 1e-10      1.64831      1.64831
N -> infinity: e^(lambda t/2) = 1.64872
```

The midpoint rule is exact for every `N`. The prepoint rule is off by a factor that does not go away, `1.64831` at `N = 1000`, tending to `e^{1/2} = 1.64872`; it even breaks unitarity.

#### Exercises

**Exercise 8.25.** Show that evaluating the scalar potential at the prepoint, `εV(x_k)` instead of `ε(V(x_k) + V(x_{k+1}))/2`, changes nothing in the limit.

<details><summary>Answer</summary>

The difference per slice is `ε[V(x_{k+1}) − V(x_k)]/2 ≈ εV′(x_k)Δx/2`. With `Δx ~ √ε` this is `O(ε^{3/2})`, and its average is smaller still because `Δx` has random sign. Summed over `N = t/ε` slices the total is at most `O(ε^{1/2}) → 0`. The vector potential is different because its term is `qAΔx`, of order `√ε` per slice, so its correction `(Δx)² ~ ε` survives the sum.

</details>

**Exercise 8.26.** Evaluate the prepoint factor `(1 − λε)^{−(N−1)/2}` at `λ = t = 1` for `N = 10` and `100`, and show that it tends to `e^{λt/2}`.

<details><summary>Answer</summary>

`0.9^{−4.5} = 1.6066` and `0.99^{−49.5} = 1.6446`. In general `ln[(1 − λε)^{−(N−1)/2}] = −((N − 1)/2) ln(1 − λt/N) → λt/2`, so the factor tends to `e^{λt/2} = 1.64872`. These are the `N = 10` and `N = 100` rows of Example 8.23.

</details>

## Further reading

- R. P. Feynman, *Space-time approach to non-relativistic quantum mechanics*, Reviews of Modern Physics, 1948.
- R. P. Feynman and A. R. Hibbs, *Quantum Mechanics and Path Integrals*, McGraw-Hill, 1965.
- P. A. M. Dirac, *The Lagrangian in quantum mechanics*, Physikalische Zeitschrift der Sowjetunion, 1933.
- J. H. Van Vleck, *The correspondence principle in the statistical interpretation of quantum mechanics*, Proceedings of the National Academy of Sciences, 1928.
- M. Kac, *On distributions of certain Wiener functionals*, Transactions of the American Mathematical Society, 1949.
- R. H. Cameron, *A family of integrals serving to connect the Wiener and Feynman integrals*, Journal of Mathematics and Physics, 1960.
- M. Creutz and B. Freedman, *A statistical approach to quantum mechanics*, Annals of Physics, 1981.
- L. S. Schulman, *Techniques and Applications of Path Integration*, Wiley, 1981.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
