# High Performance Python for Fluid Dynamics — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's code does
and how to make it fast. This companion explains **why the numerics behave
as they do**: the equations behind the stencils, the stability and accuracy
analysis of every scheme the course uses, the convergence theory of its
elliptic solvers, and the places where the course's teaching shortcuts
change the answer. Each chapter keeps the course's numbering and has four
parts: *Theory*, *Worked example*, *Exercises*, *Test sketch*.

All worked examples live in [`theory_examples.py`](theory_examples.py),
which imports the course's own kernels from `main.py` and asserts every
result:

```bash
make theory     # python3 theory_examples.py -> theory scorecard: 63 / 63 checks passed (~11 s)
```

Deterministic numbers below are copied from that run. Wall-clock timings
are marked *(one run)*; they vary by machine and are never asserted.

Three abstract base classes carry the examples, each with several
implementations behind one interface:

| Interface | Implementations | Used in |
|---|---|---|
| `Scheme` — `step(q)` and amplification factor `G(θ)` | FTCS, upwind, Lax–Friedrichs, Lax–Wendroff (advection); FTCS (diffusion) | §1, §6 |
| `PoissonSolver` — `solve(f, h)` for ∇²u = f, Dirichlet | Jacobi, red-black Gauss–Seidel, SOR, multigrid V(2,2), DST direct | §4, §7, §8, §10, §12 |
| `Projector` — Helmholtz–Hodge projection, periodic | spectral, naive spectral (Nyquist bug), central-difference | §9 |

---

## Table of Contents

1. [Discrete fluids: Navier–Stokes, Re, CFL, modified equations](#chapter-1--discrete-fluids-navierstokes-re-cfl-modified-equations)
2. [The cost of pure Python](#chapter-2--the-cost-of-pure-python)
3. [Vectorization: stencils are convolutions](#chapter-3--vectorization-stencils-are-convolutions)
4. [dtypes & memory: promotion and precision floors](#chapter-4--dtypes--memory-promotion-and-precision-floors)
5. [Views, copies, in-place](#chapter-5--views-copies-in-place)
6. [A fluids toolbox: von Neumann analysis](#chapter-6--a-fluids-toolbox-von-neumann-analysis)
7. [Elliptic solvers: spectral radius and multigrid](#chapter-7--elliptic-solvers-spectral-radius-and-multigrid)
8. [The FFT: spectral Poisson](#chapter-8--the-fft-spectral-poisson)
9. [Projection: Helmholtz–Hodge and a spectral NS solver](#chapter-9--projection-helmholtzhodge-and-a-spectral-ns-solver)
10. [Lid-driven cavity: the Ghia benchmark](#chapter-10--lid-driven-cavity-the-ghia-benchmark)
11. [Timestep budgets; diffusion as imaginary-time Schrödinger](#chapter-11--timestep-budgets-diffusion-as-imaginary-time-schrödinger)
12. [Profiling: hotspots, Amdahl, and bugs a profiler cannot see](#chapter-12--profiling-hotspots-amdahl-and-bugs-a-profiler-cannot-see)
13. [Further reading](#further-reading)

---

## Chapter 1 — Discrete Fluids: Navier–Stokes, Re, CFL, Modified Equations

### Theory

**The equations.** Mass and momentum conservation for a Newtonian fluid of
constant density ρ and kinematic viscosity ν:

    ∇·u = 0,
    ∂u/∂t + (u·∇)u = −∇p/ρ + ν∇²u + f.

Three characters coexist: **advection** (u·∇)u is hyperbolic (information
travels along streamlines at finite speed), **viscosity** ν∇²u is
parabolic (smoothing, infinite propagation speed, stiff when discretized),
and the **pressure** is elliptic: it is not a thermodynamic variable here
but the Lagrange multiplier enforcing ∇·u = 0 instantaneously (the
incompressible limit is the Mach number → 0 limit, sound speed → ∞).
Every chapter of the course handles one of these three pieces.

**Nondimensionalization.** With a length L, velocity U, time L/U and
pressure ρU², the starred variables obey

    ∂u*/∂t* + (u*·∇*)u* = −∇*p* + (1/Re) ∇*²u*,     Re = UL/ν.

Two flows with the same geometry, the same Re and the same dimensionless
initial/boundary data are *the same flow* up to units (dynamic
similarity — wind tunnels exist because of this line; §9 checks it to
roundoff). Re is the ratio of advective to viscous momentum transport and
sets the range of active scales: in 3D turbulence the Kolmogorov scale is
η ~ L·Re^{−3/4}, so a direct simulation needs ~Re^{9/4} grid points; in 2D
the enstrophy cascade gives a dissipation scale ~L·Re^{−1/2}.

On the grid, the analogous dimensionless group is the **cell Péclet /
Reynolds number** U·Δx/ν: centered differencing of advection–diffusion is
wiggle-free only for U·Δx/ν ≤ 2. This is why practical codes either refine
until the cell Re is O(1) or add (explicitly or implicitly, via upwinding)
numerical diffusion.

**CFL as a domain-of-dependence statement.** The exact solution of
q_t + c q_x = 0 at (x, t + Δt) depends on q(x − cΔt, t). An explicit
three-point scheme can only see [x − Δx, x + Δx], so convergence is
impossible unless |c|Δt ≤ Δx (Courant, Friedrichs, Lewy 1928). CFL is
*necessary*; von Neumann analysis (§6) decides sufficiency.

**The modified equation of upwind.** Taylor-expanding
q_i^{n+1} = q_i − C(q_i − q_{i−1}), C = cΔt/Δx, shows the scheme solves
more accurately than the PDE it was built from:

    q_t + c q_x = D_num q_xx + O(Δx²),     D_num = cΔx(1 − C)/2.

There is an exact discrete version. The update is the convex combination
(1 − C)q_i + C q_{i−1}: each step, every parcel of "mass" stays with
probability 1 − C or hops one cell with probability C. That is a Bernoulli
random walk, so — exactly, not asymptotically — the mean moves by CΔx and
the variance grows by C(1 − C)Δx² per step, i.e. **variance grows by exactly
2D_num·t**. Upwind *is* advection plus a diffusion whose Reynolds number is
cL/D_num. In signal-processing terms, it is a two-tap FIR low-pass filter
applied every step. Only C = 1 (an exact shift) escapes it.

### Worked example

The course's Ch1 setup (N = 200, C = 0.5, t = 0.5), measuring moments
periodically about the expected centre:

```
upwind, N=200, C=0.5, t=0.5: mass 17.724538509055 -> 17.724538509055
  mean   0.300000000000 -> 0.800000000000   (exact shift c t = 0.5)
  var    1.250000e-03 -> 2.500000e-03   (predicted var0 + 2 D_num t = 2.500000e-03)
  numerical diffusivity D_num = c dx (1 - C)/2 = 1.250e-03 -> numerical Reynolds number c L / D_num = 800
  peak height 0.7069 (Gaussian theory sqrt(var0/var1) = 0.7071)
```

The course reports the bump's *peak position* as exact (0.800), which is
true — and the reason is that numerical diffusion is symmetric. What it
does not report is that the bump's variance **doubled**: numerical
diffusion equal to the bump's own initial width, a 29% loss of peak height,
and an effective Reynolds number of only 800 for this grid.

### Exercises

1. Derive the O(Δx²) term of upwind's modified equation and show it is
   dispersive (∝ q_xxx) with a coefficient that vanishes at C = ½ and C = 1.
2. Using the random-walk picture, compute the third central moment
   (skewness) growth per step and relate it to that dispersive term.
3. Nondimensionalize the 2D cavity with lid speed U and size L, and show the
   course's Ch10 run (U = 1, L = 1, ν = 0.1) is Re = 10.
4. Estimate the grid needed for a 3D DNS at Re = 10⁴ and the memory for
   one float64 velocity field.

<details><summary>Answers and hints</summary>

1. Expanding to third order gives (cΔx²/6)(2C² − 3C + 1) q_xxx;
   2C² − 3C + 1 = (2C − 1)(C − 1).
2. Third cumulant of a Bernoulli(C) hop: C(1 − C)(1 − 2C)Δx³ per step —
   zero at C = ½, matching exercise 1.
3. Re = UL/ν = 1·1/0.1 = 10.
4. Re^{9/4} = 10⁹ points; three float64 components = 24 GB.
</details>

### Test sketch

```python
q = gaussian(x, 0.3, 0.05); for _ in range(200): q = Upwind(0.5).step(q)
assert mass(q) == approx(mass(q0), abs=1e-12)
assert mean(q) == approx(0.8, abs=1e-12)
assert var(q) - var(q0) == approx(2 * c * dx * (1 - C) / 2 * t, abs=1e-12)
assert max(abs(Upwind(1.0).run(q0, 100) - roll(q0, 100))) < 1e-15
```

---

## Chapter 2 — The Cost of Pure Python

### Theory

A Python float is a heap object: reference count, type pointer, and the
8-byte double — 24 bytes — and a list stores an 8-byte pointer to each.
The data the CPU needs (8 bytes) is a quarter of what it must touch, and
it is scattered across the heap rather than contiguous. Every `a + b`
then costs a bytecode dispatch, two type checks, an allocation of the
result object and refcount traffic. CPython 3.11+ specializes hot bytecodes
(adaptive interpreter), which cuts but does not remove this: the per-cell
cost of a 5-point stencil remains tens of nanoseconds, versus a few
nanoseconds when NumPy runs one compiled loop over contiguous doubles.

The structural point is *where the loop lives*. Vectorization moves the
loop from the interpreter into C, paying dispatch once per array instead
of once per element. The cost model of NumPy code is then: number of array
passes × bytes per pass / memory bandwidth, plus a fixed ~µs overhead per
call — which is why tiny arrays do not benefit and why fusing passes
(Ch3, Ch5) matters.

### Worked example

```
bytes per cell: Python list of floats 32.3, NumPy float64 8
  sys.getsizeof(1.0) = 24 (refcount + type pointer + double)
5-point Laplacian 128x128 (one run): loops 1.14 ms = 72 ns/cell, NumPy 0.057 ms = 3.62 ns/cell
```

The loop version here already hoists row lookups out of the inner loop
(`fi, fp, fm = field[i], field[i+1], field[i-1]`), a typical
"optimized pure Python" trick; it is still ~20× slower (one run) and
produces bit-identical results (`np.array_equal`).

### Exercises

1. Why does `sum(field[i][j] for i ... for j ...)` cost more per cell than
   the stencil's inner statement in some Python versions?
2. Estimate the bandwidth NumPy achieves in the run above
   (bytes moved / time) and compare with your machine's STREAM figure.
3. What does `array.array('d')` change in the memory picture, and what
   does it not change about speed?

<details><summary>Answers and hints</summary>

1. The generator expression adds a frame resume per element and the
   double index adds two subscript dispatches.
2. Roughly six passes of 126² doubles ≈ 0.76 MB per call; divide by the
   measured time.
3. Contiguous unboxed storage (8 bytes/cell), but each access re-boxes a
   float, so loop speed is unchanged.
</details>

### Test sketch

```python
assert 31.9 < bytes_per_list_float() < 32.6 and np.float64().nbytes == 8
assert np.array_equal(laplace_loops(field)[1:-1, 1:-1], laplace_numpy(F))
```

---

## Chapter 3 — Vectorization: Stencils Are Convolutions

### Theory

The slice expression
`f[2:,1:-1] + f[:-2,1:-1] + f[1:-1,2:] + f[1:-1,:-2] − 4f[1:-1,1:-1]` is a
2D convolution with the kernel [[0,1,0],[1,−4,1],[0,1,0]]. By the
convolution theorem, on a periodic grid every Fourier mode
e^{i(k_x x + k_y y)} is an eigenvector, with eigenvalue (the *symbol*)

    λ_h(k) = −(4/Δx²)[sin²(k_xΔx/2) + sin²(k_yΔx/2)] = −|k|²(1 − O(k²Δx²)).

This is the stencil's transfer function. It agrees with the exact −|k|²
for well-resolved modes and is 2.5× too small at the grid Nyquist corner:
the discrete Laplacian is a low-pass approximation of the true one. All of
§6–§8 is analysis of such symbols.

**Temporaries.** NumPy evaluates the expression left to right, creating a
full-size temporary for each binary operation (it can elide some
temporaries in place when their refcount is 1). The arithmetic intensity
is ~5 flops per ~48 bytes moved — far below any CPU's flop/byte balance,
so the stencil is **memory-bandwidth bound**. Production codes fuse the
passes: `out=`/in-place accumulation (one temporary), `numexpr`
(blocked evaluation in cache), Numba/C (one pass, register reuse), or
GPU kernels.

### Worked example

```
  mode ( 1, 0): 5-point symbol      -39.447   exact -|k|^2 =      -39.478   ratio 0.9992
  mode ( 3, 5): 5-point symbol    -1320.046   exact -|k|^2 =    -1342.266   ratio 0.9834
  mode (16, 7): 5-point symbol   -10051.498   exact -|k|^2 =   -12040.917   ratio 0.8348
  mode (32,32): 5-point symbol   -32768.000   exact -|k|^2 =   -80851.799   ratio 0.4053
stencil expression peak extra memory: 2.01 arrays; with out=/in-place: 1.01 arrays
```

The rolled-stencil output equals symbol × mode to 10⁻¹² for every mode
(asserted). `tracemalloc` shows the chained expression holding two
full-size temporaries at its peak and the accumulated form one (the
`4.0 * a[...]` product).

### Exercises

1. Derive the symbol of the 9-point (Mehrstellen) Laplacian and show its
   error is isotropic at O(Δx²).
2. Write the stencil with zero temporaries using `np.add(..., out=)` and
   `np.subtract(..., out=)` only. What is the minimum number of passes?
3. Why does the symbol approach make *every* linear constant-coefficient
   stencil analysable, and what breaks it (variable coefficients,
   boundaries)?

<details><summary>Answers and hints</summary>

1. Symbol (2/(3Δx²))(cos k_xΔx + cos k_yΔx + 2cos k_xΔx cos k_yΔx − 4);
   expand to fourth order.
2. Five reads and one write minimum; with `out=` the scaled term needs
   one scratch array unless `np.multiply(..., out=scratch)` is reused.
3. Translation invariance makes Fourier modes eigenvectors; boundaries and
   variable coefficients couple modes (then use local/frozen-coefficient
   analysis).
</details>

### Test sketch

```python
for (mx, my) in modes:
    assert allclose(stencil(mode(mx, my)), symbol(mx, my) * mode(mx, my), atol=1e-12 * abs(symbol))
assert peak_temporaries(inplace_stencil) <= 1.05 * array_bytes
```

---

## Chapter 4 — dtypes & Memory: Promotion and Precision Floors

### Theory

**Promotion rules (correction to the course text).** Under NumPy 2's
NEP 50, Python scalars are "weak": `a32 * 4.0` stays float32. (Under
NumPy 1.x value-based casting it stayed float32 too.) What does promote is
a float64 *array*, or a NumPy float64 *scalar* under NumPy 2. The real trap
in CFD code is therefore a coefficient field or a grid spacing array
created with the default dtype, silently upcasting every expression it
touches.

**What float32 costs in accuracy.** Unit roundoff is u₃₂ = 2⁻²⁴ ≈ 6×10⁻⁸.
An iterative solver for Au = f can never reduce the relative residual
below about κ(A)·u, because merely *storing* u perturbs Au by
‖A‖‖u‖u₃₂. For the 5-point Laplacian κ ≈ 4/(π²h²) ≈ 6.6×10³ at h = 1/128,
so float32 stalls near 10⁻⁴ — far above the discretization error one
usually wants from a pressure solve.

**Mixed precision (iterative refinement).** Compute the residual in
float64, solve the *correction* equation Ae = r in float32, update u in
float64. Each sweep gains as many digits as the float32 solver can
deliver, and the float64 residual keeps the target accurate: the GPU
production pattern (float32/float16 inner solves, float64 outer loop).

### Worked example

```
  a32 * 4.0 (Python float)     -> float32
  a32 * np.float32(4)          -> float32
  a32 * np.float64(4)          -> float64
  a32 * float64 array          -> float64
multigrid relative residual per V-cycle (129x129):
  cycle   float32      float64      mixed (f32 cycles + f64 residual)
      1   8.19e-02     8.19e-02     8.19e-02
      4   1.31e-04     1.84e-05     1.84e-05
      7   1.29e-04     4.35e-09     4.35e-09
     10   1.33e-04     1.06e-12     1.09e-12
     14   1.31e-04     1.89e-13     3.31e-13
```

The float32 multigrid stalls at 1.3×10⁻⁴ ≈ κu₃₂ after four cycles; the
mixed-precision loop, doing *all* its V-cycles in float32, tracks the
float64 curve.

### Exercises

1. Predict the float32 stall level for n = 257 and check it.
2. Why is it safe to store transported scalars in float32 but risky for
   the pressure?
3. Show that iterative refinement converges if κ(A)u₃₂ < 1, at rate
   ~κ(A)u₃₂ per step.

<details><summary>Answers and hints</summary>

1. κ grows 4× per refinement, so ~5×10⁻⁴.
2. Transport is a contraction applied once per step (errors stay at the
   u₃₂ level); the pressure is the solution of an ill-conditioned system
   and the velocity correction is its *gradient*, which amplifies noise.
3. e_{k+1} = (I − Â⁻¹A)e_k with ‖I − Â⁻¹A‖ ≲ κu₃₂.
</details>

### Test sketch

```python
assert (np.ones(4, np.float32) * 4.0).dtype == np.float32
assert (np.ones(4, np.float32) * np.ones(4)).dtype == np.float64
assert mg_residuals(dtype=np.float32)[-1] > 1e-8
assert mixed_precision_residuals()[-1] < 1e-12
```

---

## Chapter 5 — Views, Copies, In-Place

### Theory

An ndarray is (pointer, shape, strides, dtype). Basic slicing changes
shape and strides and keeps the pointer: a **view**, O(1), aliasing the
parent. Fancy (integer/boolean) indexing gathers into new memory: a
**copy**. Transposes are views with permuted strides — which is why
`u.T` reports strides (8, 4096) and why a "row" loop over `u.T` is a
strided, cache-unfriendly walk.

`u * 0.5` allocates its result; `np.multiply(u, 0.5, out=buf)` and
`buf *= 0.5` do not. Allocation itself is cheap for large arrays (mmap);
the hidden costs are page faults on first touch, cache pollution, and
allocator/GC churn in a time loop. Double-buffering (two preallocated
arrays, swap references each step) removes all of it.

Overlap hazards: `u[1:] = u[:-1] + ...` reads and writes overlapping
memory. NumPy (≥ 1.13) detects overlap in ufuncs and buffers internally, so
the result equals the "all reads first" semantics — a Jacobi update.
Hand-written C or Numba loops do not: the same line becomes a
Gauss–Seidel-like sweep in which later cells see already-updated
neighbours. Whether that is a bug or a feature (§7) depends on intent.

### Worked example

```
peak allocation: u*0.5 2.097 MB, multiply(out=) 104 B, buf *= 0.5 104 B   (array = 2.097 MB)
u[0,:] shares memory: True; u[[0],:] shares memory: False; strides of u.T: (8, 4096)
```

`tracemalloc` makes the allocation behaviour deterministic and testable,
unlike wall-clock timing.

### Exercises

1. Write a ghost-cell (halo) exchange for a periodic 2D field using only
   views, and verify with `np.shares_memory` that no copies occur.
2. Show that `np.ascontiguousarray(u.T)` makes the Ch3 stencil faster on
   the transposed data, and explain with strides.
3. Write a loop in Numba (or plain C) that updates `u[i] = 0.5*(u[i-1] + u[i+1])`
   in place and explain why its fixed point is the same as Jacobi's but its
   iteration count is not.

<details><summary>Answers and hints</summary>

1. Halo rows are `u[0,:]`, `u[-1,:]`; copy with `u[0,:] = u[-2,:]`
   (assignment through a view).
2. Unit-stride inner loops vectorize and prefetch; stride-4096 does not.
3. Same linear system, different splitting: it is Gauss–Seidel, ρ = ρ_J²
   (§7).
</details>

### Test sketch

```python
assert abs(peak_alloc(lambda: u * 0.5) - u.nbytes) < 4096
assert peak_alloc(lambda: np.multiply(u, 0.5, out=buf)) < 1024
assert np.shares_memory(u, u[0, :]) and not np.shares_memory(u, u[[0], :])
```

---

## Chapter 6 — A Fluids Toolbox: von Neumann Analysis

### Theory

For a linear constant-coefficient scheme on a periodic grid, insert
qⱼⁿ = Gⁿe^{ijθ} (θ = kΔx). The scheme multiplies each Fourier mode by its
**amplification factor** G(θ); it is stable iff |G(θ)| ≤ 1 + O(Δt) for all
θ. With C = cΔt/Δx and r = νΔt/Δx²:

| Scheme | G(θ) | \|G\|² | Stable iff |
|---|---|---|---|
| FTCS advection | 1 − iC sin θ | 1 + C² sin²θ | never |
| upwind | 1 − C(1 − e^{−iθ}) | 1 − 2C(1 − C)(1 − cos θ) | 0 ≤ C ≤ 1 |
| Lax–Friedrichs | cos θ − iC sin θ | cos²θ + C² sin²θ | \|C\| ≤ 1 |
| Lax–Wendroff | 1 − iC sin θ − C²(1 − cos θ) | 1 − 4C²(1 − C²) sin⁴(θ/2) | \|C\| ≤ 1 |
| FTCS diffusion | 1 − 4r sin²(θ/2) | — | r ≤ ½ (1D), ¼ (2D) |

The **Lax equivalence theorem**: for a consistent linear scheme, stability
⇔ convergence. In 2D, upwind has G = 1 − c_x(1 − e^{−iθ_x}) − c_y(1 − e^{−iθ_y})
and the worst mode θ = (π, π) gives |1 − 2(c_x + c_y)|: the condition is
**c_x + c_y ≤ 1**, not "each ≤ 1".

**Numerical diffusion from G.** A mode of an advection–diffusion equation
with diffusivity D decays by e^{−Dk²Δt} per step, so

    D_num = −(Δx²/Δt) lim_{θ→0} ln|G(θ)|/θ².

Upwind gives D_num = (Δx²/Δt)·C(1 − C)/2 (§1), Lax–Friedrichs (1 − C²)/2 —
three times more at C = ½ — and Lax–Wendroff zero at second order (its
leading error is dispersive, phase error ∝ θ³, which produces the
oscillations behind steep fronts). **Godunov's theorem** says this
trade-off is forced: a linear scheme that never creates new extrema
(monotone) is at most first order. High-resolution codes escape it with
*nonlinear* flux limiters (TVD, MUSCL, WENO).

**Boundary conditions are part of the scheme.** The course's Ch6 diffusion
check imposes a Neumann "copy" condition on a mode that satisfies
Dirichlet conditions. The 6.5% error it reports comes from that mismatch,
not from FTCS: with Dirichlet walls the mode (1,1) is an exact eigenvector
of the discrete operator and FTCS multiplies it by exactly
G = 1 − 8r sin²(πΔx/2) per step.

### Worked example

```
max_theta |G(theta)| (stable iff <= 1):
   scheme            C or r = 0.25    0.5     1.0     1.2
   FTCS advection    1.0308   1.1180  1.4142  1.5620
   upwind            1.0000   1.0000  1.0000  1.4000
   Lax-Friedrichs    1.0000   1.0000  1.0000  1.2000
   Lax-Wendroff      1.0000   1.0000  1.0000  1.8800
   FTCS diffusion    r = 0.25: 1.0000, 0.5: 1.0000, 0.55: 1.2000, 1.0: 3.0000
max |step(mode) - G mode| over 5 schemes x 4 modes = 1.7e-14
numerical diffusivity D_num (units dx^2/dt) from -ln|G(theta)|/theta^2 at theta = 1e-3:
   upwind           measured 0.125000   modified equation 0.125000
   Lax-Friedrichs   measured 0.375000   modified equation 0.375000
   Lax-Wendroff     measured 0.000000   modified equation 0.000000
2D upwind |G(pi,pi)|: cx=0.4, cy=0.2 -> 0.20; cx=0.6, cy=0.6 -> 1.40
course Ch6 (Neumann copy):  rel err vs continuum = 0.065
Dirichlet walls:            rel err vs continuum = 2.86e-05, vs discrete G^n = 4.6e-15
```

The `Scheme` interface makes the analysis executable: each implementation
provides `step()` and `G()`, and one loop asserts that stepping a Fourier
mode multiplies it by G(θ). The course's 2D blob demo (c_x = 0.4,
c_y = 0.2) sits safely at |G(π, π)| = 0.2.

### Exercises

1. Derive the 2D FTCS diffusion limit r ≤ ¼ from the worst mode.
2. Compute arg G for Lax–Wendroff and show the phase *lags* for C < 1.
   What does that do to a step profile?
3. Show that FTCS advection is stable if Δt = O(Δx²) (so |G| ≤ 1 + O(Δt)),
   and why that is useless in practice.
4. Explain why the course's `advect_upwind` (backward differences) becomes
   anti-diffusive where u < 0, as in the cavity of Ch10.

<details><summary>Answers and hints</summary>

1. G = 1 − 4r(sin²(θ_x/2) + sin²(θ_y/2)) ≥ −1 at θ = (π, π) gives r ≤ ¼.
2. arg G ≈ −Cθ + C(1 − C²)θ³/6: high wavenumbers travel slower, leaving
   a trailing wave train behind a step.
3. |G|² = 1 + C² sin²θ ≤ 1 + (cΔt/Δx)² = 1 + O(Δt) when Δt ∝ Δx²: stable
   but as expensive as explicit diffusion, and still non-monotone.
4. With u < 0 the backward difference is downwind: D_num = uΔx(1 − C)/2 < 0.
</details>

### Test sketch

```python
for scheme in [FTCSAdvection(.5), Upwind(.7), LaxFriedrichs(.7), LaxWendroff(.7), FTCSDiffusion(.3)]:
    for theta in modes: assert allclose(scheme.step(mode(theta)), scheme.G(theta) * mode(theta), atol=1e-13)
assert FTCSAdvection(0.25).max_growth() > 1
assert all(S(C).max_growth() <= 1 for S in (Upwind, LaxFriedrichs, LaxWendroff) for C in (.25, .5, 1))
assert -log(abs(Upwind(.5).G(1e-3))) / 1e-6 == approx(0.125, abs=1e-6)
```

---

## Chapter 7 — Elliptic Solvers: Spectral Radius and Multigrid

### Theory

**Why Jacobi is slow, quantitatively.** For ∇²u = f with the 5-point
stencil on an n×n grid (h = 1/(n − 1)), Jacobi's iteration matrix has the
discrete sine modes as eigenvectors, with eigenvalues
μ_{kl} = (cos kπh + cos lπh)/2. The spectral radius is

    ρ_J = cos(πh) ≈ 1 − π²h²/2,

so reducing the error by 10^{−d} takes k ≈ (2 d ln 10)/(π² h²) iterations:
O(n²) iterations of O(n²) work, O(N²) total for N = n² unknowns. The slow
mode is the *smoothest* one, sin πx sin πy — exactly the course's
manufactured solution, which is why the course's Ch7 error is a clean
power: error_k = ρ_J^k minus a constant discretization offset.

**Gauss–Seidel and SOR (Young's theory).** For consistently ordered
matrices (the 5-point Laplacian in lexicographic or red-black order),
ρ_GS = ρ_J² — one GS sweep is worth two Jacobi sweeps — and SOR with
ω_opt = 2/(1 + sin πh) has ρ = ω_opt − 1 ≈ 1 − 2πh: O(n) iterations instead
of O(n²). Red-black ordering makes GS/SOR fully vectorizable (all red
points depend only on black ones), so the "GS is sequential" lesson of the
course is about lexicographic order, not about GS.

**Multigrid.** Jacobi/GS are bad *solvers* but good *smoothers*: they
damp high-frequency error fast. For weighted Jacobi the error mode θ is
multiplied by 1 − ω(sin²(θ_x/2) + sin²(θ_y/2)); over the high-frequency
half of the spectrum (max|θ| ≥ π/2) the worst factor — the **smoothing
factor** μ — is 1 for ω = 1 (the checkerboard is not damped at all) and
3/5 for ω = 4/5. What survives smoothing is smooth, and a smooth error is
well represented on a grid with 2h, where it looks *rougher* and is again
damped quickly. Recursing gives the V-cycle: O(N) work per cycle and a
convergence factor bounded independently of h. Full multigrid reaches
discretization accuracy in O(N) total — optimal. Production: geometric MG
for structured grids, algebraic MG (hypre BoomerAMG, AmgX, PETSc GAMG) for
unstructured ones; FFT/DST direct solvers (FISHPACK-style) for simple
boxes.

### Worked example

The course's own Ch7 run, explained to four digits:

```
course Ch7, 65x65: rho_J = cos(pi h) = 0.998795, rho_GS = rho_J^2 = 0.997592
  Jacobi 2500 its: err 4.8944e-02  predicted rho_J^2500 - disc = 4.8935e-02
  GS      200 its: err 6.1776e-01  predicted rho_GS^200 - disc = 6.1728e-01
  discretization floor (2 pi^2 / lambda_h - 1) = 2.008e-04
```

So the course's "GS needs fewer iterations" result is really "200 GS
sweeps = 400 Jacobi sweeps, 6× fewer than the 2500 Jacobi sweeps it was
compared with". All solvers behind the `PoissonSolver` interface, same
smooth generic source, same stopping test (‖r‖ ≤ 10⁻⁸‖f‖):

```
   solver                          n=17     n=33     n=65    n=129    n=257
   Jacobi                              944     3791    15175        -        -
   Gauss-Seidel (red-black)            482     1932     7732        -        -
   SOR (red-black, optimal omega)       61      125      257      529        -
   multigrid V(2,2)                      7        7        7        7        7
   Jacobi prediction ln(1e8)/-ln(rho_J):      949     3816    15283
multigrid residual reduction per V-cycle (n=129): 0.082 0.060 0.061 0.061 0.062 0.062 0.062 0.062
  |u_MG - u_DST|_max after 8 cycles = 1.9e-11; DST residual = 5.8e-13
weighted-Jacobi smoothing factor on high frequencies: omega=1: 1.000, omega=4/5: 0.600
```

Each column doubling: Jacobi ×4, GS ×4 at half of Jacobi, SOR ×2,
multigrid ×1 (7 cycles at every size, residual reduction ~0.06 per cycle).

### Exercises

1. Prove ρ_J = cos πh from the eigenvalues of the 1D chain (the same
   tridiagonal matrix as a mass–spring chain's normal modes).
2. Show that red-black GS and lexicographic GS have the same asymptotic
   rate on this problem but different transients.
3. Implement weighted Jacobi with ω = 4/5 as the multigrid smoother and
   compare the V-cycle factor with red-black GS.
4. Estimate total work to 10⁻⁸ at n = 257 for Jacobi, SOR and multigrid in
   units of one sweep.

<details><summary>Answers and hints</summary>

1. The 1D Dirichlet Laplacian has eigenvalues −(4/h²)sin²(kπh/2); the
   Jacobi matrix is I + (h²/4)L in 2D, giving (cos kπh + cos lπh)/2.
2. Same eigenvalue magnitudes (Young), but GS's iteration matrix is
   non-normal, so the initial error is not a single eigenvector — hence
   the 5×10⁻⁴ gap between the course's GS error and ρ^{2k}.
3. Weighted Jacobi's smoothing factor (3/5) is worse than red-black GS's
   (1/4 for this stencil), so expect a clearly larger per-cycle factor
   than the 0.06 measured above.
4. Jacobi ~2.4×10⁵ sweeps, SOR ~10³, multigrid ~7 cycles × ~(4 sweeps
   × 4/3) ≈ 40 sweep-equivalents.
</details>

### Test sketch

```python
assert abs(err(course.jacobi_poisson(..., 2500)) - (cos(pi*h)**2500 - disc)) < 1e-4
its = {S.name: [S.solve(f(n), h(n))[1] for n in (17, 33, 65)] for S in solvers}
assert 3.6 < its['Jacobi'][2] / its['Jacobi'][1] < 4.4
assert max(its['multigrid']) - min(its['multigrid']) <= 2
assert norm(residual(DSTDirect().solve(f, h)[0], f, h)) < 1e-12 * norm(f)
```

---

## Chapter 8 — The FFT: Spectral Poisson

### Theory

On a periodic box, Fourier modes diagonalize ∇², so ∇²p = f becomes
p̂(k) = −f̂(k)/|k|² for k ≠ 0: one forward FFT, one multiply, one inverse,
O(N log N). Three facts make this more than a speed trick:

- **Accuracy is a choice of symbol.** Dividing by −|k|² solves the
  continuous equation (spectral accuracy); dividing by the 5-point symbol
  λ_h(k) of Ch3 solves the *finite-difference* equation exactly, with
  O(h²) error. Same FFTs, different physics fidelity.
- **Spectral convergence.** For an analytic periodic f, Fourier
  coefficients decay like e^{−α|k|} (α = width of the strip of
  analyticity), so the error decays exponentially in N — the same
  mechanism as the trapezoid rule for periodic integrals.
- **Solvability (Fredholm alternative).** The periodic Laplacian has the
  constants in its null space, so ∇²p = f is solvable iff ∫f = 0. A solver
  that zeroes the k = 0 mode silently solves ∇²p = f − ⟨f⟩. In a
  projection method f = ∇·u has zero mean automatically; in other uses a
  nonzero mean is a modelling error that should be reported, not hidden.

For Dirichlet walls the sine transform (DST-I) plays the same role: its
basis vectors are the eigenvectors of the Dirichlet 5-point Laplacian —
the normal modes of a fixed-end chain. The `DSTDirect` solver is O(N log N)
and exact for the discrete system.

The course's Ch8 benchmark compares the FFT against Jacobi on a periodic
manufactured solution; note that `jacobi_poisson` imposes p = 0 on the
grid edges, which is not the periodic problem, so its 0.908 error at 80
iterations measures both non-convergence and the boundary mismatch.

### Worked example

```
lap u = f, u = exp(sin x + cos y), relative max error:
    N    spectral      5-point FD    course spectral_poisson_periodic
    8    1.23e-03      1.22e-01      1.23e-03
   16    7.64e-09      2.72e-02      7.64e-09
   32    4.61e-16      6.63e-03      4.61e-16
   64    6.14e-16      1.65e-03      6.14e-16
source with mean 0.1: residual of the returned solution = 0.100 (= the dropped mean); after subtracting the mean: 5.1e-15
DST direct solve of the course's Ch7 problem: rel err 2.0082e-04 (pi^2 h^2/12 = 2.0080e-04) in one call
  (one run) DST 0.21 ms vs course Jacobi 2500 its 69.7 ms
```

A non-eigenmode test separates the methods: spectral reaches machine
precision at N = 32, the FD symbol converges at exactly 4× per doubling.
The DST solve lands on the O(h²) discretization floor that the course's
2500 Jacobi iterations were creeping toward (2.0×10⁻⁴), in one call.

### Exercises

1. Show that the 5-point FD solution's error for u = sin(kx) is exactly
   1 − k²Δx²/(4 sin²(kΔx/2)) relative.
2. Implement the Neumann problem with a DCT and state its solvability
   condition.
3. Why does the course's `spectral_poisson_periodic` use `rfft2`, and what
   is saved?
4. The heat equation's exact propagator on the periodic grid is
   e^{−ν|k|²t}; write the one-line "spectral diffusion" step and relate
   its error to that of FTCS (§6, §11).

<details><summary>Answers and hints</summary>

1. Ratio of the exact to the discrete symbol, minus one.
2. DCT-I/II diagonalizes the Neumann Laplacian; solvable iff the source
   integrates to the boundary flux (zero for homogeneous Neumann).
3. Real input has Hermitian-symmetric spectrum; half the coefficients and
   half the work.
4. `irfft2(exp(-nu*k2*t) * rfft2(q))`: exact in time for every mode; FTCS
   replaces e^{−νk²Δt} by its first-order Taylor polynomial.
</details>

### Test sketch

```python
assert err_spectral(N=32) < 1e-12
assert 3.8 < err_fd(32) / err_fd(64) < 4.2
assert max(abs(lap(spectral_poisson(f_with_mean)) - f_with_mean)) == approx(mean(f))
assert DSTDirect().solve(f, h) is exact for the 5-point system
```

---

## Chapter 9 — Projection: Helmholtz–Hodge and a Spectral NS Solver

### Theory

**Helmholtz–Hodge.** Any square-integrable vector field on a periodic box
splits uniquely and L²-orthogonally as u = w + ∇φ (+ mean), with ∇·w = 0.
The projection P: u ↦ w is

    P = I − ∇(∇²)⁻¹∇·,     in Fourier:  P(k) = I − k kᵀ/|k|²,

the **Leray projector**. It is idempotent (P² = P) and self-adjoint, so
‖u‖² = ‖Pu‖² + ‖(I − P)u‖². Physicists know it as the *transverse
projector*: the same k kᵀ/|k|² that separates transverse photons from the
longitudinal (Coulomb) field in Coulomb gauge. In the Navier–Stokes
equations the pressure gradient is exactly −(I − P) applied to the other
terms: incompressible NS is u_t = P[−(u·∇)u] + ν∇²u.

**Chorin's projection method** advances u* without pressure and then
projects: u^{n+1} = Pu*. The discrete theory has a catch: P_h = I − G(DG)⁻¹D
is a projector only if the pressure equation uses the operator DG built
from *the same* discrete divergence D and gradient G used to measure and
correct. Mixing operators (the course's cavity: 5-point Laplacian for p,
central differences for D and G) gives a non-projector whose output is not
divergence-free in any discrete sense. With collocated central differences
DG is the wide (2h) Laplacian, whose null space contains the checkerboard
(−1)^{i+j}: the classic spurious pressure mode. Remedies: the staggered MAC
grid (Harlow & Welch 1965), Rhie–Chow interpolation, or spectral operators.

**The Nyquist pitfall.** On an even grid the mode (−1)^j has no
derivative representable as a real field; using ik at k = π/Δx injects an
imaginary component that `irfft` discards, so divergence survives at the
Nyquist frequencies. The derivative symbol must be zero there. (The course's
`project_spectral` had this bug; it is now fixed. Its Ch9 demo did not
reveal it because the test field u = sin 2πx is a pure gradient — the
projection removes it entirely, hence the 10⁻³⁰.)

**A spectral NS solver in 30 lines.** `SpectralNS2D`: velocity in Fourier
space, nonlinear term evaluated on the grid (pseudo-spectral), 2/3-rule
dealiasing (Orszag), Leray projection, and an integrating factor e^{−ν|k|²t}
so the viscous term is integrated exactly (RK4 for the rest). Two exact
statements test it:

- **Taylor–Green** u = (sin x cos y, −cos x sin y) has (u·∇)u = ∇(…), a pure
  gradient removed by P, so it decays exactly as e^{−2νt} (energy e^{−4νt})
  despite being a nonlinear solution.
- **Energy budget.** The dealiased nonlinear term conserves energy
  exactly (Galerkin truncation), so dE/dt = −2ν·Ω with Ω = ½⟨ω²⟩ the
  enstrophy.

### Worked example

```
Helmholtz-Hodge on a mixed field: |P u - w|_max = 1.1e-14, |P(Pu) - Pu| = 8.9e-15
  <Pu, (I-P)u>/|u|^2 = -5.0e-17, Pythagoras defect = 0.0e+00
random field, max|div| after projection, measured by each discrete divergence:
   projector                 spectral div    central div
   spectral                  1.20e-13        7.79e+01
   spectral, naive Nyquist   3.64e+01        9.01e+01
   central-difference        2.64e+02        5.46e-14
   course project_spectral   1.41e-13        7.79e+01   (course divergence())
checkerboard p = (-1)^(i+j): |central grad p|_max = 0.0e+00
Taylor-Green, nu = 0.05, t = 10.0: E/E0 = 0.13533528323661, exact exp(-4 nu t) = 0.13533528323661
dimensionless E/U^2 at t* = 3: case A (L = 2pi, U = 1, Re 200) 0.059819913389
                              case B (L = 1,  U = 3, Re 200) 0.059819913389
                              case C (L = 2pi, U = 1, Re 50) 0.000352521639
  max |A - B| over the run = 2.8e-16
  energy budget dE/dt = -0.02303885, -2 nu Omega = -0.02303885
```

Each projector zeroes its *own* divergence to roundoff and leaves O(10²)
in the other's. Cases A and B differ in length, velocity, viscosity and
time step by factors of 2π and 3, but have the same Re: their
dimensionless energy histories agree to 2.8×10⁻¹⁶, which is dynamic
similarity verified to roundoff. Case C (Re = 50) is a different flow.

### Exercises

1. Show P(k) is the orthogonal projector onto the plane ⊥ k and that its
   trace is d − 1 (d = dimension): the number of transverse polarizations.
2. Prove that ⟨u, (u·∇)u⟩ = 0 for divergence-free periodic u, and explain
   why the 2/3 rule is needed for the discrete version.
3. Build the MAC-grid projection (u on vertical faces, v on horizontal
   faces, p at centres) and show DG is the 5-point Laplacian with no
   checkerboard mode.
4. Using `SpectralNS2D`, measure the enstrophy decay in 2D at Re = 2000 and
   compare with energy: which one cascades?

<details><summary>Answers and hints</summary>

1. P = I − k̂k̂ᵀ: eigenvalues 1 (multiplicity d − 1) and 0.
2. ∫uᵢ uⱼ ∂ⱼuᵢ = ½∫uⱼ∂ⱼ|u|² = −½∫|u|²∇·u = 0. Aliased products break the
   integration-by-parts identity on the grid.
3. Staggering makes D and G compact one-cell differences, and
   DG = 5-point Laplacian.
4. In 2D, energy is nearly conserved at high Re (inverse cascade) while
   enstrophy is dissipated (forward cascade).
</details>

### Test sketch

```python
w, g = solenoidal(psi), gradient(phi)
assert max_abs(Spectral.project(w + g) - w) < 1e-10
for P in projectors: assert max_abs(P.divergence(*P.project(ru, rv))) < 1e-9
assert max_abs(NaiveSpectral.divergence(*NaiveSpectral.project(ru, rv))) > 1
assert abs(TG_energy_ratio(t=10) - exp(-4*nu*10)) < 1e-12
assert max_abs(run_case(2*pi, 1, Re=200) - run_case(1, 3, Re=200)) < 1e-12
```

---

## Chapter 10 — Lid-Driven Cavity: the Ghia Benchmark

### Theory

**The problem.** Unit square, no-slip walls, top lid sliding at U. The
steady solution at moderate Re is a primary vortex displaced toward the
lid's downstream corner, with weak secondary eddies in the bottom corners.
The two upper corners are **singular**: the velocity jumps from U to 0, so
vorticity and pressure blow up like 1/r there. Every discretization error
norm that includes the corners converges slowly; benchmarks therefore
compare *interior* quantities.

**Ghia, Ghia & Shin (1982)** solved the vorticity–streamfunction equations
with a coupled strongly implicit multigrid method on 129×129 grids
(257×257 at the highest Re) and tabulated u along the vertical centreline
and v along the horizontal centreline for Re = 100…10000. Those tables
are the field's standard sanity check, accurate to ~1% at Re = 100;
later spectral computations (Botella & Peyret 1998) are more precise.

**Vorticity–streamfunction.** In 2D, u = ∂ψ/∂y, v = −∂ψ/∂x satisfies
∇·u = 0 identically, ω = −∇²ψ, and

    ∂ω/∂t + u·∇ω = (1/Re)∇²ω.

Pressure disappears; the price is a vorticity boundary condition. Thom's
formula follows from a Taylor expansion of ψ normal to the wall with
ψ = 0 and ∂ψ/∂n = wall velocity: ω_wall = −2ψ₁/h² (− 2U/h at the lid). Each
pseudo-time step solves ∇²ψ = −ω exactly with the DST solver of §8 — the
`PoissonSolver` interface again.

**What the course's Ch10 computes.** The course's cavity is a
primitive-variable fractional step (DOCUMENTATION.md is right; the code
comment that called it vorticity–streamfunction was wrong and is fixed).
Its 80 steps reach t = 0.052 at Re = 10 — five thousandths of a viscous
time L²/ν — so its output is the lid's boundary layer spinning up, not the
cavity vortex. Its 30-iteration Jacobi pressure solve and the operator
mismatch of §9 also leave a large divergence near the walls.

### Worked example

```
course Ch10 cavity: Re = U L / nu = 10, t_end = 0.0521 (viscous time L^2/nu = 10), max|div u| interior = 12.86
  min u on the vertical centerline = -0.0317; steady Re = 10 (vorticity-streamfunction, N = 32, t = 3.9): -0.2059
Re = 100, N = 32: psi_min = -0.100381 (Ghia -0.103423), max|u - Ghia| = 0.0089, max|v - Ghia| = 0.0086, pseudo-time 31.2 [0.4 s, one run]
Re = 100, N = 64: psi_min = -0.102723 (Ghia -0.103423), max|u - Ghia| = 0.0028, max|v - Ghia| = 0.0059, pseudo-time 31.7 [2.4 s, one run]
   y       u (Ghia)    u (N=64)
  1.0000    1.00000    1.00000
  0.9688    0.78871    0.79001
  0.9531    0.68717    0.68843
  0.7344    0.00332    0.00256
  0.5000   -0.20581   -0.20719
  0.2813   -0.15662   -0.15523
  0.1016   -0.06434   -0.06334
  0.0625   -0.04192   -0.04127
  0.0000    0.00000    0.00000
Richardson-extrapolated psi_min (O(h^2)): -0.103504
```

At N = 64 the centreline velocities agree with Ghia's table to 0.003 (u)
and 0.006 (v), and Richardson extrapolation of ψ_min lands within 0.1% of
Ghia's −0.103423. The course's Ch10 profile, by contrast, has a
centreline minimum of −0.032 where the steady Re = 10 flow has −0.206.

### Exercises

1. Derive Thom's formula including the lid term, and the second-order
   Wood/Jensen variant.
2. Run the vorticity solver at Re = 400 and 1000 and compare with Ghia's
   tables; what grid do you need for 1% agreement?
3. Estimate how many of the course's `lid_driven_step` calls are needed to
   reach steady state at Re = 10, and what that costs at the course's
   ~1.6 ms per step (80 steps in 127 ms in one run).
4. Why is pseudo-time marching with explicit Euler a poor steady-state
   solver at high Re, and what replaces it?

<details><summary>Answers and hints</summary>

1. At the lid, ψ₁ = ψ₀ − hψ_y + (h²/2)ψ_yy + …, with ψ₀ = 0, ψ_y = U and
   ψ_yy = −ω (ψ_xx = 0 along the wall), so ω = −2ψ₁/h² − 2U/h.
2. Expect to need 128² or finer; compare the boundary-layer thickness
   ~Re^{−1/2} with h.
3. The Re = 10 run above was steady at t ≈ 3.9; with the course's
   Δt = 6.5×10⁻⁴ that is ~6000 steps, ~10 s at ~1.6 ms per step.
4. Δt is capped by diffusion (h²Re) and advection (h); Newton–Krylov
   with a multigrid preconditioner solves the steady equations directly.
</details>

### Test sketch

```python
psi, ucl, vcl, _ = cavity_vorticity_streamfunction(64, Re=100, poisson=DSTDirect())
assert max(abs(interp(GHIA_Y, y, ucl) - GHIA_U)) < 0.005
assert max(abs(interp(GHIA_X, y, vcl) - GHIA_V)) < 0.01
assert abs(psi_min(64) - GHIA_PSI_MIN) * 2.5 < abs(psi_min(32) - GHIA_PSI_MIN)
```

---

## Chapter 11 — Timestep Budgets; Diffusion as Imaginary-Time Schrödinger

### Theory

**Two walls.** Explicit advection needs Δt ≤ C·Δx/U; explicit diffusion
needs Δt ≤ Δx²/(4ν) in 2D. The second is the expensive one: halving Δx
quarters Δt, so reaching a fixed physical time costs ×16 per refinement in
2D (×32 in 3D). The remedies treat diffusion implicitly or exactly:
Crank–Nicolson plus a multigrid solve each step, IMEX Runge–Kutta, or — on
periodic grids — an **integrating factor**, multiplying each Fourier mode by
e^{−ν|k|²Δt}, which is exact and unconditionally stable. The remaining
limit is advective, and that one is physical (information speed).

**Diffusion is Schrödinger in imaginary time.** Substituting t = −iτ
(Wick rotation) in iψ_t = (−½∇² + V)ψ gives

    ∂ψ/∂τ = ½∇²ψ − Vψ,

a diffusion equation with ν = ½ (ħ/2m) and a position-dependent
sink/source V. Expanding in eigenstates, e^{−Hτ}ψ = Σ cₙe^{−Eₙτ}φₙ: after
normalization, every excited component decays relative to the ground state
like e^{−(Eₙ − E₀)τ}, so **imaginary-time propagation is a power iteration
for the ground state** (Kosloff & Tal-Ezer 1986), with the energy error
⟨H⟩ − E₀ ∝ e^{−2(E₁ − E₀)τ}. Its stochastic version is diffusion Monte
Carlo (Feynman–Kac: random walkers diffusing with ν = ½ and branching at
rate V). The free heat kernel, a Gaussian of variance 2ντ, is the free
propagator continued to imaginary time — in signal-processing terms, the
heat equation is a Gaussian low-pass filter whose bandwidth shrinks as
1/√τ.

Two consequences carry over from fluids:

- **The same CFL wall.** Explicit Euler for ψ_τ = −Hψ is stable iff
  Δτ·λ_max(H) ≤ 2; on a grid λ_max ≈ 4/Δx² + max V, i.e. Δτ = O(Δx²) — the
  diffusive limit, made slightly worse by the potential.
- **The same cure.** Split-operator e^{−VΔτ/2}e^{−TΔτ}e^{−VΔτ/2} with T
  applied in Fourier space is unconditionally stable. Its fixed point is
  the ground state of a modified Hamiltonian H + O(Δτ²); because the energy
  is variational (error quadratic in the state error), ⟨H⟩ at that state
  is wrong only by **O(Δτ⁴)**.

### Worked example

```
explicit FTCS diffusion to t = 0.1 at nu = 0.05 on [0,1]^2 (dt = dx^2/(4 nu)):
     n     steps        cell-updates
    32        21            21,504
    64        82           335,872   (x16)
   128       328         5,373,952   (x16)
   256      1311        85,917,696   (x16)
integrating-factor step at 100x the FTCS limit: error vs exact semi-discrete decay 9.4e-17
imaginary-time split operator, 2D oscillator: E(dtau=0.02) - 1 = 1.25e-09, E(dtau=0.01) - 1 = 7.84e-11 (ratio 15.9; O(dtau^4) -> 16)
  Richardson (quartic) E0 = 1.000000000000 (exact 1)
  log-slope of E(tau) - E0 between tau = 1.5 and 3.5: -2.0146 (theory -2 (E1 - E0) = -2)
explicit Euler in imaginary time, 2/lambda_max = 2/(4/dx^2 + max V) = 0.01562 (kinetic part alone: dx^2/2 = 0.03125)
  max|psi| after 300 steps: at 0.95x 2.30e-04, at 1.1x 8.55e+09
```

The 2D oscillator (E₀ = 1, E₁ − E₀ = 1) relaxes from a displaced Gaussian
with the predicted rate 2(E₁ − E₀); the ratio 15.9 between the Δτ = 0.02
and 0.01 energy errors is the O(Δτ⁴) law, and quartic Richardson gives
E₀ to 12 digits. Explicit Euler survives just under 2/λ_max and explodes
just above it. The course's Ch11 headroom calculation uses
Δt = 0.2Δx²/ν: that budget is the diffusive wall, and an integrating
factor would move it to the advective one (×6.4 at that resolution).

### Exercises

1. Show that the course's Ch11 step (FTCS diffusion + spectral projection)
   has Δt_diff/Δt_adv = 0.2/(0.4·n·ν) and find the n where diffusion stops
   being the binding limit.
2. Prove that the Strang imaginary-time energy error is O(Δτ⁴) by writing
   ψ* = φ₀ + Δτ²χ and expanding ⟨H⟩.
3. Find the first excited state of the 2D oscillator by imaginary time with
   the ground state projected out each step (Gram–Schmidt), and relate it
   to deflation in power iteration.
4. Write the diffusion Monte Carlo algorithm for V = x²/2 and estimate E₀
   from the growth rate of the walker population.

<details><summary>Answers and hints</summary>

1. Δt_diff = 0.2Δx²/ν, Δt_adv = 0.4Δx/U; equal when Δx = 2ν/U, i.e.
   n = 1/(2ν) = 10 for ν = 0.05: diffusion binds at every n ≥ 10.
2. ⟨H⟩ = E₀ + Δτ⁴⟨χ|H − E₀|χ⟩ + O(Δτ⁶); the linear term vanishes by
   stationarity.
3. Projecting out φ₀ leaves E₁ as the slowest-decaying component — exactly
   deflated power iteration.
4. Walkers diffuse with variance Δτ per step and are replicated with
   weight e^{−(V − E_T)Δτ}; adjust E_T to keep the population constant;
   its average is E₀.
</details>

### Test sketch

```python
assert all(abs(work(2n)/work(n) - 16) < 0.5 for n in (32, 64, 128))
assert max_abs(if_step(q0, dt=100*dt_ftcs) - exact_decay(q0)) < 1e-14
assert abs(richardson4(E(dtau=.02), E(dtau=.01)) - 1.0) < 1e-9
assert abs(log_slope(E(tau) - E0) + 2.0) < 0.02
assert explicit_growth(0.95 * 2/lam_max) < 10 < 1e3 < explicit_growth(1.1 * 2/lam_max)
```

---

## Chapter 12 — Profiling: Hotspots, Amdahl, and Bugs a Profiler Cannot See

### Theory

**Deterministic vs sampling profilers.** `cProfile` instruments every
Python call (exact counts, distorted timings for tiny functions);
sampling profilers (py-spy, Scalene) interrupt periodically and see
native frames too, with negligible overhead. For NumPy code the hotspot is
usually one function whose time is spent inside C loops — exactly what
cProfile's *tottime* attributes to the Python function that issued them.

**Amdahl's law.** If a fraction f of the run is spent in the hotspot and
you make it s× faster, the whole run speeds up by 1/((1 − f) + f/s). Even an
infinitely fast replacement is bounded by 1/(1 − f). Profile first so f is
measured, not guessed.

**Roofline.** A kernel with arithmetic intensity I (flops/byte) on a
machine with peak P flop/s and bandwidth B bytes/s runs at most
min(P, I·B). Stencils (I ≈ 0.1) sit far left: they are bandwidth-bound,
which is why float32 (half the bytes), fused loops and cache blocking pay
off and why more flops (higher-order stencils) are nearly free.

**What profilers cannot see.** A profiler tells you where time goes, not
whether the answer is right. Swapping the course's 25-sweep Jacobi
pressure solve for an exact DST solve (a drop-in with the same signature,
monkey-patched into `main.py`) makes the step faster *and* leaves the
maximum divergence unchanged, because the error is not in the solver but
in the operator mismatch of §9 (5-point Laplacian for p, central D and G
for u) and in the corner singularities. The interior divergence does
improve 8×. Correctness tests (Ch10's Ghia comparison, Ch9's divergence
check) must sit beside performance tests in CI.

### Worked example

```
cProfile self-time: top = jacobi_poisson with 71% of the run
(one run) 25 steps: Jacobi(25 its) 41.3 ms, DST exact 23.3 ms; Amdahl bound with an infinitely fast solver 1/(1-f) = 3.5x
max|div u| after 25 steps: Jacobi(25) 21.32, DST exact 21.33  (away from walls: 3.15e-03 vs 3.86e-04)
```

The hotspot identification and the divergence numbers are deterministic and
asserted; the timings are one run. Replacing 71% of the time with a solver
that is itself not free gives 1.8× (one run), within the 3.5× Amdahl bound.

### Exercises

1. Profile `demo_timestep_budget` and decide whether FFT plan reuse
   (`scipy.fft` workers, or a cached `pyfftw` plan) can matter by Amdahl.
2. Measure the achieved bandwidth of the course's float64 and float32
   stencils and place them on a roofline for your machine.
3. Add a CI test that fails if the cavity's interior divergence after 25
   steps exceeds 10⁻³, and show it catches a regression to 10 Jacobi
   iterations.

<details><summary>Answers and hints</summary>

1. Compare FFT tottime to the step total; if FFTs are < 50% of the step,
   even free FFTs give < 2×.
2. Bytes ≈ (5 reads + 1 write) × 8 (or 4) × cells per call.
3. Interior divergence tracks the pressure solver's residual, which
   grows as the sweep count drops; measure both and set the threshold
   between them.
</details>

### Test sketch

```python
stats = profile(lambda: run_cavity(25))
assert top_tottime(stats) == "jacobi_poisson"
with monkeypatch(course, "jacobi_poisson", dst_pressure):
    u2, v2 = run_cavity(25)
assert interior_div(u2, v2) * 5 < interior_div(*run_cavity(25))
```

---

## Further reading

- G. K. Batchelor, *An Introduction to Fluid Dynamics* (1967).
- S. B. Pope, *Turbulent Flows* (2000); U. Frisch, *Turbulence: The Legacy
  of A. N. Kolmogorov* (1995).
- J. H. Ferziger and M. Perić, *Computational Methods for Fluid Dynamics*,
  3rd ed. (2002).
- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial
  Differential Equations* (2007); *Finite Volume Methods for Hyperbolic
  Problems* (2002).
- R. Courant, K. Friedrichs and H. Lewy, "Über die partiellen
  Differenzengleichungen der mathematischen Physik", *Math. Annalen* (1928).
- P. D. Lax and R. D. Richtmyer, "Survey of the stability of linear finite
  difference equations", *Comm. Pure Appl. Math.* (1956).
- S. K. Godunov, "A difference method for numerical calculation of
  discontinuous solutions of the equations of hydrodynamics", *Mat. Sb.* (1959).
- D. M. Young, *Iterative Solution of Large Linear Systems* (1971); Y. Saad,
  *Iterative Methods for Sparse Linear Systems*, 2nd ed. (2003).
- W. L. Briggs, V. E. Henson and S. F. McCormick, *A Multigrid Tutorial*,
  2nd ed. (2000); A. Brandt, "Multi-level adaptive solutions to
  boundary-value problems", *Math. Comp.* (1977).
- L. N. Trefethen, *Spectral Methods in MATLAB* (2000); C. Canuto,
  M. Y. Hussaini, A. Quarteroni and T. A. Zang, *Spectral Methods:
  Fundamentals in Single Domains* (2006).
- S. A. Orszag, "On the elimination of aliasing in finite-difference
  schemes by filtering high-wavenumber components", *J. Atmos. Sci.* (1971).
- A. J. Chorin, "Numerical solution of the Navier–Stokes equations",
  *Math. Comp.* (1968).
- F. H. Harlow and J. E. Welch, "Numerical calculation of time-dependent
  viscous incompressible flow of fluid with free surface", *Phys. Fluids* (1965).
- J. Stam, "Stable fluids", *SIGGRAPH* (1999).
- U. Ghia, K. N. Ghia and C. T. Shin, "High-Re solutions for incompressible
  flow using the Navier–Stokes equations and a multigrid method",
  *J. Comput. Phys.* (1982).
- O. Botella and R. Peyret, "Benchmark spectral results on the lid-driven
  cavity flow", *Computers & Fluids* (1998).
- R. Kosloff and H. Tal-Ezer, "A direct relaxation method for calculating
  eigenfunctions and eigenvalues of the Schrödinger equation on a grid",
  *Chem. Phys. Lett.* (1986).
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.
  (2002) — iterative refinement and mixed precision.
- S. Williams, A. Waterman and D. Patterson, "Roofline: an insightful
  visual performance model for multicore architectures", *CACM* (2009).
- M. Gorelick and I. Ozsvald, *High Performance Python*, 2nd ed. (2020).
- C. R. Harris et al., "Array programming with NumPy", *Nature* (2020).
