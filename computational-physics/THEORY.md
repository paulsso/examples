# Advanced Computational Physics in C — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) is the course text: what each chapter
computes and which analytic result it is checked against. This companion
goes one level down: **why** the numbers come out the way they do, what the
error terms are, which invariants the algorithms preserve or break, and
how production codes handle the same problems. Each chapter below keeps the
course's numbering and has four parts: *Theory*, *Worked example*,
*Exercises*, and a *Test sketch*.

Every worked example lives in [`theory_examples.c`](theory_examples.c)
and asserts its own result, in the same PASS/FAIL style as `main.c`:

```bash
make theory     # builds theory_examples.c with the course's CFLAGS and runs it
                # -> theory scorecard: 85 / 85 checks passed   (~3 s)
```

All output quoted below is copied from that run; it is deterministic
(seeded xorshift64*). Natural units ħ = m = 1, k_B = 1, as in the course.

The examples are organized around four small C "vtables" (structs of
function pointers), because the same question gets asked of several
methods:

| Interface | Implementations | Used in |
|---|---|---|
| `Integrator` — one step of y′ = f(y) | explicit Euler, symplectic Euler, velocity Verlet, RK4, Yoshida-4 | §3, §6, §8 |
| `System` — the vector field (and, if separable, ∂T/∂p, ∂U/∂q) | oscillator, pendulum, Kepler, Lotka–Volterra, Van der Pol, Lorenz + tangent space | §3, §5, §6, §8 |
| `Sampler` — one Monte Carlo sweep | Metropolis, Wolff cluster | §10 |
| `Propagator` — one step of iψ_t = Hψ | Crank–Nicolson, split-operator (FFT) | §12 |

---

## Table of Contents

1. [Floating point & finite differences](#chapter-1--floating-point--finite-differences)
2. [Linear algebra: Ax=b and eigenvalues](#chapter-2--linear-algebra-axb-and-eigenvalues)
3. [ODE integrators: order, symplecticity, shadow Hamiltonians](#chapter-3--ode-integrators-order-symplecticity-shadow-hamiltonians)
4. [Normal modes and the dispersion relation](#chapter-4--normal-modes-and-the-dispersion-relation)
5. [The nonlinear pendulum](#chapter-5--the-nonlinear-pendulum)
6. [Coupled nonlinear systems](#chapter-6--coupled-nonlinear-systems)
7. [The logistic map: Feigenbaum and Lyapunov](#chapter-7--the-logistic-map-feigenbaum-and-lyapunov)
8. [Lorenz: the Lyapunov spectrum](#chapter-8--lorenz-the-lyapunov-spectrum)
9. [Information theory: Shannon, KL, free energy](#chapter-9--information-theory-shannon-kl-free-energy)
10. [The 2D Ising model](#chapter-10--the-2d-ising-model)
11. [Quantum stationary states](#chapter-11--quantum-stationary-states)
12. [Quantum dynamics: unitarity and transmission](#chapter-12--quantum-dynamics-unitarity-and-transmission)
13. [Further reading](#further-reading)

---

## Chapter 1 — Floating Point & Finite Differences

### Theory

**The rounding model.** IEEE-754 binary64 guarantees that every basic
operation is correctly rounded: fl(a ∘ b) = (a ∘ b)(1 + δ) with
|δ| ≤ u = 2⁻⁵³. The course's ε = 2⁻⁵² is the *spacing* of doubles at 1;
u = ε/2 is the *unit roundoff*. All error analysis below is bookkeeping
of those δ's.

**Cancellation is a conditioning statement.** The relative condition number
of a − b is (|a| + |b|)/|a − b|. For (1 + 10⁻¹⁵) − 1 it is ~2×10¹⁵, so the
representation error of the input 1 + 10⁻¹⁵ (one ulp ≈ 2.2×10⁻¹⁶) is
amplified into the 11% error the course measures. The subtraction itself
is exact (Sterbenz lemma); the damage was done when 1 + 10⁻¹⁵ was rounded.

**The optimal step.** A difference quotient carries two errors with
opposite h-dependence. For the forward difference

    D₊(h) = (f(x+h) − f(x))/h = f′ + (h/2) f″ + O(h²),

each function value has relative error ≲ u, and the division by h turns
that into ≈ 2u|f|/h. Total error model:

    E₊(h) ≈ (h/2)|f″| + 2u|f|/h      ⇒  h* = 2√(u|f|/|f″|) ~ ε^{1/2},  E₊* ~ ε^{1/2}
    E₀(h) ≈ (h²/6)|f‴| + u|f|/h      ⇒  h* = (3u|f|/|f‴|)^{1/3} ~ ε^{1/3}, E₀* ~ ε^{2/3}

for the central difference. The general law: a method of order p has
h* ~ ε^{1/(p+1)} and best error ~ ε^{p/(p+1)}. Richardson extrapolation
(4D₀(h/2) − D₀(h))/3 cancels the h² term, so p = 4, h* ~ ε^{1/5}, best
error ~ ε^{4/5} ≈ 10⁻¹³. (The program's model uses the conservative ε in
place of u; that is a factor-2 shift in the predicted h*, invisible on a
log plot.)

Two production tricks remove the rounding term altogether: the
**complex-step derivative** f′(x) ≈ Im f(x + ih)/h (no subtraction, so
h = 10⁻²⁰⁰ works for real-analytic f), and **automatic differentiation**
(the forward-mode chain rule used in §7's Newton iteration).

**Spectral view.** On a grid, the central difference acting on e^{ikx}
multiplies it by i sin(kh)/h instead of ik: the *modified wavenumber*.
Every finite-difference operator is a filter whose transfer function
agrees with the exact one only for kh ≪ 1. The same function reappears as
the lattice dispersion relation in §4 and §11.

**Summation.** Recursive summation of n terms has error bounded by
(n − 1)u Σ|xᵢ|; Kahan's compensated summation carries the lost low-order
bits in a second variable and achieves 2u Σ|xᵢ| + O(nu²), independent of
n. Pairwise summation (what numpy uses) gets O(u log n). The same
pathology hits the one-pass variance ⟨x²⟩ − ⟨x⟩² (the Ising specific heat
of Chapter 10): its condition number is ~(mean/std)². Welford's update
mₖ = mₖ₋₁ + (x − mₖ₋₁)/k, M₂ += (x − mₖ₋₁)(x − mₖ) is backward stable.

### Worked example

`scan_h()` scans h = 10^{−j/8} and records the mean |error| of d/dx sin
over 64 points x ∈ [0.5, 1.5) (averaging over x turns the rounding noise
into a smooth curve that can be compared with the deterministic model):

```
error of d/dx sin at x=1 vs step h:
     h        forward     central     Richardson
  1e-01   4.294e-02   9.001e-04   1.125e-07
  1e-03   4.208e-04   9.005e-08   3.542e-14
  1e-05   4.207e-06   1.114e-11   1.106e-11
  1e-07   4.183e-08   1.943e-10   9.345e-10
  1e-09   5.254e-08   2.970e-09   7.698e-08
  1e-11   1.169e-06   1.169e-06   1.169e-06
  1e-13   7.339e-04   1.788e-04   9.190e-04
mean |error| over x in [0.5, 1.5):
forward : best h = 1.00e-08 (model 2.98e-08), best error = 4.45e-09 (model 2.40e-08)
central : best h = 5.62e-06 (model 1.01e-05), best error = 3.19e-12 (model 2.65e-11)
Richardson: best h = 1.78e-03 (~eps^(1/5) = 7.40e-04), best error = 2.95e-14
```

The V-shapes are the two error terms crossing. The model is a bound, so
the measured minimum sits below it (rounding errors partially cancel on
average), but h* lands where predicted. Below h ≈ 10⁻¹¹ all three rules
give the *same* error, because they are all measuring the same rounding
noise divided by h. The course's Ch1 checks used h = 10⁻³ and 5×10⁻⁴,
safely on the truncation side, which is why its ratios came out 2.00 and
4.00.

Summation and variance:

```
sum of 1e7 x 0.1: naive = 999999.9998389754 (err 1.61e-04), Kahan = 1000000.0000000000 (err 0.00e+00)
variance of 1e9 + {4,7,13,16} (exact 22.5): naive -128.000, Welford 22.500000
```

A *negative* variance from the textbook formula: the two terms are
~10¹⁸, whose ulp is 128.

### Exercises

1. Show that the forward difference cannot beat ~10⁻⁸ relative error in
   double precision no matter how h is chosen, and that this is *why*
   finite-difference Jacobians in Newton solvers use h ≈ √ε·max(|x|, 1).
2. Implement the complex-step derivative for sin and verify 10⁻¹⁶ accuracy
   at h = 10⁻³⁰. Why does it fail for |x|?
3. Explain why `x0 + h` should be replaced by `volatile double t = x0 + h; h = t - x0;`
   in production finite-difference code.
4. Derive the condition number of the one-pass variance and estimate the
   number of correct digits left for the shifted data above.

<details><summary>Answers and hints</summary>

1. E₊* = 2√(u|f||f″|) ~ 10⁻⁸ for O(1) data. Using √ε·|x| makes the
   *relative* perturbation of x constant, which keeps the rounding term
   balanced against truncation for any scale of x.
2. Im sin(x + ih) = cos x sinh h; for h = 10⁻³⁰, sinh h/h = 1 exactly in
   double. |x| is not analytic, so the complex extension is meaningless.
3. x0 + h is rounded, so the step actually taken differs from h by up to
   u|x0|; recomputing h from the rounded point makes the denominator
   consistent with the numerator.
4. κ ≈ 2 mean²/var ≈ 2×10¹⁸/22.5 ~ 10¹⁷ > 1/u: no correct digits, as
   the −128 shows.
</details>

### Test sketch

```c
// GIVEN f = sin at x in [0.5, 1.5)
// WHEN  h is scanned over 10^(-j/8)
// THEN  argmin h of the central-difference error is within 10x of cbrt(3 eps |f/f'''|)
assert(within_factor(best_h(d_central), cbrt(3*DBL_EPSILON*f/f3), 10));
// Kahan is exact for 1e7 * 0.1; naive is off by > 1e-5
assert(fabs(kahan_sum(0.1, 10000000) - 1e6) <= ulp(1e6));
assert(fabs(welford_var(shifted) - 22.5) < 1e-6);
```

---

## Chapter 2 — Linear Algebra: Ax=b and Eigenvalues

### Theory

**Backward stability of LU.** Gaussian elimination with partial pivoting
computes x̂ that exactly solves (A + δA)x̂ = b with
‖δA‖ ≤ c·n·u·ρ‖A‖, where ρ is the *growth factor* (largest intermediate
entry over largest entry of A). Partial pivoting bounds ρ ≤ 2ⁿ⁻¹
(Wilkinson's example attains it), but for matrices that occur in practice
ρ is O(1) to O(√n). Then the forward error obeys

    ‖x̂ − x‖/‖x‖ ≲ κ(A) · ‖δA‖/‖A‖ ~ κ(A)·n·u,   κ(A) = ‖A‖‖A⁻¹‖.

The algorithm controls the *backward* error; the *problem* (through κ)
decides how much of it reaches the answer. The Hilbert matrix
Hᵢⱼ = 1/(i + j + 1) is the standard demonstration: κ grows like e^{3.5n}.

**Eigenvalue iterations.** For symmetric A with eigenpairs (λⱼ, vⱼ) and
start vector v = Σcⱼvⱼ, power iteration gives Aᵏv ∝ v₁ + Σ(cⱼ/c₁)(λⱼ/λ₁)ᵏvⱼ.
The vector error decays like |λ₂/λ₁|ᵏ, and because the Rayleigh quotient
is *stationary* at an eigenvector, the eigenvalue error decays like the
*square*, |λ₂/λ₁|²ᵏ. Inverse iteration is power iteration on (A − σI)⁻¹:
rate |(λ₁ − σ)/(λ₂ − σ)|², which is arbitrary fast for a good shift.
Rayleigh-quotient iteration updates σ to the current Rayleigh quotient
every step and converges **cubically** for symmetric matrices — the error
exponent triples per iteration.

**Jacobi.** A plane rotation in the (p, q) plane chosen to zero a_pq
leaves the Frobenius norm invariant and moves exactly 2a_pq² from the
off-diagonal into the diagonal: off(A′)² = off(A)² − 2a_pq². Cyclic sweeps
converge, and asymptotically quadratically: off_{k+1} ≤ C·off_k²/δ where δ
is the minimum eigenvalue gap (Henrici; Schönhage). A sweep costs n²/2
rotations of O(n) each, ~4n³ flops with eigenvectors, and typically
5–10 sweeps are needed — an order of magnitude more than the production
route (Householder tridiagonalization, (4/3)n³, then QR, divide-and-conquer
or MRRR on the tridiagonal: LAPACK's `dsyev`, `dsyevd`, `dsyevr`). Jacobi
survives in practice for its *relative* accuracy on graded matrices
(Demmel–Veselić) and for its trivially parallel rotations.

**Sturm sequences.** For a symmetric tridiagonal T, the LDLᵀ factorization
of T − xI has pivots qᵢ = dᵢ − x − eᵢ₋₁²/qᵢ₋₁, and by Sylvester's law of
inertia the number of negative qᵢ equals the number of eigenvalues below x.
Bisection on that count finds any single eigenvalue in O(n) per step with
no matrix storage. In §11 this *is* the node theorem: for a discretized
Schrödinger operator, the count is the number of sign changes of the
solution at energy x.

### Worked example

```
Hilbert systems H x = H*1 solved by LU with partial pivoting:
   n    kappa_1(H)   forward err   err/(kappa*eps)   backward err
   4   2.837e+04    6.114e-13      9.704e-02         5.33e-17
   6   2.907e+07    5.260e-10      8.149e-02         0.00e+00
   8   3.387e+10    4.188e-07      5.569e-02         1.63e-16
  10   3.535e+13    3.184e-04      4.056e-02         7.58e-17
  12   3.832e+16    3.561e-01      4.186e-02         2.19e-16
```

The forward error tracks κ·ε with a constant ~0.05 over twelve orders of
magnitude, while the backward error (normwise residual) stays at the
roundoff level throughout. The n = 12 "solution" is 36% wrong and is
nevertheless the exact solution of a matrix within 2×10⁻¹⁶ of H.

```
power iteration: error ratio per step 0.883304, theory (lam9/lam10)^2 = 0.882957
inverse iteration: error ratio per step 0.06506, theory (lam1/lam2)^2 = 0.06511
Rayleigh-quotient iteration residuals |Av - sigma v|: 8.2e-01 1.9e-01 1.6e-02 1.2e-05 6.2e-15
Jacobi on a random 8x8 symmetric matrix, off(A) per sweep:
  4.7e+00 1.8e+00 5.2e-01 3.0e-02 2.6e-05 2.8e-11 4.5e-16
Sturm bisection, all 10 eigenvalues: max error 8.9e-16
```

Note the RQI residual exponents −5 → −15 (cubic, then floored by
roundoff) and the Jacobi off-norm exponents −5 → −11 → −16 (quadratic once
small). The power-iteration rate is the *square* of the eigenvalue ratio
of tridiag(−1, 2, −1) with n = 10, λₖ = 4 sin²(kπ/22): the ratio
λ₉/λ₁₀ is close to 1 because the top of the spectrum is flat — the same
flatness that is zero group velocity at the zone edge in §4.

### Exercises

1. Construct Wilkinson's matrix (1 on the diagonal, −1 below, 1 in the
   last column) and show the growth factor 2ⁿ⁻¹ with partial pivoting.
2. Why is the power-iteration eigenvalue error the square of the vector
   error? Prove it from the Rayleigh quotient's stationarity.
3. Classical Jacobi (always rotate the *largest* |a_pq|) converges
   linearly at least as fast as (1 − 2/(n(n−1)))^{1/2} per rotation. Prove
   it from off(A′)² = off(A)² − 2a_pq².
4. Use the Sturm count to find how many eigenvalues of the §11 box
   Hamiltonian lie below E = 100 without computing any of them.

<details><summary>Answers and hints</summary>

1. Every elimination step doubles the last column; partial pivoting does
   not swap because all subdiagonal entries have equal magnitude.
2. With v = v₁ + e, R(v) = λ₁ + eᵀ(A − λ₁)e/‖v‖², which is O(‖e‖²).
3. The largest of n(n−1)/2 squared pairs is at least the average:
   2a_pq² ≥ off(A)²·2/(n(n−1)).
4. Count negative pivots of T − 100·I: it is the number of levels with
   n²π²/2 < 100 on the lattice, i.e. 4 (n = 1..4; E₅ ≈ 123).
</details>

### Test sketch

```c
// LU is backward stable even when the forward error is huge
for n in {4..12}: x = lu_solve(hilbert(n), hilbert(n)*ones)
    assert(norm(b - H x) / (norm(H) norm(x)) < 10*eps)
    assert(norm(x - ones) <= n * cond1(H) * eps)
// iteration rates
assert(|ratio(power_errors) - (l2/l1)^2| < 1e-3)
// Jacobi agrees with Sturm bisection on any symmetric tridiagonal
assert(max|jacobi_eig(T) - sturm_eig(T)| < 1e-13)
```

---

## Chapter 3 — ODE Integrators: Order, Symplecticity, Shadow Hamiltonians

### Theory

**Local versus global error.** A one-step method Φ_h of order p has local
error ‖Φ_h(y) − φ_h(y)‖ = O(h^{p+1}) (φ is the exact flow). Summing
N = T/h local errors, each propagated by the flow's Lipschitz growth e^{Lt}
("Lady Windermere's fan"), gives a global error ≤ C(e^{LT} − 1)h^p/L. One
power of h is lost in the summation; e^{LT} is why no generic bound is
useful over long times — and for chaotic systems (§8) L is the Lyapunov
exponent, so the bound is sharp.

**Linear stability.** On y′ = λy a Runge–Kutta step multiplies by a
polynomial R(hλ). For the oscillator (λ = ±i), the energy is multiplied by
|R(ih)|² per step:

| Method | R(z) | \|R(ih)\|² | energy after n steps |
|---|---|---|---|
| explicit Euler | 1 + z | 1 + h² | (1 + h²)ⁿ — exponential growth |
| RK4 | 1 + z + z²/2 + z³/6 + z⁴/24 | 1 − h⁶/72 + h⁸/576 | slow monotone decay |

Neither has |R| = 1, so neither conserves anything quadratic. The course's
Ch3 numbers are predicted *exactly* by this table (worked example below).

**Symplecticity.** A map Φ is symplectic if DΦᵀ J DΦ = J,
J = [[0, I], [−I, 0]]; in one degree of freedom this is det DΦ = 1
(area preservation, the discrete Liouville theorem). Exact Hamiltonian
flows are symplectic. For separable H = T(p) + U(q) the *kick*
p ← p − h∇U(q) and the *drift* q ← q + h∇T(p) are each exact flows of a
Hamiltonian (U alone, T alone), hence symplectic, and so is any
composition: symplectic Euler (kick, drift), velocity Verlet (½kick,
drift, ½kick), and Yoshida's 4th-order triple jump Verlet(w₁h)
Verlet(w₀h) Verlet(w₁h) with w₁ = 1/(2 − 2^{1/3}), w₀ = −2^{1/3}w₁.

**Backward error analysis — why Verlet has a shadow Hamiltonian.** Write
the kick and drift as exponentials of Lie derivatives, e^{hD_U}, e^{hD_T}.
The symmetric Baker–Campbell–Hausdorff formula gives

    e^{(h/2)D_U} e^{hD_T} e^{(h/2)D_U} = exp( h D_{H̃} ),
    H̃ = H + h² [ {T,{T,U}}/12 − {U,{U,T}}/24 ] + O(h⁴),

i.e. **velocity Verlet is the exact time-h flow of a modified Hamiltonian
H̃** (as a formal series; truncating it optimally leaves an error
O(e^{−c/h}), Benettin–Giorgilli, Hairer–Lubich). Consequences:

- H̃ is conserved along the numerical trajectory, so H = H̃ − O(h²)
  oscillates with amplitude O(h²) and does **not drift** for exponentially
  long times;
- any first integral that comes from a symmetry the splitting respects
  is conserved *exactly* — the Kepler angular momentum below, by the
  discrete Noether theorem;
- the price is a phase error: the trajectory is right on a slightly wrong
  energy shell, so orbits precess. Energy is bounded; position error still
  grows linearly in t.

For the oscillator the shadow quantity can be found in closed form: the
Verlet map is the matrix [[1 − h²/2, h], [−h(1 − h²/4), 1 − h²/2]] with
determinant 1, and it preserves the quadratic form

    H̃ = ½ (p² + (1 − h²/4) q²)   exactly.

(Check against BCH: {T,{T,U}} = p², {U,{U,T}} = q², so
H̃_BCH = H + h²(p²/12 − q²/24) = (1 + h²/6)·[½(p² + (1 − h²/4)q²)] + O(h⁴):
the same invariant up to normalization.) Starting from (1, 0),
H − H̃ = h²q²/8 swings between 0 and h²/8, so the maximum relative error of
H is **exactly h²/4** — the 1.000×10⁻⁴ the course measured at h = 0.02.

For the pendulum, {T,{T,U}} = p² cos q and {U,{U,T}} = sin² q, so
H̃ = H + h²(p² cos q/12 − sin² q/24) + O(h⁴); the example checks that this
corrected energy is conserved to O(h⁴).

**How production codes use this.** Molecular dynamics (GROMACS, LAMMPS)
runs velocity Verlet / leapfrog, often with multiple time steps (r-RESPA,
itself a symmetric splitting). Planetary ephemerides use high-order
symplectic splittings (Wisdom–Holman maps split H into Kepler + perturbation).
Adaptive step size destroys symplecticity unless done by time
transformation (Sundman), which is why MD codes use fixed steps.

### Worked example

The integrators are interchangeable behind one interface:

```c
struct Integrator {
    const char *name; int order; int symplectic; int needs_separable;
    void (*step)(const Integrator *, const System *, double *y, double h);
};
static void verlet_step(const Integrator *self, const System *s, double *y, double h)
{
    (void)self;
    kick(s, y, h / 2);      /* p -= h/2 dU/dq */
    drift(s, y, h);         /* q += h   dT/dp */
    kick(s, y, h / 2);
}
static const Integrator *const ALL_INTEGRATORS[] =
    { &EULER, &SYMPEULER, &VERLET, &RK4, &YOSHIDA4 };
```

and one loop measures all five on the nonlinear pendulum (reference
solution: RK4 with 2×10⁵ steps):

```
global error at t = 10 (pendulum, theta0 = 1), h = 0.1, 0.05, 0.025:
  explicit Euler    errors 6.53e-01 2.98e-01 1.41e-01   measured order 1.08 (nominal 1)
  symplectic Euler  errors 2.81e-03 1.16e-03 5.43e-04   measured order 1.10 (nominal 1)
  velocity Verlet   errors 3.10e-03 7.75e-04 1.94e-04   measured order 2.00 (nominal 2)
  RK4               errors 4.52e-06 2.91e-07 1.85e-08   measured order 3.98 (nominal 4)
  Yoshida-4         errors 3.33e-05 2.08e-06 1.30e-07   measured order 4.00 (nominal 4)
local (one-step) error order from (1, 0.5):
  explicit Euler    local order 2.00 (theory 2)
  symplectic Euler  local order 1.99 (theory 2)
  velocity Verlet   local order 2.95 (theory 3)
  RK4               local order 5.01 (theory 5)
  Yoshida-4         local order 4.94 (theory 5)
```

(The local test starts at (1, 0.5); from (1, 0) the leading local-error
term of Yoshida-4 happens to vanish by symmetry and it measured 5.66 — a
reminder to test convergence orders from generic points.)

The shadow Hamiltonian and the amplification-factor predictions, on
exactly the course's Ch3 experiment (h = 0.02, 100 periods):

```
Verlet, oscillator, h = 0.02, 31415 steps:
  max relative error of H          = 1.000000e-04   (theory h^2/4 = 1.000000e-04)
  max relative drift of H~ = (p^2 + (1-h^2/4) q^2)/2 = 4.02e-14
Verlet, pendulum theta0 = 2, h = 0.05, 1e5 steps: max|dH| = 6.76e-04, max|dH~| (h^2-corrected) = 3.56e-07
  Euler: dE/E = 2.859248e+05, predicted (1+h^2)^n - 1          = 2.859248e+05
  RK4  : dE/E = -2.792305e-08, predicted (1-h^6/72+h^8/576)^n - 1 = -2.792305e-08
```

Every Ch3 number in DOCUMENTATION.md is now derived, not just measured:
2.9×10⁵ = (1 + h²)ⁿ − 1, 2.8×10⁻⁸ = 1 − |R(ih)|²ⁿ, 1.0×10⁻⁴ = h²/4.

Symplecticity as det DΦ (Richardson-extrapolated finite differences of
one step of the pendulum map):

```
det of the one-step Jacobian at (q,p) = (2, 0.3), h = 0.1:
  explicit Euler    det - 1 = -4.16e-03
  symplectic Euler  det - 1 = +1.91e-13   (symplectic)
  velocity Verlet   det - 1 = +4.42e-14   (symplectic)
  RK4               det - 1 = -6.22e-10
  Yoshida-4         det - 1 = +4.96e-13   (symplectic)
  (explicit Euler theory: h^2 cos q = -4.16e-03)
```

RK4 contracts phase-space area by O(h⁵) per step: tiny, but it never
averages out. Long-time Kepler (e = 0.6, 500 orbits) at a comparable
force budget (~2000 force evaluations per orbit, counting Verlet's
reusable end-of-step force once):

```
  velocity Verlet   max|dE| orbits 0-49: 3.66e-05, 450-499: 3.66e-05 (ratio 1.00); max|dL| 9.4e-14
  RK4               max|dE| orbits 0-49: 1.77e-06, 450-499: 1.71e-05 (ratio 9.68); max|dL| 3.0e-06
  Yoshida-4         max|dE| orbits 0-49: 3.94e-07, 450-499: 3.94e-07 (ratio 1.00); max|dL| 5.2e-14
```

RK4 starts 20× better than Verlet and degrades linearly (ratio ≈ 10 for
10× the time); extrapolating that line, it falls behind Verlet after
roughly 10³ orbits and keeps getting worse. Angular
momentum is conserved to roundoff by both splittings, because the kick
(a central force) and the drift each conserve q × p.

### Exercises

1. Derive |R(ih)|² for RK4 and confirm the h⁶/72 coefficient.
2. Show that symplectic Euler preserves
   H̃ = ½(p² + q²) − (h/2)pq exactly for the oscillator. Why is its error
   O(h) but still bounded?
3. Verlet with a variable step hₙ = h·g(qₙ) is not symplectic. Run the
   Kepler problem with g = r^{3/2} and watch the energy drift appear.
4. Prove that the composition Φ_{w₁h}Φ_{w₀h}Φ_{w₁h} of a symmetric
   second-order method is fourth order iff 2w₁ + w₀ = 1 and
   2w₁³ + w₀³ = 0.

<details><summary>Answers and hints</summary>

1. Re R(ih) = 1 − h²/2 + h⁴/24, Im R(ih) = h − h³/6; square and add.
2. The map is [[1 − h², h], [−h, 1]]; check MᵀQM = Q for
   Q = [[1, −h/2], [−h/2, 1]]. The invariant ellipse is tilted by O(h),
   so H oscillates with O(h) amplitude but cannot drift.
3. The modified-equation argument needs the same h every step; with
   hₙ depending on the state the composed map is no longer the flow of
   any fixed Hamiltonian.
4. The error of a symmetric method is odd in h: hᵖ⁺¹ terms add as
   Σwᵢ^{p+1}; the consistency condition is Σwᵢ = 1.
</details>

### Test sketch

```c
for each Integrator ig in ALL_INTEGRATORS:
    p = log2(err(ig, h=0.05) / err(ig, h=0.025))   // pendulum, t=10
    assert(|p - ig->order| < 0.15)
    if ig->symplectic: assert(|det(D step) - 1| < 1e-11)
// Verlet on the oscillator conserves (p^2 + (1-h^2/4) q^2)/2 to roundoff
assert(max_rel_drift(H_shadow) < 1e-12)
// Kepler: bounded energy error for symplectic methods, secular for RK4
assert(late_dE(VERLET) / early_dE(VERLET) < 1.5 && late_dE(RK4)/early_dE(RK4) > 5)
```

---

## Chapter 4 — Normal Modes and the Dispersion Relation

### Theory

**Normal modes are an eigenproblem.** For M q̈ = −K q with M diagonal
positive and K symmetric, substitute q = M^{−1/2}u: ü = −Du with
D = M^{−1/2} K M^{−1/2} symmetric. Its eigenvalues are ω², its
eigenvectors are the mode shapes, and the change of basis decouples the
system into independent oscillators. Energy splits mode by mode (each
mode is a conserved quantity of the linear system).

**Translation invariance diagonalizes it analytically.** For a ring of N
equal masses and springs, K is *circulant*, so the discrete Fourier
transform diagonalizes it; plugging qⱼ = e^{i(kj − ωt)} into
q̈ⱼ = qⱼ₊₁ − 2qⱼ + qⱼ₋₁ gives the **dispersion relation**

    ω(k)² = 2(1 − cos k) = 4 sin²(k/2),   k = 2πm/N.

- *Brillouin zone = Nyquist band.* k and k + 2π describe the same
  displacement pattern on the lattice: wavenumbers alias exactly as
  frequencies do under sampling. The zone edge k = π is the Nyquist
  frequency of the spatial sampling.
- *Group velocity* v_g = dω/dk = cos(k/2): 1 (the sound speed) for long
  waves, **zero at the zone edge** where neighbors move in antiphase and
  the wave is a standing Bragg wave.
- *Low-pass filter.* Driving at ω > 2 gives complex k: the response
  decays exponentially along the chain. The chain is a mechanical
  low-pass filter with cutoff ω = 2 — the same circuit as an LC ladder.
- *Fixed ends* replace the DFT by the discrete sine transform (DST-I),
  and k = πm/(N + 1): exactly Ch4's ω_m = 2 sin(mπ/(2(N + 1))).

**Two atoms per cell opens a gap.** Alternating masses m₁ < m₂ give a
2×2 problem per k with

    ω²± = s ± √(s² − 4 sin²(k/2)/(m₁m₂)),   s = 1/m₁ + 1/m₂,

an *acoustic* branch (ω → 0 as k → 0) and an *optical* branch, separated
at the zone edge by a gap (√(2/m₂), √(2/m₁)). No real k exists inside the
gap: it is a stop band (a phononic band gap; the electronic analog is the
band insulator, and the quantum version of this calculation is the
tight-binding model of §12's lattice).

**Complexity.** Jacobi on the full N×N matrix is O(N³); exploiting the
symmetry (FFT block-diagonalization) reduces a ring to N/c independent
c×c problems, O(N log N) — what every phonon code does in reciprocal space.

### Worked example

```
ring of 8: omega^2 = -0.0000 0.5858 0.5858 2.0000 2.0000 3.4142 3.4142 4.0000
fixed chain of 5: mode shapes vs sin(jk pi/(N+1)): max |1 - overlap| = 4.4e-16
diatomic ring (m = 1, 2): acoustic top 1.000000, optical bottom 1.414214, optical top 1.732051
  gap (1.0000, 1.4142) = (sqrt(2/m2), sqrt(2/m1)); max |omega^2 - theory| = 3.2e-14
```

The ring shows the zero mode (rigid translation, ω = 0 — the Goldstone
mode of translation symmetry) and the twofold ±k degeneracy of running
waves; the Jacobi eigenvectors of the fixed chain are the DST-I basis to
machine precision; all 32 diatomic eigenvalues land on the two branches.

### Exercises

1. Compute the density of states g(ω) = (2/π)/√(4 − ω²) for the
   monatomic chain and explain the van Hove singularity at ω = 2.
2. Show that a single *light* impurity mass produces a localized mode
   above the band edge ω = 2, while a heavy one does not.
3. With masses equal but alternating spring constants κ₁, κ₂, show the
   gap closes iff κ₁ = κ₂ (the SSH model's mechanical analog).
4. What does the course's `jacobi_eigenvalues` cost for N = 1000, and what
   would the FFT approach cost?

<details><summary>Answers and hints</summary>

1. g(ω) = (dω/dk)⁻¹/π per mode; v_g → 0 at the zone edge gives the
   1/√ singularity.
2. A *light* impurity has a frequency above the band edge 2 and its mode
   is exponentially localized; a heavy one sits inside the band and only
   resonates.
3. The 2×2 block has off-diagonal κ₁ + κ₂e^{−ik}; at k = π its modulus is
   |κ₁ − κ₂|.
4. ~10 sweeps × 4N³ ≈ 4×10¹⁰ flops vs O(N log N) ≈ 10⁴.
</details>

### Test sketch

```c
eig = jacobi_eig(ring_stiffness(8))
assert(sorted(eig) ~= sorted(4 sin^2(pi m / 8)), 1e-12)
assert(|overlap(mode_k, DST_I_k)| == 1 to 1e-12) for k in 1..5
d = jacobi_eig(mass_weighted(diatomic(1, 2, 16 cells)))
assert(no eigenvalue in (2/m2, 2/m1)) && assert(max(d) == 2(1/m1+1/m2))
```

---

## Chapter 5 — The Nonlinear Pendulum

### Theory

**From energy to an elliptic integral.** With θ̇²/2 − cos θ = −cos θ₀,
the quarter period is ∫₀^{θ₀} dθ/√(2(cos θ − cos θ₀)). The substitution
sin(θ/2) = k sin φ, k = sin(θ₀/2), maps it onto

    T = 4K(k),   K(k) = ∫₀^{π/2} dφ / √(1 − k² sin²φ).

**Small-amplitude series.** Expanding the integrand in k² and re-expanding
in θ₀:

    T/T₀ = 1 + θ₀²/16 + 11θ₀⁴/3072 + 173θ₀⁶/737280 + 22931θ₀⁸/1321205760 + …

The first correction is the classic "isochronism fails at second order".

**Separatrix.** As θ₀ → π, k′ = cos(θ₀/2) → 0 and K ≈ ln(4/k′), so
T ≈ 4 ln(8/(π − θ₀)): a logarithmic divergence. The motion spends almost
all its time creeping near the unstable equilibrium, where the
linearization has real exponents ±1 and escape is exponential — the
hallmark of a homoclinic orbit.

**AGM.** Gauss: K(k) = π/(2·AGM(1, k′)). The iteration aₙ₊₁ = (aₙ + bₙ)/2,
bₙ₊₁ = √(aₙbₙ) satisfies

    aₙ₊₁ − bₙ₊₁ = (√aₙ − √bₙ)²/2 = (aₙ − bₙ)² / (2(√aₙ + √bₙ)²),

so the gap is squared every step: quadratic convergence, 5 iterations from
|a − b| ~ 1 to 10⁻¹⁵ even at θ₀ = 3. The same iteration is the engine of
the Brent–Salamin algorithm for π.

**Why the trapezoid rule is spectrally accurate here.** The integrand is
π-periodic and analytic in a strip |Im φ| < d, with poles where
sin φ = ±1/k, i.e. d = arccosh(1/k). For periodic analytic integrands the
N-point rectangle rule has error equal to the aliased Fourier coefficients
at frequency 2N, which decay like e^{−2dN}. Near the separatrix d → 0 and
convergence slows dramatically — the singularity approaching the real axis
is the quadrature-side signature of the logarithmic divergence. Same
mechanism as spectral convergence in §12's split-operator method and as
the aliasing of a sampled band-limited signal.

### Worked example

```
AGM for k = sin(1.5): |a_n - b_n| = 9.3e-01 2.7e-01 2.3e-02 1.7e-04 9.8e-09   (5 iterations)
rectangle rule for K(k), error vs N:
   N    theta0=1      theta0=3
    4   1.66e-05      3.01e+00
    8   2.15e-10      9.24e-01
   16   0.00e+00      1.78e-01
   32   4.44e-16      1.24e-02
   64   6.66e-16      9.47e-05
  128   4.44e-16      7.75e-09
  256   0.00e+00      8.88e-16
  singularity distance from the real axis: 1.3652 (theta0=1), 0.0709 (theta0=3)
  predicted error ~ exp(-2 d N): N=64, theta0=3: 1.2e-04
theta0 = 0.5: T/T0 = 1.015852531101, series to theta^6 = 1.015852461921 (diff 6.9e-08, next term 6.8e-08)
theta0 = pi - 1e-4: T = 45.15912769, 4 ln(8/delta) = 45.15912765
```

The AGM gap goes 2.3×10⁻² → 1.7×10⁻⁴ → 9.8×10⁻⁹: exponents doubling.
The rectangle rule at θ₀ = 3 lands on e^{−2dN} (9.5×10⁻⁵ measured vs
1.2×10⁻⁴ predicted at N = 64). The series residual equals the next term
(6.9 vs 6.8×10⁻⁸). Chapter 5 of the course integrates the ODE with RK4 at
dt = 10⁻⁴ to verify T; the elliptic integral is the cheaper and more
accurate side of that comparison by many orders of magnitude.

### Exercises

1. Derive the θ₀²/16 term by Lindstedt–Poincaré perturbation theory of
   θ̈ + θ − θ³/6 = 0.
2. Show that for rotating orbits (E = θ̇²/2 − cos θ > 1) one revolution
   takes T = 2K(1/κ)/κ with κ² = (E + 1)/2.
3. Why does Gauss–Legendre quadrature do *worse* than the rectangle rule
   on this integrand for the same N at θ₀ = 1?
4. Locate the complex singularities of the pendulum solution θ(t) itself
   and relate their distance from the real axis to the decay rate of its
   Fourier series.

<details><summary>Answers and hints</summary>

1. Write ω = 1 + ω₂θ₀² and remove the secular term from the θ³ forcing:
   ω₂ = −1/16, so T/T₀ = 1 + θ₀²/16.
2. θ̇² = 4(κ² − sin²(θ/2)); with φ = θ/2 the revolution time is
   ∫₀^π dφ/(κ√(1 − sin²φ/κ²)) = 2K(1/κ)/κ.
3. Gauss–Legendre is optimal for polynomials on an interval; it ignores
   periodicity, so its error is set by the endpoints rather than by e^{−2dN}.
4. sin(θ/2) = k sn(t + K, k) has poles a distance K′(k) from the real
   axis; the coefficient of the n-th odd harmonic decays like
   qⁿ with nome q = e^{−πK′/K}.
</details>

### Test sketch

```c
assert(agm_iterations(sin(1.5)) <= 6)
assert(|trap_K(k, N) - agm_K(k)| ~ exp(-2 acosh(1/k) N))    // within 10x
assert(|T/T0 - series6(theta0)| < 1e-7) for theta0 = 0.5
assert(|T(pi - d) / (4 ln(8/d)) - 1| < 1e-6) for d = 1e-4
```

---

## Chapter 6 — Coupled Nonlinear Systems

### Theory

**Lotka–Volterra is a Hamiltonian system in disguise.** With q = ln y and
p = ln x, the equations x′ = x − xy, y′ = xy − y become

    q′ = e^p − 1 = ∂H/∂p,    p′ = 1 − e^q = −∂H/∂q,
    H(q, p) = e^q − q + e^p − p     (= the course's V).

H is **separable**, H = T(p) + U(q) with a non-quadratic "kinetic" energy,
so the leapfrog splitting of §3 applies verbatim: it conserves a shadow H̃,
and positivity of x = e^p, y = e^q is automatic. The fixed point (1, 1) is
a center with linearization eigenvalues ±i, so small cycles have period
2π; larger cycles are slower (the period grows with H).

**Van der Pol: two asymptotic regimes.**

- *Weakly nonlinear* (μ ≪ 1): write x = r cos(t + φ) and average over a
  cycle (Krylov–Bogoliubov): ṙ = (μr/2)(1 − r²/4), φ̇ = O(μ²). The
  limit cycle has r = 2 independent of μ, and the frequency correction is
  second order: T = 2π(1 + μ²/16 + O(μ⁴)). This is the averaging behind
  every self-sustained oscillator (the laser's gain saturation, an
  oscillator circuit's amplitude stabilization).
- *Relaxation* (μ ≫ 1): in Liénard variables the orbit follows the slow
  manifold y = x³/3 − x, then jumps. The slow branch takes
  μ∫₁²(x − 1/x)dx = μ(3/2 − ln 2) each way, so T ≈ (3 − 2 ln 2)μ; the
  first correction comes from the fold where the slow manifold loses
  stability, an Airy-function boundary layer: T ≈ (3 − 2 ln 2)μ + 3a₁μ^{−1/3},
  a₁ = 2.3381 the first zero of Ai(−x).

A limit cycle is an *isolated* periodic orbit, which no linear system (and
no Hamiltonian system) can have: Hamiltonian flows preserve phase volume,
so they cannot attract. Van der Pol's divergence μ(1 − x²) changes sign —
it pumps inside and dissipates outside — and Liénard's theorem guarantees a
unique stable cycle.

### Worked example

Both systems plug into the same `System` interface; LV supplies
`dTdp`/`dUdq` (so symplectic integrators accept it), Van der Pol only
`rhs`. `measure_period()` times upward zero crossings with linear
interpolation for any integrator/system pair.

```
Lotka-Volterra period: x0 = 1.001 -> 6.28318583 (2 pi = 6.28318531); x0 = 2 -> 6.608483
LV invariant error, t = 0-200 vs 1800-2000 (equal force budget):
  leapfrog h=0.05: 3.17e-04 -> 3.17e-04      RK4 h=0.2: 6.46e-04 -> 6.20e-03
Van der Pol mu = 0.1: period 6.287111 (2 pi (1 + mu^2/16) = 6.287112), amplitude 2.000104
Van der Pol relaxation regime (T vs (3 - 2 ln 2) mu + 3 a1 mu^(-1/3), a1 = 2.3381):
  mu =   10: T = 19.0784   leading 16.1371   two-term 19.3928   (rel. err 1.65e-02)
  mu =   20: T = 34.6823   leading 32.2741   two-term 34.8582   (rel. err 5.07e-03)
  mu =   40: T = 66.5014   leading 64.5482   two-term 66.5992   (rel. err 1.47e-03)
```

The course's Ch6 invariant drift (3×10⁻¹⁵ with RK4 at dt = 10⁻³ over
t = 40) is real but short-horizon: at a coarser step over t = 2000 RK4's
invariant error grows tenfold while leapfrog's stays put. The course's
amplitude 2.0199 at μ = 2 sits between the two regimes; averaging's
"amplitude 2" is the μ → 0 statement.

### Exercises

1. Linearize LV at (1, 1) and confirm period 2π; then explain why the
   period correction is quadratic, not linear, in the cycle amplitude.
2. Derive the averaged equation ṙ = (μr/2)(1 − r²/4).
3. Explain why RK4's error on the LV invariant must grow even though the
   invariant's drift per step is O(h⁵).
4. Integrate LV in the original (x, y) variables with explicit Euler and
   show x can go negative. Why can leapfrog in (q, p) never do that?

<details><summary>Answers and hints</summary>

1. Expand H about (0, 0): H = 2 + (q² + p²)/2 + (q³ + p³)/6 + …; a
   cubic term averages to zero over a linear orbit, so it shifts the
   frequency only at second order (as do the quartic terms).
2. Multiply ẍ + x = μ(1 − x²)ẋ by sin(t + φ), average with
   ⟨sin²⟩ = 1/2, ⟨cos²sin²⟩ = 1/8.
3. The local defects all have the same sign along a cycle (RK4 is
   dissipative or anti-dissipative on a given orbit family), so they add
   coherently: error ∝ t.
4. x = e^p > 0 for any finite p.
</details>

### Test sketch

```c
assert(|period(RK4, LOTKA, x0=1.001) - 2 pi| < 1e-5)
assert(late_err(VERLET, LOTKA) / early_err(VERLET, LOTKA) < 1.5)
vdp.par[0] = 0.1: assert(|amp - 2| < 1e-3 && |T - 2pi(1+mu^2/16)| < 1e-4)
vdp.par[0] = 40:  assert(|T - ((3-2ln2) mu + 3*2.3381 mu^(-1/3))| / T < 0.03)
```

---

## Chapter 7 — The Logistic Map: Feigenbaum and Lyapunov

### Theory

**Superstable parameters.** R_n is where the 2ⁿ-cycle contains the
critical point x = ½, so the cycle multiplier ∏f′(xᵢ) is zero. They are the
roots of gₙ(r) = f_r^{2ⁿ}(½) − ½. Newton's method needs dgₙ/dr, which
forward-mode differentiation provides alongside the orbit:

    x_{i+1} = r xᵢ(1 − xᵢ),   x′_{i+1} = xᵢ(1 − xᵢ) + r(1 − 2xᵢ) x′ᵢ.

The starting guess R_{n−1} + (R_{n−1} − R_{n−2})/δ is so good that Newton
lands on the intended root (not a neighbouring window's) in a few steps.

**Universality.** Feigenbaum's renormalization operator
(𝓡g)(x) = α g(g(x/α)) — "iterate twice, rescale" — has a fixed point g*
for maps with a quadratic maximum. Its linearization has one unstable
eigenvalue, δ = 4.6692016…, and α = −2.5029079… is the rescaling. Every
one-parameter family crossing the stable manifold of g* inherits
R_n − R_∞ ∝ δ⁻ⁿ and the self-similar orbit scaling dₙ/dₙ₊₁ → α, where
dₙ is the distance from ½ to its nearest cycle point. It is a statement
about the map *space*, not about the logistic map — the reason δ was then
measured in convection cells and electronic circuits. It is also
dynamical renormalization in the Wilson sense: §10's critical exponents
come from the same mathematics.

**Lyapunov exponents.** λ = lim (1/n)Σ ln|f′(xᵢ)|. On a periodic orbit
the time average is a finite sum: for the 2-cycle,
f′(x₊)f′(x₋) = 4 + 2r − r², so λ(3.2) = ½ ln 0.16 = −0.9163 — exactly the
course's printed value. At r = 4, x = sin²(πy/2) conjugates the map to
the tent map T(y) = 1 − 2|y − ½|, whose |T′| = 2 everywhere, so λ = ln 2
for almost every orbit; equivalently the invariant density
ρ(x) = 1/(π√(x(1 − x))) gives ∫ρ ln|4(1 − 2x)| dx = ln 2. At a
superstable parameter λ = −∞ (one factor of the product is zero).

**A floating-point failure mode, and why the course does not hit it.** The
tent map in binary is a left shift of the mantissa: each step discards
one bit, and after ~53 steps the orbit is exactly 0 — a fixed point. The
logistic map at r = 4 does not collapse because its rounding errors are
"generic" and the shadowing lemma (for hyperbolic systems a numerical
pseudo-orbit stays within O(u) of some true orbit) guarantees statistics
like λ come out right even though the computed trajectory is not the true
one from x₀ after ~50 steps.

### Worked example

```
  n   R_n (superstable)     delta_n     alpha_n
   0  2.000000000000           
   1  3.236067977500              -2.65474
   2  3.498561699328   4.708943   -2.53184
   3  3.554640862769   4.680771   -2.50872
   4  3.566667379856   4.662960   -2.50411
   5  3.569243531637   4.668404   -2.50316
   6  3.569795293750   4.668954   -2.50296
   7  3.569913465422   4.669157   -2.50292
   8  3.569938774233   4.669191   -2.50291
   9  3.569944194608   4.669199   -2.50291
  10  3.569945355486   4.669201   -2.50291
  11  3.569945604111   4.669202   -2.50291
  12  3.569945657359   4.669203
extrapolated accumulation point r_inf = 3.5699456719 (literature 3.5699456718)
lambda(3.2) = -0.916291; period-2 cycle exact (1/2) ln|4 + 2r - r^2| = -0.916291
lambda(4) = 0.693147 (ln 2 = 0.693147); lambda(3.835, period-3 window) = -0.3097; lambda(R_3) = -3.95
tent map x -> 1 - 2|x - 1/2| in doubles collapses to 0 after 55 steps
```

δ₃ = 4.6808 is the course's "4.681"; twelve doublings (a 4096-cycle) get
δ to 6 digits. The approach is oscillatory with ratio ~1/δ, so a geometric
(Aitken-style) extrapolation of R_n gives r_∞ to 10⁻¹⁰. λ(R₃) is −3.95
rather than −∞ because the computed orbit misses ½ by ~ε.

### Exercises

1. Show R₁ = 1 + √5 by solving f²(½) = ½ in closed form.
2. Repeat the δ computation for the sine map x → r sin(πx) and confirm
   universality.
3. Prove λ = ln 2 at r = 4 from the invariant density.
4. Make the tent map survive in floating point (hint: integer arithmetic
   modulo a large prime, or use 1.999… as slope). What does that do to λ?

<details><summary>Answers and hints</summary>

1. f(½) = r/4, f(r/4) = ½ gives r³ − 4r² + 8 = 0 → (r − 2)(r² − 2r − 4) = 0.
2. Same table, δₙ → 4.669 (and α → −2.503); only R_n change.
3. Substitute x = sin²(πy/2): ρ dx = dy and |f′| ↦ 2.
4. Slope 1.999 gives λ = ln 1.999; exact dyadic arithmetic always
   collapses, so the fix is to stop the representation from being dyadic.
</details>

### Test sketch

```c
R = superstable_sequence(13)          // Newton with forward-mode dg/dr
assert(|delta(R)[12] - 4.6692016| < 1e-5)
assert(|alpha(R)[11] + 2.5029079| < 1e-4)
assert(|lyap(3.2) - 0.5*log(fabs(4 + 2*3.2 - 3.2*3.2))| < 1e-6)
assert(|lyap(4.0) - log(2)| < 2e-3)
```

---

## Chapter 8 — Lorenz: the Lyapunov Spectrum

### Theory

**Oseledets.** For a flow ẋ = f(x), tangent vectors obey v̇ = Df(x)v.
The multiplicative ergodic theorem says the singular values of the tangent
propagator grow like e^{λᵢt} for a spectrum λ₁ ≥ λ₂ ≥ λ₃ that is the same
for almost every initial condition. The course's Benettin method measures
λ₁ only (one separation vector). To get all of them, evolve k tangent
vectors and re-orthonormalize them by Gram–Schmidt (a QR factorization)
every step; the logs of the diagonal of R, time-averaged, are λ₁…λ_k
(Benettin et al. 1980; Shimada–Nagashima 1979). This is exactly the
"orthogonalize to prevent collapse onto the dominant direction" trick of
block power iteration in §2 — Lyapunov exponents are a power iteration on
a *product* of matrices.

**Three exact constraints.**

- For an autonomous flow one exponent is **zero**: a perturbation along
  f(x) is just a time shift and neither grows nor shrinks.
- The **sum** equals the time-averaged divergence of f. For Lorenz,
  ∇·f = −(σ + 1 + β) is *constant*, so Σλᵢ = −41/3 = −13.6667 exactly, on
  every orbit, for any averaging time. It is the cleanest check of a
  Lyapunov code (and of the integrator: RK4 gets det of the tangent map
  right only to O(h⁴) per unit time, so the measured sum carries an O(h⁴)
  bias).
- Phase-space volumes contract like e^{−13.67t}: the attractor has zero
  volume. The **Kaplan–Yorke dimension** D = 2 + (λ₁ + λ₂)/|λ₃| ≈ 2.06
  estimates its fractal dimension.

**Predictability.** An initial error δ₀ reaches tolerance Δ at
t ≈ ln(Δ/δ₀)/λ₁. For the course's δ₀ = 10⁻⁸, Δ = 1 this is ~20, and
10× better data buys ln 10/λ₁ ≈ 2.5 time units. Finite-time exponents
fluctuate strongly along the attractor (the lobes' centers stretch, the
switching region folds), so 500 time units gives λ₁ to only ~1%: the
course's 0.898 and this example's 0.9055 differ by sampling noise, not
method.

### Worked example

`LORENZ_TAN` is a 12-dimensional `System` (state plus three tangent
vectors) integrated by the same `RK4` object as everything else:

```c
static void lorenz_tangent_rhs(const System *s, const double *y, double *dy)
{
    lorenz_f(x, dy);                                   /* the flow        */
    for (int j = 0; j < 3; j++) {                      /* v' = Df(x) v    */
        dv[0] = SIG * (v[1] - v[0]);
        dv[1] = (RHO - x[2]) * v[0] - v[1] - x[0] * v[2];
        dv[2] = x[1] * v[0] + x[0] * v[1] - BET * v[2];
    }
}
```

```
Lyapunov spectrum (t = 1000): 0.9055  -0.0014  -14.5707   sum = -13.666660 (trace = -13.666667)
Kaplan-Yorke dimension 2 + (l1 + l2)/|l3| = 2.0620
```

The sum matches the trace to 7×10⁻⁶ (with h = 0.005; the O(h⁴) bias was
an order of magnitude larger at h = 0.01, which is why the step was
halved), λ₂ is zero to 1.4×10⁻³, and D_KY = 2.06.

### Exercises

1. Why must λ₂ = 0 for a flow but not for a map?
2. Show that Gram–Schmidt every step is not necessary; how rarely can you
   orthonormalize before the vectors become numerically parallel?
3. Compute the spectrum at ρ = 20 (transient chaos that settles on a
   stable fixed point) and ρ = 160 (inside a periodic window) and
   interpret the signs.
4. Relate λ₁ to the course's butterfly-effect time 27.7 for a 10⁻⁸
   perturbation.

<details><summary>Answers and hints</summary>

1. The flow direction f(x(t)) is itself a tangent vector carried by the
   dynamics, and |f| is bounded above and away from zero on a compact
   attractor without fixed points.
2. Until e^{(λ₁−λ₃)t} approaches 1/u ≈ 10¹⁶: t ≈ 36/15.5 ≈ 2 time units.
3. At ρ = 20 all three exponents converge to the (negative) real
   parts of the fixed point's eigenvalues; on a stable periodic orbit
   λ₁ = 0 (the flow direction) and the other two are negative.
4. ln(10⁸)/0.9 ≈ 20.5; the extra time is the initial alignment of the
   perturbation with the unstable direction and the O(1) saturation.
</details>

### Test sketch

```c
l = lyapunov_spectrum(LORENZ_TAN, RK4, h=0.005, t=1000)
assert(|l[0] - 0.906| < 0.02)
assert(|l[1]| < 0.01)
assert(|sum(l) + 41.0/3| < 2e-5)          // exact identity
assert(|2 + (l[0]+l[1])/|l[2]| - 2.06| < 0.01)
```

---

## Chapter 9 — Information Theory: Shannon, KL, Free Energy

### Theory

**Entropy and relative entropy.** H(p) = −Σpᵢ log pᵢ is the unique (up to
units) continuous, symmetric, additive measure of uncertainty (Shannon's
axioms; Khinchin). Relative entropy

    D(p ‖ q) = Σ pᵢ log(pᵢ/qᵢ) ≥ 0,

with equality iff p = q (Gibbs' inequality, from Jensen on the convex
−log). It is not symmetric and not a metric; it is the expected excess
code length when coding p with a code built for q, and the exponent in
Sanov's theorem for large deviations. For Gaussians,
D(N(μ₁,σ₁²) ‖ N(μ₂,σ₂²)) = ln(σ₂/σ₁) + (σ₁² + (μ₁ − μ₂)²)/(2σ₂²) − ½.

**KL is free energy.** Let p_eq = e^{−E/T}/Z. For any distribution p,
the nonequilibrium free energy F[p] = ⟨E⟩_p − T·S[p] (S in nats) satisfies

    F[p] = F_eq + T·D(p ‖ p_eq),     F_eq = −T ln Z,

(substitute ln p_eq = −E/T − ln Z). So the Boltzmann distribution
*minimizes* F — the variational principle of statistical mechanics is
Gibbs' inequality. And for any Markov chain with stationary distribution
π, D(pₜ ‖ π) is non-increasing (data-processing inequality): the
H-theorem for §10's Metropolis dynamics, and the second law as an
information statement.

**Entropy rates.** For a stationary symbol process with block entropies
H_k, two estimators of the entropy rate h exist: H_k/k and the conditional
h_k = H_{k+1} − H_k. Both converge to h, but H_k/k = h + C/k + … carries
the *excess entropy* C (the information needed to synchronize), so it
converges as 1/k, while h_k converges much faster. For a period-q orbit,
H_k = log₂ q for large k: H_k/k → 0 only like 1/k, h_k = 0 immediately.

**Pesin and generating partitions.** The Kolmogorov–Sinai entropy is the
supremum of entropy rates over partitions; a *generating* partition (here
x < ½ vs x ≥ ½, cut at the critical point) attains it. Pesin's identity
h_KS = Σλᵢ⁺ (for systems with an absolutely continuous invariant measure)
then gives h = λ/ln 2 = 1 bit per step at r = 4. Note the fine print at
r = 3.2: *both* points of the 2-cycle (0.513 and 0.799) lie above ½, so the
symbol stream is all ones and H_k = 0 even before dividing by k — not a
general property of periodic orbits.

**Sampling noise floor.** If n samples are drawn from q into B bins, the
plug-in estimate of D(p̂ ‖ q) has mean ≈ (B − 1)/(2n) nats (the Wilks/χ²
limit). An "empirical vs theoretical density" comparison is therefore
meaningful only relative to that floor.

### Worked example

```
KL(N(0.3,1) || N(-0.5,1.7)) = 0.3143652753 nats (closed form 0.3143652753); reverse = 0.734372
1000 random p: max |F[p] - F_eq - T KL(p||p_eq)| = 2.0e-15, min KL = 2.931e-01
symbolic dynamics, partition at x = 1/2, n = 2e5:
   r     H_8/8    h_8 = H_9 - H_8
  4.0   0.9999   0.9991
  3.5   0.2500   0.0000
  3.2   0.0000   0.0000
KL(empirical || invariant density), 64 bins, 2^20 samples = 4.04e-05 nats (pure sampling noise predicts (B-1)/2n = 3.00e-05)
```

At r = 3.5 (a 4-cycle visiting both halves) H_8/8 = 2/8 exactly while the
conditional estimator already reports zero. At r = 4 the orbit's histogram
is indistinguishable from the arcsine density at the 2²⁰-sample noise
floor: the chaotic orbit is a good random-number generator for that
distribution (and the shadowing argument of §7 is why).

### Exercises

1. Derive the binary symmetric channel capacity C = 1 − H₂(p) and show
   the uniform input achieves it (the course's I = 0.531 bits).
2. Prove D(pP ‖ πP) ≤ D(p ‖ π) for a stochastic matrix P with πP = π.
3. Show H_k/k − h ≈ C/k and estimate C for r = 3.5.
4. Explain why the plug-in entropy estimator is biased low, and the
   Miller–Madow correction (B − 1)/(2n ln 2) bits.

<details><summary>Answers and hints</summary>

1. I(X;Y) = H(Y) − H(Y|X) = H(Y) − H₂(p) ≤ 1 − H₂(p), equality for
   uniform Y, i.e. uniform X.
2. Log-sum inequality applied column by column (convexity of
   (a, b) ↦ a log(a/b)).
3. The symbol cycle is 0111, so every block of length k ≥ 3 identifies
   the phase: H_k = 2 bits for k ≥ 3 and C = 2 bits.
4. Jensen: E[Ĥ] ≤ H(E[p̂]); expand to second order in the multinomial
   fluctuations.
</details>

### Test sketch

```c
assert(|kl(gauss(0.3,1), gauss(-0.5,1.7)) - closed_form| < 1e-8)
for random p: assert(|F(p) - F_eq - T*kl(p, boltzmann)| < 1e-13 && kl >= 0)
assert(|cond_entropy_rate(r=4, k=8) - 1| < 5e-3)
assert(kl(hist(orbit(r=4), 64), arcsine_bins(64)) < 5*(64-1)/(2n))
```

---

## Chapter 10 — The 2D Ising Model

### Theory

**Why Metropolis samples Boltzmann.** A Markov chain with transition
matrix P has π as a stationary distribution if πP = π (global balance).
*Detailed balance* πᵢPᵢⱼ = πⱼPⱼᵢ is sufficient. Random-site Metropolis
proposes a flip with symmetric probability 1/N and accepts with
a(ΔE) = min(1, e^{−ΔE/T}); since a(ΔE)/a(−ΔE) = e^{−ΔE/T} = πⱼ/πᵢ, detailed
balance holds for every pair. Any acceptance with that ratio works — the
heat-bath (Glauber) rule a = 1/(1 + e^{ΔE/T}) too. Irreducibility (any
configuration reaches any other by single flips) and aperiodicity (a
nonzero rejection probability) then give convergence by Perron–Frobenius,
at a rate set by the spectral gap of P.

A *sequential* sweep (sites in fixed order, as many production codes do)
is a product of single-site kernels: each factor has π stationary, so the
product does (global balance), but the product is **not** reversible.
That is fine for correctness; it matters for theory that assumes
reversibility (real spectrum of P, some variance bounds).

**Onsager.** Kramers–Wannier duality maps the high-temperature expansion
(in tanh K, K = J/T) onto the low-temperature expansion (in e^{−2K}),
relating K and K* by sinh 2K · sinh 2K* = 1. A unique transition must sit
at the self-dual point sinh(2/T_c) = 1, i.e. T_c = 2/ln(1 + √2) = 2.26919.
Onsager's exact solution (1944) and Yang's magnetization (1952) give
M(T) = (1 − sinh⁻⁴(2/T))^{1/8} below T_c (β = 1/8) and a logarithmically
divergent specific heat (α = 0).

**Finite size.** On an L×L torus nothing is singular: Z is a finite sum of
exponentials, analytic in T. The C peak sits at T_c(L) with
T_c(L) − T_c ∝ L^{−1/ν} = 1/L, and its height grows like ln L. The
4×4 lattice can be enumerated exactly (2¹⁶ states; only the density of
states g(E) is needed) to see this.

**Critical slowing down.** The integrated autocorrelation time
τ_int = ½ + Σ_{t≥1} ρ(t) sets the effective sample size n/(2τ_int), so the
error bar of a mean is σ√(2τ_int/n). Near T_c the correlation length ξ
diverges (capped by L), and local dynamics needs ~ξ^z sweeps to
decorrelate: τ ∝ L^z with z ≈ 2.17 for Metropolis. **Wolff's cluster
algorithm** grows a cluster of aligned spins with bond probability
p = 1 − e^{−2/T} and flips it whole. The choice of p makes the ratio of
forward/backward proposal probabilities exactly cancel the Boltzmann
ratio of the boundary bonds (the Fortuin–Kasteleyn representation), so
detailed balance holds with acceptance 1; clusters are the physical
correlated regions, and z drops to ≈ 0.25.

The `Sampler` interface lets one measurement routine compare both.

### Worked example

Exact transition matrices on the 3×3 torus (512 states), every pair of
states checked:

```
3x3 torus, random-site Metropolis: max |pi_i P_ij - pi_j P_ji| = 3.4e-21, max |(pi P)_j - pi_j| = 5.6e-17
3x3 torus, random-site Glauber (heat bath): max |pi_i P_ij - pi_j P_ji| = 3.4e-21, max |(pi P)_j - pi_j| = 5.6e-17
sequential sweep (9 sites in order): global balance error 3.9e-16, detailed-balance violation 2.5e-03
```

Exact enumeration vs Monte Carlo, Onsager, slowing down:

```
exact 4x4 torus (65536 states): C peak 0.8165 at T = 2.4390; <E>/N at T = 2.5: -1.379116
Metropolis 4x4 at T = 2.5, 1e6 sweeps: <E>/N = -1.378412
Onsager: Tc = 2.2691853142, sinh(2/Tc) = 1.000000000000000
T = 2.0: <|M|> (32x32 Metropolis) = 0.9122, Onsager-Yang (1 - sinh^-4(2/T))^(1/8) = 0.9113
integrated autocorrelation time of |M| at Tc (units: sweeps):
  Metropolis L =  8: tau = 10.4
  Metropolis L = 16: tau = 50.7
  Wolff      L = 16: tau = 0.68
  Metropolis dynamic exponent estimate z = log2(tau16/tau8) = 2.29 (literature ~2.17)
```

The 4×4 peak at T = 2.439 is 7% above T_c, consistent with a 1/L shift;
the course's 16×16 peak at 2.25 is on a 0.25-wide temperature grid and
so is located only to ±0.125. A two-size estimate of z is noisy
(2.29 vs 2.17) but the L² scaling is unmistakable, and Wolff at L = 16 is
~75× faster in sweeps. (A Wolff "sweep" here is "clusters until N spins
have flipped", so the units are comparable.)

### Exercises

1. Prove that Metropolis with a *non-symmetric* proposal g(i → j) needs
   the Hastings acceptance min(1, πⱼg(j→i)/(πᵢg(i→j))).
2. Show that the Wolff bond probability 1 − e^{−2K} makes the move
   satisfy detailed balance.
3. Using the exact 4×4 g(E), compute the Binder cumulant
   U = 1 − ⟨M⁴⟩/(3⟨M²⟩²) and explain why crossings of U(T) for two L's
   locate T_c with almost no finite-size shift.
4. Estimate the error bar of the course's 16×16 C at T = 2.25 given
   τ_int(E) and 4000 measurement sweeps.

<details><summary>Answers and hints</summary>

1. Write πᵢ g(i→j) a(i→j) = πⱼ g(j→i) a(j→i) and take the maximal
   symmetric solution.
2. For a cluster with m satisfied boundary bonds broken in the forward
   move and n in the reverse, the proposal ratio is e^{−2K(m−n)}, the
   inverse of the Boltzmann ratio.
3. U is dimensionless; at T_c it is scale invariant to leading order, so
   curves for different L cross at T_c up to corrections L^{−ω}.
4. σ_C/C ~ √(2τ/n)·O(1) (C is itself a variance, so its relative error is
   ~√(2·2τ/n)); with τ ~ 10 this is ~10%.
</details>

### Test sketch

```c
for rule in {acc_metropolis, acc_glauber}:
    P = transition_matrix(3x3, rule, T=2)
    assert(max|pi_i P_ij - pi_j P_ji| < 1e-17 && max|pi P - pi| < 1e-16)
assert(|metropolis_mean_E(4x4, T=2.5, 1e6 sweeps) - exact_mean_E| < 5e-3)
assert(|mc_M(32x32, T=2) - (1 - sinh(1)^-4)^(1/8)| < 0.01)
assert(tau(WOLFF, 16) * 5 < tau(METROPOLIS, 16))
```

---

## Chapter 11 — Quantum Stationary States

### Theory

**The FD box spectrum is exact — for the lattice.** The finite-difference
Hamiltonian H = −Δ_h/2 on n interior points with Dirichlet walls has
eigenvectors sin(kπjh) (DST-I again, §4) and eigenvalues

    E_k(h) = (1/h²)(1 − cos kπh) = (2/h²) sin²(kπh/2)
           = (k²π²/2)(1 − k²π²h²/12 + …).

So the whole discrepancy with k²π²/2 is the lattice dispersion — the
modified wavenumber of §1 — and the leading error is −π⁴h²k⁴/24.
FD eigenvalues of the kinetic term lie *below* the exact ones: the
discretization is not variational (a Galerkin/finite-element
discretization would give upper bounds instead).

**Numerov.** For ψ″ = −k(x)ψ, Taylor expansion gives
ψ_{n+1} − 2ψ_n + ψ_{n−1} = h²ψ″_n + (h⁴/12)ψ⁗_n + O(h⁶), and
ψ⁗ = (−kψ)″ can itself be replaced by its second difference. The result

    (1 + h²k_{n+1}/12)ψ_{n+1} = 2(1 − 5h²k_n/12)ψ_n − (1 + h²k_{n−1}/12)ψ_{n−1}

has local error O(h⁶), global O(h⁴), at the cost of a three-term recursion
— the same cost as the plain FD scheme.

**Shooting and the node theorem.** Integrating from the left wall with
ψ = 0, the solution at fixed E generally diverges at the right wall; the
sign of ψ(x_max) flips each time E crosses an eigenvalue. Sturm
oscillation theory: the n-th eigenfunction has n nodes, and the number of
nodes of the shooting solution at energy E counts the eigenvalues below E —
the continuum version of §2's Sturm count. Bisection on that sign is
therefore guaranteed to find the n-th level. In production, the two-sided
shooting with matching of logarithmic derivatives (to avoid integrating
into the exponentially growing direction) is standard; here the domain is
short enough that one-sided shooting works with a rescaling guard.

**Which tool when.** Dense Jacobi on the FD matrix: O(n³), all levels,
eigenvectors included. Sturm bisection on the tridiagonal: O(n) per level
per bisection step. Numerov shooting: O(n) per energy, 4th order, one level
at a time. Spectral (FFT) or DVR bases: exponential convergence for smooth
potentials.

### Worked example

```
box E_1: Jacobi 4.9344043394  lattice formula 4.9344043394  continuum 4.9348022005
box E_2: Jacobi 19.7328436402  lattice formula 19.7328436402  continuum 19.7392088022
box E_3: Jacobi 44.3810013680  lattice formula 44.3810013680  continuum 44.4132198049
  leading error -pi^4 h^2 k^4/24 for k = 1: -0.000398 (actual -0.000398)
harmonic oscillator E_0..E_3, Numerov shooting on [-7,7]:
  E_0: h=0.1 0.499999608832   h=0.05 0.499999975577   errors 3.91e-07 2.44e-08
  E_1: h=0.1 1.499997260729   h=0.05 1.499999829025   errors 2.74e-06 1.71e-07
  E_2: h=0.1 2.499990212035   h=0.05 2.499999389300   errors 9.79e-06 6.11e-07
  E_3: h=0.1 3.499975320217   h=0.05 3.499998460819   errors 2.47e-05 1.54e-06
  FD (Sturm bisection) E_3: h=0.1 3.49216962  h=0.05 3.49804576   order 2.00
  Numerov E_3 order 4.00
```

The course's Jacobi box levels agree with the lattice formula to all ten
printed digits: the "less than 1%" error of Ch11 is fully explained.
At the same h = 0.1, Numerov's E₃ is 300× more accurate than the FD
matrix's (2.5×10⁻⁵ vs 7.8×10⁻³). Errors grow with n in both because higher
states oscillate faster (larger effective k·h).

### Exercises

1. Show that the FD oscillator ladder E_n(h) is not evenly spaced and
   estimate the O(h²) curvature of the ladder.
2. Use Numerov to find the levels of V = x²/2 + λx⁴ for λ = 0.1 and
   compare with first-order perturbation theory, ΔE_n = 3λ(2n² + 2n + 1)/4.
3. Replace Dirichlet walls at ±7 by the asymptotic boundary condition
   ψ ∝ e^{−x²/2}; how much does that change E₀ at h = 0.05?
4. For a double well, show the tunneling splitting E₁ − E₀ is
   exponentially small and needs relative accuracy beyond FD at moderate h.

<details><summary>Answers and hints</summary>

1. Expand the kinetic symbol k²(1 − k²h²/12): ⟨p⁴⟩ in state n is
   3(2n² + 2n + 1)/4, so E_n(h) ≈ n + ½ − h²(2n² + 2n + 1)/32.
2. ⟨x⁴⟩_n = 3(2n² + 2n + 1)/4.
3. ψ₀(7) ~ e^{−24.5} ≈ 10⁻¹¹: invisible at the 10⁻⁸ level.
4. ΔE ∝ e^{−S/ħ} with S the barrier action; relative accuracy ε needs
   ε·E₀ ≪ ΔE.
</details>

### Test sketch

```c
eig = jacobi_eig(box_fd(n=100))
for k in 1..3: assert(|eig[k-1] - 2/h^2 sin^2(k pi h/2)| < 1e-9)
assert(|shoot(n=0, h=0.05) - 0.5| < 3e-8)
assert(|log2(err_numerov(0.1)/err_numerov(0.05)) - 4| < 0.1)
assert(|log2(err_fd(0.1)/err_fd(0.05)) - 2| < 0.05)
```

---

## Chapter 12 — Quantum Dynamics: Unitarity and Transmission

### Theory

**Crank–Nicolson is a Cayley transform, hence unitary.** CN advances by

    U_CN = (I + iΔt H/2)⁻¹ (I − iΔt H/2).

Let A = ΔtH/2, Hermitian. Every function of A commutes with every other,
so U_CN† U_CN = (I + iA)(I − iA)⁻¹(I + iA)⁻¹(I − iA) = I. On an eigenvector
of H with energy E the step multiplies by (1 − iEΔt/2)/(1 + iEΔt/2) =
e^{−2i arctan(EΔt/2)}: modulus exactly 1 for **every** E, which is
unconditional stability; phase −EΔt + (EΔt)³/12 + …, which is the
second-order *phase* error. Two corollaries matter for the course:

- U_CN is a function of H, so it **commutes with H**: the energy
  distribution |⟨E|ψ⟩|² is conserved exactly. CN can get *when* the packet
  arrives wrong, but never *how much* of each energy component goes
  through: transmission is a property of the stationary scattering states
  of the (lattice) H.
- High-energy lattice modes (E up to 2/h²) are not damped (CN is not
  L-stable); with rough initial data they ring forever with wrong phases.

**Split operator.** Strang splitting
U_S = e^{−iVΔt/2} e^{−iTΔt} e^{−iVΔt/2}, with T applied in momentum space by
an FFT, is unitary because each factor is a pointwise phase in its own
basis and the FFT is unitary (up to 1/N). BCH gives the error
Δt³([T,[T,V]]/12 − [V,[V,T]]/24) per step — exactly the structure of the
Verlet shadow Hamiltonian in §3. Verlet *is* the classical limit of the
split-operator method. Unlike CN, U_S does not commute with H, so energy
is conserved only in the shadow sense; but its kinetic energy is spectrally
exact (k²/2, no lattice dispersion).

**The analytic rectangular barrier.** Matching ψ and ψ′ at both edges of
V = V₀ on [0, w]:

    E < V₀:  T = [1 + V₀² sinh²(κw) / (4E(V₀ − E))]⁻¹,  κ = √(2(V₀ − E))
    E > V₀:  T = [1 + V₀² sin²(qw) / (4E(E − V₀))]⁻¹,   q = √(2(E − V₀))
    E = V₀:  T = [1 + V₀w²/2]⁻¹

(resonances T = 1 at qw = nπ above the barrier). For V₀ = E = 2 and
w = 1 the plane-wave value is 0.5.

**A packet is a broadband probe of an LTI system.** Far from the barrier
the dynamics is free, and each momentum component k of the incident packet
emerges with amplitude t(k)·φ₀(k). The barrier acts as a linear,
energy-conserving filter with transfer function t(k). Hence the
transmitted fraction is the |φ₀(k)|²-weighted average of T(k), and,
better, **one run gives the whole curve**: T(k) = |φ_T(k)|²/|φ₀(k)|² by
dividing the FFT of the transmitted part by the incident spectrum — system
identification with an impulse-like input.

**What the course's 0.457 actually is.** DOCUMENTATION.md previously
attributed the gap between the measured T = 0.457 and the plane-wave 0.5
to the packet's energy spread. The averaging goes the *other* way: T(E) is
convex around E = V₀, so the spread raises the continuum average to 0.5033.
The real cause is the lattice: main.c's test `x >= 0 && x <= 1` selects 11
grid points at h = 0.1, a barrier 1.1 wide on the lattice, seen by a
particle with lattice dispersion E = (1 − cos kh)/h². The exact
transmission of that lattice Hamiltonian, averaged over the packet, is
0.4573 — and since CN commutes with H, the CN run must reproduce it,
which it does to 3×10⁻⁷.

### Worked example

Both propagators sit behind one interface, so the same tests run on each:

```c
struct Propagator {
    const char *name; int n; double h, dt;
    void (*step)(Propagator *self, double complex *psi);
    void (*destroy)(Propagator *self);
    double complex *a, *b, *c, *d;      /* implementation buffers */
};
Propagator *(*makers[2])(int, double, double, const double *) = { cn_new, split_new };
```

```
coherent state in V = x^2/2, t = 1: error vs dt (reference: same method, dt/64)
  Crank-Nicolson  <x>(t=1) at dt=0.1: 1.126719 (exact 2 cos 1 = 1.080605)
  Crank-Nicolson  errors 5.10e-02 1.33e-02 3.35e-03   order 1.99
  split-operator  <x>(t=1) at dt=0.1: 1.079903 (exact 2 cos 1 = 1.080605)
  split-operator  errors 1.48e-03 3.68e-04 9.18e-05   order 2.00
  Crank-Nicolson  |norm drift| after 20000 steps: 2.4e-13
  split-operator  |norm drift| after 20000 steps: 3.4e-13
```

Both are second order and unitary to roundoff; at the same Δt the
split-operator is 35× more accurate here, because CN's phase error
E³Δt²/12 acts on every component while Strang's error involves only the
commutators, which are small for a smooth potential. (CN's ⟨x⟩ error also
includes the FD lattice error at h = 0.078.)

The course's tunneling experiment, reproduced and explained:

```
main.c tunneling setup: barrier occupies 11 grid points (width 1.1 on the lattice)
  plane wave at E = V0, w = 1:               T = 0.5000
  packet-averaged continuum T, w = 1.0:      0.5033
  packet-averaged continuum T, w = 1.1:      0.4618
  packet-averaged exact LATTICE T:           0.4573
  lattice T at k0 alone:                     0.4479
  Crank-Nicolson simulation (as in main.c):  0.4573
```

`T_lattice()` computes the lattice transmission by transfer matrix: put a
pure outgoing wave e^{ikhj} on the right, run the three-term recursion
ψ_{j−1} = 2ψ_j − ψ_{j+1} + 2h²(V_j − E)ψ_j leftwards through the barrier,
and decompose the result into incident and reflected waves; T = 1/|A|².

Energy-resolved transmission from a single split-operator run (N = 2048,
h = 0.1, grid points at half-integers so the barrier is exactly 10 cells
= 1.0 wide):

```
split-operator, N = 2048, h = 0.1, barrier width exactly 1, t = 35:
     k      T from spectrum   analytic T(k^2/2)
  1.6874     0.3290           0.3295
  1.8408     0.4085           0.4096
  1.9942     0.4948           0.4966
  2.1476     0.5846           0.5868
  2.3010     0.6730           0.6753
  total transmitted 0.5016 vs packet-averaged analytic 0.5033; max |T(k) dev| on [1.6, 2.4] = 0.0028
```

One wave packet, one FFT, the whole T(E) curve across the band to 0.3%.
The residual is the sampled barrier edge at h = 0.1 (it shrinks as h is
refined) plus the slowest components still near the barrier at t = 35.

### Exercises

1. Show that explicit Euler for iψ_t = Hψ multiplies the norm of an
   energy-E component by √(1 + E²Δt²) per step, and that at main.c's
   h = 0.1 the top lattice mode has EΔt ≈ 1: Euler would double the norm
   of that mode every two steps.
2. Derive the E = V₀ limit of the barrier formula from either side.
3. Move main.c's barrier edges to half-grid points so the lattice barrier
   is exactly 10 points wide. What T do you predict before running it?
4. Use the spectral-ratio method to locate the first above-barrier
   resonance qw = π and compare with E = V₀ + π²/2.

<details><summary>Answers and hints</summary>

1. |1 − iEΔt| = √(1 + E²Δt²); E_max = 2/h² = 200, Δt = 0.005.
2. As E → V₀⁻, sinh²(κw) ≈ κ²w² and V₀ − E = κ²/2, so
   V₀² sinh²(κw)/(4E(V₀ − E)) → V₀²w²/(2E) = V₀w²/2.
3. Compute the packet-averaged `T_lattice` for the 10-point barrier; it
   should move from 0.457 toward (but not to) the continuum 0.503,
   the remainder being lattice dispersion at kh = 0.2.
4. With V₀ = 2, w = 1 the resonance is at E ≈ 6.93 (k ≈ 3.72); launch a
   packet with k₀ ≈ 3.7 and a larger box.
</details>

### Test sketch

```c
for P in {cn_new, split_new}:
    assert(|norm(evolve(P, psi0, 20000 steps)) - 1| < 1e-12)
    assert(|log2(err(dt=0.05)/err(dt=0.025)) - 2| < 0.05)
// CN conserves the energy distribution, so it must match the lattice T exactly
assert(|T_cn(main_c_setup) - avg_k T_lattice(k)| < 1e-5)
assert(|T_split - avg_k T_barrier(k^2/2)| < 5e-3)
assert(max_k |spectral_ratio(k) - T_barrier(k^2/2)| < 0.01) on [1.6, 2.4]
```

---

## Further reading

- D. Goldberg, "What Every Computer Scientist Should Know About
  Floating-Point Arithmetic", *ACM Computing Surveys* (1991).
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed. (2002).
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (2013).
- B. N. Parlett, *The Symmetric Eigenvalue Problem* (1980; SIAM reprint 1998).
- J. Demmel and K. Veselić, "Jacobi's method is more accurate than QR",
  *SIAM J. Matrix Anal. Appl.* (1992).
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*,
  2nd ed. (2006).
- B. Leimkuhler and S. Reich, *Simulating Hamiltonian Dynamics* (2004).
- H. Yoshida, "Construction of higher order symplectic integrators",
  *Physics Letters A* (1990).
- G. Benettin and A. Giorgilli, "On the Hamiltonian interpolation of near
  to the identity symplectic mappings", *J. Stat. Phys.* (1994).
- N. W. Ashcroft and N. D. Mermin, *Solid State Physics* (1976) — phonon
  dispersion, Brillouin zones.
- L. N. Trefethen and J. A. C. Weideman, "The exponentially convergent
  trapezoidal rule", *SIAM Review* (2014).
- J. M. Borwein and P. B. Borwein, *Pi and the AGM* (1987).
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed. (2015).
- M. J. Feigenbaum, "Quantitative universality for a class of nonlinear
  transformations", *J. Stat. Phys.* (1978).
- G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, "Lyapunov
  characteristic exponents for smooth dynamical systems…", *Meccanica* (1980).
- E. N. Lorenz, "Deterministic nonperiodic flow", *J. Atmos. Sci.* (1963).
- T. M. Cover and J. A. Thomas, *Elements of Information Theory*, 2nd ed. (2006).
- E. T. Jaynes, "Information theory and statistical mechanics",
  *Phys. Rev.* (1957).
- L. Onsager, "Crystal statistics. I. A two-dimensional model with an
  order-disorder transition", *Phys. Rev.* (1944); C. N. Yang, "The
  spontaneous magnetization of a two-dimensional Ising model", *Phys. Rev.* (1952).
- M. E. J. Newman and G. T. Barkema, *Monte Carlo Methods in Statistical
  Physics* (1999).
- U. Wolff, "Collective Monte Carlo updating for spin systems",
  *Phys. Rev. Lett.* (1989).
- A. D. Sokal, "Monte Carlo methods in statistical mechanics: foundations
  and new algorithms", Cargèse lectures (1996).
- D. J. Tannor, *Introduction to Quantum Mechanics: A Time-Dependent
  Perspective* (2007) — split-operator and Fourier-grid methods.
- M. D. Feit, J. A. Fleck and A. Steiger, "Solution of the Schrödinger
  equation by a spectral method", *J. Comput. Phys.* (1982).
- A. Goldberg, H. M. Schey and J. L. Schwartz, "Computer-generated motion
  pictures of one-dimensional quantum-mechanical transmission and
  reflection phenomena", *Am. J. Phys.* (1967).
