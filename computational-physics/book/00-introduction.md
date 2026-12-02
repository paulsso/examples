# Introduction

A computer does not solve physics problems. It does arithmetic, quickly, in
a number system with about sixteen significant digits, a largest number and
a smallest one. Computational physics is the craft of arranging that
arithmetic so that the numbers which come out mean something about nature,
and of knowing, with evidence, how much they mean. This book teaches the
craft on twelve problems, from the representation of a single `double` to
the tunnelling of a quantum wave packet through a barrier.

## What computational physics is

Physics has long had two ways of knowing. Theory derives consequences from
laws; experiment measures what happens. Computation sits between them. Like
theory, it starts from equations: Newton's, Schrödinger's, the Boltzmann
distribution. Like experiment, it produces numbers that must be read with
error bars and that can surprise the person who set it up. A simulation of
the Lorenz equations shows a strange attractor that nobody derived on paper.
Computation reaches the parts of a theory that closed-form mathematics
cannot: large-amplitude nonlinear motion, chaotic flows, many interacting
degrees of freedom.

The price of that reach is a new kind of error. A computation has rounding
error, truncation error, discretization error, sampling error and, all too
often, plain bugs. None of them announces itself: a wrong simulation prints
numbers in the same format, with the same number of digits, as a right one.
The central skill of the field is therefore knowing why output can be
trusted: which error dominates, how it scales with the step size, and which
exact property of the physics the algorithm preserves or quietly breaks.

That is the point of view of this book. Every method comes with its error
model, every error model is tested by measurement, and every measurement is
checked by a program against something independent: an analytic result, a
second method, a conservation law or a known constant.

## Why this book

The book grows out of a course, *Advanced Computational Physics in C*, whose
program verifies itself. Running it executes all twelve chapters in about a
third of a second and ends with a scorecard of 34 PASS/FAIL checks. The
course text (Appendix B) says what each chapter computes; a companion theory
text explains why the numbers come out as they do, with derivations, error
analysis and self-checking worked examples. Both are written for readers who
already know the field. This book takes the same material at the pace of a
student meeting it for the first time, without dropping its depth:
derivations are done step by step, terms are defined where they first
appear, and every section ends with exercises that have worked answers.

Three choices shape the book.

**One language, no libraries.** All the code is C11 plus the standard maths
library: no linear algebra package, no ODE solver, no random number library.
Gaussian elimination, the Jacobi eigenvalue method, the Runge–Kutta and
Verlet integrators, the Metropolis sampler and the Crank–Nicolson propagator
are each a few dozen lines. Production codes should not be written this way,
and the chapters say what they use instead; but a method you have written
and tested yourself is a method whose failure modes you understand.

**Few problems, deeply.** Each problem is taken far enough to reach a real
result, such as Feigenbaum's constant or Onsager's critical temperature.
Depth makes the connections between problems visible, and the connections
are the real subject.

**Every number checked.** Each number in the book is printed by a program
that also asserts it, as a later section explains.

## The thread through the twelve chapters

Read in order, the chapters tell one story in three parts.

**Part I, linear** (Chapters 1–4), starts from the number system and its
noise floor, builds the two workhorses of linear algebra, separates integrators that are
merely accurate from those that respect the structure of mechanics, and ends
with the moral that linear physics *is* eigenvalue analysis: a chain of
coupled masses is a change of basis away from independent oscillators.

**Part II, nonlinear and chaotic** (Chapters 5–8), breaks superposition with
the pendulum, meets conserved quantities without closed-form solutions and
limit cycles that no linear system can have, and follows the period-doubling
route into chaos, first in a one-line map and then in the continuous Lorenz
flow, where a positive Lyapunov exponent puts a hard limit on prediction.

**Part III, information, heat and quanta** (Chapters 9–12), finds that a
chaotic map produces information at a rate equal to its Lyapunov exponent,
turns statistical mechanics into a Monte Carlo algorithm that shows a phase
transition, and ends with quantum mechanics, where the Schrödinger equation
becomes an eigenproblem for the routine of Chapter 2 and its time evolution
needs a propagator that conserves probability exactly.

Four ideas run under all three parts. *Spectral views*: the modified
wavenumber of a finite difference in Chapter 1 is the lattice dispersion
relation of Chapter 4 and the discretization error of the particle in a box
in Chapter 11. *Eigenproblems*: normal modes, quantum levels and, less
obviously, Lyapunov exponents (a power iteration on a product of matrices)
are all eigenvalue questions. *Structure preservation*: Verlet conserves a
shadow energy because it is symplectic, and Crank–Nicolson conserves
probability because it is unitary, which is one idea in classical and
quantum dress. *Stability*: the question "what does one step do to each
eigenmode?" decides the fate of every time-stepping scheme in the book.

## Who this book is for

The book is written for third- and fourth-year undergraduates in physics or
engineering, and serves equally for a first graduate course or for
self-study. The prerequisites are:

- **Calculus**, especially Taylor series with remainder, which underlies
  every error estimate here, and complex numbers including `e^{iθ}`.
- **Linear algebra**: matrices, eigenvalues and eigenvectors, and the
  spectral theorem for real symmetric matrices.
- **Ordinary differential equations**: first-order systems, the harmonic
  oscillator, linearization near a fixed point.
- **Classical mechanics** at an introductory level. Hamilton's equations
  help, and [Chapter 3](03-ode-integrators.md) introduces what it needs.
- **Quantum mechanics** at an introductory level: the Schrödinger equation,
  the particle in a box, the harmonic oscillator, the meaning of `|ψ|²`.
- **Probability**: averages, variances, distributions. Markov chains and
  entropy are developed from scratch.
- **Some C**: functions, loops, arrays, pointers, and compiling with `gcc`.

No course in numerical analysis is assumed; Part I builds it up. Readers who
know it can move quickly through [Chapter 1](01-floating-point.md) and
[Chapter 2](02-linear-algebra.md), whose error models are quoted throughout.
To run the code you need `gcc`, `make`, `bash` and `python3`, nothing else.

## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  and what you will be able to do at the end.
- It has three to five **sub chapters**, numbered `N.k`, each covering one
  major idea, such as the rounding model or symplectic integration.
- Each sub chapter has two to four **sections**, numbered `N.k.m`, and each
  section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. An
example works a concrete question and shows the output of the chapter's
example program in a shaded block starting `--- Example 3.1: title`, a
verbatim copy checked when the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations, numerical
experiments (change a parameter, predict the result, then run it) and
conceptual questions (why does this method fail here?). Every exercise has
an answer or hint, collapsible on the web and printed in full in the PDF;
numerical answers are checked like everything else.

Each chapter ends with **Further reading**, the canonical books and papers
for its subject. Works are cited in the text by author and year, such as
Feigenbaum (1978) or Onsager (1944), and the reading lists are merged into
one numbered **Bibliography** at the end of the book. Two appendices precede
it:

- **Appendix A, Running the course**: building and running the course
  program, and what each chapter verifies.
- **Appendix B, Code reference**: the course text, a chapter-by-chapter
  account of the course program's functions (`gauss_solve`,
  `jacobi_eigenvalues`, `elliptic_K` and the rest) and the numbers they
  produce.

## A roadmap

One paragraph per chapter follows. The numbers quoted are printed and
checked by the course program, and the chapter named derives each one.

**[Chapter 1](01-floating-point.md), Floating Point and Finite
Differences.** The IEEE-754 double, its machine epsilon `ε = 2⁻⁵²` ≈
`2.220×10⁻¹⁶`, and the unit roundoff `u = ε/2` that bounds the relative
error of every operation. Catastrophic cancellation: `(1 + 10⁻¹⁵) − 1` comes
out 11% wrong, because its input was rounded. Finite-difference error
orders, measured: halving the step halves the forward-difference error
(ratio 2.00) and quarters the central-difference error (ratio 4.00). Optimal
steps, Richardson extrapolation and compensated summation follow.

**[Chapter 2](02-linear-algebra.md), Linear Algebra: Ax = b and
Eigenvalues.** Gaussian elimination with partial pivoting, backward error
and the condition number; a 4×4 test system is solved to within `1.1×10⁻¹⁶`.
Then eigenvalues: power, inverse and Rayleigh-quotient iteration, and the
cyclic Jacobi method, verified on `tridiag(−1, 2, −1)`, whose eigenvalues
`2 − √2`, `2`, `2 + √2` recur throughout the book. Sturm sequences, which
count eigenvalues, return as the node theorem of quantum mechanics.

**[Chapter 3](03-ode-integrators.md), ODE Integrators: Order, Symplecticity,
Shadow Hamiltonians.** Local and global error, order and linear stability,
tested on the harmonic oscillator over 100 periods at step `h = 0.02`.
Explicit Euler multiplies the energy by `1 + h²` per step and ends with a
relative energy error of `2.9×10⁵`. Fourth-order Runge–Kutta (RK4) drifts
slowly one way, to `2.8×10⁻⁸`. Velocity Verlet, only second order, has a
larger error, `1.0×10⁻⁴`, that never grows. Verlet is symplectic: it
conserves a nearby *shadow* Hamiltonian, which predicts the measured maximum
error `h²/4` exactly.

**[Chapter 4](04-normal-modes.md), Normal Modes and the Dispersion
Relation.** `N` unit masses joined by unit springs between fixed walls.
Small oscillations decouple into normal modes whose squared frequencies are
the eigenvalues of Chapter 2's tridiagonal matrix,
`ω_k = 2 sin(kπ/(2(N + 1)))`, matched to `10⁻⁹`. Translation invariance
gives the dispersion relation `ω(k) = 2|sin(k/2)|`, and two masses per cell
open a band gap: the lattice viewpoint of Chapters 11 and 12 starts here.

**[Chapter 5](05-pendulum.md), The Nonlinear Pendulum.** For `θ″ = −sin θ`
the period is `T = 4K(sin(θ₀/2))`, a complete elliptic integral that the
arithmetic–geometric mean (AGM) evaluates to full precision in about five
iterations. An RK4 simulation that times the swing agrees to 0.01%. The
ratio `T/T₀` is 1.001 at `θ₀ = 0.1` but 2.57 at `θ₀ = 3.0`, where
`T = 16.1555`: nonlinearity is not a small correction.

**[Chapter 6](06-coupled-systems.md), Coupled Nonlinear Systems.** The
Lotka–Volterra equations hide a conserved quantity
`V = x − ln x + y − ln y`; in logarithmic variables they are Hamiltonian.
Monitoring `V`, which drifts by `3×10⁻¹⁵` under RK4, is how the simulation
is trusted. The Van der Pol oscillator pumps small oscillations and damps
large ones, so runs from `x₀ = 0.01` and `x₀ = 6.0` reach the same limit
cycle, of amplitude 2.020.

**[Chapter 7](07-logistic-map.md), The Logistic Map: Feigenbaum and
Lyapunov.** The map `x_{n+1} = r x_n(1 − x_n)` doubles its period again and
again on the way to chaos. Bisection on the superstable parameters gives
Feigenbaum's ratio `δ ≈ 4.681` from the first three doublings, against the
universal limit `4.6692…` shared by every one-hump map. The Lyapunov
exponent `λ = ⟨ln|f′(x)|⟩` is `−0.92` on the stable 2-cycle at `r = 3.2`,
and at `r = 4`, where the map is conjugate to a bit shift, `λ = ln 2`
exactly; the simulation gives 0.693146 against 0.693147.

**[Chapter 8](08-lorenz.md), The Lorenz System and the Lyapunov Spectrum.**
Lorenz's 1963 convection model with `σ = 10`, `ρ = 28`, `β = 8/3`,
integrated with RK4. Trajectories starting `10⁻⁸` apart reach order-one
separation: determinism without predictability. Benettin's renormalization
method gives the largest exponent, 0.898 against the literature's 0.906;
re-orthonormalizing several tangent vectors gives the whole spectrum, which
must contain a zero and sum exactly to `−(σ + 1 + β) = −41/3`. Ten times
better initial data extends the prediction horizon by only about 2.5 time
units.

**[Chapter 9](09-information-theory.md), Information Theory: Shannon, KL,
Free Energy.** Entropy, Kullback–Leibler relative entropy and mutual
information, with closed-form checks: a fair coin carries 1 bit, a 90/10
coin 0.469 bits, and a binary channel with 10% noise transmits
`1 − H₂(0.1) = 0.531` bits per use. Relative entropy to the Boltzmann
distribution is the excess free energy. Read as a stream of bits, the
logistic map at `r = 4` produces 1.000 bit per step: Chapter 7's `ln 2` in
other units, as Pesin's identity requires.

**[Chapter 10](10-ising.md), The 2D Ising Model.** Spins on a 16×16 lattice
sampled by Metropolis Monte Carlo, whose acceptance rule satisfies detailed
balance and so samples the Boltzmann distribution. The magnetization per
spin is 0.986 at `T = 1.5` and 0.124 at `T = 3.5`, and the specific heat
peaks at `T = 2.25`, against Onsager's exact `T_c = 2/ln(1 + √2) = 2.2692`.
Finite-size effects, critical slowing down and the Wolff cluster algorithm
complete the chapter.

**[Chapter 11](11-quantum-stationary.md), Quantum Stationary States.** On a
grid, `−ψ″/2 + Vψ = Eψ` becomes a symmetric matrix eigenproblem for Chapter
2's Jacobi routine. The particle in a box reproduces `E_n = n²π²/2` to
better than 1%, and the whole shortfall is the lattice dispersion of
Chapters 1 and 4. The harmonic oscillator gives the evenly spaced ladder
`E_n = n + ½`, with ground state 0.49969. Numerov's method and shooting
reach the same levels another way.

**[Chapter 12](12-quantum-dynamics.md), Quantum Dynamics: Unitarity and
Transmission.** Crank–Nicolson is a Cayley transform of the Hamiltonian, so
it conserves probability exactly; the run holds the norm to `10⁻¹²` over
4000 steps, each a tridiagonal solve costing `O(N)`. A Gaussian packet with
central energy equal to the barrier height splits, 0.457 transmitted and 0.543
reflected, where a classical particle would always bounce back. Why the
value is 0.457 and not the plane-wave 0.5 is a lesson in itself (see below).

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend on
one another. The table lists what each chapter uses; parentheses mark a
light dependence, one section or one comparison.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Floating point | (none) | all; especially 2, 4, 10, 11 |
| 2 Linear algebra | 1 | 4, 8, (9), (10), 11, 12 |
| 3 ODE integrators | 1 | 4, 5, 6, 8, 12 |
| 4 Normal modes | 2, 3, (1) | 11, 12 |
| 5 Pendulum | 3 | 6 |
| 6 Coupled systems | 3, (5) | 8 |
| 7 Logistic map | 1 | 8, 9 |
| 8 Lorenz | 3, 7, (2), (6) | 9 |
| 9 Information theory | 7, (2), (8) | 10 |
| 10 Ising model | 1, (2), (9) | (none) |
| 11 Quantum stationary | 2, 4, (1) | 12 |
| 12 Quantum dynamics | 3, 4, 11, (2) | (none) |

Some reading paths follow.

- **Numerical core**: Chapters 1, 2, 3, which everything else assumes.
- **Dynamics and chaos**: 1, 3, 5, 6, 7, 8. [Chapter 7](07-logistic-map.md)
  needs only Chapter 1, since a map has no integrator.
- **Statistical physics**: 1, 7, 9, 10. [Chapter 10](10-ising.md) can follow
  Chapter 1 directly if its section on relative entropy is taken on trust.
- **Quantum mechanics**: 1, 2, 4, 11, 12, with Chapter 3 needed for the
  stability analysis and the comparison with Verlet in Chapter 12.

A semester can take one chapter a week and leave time for a project, such as
the damped driven pendulum or the double-well tunnelling splitting.

## How to use the code

Two kinds of program accompany the book. Both are deterministic: all
randomness comes from a seeded generator, so every run reproduces the same
numbers to the last digit.

**The course program.** `main.c` holds all twelve chapters in about 1100
lines of C. From the course directory:

```bash
make run     # build and run all 12 chapters, writes out/*.dat
./run.sh     # the same, plus ASCII plots of the data in the terminal
make theory  # the theory companion's worked examples, 85 checks
```

Each check prints a `[PASS]` or `[FAIL]` line, and the run ends:

```text
=============================================
 scorecard: 34 / 34 checks passed
=============================================
```

Most of the 34 checks compare a computed value with an exact one: `2⁻⁵²`,
the spectrum of `tridiag(−1, 2, −1)`, the elliptic period of the pendulum,
`ln 2` for the logistic map, the quantum levels, the unitarity of
Crank–Nicolson. The rest test a qualitative property, such as the
magnetization being large below `T_c` and small above it. Each tolerance is
chosen from the chapter's error model and applied by a small helper,
`check_close`, which prints the computed value, the expected value and the
tolerance on the `[PASS]` line.

The program also writes data files to `out/`, which `./run.sh` draws as
terminal plots: the period-doubling cascade, the Lorenz butterfly, the
collapse of magnetization at `T_c` and the split wave packet.

**The chapter example programs.** Each chapter has its own program,
`book/examples/chNN.c`, that computes all its worked examples. Each example
begins with a call such as
`example("3.14", "Verlet's exact shadow energy on the oscillator")`,
which prints the `--- Example` header line, then prints the quoted numbers and
asserts each one with `CHECK` or `CHECK_CLOSE` from
`book/examples/book_check.h`:

```c
#define CHECK(cond, ...) book_check_((cond) ? 1 : 0, __FILE__, __LINE__, __VA_ARGS__)
```

`CHECK_CLOSE(got, want, tol, msg)` compares numbers, with a relative
tolerance for values above one. A failure goes to standard error, leaving
the quoted output intact, and makes the program exit nonzero. A chapter
program may include `main.c` to reuse the course's functions, so the book
and the course test the same code. To build and check the book:

```bash
make book-check          # every chapter
make book-check CH=7     # one chapter
```

This compiles and runs each example program, confirms that every output
block in the chapter appears verbatim in its output, and checks the
chapter's structure. A chapter passes only with zero failed checks.

**The principle.** *Every number in this book comes from a program that
asserts it.* If a chapter says that RK4's relative energy error is `2.8×10⁻⁸`,
one line of C computes that number and another compares it with an
independent value. If the code changes and the number moves, the build fails
before the text can go out of date.

## Why this discipline matters

In the laboratory, errors tend to make themselves known. In computation the
feedback is much weaker: a sign error, a factor of two in a step size or an
off-by-one loop bound still lets a program print plausible numbers. Worse,
wrong results are often *close* to right ones. The book practises three
habits against this.

**Check against something independent.** Test a result against a quantity
the method did not use: a closed form, a second algorithm, a conserved
quantity, a literature constant. Where no closed form exists, invariants
take its place: the conserved `V` of [Chapter 6](06-coupled-systems.md), or
the exact sum of the Lorenz exponents in [Chapter 8](08-lorenz.md), which
holds on every orbit.

**Check the scaling, not only the value.** A single number can agree by
luck; a convergence order cannot. Halving the step and seeing the error fall
by 2, 4 or 16 confirms that the method is the one you think it is and that
the error you see is the one you modelled.

**Explain every discrepancy.** A tolerance is only as good as its reason, so
each gap between computed and exact values is traced to rounding,
truncation, discretization, finite size or sampling. The box levels of
[Chapter 11](11-quantum-stationary.md) fall short of `n²π²/2` by the lattice
dispersion, no more. The Ising specific heat of [Chapter 10](10-ising.md) is
sampled on a temperature grid of spacing 0.25 with only 256 spins, so its
peak at `T = 2.25` is checked against `T_c = 2.2692` with a tolerance of 0.3
that reflects both.

The tunnelling result of [Chapter 12](12-quantum-dynamics.md) shows what is
at stake. The program measures a transmission of 0.457 for a packet whose
central energy `k₀²/2` equals the barrier height, where the plane-wave formula gives
0.5. An earlier version of the course text blamed the packet's spread of
energies, which sounds reasonable. Checking it showed the opposite:
averaging the continuum transmission over the packet *raises* it, to 0.503.
The real cause is the grid. The code's barrier covers 11 grid points, a
barrier 1.1 wide rather than 1, seen by a particle with the lattice
dispersion of [Chapter 4](04-normal-modes.md). The exact transmission of
that lattice Hamiltonian, averaged over the packet, is 0.4573, and
Crank–Nicolson reproduces it to `3×10⁻⁷`. A plausible explanation was wrong,
and only a check against an independent number exposed it.

## Notation and conventions

**Units.** The course uses dimensionless units, and in quantum mechanics
natural units `ħ = m = 1`, with Boltzmann's constant `k_B = 1`. This loses
no generality; it only chooses the scales. The oscillator `x″ = −x` has
period `T₀ = 2π`, so time is in units of `1/ω₀`; the pendulum `θ″ = −sin θ`
has `g/L = 1`; the chain of [Chapter 4](04-normal-modes.md) has unit masses
and springs. The maps and flows of Part II are dimensionless already. The
Ising coupling is `J = 1`, so `T_c = 2.2692` means `2.2692 J/k_B`. With
`ħ = m = 1` the Schrödinger equation reads `iψ_t = −ψ″/2 + Vψ`; for lengths
in a unit `a`, energies are in units of `ħ²/(ma²)`, so the box levels
`n²π²/2` of [Chapter 11](11-quantum-stationary.md) mean `n²π²ħ²/(2ma²)`.
Entropies are in bits with `log₂` and in nats with `ln`; one nat is `1/ln 2`
≈ 1.443 bits.

**Floating-point notation.** [Chapter 1](01-floating-point.md) defines these
with care.

- `fl(x)` is the double nearest the real number `x`, and `fl(a ∘ b)` the
  computed result of an operation `∘`.
- **Machine epsilon** `ε = 2⁻⁵²` ≈ `2.220×10⁻¹⁶` is the gap between 1 and
  the next larger double.
- The **unit roundoff** `u = ε/2 = 2⁻⁵³` ≈ `1.11×10⁻¹⁶` bounds the relative
  error of a correctly rounded operation: `fl(a ∘ b) = (a ∘ b)(1 + δ)` with
  `|δ| ≤ u`.
- An **ulp** (unit in the last place), `ulp(x)`, is the gap between `x` and
  the next double of larger magnitude; it equals `ε` on `[1, 2)` and doubles
  with each binade (power of two) above that.

Absolute error is `|x̂ − x|` and relative error `|x̂ − x|/|x|`, for a
computed `x̂` and exact `x`. `O(hᵖ)` means bounded by a constant times `hᵖ`
as `h → 0`, and a method has **order** `p` when its global error is `O(hᵖ)`.

**Mathematics in the text.** Inline formulas sit in the running text, as in
`ω_k = 2 sin(kπ/(2(N + 1)))`, with subscripts `x_n` or `xₙ` and superscripts
`e^{iωt}` or `h²`. Displayed equations stand on their own, indented:

    T = 4K(k),   K(k) = ∫₀^{π/2} dφ / √(1 − k² sin²φ),   k = sin(θ₀/2).

Time derivatives are `ẋ` or `x′`, partial derivatives `∂H/∂p` or `ψ_t`; `ln`
is the natural logarithm, and `⟨E⟩` an average over a distribution or over
time.

**Vectors and matrices.** Vectors are lower case (`x`, `q`, `p`, `ψ`) and
matrices upper case (`A`, `K`, `M`, `H`, `U`), with components `xᵢ` and
`Aᵢⱼ`; mathematical indices start at 1. `Aᵀ` is the transpose, `U†` the
conjugate transpose, `I` the identity, `‖x‖` the Euclidean norm and
`κ(A) = ‖A‖‖A⁻¹‖` the condition number. `tridiag(a, b, c)` has constant
sub-, main and super-diagonals `a`, `b`, `c`. Grids are uniform,
`x_j = x₀ + jh` in space and `tₙ = nΔt` in time; in the ODE chapters the
time step is also called `h`.

**C conventions in code excerpts.** Excerpts are short, real extracts of
`main.c` or of a chapter's example program, never pseudocode.

- **C11 and libm only**, compiled with
  `-std=c11 -Wall -Wextra -pedantic -O2`. Strict ISO C does not define
  `M_PI`, so the code defines it.
- **`double`** for real numbers, and `double complex` from `<complex.h>` for
  the wave functions of [Chapter 12](12-quantum-dynamics.md).
- **Arrays are zero-based** while the mathematics usually counts from 1: the
  mode `k = 1` of a formula is element `0` of an array.
- **Matrices are row-major** in a flat array: `Aᵢⱼ` of an `n×n` matrix is
  `A[i * n + j]`. Routines such as `gauss_solve` and `jacobi_eigenvalues`
  work in place and overwrite their input.
- **Randomness** comes from a seeded 64-bit xorshift* generator;
  `rng_uniform()` returns a double in `[0, 1)`.
- **Shared interfaces**, where several methods answer one question, are
  structs of function pointers, like the theory companion's `Integrator` and
  `Propagator`, so one test runs on every method.

The course's first routine shows the style. It finds machine epsilon by
halving until adding half of it to 1 no longer changes 1:

```c
static double machine_epsilon(void)
{
    double eps = 1.0;
    while (1.0 + eps / 2.0 > 1.0) eps /= 2.0;
    return eps;
}
```

It returns `2⁻⁵²`, and the course checks that it does: a property of the
machine, measured rather than assumed and verified against an exact value.
That is the book's method in miniature, and [Chapter
1](01-floating-point.md) starts there.

## Further reading

- W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P. Flannery,
  *Numerical Recipes: The Art of Scientific Computing*, 3rd ed., Cambridge
  University Press, 2007.
- M. Newman, *Computational Physics*, CreateSpace Independent Publishing
  Platform, 2013.
- N. J. Giordano and H. Nakanishi, *Computational Physics*, 2nd ed., Pearson
  Prentice Hall, 2006.
- R. H. Landau, M. J. Páez and C. C. Bordeianu, *Computational Physics:
  Problem Solving with Python*, 3rd ed., Wiley-VCH, 2015.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
  SIAM, 2002.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd ed.,
  Prentice Hall, 1988.
