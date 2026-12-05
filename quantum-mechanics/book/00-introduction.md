# Introduction

In 1900 the physics of light and heat had a glaring failure. The theory
that explained everything else predicted that a hot oven holds an infinite
amount of energy, nearly all of it in the ultraviolet. Planck removed the
infinity with an assumption he regarded as a formal device: that an
oscillator can hold energy only in whole packets of size `hν`. A quarter of a century
later that assumption had grown into quantum mechanics, a theory in which
the state of a particle is a complex wave, measurements have probabilities
rather than values, and two particles can be correlated in a way no
classical mechanism can copy. This book teaches that theory from Planck's
packets to Bell's theorem, in twelve chapters, with every number checked by
a program.

The book is for a student meeting quantum mechanics for the first time. It
asks for calculus, linear algebra, ordinary differential equations,
introductory mechanics and electromagnetism, and some Python. By the end you
will be able to set up and solve the Schrödinger equation for wells,
barriers, the oscillator and the hydrogen atom; to work with spin, angular
momentum and two-level systems in matrix form; to estimate energies by
perturbation theory and the variational principle; and to explain why the
correlations of an entangled pair cannot be explained by hidden
instructions. You will also be able to turn each of these problems into a
few lines of NumPy, and to say how far to trust the numbers that come out.

This Introduction says what the subject is and why it matters, how the
book is built and in what orders it can be read, what it assumes, how its
code is used, and the conventions it follows.

## What quantum mechanics is

Quantum mechanics is the physics of systems small, cold or isolated
enough that the discreteness of action shows. Planck's constant
`h`, or `ħ = h/(2π)`, sets the scale. When the action of a motion, an
energy times a time or a momentum times a length, is comparable to `ħ`, the
classical description fails, and it fails in a definite, repeatable way.
Electrons in atoms, molecules and solids live in that regime; so do
photons, nuclear spins in a magnet, and the vibrations of a crystal at low
temperature.

The theory has a small number of rules, and the book introduces them one
at a time.

- **States are vectors.** The state of a particle is a complex wave
  function `ψ(x, t)`, or more generally a vector `|ψ⟩` in a complex vector
  space. Vectors add, so states superpose.
- **Probabilities come from squared amplitudes.** `|ψ(x, t)|² dx` is the
  probability of finding the particle in `[x, x + dx]` (Born 1926). Two
  ways for a thing to happen add their *amplitudes*, and the probability is
  the square of the sum. That is where interference comes from.
- **Observables are Hermitian operators.** A measurement of an observable
  `A` returns one of the eigenvalues of `A`, with a probability given by
  the overlap of the state with the eigenvector.
- **Evolution is linear and unitary.** The Schrödinger equation
  `iħ ∂ψ/∂t = Hψ` (Schrödinger 1926) moves the state forward in time, and
  it preserves total probability exactly.
- **Order matters.** Position and momentum do not commute,
  `[x, p] = iħ`, and from that one equation follow the uncertainty
  relation, the zero-point energy and the ladder of oscillator levels.
- **Composite systems multiply.** Two systems live in the tensor product
  of their spaces, which contains entangled states that are not products of
  single-system states. Identical particles add one more rule: their joint
  state is symmetric (bosons) or antisymmetric (fermions) under exchange.

The rules are strange at first. The book introduces each one where an
experiment or a calculation needs it, and turns each into a calculation
you can run.

A comparison shows how far the new rules move us from classical physics.
Each row is a result derived in the chapter named.

| Question | Classical answer | Quantum answer | Chapter |
|---|---|---|---|
| Energy of a mode of cavity radiation | `k_B T` each, for infinitely many modes | `hν/(e^{hν/k_B T} − 1)`; high modes freeze out | 1 |
| What is the state? | a point `(x, p)` in phase space | a complex wave `ψ(x)` | 2 |
| Can `x` and `p` both be sharp? | yes | no: `Δx Δp ≥ ħ/2` | 3 |
| Allowed energies of a trapped particle | any value from zero up | a discrete set, the lowest above the bottom | 4, 5 |
| Particle below the top of a barrier | always reflected | transmitted, with a probability of order `e^{−2κa}` | 6 |
| Component of an atom's magnetic moment along `z` | any value in a range | two values: two spots | 8 |
| Can angular momentum point along `z`? | yes | never: `⟨L_x²⟩ + ⟨L_y²⟩ > 0` | 9 |
| Two identical particles | labelled, independent | symmetric or antisymmetric; exclusion | 12 |
| Correlation `S` of two separated systems | `−2 ≤ S ≤ 2` | `S` up to `2√2` in size | 12 |

## Why it matters

Quantum mechanics is not a specialist's theory at the edge of physics. It
is the working theory of the matter and light that engineers and
scientists build with.

**Matter itself.** Why atoms have a size and do not collapse, why the
periodic table has its shape and why chemical bonds form: all are quantum
mechanical. The size of hydrogen
is the Bohr radius `a₀ = 0.52917721 Å`, built from `ħ`, the electron mass
and its charge, and its binding energy is 13.6 eV (13.605693 eV for an
infinitely heavy nucleus, 13.598287 eV with the proton's motion). [Chapter 10](10-hydrogen.md)
derives both, and [Chapter 11](11-approximation-methods.md) gets within a few percent of the ground state
of helium, the first atom with two electrons.

**Electronics and optics.** The band structure of semiconductors, the
transistor, the light-emitting diode and the laser are applications of the
ideas in this book: bound states in wells ([Chapter 4](04-square-wells.md)), tunnelling through
barriers ([Chapter 6](06-tunneling.md)) and driven transitions between two levels ([Chapter
7](07-two-level-systems.md)). The resonant-tunnelling diode is the double barrier of [Chapter 6](06-tunneling.md),
which, at the right energy, transmits everything although each barrier
alone passes only a few percent. A scanning tunnelling microscope (Binnig
et al. 1982) images single atoms because its current falls by a factor of
about 8.8 for each ångström of extra gap.

**Measurement and medicine.** Nuclear magnetic resonance and magnetic
resonance imaging flip proton spins with radio waves near 127.7 MHz in a
3 T scanner; electron spin resonance works near 9.8 GHz at 0.35 T. Both
numbers come from the Larmor precession of [Chapter 8](08-spin.md). Atomic clocks, the
definition of the second and the precision spectroscopy that measures the
fundamental constants rest on driven two-level systems ([Chapter 7](07-two-level-systems.md)) and on
spectra as well understood as hydrogen's ([Chapter 10](10-hydrogen.md)).

**Information.** A two-level system is a qubit. The Bloch sphere of
[Chapter 8](08-spin.md), the unitary evolution and Rabi oscillations of [Chapter 7](07-two-level-systems.md), and
the entanglement and Bell correlations of [Chapter 12](12-entanglement-and-bell.md) are the vocabulary of
quantum computing and quantum communication. [Chapter 12](12-entanglement-and-bell.md) also proves the
limit on all such schemes: entanglement cannot carry a message by itself.

**Understanding.** A theory that predicts probabilities, not outcomes,
and whose correlations break an inequality that every local,
pre-determined model obeys (Bell 1964), forces a careful look at what "the
state" of a system means. [Chapters 3](03-uncertainty.md), [8](08-spin.md) and [12](12-entanglement-and-bell.md) take that question up.

## How this book teaches quantum mechanics

The book grows out of a course, *An Introduction to Quantum Mechanics*,
built around one Python module, `qm.py`, and twelve notebooks. The
course's theory companion states each chapter's results tersely, for a
reader who already knows the subject. This book takes the same material,
keeps every result, derivation and number, and teaches it at the pace of a
student meeting it for the first time.

Three choices shape it.

**Every problem becomes linear algebra.** On a computer a differential
equation becomes a matrix and an energy level an eigenvalue. One
tridiagonal finite-difference Hamiltonian gives the levels of the box, the
finite well, the oscillator and the radial equation. Spin is a 2×2 matrix
problem, angular momentum a `(2j + 1)`-dimensional one, the Stark effect a
4×4 block, and scattering a product of 2×2 transfer matrices. If you can
diagonalize a Hermitian matrix, you already hold the main computational
tool of quantum mechanics; the book shows you where to point it.

**Every numerical answer is checked against an independent one.** The
calculations are not black boxes. Most are compared with an exact answer
derived in the text: Wien's constant from the Lambert W function, the
spreading of a Gaussian packet, the bound-state condition of the finite
well, the Hermite functions, the barrier transmission, Rabi's formula, the
hydrogen spectrum. Agreement tests the code; disagreement, when it is
predicted, teaches the physics or the numerics. A grid wave packet that
arrives 0.8% late, or a 1s energy on a uniform grid that comes out too
*high*, is not a bug. Each is a quantitative lesson, explained in its
chapter.

**Every chapter has a place where intuition fails.** Quantum mechanics
punishes classical habits, and numerical work punishes careless ones.
Each chapter names a natural expectation that turns out wrong and shows
why: that a transmission probability is `|t|²`, that a finer grid always
fixes an energy, that more terms of a series give a better answer, that a
good energy means a good wave function, that a measurement on one
particle can send a signal to another.

### Analogies, comparisons and callbacks

The theory is abstract, so the book explains each idea more than one way.
It draws on physical analogies such as these:

- the harmonics of a guitar string for standing waves in a box, where the
  allowed wavelengths are fixed by the ends;
- the trade-off between a short drum hit and a pure tone for the
  uncertainty relation: a sound that is short in time is broad in
  frequency, and the python-audio course derives the same inequality as
  Gabor's limit `Δt Δf ≥ 1/(4π)` (Gabor 1946);
- frustrated total internal reflection for tunnelling, where an
  evanescent light wave crosses a thin gap that ray optics forbids;
- a spinning top's precession for the Larmor precession of a spin;
- a globe for the Bloch sphere, on which every state of a spin is a point;
- seats in a theatre for the Pauli principle;
- two gloves in two boxes for the correlations of an entangled pair, and
  the reason that picture fails.

It also compares: classical against quantum, the infinite well against the
finite one, a step up against a step down, a uniform grid against a
logarithmic one, the variational bound against perturbation theory. And it
calls back. The ladder operators of the oscillator in [Chapter 5](05-harmonic-oscillator.md) come back
as the angular-momentum ladders of [Chapter 9](09-angular-momentum.md) and the anharmonic
perturbation series of [Chapter 11](11-approximation-methods.md). The infinite-well states of [Chapter 4](04-square-wells.md)
return as the orbitals of identical particles in [Chapter 12](12-entanglement-and-bell.md). The
commutator `[x, p] = iħ` of [Chapter 3](03-uncertainty.md) returns in the oscillator of [Chapter
5](05-harmonic-oscillator.md) and the angular momentum of [Chapter 9](09-angular-momentum.md).

## The thread through the twelve chapters

Read in order, the chapters tell one story in four parts.

**Part I, waves and probability** ([Chapters 1](01-planck-and-photons.md)–[3](03-uncertainty.md)), starts from the
experiments that broke classical physics: cavity radiation, the
photoelectric effect and electron diffraction. It introduces the wave
function, its probability interpretation and the Schrödinger equation, and
it ends with the formal rules: observables as operators, measurement,
commutators and the uncertainty relation.

**Part II, one dimension** ([Chapters 4](04-square-wells.md)–[6](06-tunneling.md)), solves the Schrödinger equation
for the standard one-dimensional problems. Bound states in wells give
discrete energies; the oscillator gives the ladder of equally spaced
levels and the first quantum states that move like classical particles;
scattering from steps and barriers gives reflection above a barrier and
transmission below it.

**Part III, matrices, spin and rotation** ([Chapters 7](07-two-level-systems.md)–[9](09-angular-momentum.md)), changes the
language from functions to vectors. Dirac notation and the spectral
theorem make the time evolution of any finite system a matrix
exponential; spin one-half is the simplest such system and the first that
has no classical wave at all; angular momentum in general follows from its
commutators alone.

**Part IV, atoms, approximations and many particles** ([Chapters 10](10-hydrogen.md)–[12](12-entanglement-and-bell.md)),
applies everything to the hydrogen atom, then develops the two
approximation methods that reach the problems with no closed form,
perturbation theory and the variational principle, and ends with two
particles: exchange symmetry, entanglement and Bell's theorem.

Four more ideas run under all four parts, besides the eigenproblem.

- **Commutators.** `[x, p] = iħ` gives the uncertainty relation ([Chapter
  3](03-uncertainty.md)), the oscillator ladder (5) and, through `L = r × p`, the
  angular-momentum algebra (9). No finite matrices can satisfy it, and the
  book shows exactly how a grid (3) and a truncated basis (5) fail.
- **Amplitudes add.** Two slits ([Chapter 1](01-planck-and-photons.md)), resonant tunnelling through
  two barriers (6), a chain of Stern–Gerlach magnets (8) and the CHSH
  combination (12) are the same rule at work: add amplitudes, then square.
- **Symmetry and degeneracy.** Parity splits the well states into even
  and odd ([Chapter 4](04-square-wells.md)), rotations give `2l + 1` equal levels (9), hidden
  symmetries give the extra degeneracies of the 3D oscillator (9) and of
  hydrogen (10), the Stark effect is linear only because of that
  degeneracy (11), and exchange symmetry separates bosons from fermions
  (12).
- **The discretization is physics too.** A grid has a dispersion relation
  of its own: it slows wave packets ([Chapter 2](02-schrodinger-equation.md)), biases the momentum
  spread (3), lowers the oscillator levels by a predictable amount (5),
  and meets the nuclear cusp of hydrogen head-on (10). Each error is
  predicted in closed form and then measured.

## A roadmap

One paragraph per chapter follows, with the result each builds to. The
numbers are printed and checked by the course's programs, and the chapter
named derives each one.

**[Chapter 1](01-planck-and-photons.md), Why Quantum: Planck, Photons and de Broglie Waves.**
Classical statistical mechanics gives each mode of cavity radiation the
energy `k_B T`, and the number of modes grows as `ν²` without bound: the
ultraviolet catastrophe. Planck's quantized oscillators give
`⟨E⟩ = hν/(e^{hν/k_B T} − 1)`, and the ratio of the classical law to
Planck's is `(eˣ − 1)/x`, with `x = hν/(k_B T)`: 1.00502 at `x = 0.01`,
1.71828 at `x = 1` and 2202.5 at `x = 10`. The classical energy
stored below `x = 2.6908` already equals Planck's total, and that point
lies below the peak of the spectrum at `x = 2.821`. Wien's peak
`x = 4.9651142317` gives the constant `b = 2.8977720 mm K`, and the integral `π⁴/15` gives the Stefan–Boltzmann
constant. Einstein's photons explain the photoelectric line
`eV_s = hν − φ` (a 2.28 eV work function has its threshold at 543.8 nm);
de Broglie's matter waves give a 100 eV electron the wavelength 0.1226 nm,
and a 54 eV electron 0.1669 nm, which is why Davisson and Germer saw 54 eV
electrons diffract from nickel at 50.9°, against the 50° they measured. A two-slit pattern, built one
detection at a time, shows that what interferes is an amplitude.

**[Chapter 2](02-schrodinger-equation.md), The Wave Function and the Schrödinger Equation.** Born's
rule, the Schrödinger equation, and the probability current that makes
probability flow like a conserved fluid. Stationary states turn the
equation into the eigenvalue problem `Hφ = Eφ`, and a general solution is
a superposition of them, whose averages oscillate at the Bohr frequencies. A free
Gaussian packet moves at the group velocity `ħk₀/m` and spreads as
`σ(t) = σ₀ √(1 + (ħt/(2mσ₀²))²)`; propagated by the fast Fourier
transform, it matches the closed form to `10⁻¹³`. An electron packet 1 nm
wide doubles its width in 29.9 fs; a 1 μg grain localized to 1 μm takes
about a million years. The naive alternative, a finite-difference grid
with `h = 0.1`, delivers a packet to 9.921 instead of 10: 0.8% slow, as
the lattice group velocity `ħ sin(kh)/(mh)` predicts exactly.

**[Chapter 3](03-uncertainty.md), Observables, Operators and Uncertainty.** Observables become
Hermitian operators, and measurement becomes a statement about
eigenvalues and probabilities. Momentum space is a Fourier transform away.
From `[x, p] = iħ` and the Cauchy–Schwarz inequality follows Robertson's
`ΔA ΔB ≥ ½|⟨[A, B]⟩|`, and hence `Δx Δp ≥ ħ/2`, an equality only for
Gaussians. The ground state of a box has `Δx Δp = 0.568 ħ`, 13.6% above
the bound. Computing that number shows something about numerics: the
finite-difference estimate converges at second order, the FFT estimate
only at first, because the box state has kinks at the walls. On a grid
the commutator `[X, P]` has trace zero, as every commutator of finite
matrices must, so it cannot equal `iħ`; for the highest lattice mode its
expectation is almost `−iħ`. The chapter separates the uncertainty
relation, a property of a state, from the disturbance caused by a
measurement.

**[Chapter 4](04-square-wells.md), Square Wells and Bound States.** The infinite well gives
`E_n = n²π²ħ²/(2mL²)`, with `E₁ = 0.376 eV` for an electron in a 1 nm
box. The finite well is solved twice: by root finding on the matching
conditions, and as an eigenproblem on a grid. A well with `z₀ = 8` holds
`⌈2z₀/π⌉ = 6` bound states, and for the five deepest the two methods,
after Richardson extrapolation, agree to `10⁻⁵`. In one dimension every
attractive well, however shallow, binds at least one state; in three it
need not. Two
numerical lessons follow: sampling the step of the well naively makes the
error first order instead of second, 54.6 times larger at the same cost,
and a box that is too small pushes the weakly bound sixth state up through
zero and out of the spectrum. The delta well,
`E = −mα²/(2ħ²)`, closes the chapter.

**[Chapter 5](05-harmonic-oscillator.md), The Harmonic Oscillator.** The ladder operators `a` and `a†`
give the spectrum `E_n = ħω(n + ½)` without solving a differential
equation, and the Hermite functions follow from a recurrence that is
stable for any `n`. Truncating the infinite matrices to `N` levels breaks
the commutator in exactly one place: `[a, a†]` becomes
`diag(1, …, 1, −(N − 1))`, as the trace argument demands. The same
truncated `x` is a perfect quadrature generator, whose eigenvalues are the
zeros of `H_N`. A coherent state with `α = 2` has a Poisson number
distribution with mean and variance 4, follows the classical orbit, and
keeps `Δx·Δp = ½` at all times. On the grid, the levels sit below the
exact ones by `h²(2n² + 2n + 1)/32`, a formula that predicts the
measured errors to within 0.3%.

**[Chapter 6](06-tunneling.md), Scattering in One Dimension: Steps, Barriers and
Tunneling.** Unbound states are measured by currents, and reflection and
transmission must satisfy `R + T = 1`. At a step with `E = 2V₀` the
transmitted amplitude has `|t|² = 1.37`, yet the probability is
`T = 0.97`: forgetting the velocity factor breaks probability. The
rectangular barrier partly transmits below its top and partly reflects
above it, with `T = 1` exactly at the transmission resonances. A transfer-matrix method
handles any staircase potential and agrees with the closed forms to
`10⁻¹²`. The WKB estimate `e^{−2∫κ dx}` gets the exponent right but
misses a prefactor, `16E(V₀ − E)/V₀²` for a thick rectangular barrier
(4 at half the barrier height).
Two barriers that each pass 2.2% transmit everything at resonance, and an
STM current falls by a factor 8.8 per ångström.

**[Chapter 7](07-two-level-systems.md), Dirac Notation and Two-Level Systems.** Kets, bras,
completeness and the spectral theorem turn operator algebra into matrix
algebra. The time-evolution operator `U(t) = e^{−iHt/ħ}` is built from the
eigendecomposition and checked against an independent matrix exponential.
A driven two-level system obeys Rabi's formula: with the detuning half the
Rabi frequency, at most 80% of the population is transferred, at the
generalized frequency `1.118Ω`, while a resonant π pulse inverts it
completely. Two coupled levels never cross; their gap has the minimum
`2|V|`. And eigenvectors come with an arbitrary phase, so two correct
solvers can disagree about them; the chapter shows what to compare
instead.

**[Chapter 8](08-spin.md), Spin One-Half.** Silver atoms in a field gradient make two
spots, not a smear (Gerlach and Stern 1922). Spin is a two-dimensional
complex vector space with the Pauli matrices, whose algebra holds exactly
in floating point. Every spin state is a point on the Bloch sphere, and a
chain of Stern–Gerlach magnets shows the Born rule multiplying along a
sequence of measurements: a quarter of a `+z` beam comes out `−z` after an
`x` filter. A spin in a field precesses at the Larmor frequency, 28.024951
GHz/T for the electron and 42.57748 MHz/T for the proton, a ratio of
658.211. After a full turn of `2π` every observable is back, but the state
has changed sign; only `4π` restores it, as neutron interferometers have
shown.

**[Chapter 9](09-angular-momentum.md), Angular Momentum in Three Dimensions.** From the commutators
alone follow `j = 0, ½, 1, 3/2, …`, `m = −j … j` and the ladder matrix
elements, a recipe for the matrices of any `j`. Orbital angular momentum
has integer `l` and the spherical harmonics as eigenfunctions, checked to
be orthonormal by exact quadrature. A central potential separates into the
one-dimensional radial equation with a centrifugal barrier, and the
three-dimensional oscillator shows an extra degeneracy that rotations
alone do not explain. The vector model is examined and corrected:
angular momentum can never point along `z`, its smallest cone angle falls
from 45° at `l = 1` to 17.5° at `l = 10`, and the state `|l, l⟩` is the
minimum-uncertainty state of rotations.

**[Chapter 10](10-hydrogen.md), The Hydrogen Atom.** In atomic units the radial equation
gives `E_n = −13.605693 eV · Z²/n²`, independent of `l`, with degeneracy
`n²`. The finite mass of the proton moves the ground state to
`−13.598287 eV`, a shift of 7.4 meV. The Balmer line Hα is at 656.470 nm in
vacuum and 656.288 nm in standard air, and the chapter insists on saying
which. A radial solver on a logarithmic grid, made reliable by a
shift-invert trick, reproduces the `l ≥ 1` levels to a few `10⁻¹²`
hartree after Richardson extrapolation, and the s levels up to exactly the
small shift its inner wall predicts. On a uniform grid, by contrast, the
1s energy is too high, with an error 48 times that of 2p at the same
spacing; the
culprit is the cusp of the wave function at the nucleus.

**[Chapter 11](11-approximation-methods.md), Approximation Methods: Perturbation Theory and the
Variational Principle.** Rayleigh–Schrödinger perturbation theory for
the anharmonic oscillator gives the series
`½ + (3/4)λ − (21/8)λ² + (333/16)λ³ − …`, whose coefficients grow
factorially (Bender and Wu 1969): its radius of convergence is zero, and
at `λ = 0.1` it is best at second or third order and wrong by more than 1
at tenth. Degenerate perturbation theory gives the linear Stark effect of
hydrogen's `n = 2` level. The variational principle bounds the ground
state from above: a Gaussian trial is 2.0% high for the quartic
oscillator, yet puts ten times too much probability in the tail. For
helium the chain of approximations runs from `−2.75` (first order) through
`−2.847656` (the screened exponent `27/16`) and the Hartree–Fock limit
`−2.86168` to the exact `−2.903724` hartree; the last gap, `−0.0420`
hartree, is the correlation energy.

**[Chapter 12](12-entanglement-and-bell.md), Identical Particles, Entanglement and Bell's Theorem.**
Identical particles are symmetric or antisymmetric under exchange, and
the antisymmetric Slater determinant enforces Pauli exclusion. With the
same two box orbitals and no interaction at all, bosons sit closer
together than distinguishable particles and fermions farther apart: rms
separations of 0.20 L, 0.32 L and 0.41 L. The Schmidt decomposition
measures entanglement, 1 bit for the spin singlet. Bell's argument, in the
CHSH form, bounds every local hidden-variable model by `|S| ≤ 2`; quantum
mechanics reaches `2√2 = 2.828`, and no choice of angles does better
(Tsirelson 1980). The book ends with the reason this does not allow
faster-than-light messages: whatever Alice measures, Bob's own state stays
`𝟙/2`.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses; parentheses mark
a light dependence, one section or one comparison.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Planck, photons, de Broglie | (none) | 2, (10) |
| 2 Schrödinger equation | 1 | 3, 4, 6, 7, (5) |
| 3 Operators, uncertainty | 2 | 4, 5, 7, 8, 9, (12) |
| 4 Square wells | 2, 3 | 5, 6, 9, (10), (11), (12) |
| 5 Harmonic oscillator | 3, 4, (2) | 9, 11 |
| 6 Scattering, tunneling | 2, 4 | (11) |
| 7 Dirac notation, two levels | 2, 3 | 8, 11, 12 |
| 8 Spin one-half | 3, 7 | 9, 12 |
| 9 Angular momentum | 3, 4, 5, 8 | 10, 11, (12) |
| 10 Hydrogen | 9, (1), (4) | 11 |
| 11 Approximation methods | 5, 7, 9, 10, (4), (6) | (12) |
| 12 Identical particles, Bell | 7, 8, (3), (4), (9), (11) | (none) |

Read down the "Uses" column and the structure is clear. [Chapters 2](02-schrodinger-equation.md) and [3](03-uncertainty.md)
are the foundation of everything after them. [Chapter 6](06-tunneling.md) is a branch that
later chapters touch only lightly, and [Chapter 12](12-entanglement-and-bell.md) can follow [Chapter 8](08-spin.md)
directly, borrowing `s(s + 1)` from [§9.1.2](09-angular-momentum.md#912-ladder-operators-and-the-spectrum)
and the first-order energy shift from
[§11.1.1](11-approximation-methods.md#1111-expanding-in-a-small-parameter). The
heaviest chapter in prerequisites is [Chapter 11](11-approximation-methods.md), which draws on the
oscillator, the matrix language, angular momentum and hydrogen at once.

Some reading paths follow.

- **The core**: [Chapters 1](01-planck-and-photons.md)–[5](05-harmonic-oscillator.md). They contain the wave function, the
  Schrödinger equation, the uncertainty relation and the two exactly
  solvable bound-state problems that everything else builds on. A reader
  who knows the experimental history may skim [Chapter 1](01-planck-and-photons.md), but its results
  (`E = hν`, `p = h/λ`) are used from [Chapter 2](02-schrodinger-equation.md) on.
- **Toward devices and engineering**: 1, 2, 3, 4, 6, then 7. Wells,
  barriers and transmission are the physics of semiconductor
  heterostructures and tunnelling devices, and [Chapter 7](07-two-level-systems.md)'s driven two-level
  system is at the heart of lasers and atomic clocks.
- **Toward quantum information**: 2, 3, 7, 8, 12. [Chapter 7](07-two-level-systems.md) can be read
  right after [Chapter 3](03-uncertainty.md); it needs only the Schrödinger equation and the
  idea of a Hermitian operator. This path reaches the Bloch sphere, Rabi
  oscillations, entanglement and Bell's theorem in five chapters.
- **Toward atoms and chemistry**: 2, 3, 4, 5, 9, 10, 11, with 8 for spin.
  It ends with helium and the correlation energy, the starting point of
  quantum chemistry.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project. A shorter course can stop after [Chapter 8](08-spin.md) with a complete
account of wave mechanics and spin, or replace [Chapter 6](06-tunneling.md) by [Chapter 12](12-entanglement-and-bell.md).

## What you need to know beforehand

The book assumes the second-year mathematics and physics of a physics or
engineering degree, and no quantum mechanics.

- **Calculus**, including integration by parts, Taylor series, Gaussian
  integrals and partial derivatives. Integration by parts is used more
  than any other tool: it proves that momentum is Hermitian, gives the
  probability current, and turns the hydrogen cusp into a formula.
- **Complex numbers.** `e^{iθ} = cos θ + i sin θ`, the modulus `|z|`, the
  conjugate `z*`, and `|z|² = z*z`. Quantum amplitudes are complex, and
  every probability in the book is a squared modulus.
- **Linear algebra**: vectors, matrices, eigenvalues and eigenvectors,
  orthonormal bases, and, for complex vectors, the conjugate transpose and
  Hermitian matrices. The central fact, that a Hermitian matrix has real
  eigenvalues and an orthonormal basis of eigenvectors, is used in every
  chapter and established in [Chapters 3](03-uncertainty.md) and [7](07-two-level-systems.md).
- **Ordinary differential equations**: linear second-order equations with
  constant coefficients, the oscillator `y″ = −ω²y`, exponential and
  oscillating solutions, and boundary conditions.
- **Mechanics and electromagnetism**: energy, momentum, angular momentum,
  the harmonic oscillator, waves and interference, the magnetic moment of
  a current loop, and the Coulomb potential.
- **Probability**: mean, variance and standard deviation of a
  distribution, discrete and continuous. The Poisson distribution of
  [Chapter 5](05-harmonic-oscillator.md) and the entropy of [Chapter 12](12-entanglement-and-bell.md) are introduced where they appear.
- **Python**: functions, loops, and enough NumPy to make and slice arrays
  and multiply matrices with `@`. New NumPy and SciPy calls are explained
  where they first appear.

The book develops the rest. The Fourier transform enters in [Chapter 2](02-schrodinger-equation.md) and
becomes the change from position to momentum in [Chapter 3](03-uncertainty.md). Dirac notation,
used informally from [Chapter 3](03-uncertainty.md), is set out in full in [Chapter 7](07-two-level-systems.md). Spherical coordinates and the
spherical harmonics are set up in [Chapter 9](09-angular-momentum.md), and the special functions
(Hermite, Laguerre, Legendre) are built from recurrences or taken from
SciPy, with a check that they are what the text says.

No numerical analysis is assumed either. The finite-difference
approximation of a second derivative, its `h²` error, Richardson
extrapolation and the idea of a convergence order are developed in
[Chapters 2](02-schrodinger-equation.md) and [4](04-square-wells.md), where they are first needed. Readers who want the
algorithms behind the eigenvalue solvers, or a time-stepping alternative
to diagonalization, will find them in the computational-physics book,
§2.3–2.4 and §12.2, which treat the same Schrödinger problems in C.

## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each covering one
  major idea, such as the finite well or the variational principle.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, and
  each section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. An
example works a concrete question and shows the output of the chapter's
example program in a shaded block that starts with a header line such as
`--- Example 4.3: title`. The block is a verbatim copy of what the program
prints, checked whenever the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations (show
that the `n`-th box state has `Δx Δp = ħ√(n²π²/12 − 1/2)`),
computations with the module (change a parameter, predict the result,
then run it), estimates in SI units (how long does a neutron's spin take
to precess in a 10 mT field?), and conceptual questions (why can the
hydrogen ground state have no linear Stark effect?). Every exercise has an
answer or a hint, collapsible on the web and printed in full in the PDF.
Numerical answers are checked by the same programs as the examples.

Each chapter ends with **Further reading**: the textbooks and original
papers for its subject. Works are cited in the text by author and year,
such as Planck (1901) or Bell (1964), and the reading lists are merged into
one numbered **Bibliography** at the end of the book. Two appendices
precede it:

- **Appendix A, Running the course**: installing the dependencies and
  running the notebooks and the checks.
- **Appendix B, Code reference**: every function of `qm.py`, chapter by
  chapter, with its arguments, its units and the numbers to expect.

## How to use the code

The book teaches through the course's own code. Three kinds of program
accompany it, all in Python with NumPy and SciPy, and all deterministic:
random numbers come from seeded generators, so every run reproduces the
same digits.

### The module `qm.py`

All of the course's code is one module, `qm.py`. Its first block is a
**shared core** used by every chapter: physical constants (CODATA 2022,
through `scipy.constants`), grids, the finite-difference Hamiltonian,
time evolution, and small linear-algebra helpers such as `commutator`,
`kron`, `expectation` and `partial_trace`. One block of functions per
chapter follows, from `planck_radiance_nu` in [Chapter 1](01-planck-and-photons.md) to
`bob_state_after_alice_measures` in [Chapter 12](12-entanglement-and-bell.md). The book refers to the
functions by name and quotes them where the code teaches something.

The core's most-used function shows the style. It builds the matrix that
replaces `H = −(ħ²/2m) d²/dx² + V(x)` on a grid of spacing `h`:

```python
def fd_hamiltonian(potential, h, mass=1.0, hbar=1.0):
    """Second-order finite-difference H = -ħ²/(2m) d²/dx² + V on a uniform
    grid with Dirichlet walls. `potential` is the array V(x_i). Dense."""
    v = np.asarray(potential, dtype=float)
    n = v.size
    t = hbar**2 / (2 * mass * h**2)
    return np.diag(v + 2 * t) - t * np.eye(n, k=1) - t * np.eye(n, k=-1)
```

A few lines, and a tridiagonal matrix with `V(x_i) + ħ²/(mh²)` on the
diagonal and `−ħ²/(2mh²)` beside it. The same matrix, built by this
function or handed straight to a tridiagonal eigensolver, gives the naive
wave-packet grid of [Chapter 2](02-schrodinger-equation.md), the box state of [Chapter 3](03-uncertainty.md), the finite well
of [Chapter 4](04-square-wells.md) and the oscillator of [Chapter 5](05-harmonic-oscillator.md); with a centrifugal term added
to the potential and a wall at `r = 0`, the radial equation of [Chapter 9](09-angular-momentum.md); and a modified form of the same stencil, on a logarithmic grid,
hydrogen and helium in [Chapters 10](10-hydrogen.md) and [11](11-approximation-methods.md). Learning what this matrix does
well, and what it does badly, is learning much of the numerical side of
the book.

Many functions take `mass` and `hbar` as keyword arguments, defaulting to
the model units `ħ = m = 1`. Passing `mass=qm.M_E, hbar=qm.HBAR` turns the
same function into an SI calculation, which is how the book moves between
a dimensionless model and an electron in a real device.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-planck-and-photons.ipynb` to `ch12-entanglement-and-bell.ipynb`.
The notebooks draw the figures that this book can only describe in words:
Planck's curves against Rayleigh–Jeans, a wave packet spreading, the
bound states of a well, the transmission of a barrier as a function of
energy, Rabi oscillations, the radial probability densities of hydrogen,
the singlet's correlations against a local model. Each ends with a few
things to try. The book points to the notebook wherever a plot would help,
and it is worth having the chapter's notebook open while reading. From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all 12 notebooks into out/ (about 5 s each)
```

or `jupyter lab notebooks/` to work interactively. The notebooks are kept
without outputs; `make run` writes executed copies to `out/`.

### The theory checks

The course's theory companion quotes a few hundred numbers, and a single
program, `theory_examples.py`, computes and checks all of them through
`qm.py`. It needs only NumPy and SciPy and runs in a few seconds:

```bash
make theory
```

It ends with its scorecard:

```text
=============================================
 theory scorecard: 339 / 339 checks passed
=============================================
```

### The chapter programs

Each chapter of this book has its own program, `book/examples/chNN.py`,
which computes every worked example of the chapter and checks every number
the chapter states, including the numerical answers to its exercises. The
programs start the same way:

```python
import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm
```

Each worked example begins with a call such as `example("4.3", "…")`,
which prints the `--- Example 4.3: …` header line, then prints the numbers
the example quotes and asserts each one. `CHECK(condition, message)`
asserts a fact, such as the number of bound states. `CHECK_CLOSE(got,
want, tol, message)` compares two numbers, with an absolute tolerance when
the expected value is at most one and a relative tolerance above. A failure is reported on
standard error, so it never disturbs the quoted output, and it makes the
program exit with a nonzero status. The last line reports the count, in
the form `Chapter 4 examples: … checks passed, 0 failed`.

The value a program checks against is always **independent** of the
computation: a closed form derived in the text, a second method, a
constant from CODATA, or a literature value. A function is never checked
against itself. To run the programs and check the book:

```bash
make book-check          # every chapter
make book-check CH=4     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure. A
chapter passes only with zero failed checks.

**The principle.** *Every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date.

The numbers were produced on x86-64 Linux with Python 3.11, NumPy 2.4 and
SciPy 1.17. They are printed to the precision their checks support, so
that they do not depend on the linear-algebra library underneath.

## Why every number is checked

In a laboratory, a wrong setup usually announces itself. In a calculation
it does not: a sign error, a missing factor or a too-coarse grid still
prints plausible numbers, in the same format and with the same number of
digits as a right answer. Quantum mechanics adds a second hazard. Its
results are often surprising, so a surprising wrong answer can pass for a
surprising right one. The book practises three habits against both.

**Check against something independent.** Every computed result is
compared with a quantity the computation did not use. The transfer-matrix
method of [Chapter 6](06-tunneling.md) is compared with the closed-form barrier
transmission; but in a stack of eleven random layers there is no closed
form, and the check becomes `R + T = 1`, which nothing in the algorithm
enforces and only the physics guarantees. The CHSH maximum of [Chapter 12](12-entanglement-and-bell.md) is
checked against Tsirelson's bound.

**Check the scaling, not only the value.** One number can agree by luck; a
convergence order cannot. When the grid spacing halves and the error falls
by 4.00, the method is second order, as the theory says; when it falls by
only 2, something in the problem is not smooth. That test is how [Chapter 3](03-uncertainty.md)
finds the kinks of the box state in an FFT estimate of `Δp`, how [Chapter 4](04-square-wells.md)
finds the cost of sampling a step naively, and how [Chapter 10](10-hydrogen.md) separates
the second-order error of its solver from the constant shift of its inner
wall.

**Explain every discrepancy.** A tolerance is only as good as its reason,
so each gap between a computed and an exact value is traced to its cause.
Some of the book's most useful lessons come from that tracing.

- A wave packet on the finite-difference grid of [Chapter 2](02-schrodinger-equation.md) arrives at
  9.921 instead of 10. The cause is not an inaccurate time step, since the
  evolution is exact; it is the dispersion relation of the lattice, which
  predicts 9.921057 to every printed digit.
- The sixth level of the `z₀ = 8` well extrapolates to `−0.3394` instead of
  `−0.3405` ([Chapter 4](04-square-wells.md)). No refinement of the grid removes this: the
  state's tail, with decay length 1.2, still feels the walls of the box.
- At a step, the transmitted wave has `|t|² = 1.37` ([Chapter 6](06-tunneling.md)). That is
  not a probability above one; it is an amplitude, and the probability
  needs the ratio of velocities.
- On a uniform grid the 1s level of hydrogen comes out too *high*, though
  the same grid puts 2p slightly low ([Chapter 10](10-hydrogen.md)). The kink of the 1s
  wave function at the nucleus, Kato's cusp, makes the difference, and a
  short calculation predicts `+h²/8` and `−h²/384` for the two errors.
- Bohr's levels put Hα at 656.470 nm, the tables at 656.28 nm ([Chapter
  10](10-hydrogen.md)). The first is a vacuum wavelength. In standard air, where light is
  slower by a factor `1 + 2.76 × 10⁻⁴`, the same line is at 656.288 nm,
  and fine structure accounts for the last hundredths of a nanometre.

The checks make sure that each such explanation is tested by a number
rather than accepted because it sounds right.

## Notation and conventions

### Units

Quantum mechanics works at many scales, and the book uses the units that
suit each one, always saying which.

- **SI units** wherever physical constants appear: in [Chapter 1](01-planck-and-photons.md), in the
  device estimates of [Chapters 4](04-square-wells.md) and [6](06-tunneling.md), in the magnetic resonance of
  [Chapter 8](08-spin.md) and in the spectroscopy of [Chapter 10](10-hydrogen.md). The constants come from
  CODATA 2022 through `scipy.constants`; since 2019 `h`, `e` and `k_B`,
  like `c`, have exact values. Energies of photons and electrons are often given in
  electronvolts, and the useful combination `hc = 1239.842 eV nm` converts
  a photon energy to a wavelength.
- **Model units `ħ = m = 1`** in the grid calculations of [Chapters 2](02-schrodinger-equation.md)–[4](04-square-wells.md)
  and [6](06-tunneling.md), and `ħ = 1` in the two-level problems of [Chapter 7](07-two-level-systems.md). If lengths are measured in some unit `a`, energies are then in
  units of `ħ²/(ma²)` and times in units of `ma²/ħ`; a box level written
  `n²π²/2` means `n²π²ħ²/(2ma²)`. Nothing is lost: the units only choose
  the scales.
- **Oscillator units `ħ = m = ω = 1`** in [Chapter 5](05-harmonic-oscillator.md) and the oscillator
  problems of [Chapters 9](09-angular-momentum.md) and [11](11-approximation-methods.md). Lengths are then in
  `x₀ = √(ħ/(mω))`, energies in `ħω` and times in `1/ω`, and the
  Hamiltonian becomes `H = (p² + x²)/2`.
- **Atomic units** (`ħ = m_e = e = k_e = 1`, with `k_e = 1/(4πε₀)`) for
  hydrogen and helium. Lengths are in Bohr radii,
  `a₀ = 0.52917721 Å`, and energies in hartree,
  `E_h = 27.2114 eV`. The Rydberg energy is half a hartree, 13.605693 eV,
  so the hydrogen ground state is `−½` hartree.

Two conventions of spectroscopy need care. Wavelengths are vacuum
wavelengths unless the text says "in air", and the tables of the
literature give air wavelengths above 200 nm. Frequencies are written `ν`
(cycles per second) or `ω = 2πν` (radians per second), and `E = hν = ħω`;
a quoted Larmor frequency such as 42.57748 MHz/T is `γ/2π`, in cycles.

### Notation

The book writes mathematics as the course text does. Inline formulas sit
in the running text, as in `E_n = ħω(n + ½)`, and displayed equations
stand on their own, indented:

    iħ ∂ψ/∂t = −(ħ²/2m) ∂²ψ/∂x² + V(x)ψ ≡ Hψ.

- **Wave functions and states.** `ψ(x, t)` is a wave function and `ψ*` its
  complex conjugate. From [Chapter 7](07-two-level-systems.md) a state is also written as a ket
  `|ψ⟩`, its conjugate transpose as a bra `⟨ψ|`, and the components in a
  basis as `⟨n|ψ⟩`; the wave function itself is `ψ(x) = ⟨x|ψ⟩`.
- **Inner products** are linear in the second argument and conjugate
  linear in the first: `⟨f|g⟩ = ∫ f* g dx`, and `⟨f|g⟩ = ⟨g|f⟩*`. This is
  the physicists' convention; many mathematics texts use the other one.
- **Operators** are written as plain capital or lower-case letters:
  `H`, `x`, `p`, `a`, `L_z`, `σ_x`. Where the distinction matters, the
  text says whether a symbol is an operator or a number. A hat marks only a
  unit vector, such as `n̂`. `A†` is the adjoint (the conjugate transpose
  of a matrix), `[A, B] = AB − BA` the commutator, and `𝟙` (or `1`) the
  identity.
- **Averages and spreads.** `⟨A⟩ = ⟨ψ|A|ψ⟩` is the expectation value of
  `A`, the mean of many measurements on identically prepared systems, and
  `ΔA = √(⟨A²⟩ − ⟨A⟩²)` is the standard deviation of those measurements.
- **Wave numbers and momenta.** `k` is a wave number, with `p = ħk` and
  `λ = 2π/k`; `κ` is the decay constant of a wave that cannot propagate,
  as in `e^{−κx}`.
- **Spin and angular momentum.** `σ_x`, `σ_y`, `σ_z` are the Pauli
  matrices and `S = (ħ/2)σ` the spin. `J` is a general angular momentum,
  `L` the orbital one, with quantum numbers `j, m` and `l, m`; `Y_l^m` is
  a spherical harmonic.
- **Symbols.** `δ_ij` is the Kronecker delta, `ε_ijk` the totally
  antisymmetric symbol, `θ(x)` the unit step function, `⌈y⌉` the
  smallest integer not below `y`, and `ln` the natural logarithm. Entropy
  in [Chapter 12](12-entanglement-and-bell.md) is in bits, with `log₂`.

**Counting quantum numbers.** Different problems start counting at
different places, by long convention. Box states are `n = 1, 2, 3, …`, so
the ground state is `n = 1`. Oscillator states are `n = 0, 1, 2, …`, so
the ground state is `n = 0`. Hydrogen has `n = 1, 2, …` with
`l = 0 … n − 1`, and states are named 1s, 2s, 2p and so on, with
s, p, d, f for `l = 0, 1, 2, 3`. A program's output may number the
levels of a well from 0, as Python arrays do; the text says so where it
matters.

### Code conventions

The excerpts in the book are short, real extracts of `qm.py` or of a
chapter program, never pseudocode.

- **Arrays are NumPy arrays**, complex (`complex128`) for states and
  operators that need it. Python indices start at 0, while the
  mathematics often counts from 1.
- **Grids.** `grid(n, length)` returns `n` interior points with spacing
  `h = length/(n + 1)`, so that the walls, where `ψ = 0`, sit one step
  outside the grid. A wave function on a grid is normalized so that
  `Σ|ψ_j|² h = 1`, the grid version of `∫|ψ|² dx = 1`.
- **Eigenvectors are columns.** `eigenstates(H, k)` returns the lowest
  `k` eigenvalues in ascending order and the eigenvectors as the columns of
  a matrix, as `scipy.linalg.eigh` does. Their overall phase is whatever
  the solver chose ([Chapter 7](07-two-level-systems.md) explains why that matters).
- **Matrices in a basis.** The element `⟨m|A|n⟩` is `A[i, k]`, where `i`
  and `k` are the positions of `|m⟩` and `|n⟩` in the basis. In the
  truncated oscillator basis the state `|n⟩` sits at position `n`. For
  angular momentum the basis is ordered `m = j, j − 1, …, −j`, so position
  0 holds `m = j`.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain text, as
in Example 4.3 or Exercise 5.2. The literature is cited by author and year
and collected in the Bibliography. Two sister books in the same series are
cited in plain text: the computational-physics book, whose Chapters 11 and
12 solve the stationary and time-dependent Schrödinger equation in C, and
the C book. The topics this book leaves for later (density operators beyond the
spin and reduced density matrices of [Chapters 8](08-spin.md) and [12](12-entanglement-and-bell.md), the general
addition of angular momenta, time-dependent perturbation theory, the WKB
method in full, the derivation of fine structure, relativistic equations) are said to
belong to "a second course".

The book starts where the subject started: with an oven that classical
physics said should glow with infinite energy, and with the number Planck
needed to stop it.

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum
  Mechanics*, 3rd ed., Cambridge University Press, 2018.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed.,
  Cambridge University Press, 2020.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley,
  1977.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic
  Theory*, 3rd ed., Pergamon Press, 1977.
- R. P. Feynman, R. B. Leighton and M. Sands, *The Feynman Lectures on
  Physics, Vol. III: Quantum Mechanics*, Addison-Wesley, 1965.
- J. S. Bell, *Speakable and Unspeakable in Quantum Mechanics*, Cambridge
  University Press, 1987.
