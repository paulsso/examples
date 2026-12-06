# Introduction

A first course in quantum mechanics ends with a working toolkit: the
Schrödinger equation, Dirac notation, spin, angular momentum, the hydrogen
atom and stationary perturbation theory. The toolkit is silent on many of
the questions working physicists ask every day. What is the state of one
electron of an entangled pair? Why is every level of an ion with an odd
number of electrons at least doubly degenerate, whatever its crystal field?
Why does an excited atom decay exponentially, and how fast? Why does a
slowly rotated spin come back with a phase that remembers the shape of its
path? Why do the half-lives of alpha emitters span twenty orders of
magnitude when their decay energies differ by less than a factor of two?
Why is a cat never seen both alive and dead, and what does the electron's
magnetic moment have to do with relativity? This book answers these
questions in twelve chapters, with every number checked by a program.

The book is a second course, for a third-year undergraduate or first-year
graduate student who has finished a first course, as in this series'
quantum mechanics book, and is at ease with linear algebra and complex
analysis. By the end you will be able to describe any state by its density
operator and any measurement by a POVM; to use symmetry, including the
antiunitary time reversal, to predict degeneracies and selection rules; to
couple angular momenta and use the Wigner–Eckart theorem; to compute
transition rates, geometric phases, cross sections, tunneling rates and
propagators; to build the fine, Zeeman and hyperfine structure of hydrogen;
to write the master equation of an open system; to run the standard
quantum algorithms on a simulated register; and to see where the Dirac
equation succeeds and where it forces the step to field theory. You will
also be able to turn each calculation into a few lines of NumPy and say how
far to trust what comes out.

This Introduction says what the subject is and why it matters, how the
book is built and in what orders it can be read, what it assumes, how its
code is used, and the conventions it follows.

## What this book is about

A second course does not bring a new theory. The rules are those of the
first course: states are vectors in a complex Hilbert space, observables
are Hermitian operators, probabilities are squared amplitudes, and
isolated systems evolve unitarily. What changes is the reach of the rules.
Three extensions run through the book.

**The rules are made complete.** A first course describes a system
prepared in a definite state and measured by a projective measurement.
Most real systems are neither. An atom in a gas, a spin in a warm crystal,
one half of an entangled pair: each is described by a *density operator*
`ρ`, a positive matrix of unit trace, of which the state vector is the
special case `ρ = |ψ⟩⟨ψ|`. Measurements generalize too, to
positive-operator-valued measures. And the rule `⟨A⟩ = Tr(ρA)` turns out
to be forced: Gleason's theorem shows that, in dimension three or more,
every assignment of probabilities to projectors that adds up over
orthogonal decompositions has the form `Tr(ρP)`.

**Symmetry and dynamics are taken seriously.** A symmetry is a unitary or
an *antiunitary* operator, and time reversal is antiunitary. Rotations
lead to the addition of angular momenta and to the Wigner–Eckart theorem,
which separates the geometry of every matrix element from its physics.
Time-dependent perturbation theory gives transition rates and lifetimes.
Adiabatic evolution gives the Berry phase, a phase of purely geometric
origin.

**Approximations that see what perturbation theory cannot.** Several of
the most important results are *non-perturbative*: they vanish faster
than any power of a small parameter, so no finite order of perturbation
theory captures them. The probability of jumping an avoided crossing,
`exp(−2πV²/(ħ|α|))`; the tunneling factor `e^{−2G}` of alpha decay; the
splitting of a symmetric double well, proportional to `e^{−S₀/ħ}`. The
book develops the methods that do capture them: exact solutions of model
problems, the WKB approximation and the path integral.

Around these extensions sit the applications a working physicist uses:
scattering in three dimensions, the structure of atoms, open systems and
decoherence, quantum information and the relativistic wave equations. A
comparison shows how far the second course moves beyond the first. Each
row is derived in the chapter named.

| Question | First course | This book | Chapter |
|---|---|---|---|
| What is a state? | a vector, up to a phase | a density operator `ρ`; vectors are the pure states | 1 |
| What is a measurement? | a projector for each eigenvalue | a POVM, a projective measurement on a larger space | 1 |
| What is a symmetry? | a unitary commuting with `H` | unitary or antiunitary; time reversal is antiunitary | 2 |
| Two angular momenta | two spins ½: singlet and triplet | any `j₁ ⊗ j₂`; Clebsch–Gordan and Wigner–Eckart | 3 |
| A driven transition | Rabi oscillation of two levels | a constant rate into a continuum: the golden rule | 4 |
| A slow loop of parameters | back, up to a dynamical phase | plus a geometric phase, `−Ω/2` for spin ½ | 5 |
| Scattering | `R + T = 1` on a line | a differential cross section and the optical theorem | 6 |
| Tunneling | `e^{−2κa}` through a barrier | a Gamow factor spanning 21 decades of half-life | 7 |
| Propagation | `e^{−iHt/ħ}` acting on a state | a sum over all paths, weighted by `e^{iS/ħ}` | 8 |
| Hydrogen | `−13.6 eV/n²`, degenerate in `l` | fine, Zeeman, Stark and hyperfine structure | 9 |
| Time evolution | always unitary | for an open system, a completely positive map | 10 |
| The two-level system | spin ½ in a field | a qubit, with gates and algorithms | 11 |
| The electron's `g` | taken as `g_s ≈ 2` | derived, `g = 2`, from the Dirac equation | 12 |

## Why it matters

Each chapter underlies a field of current physics or technology.

**Quantum technology.** Every qubit, whether superconducting, trapped-ion,
photonic or spin, is an open two-level system, whose quality is quoted as
two times: `T₁` for energy relaxation and `T₂` for the loss of phase
coherence. [Chapter 10](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit) derives why `T₂ ≤ 2T₁` for a qubit relaxing through decay,
excitation and dephasing (a phase-covariant Lindblad equation). Teleportation, the no-cloning theorem and Grover's
search are the vocabulary of quantum computing, and [Chapter 11](11-quantum-information.md) simulates
each exactly.

**Precision measurement.** Atomic clocks run on hyperfine transitions,
radio astronomers map the Galaxy's hydrogen by its 21 cm line, and the
magnetic moment of the electron is the most precisely tested prediction
in physics. [Chapter 9](09-atomic-structure.md) computes the 21 cm frequency from `α` and the
proton's `g`-factor to 56 parts per million, and [Chapter 12](12-dirac.md) derives the
electron's `g = 2` and adds Schwinger's correction.

**Atoms and materials.** Spin–orbit coupling and Kramers degeneracy
([Chapter 2](02-time-reversal.md)) govern the magnetism of ions in crystals. Parity and the
Wigner–Eckart theorem (Chapters [2](02-time-reversal.md) and [3](03-clebsch-gordan.md)) decide which spectral lines
exist. Berry phases and Chern numbers ([Chapter 5](05-geometric-phases.md)) are the theory of the
quantum Hall effect and of topological insulators, where an integer
computed from a band structure decides whether a material conducts along
its edge.

**Nuclear and particle physics.** Gamow's tunneling theory of alpha decay
([Chapter 7](07-wkb.md)) was an early triumph of quantum mechanics in the nucleus. The
scattering lengths of [Chapter 6](06-scattering.md) summarize low-energy nuclear forces, and
cross sections are what every collider measures. The Euclidean path
integral of [Chapter 8](08-path-integrals.md) is the starting point of lattice field theory, and
the Dirac equation of [Chapter 12](12-dirac.md) is the doorway to quantum field theory.

**Understanding.** Why are macroscopic superpositions never seen,
though the Schrödinger equation does not forbid them? Why must time
reversal be antiunitary? Why can a one-particle wave equation not be the
whole story? Chapters [2](02-time-reversal.md), [10](10-open-systems.md) and [12](12-dirac.md) settle each with a calculation.

## How this book teaches

The book grows out of a course, *Advanced Quantum Mechanics: Concepts and
Exercises*, built around one Python module, `aqm.py`, and twelve
notebooks. Its theory companion states each chapter's results tersely,
for an expert, and works seven or eight exercises per chapter in full.
This book keeps every result, derivation, number and exercise of that
companion and teaches them at the pace of a student meeting them for the
first time.

Three choices shape it.

**Concepts first, then exercises worked in full.** Each chapter develops a
concept, then tests it on problems a student could meet in an examination
or in research: the Schmidt decomposition of a three-term state, a spin-1
ion in a rhombic crystal field, the chance that tritium decay leaves the
helium ion in its ground state, the Chern number of a lattice model, the
cross section of neutrons on protons. All 88 of the companion's exercises
appear, as worked examples or as exercises with complete worked answers,
and every numerical answer is checked by a program.

**Every numerical answer is checked against an independent one.** An
integrated Landau–Zener sweep is compared with Zener's exact formula, a
Clebsch–Gordan table built by diagonalization with Racah's closed-form
sum, a time-sliced path integral with Mehler's kernel, a Lindblad steady
state with the optical Bloch formula.

**Every chapter has a place where intuition fails.** A second course
corrects habits formed in the first, and each chapter names one: that a
mixture is a superposition with unknown phases ([Chapter 1](01-density-operators.md)); that the
matrix of an antiunitary operator has meaningful eigenvalues (2); that
coefficient tables and reduced matrix elements from different books can
be combined (3); that first-order perturbation theory works while `P` is
small (4); that the phase of a numerical eigenvector carries information
(5); that the Born approximation fails gracefully (6); that the textbook
WKB splitting becomes exact for deep barriers (7); that `Dx` is a measure
(8); that Dirac's fine structure is the whole story of hydrogen's `n = 2`
(9); that any trace-preserving Hermitian generator is a valid master
equation (10); that searching longer makes success likelier (11); and that
a relativistic wave function is always the amplitude of one particle (12).

### Analogies, comparisons and callbacks

The theory is abstract, so the book explains each idea more than one way.
It draws on analogies such as these:

- a density matrix as a weighted deck of cards against a single card: two
  decks stacked differently can deal exactly the same odds, which is why
  `ρ` forgets its ensemble;
- time reversal as playing a film backwards, and the fact that a spin-½
  film must be rewound twice before every frame is restored: `Θ² = −1`;
- Clebsch–Gordan coefficients as the rotation between two sets of
  coordinate axes in the same room, uncoupled `|m₁ m₂⟩` and coupled `|J M⟩`;
- the golden rule as a leaky bucket, which empties at a steady rate once
  the first splash is over;
- the Berry phase as the turning of a Foucault pendulum, which returns
  each day rotated by an angle set by the enclosed solid angle, not by the
  speed of the trip;
- partial waves as the concentric rings of a target, one ring per range of
  impact parameter `b = l/k`;
- WKB as a slowly tapering waveguide, which passes a wave without
  reflection while its width changes little over a wavelength;
- the path integral as all the routes a navigation system considers before
  it shows you one;
- decoherence as a whisper lost in a crowd: the information is not
  destroyed but spread too thin to recover;
- Grover's diffusion step as inversion about the mean in a vote, which
  lets the one flipped tally grow at the expense of all the others;
- the Dirac sea, a filled ocean of negative-energy states whose holes are
  antiparticles, and why a one-particle theory cannot keep it.

It also compares, as in first order against Rabi's formula, Born against
exact phase shifts or Klein–Gordon against Dirac, and it calls back. The
Rabi formula of the first course is the exact answer against which [Chapter 4](04-golden-rule.md)
measures first-order theory. The partial trace of [Chapter 1](01-density-operators.md) defines the
open systems of [Chapter 10](10-open-systems.md). The Maslov phase of a turning point in [Chapter 7](07-wkb.md)
returns at the caustics of a propagator in [Chapter 8](08-path-integrals.md). The coupled basis
of [Chapter 3](03-clebsch-gordan.md) is the zeroth-order basis of the fine structure in [Chapter 9](09-atomic-structure.md),
which [Chapter 12](12-dirac.md) derives again from one equation.

## The thread through the twelve chapters

Read in order, the chapters tell one story in four parts.

**Part I, the structure of the theory** (Chapters [1](01-density-operators.md)–[3](03-clebsch-gordan.md)), completes the
rules of the first course: density operators for every preparation and
every subsystem, POVMs for every measurement, unitary and antiunitary
symmetries with their conserved generators and Kramers pairs, and the
addition of angular momenta with the Wigner–Eckart theorem.

**Part II, dynamics** (Chapters [4](04-golden-rule.md)–[5](05-geometric-phases.md)), moves from stationary states to
evolution: transition probabilities, the golden rule, the sudden limit and
radiative lifetimes, then the opposite limit of slow change, with the
adiabatic theorem, the Landau–Zener formula and the geometric phases of
Berry and of Aharonov and Bohm.

**Part III, scattering and semiclassics** (Chapters [6](06-scattering.md)–[8](08-path-integrals.md)), turns to unbound
states and the classical limit. Phase shifts summarize everything a
potential does to a beam. WKB connects quantum mechanics to classical
orbits and explains tunneling and alpha decay. The path integral recasts
the theory as a sum over histories and, in imaginary time, connects it to
statistical mechanics.

**Part IV, applications** (Chapters [9](09-atomic-structure.md)–[12](12-dirac.md)), uses everything at once: the
structure of hydrogen, open systems and decoherence, quantum information,
and the Dirac equation, which derives the fine structure and `g = 2` and
shows where a one-particle theory must give way to a field.

Four ideas run under all four parts.

- **Symmetry decides before dynamics does.** Parity forbids dipole
  transitions between states of equal parity ([Chapter 2](02-time-reversal.md)) and the linear
  Stark shift of a nondegenerate level (9). Time reversal forces Kramers
  pairs (2). Wigner–Eckart reduces dozens of matrix elements to one (3)
  and gives the Landé factor (3, 9).
- **Phases are physics.** A global phase is unobservable, but relative
  and closed-loop phases are not: the spinor sign under a `2π` rotation
  ([Chapter 2](02-time-reversal.md)), the Berry and Aharonov–Bohm phases (5), scattering phase
  shifts (6), Maslov phases at turning points and caustics (7, 8), and
  the phases that teleportation and the quantum Fourier transform
  manipulate (11).
- **Non-perturbative effects.** The Landau–Zener jump ([Chapter 5](05-geometric-phases.md)), the
  tunneling factor and the double-well splitting (7) are exponentially
  small, and each is checked against a direct numerical solution.
- **Positivity.** `ρ ≥ 0` defines the set of states ([Chapter 1](01-density-operators.md)); complete
  positivity defines the allowed evolutions and forces the Lindblad form
  (10); and a Klein–Gordon density that is not positive led Dirac to his
  equation (12).

## A roadmap

One paragraph per chapter follows, with the result each builds to. The
numbers are printed and checked by the course's programs, and the chapter
named derives each one.

**[Chapter 1](01-density-operators.md), Density Operators and the Structure of Quantum Theory.** A
preparation that yields `|ψ_k⟩` with probability `p_k` is described by
`ρ = Σ_k p_k|ψ_k⟩⟨ψ_k|`, and every prediction is `Tr(ρA)`. Qubit states
fill the Bloch ball, with the pure states on its surface. A mixture is not
a superposition: the equal mixture of `|0⟩` and `|1⟩` has `⟨σ_x⟩ = 0`,
the superposition `|+⟩` has 1. And `ρ` forgets its ensemble: `|0⟩, |1⟩`
with weights `3/4, 1/4` and `(√3|0⟩ ± |1⟩)/2` with weights ½ give the same
`diag(3/4, 1/4)`. The partial trace gives the state of a subsystem: the
singlet is pure, each half is `I/2`, with entanglement entropy
`ln 2 = 0.693147` nats, one bit. Schmidt decomposition, purification and
Gleason's theorem follow. The trine POVM has three outcomes on a qubit,
probabilities `2/3, 1/6, 1/6` for `|0⟩`, and Naimark's theorem realizes
it as a projective measurement in `ℂ³`. On the trine states it extracts
`1/3` bit, below the Holevo bound of 1 bit.

**[Chapter 2](02-time-reversal.md), Symmetries, Conservation Laws and Time Reversal.** By
Wigner's theorem a symmetry is unitary or antiunitary, and only discrete
symmetries can be antiunitary. Continuous ones have Hermitian generators,
which are conserved when they commute with `H` and force degenerate
multiplets when the group is non-abelian. Parity gives Laporte's rule.
Time reversal must flip `p` and keep `x`, and with `[x, p] = iħ` that makes
it antiunitary: `Θ = exp(−iπJ_y/ħ)K`, with `Θ² = (−1)^{2j}`. When
`Θ² = −1` every state is orthogonal to its time reverse, and every level of
a time-reversal-invariant system with an odd number of electrons is at
least doubly degenerate (Kramers 1930). In 200 random invariant
Hamiltonians for each of six systems, every half-integer level is paired
to `10⁻¹²`, while in 600 integer-spin samples no two levels come closer
than 0.045. The trap: the matrix `−iσ_y` has eigenvalues `±i`, yet `Θ`
has no eigenvectors at all.

**[Chapter 3](03-clebsch-gordan.md), Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart.**
Two angular momenta combine into `J = |j₁ − j₂|, …, j₁ + j₂`, and the
Clebsch–Gordan coefficients form the orthogonal matrix between uncoupled
and coupled bases. `coupled_basis` builds them by diagonalization and
lowering; all 2916 coefficients with `j₁, j₂ ∈ {½, 1, 3/2, 2}` agree with
Racah's closed form to `10⁻¹³`. The Wigner–Eckart theorem makes every
matrix element of a tensor operator between two multiplets one reduced
element times a coefficient. The projection
theorem gives the Landé factors `4/3` for `²P₃/₂` and `2/3` for `²P₁/₂`,
and a Zeeman shift of 27.9925 GHz for `m_J = 3/2` in 1 T. The warning is
about conventions: `⟨1 1; ½ −½|½ ½⟩ = +0.816497`, but with the coupling
order swapped `⟨½ −½; 1 1|½ ½⟩ = −0.816497`.

**[Chapter 4](04-golden-rule.md), Time-Dependent Perturbation Theory and Fermi's Golden Rule.**
The Dyson series gives transition amplitudes order by order. A harmonic
perturbation makes a `sinc²` line whose height grows as `t²` and width
shrinks as `1/t`, so its area grows linearly: decay into a continuum runs
at the constant rate `Γ = (2π/ħ)|V_fi|²ρ(E_f)`. First order is a small-`P`
expansion; at a resonant π-pulse it predicts `π²/4 = 2.47` for a
probability. A level coupled to 801 equally spaced levels decays at a
fitted rate 0.73% above the golden rule, a gap the missing levels beyond
the band edges explain to `1.2 × 10⁻⁵`. The sudden limit gives
`(16√2/27)² = 0.7023` for tritium decay to leave ³He⁺ in its ground
state. The golden rule with photon modes gives the 2p
lifetime of hydrogen: `A = (2/3)⁸α⁵m_ec²/ħ = 6.27 × 10⁸ s⁻¹`, 1.60 ns.

**[Chapter 5](05-geometric-phases.md), Adiabatic Evolution and Geometric Phases.** A slowly changed
system stays in its instantaneous eigenstate, where "slowly" is measured
against the square of the gap. At an avoided crossing the probability of
jumping is the Landau–Zener `exp(−2πV²/(ħ|α|))`, which an integration of
the Schrödinger equation reproduces, 0.20787805 against 0.20787958. Around
a closed loop the state also acquires Berry's geometric phase, `−Ω/2` for
spin ½. The gauge-invariant Bargmann product computes it with an error
falling as `1/N²` (ratio 4.002). With a field rotating at `ω = 0.01` the
dynamical phase is −314 rad and the geometric one −1.59 rad, and the
Aharonov–Anandan construction extracts the latter to `3 × 10⁻⁶`. The
Aharonov–Bohm phase for 1 mT through 1 µm² is 1.5193 rad, and plaquette
products over a Brillouin zone give the Chern numbers `+1, −1, 0` of a
lattice model, which change only where the gap closes.

**[Chapter 6](06-scattering.md), Scattering Theory in Three Dimensions.** A scattering state
is a plane wave plus an outgoing spherical wave of amplitude `f(θ)`, and
`dσ/dΩ = |f|²`. The Lippmann–Schwinger equation gives `f` exactly; its
first iterate, the Born approximation, is a Fourier transform of the
potential and reproduces Rutherford's formula. Partial waves reduce a
central potential to phase shifts `δ_l`, and the optical theorem ties the
total cross section to the forward amplitude. For a weak Yukawa potential
Born is good to 15%; at ten times the strength it misses the backward
cross section by more than a factor of 2. At low energy the scattering
length takes over: a square well near binding (`K₀R = 1.5`) has `−8.40R`,
where Born gives `−0.75R`. The hard sphere goes from `4πa²` at long
wavelength to `2πa²` at short, twice the classical value, because a shadow
needs a diffraction peak. The exercises include 5 MeV alphas on gold,
5.176 b/sr at 90°.

**[Chapter 7](07-wkb.md), The WKB Approximation and Semiclassical Physics.** Writing
`ψ = e^{iS/ħ}` and expanding in `ħ` gives the WKB wave function, valid
where the wavelength changes slowly. The Airy region at a turning point
supplies the Maslov phase `π/4` and with it Bohr–Sommerfeld,
`∮p dx = 2πħ(n + ½)`, exact for the oscillator and, with Langer's
correction, for hydrogen. For the quartic well it is 18% low in the ground
state, with a relative error falling as `(n + ½)⁻²`. Under a barrier
`T ≈ e^{−2G}`, and Gamow's theory follows: one formula without fitted
parameters tracks six measured half-lives, from 164 µs to
`1.4 × 10¹⁰` years, 21.4 decades: five of them to within half a decade,
while Po-210, with its closed shell of 126 neutrons, lives 1.6 decades
longer than predicted. It also explains the Geiger–Nuttall law. The double-well splitting needs the instanton; the
textbook WKB formula stays off by `√(e/π) ≈ 0.93` however deep the
barrier.

**[Chapter 8](08-path-integrals.md), Path Integrals in Quantum Mechanics.** Slicing the evolution
and inserting position states turns the propagator into a sum over
polygonal paths weighted by `e^{iS/ħ}`. For the oscillator the module
evaluates the sliced integral in closed form,
shows that it is the Mehler kernel of a lattice oscillator, and finds its
error falling as `ε²` (ratio 4.000). Past `ωt = π` the kernel gains a
Maslov phase at each caustic. In imaginary time the weights are real and
positive, and a transfer matrix gives the ground-state energy,
`½ − Δτ²/48` at small `Δτ`, checked to ten digits against the lattice
oscillator. The warning: real-time `Dx` is not a measure, and the
discretization rule matters at `O(1)`; a prepoint vector potential
multiplies the kernel's modulus by `e^{1/2} = 1.64872`.

**[Chapter 9](09-atomic-structure.md), Atomic Structure: Fine Structure, Zeeman and Hyperfine
Effects.** At order `α²` the relativistic kinetic energy, spin–orbit coupling and the
Darwin term combine into a shift that depends on `n` and `j` only: `2s₁/₂`
and `2p₁/₂` reach the same `−56.6032 µeV` by different routes, and the 2p
splitting is `α⁴mc²/32 = 10.949 GHz`. A magnetic field takes the 2p levels
from slopes `g_J m_j` to the Paschen–Back slopes `m_l + 2m_s`, with a
crossover near 0.7823 T. The ground state has no linear Stark effect; its
polarizability is exactly `9/2 a₀³`, of which the bound `p` states supply
only 81.4%. The Fermi contact interaction gives the 21 cm line, 1420.485 MHz
with the reduced mass and the electron's anomalous moment, 56 ppm above the
measured 1420.406 MHz. Bethe's estimate of the Lamb shift, 1039.3 MHz
against 1057.8 MHz measured, leaves the chapter at the door of quantum
electrodynamics.

**[Chapter 10](10-open-systems.md), Open Quantum Systems and Decoherence.** After the partial
trace, a system coupled to an environment evolves by a Kraus map
`ρ → Σ_k K_kρK_k†`, completely positive and trace preserving; Choi's
theorem tests complete positivity, and the transpose fails it. A
Markovian environment gives the Lindblad equation, whose form is the only
one that stays completely positive for all times (Gorini, Kossakowski and
Sudarshan; Lindblad). Amplitude damping and dephasing give
`1/T₂ = 1/(2T₁) + γ_φ`, and the fit returns `T₂ = 1.25` for `T₁ = 1`,
`γ_φ = 0.3`. A resonantly driven atom with `Ω = Γ` is excited a third of
the time. A cat `|α⟩ + |−α⟩` in a leaky cavity loses its coherence at
`2|α|²γ`: doubling the separation quadruples the rate, and for `α = 2` the
coherence is down to `1/e` while seven eighths of the photons remain.
A negative rate drives `ρ` to an eigenvalue of `−0.110701`.

**[Chapter 11](11-quantum-information.md), Quantum Information: Qubits, Gates and Algorithms.** A
computation is a unitary circuit followed by a measurement. Single-qubit
gates with CNOT are exactly universal, `{H, T, CNOT}` approximately so,
and linearity forbids cloning. Teleportation moves an unknown qubit with
one entangled pair and two classical bits: 1000 random states reach
fidelity 1 in all 4000 branches, each with probability exactly ¼, so
nothing travels faster than the bits. Superdense coding reverses the
trade, and Deutsch–Jozsa needs one query where a deterministic classical
algorithm needs `2^{n−1} + 1` in the worst case. Grover's search finds one item among 1024
in 25 iterations with probability 0.999461, and the probability is
periodic: after 50 it is `2.3 × 10⁻⁴`. The quantum Fourier transform needs
`O(n²)` gates; the circuit equals the Fourier matrix to `10⁻¹²` for
`n = 1 … 6`, and its action on periodic states is the heart of Shor's
algorithm.

**[Chapter 12](12-dirac.md), Relativistic Quantum Mechanics: Klein–Gordon and Dirac.**
Quantizing `E² = p² + m²` gives the Klein–Gordon equation, whose density
is not positive and whose hydrogen fine structure is wrong for the
electron. Dirac's first-order equation needs four anticommuting matrices,
`{γ^μ, γ^ν} = 2g^{μν}`, and yields a positive density, spin, and `g = 2`
as a prediction: its Landau levels `√(m² + 2n|qB|)` pair spin-down in one
level with spin-up in the next. The exact Dirac–Coulomb levels contain all
of [Chapter 9](09-atomic-structure.md)'s fine structure, differ from it by nano-electronvolts in
hydrogen, and keep `2s₁/₂` and `2p₁/₂` degenerate, so the Lamb shift lies
outside the theory. For hydrogen-like uranium the 1s binding is
115.159 keV (Bohr), 128.135 keV (order `α⁴`) and 132.280 keV (Dirac). The
Klein paradox, Zitterbewegung at `2mc²/ħ` and the loss of the
point-nucleus 1s level beyond `Z = 137` mark the limits of a one-particle
reading; the way forward is a field, the subject of a course in quantum
field theory.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses from earlier
chapters; parentheses mark a light dependence, one section or one
comparison. Every chapter also uses the first course.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Density operators | (none) | 10, 11, (2), (6) |
| 2 Symmetries, time reversal | (1) | 3, (5), (6), (8), (9), (12) |
| 3 Clebsch–Gordan, Wigner–Eckart | 2 | 9, (4), (6), (12) |
| 4 Golden rule | (3) | 5, 10, (6), (9) |
| 5 Geometric phases | 4, (2) | (7), (9) |
| 6 Scattering | (1), (2), (3), (4) | (none) |
| 7 WKB | (5) | 8 |
| 8 Path integrals | 7, (2) | (none) |
| 9 Atomic structure | 3, (2), (4), (5) | 12 |
| 10 Open systems | 1, 4 | (11) |
| 11 Quantum information | 1, (10) | (12) |
| 12 Dirac | 9, (2), (3), (11) | (none) |

Chapters [1](01-density-operators.md)–[3](03-clebsch-gordan.md) are a foundation, but only [Chapter 1](01-density-operators.md) is needed for the
open-systems and information chapters, and only Chapters [2](02-time-reversal.md) and [3](03-clebsch-gordan.md) for the
atomic ones. Chapters [6](06-scattering.md)–[8](08-path-integrals.md) form a branch that needs almost nothing from
Parts I and II: [Chapter 7](07-wkb.md) starts from the WKB estimate of the first
course, and [Chapter 8](08-path-integrals.md) builds on [Chapter 7](07-wkb.md). [Chapter 5](05-geometric-phases.md) is nearly a leaf: only
Chapters [7](07-wkb.md) and [9](09-atomic-structure.md) use it, lightly, and its phases have relatives in the
Maslov phases of Chapters [7](07-wkb.md) and [8](08-path-integrals.md). The
heaviest chapter in prerequisites is [Chapter 12](12-dirac.md), which draws on [Chapter 9](09-atomic-structure.md)
and through it on [Chapter 3](03-clebsch-gordan.md). [Chapter 9](09-atomic-structure.md) quotes two results from [Chapter 12](12-dirac.md),
`g_s = 2` and the exact Dirac–Coulomb levels, and can be read first with
both taken on trust.

Some reading paths follow.

- **The core**: Chapters [1](01-density-operators.md)–[5](05-geometric-phases.md), which complete the rules and develop the
  dynamics that every later chapter draws on.
- **Atomic physics and spectroscopy**: 2, 3, 4, 9, 12, from the Bohr
  levels to the Dirac equation, with lifetimes from [Chapter 4](04-golden-rule.md).
- **Quantum information and technology**: 1, 4, 5, 10, 11, the theory of a
  qubit from its definition to its use.
- **Semiclassics**: 4, 6, 7, 8, through scattering, tunneling, instantons
  and the path integral in real and imaginary time.
- **Toward quantum field theory**: 2, 3, 7, 8, 9, 12, with symmetry, the
  Euclidean path integral and the relativistic equations.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project. A shorter course can take Chapters [1](01-density-operators.md)–[5](05-geometric-phases.md) with [9](09-atomic-structure.md) or [10](10-open-systems.md), and a
course with an information emphasis can read [Chapter 11](11-quantum-information.md) right after
[Chapter 1](01-density-operators.md).

## What you need to know beforehand

The book assumes a first course in quantum mechanics, such as this
series' quantum mechanics book, and the mathematics that goes with it.

- **Quantum mechanics**: Dirac notation, Hermitian operators and the
  spectral theorem (the quantum mechanics book, §7.1–7.3); the driven
  two-level system and Rabi's formula (§7.4); spin ½ and the Bloch sphere
  (§8.1–8.3); the angular-momentum algebra (§9.1); hydrogen (§10.1–10.2);
  non-degenerate and degenerate perturbation theory (§11.1 and §11.3); and
  tensor products, the Schmidt decomposition and Bell's theorem
  (§12.3–12.4). The book recalls each where it is used.
- **Linear algebra** beyond the basics: Hermitian, unitary and positive
  semidefinite matrices, the singular-value decomposition, the Kronecker
  product, the cyclic property of the trace, and matrix functions such as
  `e^{A}` defined through the eigendecomposition.
- **Complex analysis**: contour integrals and residues, for the Green's
  function of scattering and the decay of a level into a continuum; and
  Gaussian and Fresnel integrals, of which the path integral is made.
- **Classical mechanics**: the Lagrangian, the action and Hamilton's
  principle, used in Chapters [7](07-wkb.md) and [8](08-path-integrals.md).
- **Electromagnetism and relativity**: the vector potential and gauge
  transformations, dipole radiation, and, for [Chapter 12](12-dirac.md), four-vectors and
  `E² = p²c² + m²c⁴`.
- **Python**: functions, loops, and enough NumPy to build arrays and
  multiply matrices with `@`.

The special functions (Legendre, spherical Bessel, Airy, Laguerre) are
defined where they are used and taken from SciPy, with a check that they
are what the text says. The numerical methods, Gauss–Legendre quadrature,
Numerov's method, root bracketing, adaptive ODE integration and
Richardson extrapolation, are introduced where needed. For more depth,
the computational-physics book treats the integrators (Chapter 3), the
Shannon entropy (Chapter 9) and Numerov's method (§11.3).

## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each covering one
  major idea, such as the partial trace or the optical theorem.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, and
  each section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. An
example works a concrete question and shows the output of the chapter's
program in a shaded block that starts with a header line such as
`--- Example 5.3: title`, a verbatim copy of what the program prints,
checked whenever the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations (show that
`Θ² = (−1)^{2j}`), computations with the module (find the Chern number of
a lattice model for four values of its mass parameter), estimates in
physical units (how far does the `2p₃/₂, m_j = 3/2` level of hydrogen move
in 0.1 T?) and conceptual questions (why does the Born amplitude of a real
potential violate the optical theorem?). In this concepts-and-exercises
course the answers are not hints: every exercise has a complete worked
answer, collapsible on the web and printed in full in the PDF, and its
numbers are checked by the chapter's program.

Each chapter ends with **Further reading**: textbooks and original papers.
Works are cited in the text by author and year, such as Berry (1984) or
Lindblad (1976), and the reading lists are merged into one numbered
**Bibliography** at the end of the book. Two appendices precede it:
**Appendix A, Running the course**, on installing and running the
notebooks and checks, and **Appendix B, Code reference**, with every
function of `aqm.py`, its arguments, its units and the numbers to expect.

## How to use the code

The book teaches through the course's own code. Three kinds of program
accompany it, all in Python with NumPy and SciPy, and all deterministic:
random numbers come from seeded generators, so every run reproduces the
same digits.

### The module `aqm.py`

All of the course's code is one module, `aqm.py`. Its first block is a
**shared core**: physical constants (CODATA 2022, through
`scipy.constants`), grids, the finite-difference Hamiltonian, time
evolution by eigendecomposition, the Pauli matrices, and helpers such as
`dagger`, `commutator`, `kron`, `expectation` and `partial_trace`. One
block per chapter follows, from `pure_density_matrix` in [Chapter 1](01-density-operators.md) to
`zitterbewegung_velocity` in [Chapter 12](12-dirac.md).

One helper of the core shows the style, and it is used from the first
chapter on. It takes the state of a composite system and returns the
state of the subsystems one keeps:

```python
def partial_trace(rho, dims, keep):
    """Reduced density matrix of the subsystems listed in `keep`."""
    dims = list(dims)
    n = len(dims)
    rho = np.asarray(rho).reshape(dims + dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    for count, i in enumerate(sorted(trace_out, reverse=True)):
        m = n - count  # current number of subsystems
        rho = np.trace(rho, axis1=i, axis2=i + m)
    d = int(np.prod([dims[i] for i in keep]))
    return rho.reshape(d, d)
```

The reshape turns the `D × D` matrix into a tensor with one row index and
one column index per subsystem, and each `np.trace` sums a row index
against its partner column index: the definition
`(ρ_A)_ij = Σ_k ρ_(ik),(jk)` for any number of factors. [Chapter 1](01-density-operators.md) uses it
to find that half of a singlet is `I/2`. The same operation defines the
state of an open system in [Chapter 10](10-open-systems.md), and in [Chapter 11](11-quantum-information.md) it shows why
Bob's half of an entangled pair carries no message until Alice's bits
arrive. Each function's docstring states its units.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-density-operators.ipynb` to `ch12-dirac.ipynb`. The notebooks draw
the figures this book can only describe in words: the Bloch ball,
level-spacing histograms with and without Kramers pairs, the 2p levels
from Zeeman to Paschen–Back, a decohering cat, Grover's success
probability rising and falling. Where it fits, a notebook works through
one of the chapter's exercises numerically. The book points to the
notebook wherever a plot would help. From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all twelve notebooks into out/
```

or `jupyter lab notebooks/` to work interactively. The notebooks are kept
without outputs; `make run` writes executed copies to `out/`.

### The theory checks

The theory companion quotes several hundred numbers, including the answer
to each of its exercises, and one program, `theory_examples.py`, computes
and checks all of them through `aqm.py`, with NumPy and SciPy only:

```bash
make theory
```

It ends with its scorecard:

```text
=============================================
 theory scorecard: 386 / 386 checks passed
=============================================
```

### The chapter programs

Each chapter has its own program, `book/examples/chNN.py`, which computes
every worked example and checks every number the chapter states,
including the numerical answers to its exercises. The programs start the
same way:

```python
import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm
```

Each worked example begins with a call such as `example("5.3", "…")`,
which prints the `--- Example 5.3: …` header, then prints the numbers the
example quotes and asserts each one. `CHECK(condition, message)` asserts a
fact, such as the number of bound states of a Morse potential.
`CHECK_CLOSE(got, want, tol, message)` compares two numbers, with an
absolute tolerance when the expected value is at most one in size and a
relative one above. A failure is reported on standard error, so it never
disturbs the quoted output, and makes the program exit with a nonzero
status.

The value a program checks against is always **independent** of the
computation: a closed form derived in the text, a second method, a CODATA
constant or a measured value. A function is never checked against itself.
From the course directory:

```bash
make book-check          # every chapter
make book-check CH=5     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure. A
chapter passes only with zero failed checks.

**The principle.** *Every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date. The numbers were produced on x86-64
Linux with Python 3.11, NumPy 2.4 and SciPy 1.17, and are printed to at
most about eight significant digits, so that they do not depend on the
linear-algebra library underneath.

## Why every number is checked

A wrong calculation rarely announces itself. A sign error in a
Clebsch–Gordan coefficient or a missing factor of 2 in a rate still prints
plausible numbers, and since the results of a second course are often
surprising, a surprising wrong answer can pass for a surprising right one.
The book practises three habits against this.

**Check against something independent.** Clebsch–Gordan tables built by
diagonalization are compared with Racah's sum, a Lindblad steady state
found as a null vector with the optical Bloch formula. Where no closed
form exists, the check is a law the algorithm does not enforce and only
the physics guarantees: the optical theorem for a strong Yukawa
potential, where integrating `|f|²` over angles and reading `Im f(0)` are
different computations that agree to round-off; or the positivity of `ρ`
along 200 steps of a random four-level Lindblad evolution.

**Check the scaling, not only the value.** One number can agree by luck; a
convergence order cannot. When the number of states around a loop doubles
and the error of the discrete Berry phase falls by 4.002, the polygon
approximation is second order, as the geometry says. When the time slices
of a path integral double and the error falls by 4.000, the sliced
integral converges as `ε²`, as the lattice-oscillator analysis predicts.

**Explain every discrepancy.** A tolerance is only as good as its reason,
so each gap between a computed and an exact value is traced to its cause.

- A level decaying into 801 discrete levels decays 0.73% faster than the
  golden rule predicts ([Chapter 4](04-golden-rule.md)). The levels missing beyond the band
  edges shift the self-energy, and the correction `1/(1 − 4V²/(δB))`, with
  `B = Nδ` the band width, brings the prediction within `1.2 × 10⁻⁵` of the fit.
- Lyman-α computed with an infinitely heavy proton lies at 121.50 nm
  ([Chapter 4](04-golden-rule.md)). With the reduced mass the energies scale as `μ`, and the
  wavelength becomes 121.57 nm, the observed value to the digits shown.
- The 21 cm frequency from `α` and the proton's `g`-factor is 56 ppm above
  the measured value even after the reduced mass and the electron's
  anomalous moment ([Chapter 9](09-atomic-structure.md)). The remainder is a sum of partly
  cancelling pieces: the relativistic (Breit) correction, +79.9 ppm,
  higher-order QED, recoil, and the proton's finite size and structure.
- The textbook WKB double-well splitting tends to `√(e/π) = 0.930` of the
  instanton result for deep barriers ([Chapter 7](07-wkb.md)), because it treats the
  harmonic bottom of each well semiclassically, where it is not.

The checks make sure that each such explanation is tested by a number
rather than accepted because it sounds right.

## Notation and conventions

### Units

The book ranges from qubits to nuclei and uses the units that suit each
problem, always saying which.

- **Model units `ħ = 1` or `ħ = m = 1`** in the model calculations of
  Chapters [2](02-time-reversal.md)–[7](07-wkb.md) and [10](10-open-systems.md) (in [Chapter 6](06-scattering.md), lengths are in units of the range of
  the potential). With lengths in a unit `a`, energies are in `ħ²/(ma²)`
  and times in `ma²/ħ`.
- **Oscillator units `ħ = m = ω = 1`** for the path integrals of
  [Chapter 8](08-path-integrals.md): lengths in `√(ħ/(mω))`, energies in `ħω`, times in `1/ω`.
- **Atomic units** (`ħ = m_e = e = 4πε₀ = 1`) for the sudden limit of
  [Chapter 4](04-golden-rule.md), the radial WKB problem of [Chapter 7](07-wkb.md) and the Stark effect of
  [Chapter 9](09-atomic-structure.md): lengths in Bohr radii `a₀`, energies in hartree,
  `E_h = 27.211 eV`, twice the Rydberg energy `Ry = α²mc²/2 = 13.606 eV`.
- **SI units** wherever physical constants appear: the radiative lifetime
  of [Chapter 4](04-golden-rule.md), the Aharonov–Bohm phase of [Chapter 5](05-geometric-phases.md), and the fine and
  hyperfine structure of [Chapter 9](09-atomic-structure.md), with energies in eV and fields in
  tesla. The constants are CODATA 2022; since 2019 `h`, `e` and `k_B`,
  like `c`, have exact values, so the flux quantum
  `h/e = 4.135667696 × 10⁻¹⁵ Wb` is exact too.
- **Nuclear units**, MeV and fm, in Chapters [6](06-scattering.md) and [7](07-wkb.md), with
  `ħc = 197.33 MeV fm` and the Coulomb shorthand
  `e² = αħc = 1.439965 MeV fm`, which stands for `e²/(4πε₀)`.
- **Natural units `ħ = c = 1`** in [Chapter 12](12-dirac.md); results for real atoms are
  converted back to eV or given as fractions of `mc²`.

Frequencies are `ν` (cycles per second) or `ω = 2πν`, with `E = hν = ħω`;
a spectroscopic frequency such as 10.949 GHz or 1420.406 MHz is an energy
divided by `h`. Rates are in s⁻¹. Entropies are in nats unless the text
says bits, as it does for the mutual information of [Chapter 1](01-density-operators.md).

### Notation

Inline formulas sit in the running text, as in `Γ = (2π/ħ)|V_fi|²ρ(E_f)`,
and displayed equations stand on their own, indented:

    dρ/dt = −i[H, ρ] + Σ_k γ_k (L_k ρ L_k† − ½{L_k†L_k, ρ}).

- **States.** `|ψ⟩` is a state vector and `ρ` a density operator. `Tr` is
  the trace, `Tr_B` the partial trace over subsystem `B`, `I` the identity
  and `I/d` the maximally mixed state. `|01⟩` abbreviates `|0⟩ ⊗ |1⟩`.
- **Inner products** are linear in the second argument and conjugate
  linear in the first, `⟨φ|ψ⟩ = ⟨ψ|φ⟩*`. This matters for antiunitary
  operators, which satisfy `⟨Aφ|Aψ⟩ = ⟨φ|ψ⟩*`.
- **Operators** are plain letters, `H`, `x`, `p`, `J_z`, `σ_x`; a hat marks
  only a unit vector, such as `n̂`. `A†` is the adjoint, `A*` the complex
  conjugate of a matrix in a stated basis, `K` complex conjugation as an
  operation, `[A, B]` the commutator and `{A, B}` the anticommutator. `Θ`
  is time reversal and `Π` parity.
- **Angular momentum.** `J`, `L`, `S` are total, orbital and spin angular
  momenta. `⟨j₁ m₁; j₂ m₂|J M⟩` is a Clebsch–Gordan coefficient,
  `T_q` a component of a spherical tensor and `⟨α′J′‖T‖αJ⟩` a reduced
  matrix element. Levels are written `2p₃/₂` or as terms `²P₃/₂`.
- **Pauli and Dirac matrices.** `σ_x, σ_y, σ_z` (also `X, Y, Z` in
  [Chapter 11](11-quantum-information.md)), Dirac's `α_i` and `β`, `γ⁰ = β`, `γ^i = βα_i`, and `γ⁵`.
- **Overloaded letters.** `γ` is a Berry phase ([Chapter 5](05-geometric-phases.md)) or a rate
  ([Chapter 10](10-open-systems.md)), `Ω` a solid angle or a Rabi frequency, and `μ` a reduced
  mass, a Yukawa inverse range ([Chapter 6](06-scattering.md)) or a Maslov index ([Chapter 7](07-wkb.md)).

### Phase and sign conventions

A second course is full of conventions that change signs, and the book
states each one where it enters.

- **Clebsch–Gordan coefficients** follow Condon and Shortley: real, with
  `⟨j₁ j₁; j₂ J−j₁|J J⟩ > 0`. Swapping the order of coupling multiplies
  them by `(−1)^{j₁+j₂−J}`.
- **The Wigner–Eckart theorem** divides by `√(2J′ + 1)` of the bra, so
  `⟨J‖J‖J⟩ = √(J(J+1)(2J+1))`. Sakurai and Napolitano divide by
  `√(2J + 1)` of the ket; Edmonds writes a phase and a 3j symbol, which
  defines the same reduced element as this book
  ([§3.4.2](03-clebsch-gordan.md#342-reduced-matrix-elements-and-their-normalizations)).
  Mixing conventions is safe only for quantities such as `|⟨…⟩|²` summed
  into line strengths, and energies.
- **Spherical components** of a vector operator are
  `V_{±1} = ∓(V_x ± iV_y)/√2` and `V₀ = V_z`.
- **Qubits.** The computational basis has `σ_z|0⟩ = |0⟩`, so `|0⟩` is the
  north pole of the Bloch ball. In [Chapter 10](10-open-systems.md) `|0⟩` is the ground state,
  and the jump operator `σ₋ = |0⟩⟨1|` takes `|1⟩` to `|0⟩`; it raises the
  eigenvalue of `σ_z`, so it is not the spin-lowering `S₋`. In a register,
  qubit 0 is the leftmost tensor factor, the most significant bit.
- **The quantum Fourier transform** is `F_jk = e^{+2πijk/N}/√N`, the sign
  of NumPy's inverse FFT, so the checks compare it with `√N · ifft`.
- **Relativity.** [Chapter 12](12-dirac.md) follows Bjorken and Drell (1964): metric
  `diag(1, −1, −1, −1)` and the Dirac representation unless the Weyl
  representation is named.

### Code conventions

The excerpts in the book are short, real extracts of `aqm.py` or of a
chapter program, never pseudocode. Arrays are indexed from 0, while the
mathematics often counts from 1. A state vector is a one-dimensional
array and a density matrix a square one; `expectation` accepts either.
Eigenvectors are columns, with eigenvalues ascending and
arbitrary phases, which is why [Chapter 5](05-geometric-phases.md) never sums phase differences of
eigenvectors. Angular-momentum bases are ordered `m = j, j − 1, …, −j`, as
in the quantum mechanics book. Superoperators act on density matrices
flattened row by row, `ρ.reshape(-1)`, so that
`vec(AρB) = (A ⊗ Bᵀ) vec(ρ)`, and a Lindblad generator on `d` levels is a
`d² × d²` matrix whose exponential evolves every initial state at once.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 5.3 or Exercise 9.4. The literature is cited by author
and year and collected in the Bibliography. Two sister books in the same
series are cited in plain text: the quantum mechanics book, as in "the
quantum mechanics book, §7.4", and the computational-physics book. The
topics this book leaves for later, the quantized radiation field,
antiparticles, radiative corrections and path integrals for fields, belong
to a course in quantum field theory.

The quantum mechanics book, in its account of the Bloch sphere (§8.3),
left density matrices to "a second course". This book begins there, with
the question every later chapter depends on: what, exactly, is a quantum
state?

## Further reading

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed.,
  Cambridge University Press, 2020.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley,
  1977.
- L. E. Ballentine, *Quantum Mechanics: A Modern Development*, World
  Scientific, 1998.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic
  Theory*, 3rd ed., Pergamon Press, 1977.
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum
  Information*, Cambridge University Press, 2000.
- H.-P. Breuer and F. Petruccione, *The Theory of Open Quantum Systems*,
  Oxford University Press, 2002.
- R. P. Feynman and A. R. Hibbs, *Quantum Mechanics and Path Integrals*,
  McGraw-Hill, 1965.
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and
  Two-Electron Atoms*, Springer, 1957.
- J. D. Bjorken and S. D. Drell, *Relativistic Quantum Mechanics*,
  McGraw-Hill, 1964.
