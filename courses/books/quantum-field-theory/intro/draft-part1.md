# Introduction

Quantum mechanics, as a first and a second course teach it, is a theory of
a fixed number of particles moving in given potentials. It answers a great
deal, from the hydrogen spectrum to tunneling and the golden rule, and it
is silent on questions that sound just as simple. Where does the photon an
excited atom emits come from, when the atom contained no photon before?
Why is every electron in the universe exactly like every other one? Why do
particles of half-integer spin obey the exclusion principle, and particles
of integer spin crowd into the same state? Why does every charged particle
have an antiparticle of the same mass? Why do two uncharged metal plates
in a vacuum attract each other? Why is the electron's magnetic moment not
exactly the two magnetons the Dirac equation gives, and how can a theory
predict the difference to parts per billion? Why are the W and Z bosons
heavy while the photon has no mass at all? Quantum field theory answers
each of these, and this book teaches it in twelve chapters, with every
number checked by a program.

The book is a first course in quantum field theory, for a first-year
graduate student or a strong final-year undergraduate. It assumes quantum
mechanics at the level of this series' advanced quantum mechanics book,
including the Dirac equation and scattering theory, special relativity
with four-vectors, and classical mechanics in Lagrangian form. By the end
you will be able to say why relativity and quantum mechanics together
force the step from particles to fields; to derive field equations and
their conservation laws from a Lagrangian density; to quantize the scalar,
Dirac and electromagnetic fields and build their Fock spaces; to compute
propagators and explain how the iε prescription encodes causality; to
turn a correlation function into Feynman diagrams with the right symmetry
factors; to compute decay rates and cross sections and quote them in
nanobarns; to evaluate the tree-level processes of quantum electrodynamics
with spinors and traces; to follow the logic of regularization and of the
running coupling; and to count the Goldstone bosons of a broken symmetry
and the masses of the gauge bosons that eat them. You will also be able to
check each of these calculations with a few lines of NumPy, and to say how
far to trust what comes out.

This Introduction says what the subject is and why it matters, how the
book is built and in what orders it can be read, what it assumes, how its
code is used, and the conventions it follows, which in this subject decide
the sign of half the formulas.

## What quantum field theory is

The shortest true description of a quantum field is this: *a field is a
set of infinitely many harmonic oscillators, one for each mode, and
particles are the quanta of those oscillators.* The whole book unfolds
that sentence.

Picture a mattress made of a square grid of masses joined by springs.
Press one mass down and the disturbance spreads as waves. Each wave of
definite wavelength, a *normal mode*, swings at its own frequency
independently of all the others, so the mattress is a set of independent
oscillators in disguise. Now quantize. Each oscillator has the ladder of
levels `(n + ½)ω` of the first course, and putting one quantum into the
mode of wavevector `k` is what an experimenter calls *one particle of
momentum `k`*. Two quanta in the same mode are two particles in the same
state, and they are identical because a quantum of a mode has no other
property than its mode. Emission and absorption are no longer mysterious:
they are an oscillator going one step up or down its ladder. The mattress
of springs becomes, in the limit of a very fine grid, a continuous field
`φ(x)` with an operator at every point of space.

Why does physics need this? A second course already met relativistic wave
equations, and it ended at their limits. Three facts push from particles
to fields.

**Relativity and quantum mechanics together create particles.** To
confine a particle of mass `m` within its reduced Compton wavelength
`ƛ = 1/m` takes a momentum spread `Δp ≳ m`, and with it an energy
uncertainty large enough to make a particle–antiparticle pair. An electron
squeezed into 1 fm has a momentum spread of about 99 MeV, some 193 times
its mass. A state localized that well is not a one-particle state, so a
theory of relativistic quanta must let particles appear and disappear.

**A one-particle relativistic theory is not causal.** Keep only the
positive-energy square root `H = √(p² + m²)` to avoid the negative
energies of the Klein–Gordon equation, and the amplitude for a particle
released at the origin to be found a distance `r` away after a time
`t < r` is small, of order `e^{−m√(r² − t²)}`, but it is not zero. The
particle leaks outside its own light cone. In a field theory the same
function reappears, but observables at spacelike separation commute, and
the leak cancels against the propagation of the antiparticle. Causality
becomes a statement about commutators, not about amplitudes.

**Locality wants operators at points.** Interactions in nature are local:
an electron interacts with the electromagnetic field where the electron
is. A theory built from operators `φ(x)` attached to spacetime points, with
interactions that multiply fields at the same point, makes locality and
Lorentz invariance easy to impose and easy to check.

Around these three facts sits the machinery a working physicist uses:
propagators, Wick's theorem and Feynman diagrams to organize perturbation
theory; the S-matrix and cross sections to compare with experiment; the
Dirac and Maxwell fields and their coupling, quantum electrodynamics
(QED); loops, regularization and the running of the coupling; and the
spontaneous breaking of symmetries. A comparison with the relativistic
quantum mechanics that ended the advanced quantum mechanics book shows
how far the step goes. Each row is derived in the chapter named.

| Question | One-particle relativistic QM | Quantum field theory | Chapter |
|---|---|---|---|
| What is a particle? | a wave function obeying a wave equation | a quantum of a field mode, created by `a_p†` | 3 |
| How many particles? | fixed | any number, in Fock space | 3 |
| Negative energies | solutions with `E < 0`, or a filled Dirac sea | antiparticles of positive energy | 4, 7 |
| Causality | the amplitude leaks outside the light cone | observables commute at spacelike separation | 1, 4 |
| Identical particles | symmetrize by hand | built into commutators or anticommutators | 3, 7 |
| The vacuum | empty | zero-point energy of every mode; Casimir forces | 3, 8 |
| Interactions | a potential `V(x)` | a local term in `ℒ`; Feynman diagrams | 5 |
| Scattering | `f(θ)` and the Born series | the invariant amplitude `M`, LSZ, cross sections in nb | 6 |
| Light | a classical external field | photons with two polarizations | 8 |
| The electron's `g` | exactly 2 | `2(1 + α/2π + …)`, to parts per billion | 11 |
| Mass of a vector boson | a parameter | from a vacuum that breaks a gauge symmetry | 12 |

## Why it matters

Quantum field theory is the working language of three large parts of
physics, and the chapters of this book are the first steps into each.

**Particle physics.** Every number a collider reports is a cross section
or a decay rate, computed with the formula of Chapter 6 from amplitudes
built with the rules of Chapters 5 and 9. The ratio of hadron to muon pair
production in electron–positron collisions, the R-ratio of Chapter 9,
comes out three times too small unless quarks carry colour; it was among
the first quantitative evidence for the hidden charge of the strong
interaction. Small-angle Bhabha scattering, Chapter 10, is so large and so
well calculable that colliders count it to measure their own luminosity.
The W mass, Chapter 12, follows at tree level from three measured
inputs, `α(M_Z)`, `G_F` and `M_Z`, and lands within a percent of
experiment.

**Precision physics.** The electron's anomalous magnetic moment is the
most precisely tested prediction in physics. Chapter 11 computes
Schwinger's one-loop term `α/2π`, adds the known coefficients through four
loops, and finds theory and measurement within 1.8 parts per billion of
each other, the size of the terms the chapter does not compute. The same
chapter explains why the fine-structure constant is not a constant: `1/α`
falls from 137.036 at low energy to about 128.9 at the Z mass, because
virtual pairs screen every charge.

**Condensed matter and materials.** The masses and springs of Chapter 2
are a crystal lattice, and their quanta are phonons. The Casimir force of
Chapter 8 is 1.30 mPa between ideal plates a micrometre apart and grows as
the inverse fourth power of the gap, which makes it a real force in
micromachined devices. Goldstone bosons, Chapter 12, are the spin waves
of magnets and the sound modes of superfluids, and the Higgs mechanism of
the same chapter is, in mathematics, the Meissner effect that expels
magnetic fields from a superconductor.

**Understanding.** Why does the exclusion principle hold? Why is the
vacuum not empty, and which of its infinities are physical? Why can a
quantum correlation span a spacelike distance while no signal can?
Chapters 3, 4 and 7 answer each with a calculation, and the answers are
among the deepest things physics knows.

## How this book teaches

The book grows out of a course, *An Introduction to Quantum Field Theory*,
built around one Python module, `qft.py`, and twelve notebooks. Its theory
companion states each chapter's results tersely, for an expert, with a
worked example and four or five exercises per chapter, 52 in all. This book keeps
every result, derivation, number and exercise of that companion and
teaches them at the pace of a student meeting them for the first time:
the steps the companion skips are derived, and each idea is said more than
one way.

Three choices shape it.

**Start from systems a computer can solve exactly.** Quantum field theory
has a reputation for formal manipulations that no one can check. Most of
them can be checked on a finite model. Three coupled oscillators, written
in a basis of 1728 Fock states, are diagonalized and shown to be three
independent oscillators (Chapter 3). A six-mode Dirac field in one space
dimension is quantized in its 64-dimensional Fock space, and its ground
state is seen to be the filled Dirac sea (Chapter 7). Spacetime shrunk to
a single point turns φ⁴ theory into an ordinary integral whose Feynman
diagrams are counted by brute force, symmetry factors and all
(Chapter 5). Each of these models is small enough to compute without
approximations and rich enough to show the infinite-dimensional statement
at work.

**Every numerical answer is checked against an independent one.** A
cross section from sixteen explicit spinor amplitudes is compared with the
same quantity from trace theorems and from a closed formula; a two-body
phase space from a Monte Carlo integration with the Källén-function
result; a commutator from momentum integration with Bessel functions; a
Casimir energy from two unrelated regulators with `−π/(24L)`.

**Every chapter has a place where intuition fails.** A first course in
field theory breaks habits formed in quantum mechanics, and each chapter
names one: that a particle can be localized as tightly as we like
(Chapter 1); that Noether's recipe gives the physical energy–momentum
tensor (2); that the vacuum has zero energy (3); that the amplitude to
propagate outside the light cone vanishes (4); that more orders of
perturbation theory always help (5); that the total cross section is the
integral of the differential one, even for identical particles (6); that
fermions can be quantized with commutators (7); that all four components
of the photon field can be quantized alike (8); that quarks can be counted
without colour (9); that Thomson's classical cross section holds at all
energies (10); that loops of leptons alone run `α` to its measured value
at the Z (11); and that a broken gauge symmetry leaves massless Goldstone
bosons (12).

### Analogies, comparisons and callbacks

The theory is abstract, so the book explains each idea more than one way.
It draws on analogies such as these:

- a field as a mattress of masses and springs, whose normal modes are
  oscillators and whose quanta are particles;
- normal ordering as setting the zero of a kitchen scale with the bowl
  already on it: only changes in the reading matter, and the Casimir
  effect is such a change;
- the Casimir effect as missing modes: the plates forbid the wavelengths
  that do not fit between them, and the outside pushes harder than the
  inside;
- the Feynman `iε` as a small friction that picks the causal direction,
  damping whatever would run the wrong way in time;
- Feynman diagrams as bookkeeping for Wick contractions, each line a
  pairing of two fields and each symmetry factor a count of relabellings
  that change nothing;
- an asymptotic series as a road that approaches the town and then turns
  away: walk until it starts to turn, and stop;
- a cross section as the target area a dart sees, measured in barns;
- the exclusion principle as a cinema with one seat per ticket, which the
  anticommutator enforces with `(b†)² = 0`;
- gauge invariance as the freedom to choose a reference phase at each
  point, as each town may set its own clocks if the timetables say how to
  convert;
- vacuum polarization as dielectric screening: virtual pairs cluster
  around a charge as the molecules of water do around an ion, and a probe
  that gets inside the cloud sees more charge;
- Goldstone bosons as a ball rolling around the brim of a Mexican hat,
  where no slope opposes the motion;
- the Higgs mechanism as a crowd slowing a celebrity, with its limits
  stated: the picture gives inertia but not the counting of polarizations,
  which is the real content.

It also compares, as in canonical against Belinfante tensors, commutators
against anticommutators, Coulomb against covariant gauge, a hard cutoff
against dimensional regularization, or leading logarithms against the full
one-loop result, and it calls back. The lattice of masses and springs of
Chapter 2 is quantized in Chapter 3, and its zero-point energy is the
first Casimir energy. The amplitude that leaks out of the light cone in
Chapter 1 is the correlator of Chapter 4, where the antiparticle cancels
its leak from the commutator. The Noether charge of a complex scalar in
Chapter 2 is the conserved current that makes the Ward identity of
Chapter 8 hold, and the Ward identity keeps the photon massless through
the loops of Chapter 11, until the Higgs vacuum of Chapter 12 gives the W
and Z their masses.

## The thread through the twelve chapters

Read in order, the chapters tell one story in four parts.

**Part I, free fields** (Chapters 1–4), builds the free scalar field from
the ground up. It sets natural units and the Lorentz group, shows why a
one-particle theory fails, derives the classical field from masses and
springs with Noether's theorem for its conservation laws, quantizes the
field as a set of oscillators, and studies its correlations, its
commutator and its propagators.

**Part II, interactions and scattering** (Chapters 5–6), switches on a
coupling. The interaction picture and Wick's theorem turn every
correlation function into a sum of Feynman diagrams, and the LSZ formula
turns diagrams into the S-matrix, decay rates and cross sections.

**Part III, spin and light** (Chapters 7–10), adds the fields of nature.
The Dirac field needs anticommutators, the photon field needs a way to
remove two of its four components, and their minimal coupling is quantum
electrodynamics, whose tree-level processes, from muon-pair production to
Compton, Mott and Bhabha scattering, are computed in full.

**Part IV, beyond tree level** (Chapters 11–12), meets loops and vacua. The
loop integrals of QED diverge, regularization tames them, and what
survives is the running of `α` and the anomalous magnetic moment. A
vacuum that breaks a symmetry gives Goldstone bosons, or, in a gauge
theory, massive vector bosons.

Four ideas run under all four parts.

- **Oscillators everywhere.** The chain of Chapter 2, the Fock space of
  Chapter 3, the single mode whose propagator is `e^{−iω|t|}/(2ω)` in
  Chapter 4, the fermionic oscillators and the Dirac sea of Chapter 7 and
  the photon modes between Casimir plates in Chapter 8 are one structure
  seen from different sides.
- **Causality and the `iε`.** The regulated amplitude of Chapter 1, the
  commutator and the pole prescriptions of Chapter 4, the projection onto
  the interacting vacuum in Chapter 5 and the Wick rotation of the loop
  integrals in Chapter 11 are the same small imaginary part, put where
  causality wants it.
- **Symmetry.** Noether's theorem turns symmetries into conserved currents
  (Chapter 2); the conserved current of QED gives the Ward identity, which
  removes unphysical photons (8, 10) and keeps the photon massless at one
  loop (11); and a symmetry the vacuum does not share gives Goldstone
  bosons or massive gauge bosons (12).
- **Infinities and finite parts.** The zero-point energy of the vacuum is
  infinite, yet its change with the boundary is finite and measurable
  (Chapters 3 and 8). Two regulators that disagree about every divergent
  term agree about the finite one; at one loop they agree about the
  coefficient of the logarithm that makes couplings run (11). And the
  perturbation series itself diverges, which sets the limits of what any
  finite order can say (5).
