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
you will be able to say why relativity and quantum mechanics force the
step from particles to fields; to quantize the scalar, Dirac and
electromagnetic fields; to explain how the `iε` of a propagator encodes
causality; to turn correlation functions into Feynman diagrams and
diagrams into cross sections in nanobarns; to evaluate the tree-level
processes of quantum electrodynamics with spinors and traces; to follow
regularization and the running of a coupling; and to count the Goldstone
bosons of a broken symmetry and the gauge-boson masses they become. You
will also be able to check each calculation with a few lines of NumPy,
and to say how far to trust what comes out.

This Introduction says what the subject is and why it matters, how the
book is built and in what orders it can be read, what it assumes, how its
code is used, and the conventions it follows, which in this subject decide
the sign of half the formulas.

## What quantum field theory is

The shortest true description of a quantum field is this: *a field is a
set of infinitely many harmonic oscillators, one for each mode, and
particles are the quanta of those oscillators.* The whole book unfolds
that sentence.

Picture a mattress made of a grid of masses joined by springs. Press one
mass down and the disturbance spreads as waves. Each wave of definite
wavelength, a *normal mode*, swings at its own frequency independently of
the others, so the mattress is a set of independent oscillators in
disguise. Now quantize. Each oscillator has the ladder of
levels `(n + ½)ω` of the first course, and putting one quantum into the
mode of wavevector `k` is what an experimenter calls *one particle of
momentum `k`*. Two quanta in the same mode are two particles in the same
state, and they are identical because a quantum of a mode has no other
property than its mode. Emission and absorption are no longer mysterious:
they are an oscillator going one step up or down its ladder. The mattress
of springs becomes, in the limit of a very fine grid, a continuous field
`φ(x)` with an operator at every point of space.

Why does physics need this? Three facts push from particles to fields.

**Relativity and quantum mechanics together create particles.** To
confine a particle of mass `m` within its reduced Compton wavelength
`ƛ = 1/m` takes a momentum spread `Δp ≳ m/2`, and with it an energy
uncertainty comparable with the rest energy; squeezing further makes room
for a particle–antiparticle pair. An electron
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

**Locality wants operators at points.** An electron interacts with the
electromagnetic field where the electron is. Operators `φ(x)` attached to
spacetime points, multiplied at the same point, make locality and Lorentz
invariance easy to impose and to check.

Around these facts sits the machinery a working physicist uses:
propagators and Feynman diagrams, the S-matrix and cross sections, the
Dirac and Maxwell fields and their coupling, quantum electrodynamics
(QED), loops and the running coupling, and spontaneous symmetry
breaking. A comparison with the relativistic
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
or a decay rate, computed with the formula of [Chapter 6](06-scattering.md) from amplitudes
built with the rules of [Chapters 5](05-feynman-diagrams.md) and [9](09-qed-tree-level.md). The ratio of hadron to muon pair
production in electron–positron collisions, the R-ratio of [Chapter 9](09-qed-tree-level.md),
comes out three times too small unless quarks carry colour; it was among
the first quantitative evidence for the hidden charge of the strong
interaction. Small-angle Bhabha scattering, [Chapter 10](10-compton-mott-bhabha.md), is so large and so
well calculable that colliders count it to measure their own luminosity.
The W mass, [Chapter 12](12-symmetry-breaking.md), follows at tree level from three measured
inputs, `α(M_Z)`, `G_F` and `M_Z`, and lands within a percent of
experiment.

**Precision physics.** The electron's anomalous magnetic moment is the
most precisely tested prediction in physics. [Chapter 11](11-running-alpha.md) computes
Schwinger's one-loop term `α/2π`, adds the known coefficients through four
loops, and finds theory and measurement within 1.8 parts per billion. The
same
chapter explains why the fine-structure constant is not a constant: `1/α`
falls from 137.036 at low energy to about 128.9 at the Z mass, because
virtual pairs screen every charge.

**Condensed matter and materials.** The masses and springs of [Chapter 2](02-classical-fields.md)
are a crystal lattice, and their quanta are phonons. The Casimir pressure of
[Chapter 8](08-photons.md) is 1.30 mPa between ideal plates a micrometre apart and grows as
the inverse fourth power of the gap, which makes it a real force in
micromachined devices. Goldstone bosons, [Chapter 12](12-symmetry-breaking.md), are the spin waves
of magnets and the sound modes of superfluids, and the Higgs mechanism of
the same chapter is, in mathematics, the Meissner effect that expels
magnetic fields from a superconductor.

**Understanding.** Why does the exclusion principle hold? Which of the
vacuum's infinities are physical? Why can a quantum correlation span a
spacelike distance while no signal can? [Chapters 3](03-canonical-quantization.md), [4](04-propagators.md) and [7](07-dirac-field.md) answer each
with a calculation.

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

**Start from systems a computer can solve exactly.** Most formal steps of
field theory can be checked on a finite model. Three coupled oscillators, written
in a basis of 1728 Fock states, are diagonalized and shown to be three
independent oscillators ([Chapter 3](03-canonical-quantization.md)). A six-mode Dirac field in one space
dimension is quantized in its 64-dimensional Fock space, and its ground
state is seen to be the filled Dirac sea ([Chapter 7](07-dirac-field.md)). Spacetime shrunk to
a single point turns φ⁴ theory into an ordinary integral whose Feynman
diagrams are counted by brute force, symmetry factors and all
([Chapter 5](05-feynman-diagrams.md)). Each model is small enough to solve exactly and rich enough
to show the general statement at work.

**Every numerical answer is checked against an independent one**, such
as a closed form, a second method or a measured value, as a later section
of this Introduction describes.

**Every chapter has a place where intuition fails.** A first course in
field theory breaks habits formed in quantum mechanics, and each chapter
names one: that a particle can be localized as tightly as we like
([Chapter 1](01-why-fields.md)); that Noether's recipe gives the physical energy–momentum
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
  stated: the picture gives inertia, but not the eaten Goldstone that
  becomes a third polarization, which is the real content.

It also compares, as in canonical against Belinfante tensors, commutators
against anticommutators, Coulomb against covariant gauge, a hard cutoff
against dimensional regularization, or leading logarithms against the full
one-loop result, and it calls back. The lattice of masses and springs of
[Chapter 2](02-classical-fields.md) is quantized in [Chapter 3](03-canonical-quantization.md), and its zero-point energy is the
first Casimir energy. The amplitude that leaks out of the light cone in
[Chapter 1](01-why-fields.md) is the correlator of [Chapter 4](04-propagators.md), where the antiparticle cancels
its leak from the commutator.

## The thread through the twelve chapters

Read in order, the chapters tell one story in four parts.

**Part I, free fields** ([Chapters 1](01-why-fields.md)–[4](04-propagators.md)), builds the free scalar field: why
a one-particle theory fails, the classical field from masses and springs
with Noether's conservation laws, its quantization as a set of
oscillators, and its correlations, commutator and propagators.

**Part II, interactions and scattering** ([Chapters 5](05-feynman-diagrams.md)–[6](06-scattering.md)), switches on a
coupling. The interaction picture and Wick's theorem turn every
correlation function into a sum of Feynman diagrams, and the LSZ formula
turns diagrams into the S-matrix, decay rates and cross sections.

**Part III, spin and light** ([Chapters 7](07-dirac-field.md)–[10](10-compton-mott-bhabha.md)), adds the fields of nature.
The Dirac field needs anticommutators, the photon field must shed two of
its four components, and their minimal coupling is quantum
electrodynamics, whose tree-level processes are computed in full.

**Part IV, beyond tree level** ([Chapters 11](11-running-alpha.md)–[12](12-symmetry-breaking.md)), meets loops and vacua. The
loop integrals of QED diverge, regularization tames them, and what
survives is the running of `α` and the anomalous magnetic moment. A
vacuum that breaks a symmetry gives Goldstone bosons, or, in a gauge
theory, massive vector bosons.

Four ideas run under all four parts.

- **Oscillators everywhere.** The chain of [Chapter 2](02-classical-fields.md), the Fock space of
  [Chapter 3](03-canonical-quantization.md), the single mode whose propagator is `e^{−iω|t|}/(2ω)` in
  [Chapter 4](04-propagators.md), the fermionic oscillators and the Dirac sea of [Chapter 7](07-dirac-field.md) and
  the photon modes between Casimir plates in [Chapter 8](08-photons.md) are one structure
  seen from different sides.
- **Causality and the `iε`.** The regulated amplitude of [Chapter 1](01-why-fields.md), the
  commutator and the pole prescriptions of [Chapter 4](04-propagators.md), the projection onto
  the interacting vacuum in [Chapter 5](05-feynman-diagrams.md) and the Wick rotation of the loop
  integrals in [Chapter 11](11-running-alpha.md) are the same small imaginary part, put where
  causality wants it.
- **Symmetry.** Noether's theorem turns symmetries into conserved currents
  ([Chapter 2](02-classical-fields.md)); the conserved current of QED gives the Ward identity, which
  removes unphysical photons (8, 10) and keeps the photon massless at one
  loop (11); and a symmetry the vacuum does not share gives Goldstone
  bosons or massive gauge bosons (12).
- **Infinities and finite parts.** The zero-point energy of the vacuum is
  infinite, yet its change with the boundary is finite and measurable
  ([Chapters 3](03-canonical-quantization.md) and [8](08-photons.md)). Two regulators that disagree about every divergent
  term agree about the finite one; at one loop they agree about the
  coefficient of the logarithm that makes couplings run (11). And the
  perturbation series itself diverges, which sets the limits of what any
  finite order can say (5).

## A roadmap

One paragraph per chapter follows, with the result each builds to. The
numbers are printed and checked by the course's programs, and the chapter
named derives each one.

**[Chapter 1](01-why-fields.md), Why Fields: Relativity, Causality and Natural Units.** Natural
units leave one unit, energy, and two constants, `ħc = 197.327 MeV fm` and
`1 GeV⁻² = 0.3894 mb`, carry every result back to the laboratory. A mass
is a length, `ƛ = 1/m`: 386.159 fm for the electron, 1.414 fm for the
charged pion. Lorentz transformations are the matrices with
`Λᵀ g Λ = g`; collinear rapidities add, so `v = 0.6` and `0.8` compose to
`tanh ln 6 = 35/37`, while boosts along different axes leave a
Thomas–Wigner rotation, 18.92° for the same two speeds. Then the failure:
a particle with `H = √(p² + m²)` has the amplitude
`i m² t K₂(ms)/(2π²s²)`, `s = √(r² − t²)`, outside its light cone, which a
regulated momentum integral confirms. Ten Compton wavelengths out it is
`1.2 × 10⁻⁸`: tiny, but on the wrong side of a boundary that should be
sharp.

**[Chapter 2](02-classical-fields.md), Classical Field Theory and Noether's Theorem.** The
Euler–Lagrange equation of `ℒ = ½∂_μφ∂^μφ − ½m²φ²` is the Klein–Gordon
equation, and a chain of masses and springs becomes this field as its
spacing `a` shrinks, with `ω² = m² + (2/a)² sin²(ka/2)`; the error of one
mode falls by 3.989 when `a` is halved, as `−k⁴a²/(24ω²)` predicts.
Noether's theorem turns symmetries into conserved currents. A complex φ⁴
field evolved by leapfrog keeps its U(1) charge, `Q = 2ω₀√π = 7.926655`,
to 13 digits, because the discrete map has the symmetry exactly, while
its energy wobbles by `1.5 × 10⁻⁴` without drifting. The warning: the
canonical energy–momentum tensor of the Maxwell field is not symmetric,
not gauge invariant, and puts zero energy density in a field whose energy
density is 1. Belinfante's improvement repairs all three.

**[Chapter 3](03-canonical-quantization.md), Canonical Quantization of the Free Scalar Field.** Each mode of
the free field is an oscillator of frequency `E_p = √(p² + m²)`, and
`[φ(x), π(y)] = iδ³(x − y)` is the same as `[a_p, a_q†] = (2π)³δ³(p − q)`.
The quanta are bosons in a Fock space of any number of particles, and
three coupled oscillators written in 1728 Fock states reproduce the
spectrum `E₀ + Σn_kω_k` to `1.3 × 10⁻⁷`. The vacuum energy, `½E_p` per mode, is infinite,
but its change with the boundary is not: a massless field between two
points a distance `L` apart has the Casimir energy `−π/(24L)`. A lattice
and an exponential cutoff disagree about every divergent term, yet their
finite parts converge to the same `−π/24`, as −0.1308999 and −0.1308996,
and zeta regularization gets it from `ζ(−1) = −1/12`. At 1 μm the energy
is −0.02583 eV, almost exactly `k_BT` at room temperature.

**[Chapter 4](04-propagators.md), Causality, Propagators and the Feynman iε.** The vacuum
correlator `D(x − y) = ⟨0|φ(x)φ(y)|0⟩` is `m K₁(mr)/(4π²r)` at equal
times. The commutator `D(x − y) − D(y − x)` vanishes at spacelike
separation, where a Lorentz transformation exchanges the two terms: at
`(t, r) = (1, 2)` the regulated commutator shrinks linearly with `ε` to
zero while `D` itself is `2.93 × 10⁻³`, and at the timelike point `(2, 1)`
it converges to `i J₁(√3)/(4π√3) = 0.02662 i`. The vacuum is correlated
across spacelike distances, but no signal can use the correlation. Each
rule for passing the poles at `p⁰ = ±E_p` is a boundary condition; the
Feynman `iε` sends positive frequencies forward in time and negative ones
backward, which Feynman read as antiparticles moving forward.

**[Chapter 5](05-feynman-diagrams.md), Interacting Fields, Wick's Theorem and Feynman Diagrams.** In
the interaction picture the fields are free and the interaction sits in a
time-ordered exponential. Wick's theorem reduces every term to products of
Feynman propagators, and each pattern of pairings is a diagram weighted by
`1/S`: 8 for the figure-eight bubble, 2 for the tadpole, 6 for the sunset.
The module sorts all 945 contractions of two external fields with two φ⁴
vertices into seven diagrams, confirming every hand-derived factor. In
zero dimensions the coefficients `1, −1/8, 35/384, −385/3072, …` of `Z(λ)`
count diagrams and grow factorially, so the series diverges for every
`λ`. At `λ = 0.1` its error falls for 15 orders to `2.18 × 10⁻⁸` and then
climbs; at `λ = 1` the best it can do is first order, 4.8% off.

**[Chapter 6](06-scattering.md), Scattering: The S-Matrix, LSZ and Cross Sections.** The LSZ
formula extracts the S-matrix from the poles of the correlation functions:
the invariant amplitude `M` is the sum of amputated, connected diagrams.
Rates follow from `|M|²` and Lorentz-invariant phase space; for two bodies
`∫dΠ₂ = |p*|/(4π√s)`, which a Monte Carlo integration over the full
six-dimensional phase space reproduces in two frames within its 0.4%
error. The Mandelstam variables obey `s + t + u = Σm_i²`. Tree-level φ⁴
scattering gives `σ = λ²/(32πs)`, 38.73 nb at `√s = 10 GeV` for `λ = 1`;
without the factor ½ for identical final particles it would be twice that.

**[Chapter 7](07-dirac-field.md), The Dirac Field.** The matrices `S^{μν} = (i/4)[γ^μ, γ^ν]`
represent the Lorentz group on spinors; a boost is not unitary, and a
rotation by `2π` gives `S = −1`. Spinors with `ūu = 2m` give the spin sums
`Σ uū = p̸ + m` and `Σ vv̄ = p̸ − m`, and the trace theorems, checked over
every index combination, turn every spin sum of QED into algebra. With
commutators the Hamiltonian contains `−E_p b†b` and has no lower bound;
with anticommutators it is positive, and the Pauli principle `(b†)² = 0`
comes for free. A six-mode Dirac field in one space dimension, quantized
as fermions in a 64-dimensional Fock space, has the filled Dirac sea as
its ground state, `E₀ = −2.1059691`, and costs `m` to excite, while bosons
in the same modes would sink without limit.

**[Chapter 8](08-photons.md), The Electromagnetic Field and Photons.** Of the four components
of `A_μ`, one has no conjugate momentum and one is pure gauge, leaving two
polarizations. Covariant quantization keeps all four and finds a state of
norm −1, which the Gupta–Bleuler condition excludes, leaving norms
`0, 1, 1`. The Ward identity `k_μM^μ = 0` justifies replacing the
polarization sum by `−g_{μν}`: for a conserved amplitude both sums give
10.191900, and for a violated one the replacement gives 12.087557. The
zero-point energy between conducting plates is `−π²/(720a³)` per area,
recovered from a regulated mode sum to `2 × 10⁻⁸`, and the pressure is
1.30 mPa at 1 μm and 13.0 Pa at 100 nm.

**[Chapter 9](09-qed-tree-level.md), Quantum Electrodynamics at Tree Level.** The Feynman rules of QED
follow from Wick's theorem. For `e⁺e⁻ → μ⁺μ⁻`, sixteen explicit spinor
amplitudes, numerical traces and the dot-product formula agree to 12
digits from threshold to 20 GeV. Neglecting masses,
`dσ/dΩ = α²(1 + cos²θ)/(4s)`, a shape set by helicity conservation, and
`σ = 4πα²/(3s) = 86.85 nb/s[GeV²]`, 0.2171 nb at `√s = 20 GeV`. With quarks
in place of the muon, `R = N_c Σ Q_q²` is 2 with u, d and s, 10/3 with c
and 11/3 with b; without colour it would be a factor 3 below the measured
plateaus.

**[Chapter 10](10-compton-mott-bhabha.md), More QED Processes: Compton, Mott and Bhabha.** A 662 keV photon
scattered through 90° leaves with 288.39 keV, a wavelength shift of
`h/(m_ec) = 2.426 pm`. The Klein–Nishina formula, checked against sixteen
amplitudes from explicit spinors and polarizations, reduces to Thomson's
`σ_T = 0.66525 b` at low energy, but at 1 MeV the cross section is only
0.317 `σ_T`, because the electron recoils. Mott scattering adds the
electron's spin to Rutherford's formula and kills backscattering as
`β → 1`. In Bhabha scattering Fermi statistics puts a minus sign between
two diagrams; at `√s = 10 GeV` and `cos θ = 0.5` the wrong sign would make
the cross section 43% too large. The t-channel term is the muon-pair
result with `s ↔ t`: crossing symmetry.

**[Chapter 11](11-running-alpha.md), Radiative Corrections: Loops, Regularization and Running α.**
Power counting leaves QED with three divergent functions that no symmetry
tames. A momentum cutoff and dimensional regularization give different
constants but the same coefficient of the logarithm, `1/16π²`, and only the
cutoff breaks gauge invariance. Vacuum polarization makes `α` run: the
three lepton loops take `1/α` from 137.036 to 132.730 at the Z mass. The
measured `1/α(M_Z) ≈ 128.9` needs a hadronic contribution of 0.028, which
no perturbative quark loop can supply, since its answer depends on quark
masses that confinement leaves undefined; it comes from measured cross
sections through a dispersion relation. The vertex correction gives
Schwinger's `a_e = α/2π = 0.0011614`, and the known terms through four
loops bring theory within 1.8 parts per billion of the measurement.

**[Chapter 12](12-symmetry-breaking.md), Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism.**
When the ground state is less symmetric than the Lagrangian, each broken
generator leaves a massless boson. The module minimizes an O(N) Mexican
hat from a random start and diagonalizes its numerical Hessian, knowing
nothing of the theorem, and finds `N − 1` zero modes and one of mass
squared `2μ²`. In a gauge theory the Goldstones are eaten: the Abelian
Higgs model gives the photon a mass `ev` and a third polarization. In the
electroweak theory `G_F` fixes `v = 246.22 GeV`, and with `α(M_Z)` and
`M_Z` as inputs the gauge-boson mass matrix has one massless state, the
photon, and gives `m_W = 79.96 GeV`, 0.52% below the measured 80.377 GeV.
With the low-energy `α` it would be 0.70% high, so the running of
[Chapter 11](11-running-alpha.md) is the largest single correction.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses from earlier
chapters; parentheses mark a light dependence, one section or one
comparison. Every chapter uses the natural units of [Chapter 1](01-why-fields.md).

| Chapter | Uses | Used by |
|---|---|---|
| 1 Why fields | (none) | 2, (3), 4 |
| 2 Classical fields, Noether | 1 | 3, 8, (7), (12) |
| 3 Canonical quantization | 2 | 4, 5, 7, 8, (11) |
| 4 Propagators and the `iε` | 3, (1) | 5, 7, 8, (11) |
| 5 Wick's theorem, diagrams | 4 | 6, 9, (11) |
| 6 Scattering | 5 | 9, 10 |
| 7 Dirac field | 3, 4, (2) | 9, 10, 11 |
| 8 Photons | 2, 3, (4), (7) | 9, 10, 11, (12) |
| 9 QED at tree level | 6, 7, 8 | 10, 11 |
| 10 Compton, Mott, Bhabha | 9 | (11) |
| 11 Loops and running `α` | 9, (3), (5), (8) | (12) |
| 12 Symmetry breaking | 2, 8, (11) | (none) |

[Chapters 1](01-why-fields.md)–[4](04-propagators.md) are a chain. From [Chapter 5](05-feynman-diagrams.md) two strands run side by side and
meet in [Chapter 9](09-qed-tree-level.md): the interacting scalar theory of [Chapters 5](05-feynman-diagrams.md) and [6](06-scattering.md), with
diagrams and cross sections, and the free Dirac and photon fields of
[Chapters 7](07-dirac-field.md) and [8](08-photons.md), with spinors, polarizations and the Ward identity.
[Chapter 12](12-symmetry-breaking.md) stands almost apart: it needs [Chapters 2](02-classical-fields.md) and [8](08-photons.md), and uses the
running `α` of [Chapter 11](11-running-alpha.md) only to compare the W mass with experiment.

Some reading paths follow.

- **The core**: [Chapters 1](01-why-fields.md)–[6](06-scattering.md), the scalar field from natural units to cross
  sections in nanobarns, on which the later chapters build.
- **The shortest route to QED**: 1, 3, 4, 5, 6, 7, 8, 9, taking from
  [Chapter 2](02-classical-fields.md) only the Lagrangian, the Euler–Lagrange equation and the
  Noether current of a complex scalar, then [Chapters 10](10-compton-mott-bhabha.md) and [11](11-running-alpha.md).
- **Fields and symmetry**: 2, 3, 7, 8, 12, the canonical structure of the
  free fields with Noether's theorem, the Ward identity and spontaneous
  breaking, for a reader who wants the conceptual side first.
- **For condensed-matter readers**: 2, 3, 4, 5, 8, 12, with the lattice and
  its phonons, correlations, diagrams, Casimir forces and the Goldstone
  and Meissner physics of broken symmetries.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project. A shorter course can take [Chapters 1](01-why-fields.md)–[9](09-qed-tree-level.md), which end with a
complete tree-level calculation compared with data, and leave
[Chapters 10](10-compton-mott-bhabha.md)–[12](12-symmetry-breaking.md) for reading.

## What you need to know beforehand

The book assumes the advanced quantum mechanics book of this series, or
an equivalent second course, and the mathematics and physics that go with
it.

- **Quantum mechanics**: the harmonic oscillator with ladder operators and
  its zero-point energy (the quantum mechanics book, §5.1.2 and §5.1.3);
  identical particles and the Pauli principle (§12.1); entanglement,
  density matrices and no signalling (§12.3–12.4); the uncertainty relation
  (§3.3.2).
- **Relativistic and advanced quantum mechanics**: the Klein–Gordon
  current and its sign problem (the advanced quantum mechanics book,
  §12.1.2); the Dirac equation and its free solutions (§12.2); the step
  from wave equation to field (§12.4.3); the interaction picture and the
  Dyson series (§4.1); scattering amplitudes, cross sections and the Born
  approximation (§6.1–6.2); and symmetries with Hermitian generators and
  Noether's theorem for particles (§2.1.2 and §2.2.1). The book recalls
  each where it is used.
- **Special relativity**: four-vectors, the invariant interval, Lorentz
  transformations as matrices, and rapidity.
- **Classical mechanics and electromagnetism**: the action, the
  Euler–Lagrange equations and the Legendre transform; Maxwell's
  equations, potentials and gauge transformations.
- **Mathematics**: Fourier transforms and the Dirac delta; Gaussian
  integrals; contour integration and residues, which decide the
  propagators of [Chapter 4](04-propagators.md); and the modified Bessel functions `K_ν`,
  defined where they first appear.
- **Python**: functions, loops, and enough NumPy to build arrays and
  multiply matrices with `@`.

The numerical methods are introduced where they are needed. For more
depth the computational-physics book treats normal modes and the
dispersion relation of a chain (Chapter 4, above all §4.3), symplectic
integrators and shadow Hamiltonians (§3.3 and §3.4), and the Ising model
(its Chapter 10), whose discrete symmetry breaking is the `N = 1` case of
[Chapter 12](12-symmetry-breaking.md).

## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each covering one
  major idea, such as Fock space or the Ward identity.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, and
  each section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. An
example works a concrete question and shows the output of the chapter's
program in a shaded block that starts with a header line such as
`--- Example 9.3: title`, a verbatim copy of what the program prints,
checked whenever the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations (show
that the Feynman propagator is a Green's function of the Klein–Gordon
operator), computations with the module (find the Casimir energy of a
periodic ring of 160 sites), estimates in laboratory units (what force do
the Casimir plates of area 1 cm² feel at a micrometre?) and conceptual
questions (why does a real field carry no charge?). Every exercise has an
answer or, for an open question, a hint, collapsible on the web and
printed in full in the PDF, and its numbers are checked by the chapter's
program.

Each chapter ends with **Further reading**. Works are cited in the text
by author and year, such as Casimir (1948), and the lists are merged into
one numbered **Bibliography** at the end of the book. Two appendices
precede it:
**Appendix A, Running the course**, on installing and running the
notebooks and checks, and **Appendix B, Code reference**, with every
function of `qft.py`, its arguments, its units and the numbers to expect.

## How to use the code

The book teaches through the course's own code. Three kinds of program
accompany it, all in Python with NumPy and SciPy, and all deterministic:
random numbers come from seeded generators, so every run reproduces the
same digits.

### The module `qft.py`

All of the course's code is one module, `qft.py`. Its first block is a
**shared core** that the quantum courses of this series have in common:
physical constants (CODATA 2022, through `scipy.constants`), a
finite-difference toolkit for one-dimensional Hamiltonians, the Pauli
matrices, and helpers such as `dagger`, `commutator`, `anticommutator` and
`kron`. One block per chapter follows, from `boost_matrix` and
`sqrt_hamiltonian_amplitude` in [Chapter 1](01-why-fields.md) to `mexican_hat_spectrum` and
`gauge_boson_mass_matrix` in [Chapter 12](12-symmetry-breaking.md).

Two functions of [Chapter 3](03-canonical-quantization.md) show the style, and the idea they carry runs
through the book. The first sums the zero-point energies `½ω_n` of the
modes between two Dirichlet points, damped by `e^{−εω_n}`; the second
subtracts the divergent bulk term and leaves the finite part:

```python
def casimir_cutoff_energy(length, eps):
    """E(L, ε) = ½ Σ_n ω_n e^{−εω_n}, ω_n = nπ/L: the regulated zero-point energy of a
    massless field between Dirichlet points a distance L apart (natural units),
    summed term by term up to n = 60L/(πε), where the damping e^{−εω_n} has
    fallen below e^{−60} ≈ 10⁻²⁶."""
    t = eps * np.pi / length
    n = np.arange(1, int(60.0 / t) + 2, dtype=float)
    return float(0.5 * np.pi / length * np.sum(n * np.exp(-n * t)))


def casimir_cutoff_finite_part(length, eps):
    """E(L, ε) minus its divergent bulk term L/(2πε²); tends to −π/(24L) as ε → 0."""
    return casimir_cutoff_energy(length, eps) - length / (2.0 * np.pi * eps**2)
```

The first function is the physics: modes, zero-point energies and a
regulator. The second is the bookkeeping that renormalization later makes
systematic: a divergent term, the energy of empty space with or without
the boundary, is set aside, and what remains depends on `L` and exerts a
force. [Chapter 3](03-canonical-quantization.md) watches the finite part approach `−π/24` for `L = 1`, and
[Chapter 8](08-photons.md) repeats the construction for photons between plates. Each
function's docstring states its units.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-why-fields.ipynb` to `ch12-symmetry-breaking.ipynb`. The notebooks
draw the figures this book can only describe in words: the correlator
and the commutator mapped over the `(r, t)` plane, the error of a
divergent series falling and then climbing, the angular distribution of
`e⁺e⁻ → μ⁺μ⁻` turning from flat at threshold to `1 + cos²θ`, `1/α`
running with the energy, and the Mexican hat with its numerical vacua.
The book points to the notebook wherever a plot would help. From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all twelve notebooks into out/
```

or `jupyter lab notebooks/` to work interactively. The notebooks are kept
without outputs; `make run` writes executed copies to `out/`.

### The theory checks

The theory companion quotes a few hundred numbers, including the answers
to its exercises, and one program, `theory_examples.py`, computes and
checks them through `qft.py`, with NumPy and SciPy only:

```bash
make theory
```

It ends with its scorecard:

```text
=============================================
 theory scorecard: 239 / 239 checks passed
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
import qft
```

Each worked example begins with a call such as `example("9.3", "…")`,
which prints the `--- Example 9.3: …` header, then prints the numbers the
example quotes and asserts each one. `CHECK(condition, message)` asserts a
fact, such as the number of zero eigenvalues of a Hessian;
`CHECK_CLOSE(got, want, tol, message)` compares two numbers, with an
absolute tolerance when the expected value is at most one in size and a
relative one above. A failure goes to standard error, never disturbing the
quoted output, and makes the program exit with a nonzero status. The value
checked against is always **independent**: a closed form, a second method,
a CODATA constant or a measured value, never the function itself. From the
course directory:

```bash
make book-check          # every chapter
make book-check CH=9     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure.

**The principle.** *Every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date. The numbers were produced on x86-64
Linux with Python 3.11, NumPy 2.4 and SciPy 1.17, and are printed to at
most about eight significant digits, so that they do not depend on the
linear-algebra library underneath.

## Why every number is checked

A wrong calculation rarely announces itself. Quantum field theory is
notorious for this: a factor of 2 from identical particles, a sign from
Fermi statistics, a convention for `ε^{0123}` or a missing `(2π)³` all
still print plausible numbers. The book practises three habits against
this.

**Check against something independent.** The spin-averaged `|M|²` of
`e⁺e⁻ → μ⁺μ⁻` is computed three ways: from sixteen complex amplitudes
built from explicit spinors, from numerical traces of 4 × 4 matrices, and
from the dot-product formula. The Compton amplitudes are summed over
explicit transverse polarizations, not with the `−g_{μν}` rule, so their
agreement with Klein–Nishina also confirms the Ward identity. Where no
closed form exists, the check is a law the algorithm does not enforce: the
numerical Hessian of a Mexican-hat potential knows nothing of Goldstone's
theorem, yet it has exactly `N − 1` zero eigenvalues.

**Check the scaling, not only the value.** One number can agree by luck; a
convergence order cannot. When the lattice spacing halves and the error
of a lattice frequency falls by 3.989, the dispersion relation is right to
order `a²`. When the leapfrog step halves and the energy error falls by
3.992 while the charge stays fixed to 13 digits, the integrator is second
order and exactly symmetric under phase rotations. When the Casimir
regulator `δ` halves and the error falls by a factor close to 4,
matching the predicted `π⁴δ²/(5040a⁵)` to 0.2% at `δ = 0.05`, the
Euler–Maclaurin analysis behind the result is confirmed term by term.

**Explain every discrepancy.** A tolerance is only as good as its reason,
so each gap between a computed and an exact value is traced to its cause.

- The equal-time correlator at ten Compton wavelengths is 3.6% above its
  leading asymptotic form ([Chapter 4](04-propagators.md)). The asymptotic series of `K₁`,
  `1 + 3/(8x) − 15/(128x²) + …`, accounts for the ratio 1.036418 to
  `10⁻⁶`; most of the gap is its first correction, `3/(8x)`.
- The lepton loops run `1/α` only to 132.730 at the Z, against the
  measured 128.9 ([Chapter 11](11-running-alpha.md)). The difference is hadronic vacuum
  polarization, 0.028, which a dispersion integral over measured cross
  sections supplies.
- The tree-level W mass is 0.52% below the measured 80.377 GeV
  ([Chapter 12](12-symmetry-breaking.md)). The largest single correction is the running of `α` from
  [Chapter 11](11-running-alpha.md), and the rest is mostly loops of the top quark.
- After four loops and the muon and tau insertions, theory and
  measurement of the electron's anomaly differ by `2.1 × 10⁻¹²`, 1.8 parts
  per billion ([Chapter 11](11-running-alpha.md)). That is the size of the hadronic and five-loop
  terms, which the chapter does not compute.

The checks make sure that each such explanation is tested by a number
rather than accepted because it sounds right.

## Notation and conventions

### Units

The book works in **natural units**, `ħ = c = 1`, which leave one unit,
energy, usually GeV. Masses, energies and momenta are in GeV (or MeV or
keV where the text says so), and lengths and times in GeV⁻¹. Two
conversions carry every number back to the laboratory:

    ħc = 197.327 MeV fm,        1 GeV⁻² = 0.3894 mb,

the second being `(ħc)²` in GeV² mb, and both are exact, since the SI
fixes `h`, `c` and `e`. Cross sections are
quoted in barns and their fractions, mb and nb, and a decay width in GeV
becomes a lifetime through `τ = ħ/Γ`. Electromagnetism uses
Heaviside–Lorentz units, in which `α = e²/(4π) ≈ 1/137.036`.

Model calculations use units set by one scale and say so: lengths in
units of `1/m` in [Chapters 1](01-why-fields.md), [2](02-classical-fields.md) and [4](04-propagators.md), of the lattice spacing or the box
length in [Chapter 3](03-canonical-quantization.md), and of the plate separation in [Chapter 8](08-photons.md) before the
Casimir pressure is converted to pascals. **SI units** appear where a
result is meant for the laboratory. Constants are CODATA 2022.

### Relativity and Fourier transforms

- **Metric** `g_{μν} = g^{μν} = diag(+1, −1, −1, −1)`, so
  `x·y = x⁰y⁰ − x·y` and a massive particle has `p² = m² > 0`. Intervals
  with `x² > 0` are timelike, those with `x² < 0` spacelike.
- **Indices.** Greek indices run over 0, 1, 2, 3 and are raised and lowered
  with `g`; Latin indices run over 1, 2, 3. Repeated indices are summed.
  A three-vector is written with the same letter as its four-vector, as in
  `p^μ = (E, p)`, and context, or `|p|` for the magnitude, decides which is
  meant. The slash is `p̸ = γ^μp_μ`.
- **Boosts** have rapidity `η`, with `v = tanh η` and `γ = cosh η`;
  `Λ^μ_ν` acts on contravariant components.
- **Fourier conventions.** Every momentum integral carries its `2π`s with
  it, as `∫d³p/(2π)³` or `∫d⁴k/(2π)⁴`, and every momentum delta function
  carries the inverse, `(2π)³δ³(p − q)` or `(2π)⁴δ⁴(P − Σp_f)`. A positive
  frequency is `e^{−ip·x} = e^{−iEt + ip·x}`.
- **Mandelstam variables** `s = (p₁ + p₂)²`, `t = (p₁ − p₃)²`,
  `u = (p₁ − p₄)²`, for `p₁ + p₂ → p₃ + p₄`.

### Fields, states and normalizations

- **Ladder operators** obey `[a_p, a_q†] = (2π)³δ³(p − q)` for bosons and
  `{a_p, a_q†} = {b_p, b_q†} = (2π)³δ³(p − q)` for the fermion and
  antifermion operators of [Chapter 7](07-dirac-field.md).
- **One-particle states** are `|p⟩ = √(2E_p) a_p†|0⟩`, normalized
  relativistically, `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)`, so that the phase-space
  measure `d³p/((2π)³2E_p)` is Lorentz invariant.
- **The vacuum.** `|0⟩` is the free vacuum, annihilated by every `a_p`;
  `|Ω⟩` is the vacuum of the interacting theory.
- **Propagators.** The Feynman propagator of a scalar is
  `i/(p² − m² + iε)`; `D(x − y)` is the vacuum correlator `⟨0|φ(x)φ(y)|0⟩`
  and `D_F` its time-ordered version.
- **Amplitudes.** `S = 1 + iT`, and `iM` is defined by
  `⟨f|iT|i⟩ = (2π)⁴δ⁴(P_i − P_f) · iM`.

### Spinors and gamma matrices

- **Representation.** The Dirac representation unless the Weyl (chiral)
  representation is named: `γ⁰ = diag(1, 1, −1, −1)` and
  `γ^i = [[0, σ^i], [−σ^i, 0]]` in 2 × 2 blocks; in the Weyl representation
  `γ⁰ = [[0, 1], [1, 0]]` with the same `γ^i`. Both obey
  `{γ^μ, γ^ν} = 2g^{μν}`.
- **γ⁵ and ε.** `γ⁵ = iγ⁰γ¹γ²γ³`, Hermitian, with `(γ⁵)² = 1`. The
  Levi-Civita symbol has `ε^{0123} = +1`, hence `ε_{0123} = −1`, and with
  these choices
  `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}`. Books differ on the sign of
  `ε^{0123}`, so compare a `γ⁵` trace with another book's only after
  translating its convention; the course checks this one numerically.
- **Spinors** `u(p, s) = (√(E + m) χ_s, (σ·p)χ_s/√(E + m))`, normalized to
  `ūu = 2m` and `v̄v = −2m`, with `v(p, s) = iγ²u(p, s)*` and spins
  quantized along `z`. The spin sums are `Σ_s uū = p̸ + m` and
  `Σ_s vv̄ = p̸ − m`, and `ψ̄ = ψ†γ⁰`.

### Photons and QED

- **Field strength** `F_{μν} = ∂_μA_ν − ∂_νA_μ`, and `ℒ = −¼F_{μν}F^{μν}`.
- **Covariant derivative** `D_μ = ∂_μ + ieA_μ`, where `e` is the electron's
  charge (negative); at tree level only `e² = 4πα` appears. The QED vertex
  is `−ieγ^μ`.
- **Gauge.** Coulomb gauge `∇·A = 0` for canonical quantization, and
  Feynman gauge `ξ = 1` for diagrams, with photon propagator
  `−ig_{μν}/(q² + iε)`.
- **Polarizations** `ε_λ(k)`, `λ = 1, 2`, transverse, with
  `Σ_λ ε_λ^i ε_λ^{j*} = δ^{ij} − k^ik^j/|k|²`; incoming photons carry
  `ε_μ` and outgoing ones `ε_μ*`.

### Overloaded letters

Field theory has more quantities than the alphabet has letters, and the
book reuses several, always saying which is meant.

- `λ` is the φ⁴ coupling, the Källén function `λ(a, b, c)`, a wavelength,
  a polarization label or the quartic coupling of the Mexican hat.
- `ε` is the small positive number of the `iε` prescription or of a
  regulator, a polarization vector `ε^μ`, or the Levi-Civita symbol
  `ε^{μνρσ}`; in dimensional regularization `d = 4 − ε`.
- `μ` is a Lorentz index, the mass parameter of a potential, the
  renormalization scale `μ`, or a muon in a process such as
  `e⁺e⁻ → μ⁺μ⁻`.
- `β` is a velocity `v/c`, the threshold factor `√(1 − 4m²/s)`, its spacelike
  continuation `√(1 + 4m²/Q²)` in [§11.3.2](11-running-alpha.md#1132-the-vacuum-polarization-function), or the
  radiator of soft photons in [Chapter 11](11-running-alpha.md).
- `m` is the mass of a field; `M` is the invariant amplitude, a
  decaying particle's mass, or the mass matrix `M²` of [Chapter 12](12-symmetry-breaking.md).

### Code conventions

The excerpts in the book are short, real extracts of `qft.py` or of a
chapter program, never pseudocode. Four-vectors are NumPy arrays whose
last axis is `(x⁰, x¹, x², x³)`, and `minkowski_dot` contracts them with
the metric. Gamma matrices come as one array of shape `(4, 4, 4)`, indexed
`γ[μ]`. Arrays are indexed from 0, while the mathematics often counts
from 1. Eigenvalues come out ascending, with eigenvectors as columns.
Exact rational results, such as symmetry factors, series coefficients and
the R-ratio, are returned as Python `Fraction`s, so that `35/384` is
checked exactly rather than to a tolerance.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 9.3 or Exercise 11.2. The literature is cited by
author and year and collected in the Bibliography. Three sister books in
the same series are cited in plain text: the quantum mechanics book, the
advanced quantum mechanics book, as in "the advanced quantum mechanics
book, §12.2", and the computational-physics book. The topics this book
leaves for later, the path integral for fields, the systematic theory of
renormalization and the renormalization group, and non-Abelian gauge
theories with their ghosts, belong to a second course in quantum field
theory.

The advanced quantum mechanics book ended its account of the Dirac
equation (§12.4.3) at the point where a wave equation must become a field.
This book begins there, with the question every later chapter depends
on: why can a relativistic quantum theory not be a theory of a fixed
number of particles?

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
  Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge
  University Press, 2014.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton
  University Press, 2010.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge
  University Press, 1995.
- F. Mandl and G. Shaw, *Quantum Field Theory*, 2nd ed., Wiley, 2010.
- J. D. Bjorken and S. D. Drell, *Relativistic Quantum Fields*,
  McGraw-Hill, 1965.
- F. Halzen and A. D. Martin, *Quarks and Leptons: An Introductory Course
  in Modern Particle Physics*, Wiley, 1984.
