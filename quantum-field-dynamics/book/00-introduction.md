# Introduction

A first course in quantum field theory ends with a working machine: fields
quantized as oscillators, Feynman rules read off a Lagrangian, cross
sections in nanobarns, and a first look at loops. It also ends with
questions the machine raises and does not answer. Why does a coupling
constant depend on the energy at which it is measured? Why do the
infinities of loop integrals drop out of every prediction, and why can
only some theories be rescued that way? Why does a magnet at its Curie
point share its exponents with a fluid at its critical point, when the two
have nothing microscopic in common? Why does the strong force weaken at
short distances, when the electric charge does the opposite? Why does the
neutral pion decay into two photons at a rate that counts the colours of
quarks? Why does a series in a small coupling diverge, and what does it
miss? This book answers them in twelve chapters, with every number checked
by a program.

The book is a second course in quantum field theory, for a graduate
student who has finished a first one at the level of this series' quantum
field theory book: canonical quantization, Feynman rules, tree-level
quantum electrodynamics (QED) and the idea of loops. Some statistical
mechanics helps, and the book teaches what it needs. By the end you will
be able to write a correlation function as a path integral and evaluate
the Gaussian ones exactly; to rotate a field theory into imaginary time
and read it as statistical mechanics; to build the effective action and
expand it in loops; to regularize a loop with a cutoff or in `d`
dimensions and renormalize φ⁴ theory; to run a coupling and compute
critical exponents from a fixed point; to find the true vacuum from the
effective potential; to quantize a non-Abelian gauge theory with ghosts
and run the strong coupling from the Z mass to the τ; to say why anomalies
and instantons escape perturbation theory and yet decide real numbers; and
to simulate a field theory on a lattice with an honest error bar. You will
also be able to check each of these with a few lines of NumPy, and to say
how far to trust what comes out.

This Introduction says what the subject is and why it matters, how the
book is built and in what orders it can be read, what it assumes, how its
code is used, and its conventions. These matter more here than in most
books, because this one changes signature twice.

## What this subject is

The book has one object, the **generating functional**,

    Z[J] = ∫ Dφ exp(i ∫ d⁴x [ℒ(φ, ∂φ) + Jφ]),

an integral over every configuration of the field, weighted by the phase
of its action, in the presence of a source `J`. Its derivatives with
respect to `J` are the time-ordered correlation functions that the first
course built from operators, one Wick contraction at a time. The book is
this one integral read three ways.

- **As a quantum amplitude.** A particle takes every route at once, each
  weighted by a phase `e^{iS/ħ}`, and a field takes every history.
  Chapters [1](01-path-integrals.md) and [3](03-generating-functional.md) read `Z` this way: Gaussian integrals give Wick's
  theorem with no operators in sight, and derivatives of `Z` give every
  Feynman diagram.
- **As a partition function.** Rotate time to the imaginary axis,
  `t = −iτ`, and the oscillating weight `e^{iS}` becomes a damped one,
  `e^{−S_E}`, the Boltzmann weight of a classical statistical system. A
  particle's mass becomes an inverse correlation length, and the vacuum a
  ground state. Chapters [2](02-euclidean-lattice.md), [7](07-critical-phenomena.md) and [12](12-lattice-field-theory.md) read `Z` this way, and the Ising
  model becomes a lattice version of φ⁴ theory.
- **As a flow of couplings with scale.** Integrate out the shortest
  wavelengths of the field, and the couplings of what remains change.
  Repeat, and they flow; where they stop, at a fixed point, the theory
  looks the same at every scale. Chapters [4](04-loops-regularization.md) to [6](06-renormalization-group.md) and [10](10-asymptotic-freedom.md) read `Z` this way,
  and it explains why couplings run and why the long-distance world needs
  so few parameters.

One analogy helps with all three. The moment-generating function
`⟨e^{Jx}⟩` of a random variable holds every moment `⟨xⁿ⟩` as a derivative
at `J = 0`, and its logarithm holds the cumulants, the parts of each
moment that do not factor into smaller ones. `Z[J]` is this for a field,
and `W = ln Z` gives the connected correlators. The **effective action**
`Γ`, the Legendre transform of `W`, swaps the "source knob" for a "field
knob", as thermodynamics swaps pressure for volume, and the vacuum becomes
the minimum of `Γ`, as equilibrium is the minimum of a free energy.

A comparison shows how the view changes from the first course. Each row is
derived in the chapter named.

| Question | First course (canonical) | This book (functional) | Chapter |
|---|---|---|---|
| Where do correlators come from? | operators and Wick's theorem | derivatives of `Z[J]`; Wick from a Gaussian | 1, 3 |
| Fermions | anticommutators | Grassmann numbers; `det A`, not `(det A)^{−1/2}` | 1 |
| The vacuum | annihilated by every `a_p` | the minimum of the effective potential | 3, 8 |
| Loops | a divergence to be regularized | a structure fixed by power counting | 4 |
| Couplings | constants in `ℒ` | functions of scale, obeying a β function | 5, 6 |
| Phase transitions | not met | fixed points of the renormalization group | 6, 7 |
| Gauge fields | photons with Gupta–Bleuler | non-Abelian fields, ghosts and BRST | 9 |
| Symmetries | Noether currents, conserved | some lost in the measure: anomalies | 11 |
| Non-perturbative effects | out of reach | instantons, lattices, Monte Carlo | 11, 12 |

Three facts push beyond the first course. Loops diverge, but with a
structure: in four-dimensional φ⁴ theory only two kinds of diagram
diverge, at every order, so a finite number of parameters absorbs every
infinity, which is what *renormalizable* means. Physics depends on the
scale at which one looks: the coupling measured at one energy is not the
coupling at another, and a large logarithm is not a small correction. And
some effects are invisible at every order of perturbation theory: a
function like `e^{−1/λ}` has a Taylor series at `λ = 0` whose every
coefficient vanishes.

## Why it matters

**Particle physics.** Every precision test of the Standard Model uses a
renormalized coupling at a stated scale. The strong coupling,
`α_s(M_Z) = 0.118` at the Z mass, runs at four loops to 0.319 at the τ
mass, where the τ's hadronic decays measure 0.31 to 0.33; [Chapter 10](10-asymptotic-freedom.md) shows
that one loop is not enough at that level, and why the strong force
weakens at short distances: the gluons carry colour themselves, antiscreen
it, and win as long as there are fewer than 16.5 quark flavours. The
neutral pion's two-photon width, 7.78 eV with three colours against a
measured 7.80 ± 0.12 eV, is entirely an anomaly, and with one colour it
would be nine times smaller ([Chapter 11](11-anomalies-instantons.md)). The anomalies of gauge currents
must cancel within each generation, and, with the quark charges 2/3 and
−1/3 that are measured, they do so only if quarks come in three colours.

**Critical phenomena.** Near a continuous phase transition the correlation
length grows without bound, and thermodynamic quantities follow power laws
whose exponents are shared by systems with nothing microscopic in common:
a uniaxial magnet and a liquid at its critical point have the exponents of
the three-dimensional Ising model. Different metals boil alike because the
details in which they differ are *irrelevant* couplings that the flow
washes out. [Chapter 7](07-critical-phenomena.md) computes the correlation-length exponent `ν` from
Wilson and Fisher's expansion in `ε = 4 − d`, 0.583 at first order and
0.627 at second, against the three-dimensional value 0.630, and shows mean
field placing the two-dimensional critical temperature 76% too high.

**Computation.** QCD at the scale of hadrons is strongly coupled, and its
numbers come from Monte Carlo simulations on a spacetime lattice, a
regulator that keeps gauge invariance exact and needs no expansion in the
coupling. [Chapter 12](12-lattice-field-theory.md) builds the method on two exactly solvable models,
compact U(1) gauge theory in two dimensions and the 4 × 4 Ising model, so
that every Monte Carlo number meets an exact one, and shows why the error
bar of a correlated chain is larger than the naive one.

**Understanding.** What is a quantum field theory, if its parameters
depend on how it is regularized? The book's answer is Wilson's. A theory
is defined with some short-distance cutoff, and what is seen at long
distances depends on the cutoff only through a few *relevant* and
*marginal* couplings, because every other coupling dies away as a power of
the energy over the cutoff. Renormalizable theories are what is left of
any short-distance theory at long distances. This is why the Standard
Model can be predictive without being final, and why Fermi's theory of the
weak interaction, whose coupling has mass dimension −2, had to give way to
new physics below `G_F^{−1/2} = 292.81 GeV`.

## How this book teaches

The book grows out of a course, *Quantum Field Dynamics: Path Integrals,
Renormalization and the Renormalization Group*, built around one Python
module, `qfd.py`, and twelve notebooks. Its theory companion states each
chapter's results tersely, for an expert, with four exercises per chapter.
This book keeps every result, number and exercise of that companion and
derives the steps it skips. Three choices shape it.

**Compute first where everything can be checked exactly.** A path integral
over a field has infinitely many variables. Each chapter starts from a
version small enough to solve exactly and rich enough to show the general
statement at work, and only then states the continuum result. A
three-dimensional Gaussian integral is summed on a grid of 61³ points; an
8 × 8 lattice of field values is the same integral with 64 variables;
Grassmann numbers are an explicit algebra, so the fermion determinant is
computed, not asserted ([Chapter 1](01-path-integrals.md)). Field theory on a single point keeps
every Feynman diagram of φ⁴ theory with its symmetry factor ([Chapter 3](03-generating-functional.md)). A
"gauge theory" of two variables shows the Gribov problem in a few lines
([Chapter 9](09-gauge-theories.md)). The 4 × 4 Ising model has 65,536 states, few enough to
enumerate, and compact U(1) gauge theory in two dimensions is solvable
with Bessel functions, so both can referee a Monte Carlo simulation
([Chapter 12](12-lattice-field-theory.md)).

**Every numerical answer is checked against an independent one**, as a
later section of this Introduction describes.

**Every chapter has a place where the naive calculation fails.** A second
course breaks habits that the first one formed. Each chapter names one,
shows the failure in numbers, and says what replaces the habit.

| Chapter | The habit | What happens instead |
|---|---|---|
| 1 | The Minkowski path integral is an ordinary integral | Each mode oscillates; the integral exists only as a limit |
| 2 | The mass in the action is the mass one measures | On a lattice it is not, and must be tuned as `a → 0` |
| 3 | More orders of perturbation theory always help | The series is asymptotic; at `λ = 1` nothing beats first order |
| 4 | Any regulator will do | A momentum cutoff gives the photon a mass |
| 5 | The coupling in the Lagrangian is the one measured | The bare coupling depends on the regulator |
| 6 | One-loop running holds up to its pole | Near the Landau pole the two-loop term is not small |
| 7 | Mean field gets the exponents roughly right | Below four dimensions fluctuations win; in 2D `β` is off by 4 |
| 8 | The one-loop potential corrects an energy | Where `m²(φ) < 0` it is complex: a decay rate |
| 9 | Gauge fixing picks one field per orbit | Gribov copies; the signed ghost determinant cancels them |
| 10 | Perturbative `α_s` works at any scale | By 1 GeV the loop orders disagree badly |
| 11 | An anomaly is a small radiative correction | The π⁰ width is all anomaly; instantons vanish at every order |
| 12 | A Monte Carlo error is `σ/√N` | Correlated samples, critical slowing down, fermion doublers |

### Analogies, comparisons and callbacks

The subject is abstract, so the book explains each idea more than one way.
It draws on analogies such as these:

- the path integral as summing all routes, each weighted by a phase, so
  that routes near the classical one reinforce and the rest cancel;
- the Wick rotation as trading waves for diffusion: imaginary-time
  Schrödinger evolution is the heat equation;
- the generating functional as a moment-generating function, and the
  Legendre transform as changing from a source knob to a field knob;
- counterterms as recalibrating an instrument: the reading "λ" means
  nothing until it is fixed against a measurement at a stated momentum;
- running couplings as a zoom lens: turning `μ` changes how the coupling
  looks, not the scene;
- Wilson's renormalization group as coarse-graining a photograph pixel
  block by pixel block, keeping what survives many rounds;
- universality as different metals boiling alike;
- the effective potential as the true landscape after averaging the
  shaking, which can dig a minimum the classical potential lacks;
- ghosts as bookkeeping that cancels the unphysical polarizations of
  gluons in every loop;
- asymptotic freedom as anti-screening: a quark's colour is spread through
  a cloud of virtual gluons, so a probe inside the cloud sees less of it,
  the opposite of a dielectric;
- an anomaly as a symmetry lost in the measure: the action is symmetric,
  the integration over fermion fields is not;
- an instanton as classical motion in the upside-down potential, where the
  barrier has become a valley and the particle rolls from one hilltop to
  the other;
- the lattice as a crystal of spacetime, whose Brillouin zone is the
  momentum cutoff.

The book also compares, as in a cutoff against dimensional regularization,
mean field against Onsager, or φ⁴ theory's Landau pole in the ultraviolet
against QCD's in the infrared, and it calls back. The Gaussian integral of
[Chapter 1](01-path-integrals.md) returns as the one-loop effective action in Chapters [3](03-generating-functional.md) and [8](08-effective-potential.md) and
as the ghost determinant in [Chapter 9](09-gauge-theories.md); the transfer matrix of [Chapter 2](02-euclidean-lattice.md)
returns in the Ising chain of [Chapter 7](07-critical-phenomena.md) and the 4 × 4 Ising model of
[Chapter 12](12-lattice-field-theory.md); and the power counting of [Chapter 4](04-loops-regularization.md), read from the other end,
is the classification of couplings as relevant or irrelevant in [Chapter 6](06-renormalization-group.md).

## The thread through the twelve chapters

Read in order, the chapters tell one story in five parts.

**Part I, the functional integral** (Chapters [1](01-path-integrals.md)–[3](03-generating-functional.md)), builds the tool: the
path integral for bosons and fermions, exact when Gaussian; its rotation
into the partition function of a lattice system; and its expansion into
Feynman diagrams, the connected functions `W = ln Z` and the effective
action `Γ`.

**Part II, renormalization** (Chapters [4](04-loops-regularization.md)–[6](06-renormalization-group.md)), meets the loops. Power
counting says which diagrams diverge, regulators tame them, counterterms
absorb what is left, and the renormalization group integrates the flow
between bare and renormalized couplings.

**Part III, scale and the vacuum** (Chapters [7](07-critical-phenomena.md)–[8](08-effective-potential.md)), applies the flow to two
old questions: why critical exponents are universal, and what the vacuum
is once fluctuations are included.

**Part IV, gauge fields** (Chapters [9](09-gauge-theories.md)–[10](10-asymptotic-freedom.md)), quantizes non-Abelian gauge
theories with ghosts and BRST symmetry, and runs the strong coupling, the
opposite way from QED's.

**Part V, beyond perturbation theory** (Chapters [11](11-anomalies-instantons.md)–[12](12-lattice-field-theory.md)), turns to what no
order of the coupling expansion sees: anomalies, instantons, topological
charge, and a lattice simulation that computes without expanding.

Four ideas run under all five parts.

- **The Gaussian integral is everywhere**: the free propagator as `A⁻¹`
  and Wick's theorem ([Chapter 1](01-path-integrals.md)), the lattice correlator and partition
  function ([Chapter 2](02-euclidean-lattice.md)), the one-loop effective action `½ Tr ln S''`
  (Chapters [3](03-generating-functional.md) and [8](08-effective-potential.md)), the master integral of dimensional regularization
  ([Chapter 4](04-loops-regularization.md)), and, with Grassmann variables, the ghost determinant
  ([Chapter 9](09-gauge-theories.md)).
- **Quantum is statistical in imaginary time.** The dictionary of
  [Chapter 2](02-euclidean-lattice.md), mass gap for inverse correlation length and `ħ` for `k_BT`,
  carries the Ising model into φ⁴ theory ([Chapter 7](07-critical-phenomena.md)), tunnelling into an
  instanton ([Chapter 11](11-anomalies-instantons.md)), and QCD onto a lattice ([Chapter 12](12-lattice-field-theory.md)).
- **Dimensions decide, and scales flow.** The mass dimension of a
  coupling, `[g] = d − n(d − 2)/2` for `φⁿ`, decides whether a theory is
  renormalizable ([Chapter 4](04-loops-regularization.md)), whether a coupling grows or fades under the
  flow ([Chapter 6](06-renormalization-group.md)), and the dimension at which mean field becomes exact
  ([Chapter 7](07-critical-phenomena.md)). The running of φ⁴'s coupling, Ising decimation and the
  running of `α_s` (Chapters [5](05-phi4-renormalization.md), [7](07-critical-phenomena.md) and [10](10-asymptotic-freedom.md)) are one idea: a theory seen at a
  coarser scale is the same kind of theory with different couplings.
- **What perturbation theory cannot see.** The factorial growth of diagram
  counts ([Chapter 3](03-generating-functional.md)), the scale `Λ = μ e^{−8π²/(β₀g²)}` that no order in
  `g` reaches ([Chapter 10](10-asymptotic-freedom.md)), and the tunnelling splitting `∝ e^{−S₀}`
  ([Chapter 11](11-anomalies-instantons.md)) are terms of the form `e^{−c/coupling}`, found only by
  methods that do not expand in the coupling.

## A roadmap

One paragraph per chapter follows, with the result each builds to; the
chapter named derives and checks each number.

**[Chapter 1](01-path-integrals.md), Path Integrals for Fields.** Everything exact in the book
rests on `∫dᴺx exp(−½xᵀAx + Jᵀx) = (2π)^{N/2}(det A)^{−1/2}exp(½JᵀA⁻¹J)`,
whose derivatives give `⟨x_ix_j⟩ = (A⁻¹)_ij` and Wick's theorem,
`(2n − 1)!!` pairings, 105 for eight fields. For the free field `A⁻¹` is
the Feynman propagator, whose `iε` makes the Gaussian converge. Grassmann
integration gives `det A` in place of `(det A)^{−1/2}`. The warning: one
mode of the Minkowski integral, `∫e^{ix²/2}dx`, truncated at `±L`,
approaches its value only as `2/L`.

**[Chapter 2](02-euclidean-lattice.md), Euclidean Field Theory and Statistical Mechanics.** With
`t = −iτ` the weight `e^{iS}` becomes `e^{−S_E}`, and a quantum field
theory at temperature `T` becomes statistical mechanics with one direction
of length `1/T`. The one-dimensional lattice field's transfer matrix has
eigenvalues `√(2π) e^{−m̂(k+½)}`, an oscillator in disguise, and its
partition function on 16 sites, `ln Z = −3.95909953`, is the same from a
determinant, from the transfer matrix and from the thermal oscillator. The
correlator decays with the lattice mass `m̂/a = (2/a) arcsinh(ma/2)`, not
with `m`, so the bare mass must be tuned with the spacing to keep the
physics fixed: a finite `O(a²)` correction here, a divergent one in an
interacting theory, and that is renormalization.

**[Chapter 3](03-generating-functional.md), Perturbation Theory from the Generating Functional.**
Derivatives with respect to the source generate every Feynman diagram from
[Chapter 1](01-path-integrals.md)'s Gaussian alone. `W = ln Z` keeps the connected diagrams and
the Legendre transform `Γ` the one-particle-irreducible ones, so that `Γ`
is a quantum action whose tree diagrams are the full theory. In zero
dimensions, diagram counting, exact series arithmetic and fitted
quadratures agree on every coefficient: `−1/8` and `1/12` for `W`, `1` and
`−3/2` for `Γ⁽⁴⁾`. The failure: the coefficients grow like `n!(2/3)ⁿ`. At
`λ = 0.1` the error falls to `2.18 × 10⁻⁸` at fifteenth order, then
climbs; at `λ = 1` the best partial sum is first order, 4.8% low.

**[Chapter 4](04-loops-regularization.md), Loops, Divergences and Regularization.** The superficial
degree of divergence of φ⁴ theory in four dimensions is `D = 4 − E` at
every order, so only the two- and four-point functions diverge. The mass
dimension of a coupling decides whether a theory is renormalizable. The
cutoff and MS-bar bubbles both grow, but their difference settles to the
constant `−1/(16π²) = −0.00633257`, which a counterterm absorbs. The
failure: for the photon self-energy at zero momentum, dimensional
regularization gives zero, as gauge invariance demands, and a cutoff gives
a photon mass that grows with `Λ`.

**[Chapter 5](05-phi4-renormalization.md), Renormalization of φ⁴ Theory.** The β function of `λφ⁴/4!`,
`β = 3λ²/(16π²)`, follows from the bare coupling's independence of `μ`,
and it can be measured from an amplitude without any poles: the four-point
vertex at momenta 1000 and 2000, in units of the mass, gives 0.01899743
against `3/(16π²) = 0.01899772`. Two schemes give couplings 0.9% apart and
predictions 0.06% apart, and halving `λ` divides that gap by 8.02, as an
`O(λ³)` remainder must. The bare coupling, which grows without bound as
the cutoff is removed, is not what anyone measures.

**[Chapter 6](06-renormalization-group.md), The Renormalization Group.** The Callan–Symanzik equation
trades a large logarithm for a coupling at the physical scale; at
`q/μ = e⁴⁰` the fixed-order vertex is 1.76 and the RG-improved one 4.17.
The one-loop φ⁴ coupling reaches a Landau pole at `ln(μ_L/μ₀) = 52.64` for
`λ₀ = 1`. Wilson's reading integrates out momentum shells and sorts
couplings into relevant, marginal and irrelevant. In `d = 4 − ε` the
Wilson–Fisher fixed point has one relevant direction, with eigenvalues
`−5/3` and `+1` at `ε = 1`. The failure: near the pole the two-loop term
is already 24% of the one-loop one, and four-dimensional φ⁴ theory is in
fact trivial.

**[Chapter 7](07-critical-phenomena.md), Critical Phenomena and Universality.** Mean field predicts
`β = ½`, `γ = 1` and a square-lattice critical temperature of 4, against
Onsager's 2.2691853 and `β = 1/8`. Exact decimation of an Ising chain
sends every finite coupling to zero: no transition in one dimension. The
Migdal–Kadanoff approximation finds one in two, at `T_c = 3.28` or 1.64
depending on the order of its two steps, bracketing the exact value, with
`ν = 1.34` against 1. The `ε`-expansion at `ε = 1` gives `ν = 0.583` at
first order and 0.627 at second, against 0.630 in three dimensions. The
failure: below four dimensions fluctuations beat mean field near `T_c`, by
the Ginzburg criterion.

**[Chapter 8](08-effective-potential.md), The Effective Potential and Symmetry Breaking.** The minima
of the effective potential are the vacua. In massless scalar QED the
photon loop digs a minimum where the classical potential has none, and the
scalar comes out light, `m_S²/m_V² = 3α/(2π)`, or `m_S = 0.059 m_V`. The
exact effective action is convex: for a zero-dimensional double well with
classical curvature −1 at the origin, the exact `Γ''/N` there is +0.96,
+0.11 and +0.010 for `N = 1`, 10 and 100. The failure: where `m²(φ) < 0`
the one-loop potential is complex.

**[Chapter 9](09-gauge-theories.md), Gauge Theories, Ghosts and BRST.** Local SU(N) invariance
forces gauge fields that carry the charge they couple to. The Casimirs
`C_F = 4/3`, `C_A = 3`, `T_F = ½` of SU(3) come out of the matrices by
traces alone. Fixing the gauge in the path integral, following Faddeev and
Popov, brings a determinant that a Grassmann integral turns into ghosts,
scalar fields with Fermi statistics, and BRST symmetry keeps physical
amplitudes gauge independent. The failure, in a two-variable model: a
gauge condition that crosses each orbit twice doubles the partition
function, 10.26076242 against 5.13038121, and the signed determinant that
ghosts compute cancels the copies to exactly zero.

**[Chapter 10](10-asymptotic-freedom.md), Asymptotic Freedom and Running in QCD.** The one-loop
coefficient `β₀ = (11C_A − 4T_Fn_f)/3 = 11 − 2n_f/3` is built from
[Chapter 9](09-gauge-theories.md)'s Casimirs, and it is positive for fewer than 16.5 flavours.
Running `α_s` from 0.118 at the Z mass through the bottom and charm
thresholds gives 0.2794 at the τ mass at one loop and 0.3191 at four. The
classical massless theory has no scale, yet the quantum one has `Λ`, 87.8
MeV at one loop and 211.9 MeV at two for five flavours. The failure: at 1
GeV the loop orders disagree badly, 0.358 at one loop against 0.473 at
four, and the one-loop pole at `Λ⁽³⁾ = 142.5` MeV is an artifact of
truncation.

**[Chapter 11](11-anomalies-instantons.md), Anomalies, Instantons and Topology.** No regulator keeps the
axial current of a massless fermion conserved together with gauge
invariance; the fermion measure is not invariant, and the anomaly is exact
at one loop. It fixes the π⁰ → γγ width, 7.78 eV with three colours and
0.86 eV with one. Gauge anomalies cancel within one Standard Model
generation, quarks against leptons, only for three colours, given the
measured hypercharges. In imaginary
time a particle tunnels through a double well along an instanton; the
dilute instanton gas gives the splitting of the two lowest levels, with an
error that falls like `1/S₀`, below 1% from `S₀ = 10` with the next
correction. The failure: an anomaly is not small, and `e^{−S₀}` is
invisible at every order.

**[Chapter 12](12-lattice-field-theory.md), Lattice Field Theory.** Wilson's lattice action puts gauge
fields on links and keeps gauge invariance exact. Metropolis runs of
compact U(1) on an 8 × 8 torus reproduce the exact plaquette at three
couplings within 1.3 binned standard errors, errors larger than the naive
ones by about `√(2τ_int)`. The topological charge freezes: its
autocorrelation time grows from 0.8 sweeps at `β = 1` to about 35 at
`β = 4` (34.9 in a 15 000-sweep run). The string tension approaches its continuum value with the predicted
`O(a²)` correction. The failures: critical slowing down near the
continuum limit, and fermion doubling, sixteen species from one naive
lattice fermion in four dimensions.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses and which later
chapters use it; parentheses mark a light dependence, one section or one
comparison.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Path integrals | (none) | 2, 3, 8, 9, (11) |
| 2 Euclidean and lattice | 1 | 3, 5, 7, 11, 12 |
| 3 Generating functional | 1, 2 | 4, 5, 7, 8, (11) |
| 4 Loops and regularization | 3 | 5, 6, 8, (10), (11), (12) |
| 5 Renormalization of φ⁴ | 2, 3, 4 | 6, (8) |
| 6 Renormalization group | 4, 5 | 7, (8), 10 |
| 7 Critical phenomena | 2, 3, 6 | 12 |
| 8 Effective potential | 1, 3, 4, (5), (6) | (none) |
| 9 Gauge theories | 1 | 10, 11, (12) |
| 10 Asymptotic freedom | 6, 9, (4) | (11), (12) |
| 11 Anomalies and instantons | 2, 9, (1), (3), (4), (10) | (12) |
| 12 Lattice field theory | 2, 7, (4), (9), (10), (11) | (none) |

Chapters [1](01-path-integrals.md)–[3](03-generating-functional.md) are a chain, and Chapters [4](04-loops-regularization.md)–[6](06-renormalization-group.md) another, which the first feeds.
After [Chapter 6](06-renormalization-group.md) two strands run side by side: the statistical one, through
critical phenomena in [Chapter 7](07-critical-phenomena.md) to the Monte Carlo of [Chapter 12](12-lattice-field-theory.md), and the
gauge one, through ghosts in [Chapter 9](09-gauge-theories.md) to the running of `α_s` in
[Chapter 10](10-asymptotic-freedom.md) and the anomalies of [Chapter 11](11-anomalies-instantons.md). [Chapter 8](08-effective-potential.md) stands almost apart:
it needs only the Gaussian integral and the effective action, and can
follow [Chapter 3](03-generating-functional.md) once the dimensional regularization of [§4.2.2](04-loops-regularization.md#422-dimensional-regularization) is known. [Chapter 9](09-gauge-theories.md) needs from this book only Grassmann
integration, so a reader who wants gauge theories early can take it after
[Chapter 1](01-path-integrals.md).

Some reading paths follow.

- **The core**: Chapters [1](01-path-integrals.md)–[6](06-renormalization-group.md), on which every later chapter builds.
- **For particle physicists**: 1, 3, 4, 5, 6, 9, 10, 11, taking from
  [Chapter 2](02-euclidean-lattice.md) only the Wick rotation and the Euclidean conventions.
- **For statistical physicists**: 1, 2, 3, 6, 7, 12, taking from
  Chapters [4](04-loops-regularization.md) and [5](05-phi4-renormalization.md) only power counting and the β function; this route
  pairs well with the computational-physics book's Ising chapter.
- **Vacua and symmetry breaking**: 1, 3, 8, 11: the effective potential,
  convexity, Goldstone's theorem and tunnelling between vacua.
- **Towards lattice simulation**: 1, 2, 4, 9, 12, with [Chapter 7](07-critical-phenomena.md) for the
  statistical background and [Chapter 10](10-asymptotic-freedom.md) for the continuum limit of a gauge
  theory.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project; [Chapter 12](12-lattice-field-theory.md)'s simulations make good ones. A shorter course
can take Chapters [1](01-path-integrals.md)–[7](07-critical-phenomena.md), which end with critical exponents computed from a
fixed point, and leave the rest for reading or a second term.

## What you need to know beforehand

The book assumes the quantum field theory book of this series, or an
equivalent first course. Each item below is recalled where it is used.

- **Quantum field theory**: the Feynman propagator and its `iε` (the
  quantum field theory book, §4.3); Wick's theorem, Feynman diagrams and
  symmetry factors (§5.2–5.3); φ⁴ theory on a single point (§5.4), which
  [Chapter 3](03-generating-functional.md) extends; covariant photon quantization (§8.3), which [Chapter 9](09-gauge-theories.md)
  replaces by ghosts and BRST; colour and the R-ratio (§9.4); power
  counting and dimensional regularization (§11.1–11.2); the running of `α`
  (§11.3.3); and Goldstone's theorem and the Higgs mechanism (§12.2–12.3).
- **Quantum mechanics**: the harmonic oscillator, its ladder operators and
  its zero-point energy (the quantum mechanics book, §5.1.2 and §5.1.3);
  the path integral of quantum mechanics, by slicing time (the advanced
  quantum mechanics book, §8.1), the imaginary-time path integral and its
  transfer matrix (§8.3.1 and §8.3.2), and ground states from long
  imaginary times (§8.3.3); and WKB tunnelling in a double well (§7.4.3),
  whose exponent the instanton of [Chapter 11](11-anomalies-instantons.md) reproduces.
- **Statistical mechanics**: the Boltzmann weight, the partition function
  and the free energy; the Ising model, its exact enumeration on small
  lattices (the computational-physics book, §10.1), Kramers–Wannier
  duality and Onsager's solution (§10.3.1 and §10.3.2), and Metropolis
  sampling with its autocorrelations (§10.2 and §10.4), which Chapters [7](07-critical-phenomena.md)
  and [12](12-lattice-field-theory.md) build on rather than repeat.
- **Group theory**: Lie algebras and their generators at the level of
  angular momentum, with SU(2) and the Pauli matrices; [Chapter 9](09-gauge-theories.md) builds
  SU(N) and its representations from there.
- **Mathematics**: Gaussian integrals in many dimensions; Fourier analysis
  on a lattice; contour integration; the Gamma and Beta functions; and the
  Bessel functions `I_n` and `K_ν`, defined where they first appear.
- **Python**: enough NumPy to build arrays, multiply matrices with `@` and
  find eigenvalues.

## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each one major
  idea, such as the effective action or the β function.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, each
  ending with its own **exercises**.
- Each section has a few unnumbered **topics**, one idea each, each with
  at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. Each
shows the output of the chapter's program in a shaded block that starts
with a header line such as `--- Example 6.3: title`, a verbatim copy of
what the program prints, checked whenever the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations,
computations with the module (find the one-loop Landau pole for
`λ₀ = 0.1`), predictions and conceptual questions. Every exercise has an
answer or a hint, collapsible on the web and printed in full in the PDF,
and its numbers are checked by the chapter's program.

Each chapter ends with **Further reading**. Works are cited in the text by
author and year, such as Wilson and Kogut (1974), and the lists are merged
into one numbered **Bibliography** at the end of the book. Two appendices
precede it: **Appendix A, Running the course**, on installing and running
the notebooks and checks, and **Appendix B, Code reference**, with every
function of `qfd.py`, its arguments, its units and the numbers to expect.

## How to use the code

The book teaches through the course's own code, in Python with NumPy and
SciPy. All of it is deterministic: random numbers come from seeded
generators, so every run reproduces the same digits.

### The module `qfd.py`

All of the course's code is one module, `qfd.py`. Its first block is a
**shared core** that the quantum courses of this series have in common:
physical constants (CODATA 2022, through `scipy.constants`), a
finite-difference toolkit for one-dimensional Hamiltonians, the Pauli
matrices, and helpers such as `dagger`, `commutator` and `kron`. One block
per chapter follows, from `gaussian_integral_closed` and the `Grassmann`
class in [Chapter 1](01-path-integrals.md) to `u1_metropolis`, `binning_errors` and
`wilson_doubler_masses` in [Chapter 12](12-lattice-field-theory.md).

Two functions of [Chapter 2](02-euclidean-lattice.md) show the style, and carry an idea that runs
through the book:

```python
def lattice_mass(mass, spacing):
    """Dimensionless lattice mass m̂ of the 1D (or zero-momentum) free lattice
    field: cosh m̂ = 1 + m²a²/2, i.e. m̂ = 2 arcsinh(ma/2). The correlator decays
    as e^{−m̂|n|} per site, so the measured (physical) mass is m̂/a ≠ m.
    Natural units: mass in inverse length, spacing in length. Vectorized."""
    return 2.0 * np.arcsinh(np.asarray(mass) * np.asarray(spacing) / 2.0)


def effective_mass(correlator, spacing=1.0):
    """m_eff(n) = ln(G(n)/G(n+1))/a: the mass read off a correlator, as lattice
    practitioners do. Returns an array one shorter than `correlator`."""
    g = np.asarray(correlator, dtype=float)
    return np.log(g[:-1] / g[1:]) / spacing
```

The first function is the physics: the `m` written in the action is not
the mass that comes out. The second is the measurement, which knows
nothing of the action, only the numbers a simulation produces. [Chapter 2](02-euclidean-lattice.md)
finds that the two agree, 0.98986585 at `m = 1` and `a = 0.5`, and that
the gap between `m̂/a` and `m` closes as `a²`. That gap, a bare parameter
tuned to keep a measured one fixed, is the seed of renormalization in
[Chapter 5](05-phi4-renormalization.md) and of the continuum limit in [Chapter 12](12-lattice-field-theory.md). Each docstring states
its units.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-path-integrals.ipynb` to `ch12-lattice-field-theory.ipynb`. The
notebooks draw the figures this book describes in words: one mode of the
Minkowski integral spiralling towards its value, the error of a divergent
series falling and then climbing, the coupling running to its Landau pole,
cobweb diagrams of the Migdal–Kadanoff map, the convex effective action
beside the classical double well, `α_s` falling with energy while QED's
`α` rises, and the topological charge freezing in a Monte Carlo history.
From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all twelve notebooks into out/
```

or `jupyter lab notebooks/` to work interactively. The notebooks are kept
without outputs; `make run` writes executed copies to `out/`.

### The theory checks

The theory companion quotes a few hundred numbers, including the answers
to its exercises, and one program, `theory_examples.py`, computes and
checks them through `qfd.py`, with NumPy and SciPy only:

```bash
make theory
```

It ends with its scorecard:

```text
=============================================
 theory scorecard: 257 / 257 checks passed
=============================================
```

### The chapter programs

Each chapter has its own program, `book/examples/chNN.py`, which computes
every worked example and checks every number the chapter states, including
the numerical answers to its exercises. The programs start the same way:

```python
import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd
```

Each worked example begins with a call such as `example("6.3", "…")`,
which prints the `--- Example 6.3: …` header; the program then prints the
numbers the example quotes and asserts each one, with
`CHECK(condition, message)` for a fact, such as the number of zero
eigenvalues of a Hessian, and `CHECK_CLOSE(got, want, tol, message)` for a
number, with an absolute tolerance when the expected value is at most one
in size and a relative one above. A failure goes to standard error and
makes the program exit with a nonzero status. The value checked against is
always **independent**: a closed form, a second method, an exact
enumeration or a measured value, never the function itself. From the
course directory:

```bash
make book-check          # every chapter
make book-check CH=6     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure.

**The principle.** *Every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date. The numbers were produced on x86-64
Linux with Python 3.11, NumPy 2.4 and SciPy 1.17, and are printed to at
most about eight significant digits, so that they do not depend on the
linear-algebra library underneath. Monte Carlo results are reproducible
digit for digit because each run is seeded, and are quoted with error bars
because a different seed would move them within those bars.

## Why every number is checked

A wrong calculation rarely announces itself: a symmetry factor of 2, a
pole written `1/ε` in one convention and `2/ε` in another, a β function
per `ln μ` or per `ln μ²`, or a fermion loop's sign each print a number
that looks reasonable. The book practises three habits against this.

**Check against something independent.** The Gaussian integral is checked
by summing the integrand on a grid; the lattice propagator is computed as
a matrix inverse and as a momentum sum, which share no code; the
zero-dimensional coefficients come from diagrams, exact series and fitted
quadratures, three routes that would fail differently; the two-loop `α_s`
is checked against the exact implicit solution of the two-loop equation.
Where no closed form exists, the check is a law the algorithm does not
enforce: the numerical Hessian of a symmetric potential knows nothing of
Goldstone's theorem, yet it has a zero eigenvalue in the broken direction,
and a Metropolis chain knows nothing of Bessel functions, yet its
plaquette lands on the exact value built from them.

**Check the scaling, not only the value.** One number can agree by luck; a
rate of convergence cannot.

- `(4 − d)` times the master integral approaches the residue `1/(8π²)`
  linearly as `d → 4`, and the cutoff and MS-bar bubbles at `Λ = 10`, 100
  and 1000 differ by an amount that settles to `−1/(16π²)` ([Chapter 4](04-loops-regularization.md)).
- When the coupling is halved, the difference between two schemes'
  predictions falls by 8.02, the factor an `O(λ³)` remainder should give
  ([Chapter 5](05-phi4-renormalization.md)).
- As the instanton action `S₀` grows from 4 to 12, the relative deviation
  of the exact splitting from the dilute-gas formula, times `S₀`, creeps
  from −1.27 towards `−71/72`, the coefficient of the next correction
  ([Chapter 11](11-anomalies-instantons.md)).
- As `β` grows from 1 to 256, `β(σ/g² − ½)` approaches ¼, the predicted
  `O(a²)` correction to the lattice string tension ([Chapter 12](12-lattice-field-theory.md)).

**Explain every discrepancy.** Each gap between a computed and an exact or
measured value is traced to its cause.

- The second-order `ε`-expansion gives `ν = 0.6265` for the
  three-dimensional Ising model, 0.6% below 0.6301, and `η = 0.0185`, half
  the true 0.0364 ([Chapter 7](07-critical-phenomena.md)). The series is asymptotic, and quantitative
  values need resummation.
- One-loop running gives `α_s(m_τ) = 0.279`, below the 0.31 to 0.33 that τ
  decays measure. The two-loop term of the β function is suppressed only
  by `β₁α_s/(4πβ₀)`, which is not small at `α_s ≈ 0.3`; with four loops
  the value is 0.319 ([Chapter 10](10-asymptotic-freedom.md)).
- The Monte Carlo plaquettes of compact U(1) differ from the exact ones by
  up to 1.3 standard errors, when the error is binned. The naive error,
  which ignores the correlation between successive sweeps, is smaller by
  about `√(2τ_int)`, and measured with it the `β = 4` point would sit more
  than two standard errors off ([Chapter 12](12-lattice-field-theory.md)).

The checks make sure that each explanation is tested by a number rather
than accepted because it sounds right.

## Notation and conventions

### Units

The book works in **natural units**, `ħ = c = 1`, which leave one unit, an
energy or its inverse, a length. Particle-physics numbers are in GeV, MeV
or eV as the text says: scales in GeV, `Λ_QCD` in MeV, the pion width in
eV. Model calculations are in units set by one scale, which the chapter
states: **lattice units**, `a = 1`, unless a spacing is shown; **units of
the mass**, `m = 1`, for the loops of Chapters [4](04-loops-regularization.md) and [5](05-phi4-renormalization.md), with `μ` and
momenta in the same unit; **Ising units**, `J = k_B = 1`, with the reduced
coupling `K = J/(k_BT)`; and `ħ = m = 1` for the double well of
[Chapter 11](11-anomalies-instantons.md).

Constants are CODATA 2022, through `scipy.constants`; `α = 1/137.035999`
is the one this book uses most. The QCD inputs of [Chapter 10](10-asymptotic-freedom.md) are
`α_s(M_Z) = 0.118` with `M_Z = 91.1876` GeV, and the flavour thresholds
`m_c(m_c) = 1.27` GeV and `m_b(m_b) = 4.18` GeV in the MS-bar scheme.

### Minkowski and Euclidean

The signature changes twice, and every chapter says which it uses.

| Chapters | Signature | Weight | Free propagator |
|---|---|---|---|
| 1 | Minkowski, `g = diag(+1, −1, −1, −1)`; its lattice example is Euclidean | `e^{iS}` | `i/(p² − m² + iε)` |
| 2–8, 12 | Euclidean, metric `δ_μν`, `x = (τ, 𝐱)` | `e^{−S_E}` | `1/(p² + m²)` |
| 9–11 | Minkowski again, except formulas marked Euclidean | `e^{iS}` | as in [Chapter 1](01-path-integrals.md) |

- **The Wick rotation** is `t = −iτ`. Under it `iS_M → −S_E`, with
  `S_E = ∫dᵈx [½∂_μφ∂_μφ + ½m²φ² + V(φ)]`, and Euclidean momenta have
  `p² = p₄² + |𝐩|² ≥ 0`, so the propagator has no poles on the integration
  contour.
- **Euclidean formulas in Chapters [9](09-gauge-theories.md)–[11](11-anomalies-instantons.md)** include the instanton, the
  topological charge, and Fujikawa's derivation of the anomaly.
- **Minkowski conventions** are those of the quantum field theory book:
  metric `(+, −, −, −)`, a positive frequency `e^{−ip·x}`, and every
  momentum integral carrying its `2π`s, as `∫d⁴k/(2π)⁴`.

### Regularization and renormalization

- **Dimensional regularization** continues the number of dimensions `d`.
  [Chapter 4](04-loops-regularization.md) writes `d = 4 − 2ε`, so that a logarithmic divergence becomes
  a pole `1/ε`, and rescales the coupling as `λ → λμ^{2ε}`. From [Chapter 5](05-phi4-renormalization.md)
  on, the book follows Peskin and Schroeder (1995) in writing `d = 4 − ε`,
  so the same pole reads `2/ε` and the coupling carries `μ^ε`, except
  [Chapter 8](08-effective-potential.md), which keeps [Chapter 4](04-loops-regularization.md)'s `d = 4 − 2ε` for its one-loop
  potentials. The quantum
  field theory book, §11.2.2, uses `d = 4 − ε` too. The `ε` of the
  Wilson–Fisher expansion in Chapters [6](06-renormalization-group.md) and [7](07-critical-phenomena.md) is the same `ε = 4 − d`.
- **Schemes.** MS removes the pole alone; **MS-bar** removes
  `pole − γ_E + ln 4π` in the combination that appears, where
  `γ_E = 0.5772…` is Euler's constant; a **momentum-subtraction** (MOM)
  scheme fixes a vertex at a stated Euclidean momentum. MS-bar is the
  default.
- **The φ⁴ coupling** is `λφ⁴/4!` unless stated, so the tree-level
  four-point vertex is `−λ` and the one-loop β function is
  `β(λ) = μ dλ/dμ = 3λ²/(16π²)`. For `N` fields with `(λ/4!)(φ·φ)²` the
  coefficient becomes `(N + 8)/(3·16π²)`.
- **RG time** is `t = ln(μ/μ₀)`. For φ⁴ theory the β function is per
  `ln μ`; for QCD it is per `ln μ²`, as
  `μ² dα_s/dμ² = −β₀α_s²/(4π) − β₁α_s³/(4π)² − …`, with
  `β₀ = 11 − 2n_f/3`; the module writes it for `a = α_s/(4π)` as
  `da/d ln μ² = −β₀a² − β₁a³ − β₂a⁴ − β₃a⁵`. A factor of 2 separates the
  two conventions, and the book states which it uses wherever a β
  coefficient appears.

### Gauge theories

- **Generators** of SU(N) in the fundamental representation are Hermitian,
  normalized as `Tr(TᵃTᵇ) = ½δᵃᵇ`, with `[Tᵃ, Tᵇ] = i f^{abc}Tᶜ`; for
  SU(3), `Tᵃ = λᵃ/2` with the Gell-Mann matrices `λᵃ`. Adjoint generators
  are `(T_Aᵃ)_bc = −i f^{abc}`.
- **The covariant derivative** is `D_μ = ∂_μ − igAᵃ_μTᵃ`, and the field
  strength `Fᵃ_μν = ∂_μAᵃ_ν − ∂_νAᵃ_μ + g f^{abc}Aᵇ_μAᶜ_ν`. The quantum
  field theory book writes QED's derivative as `∂_μ + ieA_μ` with the
  electron's charge `e < 0`, which is `∂_μ − i|e|A_μ`: this book's form
  with `g = |e|` and the generator 1.
- **Casimirs** are `C_F = (N² − 1)/(2N)`, `C_A = N` and `T_F = ½`, and
  `α_s = g²/(4π)`.
- **Gauge fixing** is the Lorenz gauge with parameter `ξ`, `ξ = 1` being
  Feynman gauge; ghosts are `c` and `c̄`.
- **Anomalies** use `ε^{0123} = +1` and `F̃^{μν} = ½ε^{μνρσ}F_ρσ`, the
  convention of the quantum field theory book; the opposite convention
  flips the sign with which the anomaly is written in terms of `FF̃`; the
  `E·B` form is the same in both. Hypercharge is defined by `Q = T₃ + Y`.
- **The lattice gauge coupling** is `β = 2N/g²` for SU(N) in four
  dimensions and `β = 1/(g²a²)` for U(1) in two.

### Overloaded letters

Field theory and statistical mechanics together have more quantities than
letters, and the book reuses several, always saying which is meant.

- `β` is the β function, the inverse temperature `1/T`, the critical
  exponent of the magnetization, the lattice gauge coupling, or the ratio
  `√(1 + 4m²/p²)` in the bubble integral of [Chapter 4](04-loops-regularization.md).
- `ε` is the small number of the `iε` prescription, the dimensional
  regulator, the expansion parameter `4 − d` of Wilson and Fisher, or the
  Levi-Civita symbol `ε^{μνρσ}`.
- `λ` is the φ⁴ coupling, an eigenvalue of a transfer matrix or a Hessian,
  the coupling of the double well, or a Gell-Mann matrix `λᵃ`.
- `γ` is an anomalous dimension `γ(λ)` or `γ_m`, the susceptibility
  exponent, Euler's constant `γ_E`, or a Dirac matrix `γ^μ`, `γ⁵`.
- `α` is the fine-structure constant, the strong coupling `α_s`, the heat
  capacity exponent, or a gauge parameter `αᵃ(x)`.
- `t` is time, RG time, or the reduced temperature; `m` is a mass or the
  magnetization; `a` is the lattice spacing, the double well's minimum, or
  `α_s/(4π)`.
- `N` is the number of components in O(N), the N of SU(N), a number of
  sites or samples, or the "volume" of a zero-dimensional model.

### Code conventions

The excerpts in the book are short, real extracts of `qfd.py` or of a
chapter program, never pseudocode. Lattice fields are NumPy arrays with
one axis per dimension and periodic boundaries unless stated. Arrays are
indexed from 0, while the mathematics often counts from 1, so `f[0, 1, 2]`
is `f^{123}`. Eigenvalues come out ascending, with eigenvectors as
columns. Exact rational results, the zero-dimensional series coefficients
and the anomaly sums of a Standard Model generation, are returned as
Python `Fraction`s, so that `−5/12` is checked exactly rather than to a
tolerance. Every Monte Carlo routine takes a seed for
`np.random.default_rng`.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 6.3 or Exercise 10.2. The literature is cited by
author and year and collected in the Bibliography. Four sister books in
the same series are cited in plain text, as in "the quantum field theory
book, §5.4": the quantum field theory book, the advanced quantum mechanics
book, the quantum mechanics book and the computational-physics book.

The quantum field theory book derived its Feynman rules from operators,
computed its first loops in QED, and left the path integral, the
systematic theory of renormalization, the renormalization group and
non-Abelian gauge theories for a second course. This book begins there,
with the integral that holds all of them: the sum over every history of a
field.

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
  Theory*, Addison-Wesley, 1995.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed.,
  Oxford University Press, 2002.
- K. G. Wilson and J. Kogut, *The renormalization group and the ε
  expansion*, Physics Reports, 1974.
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- J. Cardy, *Scaling and Renormalization in Statistical Physics*,
  Cambridge University Press, 1996.
- M. Kardar, *Statistical Physics of Fields*, Cambridge University Press,
  2007.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge
  University Press, 1994.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton
  University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. II, Cambridge
  University Press, 1996.
