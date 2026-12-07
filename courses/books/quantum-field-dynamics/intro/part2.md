## How this book teaches

The book grows out of a course, *Quantum Field Dynamics: Path Integrals,
Renormalization and the Renormalization Group*, built around one Python
module, `qfd.py`, and twelve notebooks. Its theory companion states each
chapter's results tersely, for an expert, with four exercises per
chapter. This book keeps every result, number and exercise of that
companion and derives the steps it skips. Three choices shape it.

**Compute first where everything can be checked exactly.** A path
integral over a field has infinitely many variables. Each chapter starts
from a version small enough to solve exactly and rich enough to show the
general statement at work, and only then states the continuum result. A
three-dimensional Gaussian integral is summed on a grid of 61³ points; an
8 × 8 lattice of field values is the same integral with 64 variables;
Grassmann numbers are an explicit algebra, so the fermion determinant is
computed, not asserted (Chapter 1). Field theory on a single point keeps
every Feynman diagram of φ⁴ theory with its symmetry factor (Chapter 3).
A "gauge theory" of two variables shows the Gribov problem in a few lines
(Chapter 9). The 4 × 4 Ising model has 65,536 states, few enough to
enumerate, and compact U(1) gauge theory in two dimensions is solvable
with Bessel functions, so both can referee a Monte Carlo simulation
(Chapter 12).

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

The subject is abstract, so the book explains each idea more than one
way. It draws on analogies such as these:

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
- asymptotic freedom as anti-screening: a quark's colour is spread
  through a cloud of virtual gluons, so a probe inside the cloud sees
  less of it, the opposite of a dielectric;
- an anomaly as a symmetry lost in the measure: the action is symmetric,
  the integration over fermion fields is not;
- an instanton as classical motion in the upside-down potential, where
  the barrier has become a valley and the particle rolls from one
  hilltop to the other;
- the lattice as a crystal of spacetime, whose Brillouin zone is the
  momentum cutoff.

The book also compares, as in a cutoff against dimensional
regularization, mean field against Onsager, or φ⁴ theory's Landau pole
in the ultraviolet against QCD's in the infrared, and it calls back. The Gaussian integral of Chapter 1 returns as
the one-loop effective action in Chapters 3 and 8 and as the ghost
determinant in Chapter 9; the transfer matrix of Chapter 2 returns in the
Ising chain of Chapter 7 and the 4 × 4 Ising model of Chapter 12; and
the power counting of Chapter 4, read from the other end, is the
classification of couplings as relevant or irrelevant in Chapter 6.

## The thread through the twelve chapters

Read in order, the chapters tell one story in five parts.

**Part I, the functional integral** (Chapters 1–3), builds the tool: the
path integral for bosons and fermions, exact when Gaussian; its rotation
into the partition function of a lattice system; and its expansion into
Feynman diagrams, the connected functions `W = ln Z` and the effective
action `Γ`.

**Part II, renormalization** (Chapters 4–6), meets the loops. Power
counting says which diagrams diverge, regulators tame them, counterterms
absorb what is left, and the renormalization group integrates the flow
between bare and renormalized couplings.

**Part III, scale and the vacuum** (Chapters 7–8), applies the flow to
two old questions: why critical exponents are universal, and what the
vacuum is once fluctuations are included.

**Part IV, gauge fields** (Chapters 9–10), quantizes non-Abelian gauge
theories with ghosts and BRST symmetry, and runs the strong coupling, the
opposite way from QED's.

**Part V, beyond perturbation theory** (Chapters 11–12), turns to what no
order of the coupling expansion sees: anomalies, instantons, topological
charge, and a lattice simulation that computes without expanding.

Four ideas run under all five parts.

- **The Gaussian integral is everywhere**: the free propagator as `A⁻¹`
  and Wick's theorem (Chapter 1), the lattice correlator and partition
  function (Chapter 2), the one-loop effective action `½ Tr ln S''`
  (Chapters 3 and 8), the master integral of dimensional regularization
  (Chapter 4), and, with Grassmann variables, the ghost determinant
  (Chapter 9).
- **Quantum is statistical in imaginary time.** The dictionary of
  Chapter 2, mass gap for inverse correlation length and `ħ` for `k_BT`,
  carries the Ising model into φ⁴ theory (Chapter 7), tunnelling into an
  instanton (Chapter 11), and QCD onto a lattice (Chapter 12).
- **Dimensions decide, and scales flow.** The mass dimension of a
  coupling, `[g] = d − n(d − 2)/2` for `φⁿ`, decides whether a theory is
  renormalizable (Chapter 4), whether a coupling grows or fades under the
  flow (Chapter 6), and the dimension at which mean field becomes exact
  (Chapter 7). The running of φ⁴'s coupling, Ising decimation and the
  running of `α_s` (Chapters 5, 7 and 10) are one idea: a theory seen at
  a coarser scale is the same kind of theory with different couplings.
- **What perturbation theory cannot see.** The factorial growth of
  diagram counts (Chapter 3), the scale `Λ = μ e^{−8π²/(β₀g²)}` that no
  order in `g` reaches (Chapter 10), and the tunnelling splitting
  `∝ e^{−S₀}` (Chapter 11) are terms of the form `e^{−c/coupling}`, found
  only by methods that do not expand in the coupling.

