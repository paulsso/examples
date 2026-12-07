# Introduction

A first course in quantum field theory ends with a working machine:
fields quantized as oscillators, Feynman rules read off a Lagrangian,
cross sections in nanobarns, and a first look at loops. It also ends with
questions the machine raises and does not answer. Why does a coupling
constant depend on the energy at which it is measured? Why do the
infinities of loop integrals drop out of every prediction, and why can
only some theories be rescued that way? Why does a magnet at its Curie
point share its exponents with a fluid at its critical point, when the
two have nothing microscopic in common? Why does the strong force weaken
at short distances, when the electric charge does the opposite? Why does
the neutral pion decay into two photons at a rate that counts the colours
of quarks? Why does a series in a small coupling diverge, and what does
it miss? This book answers them in twelve chapters, with every number
checked by a program.

The book is a second course in quantum field theory, for a graduate
student who has finished a first one at the level of this series'
quantum field theory book: canonical quantization, Feynman rules,
tree-level quantum electrodynamics (QED) and the idea of loops. Some
statistical mechanics helps, and the book teaches what it needs. By the
end you will be able to write a correlation function as a path integral
and evaluate the Gaussian ones exactly; to rotate a field theory into
imaginary time and read it as statistical mechanics; to build the
effective action and expand it in loops; to regularize a loop with a
cutoff or in `d` dimensions and renormalize φ⁴ theory; to run a coupling
and compute critical exponents from a fixed point; to find the true
vacuum from the effective potential; to quantize a non-Abelian gauge
theory with ghosts and run the strong coupling from the Z mass to the τ;
to say why anomalies and instantons escape perturbation theory and yet
decide real numbers; and to simulate a field theory on a lattice with an
honest error bar. You will also be able to check each of these with a
few lines of NumPy, and to say how far to trust what comes out.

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
  Chapters 1 and 3 read `Z` this way: Gaussian integrals give
  Wick's theorem with no operators in sight, and derivatives of `Z` give
  every Feynman diagram.
- **As a partition function.** Rotate time to the imaginary axis,
  `t = −iτ`, and the oscillating weight `e^{iS}` becomes a damped one,
  `e^{−S_E}`, the Boltzmann weight of a classical statistical system. A
  particle's mass becomes an inverse correlation length, and the vacuum a
  ground state. Chapters 2, 7 and 12 read `Z` this way, and the Ising
  model becomes a lattice version of φ⁴ theory.
- **As a flow of couplings with scale.** Integrate out the shortest
  wavelengths of the field, and the couplings of what remains change.
  Repeat, and they flow; where they stop, at a fixed point, the theory
  looks the same at every scale. Chapters 4 to 6 and 10 read `Z` this
  way, and it explains why couplings run and why the long-distance world
  needs so few parameters.

One analogy helps with all three. The moment-generating function
`⟨e^{Jx}⟩` of a random variable holds every moment `⟨xⁿ⟩` as a
derivative at `J = 0`, and its logarithm holds the cumulants, the parts
of each moment that do not factor into smaller ones. `Z[J]` is this for a
field, and `W = ln Z` gives the connected correlators. The **effective
action** `Γ`, the Legendre transform of `W`, swaps the "source knob" for
a "field knob", as thermodynamics swaps pressure for volume, and the
vacuum becomes the minimum of `Γ`, as equilibrium is the minimum of a
free energy.

A comparison shows how the view changes from the first course. Each row
is derived in the chapter named.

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
coupling at another, and a large logarithm is not a small correction.
And some effects are invisible at every order of perturbation theory: a
function like `e^{−1/λ}` has a Taylor series at `λ = 0` whose every
coefficient vanishes.

## Why it matters

**Particle physics.** Every precision test of the Standard Model uses a
renormalized coupling at a stated scale. The strong coupling,
`α_s(M_Z) = 0.118` at the Z mass, runs at four loops to 0.319 at the τ
mass, where the τ's hadronic decays measure 0.31 to 0.33; Chapter 10
shows that one loop is not enough at that level, and why the strong
force weakens at short distances: the gluons carry colour themselves,
antiscreen it, and win as long as there are fewer than 16.5 quark
flavours. The neutral pion's two-photon width, 7.78 eV with three colours
against a measured 7.80 ± 0.12 eV, is entirely an anomaly, and with one
colour it would be nine times smaller (Chapter 11). The anomalies of
gauge currents must cancel within each generation, and they do only if
quarks come in three colours.

**Critical phenomena.** Near a continuous phase transition the
correlation length grows without bound, and thermodynamic quantities
follow power laws whose exponents are shared by systems with nothing
microscopic in common: a uniaxial magnet and a liquid at its critical
point have the exponents of the three-dimensional Ising model. Different
metals boil alike because the details in which they differ are
*irrelevant* couplings that the flow washes out. Chapter 7 computes the
correlation-length exponent `ν` from Wilson and Fisher's expansion in
`ε = 4 − d`, 0.583 at first order and 0.627 at second, against the
three-dimensional value 0.630, and shows mean field placing the
two-dimensional critical temperature 76% too high.

**Computation.** QCD at the scale of hadrons is strongly coupled, and its
numbers come from Monte Carlo simulations on a spacetime lattice, a
regulator that keeps gauge invariance exact and needs no expansion in
the coupling. Chapter 12 builds the method on two exactly solvable
models, compact U(1) gauge theory in two dimensions and the 4 × 4 Ising
model, so that every Monte Carlo number meets an exact one, and shows
why the error bar of a correlated chain is larger than the naive one.

**Understanding.** What is a quantum field theory, if its parameters
depend on how it is regularized? The book's answer is Wilson's. A theory
is defined with some short-distance cutoff, and what is seen at long
distances depends on the cutoff only through a few *relevant* and
*marginal* couplings, because every other coupling dies away as a power
of the energy over the cutoff. Renormalizable theories are what is left
of any short-distance theory at long distances. This is why the Standard
Model can be predictive without being final, and why Fermi's theory of
the weak interaction, whose coupling has mass dimension −2, had to give
way to new physics below `G_F^{−1/2} = 292.81 GeV`.

