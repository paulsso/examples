
## A roadmap

One paragraph per chapter follows, with the result each builds to. The
numbers are printed and checked by the course's programs, and the chapter
named derives each one.

**Chapter 1, Why Fields: Relativity, Causality and Natural Units.**
Natural units set `ħ = c = 1` and leave one unit, energy; two constants,
`ħc = 197.327 MeV fm` and `1 GeV⁻² = 0.3894 mb`, carry every result back to
the laboratory. A mass is a length, the reduced Compton wavelength
`ƛ = 1/m`: 386.159 fm for the electron, 1.414 fm for the charged pion,
the range of the nuclear force. Lorentz transformations are the matrices
with `Λᵀ g Λ = g`. Collinear rapidities add, so boosts with `v = 0.6` and
`0.8`, rapidities `ln 2` and `ln 3`, compose to `v = tanh ln 6 = 35/37`;
boosts along different axes leave a Thomas–Wigner rotation, 18.92° for the
same two speeds at right angles. Then the failure: the amplitude of a
particle with `H = √(p² + m²)` outside its light cone is
`i m² t K₂(ms)/(2π²s²)`, with `s = √(r² − t²)`. A numerical momentum
integral, regulated and extrapolated, confirms the formula, and ten
Compton wavelengths out the amplitude is `1.2 × 10⁻⁸`: tiny, but on the
wrong side of a boundary that should be sharp.

**Chapter 2, Classical Field Theory and Noether's Theorem.** A field has a
Lagrangian density, and the Euler–Lagrange equation of
`ℒ = ½∂_μφ∂^μφ − ½m²φ²` is the Klein–Gordon equation. A chain of masses
joined by springs and tied to their rest positions becomes this field as
its spacing `a` shrinks, with the lattice dispersion
`ω² = m² + (2/a)² sin²(ka/2)`; the relative error of one mode falls by a
factor 3.989 when `a` is halved, as the leading term `−k⁴a²/(24ω²)`
predicts. Noether's theorem turns each continuous symmetry into a
conserved current. A complex φ⁴ field evolved with the leapfrog integrator
keeps its U(1) charge, `Q = 7.926655 = 2ω₀√π`, to 13 digits, because the
discrete map has the symmetry exactly, while its energy wobbles by
`1.5 × 10⁻⁴` without drifting, because time translation by less than a
step is not a symmetry of the map. The warning is about the
energy–momentum tensor: for the Maxwell field the canonical recipe gives a
tensor that is not symmetric, changes under gauge transformations and puts
zero energy density in a field whose energy density is 1. Belinfante's
improvement repairs all three.

**Chapter 3, Canonical Quantization of the Free Scalar Field.** Each
momentum mode of the free field is an oscillator of frequency
`E_p = √(p² + m²)`, and imposing `[φ(x), π(y)] = iδ³(x − y)` is the same as
`[a_p, a_q†] = (2π)³δ³(p − q)`. The quanta are bosons, the states fill a
Fock space with any number of particles, and three coupled oscillators
written in 1728 Fock states have exactly the spectrum `E₀ + Σn_kω_k`, with
`E₀ = 2.013670`. The vacuum energy, `½E_p` per mode, is infinite. Normal
ordering removes it, but its change with the boundary conditions cannot be
removed: between two points a distance `L` apart a massless field has the
Casimir energy `−π/(24L)`. A lattice regulator and an exponential cutoff
disagree about every divergent term, yet their finite parts converge to
the same `−π/24 = −0.1309`, reached as −0.1308999 and −0.1308996; zeta
regularization gets it in one line from `ζ(−1) = −1/12`. At 1 μm the
energy is −0.02583 eV, almost exactly `k_BT` at room temperature.

**Chapter 4, Causality, Propagators and the Feynman iε.** The vacuum
correlator `D(x − y) = ⟨0|φ(x)φ(y)|0⟩` is `m K₁(mr)/(4π²r)` at equal
times, the massless `1/(4π²r²)` at short distance and an exponential tail
beyond one Compton wavelength. The commutator is `D(x − y) − D(y − x)`, and
at spacelike separation a Lorentz transformation exchanges the two terms,
so it vanishes. At the spacelike point `(t, r) = (1, 2)` the regulated
commutator shrinks linearly with `ε` to zero while `D` itself is
`2.93 × 10⁻³`; at the timelike point `(2, 1)` it converges to
`i J₁(√3)/(4π√3) = 0.02662 i`. The vacuum is correlated across spacelike
distances, but no signal can use the correlation. Green's functions need a
rule for passing the poles at `p⁰ = ±E_p`. Each rule is a boundary
condition, and the Feynman `p² − m² + iε` sends positive frequencies
forward in time and negative frequencies backward, which Feynman read as
antiparticles moving forward. One mode, integrated along the real axis,
reproduces the Feynman, retarded and advanced forms to `10⁻⁹`.

**Chapter 5, Interacting Fields, Wick's Theorem and Feynman Diagrams.**
In the interaction picture the fields are free and the interaction sits in
a time-ordered exponential. Wick's theorem reduces every term to products
of Feynman propagators, one per pair of contracted fields, and each
pattern of pairings is a Feynman diagram weighted by `1/S`, with a symmetry
factor `S` such as 8 for the figure-eight bubble, 2 for the tadpole and 6
for the sunset. The module enumerates all 945 contractions of two external
fields with two φ⁴ vertices and sorts them into seven diagrams, confirming
every hand-derived factor. In zero dimensions the diagrams can be summed:
the coefficients `1, −1/8, 35/384, −385/3072, …` of `Z(λ)` count diagrams
and grow factorially, so the series diverges for every `λ`. At `λ = 0.1`
the error of the partial sums falls for 15 orders to `2.18 × 10⁻⁸` and
then climbs; at `λ = 1` the best the series can do is its first-order
term, 4.8% off. Perturbation theory is an asymptotic expansion.

**Chapter 6, Scattering: The S-Matrix, LSZ and Cross Sections.** The
S-matrix connects free in-states to free out-states, and the LSZ formula
extracts its elements from the poles of the correlation functions: the
invariant amplitude `M` is the sum of amputated, connected diagrams. Rates
follow from `|M|²` and Lorentz-invariant phase space. For two bodies,
`∫dΠ₂ = |p*|/(4π√s)`, which a Monte Carlo integration of the full
six-dimensional phase space reproduces in two frames within its 0.4%
statistical error. The Mandelstam variables obey `s + t + u = Σm_i²`. At
tree level φ⁴ scattering is isotropic, `σ = λ²/(32πs)`, which is 38.73 nb
at `√s = 10 GeV` for `λ = 1`. Without the factor ½ for identical final
particles it would be 77.46 nb, twice too large.

**Chapter 7, The Dirac Field.** The commutators `S^{μν} = (i/4)[γ^μ, γ^ν]`
represent the Lorentz group on spinors; a boost is not unitary, with
`S†S − 1` of size `sinh η = 0.7586` at `η = 0.7`, and a rotation by `2π`
gives `S = −1`. Plane-wave spinors with `ūu = 2m` give the completeness
relations `Σ u ū = p̸ + m` and `Σ v v̄ = p̸ − m`, and the trace theorems,
checked over all 596 index combinations, turn every spin sum of QED into
algebra. The decisive step is quantization. With commutators the
Hamiltonian contains `−E_p b†b` and has no lower bound; with
anticommutators it is positive and the Pauli principle `(b†)² = 0` comes
for free. A six-mode Dirac field in one space dimension, quantized as
fermions in a 64-dimensional Fock space, has the filled Dirac sea as its
ground state, `E₀ = −2.1059691`, and costs `m` to excite, while bosons in
the same modes would sink without limit.

**Chapter 8, The Electromagnetic Field and Photons.** Of the four
components of `A_μ`, one has no conjugate momentum and one is pure gauge,
leaving two polarizations. Coulomb gauge keeps only those, at the price of
hidden Lorentz covariance. Covariant quantization keeps all four and finds
a state of norm −1, which the Gupta–Bleuler condition excludes: in the
physical subspace the norms are `0, 1, 1`. The Ward identity `k_μM^μ = 0`
justifies replacing the polarization sum by `−g_{μν}`; for a random
conserved amplitude both sums give 10.191900, and when the identity is
violated the replacement gives 12.087557. Minimal coupling then gives the
Lagrangian of QED. The zero-point energy between conducting plates is
`−π²/(720a³)` per area; a regulated mode sum reaches it with an error
falling as `δ²`, and Richardson extrapolation recovers `−π²/720` to
`2 × 10⁻⁸`. In SI units the pressure is 1.30 mPa at 1 μm and 13.0 Pa at
100 nm.

**Chapter 9, Quantum Electrodynamics at Tree Level.** The Feynman rules of
QED follow from Wick's theorem. The amplitude for `e⁺e⁻ → μ⁺μ⁻` is one
photon in the s channel; sixteen explicit spinor amplitudes, two numerical
traces and the dot-product formula agree to 12 digits from just above
threshold to 20 GeV. Neglecting masses, `dσ/dΩ = α²(1 + cos²θ)/(4s)`, the
angular shape a consequence of helicity conservation, and
`σ = 4πα²/(3s) = 86.85 nb/s[GeV²]`, 0.2171 nb at `√s = 20 GeV`. Near
threshold the factor `β(3 − β²)/2` suppresses the rate. Replacing the muon
by quarks gives `R = N_c Σ Q_q²`: 2 with u, d and s, 10/3 with c and 11/3
with b, against 2/3, 10/9 and 11/9 without colour, a factor 3 below the
measured plateaus.

**Chapter 10, More QED Processes: Compton, Mott and Bhabha.** A 662 keV
photon scattered through 90° leaves with 288.39 keV, a wavelength shift of
`h/(m_ec) = 2.426 pm`. The two Compton diagrams give the Klein–Nishina
formula, checked against sixteen amplitudes built from explicit spinors
and transverse polarizations, with no `−g_{μν}` shortcut. At low energy it
is Thomson's `σ_T = 0.66525 b`; at 1 MeV the cross section is already only
0.317 `σ_T`, because the electron recoils. Mott scattering adds the
electron's spin to Rutherford's formula and kills backscattering as
`β → 1`. Bhabha scattering has two diagrams with a relative minus sign from
Fermi statistics; at `√s = 10 GeV` and `cos θ = 0.5` the spin-averaged
`|M|²/e⁴` is `50 + 1.25 − 9 = 42.25`, and the wrong sign gives a cross
section 43% too large. The t-channel term is the muon-pair result with
`s ↔ t`: crossing symmetry.

**Chapter 11, Radiative Corrections: Loops, Regularization and Running α.**
Power counting leaves QED with only three divergent functions that no
symmetry tames: the electron self-energy, the vacuum polarization and the
vertex. A
momentum cutoff and dimensional regularization give the same coefficient
of the logarithm, `1/16π²`, and different constants, and only the cutoff
breaks gauge invariance. Vacuum polarization, after the charge absorbs its
divergent constant, makes `α` run: the electron loop alone takes `1/α`
from 137.036 to 134.647 at the Z mass, and the three leptons to 132.730.
The measured `1/α(M_Z) ≈ 128.9` needs a hadronic contribution of 0.028,
which no perturbative quark loop can supply, since the answer depends on
quark masses that confinement leaves undefined; it comes from measured
cross sections through a dispersion relation. The vertex correction gives
Schwinger's `a_e = α/2π = 0.0011614`, and the known coefficients through
four loops, with the muon and tau loops, bring theory within 1.8 parts
per billion of the measured value.

**Chapter 12, Symmetry Breaking: Goldstone Bosons and the Higgs
Mechanism.** When the ground state is less symmetric than the Lagrangian,
each broken generator leaves a massless boson. The module minimizes an
O(N) Mexican-hat potential from a random start and diagonalizes its
numerical Hessian, knowing nothing of the theorem, and finds `N − 1` zero
modes and one of mass squared `2μ²` for every `N`. In a gauge theory the
Goldstone bosons are eaten: the Abelian Higgs model gives the photon a mass
`ev` and a third polarization. In the electroweak theory, `G_F` fixes
`v = 246.22 GeV`, and with `α(M_Z)` and `M_Z` as inputs the 4 × 4 mass
matrix of the gauge fields has one massless state, the photon, and gives
`m_W = 79.96 GeV`, 0.52% below the measured 80.377 GeV. With the
low-energy `α` it would be 0.70% high, so the running of Chapter 11 is the
largest single correction.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses from earlier
chapters; parentheses mark a light dependence, one section or one
comparison. Every chapter uses the natural units of Chapter 1.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Why fields | (none) | 2, 4, (3) |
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

Chapters 1–4 are a chain, each building on the one before. From Chapter 5
the book has two strands that meet in Chapter 9: the interacting scalar
theory of Chapters 5 and 6, which supplies diagrams and cross sections,
and the free Dirac and photon fields of Chapters 7 and 8, which supply
spinors, polarizations and the Ward identity. Chapters 10 and 11 build on
Chapter 9. Chapter 12 stands almost apart: it needs the Lagrangian and
Noether's theorem of Chapter 2 and the gauge field of Chapter 8, and it
uses the running `α` of Chapter 11 only to compare the W mass with
experiment.

Some reading paths follow.

- **The core**: Chapters 1–6, the scalar field from natural units to cross
  sections in nanobarns. Every later chapter rests on these.
- **The shortest route to QED**: 1, 3, 4, 5, 6, 7, 8, 9, taking from
  Chapter 2 only the Lagrangian, the Euler–Lagrange equation and the
  Noether current of a complex scalar, then Chapters 10 and 11.
- **Fields and symmetry**: 2, 3, 7, 8, 12, the canonical structure of the
  free fields with Noether's theorem, the Ward identity and spontaneous
  breaking, for a reader who wants the conceptual side first.
- **For condensed-matter readers**: 2, 3, 4, 5, 8, 12, with the lattice and
  its phonons, correlations, diagrams, Casimir forces and the Goldstone
  and Meissner physics of broken symmetries.
- **Precision QED**: 6, 7, 8, 9, 10, 11, from cross sections to `g − 2`,
  for a reader who already knows the scalar field.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project. A shorter course can take Chapters 1–9, which end with a
complete tree-level calculation compared with data, and leave Chapters
10–12 for reading.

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
  equation and the sign problem of its current (the advanced quantum
  mechanics book, §12.1.2); the Dirac equation, its free solutions and its
  spin (§12.2); the Klein paradox and the step from wave equation to field
  (§12.4.1 and §12.4.3); the interaction picture and the Dyson series
  (§4.1); the golden rule (§4.3.1); and scattering amplitudes, cross
  sections and the Born approximation (§6.1–6.2); and symmetries with
  their Hermitian generators and Noether's theorem in quantum mechanics
  (§2.1.2 and §2.2.1), the particle versions of Chapters 2 and 12. The book
  recalls each where it is used.
- **Special relativity**: four-vectors, the invariant interval, Lorentz
  transformations as matrices, rapidity, and `E² = p² + m²`.
- **Classical mechanics**: the Lagrangian and the action, the
  Euler–Lagrange equations, the Hamiltonian as a Legendre transform, and
  conservation laws from symmetries for systems of particles.
- **Electromagnetism**: Maxwell's equations, the scalar and vector
  potentials and gauge transformations, and the energy density and
  Poynting vector of a field.
- **Mathematics**: Fourier transforms in three and four dimensions and
  the Dirac delta; Gaussian integrals; contour integration and residues,
  which decide the propagators of Chapter 4; and the Gamma function and
  the modified Bessel functions `K_ν`, defined where they first appear.
- **Python**: functions, loops, and enough NumPy to build arrays and
  multiply matrices with `@`.

The numerical methods, Gauss–Legendre quadrature, Monte Carlo integration,
exact diagonalization, the leapfrog integrator, root finding and
Richardson extrapolation, are introduced where they are needed. For more
depth the computational-physics book treats normal modes and the
dispersion relation of a chain (Chapter~4, above all §4.3), symplectic
integrators and shadow Hamiltonians (§3.3 and §3.4), and the Ising model
whose discrete symmetry breaking is the `N = 1` case of Chapter 12
(Chapter~10).
