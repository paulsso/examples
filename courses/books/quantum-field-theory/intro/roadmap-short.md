## A roadmap

One paragraph per chapter follows, with the result each builds to. The
numbers are printed and checked by the course's programs, and the chapter
named derives each one.

**{{C1}}, Why Fields: Relativity, Causality and Natural Units.** Natural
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

**{{C2}}, Classical Field Theory and Noether's Theorem.** The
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

**{{C3}}, Canonical Quantization of the Free Scalar Field.** Each mode of
the free field is an oscillator of frequency `E_p = √(p² + m²)`, and
`[φ(x), π(y)] = iδ³(x − y)` is the same as `[a_p, a_q†] = (2π)³δ³(p − q)`.
The quanta are bosons in a Fock space of any number of particles, and
three coupled oscillators written in 1728 Fock states have exactly the
spectrum `E₀ + Σn_kω_k`. The vacuum energy, `½E_p` per mode, is infinite,
but its change with the boundary is not: a massless field between two
points a distance `L` apart has the Casimir energy `−π/(24L)`. A lattice
and an exponential cutoff disagree about every divergent term, yet their
finite parts converge to the same `−π/24`, as −0.1308999 and −0.1308996,
and zeta regularization gets it from `ζ(−1) = −1/12`. At 1 μm the energy
is −0.02583 eV, almost exactly `k_BT` at room temperature.

**{{C4}}, Causality, Propagators and the Feynman iε.** The vacuum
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

**{{C5}}, Interacting Fields, Wick's Theorem and Feynman Diagrams.** In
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

**{{C6}}, Scattering: The S-Matrix, LSZ and Cross Sections.** The LSZ
formula extracts the S-matrix from the poles of the correlation functions:
the invariant amplitude `M` is the sum of amputated, connected diagrams.
Rates follow from `|M|²` and Lorentz-invariant phase space; for two bodies
`∫dΠ₂ = |p*|/(4π√s)`, which a Monte Carlo integration over the full
six-dimensional phase space reproduces in two frames within its 0.4%
error. The Mandelstam variables obey `s + t + u = Σm_i²`. Tree-level φ⁴
scattering gives `σ = λ²/(32πs)`, 38.73 nb at `√s = 10 GeV` for `λ = 1`;
without the factor ½ for identical final particles it would be twice that.

**{{C7}}, The Dirac Field.** The matrices `S^{μν} = (i/4)[γ^μ, γ^ν]`
represent the Lorentz group on spinors; a boost is not unitary, and a
rotation by `2π` gives `S = −1`. Spinors with `ūu = 2m` give the spin sums
`Σ uū = p̸ + m` and `Σ vv̄ = p̸ − m`, and the trace theorems, checked over
all 596 index combinations, turn every spin sum of QED into algebra. With
commutators the Hamiltonian contains `−E_p b†b` and has no lower bound;
with anticommutators it is positive, and the Pauli principle `(b†)² = 0`
comes for free. A six-mode Dirac field in one space dimension, quantized
as fermions in a 64-dimensional Fock space, has the filled Dirac sea as
its ground state, `E₀ = −2.1059691`, and costs `m` to excite, while bosons
in the same modes would sink without limit.

**{{C8}}, The Electromagnetic Field and Photons.** Of the four components
of `A_μ`, one has no conjugate momentum and one is pure gauge, leaving two
polarizations. Covariant quantization keeps all four and finds a state of
norm −1, which the Gupta–Bleuler condition excludes, leaving norms
`0, 1, 1`. The Ward identity `k_μM^μ = 0` justifies replacing the
polarization sum by `−g_{μν}`: for a conserved amplitude both sums give
10.191900, and for a violated one the replacement gives 12.087557. The
zero-point energy between conducting plates is `−π²/(720a³)` per area,
recovered from a regulated mode sum to `2 × 10⁻⁸`, and the pressure is
1.30 mPa at 1 μm and 13.0 Pa at 100 nm.

**{{C9}}, Quantum Electrodynamics at Tree Level.** The Feynman rules of QED
follow from Wick's theorem. For `e⁺e⁻ → μ⁺μ⁻`, sixteen explicit spinor
amplitudes, numerical traces and the dot-product formula agree to 12
digits from threshold to 20 GeV. Neglecting masses,
`dσ/dΩ = α²(1 + cos²θ)/(4s)`, a shape set by helicity conservation, and
`σ = 4πα²/(3s) = 86.85 nb/s[GeV²]`, 0.2171 nb at `√s = 20 GeV`. With quarks
in place of the muon, `R = N_c Σ Q_q²` is 2 with u, d and s, 10/3 with c
and 11/3 with b; without colour it would be a factor 3 below the measured
plateaus.

**{{C10}}, More QED Processes: Compton, Mott and Bhabha.** A 662 keV photon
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

**{{C11}}, Radiative Corrections: Loops, Regularization and Running α.**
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

**{{C12}}, Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism.**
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
Chapter 11 is the largest single correction.

