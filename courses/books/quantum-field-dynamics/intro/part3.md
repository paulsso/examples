## A roadmap

One paragraph per chapter follows, with the result each builds to; the
chapter named derives and checks each number.

**Chapter 1, Path Integrals for Fields.** Everything exact in the book rests on
`∫dᴺx exp(−½xᵀAx + Jᵀx) = (2π)^{N/2}(det A)^{−1/2}exp(½JᵀA⁻¹J)`, whose
derivatives give `⟨x_ix_j⟩ = (A⁻¹)_ij` and Wick's theorem, `(2n − 1)!!`
pairings, 105 for eight fields. For the free field `A⁻¹` is the Feynman
propagator, whose `iε` makes the Gaussian converge.
Grassmann integration gives `det A` in place of `(det A)^{−1/2}`. The
warning: one mode of the
Minkowski integral, `∫e^{ix²/2}dx`, truncated at `±L`, approaches its
value only as `2/L`.

**Chapter 2, Euclidean Field Theory and Statistical Mechanics.** With
`t = −iτ` the weight `e^{iS}` becomes `e^{−S_E}`, and a quantum field
theory at temperature `T` becomes statistical mechanics with one
direction of length `1/T`. The one-dimensional lattice field's transfer
matrix has eigenvalues `√(2π) e^{−m̂(k+½)}`, an oscillator in disguise, and its
partition function on 16 sites, `ln Z = −3.95909953`, is the same from a
determinant, from the transfer matrix and from the thermal oscillator. The correlator decays with the lattice mass
`m̂/a = (2/a) arcsinh(ma/2)`, not with `m`, so the bare mass must be tuned with the spacing to keep the
physics fixed: a finite `O(a²)` correction here, a divergent one in an
interacting theory, and that is renormalization.

**Chapter 3, Perturbation Theory from the Generating Functional.**
Derivatives with respect to the source generate every Feynman diagram
from Chapter 1's Gaussian alone. `W = ln Z` keeps the connected diagrams and the Legendre transform
`Γ` the one-particle-irreducible ones, so that `Γ` is a quantum action
whose tree diagrams are the full theory. In zero dimensions, diagram
counting, exact series arithmetic and fitted quadratures agree on every
coefficient: `−1/8` and `1/12` for `W`, `1` and `−3/2` for `Γ⁽⁴⁾`. The failure: the coefficients grow like
`n!(2/3)ⁿ`. At `λ = 0.1` the error falls to `2.18 × 10⁻⁸` at fifteenth
order, then climbs; at `λ = 1` the best partial sum is first order, 4.8%
low.

**Chapter 4, Loops, Divergences and Regularization.** The superficial
degree of divergence of φ⁴ theory in four dimensions is `D = 4 − E` at
every order, so only the two- and four-point functions diverge. The mass
dimension of a coupling decides whether a theory is renormalizable. The
cutoff and MS-bar bubbles both grow, but their difference settles to the
constant `−1/(16π²) = −0.00633257`, which a counterterm absorbs. The
failure: for the photon self-energy at zero momentum, dimensional
regularization gives zero, as gauge invariance demands, and a cutoff
gives a photon mass that grows with `Λ`.

**Chapter 5, Renormalization of φ⁴ Theory.** The β function of `λφ⁴/4!`, `β = 3λ²/(16π²)`, follows from the bare
coupling's independence of `μ`, and it can be measured from an amplitude
without any poles: the four-point vertex at momenta 1000 and 2000, in
units of the mass, gives 0.01899743 against `3/(16π²) = 0.01899772`.
Two schemes give couplings 0.9% apart and predictions 0.06%
apart, and halving `λ` divides that gap by 8.02, as an `O(λ³)` remainder
must. The bare coupling, which grows without bound as the cutoff is removed,
is not what anyone measures.

**Chapter 6, The Renormalization Group.** The Callan–Symanzik equation
trades a large logarithm for a coupling at the physical scale; at
`q/μ = e⁴⁰` the fixed-order vertex is 1.76 and the RG-improved one 4.17.
The one-loop φ⁴ coupling reaches a Landau pole at `ln(μ_L/μ₀) = 52.64`
for `λ₀ = 1`. Wilson's reading integrates out momentum shells and sorts
couplings into relevant, marginal and irrelevant. In `d = 4 − ε` the Wilson–Fisher fixed point has one
relevant direction, with eigenvalues `−5/3` and `+1` at `ε = 1`. The
failure: near the pole the two-loop term is already 24% of the one-loop
one, and four-dimensional φ⁴ theory is in fact trivial.

**Chapter 7, Critical Phenomena and Universality.** Mean field predicts `β = ½`, `γ = 1` and a
square-lattice critical temperature of 4, against Onsager's 2.2691853
and `β = 1/8`. Exact decimation of an Ising chain sends every finite coupling to zero:
no transition in one dimension. The Migdal–Kadanoff approximation finds
one in two, at `T_c = 3.28` or 1.64 depending on the order of its two steps,
bracketing the exact value, with `ν = 1.34` against 1. The `ε`-expansion
at `ε = 1` gives `ν = 0.583` at first order and 0.627 at second, against
0.630 in three dimensions. The failure: below four dimensions
fluctuations beat mean field near `T_c`, by the Ginzburg criterion.

**Chapter 8, The Effective Potential and Symmetry Breaking.** The minima of the
effective potential are the vacua. In massless scalar QED the photon loop digs a
minimum where the classical potential has none, and the scalar comes out
light, `m_S²/m_V² = 3α/(2π)`, or `m_S = 0.059 m_V`. The exact effective
action is convex: for a zero-dimensional double well with classical
curvature −1 at the origin, the exact `Γ''/N` there is +0.96, +0.11 and
+0.010 for `N = 1`, 10 and 100. The failure: where `m²(φ) < 0` the one-loop potential is complex.

**Chapter 9, Gauge Theories, Ghosts and BRST.** Local SU(N) invariance
forces gauge fields that carry the charge they couple to. The Casimirs
`C_F = 4/3`, `C_A = 3`, `T_F = ½` of SU(3) come out of the matrices by
traces alone. Fixing the gauge in the path
integral, following Faddeev and Popov, brings a determinant that a Grassmann
integral turns into ghosts, scalar fields with Fermi statistics, and
BRST symmetry keeps physical amplitudes gauge independent. The failure, in a two-variable model: a gauge
condition that crosses each orbit twice doubles the partition function,
10.26076242 against 5.13038121, and the signed determinant that ghosts
compute cancels the copies to exactly zero.

**Chapter 10, Asymptotic Freedom and Running in QCD.** The one-loop
coefficient `β₀ = (11C_A − 4T_Fn_f)/3 = 11 − 2n_f/3` is built from
Chapter 9's Casimirs, and it is positive for fewer than 16.5 flavours.
Running `α_s` from 0.118 at the Z mass through the bottom and charm
thresholds gives 0.2794 at the τ mass at one loop and 0.3191 at four. The
classical massless theory has no scale, yet the quantum one has `Λ`,
87.8 MeV at one loop and 211.9 MeV at two for five flavours. The
failure: at 1 GeV the loop orders disagree badly, 0.358 at one loop
against 0.473 at four, and the one-loop pole at `Λ⁽³⁾ = 142.5` MeV is an
artifact of truncation.

**Chapter 11, Anomalies, Instantons and Topology.** No regulator keeps
the axial current of a massless fermion conserved together with gauge
invariance; the fermion measure is not invariant, and the anomaly is
exact at one loop. It fixes the π⁰ → γγ width, 7.78 eV with three
colours and 0.86 eV with one. Gauge anomalies cancel within one Standard
Model generation, quarks against leptons, only for three colours. In
imaginary time a particle tunnels through a double well along an
instanton; the dilute instanton gas gives the splitting of the two
lowest levels, with an error that falls like `1/S₀`, below 1% from
`S₀ = 10` with the next correction. The failure: an anomaly is
not small, and `e^{−S₀}` is invisible at every order.

**Chapter 12, Lattice Field Theory.** Wilson's lattice action puts gauge
fields on links and keeps gauge invariance exact. Metropolis runs of
compact U(1) on an 8 × 8 torus reproduce the exact plaquette at three
couplings within 1.3 binned standard errors, errors larger than the naive
ones by about `√(2τ_int)`. The topological charge freezes: its
autocorrelation time grows from 0.8 to 33.3 sweeps between `β = 1` and
4. The string tension approaches its continuum value with the predicted
`O(a²)` correction. The failures: critical
slowing down near the continuum limit, and fermion doubling, sixteen
species from one naive lattice fermion in four dimensions.

