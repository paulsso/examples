# Course spec: quantum-field-dynamics

## The course
- **Directory:** `quantum-field-dynamics`
- **Title:** Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group (THEORY.md: "Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group — Theory Companion")
- **Summary:** A second course in quantum field theory on how fields behave across scales: path integrals and the Euclidean link to statistical mechanics, the effective action, loops and regularization, renormalization of φ⁴, the renormalization group and critical phenomena, gauge theories and asymptotic freedom, anomalies and lattice field theory, with Python notebooks and every quoted number checked.
- **Language and tooling:** Python 3.10+, NumPy, SciPy (theory); matplotlib + Jupyter (notebooks). Notebook course: shared module `qfd.py`, notebooks `notebooks/chNN-<slug>.ipynb`.
- **Platform the numbers come from:** x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17 (CODATA 2022 constants via scipy.constants: α⁻¹ = 137.035999177).
- **Reader:** A graduate student who has completed a first course in quantum field theory (the quantum-field-theory course in this repository): canonical quantization, Feynman rules, tree-level QED. Familiarity with statistical mechanics (partition functions, the Ising model) helps.
- **Site track:** Quantum physics; short = "Quantum field dynamics", lang = "Python · Jupyter"
- **Sibling courses to cross-reference:** quantum-field-theory (prerequisite), advanced-quantum-mechanics (its path-integral chapter), computational-physics (its Ising Monte Carlo chapter: link it, and do not repeat it — build on it)
- **The thread through the course:** The same object — a generating functional — read three ways: as a quantum amplitude, as a statistical partition function, and as a flow of couplings with scale. The module computes each on a lattice or in zero dimensions, where everything can be checked exactly, before the continuum statement.
- **Course-specific rules:** Natural units ħ = c = 1. Euclidean conventions stated explicitly where used. Monte Carlo runs are seeded and small enough to keep the whole `make theory` under 30 s.

## Chapters

### Chapter 1 — Path Integrals for Fields
- Anchor: `#chapter-1--path-integrals-for-fields`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): From the QM path integral to fields, the generating functional Z[J], Gaussian integrals in N dimensions (∫ e^{−½xᵀAx + Jᵀx} = (2π)^{N/2} det A^{−1/2} e^{½JᵀA⁻¹J}; check numerically for a small A), the free field: Z₀[J] and the propagator as A⁻¹, Grassmann integration for fermions (det A, not det A^{−1/2}; check with explicit Grassmann algebra on 2 generators). Where it fails: the Minkowski path integral oscillates; we will Wick-rotate.

### Chapter 2 — Euclidean Field Theory and Statistical Mechanics
- Anchor: `#chapter-2--euclidean-field-theory-and-statistical-mechanics`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Wick rotation, Euclidean action, the quantum-statistical dictionary (imaginary time ↔ inverse temperature, Z = Tr e^{−βH}), the lattice free field: two-point function from the inverse lattice Laplacian vs the continuum (in 1D: G(n) = e^{−m̂|n|}/(2 sinh m̂) with cosh m̂ = 1 + m²a²/2; check), correlation length ξ = 1/m, transfer matrices, reflection positivity (stated). Where it fails: lattice mass ≠ bare mass at finite spacing.

### Chapter 3 — Perturbation Theory from the Generating Functional
- Anchor: `#chapter-3--perturbation-theory-from-the-generating-functional`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Feynman rules from Z[J] by functional differentiation, connected diagrams and W = ln Z, the 1PI effective action Γ as Legendre transform; all checked in zero dimensions: for Z(λ, J) the coefficients of W and Γ to order λ² from diagram counting vs numeric expansion; the loop expansion as an ħ expansion. Where it fails: the effective action is not the classical action plus small corrections when the series is asymptotic.

### Chapter 4 — Loops, Divergences and Regularization
- Anchor: `#chapter-4--loops-divergences-and-regularization`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Power counting and the superficial degree of divergence D = 4 − E for φ⁴ in 4D (general d: D = d − (d−2)E/2 + (d−4)V), renormalizable vs non-renormalizable couplings by mass dimension, the one-loop bubble with a cutoff vs in dimensional regularization (Γ(ε) pole, check the d-dimensional integral formula numerically in d = 3 and 2 against direct radial integration), Feynman parameters, MS-bar. Where it fails: a cutoff breaks gauge invariance; dimensional regularization does not.

### Chapter 5 — Renormalization of φ⁴ Theory
- Anchor: `#chapter-5--renormalization-of-φ⁴-theory`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Bare vs renormalized parameters, counterterms, renormalization conditions, the one-loop s-, t-, u-channel bubbles, the finite remainder, independence of physical predictions from the scheme at fixed order, the one-loop β function β(λ) = 3λ²/(16π²) for the λφ⁴/4! coupling; check β by comparing the renormalized four-point amplitude at two scales. Where it fails: the bare coupling is not the measured coupling.

### Chapter 6 — The Renormalization Group
- Anchor: `#chapter-6--the-renormalization-group`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Callan–Symanzik equation, running couplings: λ(μ) = λ₀/(1 − 3λ₀/(16π²) ln(μ/μ₀)) and its Landau pole (compute for λ₀ = 1: ln(μ/μ₀) = 16π²/3 ≈ 52.6), solve the flow ODE numerically vs closed form, Wilson's picture: integrating out shells, relevant/marginal/irrelevant operators by scaling dimension, fixed points and their linearization. Where it fails: one-loop running cannot be trusted near the pole (triviality).

### Chapter 7 — Critical Phenomena and Universality
- Anchor: `#chapter-7--critical-phenomena-and-universality`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Ising model, order parameter, critical exponents, mean-field exponents (β = ½, γ = 1, ν = ½), Onsager's exact 2D result T_c = 2/ln(1 + √2) = 2.269 J/k_B and β = 1/8 (link computational-physics' Ising chapter), real-space RG: exact decimation in 1D (tanh K' = tanh² K; no finite-T fixed point), Migdal–Kadanoff in 2D (its T_c estimate vs Onsager), the Wilson–Fisher fixed point and ε-expansion: ν = ½ + ε/12, η = ε²/54 (ε = 1: compare with 3D Ising ν ≈ 0.630, η ≈ 0.036). Where it fails: mean field is wrong below d = 4.

### Chapter 8 — The Effective Potential and Symmetry Breaking
- Anchor: `#chapter-8--the-effective-potential-and-symmetry-breaking`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Effective potential as the zero-momentum Γ, one-loop Coleman–Weinberg potential V = V₀ + (1/64π²) Σ (−1)^F m⁴(φ)(ln(m²(φ)/μ²) − 3/2), radiative symmetry breaking in massless scalar QED (m_S²/m_V² = 3e²/(8π²) at one loop), convexity of the true effective potential vs the non-convex loop expansion (Maxwell construction), Goldstone theorem from Γ. Where it fails: the one-loop V can be complex/non-convex where the expansion breaks down.

### Chapter 9 — Gauge Theories, Ghosts and BRST
- Anchor: `#chapter-9--gauge-theories-ghosts-and-brst`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Non-Abelian gauge invariance, Yang–Mills Lagrangian, structure constants of SU(2) and SU(3) (compute f^{abc} from the Gell-Mann matrices and check the Jacobi identity), Casimirs C_A = N (3 for SU(3)), C_F = (N² − 1)/(2N) = 4/3, T_F = ½, gauge fixing and the Faddeev–Popov determinant, ghosts, BRST symmetry (nilpotency stated), why gauge-fixed theories stay unitary. Where it fails: naive gauge fixing (Gribov copies) at strong coupling.

### Chapter 10 — Asymptotic Freedom and Running in QCD
- Anchor: `#chapter-10--asymptotic-freedom-and-running-in-qcd`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): The QCD β function β₀ = 11 − (2/3)n_f (11C_A/3 − 4T_F n_f/3), sign change at n_f = 16.5, one-loop running α_s(Q) from α_s(M_Z) = 0.118 down to the τ mass (one-loop with flavour thresholds vs the measured ≈ 0.33 at m_τ — say what higher loops add), Λ_QCD at one loop, comparison with QED's running in the opposite direction (link quantum-field-theory), dimensional transmutation. Where it fails: perturbation theory below ~1 GeV; confinement is non-perturbative.

### Chapter 11 — Anomalies, Instantons and Topology
- Anchor: `#chapter-11--anomalies-instantons-and-topology`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Classical vs quantum symmetries, the chiral (ABJ) anomaly ∂_μ j⁵^μ = (e²/8π²) F F̃ (QED normalization stated), π⁰ → γγ: Γ = α² m_π³/(64 π³ f_π²) with N_c = 3 = 7.7 eV (f_π = 92.1 MeV; measured 7.8 eV) — the colour count in the anomaly, anomaly cancellation in the Standard Model (Σ Y³ = 0 per generation, check with hypercharges), instantons in QM (double-well tunneling as a Euclidean solution; link advanced-quantum-mechanics' WKB chapter), θ vacua, winding number. Where it fails: anomalies are exact at one loop (Adler–Bardeen) — they are not small corrections.

### Chapter 12 — Lattice Field Theory
- Anchor: `#chapter-12--lattice-field-theory`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Lattice regularization, the Wilson gauge action and plaquettes, scalar φ⁴ on a lattice, Monte Carlo: Metropolis and detailed balance, autocorrelation, error bars by binning; seeded small-lattice simulation of 2D Ising (or φ⁴) compared with exact results (e.g. 2D Ising energy per site on a small lattice vs exact enumeration of a 4×4 lattice, or Onsager's infinite-lattice values with a stated tolerance), compact U(1) in 2D where the plaquette expectation is I₁(β)/I₀(β) exactly (check by Monte Carlo), continuum limit and scaling. Keep runs < 5 s. Where it fails: critical slowing down; naive fermion doubling (16 doublers in 4D, the Nielsen–Ninomiya theorem).

