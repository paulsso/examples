# Course spec: quantum-field-theory

## The course
- **Directory:** `quantum-field-theory`
- **Title:** An Introduction to Quantum Field Theory (THEORY.md: "An Introduction to Quantum Field Theory — Theory Companion")
- **Summary:** A first course in quantum field theory: why relativity and quantum mechanics need fields, canonical quantization of scalar, Dirac and electromagnetic fields, propagators and causality, Feynman diagrams, cross sections, tree-level QED, radiative corrections and spontaneous symmetry breaking, with Python notebooks and every quoted number checked.
- **Language and tooling:** Python 3.10+, NumPy, SciPy (theory); matplotlib + Jupyter (notebooks). Notebook course: shared module `qft.py`, notebooks `notebooks/chNN-<slug>.ipynb`.
- **Platform the numbers come from:** x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17 (CODATA 2022 constants via scipy.constants: α⁻¹ = 137.035999177).
- **Reader:** A first-year graduate student (or strong final-year undergraduate) who knows quantum mechanics at the level of the advanced-quantum-mechanics course (including the Dirac equation), special relativity with four-vectors, and classical mechanics in Lagrangian form.
- **Site track:** Quantum physics; short = "Quantum field theory", lang = "Python · Jupyter"
- **Sibling courses to cross-reference:** advanced-quantum-mechanics (prerequisite: its Dirac-equation and scattering chapters), quantum-field-dynamics (the sequel: path integrals, renormalization, RG), computational-physics (coupled oscillators, normal modes)
- **The thread through the course:** Fields as infinitely many oscillators: the course starts from a lattice of coupled oscillators the module can diagonalize, takes the continuum limit, and then computes real observables — Casimir energies, cross sections, the running of α, g − 2 — checking each against its closed form.
- **Course-specific rules:** Natural units ħ = c = 1 throughout, with explicit conversions (ħc = 197.327 MeV·fm, 1 GeV⁻² = 0.3894 mb) where numbers are quoted. Metric signature (+, −, −, −).

## Chapters

### Chapter 1 — Why Fields: Relativity, Causality and Natural Units
- Anchor: `#chapter-1--why-fields-relativity-causality-and-natural-units`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Why single-particle relativistic QM fails (pair creation at Compton-wavelength localization, the propagator outside the light cone for √(p² + m²) evolution ~ e^{−mr}), natural units and conversions (ħc = 197.327 MeV·fm; electron Compton wavelength 386 fm; 1 GeV⁻² = 0.3894 mb), the Lorentz group: boosts, rapidity additivity, invariance of the interval (check numerically), four-vectors and the metric (+, −, −, −). Where it fails: 'localize a particle better than its Compton wavelength'.

### Chapter 2 — Classical Field Theory and Noether's Theorem
- Anchor: `#chapter-2--classical-field-theory-and-noethers-theorem`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Lagrangian densities, Euler–Lagrange for fields, Klein–Gordon from a chain of masses and springs (dispersion ω² = m² + (2/a)² sin²(ka/2) → k² + m²; check), Noether's theorem: energy–momentum tensor and conserved charges, U(1) current for a complex scalar; numerically evolve a discretized field and show energy conservation with a symplectic integrator. Where it fails: the canonical T^{μν} is not symmetric in general (Belinfante).

### Chapter 3 — Canonical Quantization of the Free Scalar Field
- Anchor: `#chapter-3--canonical-quantization-of-the-free-scalar-field`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Field as oscillators, a_k, a_k†, [a_k, a_q†] = (2π)³δ³, Fock space, normal ordering, zero-point energy; the 1D lattice chain: ground-state energy of N oscillators vs the continuum; Casimir energy in 1D for a massless field between Dirichlet points: −π/(24L) via exponential-cutoff regularization (check numerically that the finite part converges to −π/24 = −0.1309), zeta function ζ(−1) = −1/12. Where it fails: the vacuum energy is infinite; only differences are physical.

### Chapter 4 — Causality, Propagators and the Feynman iε
- Anchor: `#chapter-4--causality-propagators-and-the-feynman-iε`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Commutator [φ(x), φ(y)] vanishes at spacelike separation while ⟨0|φ(x)φ(y)|0⟩ does not (equal-time correlator m K₁(mr)/(4π²r); check by numerical k-integration), retarded and Feynman propagators, the iε prescription and contour choices, Green's function of the Klein–Gordon operator. Where it fails: the amplitude to propagate outside the light cone is nonzero; causality is about commutators, not amplitudes.

### Chapter 5 — Interacting Fields, Wick's Theorem and Feynman Diagrams
- Anchor: `#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Interaction picture, Dyson series, time ordering, Wick's theorem, Feynman rules for φ⁴, symmetry factors (figure-eight vacuum bubble 1/8, etc.), connected diagrams. Zero-dimensional 'QFT': Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π): coefficients of the perturbation series count diagrams ((4n−1)!!/(4!ⁿ n!)), the series is asymptotic — optimal truncation and the error vs exact Z by quadrature. Where it fails: perturbation series in QFT are asymptotic, not convergent.

### Chapter 6 — Scattering: The S-Matrix, LSZ and Cross Sections
- Anchor: `#chapter-6--scattering-the-s-matrix-lsz-and-cross-sections`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Asymptotic states, the S-matrix and M, LSZ reduction (statement and meaning), cross section and decay rate formulas, two-body phase space ∫dΠ₂ = |p|/(4π√s) (check by Monte Carlo), Mandelstam s, t, u with s + t + u = Σm², φ⁴ tree-level 2 → 2: dσ/dΩ = λ²/(64π² s) in the CM frame, identical-particle factor ½ in σ_tot. Where it fails: forgetting identical-particle symmetry factors double-counts.

### Chapter 7 — The Dirac Field
- Anchor: `#chapter-7--the-dirac-field`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Spinor representation of the Lorentz group, S(Λ) and γ^μ, the Dirac Lagrangian, plane-wave spinors u, v with spin sums Σ u ū = p̸ + m (check numerically), quantization with anticommutators, why commutators fail (negative energy / Hamiltonian unbounded), spin–statistics, trace theorems (Tr γ^μγ^ν = 4g^{μν}, Tr of four gammas; check numerically), charge conjugation and γ⁵. Where it fails: quantizing the Dirac field with commutators gives energy unbounded below.

### Chapter 8 — The Electromagnetic Field and Photons
- Anchor: `#chapter-8--the-electromagnetic-field-and-photons`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Maxwell from F_{μν}, gauge invariance, Coulomb gauge quantization, two physical polarizations, Gupta–Bleuler / Ward identity sketch, the photon propagator, the Casimir force between plates P = π²ħc/(240 a⁴) (1.30 mPa at 1 μm; check, and the energy per area −π²ħc/(720a³)), coupling to the Dirac field (minimal coupling). Where it fails: covariant quantization gives negative-norm states that must decouple.

### Chapter 9 — Quantum Electrodynamics at Tree Level
- Anchor: `#chapter-9--quantum-electrodynamics-at-tree-level`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Feynman rules of QED, e⁺e⁻ → μ⁺μ⁻: spin-averaged |M|² = 2e⁴(t² + u²)/s² (m → 0), angular distribution 1 + cos²θ, σ = 4πα²/(3s) = 86.8 nb/s[GeV²] (0.217 nb at √s = 20 GeV); trace technology checked numerically against explicit spinors; the R-ratio to hadrons 3 Σ Q_q² (2 for u, d, s; 10/3 with c; 11/3 with b). Where it fails: forgetting colour gives R a factor 3 too small.

### Chapter 10 — More QED Processes: Compton, Mott and Bhabha
- Anchor: `#chapter-10--more-qed-processes-compton-mott-and-bhabha`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Compton scattering: Klein–Nishina formula, Thomson limit σ_T = (8π/3) r_e² = 0.6652 b, total cross section falling at high energy (check the integral against the closed form), Compton wavelength shift λ' − λ = λ_c(1 − cos θ) with λ_c = 2.426 pm; Mott scattering (Rutherford × (1 − β² sin²(θ/2))), Bhabha with s- and t-channel interference, crossing symmetry. Where it fails: classical Thomson scattering overestimates the high-energy cross section.

### Chapter 11 — Radiative Corrections: Loops, Regularization and Running α
- Anchor: `#chapter-11--radiative-corrections-loops-regularization-and-running-α`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Loop diagrams and divergences, regularization (cutoff vs dimensional), vacuum polarization and the running coupling α(Q²) = α/(1 − (α/3π) Σ_f Q_f² N_c ln(Q²/m_f²)) at leading log (leptons alone take 1/137.036 to ~1/134.6 at M_Z; with hadrons the measured value is ≈1/128.9 — explain the gap), the anomalous magnetic moment: Schwinger a = α/2π = 0.0011614 vs measured a_e = 0.00115965218, IR divergences and soft photons (Bloch–Nordsieck). Where it fails: running couplings with only leptonic loops miss hadronic vacuum polarization.

### Chapter 12 — Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism
- Anchor: `#chapter-12--symmetry-breaking-goldstone-bosons-and-the-higgs-mechanism`
- Content, worked examples and the numbers to show (verify every one; if one is wrong, use the right value and report it): Global and gauge symmetries, spontaneous breaking in the Mexican-hat potential (vev v = μ/√λ, Higgs mass m_h = √2 μ), Goldstone's theorem (count massless modes: O(N) → O(N−1) gives N − 1), the Abelian Higgs mechanism (photon mass e v), electroweak preview: v = (√2 G_F)^{−1/2} = 246.22 GeV, m_W = g v/2, m_Z = m_W/cos θ_W, ρ = 1 at tree level. Where it fails: Goldstone bosons are 'eaten', not physical, in a gauge theory.

