"""The four quantum courses: titles, chapters and per-chapter guidance (the specs)."""

COURSES = [
 dict(
  dir="quantum-mechanics", module="qm",
  title="An Introduction to Quantum Mechanics",
  short="Quantum mechanics",
  summary=("A first course in quantum mechanics, from Planck's radiation law to Bell's theorem: "
           "the wave function and the Schrödinger equation, wells, the oscillator, tunneling, spin, "
           "angular momentum, hydrogen, approximation methods and entanglement, each chapter with an "
           "illustrative Python notebook and every quoted number checked by a program."),
  reader=("A second-year undergraduate in physics or engineering: calculus, ordinary differential "
          "equations, linear algebra (eigenvalues, complex vectors), introductory mechanics and "
          "electromagnetism, and basic Python. No prior quantum mechanics."),
  thread=("Each chapter turns one physical question into a linear-algebra problem on a grid or a "
          "small matrix, solves it numerically in the module, and checks the number against the closed "
          "form: the same finite-difference Hamiltonian serves the box, the oscillator, tunneling, "
          "hydrogen's radial equation and helium."),
  siblings=("computational-physics (its split-operator / Crank–Nicolson tunneling chapter and "
            "its eigenvalue methods), python-audio (FFT, Gabor uncertainty Δt·Δf ≥ 1/(4π): the same "
            "inequality as Δx·Δp ≥ ħ/2), advanced-quantum-mechanics (the sequel)"),
  extra="",
  chapters=[
   ("Why Quantum: Planck, Photons and de Broglie Waves",
    "Blackbody radiation: Rayleigh–Jeans' ultraviolet catastrophe vs Planck's law; derive Wien's displacement constant (root of x = 5(1 − e^{−x}), x = 4.965…, b = hc/(x k_B) = 2.898 mm·K) and Stefan–Boltzmann σ from ∫x³/(eˣ−1) = π⁴/15 (check numerically vs scipy.constants). Photoelectric effect (work function, stopping voltage). de Broglie λ = h/p: an electron at 100 eV has 0.1226 nm (the lattice-spacing scale of Davisson–Germer). Double slit: fringe spacing λL/d. Where intuition fails: equipartition gives infinite energy; the classical spectrum diverges as ν²."),
   ("The Wave Function and the Schrödinger Equation",
    "Born rule, normalization, the time-dependent Schrödinger equation, probability current j and the continuity equation, stationary states and separation of variables. Free Gaussian packet: σ(t) = σ₀√(1 + (ħt/(2mσ₀²))²); check by FFT propagation (exact for the free particle) that the width matches and the norm is conserved to round-off; group velocity ħk₀/m. Where it fails: the phase of ψ is not observable but phase differences are; a real initial packet has ⟨p⟩ = 0."),
   ("Observables, Operators and Uncertainty",
    "Hermitian operators, expectation values, eigenvalues as measurement outcomes, commutators, [x, p] = iħ, momentum space as the Fourier transform, Robertson's inequality and its proof via Cauchy–Schwarz. Gaussian saturates Δx·Δp = ħ/2; the infinite-well ground state gives Δx·Δp = ħ√(π²/12 − 1/2) = 0.568ħ (check numerically on a grid). Link to python-audio's Gabor limit. Where it fails: the 'disturbance' reading of uncertainty; Δ is a spread over an ensemble, not a measurement error."),
   ("Square Wells and Bound States",
    "Infinite well E_n = n²π²ħ²/(2mL²); finite well: even/odd transcendental equations in z = a√(2mE)/ħ, z₀ = a√(2mV₀)/ħ; number of bound states ⌈2z₀/π⌉ (at least one in 1D for any depth); compare root-finding energies with eigenvalues of the finite-difference Hamiltonian (second-order convergence: error ∝ h², check the ratio when h halves ≈ 4). Delta-function well: single bound state E = −mα²/(2ħ²). Where it fails: a naive grid with too small a box pushes evanescent tails into the wall and raises the energies."),
   ("The Harmonic Oscillator",
    "Ladder operators, [a, a†] = 1, E_n = ħω(n + ½), Hermite functions; matrix representation of x and p in the number basis; truncation error (the top level of a truncated a†a is wrong — show [a, a†] fails in the last diagonal element). Coherent states: Poisson number distribution, minimum uncertainty, ⟨x⟩(t) oscillates classically. Finite differences reproduce n + ½ to O(h²). Where it fails: truncating the Fock space breaks the commutator."),
   ("Scattering in One Dimension: Steps, Barriers and Tunneling",
    "Potential step: R and T with the velocity factor in T = (k₂/k₁)|t|²; rectangular barrier T(E) closed form for E < V₀ and E > V₀ with transmission resonances at k₂a = nπ; transfer matrices for piecewise-constant potentials (check R + T = 1 to 1e-12 and agreement with the closed form); the WKB estimate T ≈ exp(−2∫κ dx) and how far it is off for a thin barrier. Link to computational-physics' wave-packet tunneling. Where it fails: forgetting the flux factor gives T > 1."),
   ("Dirac Notation and Two-Level Systems",
    "Kets, bras, inner products, completeness, change of basis, Hermitian and unitary matrices, the spectral theorem, U(t) = e^{−iHt/ħ} (check unitarity and that it equals the eigen-decomposition result); the two-level system with detuning Δ and Rabi frequency Ω: P(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2), checked against numerical evolution; level repulsion/avoided crossing with gap 2|V|. Where it fails: eigenvectors are defined only up to a phase; comparing eigenvectors across solvers needs a gauge fix."),
   ("Spin One-Half",
    "Stern–Gerlach, Pauli matrices and their algebra (σᵢσⱼ = δᵢⱼ + iεᵢⱼₖσₖ, check numerically), spin states on the Bloch sphere, probabilities cos²(θ/2), sequential Stern–Gerlach (z then x then z gives ½·½), Larmor precession at ω = γB; electron γ/2π ≈ 28.0 GHz/T, proton 42.58 MHz/T; a 2π rotation gives −1 (spinor sign). Where it fails: a spinor is not a vector — rotating by 360° flips its sign."),
   ("Angular Momentum in Three Dimensions",
    "Commutation relations [L_i, L_j] = iħε_ijk L_k, ladder operators, spectrum l(l+1)ħ², mħ; matrices for general l (check the algebra and Casimir numerically for l = 1, 3/2, 2); separation of the 3D Schrödinger equation in spherical coordinates, spherical harmonics and their orthonormality (check by quadrature; note scipy.special.sph_harm_y argument order), the centrifugal term l(l+1)ħ²/(2mr²). Where it fails: you cannot know L_x and L_z together; the 'vector model' cone picture."),
   ("The Hydrogen Atom",
    "Radial equation with u = rR, energies −13.6057 eV·Z²/n² (Rydberg), n² degeneracy, Bohr radius, ⟨r⟩ = (3n² − l(l+1))a₀/2 (1s: 1.5 a₀), radial nodes n − l − 1; reduced-mass correction (m_e/(1 + m_e/m_p)); Lyman α 121.57 nm, Balmer Hα 656.47 nm in vacuum (656.28 nm in air — say which); numerical radial solver on a non-uniform or log grid reproduces −1/(2n²) hartree. Where it fails: a uniform grid starting at r = 0 handles l = 0 poorly near the cusp; accuracy depends on the grid."),
   ("Approximation Methods: Perturbation Theory and the Variational Principle",
    "Non-degenerate perturbation theory to second order; anharmonic oscillator H = p²/2 + x²/2 + λx⁴: E₀ ≈ ½ + 3λ/4 − 21λ²/8 vs exact diagonalization (the series is asymptotic: show where it breaks down); degenerate perturbation theory (linear Stark effect in n = 2: ±3eEa₀); variational principle with a Gaussian trial for the quartic oscillator; helium with Z_eff = 27/16: E = −(27/16)² hartree = −77.49 eV vs measured −79.00 eV (and first-order perturbation −74.8 eV). Where it fails: perturbation series diverge; variational energies are upper bounds but wave functions can be poor."),
   ("Identical Particles, Entanglement and Bell's Theorem",
    "Exchange symmetry, bosons and fermions, Slater determinants, Pauli exclusion, the exchange 'force' (⟨(x₁ − x₂)²⟩ for symmetric vs antisymmetric vs distinguishable states in a box); tensor products, entanglement, Schmidt decomposition, the singlet; the density matrix and the partial trace; EPR and Bell: CHSH with the singlet reaches 2√2 = 2.828 at the optimal angles, local hidden variables are bounded by 2 (check by enumerating all deterministic strategies). Where it fails: entanglement does not allow signaling — the reduced state of one side is unchanged by the other's measurement choice."),
  ]),
 dict(
  dir="advanced-quantum-mechanics", module="aqm",
  title="Advanced Quantum Mechanics: Concepts and Exercises",
  short="Advanced quantum mechanics",
  summary=("A second course in quantum mechanics built around worked problems: density operators, "
           "symmetries and time reversal, addition of angular momenta, time-dependent perturbation theory, "
           "Berry phases, 3D scattering, WKB, path integrals, atomic structure, open systems, quantum "
           "information and the Dirac equation, with Python notebooks and every quoted number checked."),
  reader=("A third-year undergraduate or first-year graduate student who has completed a first course "
          "(the quantum-mechanics course in this repository): wave mechanics, Dirac notation, spin, "
          "angular momentum, hydrogen and basic perturbation theory. Comfortable with linear algebra and "
          "complex analysis."),
  thread=("Every chapter is a concept plus a set of exercises worked in full: the module computes the "
          "objects (operators, propagators, phases, cross sections) and the theory program checks each "
          "exercise answer, so the exercises are part of the tested text."),
  siblings=("quantum-mechanics (the prerequisite: link the exact chapters you build on), "
            "quantum-field-theory (the sequel: Chapter 12 here leads into its Dirac-field chapter), "
            "computational-physics (Lindblad-like damping, integrators)"),
  extra=("EXERCISES: this course is 'concepts and exercises'. Each chapter has 6–8 exercises (not 3–5), "
         "each with a full worked solution in the <details> block (not just a hint), and every numeric "
         "answer checked under the chapter's 'exercise answers' line. The Theory part can be correspondingly "
         "tighter."),
  chapters=[
   ("Density Operators and the Structure of Quantum Theory",
    "Pure vs mixed states, ρ ≥ 0 and Tr ρ = 1, purity Tr ρ², von Neumann entropy, the partial trace and reduced states (singlet → ½·I, entropy ln 2), the Bloch ball, purification, Schmidt decomposition, Gleason's theorem stated; POVMs and Naimark dilation (a trine POVM on a qubit). Where it fails: a mixture is not a superposition; different ensembles give the same ρ."),
   ("Symmetries, Conservation Laws and Time Reversal",
    "Wigner's theorem, generators (translations ↔ momentum, rotations ↔ angular momentum), Noether in QM ([H, G] = 0), parity and selection rules, time reversal as an antiunitary operator Θ = −iσ_y K for spin ½, Θ² = −1 and Kramers degeneracy (check numerically: random Θ-symmetric spin-½ Hamiltonians have doubly degenerate spectra; spin-1 ones need not). Where it fails: antiunitary operators are not linear; treating Θ as a matrix gives wrong eigenvalue statements."),
   ("Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart",
    "Coupled vs uncoupled bases, Clebsch–Gordan coefficients (compute by diagonalizing J² in the product basis and fix the Condon–Shortley phase; check orthogonality and selected values against closed forms, e.g. ⟨1 1; 1 −1|0 0⟩ = 1/√3), 3j symbols, tensor operators and the Wigner–Eckart theorem (ratios of matrix elements of a vector operator are CG ratios), the Landé g-factor g_J = 1 + [J(J+1) + S(S+1) − L(L+1)]/[2J(J+1)] (2P₃/₂: 4/3). Where it fails: phase conventions differ between books; CG tables disagree by signs."),
   ("Time-Dependent Perturbation Theory and Fermi's Golden Rule",
    "Interaction picture, Dyson series, first-order transition amplitudes, harmonic perturbations and the sinc² line, Fermi's golden rule (check numerically: a level coupled to a discretized continuum decays exponentially at 2π|V|²ρ/ħ), sudden and adiabatic limits (tritium beta decay: overlap of hydrogen-like 1s with Z = 1 and Z = 2 is 0.702 in probability: (16√2/27)² = 0.7023), spontaneous emission rate of 2p→1s: A = 6.27×10⁸ s⁻¹, lifetime 1.60 ns. Where it fails: first order breaks down once P ~ 1; the golden rule needs a continuum and intermediate times."),
   ("Adiabatic Evolution and Geometric Phases",
    "The adiabatic theorem, Landau–Zener P = exp(−2πV²/(ħ|α|)) (check by integrating the time-dependent Schrödinger equation), Berry connection and phase, spin ½ in a field rotating on a cone: γ = −Ω/2 with Ω the solid angle (check by a discrete Wilson loop / Bargmann invariant), Aharonov–Bohm phase eΦ/ħ, gauge invariance of the Berry phase. Where it fails: the dynamical phase dominates numerically; extracting γ needs the gauge-invariant product of overlaps."),
   ("Scattering Theory in Three Dimensions",
    "Scattering amplitude and differential cross section, Lippmann–Schwinger, the first Born approximation (Yukawa → Rutherford as μ → 0, dσ/dΩ = (Z₁Z₂e²/(4E))²/sin⁴(θ/2)), partial waves and phase shifts, the optical theorem (check σ_tot = (4π/k) Im f(0) numerically), hard-sphere low-energy limit σ → 4πa² (four times the geometric πa²) and high-energy 2πa², s-wave resonance and scattering length. Where it fails: Born fails for strong potentials at low energy; the classical-limit cross section of a hard sphere is not πa²."),
   ("The WKB Approximation and Semiclassical Physics",
    "WKB wave functions, validity |dλ/dx| ≪ 1, connection formulas, Bohr–Sommerfeld quantization with the Maslov ½ (exact for the oscillator; quartic oscillator x⁴ energies vs exact diagonalization, relative error falling with n), tunneling through a barrier and Gamow's alpha decay (Geiger–Nuttall law: log half-life vs Z/√E), double-well tunneling splitting. Where it fails: at turning points and for low n; the ½ matters."),
   ("Path Integrals in Quantum Mechanics",
    "Feynman's derivation by time slicing, the free-particle propagator, the oscillator propagator (Mehler kernel) and its check against the time-sliced product of short-time kernels, imaginary time and the Euclidean path integral, ground-state energy from Z(β) = Tr e^{−βH} (oscillator: E₀ = ½ from the transfer matrix of the discretized Euclidean action, error O(Δτ²)), stationary phase and the classical limit. Link forward to quantum-field-dynamics Chapter 1. Where it fails: the continuum path integral is not a Lebesgue measure; discretization (midpoint vs endpoint) matters with magnetic fields."),
   ("Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects",
    "Spin–orbit coupling, relativistic kinetic correction and Darwin term combining to the fine-structure formula E_nj = −(13.6 eV/n²)[1 + (α²/n²)(n/(j+½) − ¾)]; the 2p₃/₂–2p₁/₂ splitting ≈ 10.9 GHz (0.365 cm⁻¹; check the formula); anomalous Zeeman effect with Landé g, Paschen–Back regime; Stark effect; hyperfine splitting of 1s hydrogen and the 21 cm line 1420.4 MHz (compute from g_p = 5.5857 and α); the Lamb shift as the first sign of QED (link quantum-field-theory). Where it fails: the 2s₁/₂ and 2p₁/₂ are degenerate in Dirac theory but not in nature."),
   ("Open Quantum Systems and Decoherence",
    "System plus environment, Kraus operators and complete positivity, the Lindblad master equation, amplitude damping (T₁) and pure dephasing (T₂, with T₂ ≤ 2T₁), optical Bloch equations and the steady state of a driven two-level atom, decoherence of a cat state (off-diagonals decay at a rate ∝ separation²), the quantum Zeno effect (survival → 1 with N measurements: cos^{2N}(π/(2N)) → 1). Check: Lindblad evolution keeps ρ positive and trace 1. Where it fails: a 'Hermitian non-Lindblad' equation can make ρ non-positive."),
   ("Quantum Information: Qubits, Gates and Algorithms",
    "Qubits and gates (H, S, T, CNOT; universality), the no-cloning theorem (linearity proof), teleportation (fidelity 1 for every input, checked on random states), superdense coding, Deutsch–Jozsa, Grover's search (optimal iterations ⌊π/4·√N⌋, success probability sin²((2k+1)θ), N = 1024 → 25 iterations, p ≈ 0.9995), the quantum Fourier transform as a unitary matrix (check unitarity and that it equals the DFT). Where it fails: running Grover too long lowers the success probability."),
   ("Relativistic Quantum Mechanics: Klein–Gordon and Dirac",
    "Klein–Gordon equation and its negative-probability problem, the Dirac equation, the Clifford algebra {γ^μ, γ^ν} = 2g^{μν} (check numerically in the Dirac representation), free solutions and spin, the non-relativistic limit giving g = 2, Dirac hydrogen energies E = mc²[1 + (Zα/(n − δ))²]^{−1/2} with δ = j + ½ − √((j+½)² − Z²α²) reproducing the fine-structure formula, the Klein paradox, Zitterbewegung frequency 2mc²/ħ. Link forward to quantum-field-theory's Dirac-field chapter. Where it fails: single-particle interpretation breaks down (Klein paradox) — the motivation for fields."),
  ]),
 dict(
  dir="quantum-field-theory", module="qft",
  title="An Introduction to Quantum Field Theory",
  short="Quantum field theory",
  summary=("A first course in quantum field theory: why relativity and quantum mechanics need fields, "
           "canonical quantization of scalar, Dirac and electromagnetic fields, propagators and causality, "
           "Feynman diagrams, cross sections, tree-level QED, radiative corrections and spontaneous symmetry "
           "breaking, with Python notebooks and every quoted number checked."),
  reader=("A first-year graduate student (or strong final-year undergraduate) who knows quantum mechanics "
          "at the level of the advanced-quantum-mechanics course (including the Dirac equation), special "
          "relativity with four-vectors, and classical mechanics in Lagrangian form."),
  thread=("Fields as infinitely many oscillators: the course starts from a lattice of coupled oscillators "
          "the module can diagonalize, takes the continuum limit, and then computes real observables — "
          "Casimir energies, cross sections, the running of α, g − 2 — checking each against its closed form."),
  siblings=("advanced-quantum-mechanics (prerequisite: its Dirac-equation and scattering chapters), "
            "quantum-field-dynamics (the sequel: path integrals, renormalization, RG), "
            "computational-physics (coupled oscillators, normal modes)"),
  extra="Natural units ħ = c = 1 throughout, with explicit conversions (ħc = 197.327 MeV·fm, 1 GeV⁻² = 0.3894 mb) where numbers are quoted. Metric signature (+, −, −, −).",
  chapters=[
   ("Why Fields: Relativity, Causality and Natural Units",
    "Why single-particle relativistic QM fails (pair creation at Compton-wavelength localization, the propagator outside the light cone for √(p² + m²) evolution ~ e^{−mr}), natural units and conversions (ħc = 197.327 MeV·fm; electron Compton wavelength 386 fm; 1 GeV⁻² = 0.3894 mb), the Lorentz group: boosts, rapidity additivity, invariance of the interval (check numerically), four-vectors and the metric (+, −, −, −). Where it fails: 'localize a particle better than its Compton wavelength'."),
   ("Classical Field Theory and Noether's Theorem",
    "Lagrangian densities, Euler–Lagrange for fields, Klein–Gordon from a chain of masses and springs (dispersion ω² = m² + (2/a)² sin²(ka/2) → k² + m²; check), Noether's theorem: energy–momentum tensor and conserved charges, U(1) current for a complex scalar; numerically evolve a discretized field and show energy conservation with a symplectic integrator. Where it fails: the canonical T^{μν} is not symmetric in general (Belinfante)."),
   ("Canonical Quantization of the Free Scalar Field",
    "Field as oscillators, a_k, a_k†, [a_k, a_q†] = (2π)³δ³, Fock space, normal ordering, zero-point energy; the 1D lattice chain: ground-state energy of N oscillators vs the continuum; Casimir energy in 1D for a massless field between Dirichlet points: −π/(24L) via exponential-cutoff regularization (check numerically that the finite part converges to −π/24 = −0.1309), zeta function ζ(−1) = −1/12. Where it fails: the vacuum energy is infinite; only differences are physical."),
   ("Causality, Propagators and the Feynman iε",
    "Commutator [φ(x), φ(y)] vanishes at spacelike separation while ⟨0|φ(x)φ(y)|0⟩ does not (equal-time correlator m K₁(mr)/(4π²r); check by numerical k-integration), retarded and Feynman propagators, the iε prescription and contour choices, Green's function of the Klein–Gordon operator. Where it fails: the amplitude to propagate outside the light cone is nonzero; causality is about commutators, not amplitudes."),
   ("Interacting Fields, Wick's Theorem and Feynman Diagrams",
    "Interaction picture, Dyson series, time ordering, Wick's theorem, Feynman rules for φ⁴, symmetry factors (figure-eight vacuum bubble 1/8, etc.), connected diagrams. Zero-dimensional 'QFT': Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π): coefficients of the perturbation series count diagrams ((4n−1)!!/(4!ⁿ n!)), the series is asymptotic — optimal truncation and the error vs exact Z by quadrature. Where it fails: perturbation series in QFT are asymptotic, not convergent."),
   ("Scattering: The S-Matrix, LSZ and Cross Sections",
    "Asymptotic states, the S-matrix and M, LSZ reduction (statement and meaning), cross section and decay rate formulas, two-body phase space ∫dΠ₂ = |p|/(4π√s) (check by Monte Carlo), Mandelstam s, t, u with s + t + u = Σm², φ⁴ tree-level 2 → 2: dσ/dΩ = λ²/(64π² s) in the CM frame, identical-particle factor ½ in σ_tot. Where it fails: forgetting identical-particle symmetry factors double-counts."),
   ("The Dirac Field",
    "Spinor representation of the Lorentz group, S(Λ) and γ^μ, the Dirac Lagrangian, plane-wave spinors u, v with spin sums Σ u ū = p̸ + m (check numerically), quantization with anticommutators, why commutators fail (negative energy / Hamiltonian unbounded), spin–statistics, trace theorems (Tr γ^μγ^ν = 4g^{μν}, Tr of four gammas; check numerically), charge conjugation and γ⁵. Where it fails: quantizing the Dirac field with commutators gives energy unbounded below."),
   ("The Electromagnetic Field and Photons",
    "Maxwell from F_{μν}, gauge invariance, Coulomb gauge quantization, two physical polarizations, Gupta–Bleuler / Ward identity sketch, the photon propagator, the Casimir force between plates P = π²ħc/(240 a⁴) (1.30 mPa at 1 μm; check, and the energy per area −π²ħc/(720a³)), coupling to the Dirac field (minimal coupling). Where it fails: covariant quantization gives negative-norm states that must decouple."),
   ("Quantum Electrodynamics at Tree Level",
    "Feynman rules of QED, e⁺e⁻ → μ⁺μ⁻: spin-averaged |M|² = 2e⁴(t² + u²)/s² (m → 0), angular distribution 1 + cos²θ, σ = 4πα²/(3s) = 86.8 nb/s[GeV²] (0.217 nb at √s = 20 GeV); trace technology checked numerically against explicit spinors; the R-ratio to hadrons 3 Σ Q_q² (2 for u, d, s; 10/3 with c; 11/3 with b). Where it fails: forgetting colour gives R a factor 3 too small."),
   ("More QED Processes: Compton, Mott and Bhabha",
    "Compton scattering: Klein–Nishina formula, Thomson limit σ_T = (8π/3) r_e² = 0.6652 b, total cross section falling at high energy (check the integral against the closed form), Compton wavelength shift λ' − λ = λ_c(1 − cos θ) with λ_c = 2.426 pm; Mott scattering (Rutherford × (1 − β² sin²(θ/2))), Bhabha with s- and t-channel interference, crossing symmetry. Where it fails: classical Thomson scattering overestimates the high-energy cross section."),
   ("Radiative Corrections: Loops, Regularization and Running α",
    "Loop diagrams and divergences, regularization (cutoff vs dimensional), vacuum polarization and the running coupling α(Q²) = α/(1 − (α/3π) Σ_f Q_f² N_c ln(Q²/m_f²)) at leading log (leptons alone take 1/137.036 to ~1/134.6 at M_Z; with hadrons the measured value is ≈1/128.9 — explain the gap), the anomalous magnetic moment: Schwinger a = α/2π = 0.0011614 vs measured a_e = 0.00115965218, IR divergences and soft photons (Bloch–Nordsieck). Where it fails: running couplings with only leptonic loops miss hadronic vacuum polarization."),
   ("Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism",
    "Global and gauge symmetries, spontaneous breaking in the Mexican-hat potential (vev v = μ/√λ, Higgs mass m_h = √2 μ), Goldstone's theorem (count massless modes: O(N) → O(N−1) gives N − 1), the Abelian Higgs mechanism (photon mass e v), electroweak preview: v = (√2 G_F)^{−1/2} = 246.22 GeV, m_W = g v/2, m_Z = m_W/cos θ_W, ρ = 1 at tree level. Where it fails: Goldstone bosons are 'eaten', not physical, in a gauge theory."),
  ]),
 dict(
  dir="quantum-field-dynamics", module="qfd",
  title="Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group",
  short="Quantum field dynamics",
  summary=("A second course in quantum field theory on how fields behave across scales: path integrals and "
           "the Euclidean link to statistical mechanics, the effective action, loops and regularization, "
           "renormalization of φ⁴, the renormalization group and critical phenomena, gauge theories and "
           "asymptotic freedom, anomalies and lattice field theory, with Python notebooks and every quoted "
           "number checked."),
  reader=("A graduate student who has completed a first course in quantum field theory (the "
          "quantum-field-theory course in this repository): canonical quantization, Feynman rules, tree-level "
          "QED. Familiarity with statistical mechanics (partition functions, the Ising model) helps."),
  thread=("The same object — a generating functional — read three ways: as a quantum amplitude, as a "
          "statistical partition function, and as a flow of couplings with scale. The module computes each "
          "on a lattice or in zero dimensions, where everything can be checked exactly, before the continuum "
          "statement."),
  siblings=("quantum-field-theory (prerequisite), advanced-quantum-mechanics (its path-integral chapter), "
            "computational-physics (its Ising Monte Carlo chapter: link it, and do not repeat it — build on it)"),
  extra="Natural units ħ = c = 1. Euclidean conventions stated explicitly where used. Monte Carlo runs are seeded and small enough to keep the whole `make theory` under 30 s.",
  chapters=[
   ("Path Integrals for Fields",
    "From the QM path integral to fields, the generating functional Z[J], Gaussian integrals in N dimensions (∫ e^{−½xᵀAx + Jᵀx} = (2π)^{N/2} det A^{−1/2} e^{½JᵀA⁻¹J}; check numerically for a small A), the free field: Z₀[J] and the propagator as A⁻¹, Grassmann integration for fermions (det A, not det A^{−1/2}; check with explicit Grassmann algebra on 2 generators). Where it fails: the Minkowski path integral oscillates; we will Wick-rotate."),
   ("Euclidean Field Theory and Statistical Mechanics",
    "Wick rotation, Euclidean action, the quantum-statistical dictionary (imaginary time ↔ inverse temperature, Z = Tr e^{−βH}), the lattice free field: two-point function from the inverse lattice Laplacian vs the continuum (in 1D: G(n) = e^{−m̂|n|}/(2 sinh m̂) with cosh m̂ = 1 + m²a²/2; check), correlation length ξ = 1/m, transfer matrices, reflection positivity (stated). Where it fails: lattice mass ≠ bare mass at finite spacing."),
   ("Perturbation Theory from the Generating Functional",
    "Feynman rules from Z[J] by functional differentiation, connected diagrams and W = ln Z, the 1PI effective action Γ as Legendre transform; all checked in zero dimensions: for Z(λ, J) the coefficients of W and Γ to order λ² from diagram counting vs numeric expansion; the loop expansion as an ħ expansion. Where it fails: the effective action is not the classical action plus small corrections when the series is asymptotic."),
   ("Loops, Divergences and Regularization",
    "Power counting and the superficial degree of divergence D = 4 − E for φ⁴ in 4D (general d: D = d − (d−2)E/2 + (d−4)V), renormalizable vs non-renormalizable couplings by mass dimension, the one-loop bubble with a cutoff vs in dimensional regularization (Γ(ε) pole, check the d-dimensional integral formula numerically in d = 3 and 2 against direct radial integration), Feynman parameters, MS-bar. Where it fails: a cutoff breaks gauge invariance; dimensional regularization does not."),
   ("Renormalization of φ⁴ Theory",
    "Bare vs renormalized parameters, counterterms, renormalization conditions, the one-loop s-, t-, u-channel bubbles, the finite remainder, independence of physical predictions from the scheme at fixed order, the one-loop β function β(λ) = 3λ²/(16π²) for the λφ⁴/4! coupling; check β by comparing the renormalized four-point amplitude at two scales. Where it fails: the bare coupling is not the measured coupling."),
   ("The Renormalization Group",
    "Callan–Symanzik equation, running couplings: λ(μ) = λ₀/(1 − 3λ₀/(16π²) ln(μ/μ₀)) and its Landau pole (compute for λ₀ = 1: ln(μ/μ₀) = 16π²/3 ≈ 52.6), solve the flow ODE numerically vs closed form, Wilson's picture: integrating out shells, relevant/marginal/irrelevant operators by scaling dimension, fixed points and their linearization. Where it fails: one-loop running cannot be trusted near the pole (triviality)."),
   ("Critical Phenomena and Universality",
    "Ising model, order parameter, critical exponents, mean-field exponents (β = ½, γ = 1, ν = ½), Onsager's exact 2D result T_c = 2/ln(1 + √2) = 2.269 J/k_B and β = 1/8 (link computational-physics' Ising chapter), real-space RG: exact decimation in 1D (tanh K' = tanh² K; no finite-T fixed point), Migdal–Kadanoff in 2D (its T_c estimate vs Onsager), the Wilson–Fisher fixed point and ε-expansion: ν = ½ + ε/12, η = ε²/54 (ε = 1: compare with 3D Ising ν ≈ 0.630, η ≈ 0.036). Where it fails: mean field is wrong below d = 4."),
   ("The Effective Potential and Symmetry Breaking",
    "Effective potential as the zero-momentum Γ, one-loop Coleman–Weinberg potential V = V₀ + (1/64π²) Σ (−1)^F m⁴(φ)(ln(m²(φ)/μ²) − 3/2), radiative symmetry breaking in massless scalar QED (m_S²/m_V² = 3e²/(8π²) at one loop), convexity of the true effective potential vs the non-convex loop expansion (Maxwell construction), Goldstone theorem from Γ. Where it fails: the one-loop V can be complex/non-convex where the expansion breaks down."),
   ("Gauge Theories, Ghosts and BRST",
    "Non-Abelian gauge invariance, Yang–Mills Lagrangian, structure constants of SU(2) and SU(3) (compute f^{abc} from the Gell-Mann matrices and check the Jacobi identity), Casimirs C_A = N (3 for SU(3)), C_F = (N² − 1)/(2N) = 4/3, T_F = ½, gauge fixing and the Faddeev–Popov determinant, ghosts, BRST symmetry (nilpotency stated), why gauge-fixed theories stay unitary. Where it fails: naive gauge fixing (Gribov copies) at strong coupling."),
   ("Asymptotic Freedom and Running in QCD",
    "The QCD β function β₀ = 11 − (2/3)n_f (11C_A/3 − 4T_F n_f/3), sign change at n_f = 16.5, one-loop running α_s(Q) from α_s(M_Z) = 0.118 down to the τ mass (one-loop with flavour thresholds vs the measured ≈ 0.33 at m_τ — say what higher loops add), Λ_QCD at one loop, comparison with QED's running in the opposite direction (link quantum-field-theory), dimensional transmutation. Where it fails: perturbation theory below ~1 GeV; confinement is non-perturbative."),
   ("Anomalies, Instantons and Topology",
    "Classical vs quantum symmetries, the chiral (ABJ) anomaly ∂_μ j⁵^μ = (e²/8π²) F F̃ (QED normalization stated), π⁰ → γγ: Γ = α² m_π³/(64 π³ f_π²) with N_c = 3 = 7.7 eV (f_π = 92.1 MeV; measured 7.8 eV) — the colour count in the anomaly, anomaly cancellation in the Standard Model (Σ Y³ = 0 per generation, check with hypercharges), instantons in QM (double-well tunneling as a Euclidean solution; link advanced-quantum-mechanics' WKB chapter), θ vacua, winding number. Where it fails: anomalies are exact at one loop (Adler–Bardeen) — they are not small corrections."),
   ("Lattice Field Theory",
    "Lattice regularization, the Wilson gauge action and plaquettes, scalar φ⁴ on a lattice, Monte Carlo: Metropolis and detailed balance, autocorrelation, error bars by binning; seeded small-lattice simulation of 2D Ising (or φ⁴) compared with exact results (e.g. 2D Ising energy per site on a small lattice vs exact enumeration of a 4×4 lattice, or Onsager's infinite-lattice values with a stated tolerance), compact U(1) in 2D where the plaquette expectation is I₁(β)/I₀(β) exactly (check by Monte Carlo), continuum limit and scaling. Keep runs < 5 s. Where it fails: critical slowing down; naive fermion doubling (16 doublers in 4D, the Nielsen–Ninomiya theorem)."),
  ]),
]

RADAR = dict(
  dir="radar-engineering", module="radar",
  title="Radar Engineering: From the Radar Equation to Synthetic Aperture Radar",
  short="Radar engineering",
  summary=("A course in radar engineering, from the radar equation to synthetic aperture imaging: antennas and "
           "propagation, radar cross section, noise and detection theory, the matched filter and pulse compression, "
           "the ambiguity function, Doppler processing, CFAR, phased arrays, tracking, FMCW and SAR, each chapter "
           "with an illustrative Python notebook and every quoted number checked by a program."),
  reader=("A third-year undergraduate in electrical engineering or physics: signals and systems (Fourier transforms, "
          "convolution, sampling), probability (Gaussian and Rayleigh densities), basic electromagnetics, and "
          "Python with NumPy."),
  thread=("One transmitted waveform followed from antenna to track: the radar equation sets the signal-to-noise "
          "budget, detection theory turns it into probabilities, the matched filter and pulse compression trade "
          "bandwidth for resolution, Doppler and array processing separate targets in velocity and angle, CFAR "
          "keeps the false-alarm rate constant, and tracking and SAR turn detections into trajectories and images. "
          "The module simulates each stage at complex baseband and checks it against the closed form."),
  siblings=("python-audio (FFT, windows and leakage, filters, the STFT: the same signal processing at audio rates), "
            "computational-physics (numerical methods), algorithms (where useful)"),
  extra=("Engineering units: SI and dB, with the dB convention stated (10 log₁₀ for power, 20 log₁₀ for amplitude). "
         "Reference temperature T₀ = 290 K. Simulations are at complex baseband, seeded, and small enough that the "
         "whole `make theory` runs in under 30 s."),
  chapters=[
   ("Radar Fundamentals: Echoes, Range and the Radar Equation",
    "Two-way delay R = cτ/2; unambiguous range c/(2·PRF) (1 kHz → 149.9 km); range resolution cτ/2 for a simple pulse (1 μs → 150 m); the monostatic radar equation SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L) derived from power density, effective aperture and noise; the R⁴ law (doubling range costs 12 dB); a worked link budget in dB checked against the linear form; maximum detection range for a required SNR. Where intuition fails: the echo falls as R⁻⁴, not R⁻²; and a longer pulse improves detection without hurting resolution only with pulse compression (Chapter 6)."),
   ("Antennas and Propagation",
    "Gain, directivity and effective aperture G = 4πA_e/λ²; the far-field pattern of a uniform line aperture as a Fourier transform: half-power beamwidth 0.886 λ/D, first sidelobe −13.26 dB; circular aperture 1.029 λ/D and −17.57 dB; tapering trades beamwidth for sidelobes; propagation: the 4/3-Earth radar horizon d ≈ √(2kR_e h) (≈ 4.12√h km for h in m), multipath lobing over a flat earth F = 2|sin(2π h_t h_r/(λR))| with nulls and the R⁻⁸ regime below the first lobe, atmospheric attenuation as a two-way loss. Where intuition fails: a ground-based radar sees low targets through lobes and nulls, not uniformly."),
   ("Targets and Radar Cross Section",
    "Definition of RCS; the conducting sphere computed exactly by the Mie series (spherical Bessel functions) across the Rayleigh (σ/πa² ≈ 9(ka)⁴), resonance and optical (σ → πa²) regions; flat plate at normal incidence 4πA²/λ², trihedral corner reflector 4πa⁴/(3λ²), dBsm; fluctuating targets: Swerling 0–4 models (exponential and chi-square with 4 degrees of freedom) and the extra SNR they demand. Where intuition fails: in the resonance region a sphere's RCS oscillates around and exceeds πa²; tiny targets vanish as λ⁻⁴."),
   ("Noise and Detection",
    "Thermal noise k T₀ B (−173.98 dBm/Hz at 290 K), noise figure and cascaded noise (Friis), the envelope of noise (Rayleigh) and of signal plus noise (Rician); the Neyman–Pearson threshold: P_fa = exp(−T²/(2σ²)) for the envelope; P_d via the Marcum Q function; the single-pulse SNR for P_d = 0.9, P_fa = 10⁻⁶ (≈ 13.2 dB, Marcum) against Albersheim's approximation (A + 0.12AB + 1.7B with A = ln(0.62/P_fa), B = ln(P_d/(1−P_d))); coherent vs noncoherent integration gain. Check P_fa and P_d by seeded Monte Carlo. Where intuition fails: lowering P_fa by orders of magnitude costs only a few dB of SNR."),
   ("The Matched Filter",
    "Derivation via Cauchy–Schwarz: the filter h(t) = s*(−t) maximizes output SNR to 2E/N₀ regardless of waveform shape; the output is the waveform's autocorrelation; mismatch loss of practical filters (rectangular pulse with an ideal low-pass or RC filter: the optimum Bτ and its loss, ~0.9 dB for RC), sampling and straddle loss; range resolution set by bandwidth, not pulse length. Where intuition fails: detection depends on pulse energy, not peak power or shape."),
   ("Pulse Compression with Linear FM",
    "Linear FM (chirp) s(t) = exp(iπ k t²), instantaneous frequency, time–bandwidth product and compression ratio BT; compressed pulse width ~1/B and the sinc-like response with first sidelobe ≈ −13.2 dB for large BT; windowing (Hamming ≈ −42.7 dB peak sidelobe with a mainlobe widening and an SNR loss of ~1.34 dB); range–Doppler coupling Δt = f_d/k; stretch processing. Check by FFT-based compression. Where intuition fails: windowing lowers sidelobes but costs SNR and resolution — there is no free lunch."),
   ("The Ambiguity Function",
    "Definition χ(τ, f_d) = ∫ s(t) s*(t − τ) e^{i2π f_d t} dt; properties: peak at the origin |χ(0,0)| = E, the volume theorem (total volume fixed: ambiguity can be moved, not removed); the simple pulse (triangle in delay, sinc in Doppler), the LFM ridge (shear), phase codes: Barker 13 with peak sidelobe 1/13 (−22.28 dB) and its Doppler sensitivity; pulse trains and their ambiguity (range–Doppler ambiguities at multiples of PRI and PRF). Check the volume theorem numerically. Where intuition fails: no waveform can be sharp in both delay and Doppler everywhere."),
   ("Doppler Processing",
    "Doppler shift f_d = 2v/λ (10 GHz, 30 m/s → 2.0 kHz); slow-time sampling and Doppler ambiguity (blind speeds v_b = nλ·PRF/2); MTI: the two-pulse canceller |H(f)| = 2|sin(π f/PRF)| and the three-pulse canceller, improvement factor; pulse-Doppler processing: range–Doppler maps by FFT over slow time, Doppler resolution PRF/N; staggered PRFs and the Chinese-remainder idea for resolving ambiguities. Where intuition fails: a fast target can appear stationary (blind speed) and a slow PRF folds high speeds."),
   ("CFAR Detection and Clutter",
    "Why fixed thresholds fail in varying noise and clutter; cell-averaging CFAR for square-law detection in exponential noise: P_fa = (1 + α/N)^(−N), so α = N(P_fa^{−1/N} − 1) (N = 16, P_fa = 10⁻⁶: α ≈ 21.94, i.e. 13.41 dB) — check by Monte Carlo; CFAR loss vs N; guard cells; ordered-statistic CFAR robustness to interfering targets; clutter: area and volume clutter, σ⁰, Weibull and K-distributed sea clutter with heavier tails than Rayleigh. Where intuition fails: a CFAR with few reference cells loses several dB; neighbouring targets mask each other in CA-CFAR."),
   ("Phased Arrays and Beamforming",
    "Array factor of a uniform linear array AF(θ) = sin(Nψ/2)/(N sin(ψ/2)), ψ = kd(sin θ − sin θ₀); steering by phase shifts; beamwidth ≈ 0.886λ/(Nd cos θ₀) (scan broadening); grating lobes and the condition d ≤ λ/(1 + |sin θ₀|); sidelobes and amplitude tapers (Taylor); element pattern and scan loss; monopulse angle estimation (sum and difference beams); adaptive beamforming: MVDR (Capon) weights w ∝ R⁻¹a and nulling a jammer, checked by simulation. Where intuition fails: element spacing above λ/2 creates copies of the main beam."),
   ("Tracking",
    "From detections to tracks: the α–β filter and its steady-state relation to the Kalman filter (Kalata: β = α²/(2 − α) for the optimal pair), the constant-velocity Kalman filter (predict/update, innovation covariance), steady-state gain from the Riccati equation, gating with a chi-square threshold (2 dof, 99 %: 9.21), nearest-neighbour association, track initiation (M-of-N); check the filter's error covariance against Monte Carlo with a seeded trajectory. Where intuition fails: a filter tuned for a smooth target lags a manoeuvre; too-small process noise makes it ignore measurements."),
   ("FMCW Radar and Synthetic Aperture Radar",
    "FMCW: beat frequency f_b = 2RB/(cT), range resolution c/(2B) (77 GHz automotive, 4 GHz sweep: 3.75 cm), range–Doppler FFT processing of a chirp sequence, maximum unambiguous velocity; SAR: synthetic aperture length, azimuth resolution D/2 independent of range and wavelength (derived from the Doppler bandwidth), the range–Doppler image formation algorithm on a simulated point-target scene, range migration. Where intuition fails: a SAR image gets sharper with a smaller antenna."),
  ])
